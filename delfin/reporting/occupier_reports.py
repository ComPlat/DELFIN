# occupier_reports.py
# OCCUPIER-specific report generation functions

from decimal import Decimal, ROUND_DOWN
import math
from pathlib import Path
from typing import Optional
import re

from ..common.banners import build_occupier_banner
from ..common.logging import get_logger
from ..common.units import HARTREE_TO_KCAL_MOL
from ..utils import (
    search_transition_metals,
    select_rel_and_aux,
    set_main_basisset,
)
from ..parser import extract_last_J3
from ..orca_read import Quantity, read
from .. import smart_recalc
from ..occupier_auto import (
    BOLTZMANN_PARENT_THRESHOLD,
    infer_parity_from_m,
    record_auto_preference,
)
from ..occupier_sequences import infer_species_delta
from ..config_manager import DelfinConfig
from delfin.common.control_validator import (
    occupier_selection_note,
    resolve_occupier_compare,
    resolve_occupier_selection,
)

logger = get_logger(__name__)


def _orca_s2_deviation(out_file: str) -> Optional[float]:
    """<S**2> deviation of a finished OCCUPIER run via :mod:`delfin.orca_read`.

    In the occupier flow no OPI ``*.property.json`` sits next to the run's
    ``output*.out``, so orca_read resolves to DELFIN's established text reader
    (``extract_last_uhf_deviation``) and returns the identical value: the last
    ``Deviation`` of the UHF spin-contamination block, or ``None`` for a
    closed-shell run (no UHF block), a failed run, or a missing file.
    """
    p = Path(out_file)
    return read(p.parent, p.stem, Quantity.S2_DEVIATION).value


#: ORCA's approximate spin projection schemes (ORCA 7.0 manual 5.28.1).
AP_SCHEMES = {1: "Noodleman", 2: "Ruiz", 3: "Yamaguchi"}

_RE_APM = re.compile(r"^\|\s*\d+>\s*APMethod\s+(\d+)", re.M | re.I)
_RE_BS_IN = re.compile(r"^\|\s*\d+>.*?BrokenSym\s+(\d+)\s*,\s*(\d+)", re.M | re.I)
_BS_BLOCK = "BROKEN SYMMETRY MAGNETIC COUPLING ANALYSIS"
_RE_BS_VALUES = {
    "S_hs": re.compile(r"^S\(High-Spin\)\s*=\s*(\S+)", re.M),
    "s2_hs": re.compile(r"^<S\*\*2>\(High-Spin\)\s*=\s*(\S+)", re.M),
    "s2_bs": re.compile(r"^<S\*\*2>\(BrokenSym\)\s*=\s*(\S+)", re.M),
    "E_hs": re.compile(r"^E\(High-Spin\)\s*=\s*(-?\d+\.\d+)\s*Eh", re.M),
    "E_bs": re.compile(r"^E\(BrokenSym\)\s*=\s*(-?\d+\.\d+)\s*Eh", re.M),
}
_RE_TOTAL_SCF = re.compile(r"^TOTAL SCF ENERGY\s*\n-+\s*\n\s*\nTotal Energy\s*:\s*(-?\d+\.\d+)\s*Eh", re.M)


def ap_projection_shift(out_file) -> Optional[tuple[int, Optional[float]]]:
    """(APMethod, E_AP - E_BS in Eh) of a broken-symmetry run that projected.

    None when the run did not project (APMethod 0, ORCA's default, or not
    written): its energy is the unprojected E_BS already. The shift is None
    when the run projected but the shift cannot be read back reliably: the
    last BROKEN SYMMETRY MAGNETIC COUPLING ANALYSIS block must belong to the
    last SCF, and E_AP = alpha*E_BS - (alpha-1)*E_HS of the scheme the input
    names (ORCA 7.0 manual 5.28.1, eqs. 5.196-5.199) must reproduce that
    SCF's total energy. Reporting only; nothing compares this value.
    """
    try:
        text = Path(out_file).read_text(errors="replace")
    except OSError:
        return None
    apm = _RE_APM.findall(text)
    if not apm or int(apm[-1]) not in AP_SCHEMES:
        return None
    scheme = int(apm[-1])
    block = text.rfind(_BS_BLOCK)
    totals = list(_RE_TOTAL_SCF.finditer(text))
    pair = _RE_BS_IN.findall(text)
    if block < 0 or not totals or not pair or totals[-1].start() < block:
        return scheme, None
    if len(totals) > 1 and totals[-2].start() > block:
        return scheme, None  # the analysis belongs to an earlier SCF
    tail = text[block:totals[-1].start()]
    vals = {}
    for key, rx in _RE_BS_VALUES.items():
        m = rx.search(tail)
        if not m:
            return scheme, None
        vals[key] = float(m.group(1))
    s_hs = vals["S_hs"]
    sz = (int(pair[-1][0]) - int(pair[-1][1])) / 2.0
    numerator = s_hs * (s_hs + 1) - sz * (sz + 1)
    denominator = {1: s_hs ** 2, 2: s_hs * (s_hs + 1), 3: vals["s2_hs"] - vals["s2_bs"]}[scheme]
    if abs(denominator) < 1e-12:
        return scheme, None
    alpha = numerator / denominator
    e_ap = alpha * vals["E_bs"] - (alpha - 1) * vals["E_hs"]
    e_total = float(totals[-1].group(1))
    if abs(e_ap - e_total) > 2e-5:  # E_BS/E_HS are printed to 1e-6 Eh
        return scheme, None
    return scheme, e_total - vals["E_bs"]


def spin_multiplicity_of(entry: dict) -> Optional[int]:
    """2S+1 of the state a candidate stands for: |NA-NB|+1 for BrokenSym NA,NB, else m."""
    bs = str(entry.get("BS") or "").strip()
    if bs and "," in bs:
        try:
            na, nb = (int(tok) for tok in bs.split(",", 1))
            return abs(na - nb) + 1
        except ValueError:
            return None
    try:
        m = int(entry.get("m"))
    except (TypeError, ValueError):
        return None
    return m if m >= 1 else None

# Create default config instance for accessing default parameter values
_DEFAULT_CONFIG = DelfinConfig()

# This file will contain the OCCUPIER report generation functions
# Functions will be moved here from report.py

#: Excess <S^2> (<S^2> - S(S+1), ORCA's "Deviation") at which a state that was
#: computed and reported as a pure spin state looks like one antiparallel
#: spin-coupled pair, i.e. a BS(n,1)-like solution (archive census
#: SILENT_ERRORS_2912, class T16: 77 of 612 reported steps, 12.6 %).
SPIN_COUPLED_EXCESS = (0.8, 1.2)

_RE_JOB2 = re.compile(r"\$+\s+JOB\s+NUMBER\s+2\s+\$+", re.IGNORECASE)
_RE_BS_ECHO = re.compile(r"^\|\s*\d+>.*\bBrokenSym\b", re.MULTILINE | re.IGNORECASE)
_RE_S2_IDEAL = re.compile(r"^Ideal value S\*\(S\+1\) for S=\s*(\d+(?:\.\d+)?)", re.MULTILINE)
_RE_S2_DEVIATION = re.compile(r"^Deviation\s*:\s*(-?\d+\.\d+)", re.MULTILINE)


def spin_coupled_note(excess, multiplicity, is_bs) -> str:
    """The T16 mark of a non-BS open-shell state, or "".

    ``excess`` = <S^2> - S(S+1). A broken-symmetry state is coupled by
    design and a closed shell has no excess, so both stay unmarked. A mark
    only: the energy is reported and compared unchanged.
    """
    if is_bs or excess is None or multiplicity is None or int(multiplicity) < 2:
        return ""
    low, high = SPIN_COUPLED_EXCESS
    if low <= float(excess) <= high:
        return f"appears spin-coupled (excess <S^2> = {float(excess):.2f}); energy with caution"
    return ""


def output_spin_coupled_note(out_file) -> str:
    """:func:`spin_coupled_note` for the first job of an ORCA output, or ""."""
    try:
        text = Path(out_file).read_text(errors="replace")
    except OSError:
        return ""
    job2 = _RE_JOB2.search(text)
    if job2:
        text = text[:job2.start()]
    ideal = _RE_S2_IDEAL.findall(text)
    deviation = _RE_S2_DEVIATION.findall(text)
    if not ideal or not deviation:
        return ""
    multiplicity = int(round(2 * float(ideal[-1]) + 1))
    return spin_coupled_note(float(deviation[-1]), multiplicity, bool(_RE_BS_ECHO.search(text)))


def _fob_output_name(index) -> str:
    """FoB 1 writes output.out, the rest output<index>.out."""
    return "output.out" if str(index) == "1" else f"output{index}.out"


def _configuration_outcomes(sequence, fspe_values, folder=None):
    """What became of each planned configuration, in the order they were planned.

    A configuration that will not converge is a result, not a malfunction:
    plenty of spin states do not exist for a given system, and finding that out
    is what OCCUPIER is for. What the report must not do is pass over them in
    silence — the comparison then names a preferred configuration out of
    whatever survived, and nothing says how much of the tree that was.

    Returns a list of (entry, state, detail), where state is one of
    "compared", "not converged", "did not finish", "not reached" or "missing".
    """
    base = Path(folder) if folder else Path.cwd()
    energies = list(fspe_values or [])
    produced = set()
    outcomes = []

    for position, entry in enumerate(sequence or []):
        if not isinstance(entry, dict):
            continue
        index = entry.get("index")
        energy = energies[position] if position < len(energies) else None
        if energy is not None:
            produced.add(str(index))
            outcomes.append((entry, "compared", ""))
            continue

        out_path = base / _fob_output_name(index)
        if not out_path.exists():
            # Never started. Almost always because the configuration it had to
            # start from did not produce the orbitals it needed.
            sources = [
                str(token).strip()
                for token in str(entry.get("from", "") or "").replace(";", ",").split(",")
                if str(token).strip() not in ("", "0")
            ]
            unmet = [s for s in sources if s not in produced]
            if unmet:
                outcomes.append((entry, "not reached", f"starts from FoB {', '.join(unmet)}"))
            else:
                outcomes.append((entry, "missing", "no output file"))
            continue

        if smart_recalc.optimization_gave_up(out_path):
            outcomes.append((entry, "not converged", "optimisation ran out of cycles"))
        elif not smart_recalc.has_ok_marker(out_path):
            outcomes.append((entry, "did not finish", "ORCA stopped before the end"))
        else:
            outcomes.append((entry, "missing", "no energy in the output"))

    return outcomes


def _configuration_survey(outcomes) -> str:
    """The block that tells the reader which part of the tree was actually run."""
    if not outcomes:
        return ""

    compared = [o for o in outcomes if o[1] == "compared"]
    if len(compared) == len(outcomes):
        return ""  # nothing to explain

    lines = [
        "",
        "-" * 64,
        "CONFIGURATIONS PLANNED AND COMPARED",
        "",
        f"  {len(compared)} of {len(outcomes)} planned configurations entered the comparison.",
        "  The preferred value below is the lowest of those, not of all of them.",
        "",
    ]
    for entry, state, detail in outcomes:
        label = f"m={entry.get('m')}"
        if entry.get("BS"):
            label += f" BS {entry['BS']}"
        note = f" — {detail}" if detail else ""
        lines.append(f"  ({entry.get('index')}) {label:<18} {state}{note}")
    lines.append("")
    lines.append(
        "  A configuration that does not converge is itself a finding: not every"
    )
    lines.append(
        "  spin state exists for a given system. It is listed so the comparison"
    )
    lines.append("  can be read for what it covered.")
    lines.append("-" * 64)
    return "\n".join(lines)


def _thermally_populated(sequence, boltzmann_weights):
    """The configurations present in the equilibrium, most populated first.

    The weights were already being computed for the report and then discarded;
    they decide here which configurations seed the next redox step. Where the
    substance is a mixture rather than a single state, the oxidised or reduced
    species can form out of either partner, and the daughter states reachable
    from one are not those reachable from the other.
    """
    by_index = {
        str(item.get("index")): item
        for item in (sequence or [])
        if isinstance(item, dict)
    }
    populated = []
    for index, weight in sorted(
        (boltzmann_weights or {}).items(), key=lambda kv: kv[1], reverse=True
    ):
        if weight < BOLTZMANN_PARENT_THRESHOLD:
            continue
        source = by_index.get(str(index))
        if not source or source.get("m") is None:
            continue
        populated.append({
            "index": int(index),
            "m": source.get("m"),
            "BS": source.get("BS", "") or "",
            "weight": float(weight),
        })
    return populated


def _sequence_source_note(config, sequence, is_even) -> str:
    """The OCCUPIER.txt line naming where the sequence came from (OCCUPIER_candidates=dcount only).

    Written in the stage folder (the report runs there), so the parent record
    is found beside or above it.  Outside dcount mode "" and the report is
    byte-identical to before, unless OCCUPIER_candidates held an unknown value
    that ran as auto: then the line says so (review N4).
    """
    from ..common.control_validator import unknown_candidates_note
    from ..occupier_dcount_source import attach_parent_record, dcount_mode, sequence_note
    if not dcount_mode(config):
        try:
            return unknown_candidates_note(config)
        except Exception as exc:  # noqa: BLE001 - a note must never stop the report
            logger.debug("OCCUPIER unknown-value note failed: %s", exc)
            return ""
    try:
        cfg = dict(config)
        attach_parent_record(cfg, Path.cwd())
        return sequence_note(cfg, infer_species_delta(), sequence, is_even)
    except Exception as exc:  # noqa: BLE001 - a note must never stop the report
        logger.debug("OCCUPIER sequence source note failed: %s", exc)
        return ""


def generate_summary_report_OCCUPIER(duration, fspe_values, is_even, charge, solvent, config, main_basisset, sequence):
    """Generate the OCCUPIER summary report using the revised selection logic.

    Selection logic (revised):
      1) Energy is the primary criterion; in tolerance mode include all candidates within epsilon.
      2) If there is only a single energy winner and its spin quality is worse than
         clean_quality_good, apply the *clean override* and add significantly
         "cleaner" candidates (better spin quality) within a small Hartree window around the minimum.
      3) Tie breaks:
         • Prefer lower spin contamination ("quality"): non-BS uses the effective deviation,
           BS uses |Dev − expected BS pair count|.
         • No explicit bias on multiplicity/BS beyond quality.
      4) Apply the *clean bias* before the energy bias:
         • If energies are comparable, choose the cleaner solution.
         • If quality is comparable, choose the lower-energy solution.

    Additional CONTROL switches (optional, meaningful defaults):
      clean_override_window_h   (float, default 0.004): energy window for pulling in cleaner candidates
                                  when there is only one energy winner.
      clean_quality_improvement (float, default 0.05): minimum quality improvement required for the override.
      clean_quality_good        (float, default 0.05): absolute threshold regarded as "good" quality.
      clean_bias_window_h       (float, default 0.004): energy proximity used by the clean bias.
      quality_bias_window       (float, default 0.05): minimum quality difference for the clean bias to trigger.

    Further configurable knobs:
      dev_similarity            (float, default 0.15): similarity threshold when comparing deviations.
      bs_override_window_h      (float, default 0.004): AF override energy window.

    Existing switches that continue to apply:
      occupier_selection = tolerance | truncation | rounding
      occupier_precision
      occupier_epsilon
      energy_bias_window_h
      mismatch_bias_window
      dev_max
      approximate_spin_projection_APMethod
    """
    # ----------------------- imports & tiny helpers ----------------------------

    def truncate(x: float, d: int) -> float:
        q = Decimal(10) ** -d
        return float(Decimal(str(x)).quantize(q, rounding=ROUND_DOWN))

    # pretty-print with the active selection precision & mode
    def fmt_truncate(x: float, d: int) -> str:
        return f"{truncate(x, d):.{d}f}"

    # ----------------------- locate output files -------------------------------
    def file_for_index(idx: int) -> str:
        out_files = config.get('out_files')
        if isinstance(out_files, dict):
            return out_files.get(idx) or ("output.out" if idx == 1 else f"output{idx}.out")
        if isinstance(out_files, (list, tuple)) and 1 <= idx <= len(out_files):
            return out_files[idx-1] or ("output.out" if idx == 1 else f"output{idx}.out")
        return "output.out" if idx == 1 else f"output{idx}.out"

    # ----------------------- input method line (optional) ----------------------
    def _inp_candidates_for_index(idx: int) -> list[str]:
        cands: list[str] = []
        inp_files = config.get('inp_files')
        if isinstance(inp_files, dict):
            v = inp_files.get(idx)
            if v: cands.append(str(v))
        elif isinstance(inp_files, (list, tuple)) and 1 <= idx <= len(inp_files):
            v = inp_files[idx-1]
            if v: cands.append(str(v))

        ofile = file_for_index(idx)
        base = Path(ofile).stem
        cands += [base + ".inp"]
        if base.lower().startswith("output"):
            cands.append("input" + base[6:] + ".inp")
        cands.append(ofile.replace("output", "input").rsplit(".", 1)[0] + ".inp")
        if idx == 1: cands.append("input.inp")
        cands += [f"input{idx}.inp", f"input_{idx}.inp"]

        seen, uniq = set(), []
        for p in cands:
            p2 = p.strip()
            if p2 and p2 not in seen:
                uniq.append(p2); seen.add(p2)
        return uniq

    def _inp_for_index(idx: int) -> Optional[str]:
        for p in _inp_candidates_for_index(idx):
            if Path(p).exists():
                return p
        return None

    def _parse_method_from_inp(inp_path: str, pal: str, include_freq: bool) -> Optional[str]:
        try:
            with open(inp_path, "r", encoding="utf-8", errors="replace") as fh:
                for line in fh:
                    ls = line.lstrip()
                    if ls.startswith("!"):
                        tokens = ls[1:].strip().split()
                        drop = {"PMODEL", "MOREAD"}
                        tokens = [t for t in tokens if t.upper() not in drop]
                        if include_freq and not any(t.upper() == "FREQ" for t in tokens):
                            tokens.append("FREQ")
                        method = "Method: " + " ".join(tokens).strip()
                        if str(pal).strip():
                            method = (method + f" PAL{pal}").replace("  ", " ").strip()
                        return method
        except Exception:
            pass
        return None

    def _parse_metal_basis_from_inp(inp_path: str) -> Optional[str]:
        try:
            with open(inp_path, "r", encoding="utf-8", errors="replace") as fh:
                in_xyz = False
                for line in fh:
                    s = line.strip()
                    if s.startswith("*"):
                        in_xyz = not in_xyz
                        continue
                    if in_xyz:
                        m = re.search(r'NewGTO\s+"([^"]+)"', s)
                        if m:
                            return m.group(1).strip()
        except Exception:
            pass
        return None

    # ----------------------- CONTROL fallbacks for method line -----------------
    try:
        metals = search_transition_metals(str(config.get("input_file", "input.txt")).strip() or "input.txt")
    except Exception:
        metals = []
    # the Hamiltonian keyword, aux and metal basis the writers chose for
    # these metals (every relativity value, not ZORA only)
    rel_token_ctl, aux_jk_token_ctl, _use_rel = select_rel_and_aux(metals, config)
    metal_basisset_rep_ctl = str(set_main_basisset(metals, config, log_note=False)[1] or "").strip()

    def implicit_token():
        model = str(config.get('implicit_solvation_model', '')).strip()
        if not model: return ""
        s = (solvent or str(config.get('solvent', '')).strip() or '').strip()
        return f"{model}({s})" if s else model

    def method_line_from_control(include_freq: bool) -> str:
        tokens = [
            "Method:", str(config.get('functional','')).strip(), rel_token_ctl,
            str(main_basisset).strip(),
            str(config.get('disp_corr','')).strip(),
            str(config.get('ri_jkx','')).strip(),
            aux_jk_token_ctl, implicit_token(),
            str(config.get('geom_opt_OCCUPIER','')).strip()
        ]
        if include_freq:
            tokens.append("FREQ")
        tokens.append(f"PAL{config.get('PAL','')}")
        return " ".join(t for t in tokens if t).replace("  ", " ").strip()

    # ----------------------- timing & labels -----------------------------------
    hours, remainder = divmod(duration, 3600)
    minutes, seconds = divmod(remainder, 60)
    duration_format = f"{int(hours):02d} hours {int(minutes):02d} minutes {seconds:05.2f} seconds"

    freq_flag = "FREQ" if resolve_occupier_compare(config) == "G" else ""
    parity = "is_even" if is_even else "is_odd"
    use_gibbs = resolve_occupier_compare(config) == "G"
    energy_label = "Final Gibbs free energy" if use_gibbs else "FINAL SINGLE POINT ENERGY"
    lowest_label = f"LOWEST {energy_label}:"

    # selection mode
    occ_method = str(config.get("OCCUPIER_method", "auto") or "auto").strip().lower()
    ap = config.get('approximate_spin_projection_APMethod')
    ap_str = str(ap) if ap not in (None, 0, '0') else 'none'

    # An unknown word has always run as truncation and still does; it is said.
    raw_sel = config.get('occupier_selection', 'tolerance')
    method, _sel_known = resolve_occupier_selection(raw_sel)
    _sel_note = occupier_selection_note(raw_sel)
    if _sel_note:
        logger.warning("OCCUPIER: %s", _sel_note)

    # precision / epsilon
    try:
        prec = int(config.get('occupier_precision', config.get('occupier_rounded_value', 6)))
    except (TypeError, ValueError):
        prec = 6
    prec = max(0, min(10, prec))

    try:
        epsilon = float(config.get('occupier_epsilon', 10.0**(-prec)))
        if not (epsilon > 0): raise ValueError
    except (TypeError, ValueError):
        epsilon = 10.0**(-prec)

    # optional dev_max (file-local, not CONTROL-driven) – filters heavily contaminated entries early
    try:
        dev_max = float(config.get('dev_max')) if config.get('dev_max') is not None else None
    except (TypeError, ValueError):
        dev_max = None

    # ----------------------- thresholds / parameters ---------------------------
    DEV_TINY       = 1e-3
    DEV_SIMILARITY = float(config.get('dev_similarity', _DEFAULT_CONFIG.dev_similarity))
    DEV_GOOD_MARGIN= 0.30
    DEV_HIGH       = 0.50
    DEV_MATCH_WINDOW = 0.30

    # AF override (energy window to pull BS candidates back in when contamination is high)
    EPS_AF = float(config.get('bs_override_window_h', _DEFAULT_CONFIG.bs_override_window_h))

    # Energy-bias (as before)
    E_BIAS_H = float(config.get('energy_bias_window_h', _DEFAULT_CONFIG.energy_bias_window_h))
    MIS_BIAS = float(config.get('mismatch_bias_window', _DEFAULT_CONFIG.mismatch_bias_window))

    # Clean-preference knobs
    CLEAN_OVERRIDE_H = float(config.get('clean_override_window_h', _DEFAULT_CONFIG.clean_override_window_h))
    CLEAN_Q_IMPROVE  = float(config.get('clean_quality_improvement', _DEFAULT_CONFIG.clean_quality_improvement))
    CLEAN_Q_GOOD     = float(config.get('clean_quality_good', _DEFAULT_CONFIG.clean_quality_good))
    CLEAN_BIAS_H     = float(config.get('clean_bias_window_h', _DEFAULT_CONFIG.clean_bias_window_h))
    QUAL_BIAS_WIN    = float(config.get('quality_bias_window', _DEFAULT_CONFIG.quality_bias_window))

    # Additional raw spin-contamination override (prefers smaller ⟨S²⟩ when energies match)
    SPIN_BIAS_WINDOW = float(config.get('spin_bias_energy_window_h', _DEFAULT_CONFIG.spin_bias_energy_window_h))
    SPIN_BIAS_GAIN   = float(config.get('spin_bias_min_gain', _DEFAULT_CONFIG.spin_bias_min_gain))
    SPIN_BIAS_TRIGGER= float(config.get('spin_bias_trigger_dev', _DEFAULT_CONFIG.spin_bias_trigger_dev))

    # BrokenSym pair bias (prefer BS(M,1) / BS(M,2) when contamination is ~1 or ~2 and energies match)
    SPIN_PAIR_WINDOW = float(config.get('spin_pair_bias_window_h', _DEFAULT_CONFIG.spin_pair_bias_window_h))
    SPIN_PAIR_DEV    = float(config.get('spin_pair_bias_dev_window', _DEFAULT_CONFIG.spin_pair_bias_dev_window))
    SPIN_PAIR_GAIN   = float(config.get('spin_pair_bias_min_gain', _DEFAULT_CONFIG.spin_pair_bias_min_gain))

    # ----------------------- caches & parsers ----------------------------------
    dev_cache: dict[int, Optional[float]] = {}
    j3_cache: dict[int, Optional[float]] = {}

    def get_dev(idx: int) -> Optional[float]:
        if idx not in dev_cache:
            try:
                dev_cache[idx] = _orca_s2_deviation(file_for_index(idx))
            except Exception:
                dev_cache[idx] = None
        return dev_cache[idx]

    def get_j3(idx: int, is_bs_flag: bool) -> Optional[float]:
        """Parse J(3) for printing only."""
        if not is_bs_flag:
            return None
        if idx not in j3_cache:
            try:
                j3_cache[idx] = extract_last_J3(file_for_index(idx))
            except Exception:
                j3_cache[idx] = None
        return j3_cache[idx]

    # sequence accessors
    def entry_record(idx: int) -> dict:
        return next((e for e in sequence if e["index"] == idx), {})

    def entry_is_bs(idx: int) -> bool:
        return bool(entry_record(idx).get("BS"))

    def entry_mult(idx: int) -> int:
        try:    return int(entry_record(idx).get("m", 0))
        except: return 0

    def bs_pair_count(idx: int) -> Optional[int]:
        lab = str(entry_record(idx).get("BS") or "").strip()
        if not lab or "," not in lab:
            return None
        try:
            _, n = lab.split(",", 1)
            return int(n.strip())
        except Exception:
            return None

    # deviation utilities
    def effective_dev(idx: int) -> float:
        dev = get_dev(idx)
        if dev is None:
            if (not entry_is_bs(idx)) and (entry_mult(idx) == 1):
                return 0.0  # closed-shell RKS
            return float("inf")
        return dev

    def bs_mismatch(idx: int) -> float:
        n = bs_pair_count(idx)
        if n is None:
            return float("inf")
        return abs(effective_dev(idx) - n)

    def is_pseudo_closed_shell(idx: int) -> bool:
        return entry_is_bs(idx) and (entry_mult(idx) == 1) and (effective_dev(idx) <= DEV_TINY)

    def within_dev_limit(idx: int) -> bool:
        if dev_max is None:
            return True
        d = get_dev(idx)
        return (d is None) or (d <= dev_max)

    def _parse_temperature() -> float:
        try:
            return float(config.get("temperature", 298.15))
        except Exception:
            return 298.15

    # ----------------------- energy band ---------------------------------------
    valid_all = [(e["index"], f) for e, f in zip(sequence, fspe_values) if f is not None]
    outcomes = _configuration_outcomes(sequence, fspe_values)
    if not valid_all:
        # Not one configuration produced a comparable energy. That is an
        # outcome and gets written down as one: which states were tried, and
        # what became of each. A system for which no configuration converges is
        # telling you something, and the report is where it should say so
        # rather than leaving an exception to carry the message.
        report_path = Path("OCCUPIER.txt")
        hours_e, remainder_e = divmod(duration, 3600)
        minutes_e, seconds_e = divmod(remainder_e, 60)
        detail = "\n".join(
            f"  ({entry.get('index')}) m={entry.get('m')}"
            f"{' BS ' + str(entry['BS']) if entry.get('BS') else ''}"
            f"  {state}{' — ' + note if note else ''}"
            for entry, state, note in outcomes
        ) or "  (no configurations were planned)"
        report_path.write_text(
            f"OCCUPIER REPORT\n{'=' * 60}\n\n"
            f"No configuration produced a comparable energy, so no preferred\n"
            f"electron configuration could be selected.\n\n"
            f"Planned configurations and what became of them:\n{detail}\n\n"
            f"A configuration that does not converge is a result in itself — not\n"
            f"every spin state exists for a given system. Check the individual\n"
            f"output files for the ORCA details.\n\n"
            f"Duration: {int(hours_e):02d}h {int(minutes_e):02d}m {seconds_e:05.2f}s\n",
            encoding="utf-8",
        )
        logger.error(
            "OCCUPIER: none of the %d planned configurations produced a comparable "
            "energy; see OCCUPIER.txt for what was tried",
            len(outcomes),
        )
        return

    def _select(valid_all, quiet=False):
        """The selection: (winner index, its energy, the rules that decided).

        Called once on the compared energies. In E mode it is called a second
        time, quietly, on the energies shifted by -T*S_el, only to say whether the
        winner would differ; that second call changes nothing.
        """
        _info = (lambda *_a, **_k: None) if quiet else logger.info

        valid = [pair for pair in valid_all if within_dev_limit(pair[0])] or valid_all
        energies_by_idx = {i: f for i, f in valid_all}

        def energy_key(val: float) -> float:
            if method == "rounding":   return round(val, prec)
            if method == "truncation": return truncate(val, prec)
            return val  # tolerance -> raw

        if method in ("rounding", "truncation"):
            processed = [(i, f, energy_key(f)) for i, f in valid]
            best_key = min(v for _, _, v in processed)
            cands = [(i, f) for i, f, v in processed if v == best_key]
            min_raw = min(f for _, f in valid)
        else:
            min_raw = min(f for _, f in valid)
            eps_eff = epsilon + 1e-12
            cands = [(i, f) for i, f in valid if (f - min_raw) <= eps_eff]

        # Which rule decided, step by step, written into OCCUPIER.txt. Bookkeeping
        # only: nothing below reads it.
        if len(cands) == 1:
            decision = ["lowest energy"]
        elif method == "tolerance":
            decision = [f"tie band ({len(cands)} states within {epsilon:g} Eh of the lowest)"]
        else:
            decision = [f"tie band ({len(cands)} states share the lowest {method} to {prec} decimals)"]
        if len(valid) < len(valid_all):
            decision[0] += f" (dev_max={dev_max:g} left {len(valid)} of {len(valid_all)} states)"

        # --- AF override (unchanged logic, but parameters configurable) --------------
        if len(cands) == 1:
            best_idx, _best_val = cands[0]
            if effective_dev(best_idx) >= DEV_HIGH:
                extra = []
                for i, f in valid:
                    if i == best_idx or not entry_is_bs(i):
                        continue
                    d = effective_dev(i)
                    if d >= DEV_HIGH and abs(d - effective_dev(best_idx)) <= DEV_SIMILARITY and (f - min_raw) <= EPS_AF + 1e-12:
                        extra.append((i, f))
                if extra:
                    cands = cands + extra  # unify flow below
                    decision.append(f"AF override (+{len(extra)} BS states as contaminated as the lowest, within {EPS_AF:g} Eh)")

        # --- Clean override: pull in cleaner candidates that are close in energy ----
        # It acts only when the lowest state is itself spin-contaminated
        # (q_best > clean_quality_good). q is the distance of <S2> from the value
        # the determinant should have: S(S+1) for a pure state, Ms(Ms+1) + N for
        # a broken-symmetry BS(M,N) determinant (hence |dev - N|). A lowest state
        # within clean_quality_good of that value has no contamination to correct.
        # Pulling cleaner states in anyway let the tie-break below (spin quality
        # before energy) trade up to the whole window (2 mEh = 1.25 kcal/mol) for
        # a <S2> difference of a few hundredths, which says nothing about which
        # spin state is lower, and changed the reported spin state.
        q_best = float("inf")
        if len(cands) == 1:
            best_idx, _ = cands[0]
            q_best = (abs(effective_dev(best_idx) - bs_pair_count(best_idx))
                      if entry_is_bs(best_idx) else effective_dev(best_idx))
        if len(cands) == 1 and q_best > CLEAN_Q_GOOD + 1e-9:
            extra = []
            for i, f in valid:
                if i == best_idx:
                    continue
                if (f - min_raw) <= CLEAN_OVERRIDE_H + 1e-12:
                    q_i = (abs(effective_dev(i) - bs_pair_count(i))
                           if entry_is_bs(i) else effective_dev(i))
                    if ((q_best - q_i) >= CLEAN_Q_IMPROVE) or (q_i <= CLEAN_Q_GOOD):
                        if (i, f) not in cands:
                            extra.append((i, f))
            if extra:
                cands = cands + extra
                decision.append(f"clean override (+{len(extra)} spin-cleaner states within {CLEAN_OVERRIDE_H:g} Eh)")

        # ----------------------- tie-breaking (single flow) ------------------------
        min_fspe_index: Optional[int] = None
        min_fspe_value: Optional[float] = None

        if len(cands) == 1:
            min_fspe_index, min_fspe_value = cands[0]
        elif cands:
            # reclassify pseudo-CS BS to non-BS
            raw_bs = [(i, f) for i, f in cands if entry_is_bs(i)]
            raw_nb = [(i, f) for i, f in cands if not entry_is_bs(i)]
            nb_cands = raw_nb + [(i, f) for i, f in raw_bs if is_pseudo_closed_shell(i)]
            bs_cands = [(i, f) for i, f in raw_bs if not is_pseudo_closed_shell(i)]

            # scores
            def score_nb(i: int):
                # prefer smaller deviation; prefer genuine non-BS over pseudo (flag 0 < 1)
                pseudo_flag = 1 if is_pseudo_closed_shell(i) else 0
                return (effective_dev(i), pseudo_flag, i)

            def score_bs(i: int):
                # deviation-prior then mismatch then index
                mis = bs_mismatch(i)
                return (mis > DEV_MATCH_WINDOW, mis, effective_dev(i), i)

            # regime check
            def _min_eff_dev(pairs):
                vals = [effective_dev(i) for i, _ in pairs]
                return min(vals) if vals else float("inf")

            min_dev_bs = _min_eff_dev(bs_cands)
            min_dev_nb = _min_eff_dev(nb_cands)

            if bs_cands and nb_cands:
                # A) non-BS clearly cleaner and not high-contamination → pick best non-BS candidate
                if (min_dev_nb + DEV_GOOD_MARGIN < min_dev_bs) and (min_dev_nb < DEV_HIGH):
                    pick = min(nb_cands, key=lambda p: score_nb(p[0]))
                    decision.append("pure before BS (the pure state is clearly cleaner)")
                # B) similar in quality and both high → pick the BS candidate with the better mismatch score
                elif (abs(min_dev_nb - min_dev_bs) <= DEV_SIMILARITY) and (min_dev_nb > DEV_HIGH) and (min_dev_bs > DEV_HIGH):
                    pick = min(bs_cands, key=lambda p: score_bs(p[0]))
                    decision.append("BS pair match (pure and BS states equally contaminated)")
                # C) Fallback → combine, prefer cleaner (non-BS first), then Dev, then Index
                else:
                    def fallback_score(i: int):
                        return (1 if entry_is_bs(i) else 0, effective_dev(i), i)
                    pick = min(cands, key=lambda p: fallback_score(p[0]))
                    decision.append("pure before BS, then smaller <S2> deviation")
            elif bs_cands:
                pick = min(bs_cands, key=lambda p: score_bs(p[0]))
                decision.append("BS pair match")
            else:
                pick = min(nb_cands, key=lambda p: score_nb(p[0]))
                decision.append("smaller <S2> deviation")

            min_fspe_index, min_fspe_value = pick

        # ----------------------- clean-bias before energy-bias ---------------------
        def _qual_metric(i: int) -> float:
            # spin cleanliness: smaller is better
            return bs_mismatch(i) if entry_is_bs(i) else effective_dev(i)

        if (min_fspe_index is not None) and cands:
            pick_i = min_fspe_index
            pick_E = energies_by_idx.get(pick_i, float("inf"))
            pick_Q = _qual_metric(pick_i)

            # 1) Clean-Bias: if E is close, take the clearly cleaner one
            for j, _ in cands:
                if j == pick_i:
                    continue
                Ej = energies_by_idx.get(j, float("inf"))
                Qj = _qual_metric(j)
                energy_close = abs(Ej - pick_E) <= CLEAN_BIAS_H
                if energy_close and (pick_Q - Qj) >= QUAL_BIAS_WIN:
                    pick_i, pick_E, pick_Q = j, Ej, Qj
            if pick_i != min_fspe_index:
                decision.append(f"clean bias (cleaner state within {CLEAN_BIAS_H:g} Eh)")
            _before_energy_bias = pick_i

            # 2) Energy bias (only when quality is practically identical)
            for j, _ in cands:
                if j == pick_i:
                    continue
                Ej = energies_by_idx.get(j, float("inf"))
                Qj = _qual_metric(j)
                close_in_quality = abs(Qj - pick_Q) <= MIS_BIAS
                close_in_energy  = abs(Ej - pick_E) <= E_BIAS_H
                if close_in_quality and close_in_energy and Ej < pick_E:
                    pick_i, pick_E, pick_Q = j, Ej, Qj
            if pick_i != _before_energy_bias:
                decision.append(f"energy bias (lower state of equal spin quality within {E_BIAS_H:g} Eh)")

            min_fspe_index = pick_i
            min_fspe_value = pick_E

        # ----------------------- spin contamination override -----------------------
        # Measured with the same spin quality as the rules above (_qual_metric),
        # not with ORCA's raw deviation. ORCA prints <S2> - S(S+1) with S = Ms of
        # the determinant, i.e. S = (M-N)/2 for BrokenSym M,N. A genuine BS
        # determinant with M alpha and N beta magnetic electrons on separate sites
        # has <S2> = Ms(Ms+1) + N = S_HS(S_HS+1) - 4*S_A*S_B (Noodleman 1981;
        # Yamaguchi), so its deviation is about N by construction, not
        # contamination: an open-shell singlet BS(1,1) has <S2> close to 1. With
        # the raw deviation such a state was replaced by a pure state of higher
        # energy. For pure states _qual_metric is the raw deviation, unchanged.
        if min_fspe_index is not None:
            base_dev = _qual_metric(min_fspe_index)
            # A BS run that collapsed onto a closed-shell-like determinant (raw
            # deviation near 0) is spin-pure although |dev - N| is about N, so the
            # trigger takes the nearer of the two references (Fable review M1).
            base_dev = min(base_dev, effective_dev(min_fspe_index))
            if (base_dev is not None) and (base_dev >= SPIN_BIAS_TRIGGER):
                base_E = energies_by_idx.get(min_fspe_index, float("inf"))
                fallback_idx = min_fspe_index
                fallback_E = base_E
                best_tuple: Optional[tuple[float, float, int]] = None  # (quality, energy, idx)
                for idx, energy in valid_all:
                    if idx == min_fspe_index:
                        continue
                    if abs(energy - base_E) > SPIN_BIAS_WINDOW + 1e-12:
                        continue
                    cand_dev = _qual_metric(idx)
                    if not cand_dev < float("inf"):
                        continue
                    if (base_dev - cand_dev) < SPIN_BIAS_GAIN:
                        continue
                    cand_tuple = (cand_dev, energy, idx)
                    if (best_tuple is None) or (cand_tuple < best_tuple):
                        best_tuple = cand_tuple
                if best_tuple is not None:
                    best_dev, best_energy, best_idx = best_tuple
                    _info(
                        "OCCUPIER spin-contamination bias: replacing index %s (spin quality %.4f) with %s (spin quality %.4f, ΔE %.6f)",
                        fallback_idx,
                        base_dev,
                        best_idx,
                        best_dev,
                        best_energy - base_E,
                    )
                    min_fspe_index = best_idx
                    min_fspe_value = best_energy
                    decision.append(f"spin-contamination override (within {SPIN_BIAS_WINDOW:g} Eh)")

        # ----------------------- BS(M,k) pair preference override ------------------
        if min_fspe_index is not None and SPIN_PAIR_WINDOW > 0 and SPIN_PAIR_DEV > 0:
            base_energy = energies_by_idx.get(min_fspe_index, float("inf"))
            base_pair = bs_pair_count(min_fspe_index)
            base_dev = effective_dev(min_fspe_index)
            base_mismatch = float("inf")
            if base_pair in (1, 2) and base_dev < float("inf"):
                base_mismatch = abs(base_dev - base_pair)

            best_tuple: Optional[tuple[float, float, int]] = None
            for idx, energy in valid_all:
                bs_count = bs_pair_count(idx)
                if bs_count not in (1, 2):
                    continue
                if abs(energy - base_energy) > SPIN_PAIR_WINDOW + 1e-12:
                    continue
                dev = effective_dev(idx)
                if not dev < float("inf"):
                    continue
                mismatch = abs(dev - bs_count)
                if mismatch > SPIN_PAIR_DEV:
                    continue
                cand = (mismatch, energy, idx)
                if best_tuple is None or cand < best_tuple:
                    best_tuple = cand

            if best_tuple is not None:
                best_mismatch, best_energy, best_idx = best_tuple
                improvement = base_mismatch - best_mismatch
                needs_switch = (
                    (base_pair not in (1, 2))
                    or (base_mismatch > SPIN_PAIR_DEV)
                    or (improvement >= SPIN_PAIR_GAIN)
                )
                if needs_switch and min_fspe_index != best_idx:
                    _info(
                        "OCCUPIER BS pair bias: switching preferred index %s (pair=%s, dev=%.4f) -> %s (pair=%s, dev=%.4f, ΔE %.6f)",
                        min_fspe_index,
                        base_pair,
                        base_dev if base_dev < float("inf") else float("nan"),
                        best_idx,
                        bs_pair_count(best_idx),
                        effective_dev(best_idx),
                        best_energy - base_energy,
                    )
                    min_fspe_index = best_idx
                    min_fspe_value = best_energy
                    decision.append(f"BS-pair preference (within {SPIN_PAIR_WINDOW:g} Eh)")

        return min_fspe_index, min_fspe_value, decision

    min_fspe_index, min_fspe_value, decision = _select(valid_all)
    energies_by_idx = {i: f for i, f in valid_all}

    # ----------------------- information only (nothing below selects) ----------
    k_b_ha_per_k = 3.166811563e-6  # Boltzmann constant in Hartree/K
    temperature = _parse_temperature()
    # E mode compares electronic energies; ORCA's G (G mode) already carries
    # S(el) = R ln(2S+1). Shown is -T*S_el per state and whether the same
    # selection on E - T*S_el would pick another state.
    t_s_el: dict[int, float] = {}
    entropy_winner: Optional[int] = None
    if not use_gibbs:
        for entry in sequence:
            g = spin_multiplicity_of(entry)
            if g is not None:
                t_s_el[entry["index"]] = k_b_ha_per_k * temperature * math.log(g)
        if min_fspe_index is not None and len(t_s_el) == len(sequence):
            shifted = [(i, f - t_s_el[i]) for i, f in valid_all]
            entropy_winner = _select(shifted, quiet=True)[0]
    # G mode: ORCA drops an imaginary mode from the thermochemistry, so the G of
    # a state that has one lacks that mode's term (about 0.5-2 kcal/mol).
    imag_by_idx: dict[int, list[float]] = {}
    if use_gibbs:
        from delfin.imag import collect_imaginary_modes

        for idx, _f in valid_all:
            path = Path(file_for_index(idx))
            if path.exists():
                # None (cut-off block) gives no hint: unknown, not a minimum
                modes = [freq for _mode, freq in collect_imaginary_modes(str(path)) or ()]
                if modes:
                    imag_by_idx[idx] = modes
    imag_hints: list[str] = []
    if min_fspe_index is not None and imag_by_idx:
        win_e = energies_by_idx[min_fspe_index]
        near = [i for i, f in valid_all
                if i != min_fspe_index and abs(f - win_e) * HARTREE_TO_KCAL_MOL <= 1.0]
        for i in near:
            gap = f"{abs(energies_by_idx[i] - win_e) * HARTREE_TO_KCAL_MOL:.2f} kcal/mol"
            for marked in (i, min_fspe_index):
                if marked not in imag_by_idx:
                    continue
                mode = f"an imaginary mode ({imag_by_idx[marked][0]:.0f} cm-1)"
                if marked == i:
                    where = f"state ({i}) has {mode} and lies {gap} from the winner"
                else:
                    where = f"the winner ({marked}) has {mode} and state ({i}) lies {gap} from it"
                imag_hints.append(
                    f"{where}; G lacks that mode's term (about 0.5-2 kcal/mol), "
                    f"so at a true minimum the order may differ")

    # ----------------------- Boltzmann distribution ----------------------------
    boltzmann_weights: dict[int, float] = {}
    boltzmann_warning = ""
    boltzmann_context = ""
    kbt = k_b_ha_per_k * temperature
    if kbt > 0 and valid_all:
        min_energy = min(f for _, f in valid_all)
        raw_weights = [(i, math.exp(-(f - min_energy) / kbt)) for i, f in valid_all]
        total_w = sum(w for _, w in raw_weights)
        if total_w > 0 and math.isfinite(total_w):
            boltzmann_weights = {i: w / total_w for i, w in raw_weights if math.isfinite(w)}
    if boltzmann_weights:
        if use_gibbs:
            boltzmann_context = "Compared by Gibbs free energy (OCCUPIER_compare=G); Boltzmann weights follow from it."
        else:
            boltzmann_context = "Electronic Energy Boltzmann Approximation (uses FINAL SINGLE POINT ENERGY)."
            boltzmann_warning = (
                "WARNING: Boltzmann weights use FINAL SINGLE POINT ENERGY (coarse approximation). "
                "Set OCCUPIER_compare=G to compare Gibbs free energies instead."
            )

    if occ_method == "auto" and min_fspe_index is not None:
        try:
            delta_value = infer_species_delta()
            preferred_entry = next(
                (
                    entry
                    for entry in sequence
                    if str(entry.get("index")) == str(min_fspe_index)
                ),
                None,
            )
            parity_hint = infer_parity_from_m(
                preferred_entry.get("m") if preferred_entry else None,
                "even" if is_even else "odd",
            )
            m_val = preferred_entry.get("m") if preferred_entry else None
            bs_val = preferred_entry.get("BS") if preferred_entry else None
            record_auto_preference(
                parity_hint or ("even" if is_even else "odd"),
                min_fspe_index,
                delta_value,
                m_value=m_val,
                bs_value=bs_val,
                populated=_thermally_populated(sequence, boltzmann_weights),
            )
        except Exception as exc:  # noqa: BLE001
            logger.debug("[occupier_auto] Failed to record preference: %s", exc)

    # ----------------------- printing helpers ----------------------------------
    def fmt_display(x: Optional[float]) -> str:
        if x is None: return "N/A"
        return f"{x:.{prec}f}" if method == 'rounding' else fmt_truncate(x, prec)

    # Energies: 6 decimals of Eh (more if occupier_precision asks for more), so
    # the 0.5 mEh tie band is readable; dE is the gap to the lowest state.
    energy_decimals = max(6, prec)
    lowest_energy = min(f for _, f in valid_all)

    def fmt_energy(x: float) -> str:
        return f"{x:.{energy_decimals}f}"

    def fmt_de(x: float) -> str:
        return f"dE = {(x - lowest_energy) * HARTREE_TO_KCAL_MOL:5.2f} kcal/mol"

    def _kv(label: str, value: str, width: int = 32) -> str:
        """Key/value helper with bounded padding so the colon stays nearby."""
        if len(label) >= width:
            return f"{label}: {value}"
        return f"{label:<{width}}: {value}"

    delim_col = max(36, len(energy_label) + 2)

    def _kv(label: str, value: str, delim: str = ":", width: int = delim_col) -> str:
        """Key/value helper with shared delimiter position (matches energy line)."""
        if len(label) >= width:
            return f"{label} {delim} {value}" if delim == "=" else f"{label}{delim} {value}"
        pad = width - len(label)
        if delim == "=":
            return f"{label}{' ' * pad}= {value}"
        return f"{label}{' ' * pad}: {value}"

    def _unpaired_counts(entry: dict) -> tuple[Optional[int], Optional[int], str]:
        """Return (alpha, beta, source_tag) for the entry."""
        bs_token = str(entry.get("BS") or "").strip()
        if bs_token:
            try:
                m_val, n_val = [int(tok) for tok in bs_token.split(",", 1)]
                return max(m_val, 0), max(n_val, 0), "BS"
            except Exception:
                pass
        try:
            m_val = int(entry.get("m"))
            if m_val >= 1:
                return max(m_val - 1, 0), 0, "m"
        except Exception:
            pass
        return None, None, ""

    fspe_lines = ""
    for entry, fspe in zip(sequence, fspe_values):
        idx = entry["index"]
        multiplicity = entry["m"]
        bs = entry.get("BS", "")
        is_bs_flag = bool(bs)

        fspe_value = (f"{fmt_energy(fspe)} (H)   {fmt_de(fspe)}") if fspe is not None else "Not a valid value"
        dev_txt = fmt_display(get_dev(idx))
        mark = " <-- PREFERRED VALUE" if (min_fspe_index is not None and idx == min_fspe_index) else ""
        bs_line = f", BrokenSym {bs}" if bs else ""

        fspe_lines += _kv(f"{energy_label} ({idx})", f"{fspe_value}{mark}", delim="=") + "\n"
        fspe_lines += f"multiplicity {multiplicity}{bs_line}\n"
        fspe_lines += _kv("Spin Contamination (⟨S²⟩ - S(S+1))", dev_txt) + "\n"
        coupled = spin_coupled_note(get_dev(idx), entry_mult(idx), is_bs_flag)
        if coupled:
            fspe_lines += f"  {coupled}\n"
            if idx == min_fspe_index:
                logger.warning("OCCUPIER: the preferred state (%s) %s", idx, coupled)
        alpha_cnt, beta_cnt, src_tag = _unpaired_counts(entry)
        if is_bs_flag:
            j3_val = get_j3(idx, True)
            j3_str = "N/A" if j3_val is None else f"{j3_val:.2f} cm⁻¹"
            fspe_lines += _kv("J(Yamaguchi)", j3_str) + "\n"
        if alpha_cnt is not None and beta_cnt is not None:
            fspe_lines += _kv("Unpaired e⁻ (α|β-spin)", f"{alpha_cnt:2d} | {beta_cnt:<2d}") + "\n"
        if boltzmann_weights:
            w = boltzmann_weights.get(idx)
            weight_str = "N/A" if w is None else f"{w * 100:.2f} %"
            fspe_lines += _kv(f"Boltzmann weight @ {temperature:.2f} K", weight_str) + "\n"
        # Information lines: nothing reads them back for the selection.
        if is_bs_flag and fspe is not None:
            projection = ap_projection_shift(file_for_index(idx))
            if projection is not None:
                scheme, shift = projection
                scheme_txt = f"APMethod {scheme} = {AP_SCHEMES[scheme]}"
                if shift is None:
                    unproj = f"N/A (the value above is projected, {scheme_txt})"
                else:
                    unproj = (f"{fmt_energy(fspe - shift)} (H)   (the value above is projected, "
                              f"{scheme_txt}: {shift * HARTREE_TO_KCAL_MOL:+.2f} kcal/mol)")
                fspe_lines += _kv("Without spin projection", unproj, delim="=") + "\n"
        if idx in t_s_el:
            g = spin_multiplicity_of(entry)
            ts_txt = (f"{(-t_s_el[idx] or 0.0) * HARTREE_TO_KCAL_MOL:5.2f} kcal/mol "
                      f"(2S+1 = {g} at {temperature:.2f} K; information, not compared)")
            if (idx == min_fspe_index and entropy_winner is not None
                    and entropy_winner != min_fspe_index):
                ts_txt += f"; would differ with electronic entropy: ({entropy_winner})"
            fspe_lines += _kv("-T*S_el", ts_txt) + "\n"
        if idx in imag_by_idx:
            modes_txt = ", ".join(f"{freq:.0f}" for freq in imag_by_idx[idx])
            fspe_lines += _kv("Imaginary mode", f"imag. mode accepted: {modes_txt} cm-1 "
                              f"(G has no term for it)") + "\n"
        fspe_lines += "----------------------------------------------------------------\n"

    # ----------------------- method line / metals block ------------------------
    include_freq = (freq_flag == 'FREQ')
    pal = config.get('PAL', '')

    method_str = None
    metal_basis_from_inp = None
    prefer_idx = (min_fspe_index if min_fspe_index is not None else 1)
    inp_pref = _inp_for_index(prefer_idx) or _inp_for_index(1)

    if inp_pref:
        parsed = _parse_method_from_inp(inp_pref, pal, include_freq)
        if parsed: method_str = parsed
        metal_basis_from_inp = _parse_metal_basis_from_inp(inp_pref)

    if not method_str:
        method_str = method_line_from_control(include_freq)

    metal_basis_print = metal_basis_from_inp or metal_basisset_rep_ctl or ""
    if not metals:
        metal_basis_print = ""

    lowest_str = f"{fmt_energy(min_fspe_value)} (H)" if min_fspe_value is not None else "No valid FSPE values found"
    spin_note = (
        "NOTE: Check spin contamination; unrestricted and BS solutions may describe the same state, "
        "so mixing them in a Boltzmann distribution can be invalid."
    )
    info_block = ""
    if boltzmann_context:
        info_block += f"{boltzmann_context}\n"
    if boltzmann_warning:
        info_block += f"{boltzmann_warning}\n"
    info_block += f"{spin_note}\n"
    source_note = _sequence_source_note(config, sequence, is_even)
    if source_note:
        info_block += f"{source_note}\n"
    warning_block = f"{info_block}\n" if info_block else "\n\n"

    decided = " -> ".join(decision) if min_fspe_index is not None else "no preferred state"
    if min_fspe_index is not None:
        if energies_by_idx.get(min_fspe_index) == lowest_energy:
            if len(decision) > 1:
                decided += "; the winner is the lowest state"
        else:
            decided += (
                f"; the winner lies {(min_fspe_value - lowest_energy) * HARTREE_TO_KCAL_MOL:.2f} "
                f"kcal/mol above the lowest state"
            )

    notes_after_decision = ""
    if entropy_winner is not None and entropy_winner != min_fspe_index:
        notes_after_decision += (
            f"(Electronic entropy: with -T*S_el added, the same rules would pick state "
            f"({entropy_winner}); this E mode compares electronic energies only, "
            f"OCCUPIER_compare=G includes the term)\n")
    for hint in imag_hints:
        notes_after_decision += f"(Hint: {hint})\n"

    # ----------------------- write report --------------------------------------
    banner = build_occupier_banner(header_indent=6, info_indent=6)

    with open('OCCUPIER.txt', 'w', encoding='utf-8') as file:
        file.write(
            f"{banner}\n\n"
            f"{method_str}\n"
            f"        {', '.join(metals)} {metal_basis_print}\n\n"
            f"Charge: {charge}\n"
            f"-------------\n"
            f"{fspe_lines}\n"
            f"{_configuration_survey(outcomes)}\n"
            f"{warning_block}"
            f"TOTAL RUN TIME: {duration_format}\n\n"
            f"{lowest_label} {lowest_str}\n\n"
            f"(Decided by: {decided})\n"
            f"{notes_after_decision}"
            f"(Selection: {method}, APmethod {ap_str}, precision={prec}, epsilon={epsilon if method=='tolerance' else 'n/a'})\n"
            f"(Energy-bias: energy_bias_window_h={E_BIAS_H}, mismatch_bias_window={MIS_BIAS} -> prefer lower E only when qualities are similar)\n"
            f"(Clean-bias: clean_bias_window_h={CLEAN_BIAS_H}, quality_bias_window={QUAL_BIAS_WIN} -> prefer cleaner when energies are close)\n"
            f"(Clean-override: clean_override_window_h={CLEAN_OVERRIDE_H}, clean_quality_improvement={CLEAN_Q_IMPROVE}, clean_quality_good={CLEAN_Q_GOOD})\n"
            f"(Spin-bias: spin_bias_energy_window_h={SPIN_BIAS_WINDOW}, spin_bias_min_gain={SPIN_BIAS_GAIN}, spin_bias_trigger_dev={SPIN_BIAS_TRIGGER})\n"
            f"(BS-pair bias: spin_pair_bias_window_h={SPIN_PAIR_WINDOW}, spin_pair_bias_dev_window={SPIN_PAIR_DEV}, spin_pair_bias_min_gain={SPIN_PAIR_GAIN})\n"
            f"(Preferred Index: {min_fspe_index if min_fspe_index is not None else 'N/A'})\n"
            f"(Electron number: {parity})\n"
        )
