"""Scientific-correctness critic for finished ORCA calculations.

A *result* can be numerically "done" (ORCA TERMINATED NORMALLY) yet
scientifically wrong: an optimisation that landed on a saddle point
(imaginary frequencies), a broken-symmetry/radical run with heavy spin
contamination, an SCF that never converged, a transition-state search
with the wrong number of imaginary modes. Trusting those numbers is the
expensive failure mode for a chemistry agent.

This module is the agent's **correctness gate**: a read-only scan that
flags the red flags BEFORE the user trusts the result. It reuses
DELFIN's own parsers (``imag``, ``parser``, ``energies``) rather than
re-implementing output parsing — the agent learns from DELFIN, it does
not rebuild it. Model-agnostic, deterministic, never raises.

Each flag is an ontology :class:`~delfin.ontology.core.rules.Finding`
(rule, severity, reason, evidence) — there is no second finding type —
and every finding carries the values its verdict was made from
(``evidence``). The gate's own report and :func:`worst_level` keep the
public verdict words (``ok`` / ``warn`` / ``error``) byte-identical; the
ontology severity vocabulary (``ok`` / ``warning`` / ``error``) is what
the findings themselves carry. :data:`RESULT_RULES` describes each check
as an ontology :class:`~delfin.ontology.core.rules.Rule`, and
:func:`apply_result_rules` runs those rules through the core's
``run_rule`` engine, so a caller asking the registry which checks apply
gets the same answer the gate gives (docs/ONTOLOGY.md, step 3).

The critic NEVER edits anything and NEVER weakens convergence — it only
reports. Acting on a flag (re-running tighter, reviewing the method) is
a separate, human-confirmed decision.
"""

from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path

from delfin.ontology.core.rules import (
    ERROR,
    OK,
    WARNING,
    Finding,
    Rule,
    ok,
    run_rule,
    worst as ontology_worst,
)


# Spin-contamination deviation thresholds (|<S^2> - S(S+1)|).
_SPIN_WARN = 0.10
_SPIN_ERROR = 1.0
# Imaginary modes with magnitude below this are usually numerical noise
# (low-frequency rotations / soft modes), not a real saddle point.
_IMAG_NOISE_CM = 50.0


#: The gate's public verdict words mapped onto the ontology severities
#: (docs/ONTOLOGY.md E3) and back. Reports and :func:`worst_level` keep
#: answering with the words the agent and the dashboards already see; the
#: findings themselves are ontology Findings.
_LEVEL_TO_SEVERITY = {"ok": OK, "warn": WARNING, "error": ERROR}
_SEVERITY_TO_LEVEL = {OK: "ok", WARNING: "warn", ERROR: "error"}

#: Report icons per severity; "warn" stays mapped for callers holding the
#: gate's public word instead of the severity.
_ICON = {OK: "✅", WARNING: "⚠️", ERROR: "❌", "warn": "⚠️"}


def _finding(level: str, code: str, message: str,
             evidence: tuple = ()) -> Finding:
    """Build one ontology Finding from the gate's (level, code, message).

    ``level`` is the gate's word ("ok"/"warn"/"error") and maps onto the
    ontology severity. Every finding the gate emits carries non-empty
    ``evidence``: the values the verdict was made from, so a reader can
    check the rule rather than trust it.
    """
    return Finding(code, _LEVEL_TO_SEVERITY[level], message, tuple(evidence))


def finding_level(finding: Finding) -> str:
    """The gate's verdict word ("ok"/"warn"/"error") for a Finding."""
    return _SEVERITY_TO_LEVEL.get(finding.severity, finding.severity)


def _icon(severity: str) -> str:
    return _ICON.get(severity, "•")


def finding_text(finding: Finding) -> str:
    """The line the gate shows for a finding: icon plus reason.

    The report and the evidence messages both render findings with this,
    so the words a user sees stay one wording.
    """
    return f"{_icon(finding.severity)} {finding.reason}"


def _read(out_path: Path, limit: int = 2_000_000) -> str:
    try:
        return out_path.read_text(encoding="utf-8", errors="replace")[:limit]
    except Exception:
        return ""


def _job_kind(content: str) -> set[str]:
    """Detect what the calculation intended, from ORCA's own echo."""
    low = content.lower()
    kinds: set[str] = set()
    if "geometry optimization cycle" in low or "*** optimization run ***" in low:
        kinds.add("opt")
    if "vibrational frequencies" in low:
        kinds.add("freq")
    # Transition-state search markers (input echo / driver banner).
    if "optts" in low or "transition state" in low or "ts optimization" in low:
        kinds.add("ts")
    return kinds


def _check_termination(content: str) -> list[Finding]:
    out: list[Finding] = []
    if "ORCA TERMINATED NORMALLY" in content:
        out.append(_finding(
            "ok", "termination", "ORCA terminated normally.",
            (("marker", "ORCA TERMINATED NORMALLY"), ("found", True))))
    else:
        out.append(_finding(
            "error", "no-termination",
            "No 'ORCA TERMINATED NORMALLY' — the run did not finish cleanly; "
            "any numbers below may be from an incomplete calculation.",
            (("marker", "ORCA TERMINATED NORMALLY"), ("found", False))))
    if "SCF NOT CONVERGED" in content or "SCF not converged" in content:
        out.append(_finding(
            "error", "scf-not-converged",
            "SCF did not converge — the wavefunction is not valid; do NOT "
            "trust energies/properties. Investigate the method, not the "
            "convergence thresholds.",
            (("marker", "SCF NOT CONVERGED"), ("found", True))))
    elif _has_soft_scf_warning(content):
        marker = ("SCF iterations did not converge"
                  if "SCF iterations did not converge" in content
                  else "The SCF procedure does not converge")
        out.append(_finding(
            "warn", "scf-not-fully-converged",
            "SCF did not fully converge (soft warning in the output) — the "
            "run may still report itself green; treat energies/properties "
            "with caution. Loosening convergence thresholds is not the fix; "
            "reconsider the method or SCF settings.",
            (("marker", marker), ("found", True))))
    return out


def _has_soft_scf_warning(content: str) -> bool:
    """A soft SCF-convergence warning, in DELFIN's own wording.

    Reuses the phrasing delfin/api.py:516 already classifies as an
    SCF-convergence failure ("SCF iterations did not converge") — no new
    vocabulary of our own. Excludes the hard failure already handled
    above; ORCA never prints both for the same SCF block, and when it
    does the hard error wins.
    """
    return ("SCF iterations did not converge" in content
            or "The SCF procedure does not converge" in content)


def _check_geometry(content: str, kinds: set[str]) -> list[Finding]:
    if "opt" not in kinds:
        return []
    low = content.lower()
    converged = ("the optimization has converged" in low
                 or "optimization converged" in low or "hurray" in low)
    if converged:
        findings = [_finding(
            "ok", "geom-converged",
            "Geometry optimization converged.",
            (("banner_found", True), ("kinds", ",".join(sorted(kinds)))))]
        # Wave-10/s1: a converged optimization WITHOUT a frequency
        # calculation has not confirmed its structure to be a minimum.
        # The freq check below only runs when a freq block exists, so
        # without this the run scored a clean 'ok' on the geometry.
        if "freq" not in kinds:
            findings.append(_finding(
                "warn", "opt-no-freq",
                "Optimization converged but no frequencies were computed — "
                "the structure is not confirmed to be a stationary point "
                "(minimum). Run a Freq calculation on this geometry.",
                (("kinds", ",".join(sorted(kinds))), ("freq_seen", False))))
        return findings
    return [_finding(
        "warn", "geom-not-converged",
        "Optimization run detected but no convergence banner found — the "
        "geometry may not be a true stationary point yet.",
        (("banner_found", False), ("kinds", ",".join(sorted(kinds)))))]


def _check_frequencies(out_path: Path, kinds: set[str]) -> list[Finding]:
    if "freq" not in kinds:
        return []
    try:
        from delfin.imag import collect_imaginary_modes
        modes = collect_imaginary_modes(str(out_path)) or []
    except Exception:
        return []
    n = len(modes)
    if n == 0:
        if "ts" in kinds:
            return [_finding(
                "warn", "ts-no-imag",
                "Transition-state search but NO imaginary frequency — this is "
                "not a first-order saddle point; the TS was not located.",
                (("n_imag", 0), ("kinds", ",".join(sorted(kinds)))))]
        return [_finding("ok", "no-imag",
                         "No imaginary frequencies — a genuine minimum.",
                         (("n_imag", 0),))]
    worst = min(f for _i, f in modes)        # most negative
    small = abs(worst) < _IMAG_NOISE_CM
    if "ts" in kinds:
        if n == 1:
            return [_finding("ok", "ts-one-imag",
                             f"Exactly one imaginary mode ({worst:.0f} cm^-1) — "
                             f"correct for a transition state.",
                             (("n_imag", n), ("worst_cm", worst)))]
        return [_finding(
            "error", "ts-many-imag",
            f"{n} imaginary modes ({worst:.0f} cm^-1 worst) — a transition "
            f"state must have exactly one; this is a higher-order saddle.",
            (("n_imag", n), ("worst_cm", worst)))]
    # Intended (or assumed) minimum with imaginary modes present.
    level = "warn" if small else "error"
    noise = (" (small magnitude — likely numerical: try a finer integration "
             "grid or tighter opt, not looser convergence)" if small else "")
    return [_finding(
        level, "min-has-imag",
        f"{n} imaginary frequency(ies) ({worst:.0f} cm^-1 worst) on a "
        f"structure expected to be a minimum — it is a saddle point, not a "
        f"true minimum{noise}.",
        (("n_imag", n), ("worst_cm", worst),
         ("noise_threshold_cm", _IMAG_NOISE_CM)))]


def _check_spin(out_path: Path) -> list[Finding]:
    try:
        from delfin.parser import extract_last_uhf_deviation
        dev = extract_last_uhf_deviation(str(out_path))
    except Exception:
        return []
    if dev is None:
        return []
    dev = abs(dev)
    ev = (("s2_deviation", round(dev, 4)), ("warn_threshold", _SPIN_WARN),
          ("error_threshold", _SPIN_ERROR))
    if dev >= _SPIN_ERROR:
        return [_finding(
            "error", "spin-contamination",
            f"Severe spin contamination (<S^2> deviation {dev:.2f}) — the "
            f"UHF/UKS state is heavily mixed; energies are unreliable. "
            f"Reconsider the spin state / broken-symmetry setup.", ev)]
    if dev >= _SPIN_WARN:
        return [_finding(
            "warn", "spin-contamination",
            f"Notable spin contamination (<S^2> deviation {dev:.2f}) — check "
            f"the multiplicity and whether the radical character is physical.",
            ev)]
    return [_finding("ok", "spin-clean",
                     f"Spin contamination negligible (<S^2> deviation {dev:.2f}).",
                     ev)]


def _check_energy(out_path: Path) -> list[Finding]:
    try:
        from delfin.energies import find_electronic_energy
        from delfin import orca_read
        reading = None
        try:
            reading = orca_read.read(str(out_path.parent), out_path.stem,
                                     orca_read.Quantity.FINAL_SINGLE_POINT_ENERGY)
        except Exception:
            reading = None
        if reading is not None and reading.value is not None:
            e = reading.value
        else:
            e = find_electronic_energy(str(out_path))
    except Exception:
        return []
    if e is None:
        return []
    ev = (("energy_eh", e),)
    if e >= 0:
        return [_finding(
            "warn", "energy-nonneg",
            f"Final electronic energy is not negative ({e:.6f} Eh) — "
            f"molecular electronic energies should be < 0; suspicious.", ev)]
    return [_finding("ok", "energy-ok",
                     f"Final electronic energy {e:.6f} Eh.", ev)]


def _is_largest_out(out_path: Path) -> bool:
    """True when the critiqued file IS the largest .out in its folder.

    The DELFIN spectra parsers (delfin.api.extract_vibrational_modes /
    extract_excited_states) take a FOLDER and read the LARGEST .out in
    it, while this critic scans ONE file. To never silently parse a
    different file than the one being flagged, the spectra checks run
    only under this condition; otherwise the caller reports a visible
    'spectra-skipped' warning instead.
    """
    folder = out_path.parent
    try:
        outs = list(folder.glob("*.out"))
    except Exception:
        return False
    if not outs:
        return False
    largest = max(outs, key=lambda p: p.stat().st_size)
    return largest == out_path


def _n_atoms(content: str) -> int | None:
    """Atom count from ORCA's echo line ("Number of atoms ... N")."""
    import re as _re
    m = _re.search(r"Number of atoms\s+\.{2,}\s+(\d+)", content)
    return int(m.group(1)) if m else None


def _is_linear(content: str) -> bool:
    """Linear molecule, from ORCA's thermochemistry block (F1, s4).

    Real ORCA output never prints a literal "linear molecule" phrase.
    A linear rotor has a ZERO first rotational constant
    ("Rotational constants in cm-1: 0.000000 A B B"); source: ORCA
    manual 6.1.1 §4.7 thermochemistry output description.
    """
    import re as _re
    m = _re.search(r"Rotational constants in cm-1\s*:?\s*"
                   r"(-?\d+\.\d+)\s+(-?\d+\.\d+)\s+(-?\d+\.\d+)", content)
    if m:
        return float(m.group(1)) == 0.0
    return False


def _check_mode_count(content: str, modes) -> list[Finding]:
    """Real-mode count vs 3N-6 (non-linear) / 3N-5 (linear rotor).

    Source: standard vibrational analysis; ORCA manual 6.1.1 section
    4.6 "Vibrational Frequencies" (3N-6 vibrational normal modes for a
    non-linear molecule). Translational/rotational zero modes (the 6
    or 5 near-0 cm^-1 rows the parser returns) are excluded before
    counting, because the parser returns ALL rows (water fixture:
    9 rows = 6 zeros + 3 real). Linearity comes from the
    thermochemistry block's zero first rotational constant
    (_is_linear, ORCA manual §4.7) — not from a phrase. When the
    thermochemistry block is absent the output is assumed non-linear
    (the common case) and the expectation is 3N-6.
    """
    n = _n_atoms(content)
    if n is None:
        return []
    real = [m for m in modes if abs(m.frequency_cm) > 1.0]
    if not real:
        return []
    linear = _is_linear(content)
    expected = 3 * n - 5 if linear else 3 * n - 6
    if len(real) == expected:
        return []
    return [_finding(
        "error", "freq-count-mismatch",
        f"{len(real)} real vibrational modes for {n} atoms"
        f"{' (linear)' if linear else ''} — expected 3N-{'5' if linear else '6'}"
        f" = {expected}; the Hessian is likely incomplete or the run "
        f"finished partially. Do not trust this spectrum.",
        (("n_atoms", n), ("n_real_modes", len(real)),
         ("expected", expected), ("linear", linear)))]


def _check_ir_intensities(modes) -> list[Finding]:
    """Negative IR intensity is unphysical for an absorption spectrum.

    Beer-Lambert law: the absorption cross-section (and hence the
    integrated intensity in km/mol) is non-negative for an absorption
    spectrum; a negative value means a broken table, a wrong column
    mapping or a corrupted output — not a real spectrum.
    A zero intensity is physical (symmetry-forbidden mode) and is
    reported as an ok-level note, never as a warning or error.
    """
    out: list[Finding] = []
    neg = [m for m in modes if m.ir_intensity is not None and m.ir_intensity < 0]
    for m in neg:
        out.append(_finding(
            "error", "ir-neg-intensity",
            f"Mode {m.mode_index} at {m.frequency_cm:.2f} cm^-1 reports a "
            f"negative IR intensity ({m.ir_intensity:g} km/mol) — "
            f"absorption intensities are physically non-negative "
            f"(Beer-Lambert); the spectrum table is unreliable.",
            (("mode_index", m.mode_index), ("frequency_cm", m.frequency_cm),
             ("ir_intensity", m.ir_intensity))))
    if any(m.ir_intensity == 0.0 for m in modes):
        out.append(_finding(
            "ok", "ir-zero-intensity",
            "At least one mode has zero IR intensity — physical for a "
            "symmetry-forbidden mode.",
            (("n_zero_intensity",
              sum(1 for m in modes if m.ir_intensity == 0.0)),)))
    return out


def _check_ir_imaginary_peaks(content: str, modes) -> list[Finding]:
    """An imaginary mode listed as a spectrum peak is not a physical line.

    ORCA lists imaginary modes with a NEGATIVE frequency in the IR
    table's frequency column (delfin/ir_spectrum.py:95 regex accepts
    them). extract_vibrational_modes fills ``frequency_cm`` from the
    VIBRATIONAL FREQUENCIES block only, so the IR table's frequency
    column is scanned minimally here (QS ruling: first parser for a
    quantity nothing reads). A peak at a negative frequency is not an
    absorption line; reporting it in a spectrum is wrong.
    """
    import re as _re
    ir_re = _re.search(
        r"IR SPECTRUM.*?\n[-=]+\n(.*?)(?:\nThe first frequency|\n\n\n)",
        content, _re.DOTALL,
    )
    if not ir_re:
        return []
    row_re = _re.compile(r"^\s*(\d+):\s+(-?\d+\.\d+)", _re.MULTILINE)
    neg = [(int(m.group(1)), float(m.group(2)))
           for m in row_re.finditer(ir_re.group(1))
           if float(m.group(2)) < -1.0]
    if not neg:
        return []
    worst = min(f for _i, f in neg)
    return [_finding(
        "error", "ir-imaginary-as-peak",
        f"{len(neg)} imaginary mode(s) (down to {worst:.0f} cm^-1) appear "
        f"as IR spectrum peaks — imaginary frequencies are not physical "
        f"absorption lines; exclude them or fix the structure first.",
        (("n_negative_rows", len(neg)), ("worst_cm", worst)))]


def _largest_out_name(out_path: Path) -> str:
    """Name of the largest .out in the critiqued file's folder."""
    try:
        outs = list(out_path.parent.glob("*.out"))
        return max(outs, key=lambda p: p.stat().st_size).name
    except Exception:
        return "(unknown)"


def _s2_is_last_header_column(table_text: str) -> bool:
    """True when the header line that names S^2 ends with it — the
    assumption the per-state read relies on (s17 F2). A header that
    names S^2 before further columns would make numbers[-1]
    misattribute another column, so the caller treats that shape as
    unparsed rather than guessed.
    """
    import re as _re
    for line in table_text.split("\n"):
        if _re.search(r"S\^2\b|S\*\*2\b|S²\b", line) and "State" in line:
            tokens = line.split()
            return bool(tokens) and tokens[-1] in (
                "S^2", "S**2", "S²")
    return True  # no State header line: keep the named-column rule


def _check_uvvis(content: str, out_path: Path) -> list[Finding]:
    """UV-Vis/TDDFT plausibility checks, reusing DELFIN's excited-state
    parser (delfin.api.extract_excited_states).

    Sources: ORCA manual 6.1.1 §5.1 (%tddft nroots — fewer computed
    roots than requested truncate the requested spectrum window) and
    the manual's TDDFT output description for the per-state <S^2>
    column; the deviation diagnostic |<S^2> - S(S+1)| is the same
    scale as the ground-state check above (DELFIN methodology, "Spin
    Contamination and State Selection"). Triplet state labels inside a
    singlet-reference (mult 1) TDDFT table mark spin-flip mixture, not
    singlet absorption; a triplet reference lists them legitimately
    (F2). The per-state <S^2> is read as the LAST numeric column of a
    state row, so real ORCA tables with D**2 X Y Z columns before S^2
    are covered (F3). Two guards hold before any value is attributed:
    (a) the table header must NAME an S^2 column anywhere in the
    header line — an unnamed column is never read (QS ruling s29);
    (b) the read assumes S^2 IS the last column of the row. If the
    header names S^2 but not as the last named column, the rows are
    not attributed and a uv-s2-unparsed warning is emitted instead of
    a guess. Rows whose tokens are not plain numbers (bare "0.",
    negatives, E-notation are fine) make the table unparsable, which
    is reported visibly (uv-s2-unparsed) rather than silently
    skipped (s17 F1). ORCA does not print a per-state <S^2> column by
    default: where the header names none, the check stays silent and
    the ground-state <S^2> (the check above) remains the guard — an
    unnamed last column cannot be attributed (fosc, D**2, X, Y, Z
    look alike) and guessing would flag clean states.
    A reported spectrum must state its broadening width (FWHM) or it
    cannot be compared with experiment — missing width is an ok-level
    note only.
    """
    import re as _re
    findings: list[Finding] = []
    res_valid = False
    try:
        from delfin.api import extract_excited_states
        res = extract_excited_states(str(out_path.parent))
        res_valid = res.error is None and bool(res.transitions)
    except Exception as exc:
        res = None  # s17 F3: keep the name bound; the triplet block
        # below reads res.transitions at function level.
        findings.append(_finding(
            "warn", "uv-parser-error",
            "UV-Vis/TDDFT check could not run (parser error); the "
            "spectrum was NOT verified.",
            (("parser", "extract_excited_states"),
             ("exception", type(exc).__name__))))
    if res_valid:
        # Fewer roots than the user's echoed request.
        m = _re.search(r"Number of roots\s+\.{2,}\s+(\d+)", content)
        if m:
            requested = int(m.group(1))
            if res.n_states < requested:
                findings.append(_finding(
                    "warn", "uv-few-roots",
                    f"{res.n_states} excited states computed but {requested} "
                    f"roots were requested — the requested spectrum range is "
                    f"truncated; raise nroots or state the covered range when "
                    f"reporting this spectrum.",
                    (("n_states", res.n_states), ("requested", requested))))
    # Per-state spin contamination from the table's <S^2> column.
    # The <S^2> column must be NAMED in the table header ("S^2",
    # "S**2", "<S**2>" or "<S^2>"); without a header the value is
    # ambiguous (fosc, D**2, X, Y, Z all look alike) and no check is
    # made — reading an unnamed last column flagged clean states
    # (F3 probe). The header check runs over the WHOLE table text
    # (header rows sit above the dashed separator that bounds the
    # state rows), the state-row scan over the rows only.
    table_m = _re.search(
        r"ABSORPTION SPECTRUM VIA TRANSITION ELECTRIC DIPOLE MOMENTS"
        r"(.*?)(?:\n\n|\Z)", content, _re.DOTALL)
    if not table_m:
        return findings
    table_text = table_m.group(1)
    rows_m = _re.search(r"\n-+\n(.*?)$", table_text, _re.DOTALL)
    # Reference multiplicity from the echo: ideal <S^2> = S(S+1). A
    # triplet reference (mult 3) has ideal 2.0, a singlet 0.0.
    mult_m = _re.search(r"Multiplicity\s+\.{2,}\s+(\d+)", content)
    mult = int(mult_m.group(1)) if mult_m else 1
    ideal = 0.0 if mult == 1 else mult * (mult + 1)  # S(S+1)
    contaminated: list[tuple[str, float]] = []
    unparsable = False
    n_parsed = 0
    if rows_m and _re.search(r"S\^2\b|S\*\*2\b|S²\b", table_text):
        for line in rows_m.group(1).split("\n"):
            lm = _re.match(r"\s*(\S+\s+->\s+\S+)\s+(.+)$", line)
            if not lm:
                continue
            # Float-tolerant split: ORCA prints bare "0." tokens
            # (RX/TY/RZ columns), negatives and E-notation. A token
            # that is not a number means the row shape is not what we
            # assume — treat the whole table as unparsed, never guess.
            try:
                numbers = [float(x) for x in lm.group(2).split()]
            except ValueError:
                unparsable = True
                continue
            # The <S^2> value is read ONLY from a column NAMED S^2 in
            # the header (QS ruling s29), and we assume it IS the last
            # numeric column of the row (ORCA prints it after fosc and
            # the D**2 X Y Z columns). If a future table names S^2
            # before further columns, this read would misattribute —
            # the header is therefore checked for the S^2 token being
            # the last named column below.
            s2 = numbers[-1]
            state = lm.group(1)
            n_parsed += 1
            dev = abs(s2 - ideal)
            if dev >= _SPIN_ERROR or dev >= _SPIN_WARN:
                contaminated.append((state, dev))
        if not contaminated and (unparsable or n_parsed == 0):
            findings.append(_finding(
                "warn", "uv-s2-unparsed",
                "The TDDFT table names an S^2 column but none of its "
                "state rows could be parsed as numbers — the "
                "spin-contamination check could not read them. Check "
                "the table shape manually; the check stays silent "
                "rather than guess.",
                (("n_parsed", n_parsed), ("unparsable", unparsable))))
        elif not contaminated and not _s2_is_last_header_column(table_text):
            findings.append(_finding(
                "warn", "uv-s2-unparsed",
                "The TDDFT table names S^2 but it is not the last "
                "column of the header — the per-state read assumes "
                "S^2 last and would misattribute other columns. "
                "Check the S^2 values manually.",
                (("s2_is_last_header_column", False),)))
    elif rows_m and not contaminated:
        # A TDDFT table without a named S^2 column: silence by design
        # (QS ruling — an unnamed last column is never attributed).
        pass
    if contaminated:
        worst_state, worst_dev = max(contaminated, key=lambda t: t[1])
        level = "error" if worst_dev >= _SPIN_ERROR else "warn"
        findings.append(_finding(
            level, "uv-spin-contamination",
            f"{len(contaminated)} excited state(s) with <S^2> deviation up "
            f"to {worst_dev:.2f} (worst: {worst_state}) — the states are "
            f"spin-contaminated; energies and oscillator strengths of "
            f"these states are unreliable.",
            (("n_contaminated", len(contaminated)),
             ("worst_state", worst_state), ("worst_deviation", worst_dev),
             ("ideal_s2", ideal))))
    # Triplet states inside a SINGLET spectrum (state labels like
    # 1-3A). F2 (s4): a triplet-REFERENCE calculation (Multiplicity
    # ... 3 in the echo) legitimately lists triplet excitations — only
    # a mult-1 reference makes a triplet row a spin-flip mixture.
    triplets = []
    if mult == 1 and res_valid:
        triplets = [t.state_to for t in res.transitions
                    if _re.search(r"\d+-3[A']|\d+3[A']", t.state_to or "")]
    if triplets:
        findings.append(_finding(
            "error", "uv-triplet-in-singlet",
            f"Triplet state(s) ({', '.join(sorted(set(triplets)))}) inside "
            f"a singlet absorption spectrum — a spin-flip/ST mixture is "
            f"leaking into the singlet table; these are not singlet "
            f"excitations.",
            (("states", ",".join(sorted(set(triplets)))),
             ("multiplicity", mult))))
    # Broadening width must be stated for an experiment comparison.
    if not _re.search(r"broadening|FWHM|fwhm", content):
        findings.append(_finding(
            "ok", "uv-no-broadening",
            "No broadening width (FWHM) stated for this spectrum — a "
            "spectrum compared with experiment must state the Gaussian "
            "broadening used.",
            (("broadening_stated", False),)))
    return findings


def _check_spectra(out_path: Path, content: str) -> list[Finding]:
    """Spectrum plausibility checks, reusing DELFIN's own parsers.

    Reuses delfin.api.extract_vibrational_modes (folder-level, reads
    the LARGEST .out) — never re-parses ORCA output. Runs only when the
    critiqued file IS that largest .out (see _is_largest_out); otherwise
    a visible 'spectra-skipped' warning keeps 'file flagged' and 'file
    parsed' from diverging silently.
    """
    if not _is_largest_out(out_path):
        return [_finding(
            "warn", "spectra-skipped",
            f"Spectrum checks skipped: the folder's largest .out is "
            f"{_largest_out_name(out_path)}, not {out_path.name}, so "
            f"DELFIN's folder-level parsers would read a different file "
            f"than the one critiqued.",
            (("largest_out", _largest_out_name(out_path)),
             ("critiqued", out_path.name)))]
    findings: list[Finding] = []
    try:
        from delfin.api import extract_vibrational_modes
        res = extract_vibrational_modes(str(out_path.parent))
        if res.error is None and res.modes:
            findings += _check_mode_count(content, res.modes)
            findings += _check_ir_intensities(res.modes)
            findings += _check_ir_imaginary_peaks(content, res.modes)
    except Exception as exc:
        findings.append(_finding(
            "warn", "spectra-parser-error",
            "Vibrational-spectrum check could not run (parser error); "
            "the spectrum was NOT verified.",
            (("parser", "extract_vibrational_modes"),
             ("exception", type(exc).__name__))))
    findings += _check_uvvis(content, out_path)
    return findings


def critique_output(out_path) -> list[Finding]:
    """Scan ONE ORCA ``.out`` for scientific red flags. Never raises.

    Returns ontology :class:`~delfin.ontology.core.rules.Finding` records,
    each carrying non-empty ``evidence``.
    """
    try:
        p = Path(out_path)
        content = _read(p)
        if not content:
            return [_finding("warn", "empty", f"{p.name}: unreadable/empty.",
                             (("path", str(p)), ("readable", False)))]
        kinds = _job_kind(content)
        findings: list[Finding] = []
        findings += _check_termination(content)
        findings += _check_geometry(content, kinds)
        findings += _check_frequencies(p, kinds)
        findings += _check_spin(p)
        findings += _check_energy(p)
        findings += _check_spectra(p, content)
        return findings
    except Exception as exc:
        return [_finding("warn", "critic-error",
                         f"correctness scan failed: {exc}",
                         (("exception", type(exc).__name__),))]


def critique_folder(folder) -> dict:
    """Critique every ``.out`` in ``folder``. Returns {filename: [Finding]}."""
    try:
        d = Path(folder)
        if not d.is_dir():
            return {}
        return {p.name: critique_output(p) for p in sorted(d.glob("*.out"))}
    except Exception:
        return {}


def worst_level(critiques: list[Finding]) -> str:
    """The gate's verdict word for a set of findings: worst severity wins.

    The ranking itself is the ontology core's :func:`worst` — one ranking,
    not a second copy here; only the public word differs (``warn`` where
    the severity is ``warning``), and callers of the gate keep seeing the
    words they always saw.
    """
    return _SEVERITY_TO_LEVEL[ontology_worst(critiques)]


def format_report(by_file: dict) -> str:
    """Human-readable correctness report across a folder's outputs."""
    if not by_file:
        return "No .out files to check."
    lines: list[str] = []
    for fname, crits in by_file.items():
        wl = worst_level(crits)
        head = {"error": "❌ PROBLEMS", "warn": "⚠️ REVIEW",
                "ok": "✅ looks sound"}.get(wl, "•")
        lines.append(f"\n{fname} — {head}")
        for c in crits:
            lines.append(f"  {_icon(c.severity)} {c.reason}")
    lines.append(
        "\nThe critic only reports — it never edits results or weakens "
        "convergence. Act on ❌/⚠️ by reviewing the method or re-running "
        "tighter (with your confirmation).")
    return "\n".join(lines)
# ---------------------------------------------------------------------------
# The same checks as ontology Rules (docs/ONTOLOGY.md step 3)
# ---------------------------------------------------------------------------

@dataclass(frozen=True)
class OrcaOutput:
    """The subject the result gate's rules judge: one ORCA output on disk.

    ``content`` is the bounded text read by :func:`_read`, ``kinds`` the
    job kinds the echo reveals. The rule checks read no further file than
    ``path`` — the same files the gate's own checks read.
    """

    path: str
    content: str
    kinds: tuple = ()


def _aggregate(name: str, produced: list[Finding]) -> Finding:
    """Collapse one check's findings into the single Finding a Rule returns.

    A Rule states one verdict (core/rules.py); a gate check can state
    several (termination + SCF, for instance). The aggregate keeps the
    worst severity and every underlying code in ``evidence``, so nothing
    the gate said is lost — it is only bundled. A check with nothing to
    say passes with that reason as its evidence, following the chemistry
    pack's ``no_derivation`` shape: silence is recorded, never assumed.
    """
    if not produced:
        return ok(name, (("nothing_to_check", "true"),))
    if len(produced) == 1:
        f = produced[0]
        return Finding(name, f.severity, f.reason,
                       (("code", f.rule),) + tuple(f.evidence))
    return Finding(name, ontology_worst(produced),
                   "; ".join(f.reason for f in produced if f.reason),
                   (("codes", ",".join(f.rule for f in produced)),
                    ("worst", ontology_worst(produced))))


def _rule_termination(subject: OrcaOutput) -> Finding:
    return _aggregate("gate-termination", _check_termination(subject.content))


def _rule_geometry(subject: OrcaOutput) -> Finding:
    return _aggregate("gate-geometry",
                      _check_geometry(subject.content, set(subject.kinds)))


def _rule_frequencies(subject: OrcaOutput) -> Finding:
    return _aggregate("gate-frequencies",
                      _check_frequencies(Path(subject.path),
                                         set(subject.kinds)))


def _rule_spin(subject: OrcaOutput) -> Finding:
    return _aggregate("gate-spin-contamination",
                      _check_spin(Path(subject.path)))


def _rule_energy(subject: OrcaOutput) -> Finding:
    return _aggregate("gate-energy", _check_energy(Path(subject.path)))


def _rule_spectra(subject: OrcaOutput) -> Finding:
    return _aggregate("gate-spectra",
                      _check_spectra(Path(subject.path), subject.content))


#: The gate's checks, described in the ontology's Rule type (name, the
#: subject kind they apply to, the check, and where they came from). The
#: gate itself keeps running its checks directly — this is the same
#: mechanism stated once more where a caller can ask what applies, and
#: :func:`apply_result_rules` proves the two agree.
RESULT_RULES: tuple = (
    Rule(name="gate-termination", applies_to="OrcaOutput",
         check=_rule_termination,
         description="The run terminated normally and its SCF converged.",
         source="delfin result_critic"),
    Rule(name="gate-geometry", applies_to="OrcaOutput",
         check=_rule_geometry,
         description="An optimization converged, and a converged "
                     "optimization without frequencies is only a warning.",
         source="delfin result_critic"),
    Rule(name="gate-frequencies", applies_to="OrcaOutput",
         check=_rule_frequencies,
         description="A minimum has 0 imaginary modes, a TS exactly 1.",
         source="delfin result_critic"),
    Rule(name="gate-spin-contamination", applies_to="OrcaOutput",
         check=_rule_spin,
         description="The <S^2> deviation stays under the thresholds.",
         source="delfin result_critic"),
    Rule(name="gate-energy", applies_to="OrcaOutput",
         check=_rule_energy,
         description="The final electronic energy is negative.",
         source="delfin result_critic"),
    Rule(name="gate-spectra", applies_to="OrcaOutput",
         check=_rule_spectra,
         description="The vibrational and UV-Vis tables are physically "
                     "plausible (mode count, IR signs, TDDFT states).",
         source="delfin result_critic"),
)


def result_rule_registry():
    """A freshly built, sealed Registry of the gate's rules.

    Built through the core's public API (one class, six rules, sealed) the
    same way the chemistry pack builds its own, so a caller can ask
    ``rules_for("OrcaOutput")`` and get the gate's answer. Built by a call
    and not at import time, following the pack's rule against import-time
    registration.
    """
    from delfin.ontology.core.registry import Registry
    reg = Registry("result-gate")
    reg.register_class("OrcaOutput", OrcaOutput)
    for rule in RESULT_RULES:
        reg.register_rule(rule)
    return reg.seal()


def apply_result_rules(out_path) -> list[Finding]:
    """Run the registered gate rules over one ``.out`` through ``run_rule``.

    Fail-closed: a rule that crashes becomes an ERROR finding naming the
    exception (the core's guarantee), and an unreadable output answers
    with a warning, never with silence. The verdicts must — and a test
    pins that they do — agree with :func:`critique_output` on the worst
    verdict and every finding code.
    """
    p = Path(out_path)
    try:
        content = _read(p)
    except Exception as exc:                      # noqa: BLE001 -- fail closed
        return [Finding("gate-termination", ERROR,
                        f"the output could not be read: {type(exc).__name__}: {exc}",
                        (("path", str(p)), ("readable", False)))]
    if not content:
        return [Finding("gate-termination", WARNING,
                        f"{p.name}: unreadable/empty.",
                        (("path", str(p)), ("readable", False)))]
    subject = OrcaOutput(str(p), content, tuple(sorted(_job_kind(content))))
    return [run_rule(rule, subject)
            for rule in result_rule_registry().rules_for("OrcaOutput")]
