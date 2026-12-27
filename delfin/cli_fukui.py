"""CLI tool: compute atomic Fukui indices via three ORCA single-points.

Implements the OPI workflow described at
https://www.faccts.de/docs/opi/2.0/docs/contents/notebooks/atomic_fukui_indices.html

Input: SMILES string OR path to an .xyz file.

Workflow:
    1. Build / load geometry (optional pre-OPT for raw input).
    2. Run three ORCA single-points at identical geometry. The reference
       state is the species defined by CONTROL.txt (``charge`` +
       multiplicity); N+1 and N-1 are formed relative to it:
         neutral.inp (N electrons,   charge=q)
         anion.inp   (N+1 electrons, charge=q-1, UKS)
         cation.inp  (N-1 electrons, charge=q+1, UKS)
       For an uncharged closed-shell substrate that is the familiar
       0 / -1 / +1 triple; for a cationic substrate (q=+1) it becomes
       +1 / 0 / +2.
    3. Parse Mulliken or Loewdin atomic charges per state.
    4. Compute atomic f+/f-/f0 Fukui indices.
    5. Generate 3 density cubes via orca_plot.
    6. Subtract → 3 Fukui difference cubes.
    7. Write fukui_result.json + .fukui_job marker.

Pipeline mode is always *classic* regardless of any CONTROL.txt setting:
no OCCUPIER branching, no smart-recalc skipping, no special workflow
handling. The CLI is intentionally self-contained so that it can be
invoked locally OR on a SLURM compute node via submit_delfin.sh.
"""

from __future__ import annotations

import argparse
import logging
import shutil
import sys
import time
from pathlib import Path
from typing import Dict, List, Optional, Tuple

from delfin import fukui as fukui_lib
from delfin.common.logging import get_logger
from delfin.common.orca_blocks import OrcaInputBuilder, collect_output_blocks, resolve_maxiter

logger = get_logger(__name__)


# Default ORCA settings mirror the OPI tutorial (B3LYP / def2-SVP / D3).
# These get used when neither CLI args nor CONTROL.txt supply a value.
DEFAULT_FUNCTIONAL = "B3LYP"
DEFAULT_BASIS = "def2-SVP"
DEFAULT_DISPERSION = "D3BJ"
DEFAULT_SOLVATION = ""        # "" = gas phase
DEFAULT_SOLVENT = ""
DEFAULT_PAL = 4
DEFAULT_MAXCORE = 3000

# ORCA's plot_type IDs for the total electron density vary slightly
# between versions; we try this sequence in order until one succeeds.
DENSITY_PLOT_TYPE_IDS: Tuple[int, ...] = (41, 40, 42, 44)


# ---------------------------------------------------------------------------
# Input detection
# ---------------------------------------------------------------------------

def _looks_like_xyz_path(value: str) -> bool:
    if not value:
        return False
    p = Path(value)
    return p.exists() and p.suffix.lower() == ".xyz"


def _looks_like_smiles(value: str) -> bool:
    """Heuristic: not a path AND contains at least one element-y character."""
    if not value:
        return False
    if Path(value).exists():
        return False
    if "/" in value or "\\" in value:
        return False
    return any(c.isalpha() for c in value)


def _smiles_to_xyz_text(smiles: str) -> str:
    """Convert SMILES → DELFIN-format xyz text via the quick converter."""
    from delfin.smiles_converter import smiles_to_xyz_quick

    xyz, err = smiles_to_xyz_quick(smiles)
    if xyz is None or err:
        raise RuntimeError(f"smiles_to_xyz_quick failed: {err!r}")
    return xyz


def _ensure_xyz_header(xyz_text: str) -> str:
    """Add the standard XYZ header (count + comment) if missing.

    The DELFIN quick converter returns header-less text; ORCA's
    ``* xyzfile`` directive expects a standard file with the leading
    atom-count and comment lines.
    """
    lines = xyz_text.strip().splitlines()
    if not lines:
        raise ValueError("empty xyz text")
    first = lines[0].strip()
    if first.isdigit():
        return xyz_text if xyz_text.endswith("\n") else xyz_text + "\n"
    n = sum(1 for line in lines if line.strip() and len(line.split()) >= 4)
    return f"{n}\nfukui geometry\n" + "\n".join(lines) + "\n"


def _strip_xyz_header(xyz_text: str) -> str:
    """Return coordinate-only lines (no atom-count, no comment)."""
    lines = xyz_text.strip().splitlines()
    if not lines:
        return ""
    if lines[0].strip().isdigit():
        return "\n".join(lines[2:])
    return "\n".join(lines)


# ---------------------------------------------------------------------------
# CONTROL.txt loading (lenient: missing file = use defaults)
# ---------------------------------------------------------------------------

def _maybe_load_control(workdir: Path) -> Dict[str, object]:
    """Try to find and parse CONTROL.txt and return its dict (or minimal fallback).

    Looked up in: ``workdir``, ``workdir.parent``, current directory.
    Failures are logged but never raised. DELFIN placeholder values
    (``"[SOLVENT]"``, ``"[METAL]"`` etc.) are stripped here so the
    canonical bang-line builder never emits e.g. ``CPCM([SOLVENT])``.
    """
    candidates = [workdir / "CONTROL.txt", workdir.parent / "CONTROL.txt", Path.cwd() / "CONTROL.txt"]
    for path in candidates:
        try:
            if path.exists():
                from delfin.config import parse_control_text, _is_placeholder_value

                cfg = parse_control_text(
                    path.read_text(encoding="utf-8"), keep_steps_literal=True
                )
                filtered = {
                    k: v for k, v in cfg.items()
                    if not _is_placeholder_value(v)
                }
                logger.info("loaded ORCA defaults from %s", path)
                return filtered
        except Exception as exc:  # noqa: BLE001
            logger.warning("failed to parse %s: %s", path, exc)
    logger.info("no CONTROL.txt found; using built-in OPI-style defaults")
    return {}


def _resolve_setting(
    cli_value: Optional[str],
    control: Dict[str, object],
    control_key: str,
    default: str,
) -> str:
    if cli_value not in (None, ""):
        return str(cli_value)
    raw = control.get(control_key)
    if raw not in (None, ""):
        return str(raw)
    return default


# ---------------------------------------------------------------------------
# ORCA input builders
# ---------------------------------------------------------------------------

def _fukui_control_as_a_run_reads_it(workdir: Path) -> Dict[str, object]:
    """The CONTROL of a Fukui run, read once the same way for every input.

    read_control_file, as the classic pipeline reads it: every key the file
    lacks comes from the template. Only when that refuses the CONTROL, the
    lenient parse, with a missing relativity line filled from the template
    (config.with_template_relativity) as read_control_file would. The pre-OPT
    and the three single points both take their configuration from here, so
    a CONTROL without, say, metal_basisset_rel gives the metal the same basis
    in every Fukui input.
    """
    try:
        from delfin.config import read_control_file
        return read_control_file(str(workdir / "CONTROL.txt"))
    except Exception as exc:  # noqa: BLE001
        logger.warning("read_control_file failed (%s); falling back to lenient parse", exc)
        from delfin.config import with_template_relativity
        return with_template_relativity(_maybe_load_control(workdir))


def _resolve_fukui_config(
    workdir: Path,
    settings: Dict[str, str],
    geom_xyz_path: Optional[Path] = None,
    explicit_basis: Optional[str] = None,
) -> Dict[str, object]:
    """Merge CLI-resolved settings with CONTROL.txt-style keys for the canonical builder.

    The returned dict is shaped to feed :func:`delfin.xyz_io._build_bang_line`
    and :class:`delfin.common.orca_blocks.OrcaInputBuilder` directly.
    ``explicit_basis`` is the ``--basis`` the user gave; only it overrides
    the main basis the classic policy picks (see :func:`_build_orca_input`).
    """
    # the CONTROL as the pre-OPT and the classic pipeline read it
    raw = _fukui_control_as_a_run_reads_it(workdir)
    merged: Dict[str, object] = {}
    for k, v in raw.items():
        merged[k] = v

    # CLI-resolved values override CONTROL.txt
    merged["functional"] = settings["functional"]
    merged["main_basisset"] = settings["basis"]
    merged["PAL"] = int(settings["pal"])
    merged["maxcore"] = int(settings["maxcore"])

    # Map our short flags onto canonical CONTROL.txt keys
    if settings.get("dispersion"):
        merged["disp_corr"] = settings["dispersion"]
    if settings.get("solvation"):
        merged["implicit_solvation_model"] = settings["solvation"]
    if settings.get("solvent"):
        merged["solvent"] = settings["solvent"]

    # Required-but-typical defaults for SP jobs
    merged.setdefault("ri_jkx", "")
    merged.setdefault("initial_guess", "")

    if geom_xyz_path is not None:
        merged["_fukui_geom_path"] = str(geom_xyz_path)
    if explicit_basis:
        merged["_fukui_explicit_basis"] = explicit_basis
    return merged


def _detect_metals(geom_xyz_path: Optional[Path]) -> List[str]:
    """Return transition-metal symbols present in ``geom_xyz_path`` (or []).

    Uses :func:`delfin.utils.search_transition_metals` — the same scanner
    that the classic pipeline runs before building ``initial.inp``.
    """
    if geom_xyz_path is None or not Path(geom_xyz_path).exists():
        return []
    from delfin.utils import search_transition_metals

    return list(search_transition_metals(str(geom_xyz_path)) or [])


def _fukui_level_of_theory(
    found_metals: List[str], config: Dict[str, object],
) -> Tuple[str, Optional[str], str, str]:
    """(main basis, metal basis, relativity token, aux basis) of the Fukui inputs.

    Main and metal basis follow the classic policy
    (:func:`delfin.utils.resolve_level_of_theory`: ``main_basisset_rel``
    and ``metal_basisset_rel`` for 4d/5d/4f metals); only an explicit
    ``--basis`` replaces the main one.
    """
    from delfin.utils import resolve_level_of_theory

    return resolve_level_of_theory(
        found_metals, config, config.get("_fukui_explicit_basis") or None,
    )


def _warn_if_explicit_basis_is_not_relativistic(
    found_metals: List[str], config: Dict[str, object],
) -> None:
    """Warn once when --basis replaces the relativistic main basis of a heavy metal.

    The explicit basis is still used; the warning only says that the
    classic policy would have chosen a different (relativistic) one.
    """
    from delfin.utils import resolve_level_of_theory

    explicit = config.get("_fukui_explicit_basis")
    if not explicit:
        return
    classic_main, _metal, rel_token, _aux = resolve_level_of_theory(found_metals, config)
    if rel_token and explicit != classic_main:
        logger.warning(
            "explicit --basis %s is used as the main basis next to %s under %s; "
            "the classic policy would use the relativistic main basis %s",
            explicit, ", ".join(sorted(set(found_metals))), rel_token, classic_main,
        )


def _recorded_level_of_theory(
    found_metals: List[str], config: Dict[str, object], neutral_inp: Path,
) -> Dict[str, str]:
    """The level of theory the Fukui inputs were written with, for the result and log.

    ``basis`` is the main basis actually used; ``metal_basis_on`` lists
    the elements that carry the per-atom metal basis in ``neutral_inp``.
    """
    main, metal, rel_token, aux_jk = _fukui_level_of_theory(found_metals, config)
    tagged: List[str] = []
    for line in neutral_inp.read_text(encoding="utf-8").splitlines():
        if "NewGTO" in line and line.split():
            symbol = line.split()[0]
            if symbol not in tagged:
                tagged.append(symbol)
    level = {
        "basis": str(main or ""),
        "relativity": str(rel_token or ""),
        "aux_basis": str(aux_jk or ""),
        "metal_basis": str(metal or "") if tagged else "",
        "metal_basis_on": ",".join(tagged),
    }
    logger.info(
        "Fukui level of theory: main basis %s, metal basis %s, relativity %s, aux basis %s",
        level["basis"],
        f"{level['metal_basis']} on {level['metal_basis_on']}" if tagged else "none",
        level["relativity"] or "none",
        level["aux_basis"] or "none",
    )
    return level


def _build_orca_input(
    *,
    job_type: str,
    charge: int,
    mult: int,
    coords: str,
    config: Dict[str, object],
    found_metals: List[str],
    cube_basename: Optional[str] = None,
    cube_grid: int = 80,
    source_path: Optional[Path] = None,
) -> str:
    """Build a Fukui ORCA input via DELFIN's canonical bang-line + OrcaInputBuilder.

    For ``job_type='SP'`` we drop FREQ and the geom-opt token (Fukui needs a
    pure single-point). For ``job_type='OPT'`` we re-enable both — that
    matches the behaviour of ``initial.inp`` so a Fukui pre-OPT inherits
    every CONTROL.txt knob the classic pipeline respects (RI, dispersion,
    implicit solvation, relativity, metal basis assignment, ...).

    If ``cube_basename`` is set, append a ``%plots`` block that asks ORCA
    to write the total electron density to ``<cube_basename>.cube`` as a
    side product of the SCF — avoids the brittle post-hoc ``orca_plot``
    dance whose menu IDs differ between ORCA versions.

    The geometry gets the per-atom metal basis from
    :func:`delfin.xyz_io.attach_metal_basis`, the call every classic
    writer makes: the metal basis is the one the classic policy picks
    (``metal_basisset``, or ``metal_basisset_rel`` for 4d/5d metals), on
    the metals and, if CONTROL asks for it, their first coordination
    sphere. ``source_path`` (the input file) locates the run whose frozen
    first sphere is reused, so all three states share it. Without a metal
    the geometry is written unchanged.
    """
    from delfin.xyz_io import _build_bang_line, _implicit_token, attach_metal_basis

    solvent = str(config.get("solvent", "")).strip()
    main, metal, rel_token, aux_jk = _fukui_level_of_theory(found_metals, config)
    implicit = _implicit_token(config, solvent)

    is_opt = job_type.upper() == "OPT"
    bang = _build_bang_line(
        config,
        rel_token,
        main,
        aux_jk,
        implicit,
        include_freq=is_opt,
        geom_key="geom_opt" if is_opt else "",
    )

    # Any open-shell state (the N+-1 states, or an already open-shell
    # reference) needs UKS.
    if mult != 1 and "UKS" not in bang.upper():
        bang = bang.replace("!", "! UKS", 1)

    output_blocks = collect_output_blocks(config, allow=True)
    builder = OrcaInputBuilder(bang)
    builder.add_resources(int(config["maxcore"]), int(config["PAL"]), resolve_maxiter(config))
    builder.add_blocks(output_blocks)

    if cube_basename and not is_opt:
        plots_block = (
            "%plots\n"
            "  Format Gaussian_Cube\n"
            f"  dim1 {int(cube_grid)}\n"
            f"  dim2 {int(cube_grid)}\n"
            f"  dim3 {int(cube_grid)}\n"
            f'  ElDens("{cube_basename}.cube");\n'
            "end\n"
        )
        builder.add_block(plots_block)

    lines = builder.lines
    lines.append(f"* xyz {charge} {mult}\n")
    geom = "".join(attach_metal_basis(
        coords.rstrip().splitlines(keepends=True),
        found_metals, metal, config, source_path,
    ))
    lines.append(geom if geom.endswith("\n") else geom + "\n")
    lines.append("*\n")
    return "".join(lines)


# ---------------------------------------------------------------------------
# ORCA execution wrappers
# ---------------------------------------------------------------------------

def _run_orca_job(inp_path: Path, out_path: Path) -> bool:
    """Execute a single ORCA job, returning True on success."""
    from delfin.orca import run_orca

    logger.info("running ORCA: %s -> %s", inp_path.name, out_path.name)
    t0 = time.time()
    ok = run_orca(str(inp_path), str(out_path), working_dir=inp_path.parent)
    elapsed = time.time() - t0
    if ok:
        logger.info("ORCA %s finished in %.1fs", inp_path.name, elapsed)
    else:
        logger.error("ORCA %s FAILED after %.1fs", inp_path.name, elapsed)
    return ok


def _extract_optimized_xyz(out_path: Path) -> Optional[str]:
    """Locate the ``<base>.xyz`` file ORCA writes after a successful OPT.

    ORCA writes the final optimized geometry to ``<base>.xyz`` in the
    same directory as the input file.
    """
    base = out_path.with_suffix("")
    candidate = base.with_suffix(".xyz")
    if candidate.exists():
        return candidate.read_text(encoding="utf-8")
    return None


def _run_orca_plot_density(gbw_path: Path, out_cube: Path) -> bool:
    """Generate an electron-density cube next to ``gbw_path``.

    Uses :func:`delfin.reporting.esp_report._orca_plot_run` and tries the
    plot_type IDs that ORCA uses across versions. After success, copies
    the produced cube to ``out_cube``.
    """
    from delfin.reporting.esp_report import _orca_plot_run, _pick_density_cube

    if not gbw_path.exists():
        logger.error("gbw not found: %s", gbw_path)
        return False

    before = time.time()
    for plot_type in DENSITY_PLOT_TYPE_IDS:
        ok = _orca_plot_run(gbw_path, f"1\n{plot_type}\n0\n")
        if not ok:
            continue
        produced = _pick_density_cube(gbw_path.parent, modified_after=before)
        if produced and produced != out_cube:
            shutil.move(str(produced), str(out_cube))
        if out_cube.exists():
            return True
    return False


# ---------------------------------------------------------------------------
# Workflow driver
# ---------------------------------------------------------------------------

def _prepare_geometry_via_pipeline(
    workdir: Path,
    *,
    pre_opt: bool,
    config: Dict[str, object],
    settings: Dict[str, str],
    explicit_basis: Optional[str] = None,
) -> Tuple[Path, str]:
    """Materialize the Fukui geometry by reusing DELFIN's canonical pipeline:

    1. ``normalize_input_file`` reads ``input.txt`` (SMILES or XYZ block)
       and produces ``start.txt`` with the configured smiles_converter
       (QUICK / NORMAL / MANTA / ARCHITECTOR / MOLSIMPLIFY / MACE /
       RXEMBED / MOLASSEMBLER / METALLOGEN / MECOBI).
    2. If ``pre_opt`` is on, build ``initial.inp`` via
       :func:`delfin.xyz_io.read_and_modify_file_1` — the same builder
       the classic pipeline uses for ``initial.inp`` — then run ORCA and
       use ORCA's final ``initial.xyz`` as the Fukui geometry.
    3. Otherwise, build ``initial.xyz`` from start.txt directly.
    """
    control_path = workdir / "CONTROL.txt"
    if not control_path.exists():
        raise SystemExit(
            f"input.txt mode requires CONTROL.txt in workdir; not found at {control_path}"
        )

    config.setdefault("input_file", "input.txt")
    config.setdefault("smiles_converter", config.get("smiles_converter", "QUICK"))

    from delfin.workflows.pipeline import normalize_input_file

    normalized_input = normalize_input_file(config, control_path)
    normalized_path = Path(normalized_input)
    if not normalized_path.is_absolute():
        normalized_path = workdir / normalized_path

    # `normalize_input_file` puts the XYZ geometry into start.txt for
    # SMILES inputs; for plain XYZ inputs the geometry stays in input.txt
    # (or its renamed form). Use start.txt if present, else fall back.
    start_txt = workdir / "start.txt"
    geom_source = start_txt if start_txt.exists() else normalized_path
    if not geom_source.exists():
        raise SystemExit(
            f"could not locate normalized geometry (looked at start.txt and {normalized_path})"
        )

    if not pre_opt:
        # Convert the DELFIN-format start.txt to a standard XYZ file.
        initial_xyz = workdir / "initial.xyz"
        raw_lines = [
            ln for ln in geom_source.read_text(encoding="utf-8").splitlines()
            if ln.strip() and ln.strip() != "*"
        ]
        initial_xyz.write_text(
            f"{len(raw_lines)}\nfukui geometry (no pre-OPT)\n" + "\n".join(raw_lines) + "\n",
            encoding="utf-8",
        )
        return initial_xyz, "user_xyz"

    # ---- Pre-OPT via the canonical initial.inp builder ----
    from delfin.utils import search_transition_metals, resolve_level_of_theory
    from delfin.xyz_io import read_and_modify_file_1

    metals = list(search_transition_metals(str(geom_source)) or [])
    # Same basis policy as the classic initial.inp and the single-points
    # (main_basisset_rel / metal_basisset_rel for 4d/5d/4f metals), so
    # pre-OPT and SPs agree; only an explicit --basis replaces the main one.
    main_basis, metal_basis, _rel, _aux = resolve_level_of_theory(
        metals, config, explicit_basis or None,
    )
    solvent = str(config.get("solvent", "")).strip()
    base_charge = _base_charge(config)
    try:
        base_multiplicity = int(str(config.get("multiplicity_global_opt", 1)).strip())
    except ValueError:
        base_multiplicity = 1

    initial_inp = workdir / "initial.inp"
    read_and_modify_file_1(
        str(geom_source),
        str(initial_inp),
        base_charge,
        base_multiplicity,
        solvent,
        metals,
        metal_basis,
        main_basis,
        config,
        "",   # broken_sym
    )

    initial_out = workdir / "initial.out"
    if not _run_orca_job(initial_inp, initial_out):
        raise SystemExit("pre-OPT ORCA job failed (see initial.out)")

    # ORCA writes the final optimised geometry to initial.xyz next to initial.out
    final_xyz = workdir / "initial.xyz"
    if not final_xyz.exists():
        raise SystemExit(f"pre-OPT finished but optimized initial.xyz not found at {final_xyz}")
    return final_xyz, "opt"


def _base_charge(config: Dict[str, object]) -> int:
    """Return the substrate charge from CONTROL.txt (``+1`` style accepted).

    Single source for both the pre-OPT input and the Fukui single-points,
    so the two can never disagree about which species is being studied.
    """
    try:
        return int(str(config.get("charge", 0)).strip())
    except (TypeError, ValueError):
        logger.warning(
            "unparsable charge %r in CONTROL.txt; falling back to 0",
            config.get("charge"),
        )
        return 0


def _count_electrons(coords: str, charge: int) -> int:
    """Sum atomic numbers over ``coords`` and subtract ``charge``.

    Reuses :data:`delfin.utils._ATOM_ELECTRONS` and the element-symbol
    regex the classic pipeline's ``calculate_total_electrons_txt`` uses,
    so Fukui counts electrons exactly like every other DELFIN path.
    """
    from delfin.utils import _ATOM_ELECTRONS, _ELEM_FROM_TOKEN

    total = 0
    for line in coords.splitlines():
        parts = line.split()
        if len(parts) < 4:
            continue
        m = _ELEM_FROM_TOKEN.match(parts[0])
        if not m:
            continue
        sym = m.group(1)
        sym = sym[0].upper() + (sym[1].lower() if len(sym) > 1 else "")
        if sym in _ATOM_ELECTRONS:
            total += _ATOM_ELECTRONS[sym]
        else:
            logger.warning("unknown element %r while counting electrons", sym)
    return total - int(charge)


def _resolve_fukui_states(
    config: Dict[str, object], coords: str,
) -> List[Tuple[str, int, int]]:
    """Return ``[(name, charge, mult)]`` for the N / N+1 / N-1 single-points.

    The reference state is whatever CONTROL.txt describes — ``charge``
    plus an explicit multiplicity if given. Hard-wiring charge 0 here
    would silently compute the Fukui indices of the wrong redox state
    for any charged substrate (and make ORCA reject an odd-electron
    cation outright).

    Multiplicity resolution mirrors ``delfin/cli.py``'s canonical order
    (``multiplicity_0`` → ``multiplicity_global_opt`` → parity default),
    so this path and the classic pipeline can never drift apart. The
    N+-1 states take ``mult - 1`` (or 2 for a closed-shell reference),
    which always flips parity correctly and keeps the low-spin choice
    for a high-spin reference instead of forcing every ion to a doublet.
    """
    base_charge = _base_charge(config)
    n_elec = _count_electrons(coords, base_charge)

    base_mult = None
    for key in ("multiplicity_0", "multiplicity_global_opt"):
        raw = config.get(key)
        try:
            candidate = int(str(raw).strip()) if raw not in (None, "") else None
        except (TypeError, ValueError):
            candidate = None
        if candidate is not None and candidate > 0:
            base_mult = candidate
            break
    if base_mult is None:
        base_mult = 1 if n_elec % 2 == 0 else 2

    ion_mult = base_mult - 1 if base_mult > 1 else 2
    return [
        ("neutral", base_charge, base_mult),
        ("anion", base_charge - 1, ion_mult),
        ("cation", base_charge + 1, ion_mult),
    ]


def _validate_charge_mult(name: str, charge: int, mult: int, n_elec: int) -> None:
    """Reject charge/multiplicity combinations ORCA cannot run.

    ORCA aborts with exit code 55 ("multiplicity is odd and number of
    electrons is odd -> impossible") only after staging the whole job.
    Checking here turns that into an immediate, actionable message that
    names the CONTROL.txt key at fault.
    """
    hint = (
        f"state {name!r}: charge={charge:+d}, mult={mult}, electrons={n_elec}. "
        "Check 'charge' (and multiplicity_0 / multiplicity_global_opt) in CONTROL.txt."
    )
    if n_elec <= 0:
        raise SystemExit(f"Fukui: non-positive electron count — {hint}")
    if (n_elec - (mult - 1)) % 2 != 0:
        raise SystemExit(
            "Fukui: multiplicity and electron count have incompatible parity "
            f"({mult - 1} unpaired electrons cannot be formed from {n_elec}) — {hint}"
        )
    if n_elec < mult - 1:
        raise SystemExit(
            f"Fukui: multiplicity {mult} needs more electrons than the state has — {hint}"
        )


def _run_three_singlepoints(
    workdir: Path,
    geom_xyz: Path,
    *,
    settings: Dict[str, str],
    request_cubes: bool = True,
    explicit_basis: Optional[str] = None,
) -> Dict[str, Path]:
    """Build, submit, and verify the neutral / anion / cation SPs.

    When ``request_cubes`` is True (the default), each SP's input file
    asks ORCA to emit the total electron density as a Gaussian-Cube via
    a ``%plots`` block. That sidesteps ``orca_plot``'s version-specific
    interactive menu and lets the density-cube files appear as a
    deterministic side-product of each SCF.
    """
    coords = _strip_xyz_header(geom_xyz.read_text(encoding="utf-8"))
    config = _resolve_fukui_config(
        workdir, settings, geom_xyz_path=geom_xyz, explicit_basis=explicit_basis,
    )
    found_metals = _detect_metals(geom_xyz)
    states = _resolve_fukui_states(config, coords)

    # Validate all three states before submitting any of them — otherwise
    # a first SP burns minutes only for the second to be rejected.
    for name, charge, mult in states:
        _validate_charge_mult(name, charge, mult, _count_electrons(coords, charge))
    logger.info(
        "Fukui states (charge/mult): %s",
        ", ".join(f"{n}={c:+d}/{m}" for n, c, m in states),
    )
    _warn_if_explicit_basis_is_not_relativistic(found_metals, config)

    outputs: Dict[str, Path] = {}
    for name, charge, mult in states:
        sub = workdir / name
        sub.mkdir(parents=True, exist_ok=True)
        inp = sub / f"{name}.inp"
        out = sub / f"{name}.out"
        cube_basename = f"density_{name}" if request_cubes else None
        inp.write_text(
            _build_orca_input(
                job_type="SP",
                charge=charge, mult=mult,
                coords=coords,
                config=config,
                found_metals=found_metals,
                cube_basename=cube_basename,
                source_path=inp,
            ),
            encoding="utf-8",
        )
        if not _run_orca_job(inp, out):
            raise SystemExit(f"ORCA SP for {name} failed")
        outputs[name] = out
    return outputs


def _generate_density_cubes(workdir: Path) -> Dict[str, Path]:
    """Collect the density cubes ORCA emitted via the SP ``%plots`` block.

    ORCA writes ``<base>.cube`` next to the ``.inp`` (so inside the
    per-state subdirectory). We move/rename it next to fukui_result.json
    so the viewer can pick it up without traversing subfolders.
    """
    cubes: Dict[str, Path] = {}
    for name in ("neutral", "anion", "cation"):
        sub = workdir / name
        target = workdir / f"density_{name}.cube"
        # ORCA may put the cube in sub/, sub/with-basename suffix, or at
        # the top level depending on path quoting in %plots.
        candidates = [
            sub / f"density_{name}.cube",
            sub / f"{name}.cube",
            workdir / f"density_{name}.cube",
            workdir / f"{name}.cube",
        ]
        located = next((c for c in candidates if c.exists()), None)
        if located is None:
            # As a last resort, search the subdir for any *.cube ORCA wrote.
            extras = list(sub.glob("*.cube"))
            located = extras[0] if extras else None
        if located is None:
            logger.warning("density cube not found for %s in %s", name, sub)
            continue
        if located != target:
            shutil.move(str(located), str(target))
        cubes[name] = target
    return cubes


def _generate_fukui_cubes(workdir: Path, density: Dict[str, Path]) -> Dict[str, Path]:
    """Compute Fukui-function difference cubes from the three density cubes."""
    out: Dict[str, Path] = {}
    if "anion" in density and "neutral" in density:
        target = workdir / "fukui_plus.cube"
        fukui_lib.subtract_cubes(
            density["anion"], density["neutral"], target,
            title="Fukui f+ = rho(anion) - rho(neutral)",
        )
        out["f_plus"] = target
    if "neutral" in density and "cation" in density:
        target = workdir / "fukui_minus.cube"
        fukui_lib.subtract_cubes(
            density["neutral"], density["cation"], target,
            title="Fukui f- = rho(neutral) - rho(cation)",
        )
        out["f_minus"] = target
    if "anion" in density and "cation" in density:
        target = workdir / "fukui_zero.cube"
        fukui_lib.subtract_cubes(
            density["anion"], density["cation"], target,
            scale=0.5,
            title="Fukui f0 = (rho(anion) - rho(cation)) / 2",
        )
        out["f_zero"] = target
    return out


# ---------------------------------------------------------------------------
# CLI entry
# ---------------------------------------------------------------------------

def _build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        description=(
            "Compute atomic Fukui indices via three ORCA single-points "
            "(N, N+1, N-1) at identical geometry, following the OPI recipe."
        ),
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog="""
Examples:
  # SMILES input (always pre-OPT, B3LYP/def2-SVP defaults):
  delfin-fukui --input "C=O" --workdir ./fukui_HCHO

  # XYZ input, skip pre-OPT (geometry is already optimized):
  delfin-fukui --input mol.xyz --workdir ./fukui_run --no-pre-opt

  # Loewdin charges, custom method:
  delfin-fukui --input mol.xyz --scheme loewdin \\
      --functional PBE0 --basis def2-TZVP --workdir ./fukui_run
""",
    )
    parser.add_argument(
        "--input", default=None,
        help=(
            "Input geometry (SMILES or .xyz). Optional: if --workdir already "
            "contains input.txt (dashboard convention), the CLI uses that."
        ),
    )
    parser.add_argument(
        "--workdir", default=None,
        help="Working directory for ORCA jobs and results (default: ./fukui_<auto>).",
    )
    parser.add_argument(
        "--pre-opt", dest="pre_opt", action="store_true",
        help="Run an OPT+FREQ before the Fukui SPs (forced for SMILES input).",
    )
    parser.add_argument(
        "--no-pre-opt", dest="pre_opt", action="store_false",
        help="Skip OPT; assume input geometry is already optimized.",
    )
    parser.set_defaults(pre_opt=None)
    parser.add_argument(
        "--scheme", choices=list(fukui_lib.CHARGE_SCHEMES), default="mulliken",
        help="Atomic-charge scheme (default: mulliken).",
    )
    parser.add_argument("--functional", default=None, help="ORCA functional (default: from CONTROL.txt or B3LYP).")
    parser.add_argument("--basis", default=None, help=(
        "ORCA main basis set for all inputs (default: the classic choice from "
        "CONTROL, main_basisset or main_basisset_rel for 4d/5d/4f metals)."))
    parser.add_argument("--dispersion", default=None, help="ORCA dispersion correction (default: D3BJ).")
    parser.add_argument("--solvation", default=None, help="Solvation model (CPCM/SMD) or empty for gas phase.")
    parser.add_argument("--solvent", default=None, help="Solvent name for the solvation model.")
    parser.add_argument("--pal", type=int, default=None, help="Number of ORCA worker threads (default: 4).")
    parser.add_argument("--maxcore", type=int, default=None, help="ORCA per-core RAM in MB (default: 3000).")
    parser.add_argument(
        "--skip-cubes", action="store_true",
        help="Skip orca_plot density-cube generation (faster, no isosurface viz).",
    )
    parser.add_argument("-v", "--verbose", action="store_true", help="Verbose logging.")
    return parser


def _resolve_workdir(input_value: Optional[str], cli_workdir: Optional[str]) -> Path:
    if cli_workdir:
        return Path(cli_workdir).expanduser().resolve()
    if not input_value:
        # No --input and no --workdir → assume current directory is the
        # dashboard-style workdir (must contain input.txt + CONTROL.txt).
        return Path.cwd().resolve()
    if _looks_like_xyz_path(input_value):
        stem = Path(input_value).stem
    else:
        safe = "".join(c if c.isalnum() else "_" for c in input_value)[:32] or "fukui"
        stem = safe
    return (Path.cwd() / f"fukui_{stem}").resolve()


def _resolve_pre_opt(input_value: str, cli_pre_opt: Optional[bool]) -> bool:
    if _looks_like_smiles(input_value):
        if cli_pre_opt is False:
            logger.warning("SMILES input requires pre-OPT; --no-pre-opt ignored.")
        return True
    if cli_pre_opt is None:
        return False
    return cli_pre_opt


def _seed_input_txt(workdir: Path, input_value: Optional[str]) -> None:
    """Ensure ``workdir/input.txt`` exists in DELFIN-canonical form.

    DELFIN's convention for ``input.txt`` (matching every other workflow):
        * SMILES: single line (no leading int, no comment)
        * XYZ:    coord lines only (header stripped — no atom count, no comment)

    The dashboard already pre-seeds it correctly via ``clean_input_data``;
    here we mirror that for direct CLI users so the file ends up identical.
    """
    target = workdir / "input.txt"
    if target.exists() and target.stat().st_size > 0:
        return
    if not input_value:
        raise SystemExit(
            f"no input.txt found in {workdir} and --input not given; "
            "either pre-seed input.txt (dashboard convention) or pass --input."
        )
    if _looks_like_xyz_path(input_value):
        raw = Path(input_value).read_text(encoding="utf-8")
    else:
        raw = input_value
    from delfin.dashboard.input_processing import clean_input_data

    cleaned, kind = clean_input_data(raw)
    if kind == "empty" or not cleaned:
        raise SystemExit(f"could not classify --input {input_value!r}: empty after cleaning")
    target.write_text(cleaned + "\n", encoding="utf-8")
    logger.info("seeded input.txt (%s) at %s", kind, target)


def _seed_control_txt(
    workdir: Path,
    args_settings: Dict[str, Optional[str]],
) -> None:
    """Synthesize a minimal CONTROL.txt from CLI flags when none is present.

    Required so :func:`delfin.config.read_control_file` validation passes
    when the user only supplies CLI arguments (e.g. test or scripted use).
    """
    control_path = workdir / "CONTROL.txt"
    if control_path.exists():
        return
    lines = [
        f"functional={args_settings.get('functional') or DEFAULT_FUNCTIONAL}",
        f"main_basisset={args_settings.get('basis') or DEFAULT_BASIS}",
        f"disp_corr={args_settings.get('dispersion') or DEFAULT_DISPERSION}",
        f"PAL={args_settings.get('pal') or DEFAULT_PAL}",
        f"maxcore={args_settings.get('maxcore') or DEFAULT_MAXCORE}",
        "charge=0",
        "multiplicity_global_opt=1",
        "method=classic",
        "smiles_converter=QUICK",
        "calc_initial=yes",
        "geom_opt=Opt",
        "freq_type=FREQ",
    ]
    solvation = args_settings.get("solvation")
    solvent = args_settings.get("solvent")
    if solvation:
        lines.append(f"implicit_solvation_model={solvation}")
    if solvent:
        lines.append(f"solvent={solvent}")
    control_path.write_text("\n".join(lines) + "\n", encoding="utf-8")
    logger.info("seeded minimal CONTROL.txt at %s", control_path)


def main(argv: Optional[List[str]] = None) -> int:
    """Entry point for ``delfin-fukui``."""
    parser = _build_parser()
    args = parser.parse_args(argv)

    logging.basicConfig(
        level=logging.DEBUG if args.verbose else logging.INFO,
        format="%(levelname)s %(name)s: %(message)s",
    )

    workdir = _resolve_workdir(args.input, args.workdir)
    workdir.mkdir(parents=True, exist_ok=True)
    logger.info("workdir: %s", workdir)

    # Materialize input.txt + CONTROL.txt in the workdir so the rest of
    # the routine can rely on the standard DELFIN file layout. The
    # dashboard already pre-seeds both; CLI users get sensible defaults.
    _seed_input_txt(workdir, args.input)

    control = _maybe_load_control(workdir)
    settings = {
        "functional":  _resolve_setting(args.functional, control, "functional", DEFAULT_FUNCTIONAL),
        "basis":       _resolve_setting(args.basis, control, "main_basisset", DEFAULT_BASIS),
        "dispersion":  _resolve_setting(args.dispersion, control, "disp_corr", DEFAULT_DISPERSION),
        "solvation":   _resolve_setting(args.solvation, control, "implicit_solvation_model", DEFAULT_SOLVATION),
        "solvent":     _resolve_setting(args.solvent, control, "solvent", DEFAULT_SOLVENT),
        "pal":         _resolve_setting(str(args.pal) if args.pal else None, control, "PAL", str(DEFAULT_PAL)),
        "maxcore":     _resolve_setting(str(args.maxcore) if args.maxcore else None, control, "maxcore", str(DEFAULT_MAXCORE)),
    }
    # Requested values; the basis actually used depends on the metals and is
    # logged as "Fukui level of theory" once the inputs are written.
    logger.info("requested ORCA settings: %s", settings)
    _seed_control_txt(workdir, settings)

    # Reload full + validated config now that CONTROL.txt is guaranteed to exist.
    config = _fukui_control_as_a_run_reads_it(workdir)

    pre_opt = _resolve_pre_opt(args.input or str(workdir / "input.txt"), args.pre_opt)
    logger.info("pre-OPT: %s", pre_opt)

    # Only a --basis the user typed overrides the classic main-basis policy;
    # settings["basis"] (CONTROL main_basisset or the default) does not.
    explicit_basis = args.basis or None
    geom_xyz, geometry_origin = _prepare_geometry_via_pipeline(
        workdir, pre_opt=pre_opt, config=config, settings=settings,
        explicit_basis=explicit_basis,
    )
    fukui_geom = workdir / "fukui_geom.xyz"
    if geom_xyz != fukui_geom:
        fukui_geom.write_text(geom_xyz.read_text(encoding="utf-8"), encoding="utf-8")

    outputs = _run_three_singlepoints(
        workdir, fukui_geom, settings=settings, explicit_basis=explicit_basis,
    )
    # Record the level of theory the inputs were written with, not the
    # requested basis: for a 4d/5d/4f metal the policy picks another one.
    level = _recorded_level_of_theory(
        _detect_metals(fukui_geom),
        _resolve_fukui_config(workdir, settings, fukui_geom, explicit_basis=explicit_basis),
        workdir / "neutral" / "neutral.inp",
    )
    orca_settings = {**settings, **level}

    symbols, q_neutral = fukui_lib.read_atoms_and_charges(outputs["neutral"], scheme=args.scheme)
    q_anion = fukui_lib.read_charges(outputs["anion"], scheme=args.scheme)
    q_cation = fukui_lib.read_charges(outputs["cation"], scheme=args.scheme)
    indices = fukui_lib.compute_fukui_from_charges(q_neutral, q_anion, q_cation)

    cubes_summary: Dict[str, str] = {}
    if not args.skip_cubes:
        density = _generate_density_cubes(workdir)
        fukui_cubes = _generate_fukui_cubes(workdir, density)
        cubes_summary = {k: str(v.name) for k, v in {**density, **fukui_cubes}.items()}
    else:
        logger.info("skipping cube generation (--skip-cubes)")

    fukui_lib.write_fukui_result_json(
        workdir,
        atoms=symbols,
        scheme=args.scheme,
        q_neutral=q_neutral, q_anion=q_anion, q_cation=q_cation,
        fukui=indices,
        orca_settings=orca_settings,
        geometry_origin=geometry_origin,
        extra={"cubes": cubes_summary, "input": args.input},
    )
    fukui_lib.write_marker(workdir)

    print(f"\n✓ Fukui analysis written to {workdir}/fukui_result.json")
    print(f"  marker: {workdir}/{fukui_lib.FUKUI_MARKER}")
    if cubes_summary:
        print(f"  cubes:  {len(cubes_summary)} files in {workdir}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
