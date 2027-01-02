from __future__ import annotations
import argparse
import fnmatch
import json
import os
import re
import shutil
import signal
import sys
import time
from functools import lru_cache
from pathlib import Path

from dataclasses import asdict
from typing import Optional
from delfin.common.logging import configure_logging, get_logger
from delfin.common.paths import resolve_path
from delfin import recalc_control, smart_recalc
from .qm_runtime import check_tools as check_qm_tools, get_qm_tools_root, get_csp_tools_root, get_mlp_tools_root, run_tool as run_qm_tool

logger = get_logger(__name__)

_FULL_CLI_IMPORTS_LOADED = False


def _load_full_cli_dependencies() -> None:
    global _FULL_CLI_IMPORTS_LOADED
    global add_file_handler, get_runtime_dir
    global auto_configure_resources, get_global_manager
    global create_control_file, cleanup_all, cleanup_orca
    global read_control_file, get_E_ref
    global search_transition_metals, resolve_level_of_theory, calculate_total_electrons_txt, get_git_commit_info
    global run_orca, cleanup_orca_scratch_dir
    global XTB, XTB_GOAT, run_crest_workflow, XTB_SOLVATOR
    global generate_summary_report, generate_esd_report, save_esd_data_json
    global _build_parser, setup_recalc_mode, patch_modules_for_recalc
    global print_delfin_banner, validate_required_files
    global PipelineContext, compute_summary, interpret_method_alias
    global normalize_input_file, run_classic_phase, run_manual_phase, run_occuper_phase, run_esd_phase
    global run_hyperpol_xtb_phase, run_tadf_xtb_phase
    global run_stability_constant_phase
    global extract_preferred_spin, read_occupier_file
    global FileBundle

    if _FULL_CLI_IMPORTS_LOADED:
        return

    from delfin.common.logging import add_file_handler as _add_file_handler
    from delfin.common.paths import get_runtime_dir as _get_runtime_dir
    from delfin.cluster_utils import auto_configure_resources as _auto_configure_resources
    from delfin.global_manager import get_global_manager as _get_global_manager
    from .define import create_control_file as _create_control_file
    from .cleanup import cleanup_all as _cleanup_all, cleanup_orca as _cleanup_orca
    from .config import read_control_file as _read_control_file, get_E_ref as _get_E_ref
    from .utils import (
        search_transition_metals as _search_transition_metals,
        resolve_level_of_theory as _resolve_level_of_theory,
        calculate_total_electrons_txt as _calculate_total_electrons_txt,
        get_git_commit_info as _get_git_commit_info,
    )
    from .orca import run_orca as _run_orca, cleanup_orca_scratch_dir as _cleanup_orca_scratch_dir
    from .xtb_crest import (
        XTB as _XTB,
        XTB_GOAT as _XTB_GOAT,
        run_crest_workflow as _run_crest_workflow,
        XTB_SOLVATOR as _XTB_SOLVATOR,
    )
    from .reporting import (
        generate_summary_report_DELFIN as _generate_summary_report,
        generate_esd_report as _generate_esd_report,
    )
    from .reporting.delfin_collector import save_esd_data_json as _save_esd_data_json
    from .cli_helpers import _build_parser as __build_parser
    from .cli_recalc import setup_recalc_mode as _setup_recalc_mode, patch_modules_for_recalc as _patch_modules_for_recalc
    from .cli_banner import print_delfin_banner as _print_delfin_banner, validate_required_files as _validate_required_files
    from .pipeline import (
        FileBundle as _FileBundle,
        PipelineContext as _PipelineContext,
        compute_summary as _compute_summary,
        interpret_method_alias as _interpret_method_alias,
        normalize_input_file as _normalize_input_file,
        run_classic_phase as _run_classic_phase,
        run_manual_phase as _run_manual_phase,
        run_occuper_phase as _run_occuper_phase,
        run_esd_phase as _run_esd_phase,
        run_hyperpol_xtb_phase as _run_hyperpol_xtb_phase,
        run_tadf_xtb_phase as _run_tadf_xtb_phase,
    )
    from .stability_constant import run_stability_constant_phase as _run_stability_constant_phase
    from .copy_helpers import extract_preferred_spin as _extract_preferred_spin, read_occupier_file as _read_occupier_file

    add_file_handler = _add_file_handler
    get_runtime_dir = _get_runtime_dir
    auto_configure_resources = _auto_configure_resources
    get_global_manager = _get_global_manager
    create_control_file = _create_control_file
    cleanup_all = _cleanup_all
    cleanup_orca = _cleanup_orca
    read_control_file = _read_control_file
    get_E_ref = _get_E_ref
    search_transition_metals = _search_transition_metals
    resolve_level_of_theory = _resolve_level_of_theory
    calculate_total_electrons_txt = _calculate_total_electrons_txt
    get_git_commit_info = _get_git_commit_info
    run_orca = _run_orca
    cleanup_orca_scratch_dir = _cleanup_orca_scratch_dir
    XTB = _XTB
    XTB_GOAT = _XTB_GOAT
    run_crest_workflow = _run_crest_workflow
    XTB_SOLVATOR = _XTB_SOLVATOR
    generate_summary_report = _generate_summary_report
    generate_esd_report = _generate_esd_report
    save_esd_data_json = _save_esd_data_json
    _build_parser = __build_parser
    setup_recalc_mode = _setup_recalc_mode
    patch_modules_for_recalc = _patch_modules_for_recalc
    print_delfin_banner = _print_delfin_banner
    validate_required_files = _validate_required_files
    FileBundle = _FileBundle
    PipelineContext = _PipelineContext
    compute_summary = _compute_summary
    interpret_method_alias = _interpret_method_alias
    normalize_input_file = _normalize_input_file
    run_classic_phase = _run_classic_phase
    run_manual_phase = _run_manual_phase
    run_occuper_phase = _run_occuper_phase
    run_esd_phase = _run_esd_phase
    run_hyperpol_xtb_phase = _run_hyperpol_xtb_phase
    run_tadf_xtb_phase = _run_tadf_xtb_phase
    run_stability_constant_phase = _run_stability_constant_phase
    extract_preferred_spin = _extract_preferred_spin
    read_occupier_file = _read_occupier_file
    _FULL_CLI_IMPORTS_LOADED = True

_STEP_FILE_SUFFIXES: tuple[str, ...] = (
    ".inp",
    ".out",
    ".xyz",
    ".gbw",
    ".engrad",
    ".hess",
    ".molden",
    ".prop",
    ".cpcm",
    ".cpcm_corr",
    ".densitiesinfo",
    ".tmp",
    ".tmp1",
    ".tmp2",
    ".opt",
    ".gbw_hs",        # ORCA Hessian matrix file
    ".carthess",      # ORCA Cartesian Hessian
    ".qro",           # ORCA quasi-restricted orbitals
    ".uco",           # ORCA unrestricted corresponding orbitals
    ".uno",           # ORCA unrestricted natural orbitals
    ".unoloc",        # ORCA localized UNOs
    ".unso",          # ORCA unrestricted natural spin orbitals
    ".hostnames",     # ORCA parallel job hostnames
)


@lru_cache(maxsize=1)
def _get_step_file_patterns() -> tuple[set[str], set[str]]:
    """Collect base filenames that DELFIN routinely generates."""
    from .pipeline import FileBundle

    bundle = asdict(FileBundle())
    bases: set[str] = {Path(value).stem for value in bundle.values()}
    # Additional artifacts not covered by FileBundle
    bases.update({"start"})
    occ_steps = ["initial"]
    occ_steps.extend(f"ox_step_{idx}" for idx in range(1, 4))
    occ_steps.extend(f"red_step_{idx}" for idx in range(1, 4))
    for token in occ_steps:
        bases.add(f"input_{token}_OCCUPIER")
    step_file_names = {
        f"{base}{suffix}" for base in bases for suffix in _STEP_FILE_SUFFIXES
    }
    step_file_glob_patterns = {
        pattern.format(base=base)
        for base in bases
        for pattern in (
            "{base}.bibtex",
            "{base}.densities",
            "{base}.property.txt",
            "{base}.property",
            "{base}.hess*",
            "{base}_trj.xyz",
            "{base}_trj*.xyz",
            "{base}.*.*",        # Catches files like red_step_1.B.24.tmp, red_step_1.gpot0.tmp, etc.
            "{base}.bas*",       # ORCA basis set files (bas0, bas1, bas2, etc.)
        )
    }
    return step_file_names, step_file_glob_patterns


def _run_doctor_subcommand(argv: list[str]) -> int:
    parser = argparse.ArgumentParser(
        prog="delfin doctor",
        description="Installation self-check: ORCA, xTB, OpenMPI, scratch dir, "
        "SLURM, KIT key, doc index and the clusters in remote.clusters. "
        "No computations, no network (unless --budget).",
    )
    parser.add_argument(
        "--budget",
        action="store_true",
        help="Also probe the compute budget of each logged-in cluster "
        "(runs its budget script over the tunnel).",
    )
    parser.add_argument(
        "--json",
        action="store_true",
        help="Print raw results as JSON (one object per check) and exit.",
    )
    parser.add_argument(
        "--scratch",
        default=None,
        help="Scratch directory to probe (default: $DELFIN_SCRATCH > $TMPDIR > system temp).",
    )
    args = parser.parse_args(argv)

    from .doctor import run_all, exit_code  # lazy: keep CLI startup light

    results = run_all(scratch_dir=args.scratch, cluster_budget=args.budget)

    if args.json:
        print(json.dumps([asdict(r) for r in results], indent=2))
        return exit_code(results)

    width = max((len(r.name) for r in results), default=0)
    for r in results:
        print(f"{r.status.upper():7s}  {r.name:<{width}s}  {r.detail}")
        if r.status in ("missing", "broken") and r.fix_hint:
            print(f"         {'':<{width}s}  fix: {r.fix_hint}")
    n_ok = sum(1 for r in results if r.status == "ok")
    n_missing = sum(1 for r in results if r.status == "missing")
    n_broken = sum(1 for r in results if r.status == "broken")
    print(
        f"\n{n_ok} ok, {n_missing} missing, {n_broken} broken "
        f"({len(results)} checks)"
    )
    return exit_code(results)


def _run_qm_check_subcommand(argv: list[str]) -> int:
    parser = argparse.ArgumentParser(
        prog="delfin qm_check",
        description="Inspect DELFIN QM tool resolution for qm_tools and PATH.",
    )
    parser.add_argument(
        "tools",
        nargs="*",
        default=[],
        help="Optional subset of tools to check.",
    )
    args = parser.parse_args(argv)

    names = args.tools or None
    print(f"qm_tools root: {get_qm_tools_root()}")
    for name, resolved in check_qm_tools(names):
        if resolved is None:
            print(f"{name}: MISSING")
        else:
            print(f"{name}: {resolved.path} [{resolved.source}]")
    return 0


def _run_qm_run_subcommand(argv: list[str]) -> int:
    parser = argparse.ArgumentParser(
        prog="delfin qm_run",
        description="Run one QM tool through DELFIN's shared qm_tools/PATH resolver.",
    )
    parser.add_argument("tool", help="Tool name, e.g. xtb, crest, xtb4stda, std2, stda, dftb+.")
    parser.add_argument(
        "--cwd",
        default=".",
        help="Working directory for the tool process (default: current directory).",
    )
    parser.add_argument(
        "--capture",
        action="store_true",
        help="Capture stdout/stderr and print them after completion.",
    )
    parser.add_argument(
        "tool_args",
        nargs=argparse.REMAINDER,
        help="Arguments passed to the tool. Prefix with -- to separate from DELFIN flags.",
    )
    args = parser.parse_args(argv)

    tool_args = list(args.tool_args)
    if tool_args and tool_args[0] == "--":
        tool_args = tool_args[1:]

    try:
        result = run_qm_tool(
            args.tool,
            tool_args,
            cwd=resolve_path(args.cwd),
            capture_output=args.capture,
            check=False,
        )
    except ValueError as exc:
        print(f"Unsupported tool: {exc}")
        return 2
    except FileNotFoundError as exc:
        print(str(exc))
        return 1
    except Exception as exc:  # noqa: BLE001
        print(f"Tool execution failed before launch: {exc}")
        return 1

    if args.capture:
        if result.stdout:
            print(result.stdout, end="" if result.stdout.endswith("\n") else "\n")
        if result.stderr:
            print(result.stderr, end="" if result.stderr.endswith("\n") else "\n", file=sys.stderr)
    return int(result.returncode)


def _run_csp_check_subcommand(argv: list[str]) -> int:
    parser = argparse.ArgumentParser(
        prog="delfin csp_check",
        description="Inspect DELFIN CSP (Crystal Structure Prediction) tools availability.",
    )
    parser.parse_args(argv)

    print(f"csp_tools root: {get_csp_tools_root()}")

    try:
        from delfin.csp_tools import genarris_available, get_genarris_version

        if genarris_available():
            print(f"genarris (gnrs): v{get_genarris_version() or 'unknown'} [installed]")
            try:
                from gnrs.cgenarris import pygenarris_mpi  # noqa: F401

                print("cgenarris C extension: OK")
            except ImportError as exc:
                print(f"cgenarris C extension: FAILED ({exc})")
        else:
            print("genarris (gnrs): NOT INSTALLED")
            print("  Install with: pip install delfin-complat[csp]")
            print("            or: bash delfin/csp_tools/install_csp_tools.sh")
    except ImportError:
        print("csp_tools module not found")

    for name, resolved in check_qm_tools(["gnrs"]):
        if resolved is None:
            print(f"{name} CLI: MISSING")
        else:
            print(f"{name} CLI: {resolved.path} [{resolved.source}]")
    return 0


def _run_mlp_check_subcommand(argv: list[str]) -> int:
    parser = argparse.ArgumentParser(
        prog="delfin mlp_check",
        description="Inspect DELFIN MLP (Machine Learning Potential) tools availability.",
    )
    parser.parse_args(argv)

    print(f"mlp_tools root: {get_mlp_tools_root()}")

    try:
        from delfin.mlp_tools import (
            available_backends,
            get_torchani_version,
            get_aimnet2_version,
            get_mace_version,
        )

        backends = available_backends()
        if backends:
            print(f"Available backends: {', '.join(backends)}")
        else:
            print("No MLP backends installed")
            print("  Install with: pip install delfin-complat[mlp]")
            print("            or: bash delfin/mlp_tools/install_mlp_tools.sh")

        for label, ver_fn in [
            ("ANI-2x (torchani)", get_torchani_version),
            ("AIMNet2", get_aimnet2_version),
            ("MACE-OFF", get_mace_version),
        ]:
            ver = ver_fn()
            if ver:
                print(f"  {label}: v{ver}")
            else:
                print(f"  {label}: not installed")

        try:
            import torch

            cuda = torch.cuda.is_available()
            print(f"  PyTorch: v{torch.__version__} (CUDA: {cuda})")
        except ImportError:
            print("  PyTorch: not installed")

    except ImportError:
        print("mlp_tools module not found")
    return 0


def _run_analysis_check_subcommand(argv: list[str]) -> int:
    parser = argparse.ArgumentParser(
        prog="delfin analysis_check",
        description="Inspect DELFIN analysis tools availability (Multiwfn, CENSO, ANMR, morfeus).",
    )
    parser.parse_args(argv)

    try:
        from delfin.analysis_tools import (
            get_analysis_tools_root,
            multiwfn_available,
            censo_available,
            anmr_available,
            c2anmr_available,
            nmrplot_available,
            morfeus_available,
            get_multiwfn_version,
            get_multiwfn_path,
            get_censo_version,
            get_anmr_version,
            get_anmr_path,
            get_c2anmr_version,
            get_c2anmr_path,
            get_nmrplot_version,
            get_nmrplot_path,
            get_morfeus_version,
        )

        print(f"analysis_tools root: {get_analysis_tools_root()}")
        print()

        # Multiwfn
        if multiwfn_available():
            print(f"  Multiwfn: {get_multiwfn_version()} [{get_multiwfn_path()}]")
        else:
            print("  Multiwfn: NOT INSTALLED")
            print("    Download from: http://sobereva.com/multiwfn/")

        # CENSO
        if censo_available():
            print(f"  CENSO: v{get_censo_version()}")
        else:
            print("  CENSO: NOT INSTALLED")
            print("    Install with: conda install -c conda-forge censo")

        # ANMR helpers
        if anmr_available():
            print(f"  ANMR: {get_anmr_version()} [{get_anmr_path()}]")
        else:
            print("  ANMR: NOT INSTALLED")
            print("    Install via Settings -> analysis_tools or install_analysis_tools.sh")

        if c2anmr_available():
            print(f"  c2anmr: {get_c2anmr_version()} [{get_c2anmr_path()}]")
        else:
            print("  c2anmr: NOT INSTALLED")
            print("    Usually installed with CENSO scripts")

        if nmrplot_available():
            print(f"  nmrplot: {get_nmrplot_version()} [{get_nmrplot_path()}]")
        else:
            print("  nmrplot: NOT INSTALLED")
            print("    Usually installed with CENSO scripts")

        # morfeus
        if morfeus_available():
            print(f"  morfeus: v{get_morfeus_version()}")
        else:
            print("  morfeus: NOT INSTALLED")
            print("    Install with: pip install morfeus-ml")

    except ImportError:
        print("analysis_tools module not found")
    return 0


def _run_tadf_xtb_subcommand(argv: list[str]) -> int:
    from .tadf_xtb import run_cli as run_tadf_xtb_cli

    return run_tadf_xtb_cli(argv)


def _run_hyperpol_subcommand(argv: list[str]) -> int:
    from .hyperpol import run_cli as run_hyperpol_cli

    return run_hyperpol_cli(argv)


_SAFE_FILE_NAMES: set[str] = {
    "DELFIN.txt",
    "OCCUPIER.txt",
    "ESD.txt",
    "delfin_run.log",
    "occupier.log",
    "s1_state_opt.failed",
    ".delfin_occ_auto_state.json",
    ".delfin_occ_delta",
    ".delfin_done_xtb",
    ".delfin_done_goat",
    ".delfin_done_crest",
    ".delfin_done_xtb_solvator",
    ".qmmm_cache.json",
    "start.txt",
}

_SAFE_FILE_GLOBS: tuple[str, ...] = (
    "delfin_run.log*",
)

_SAFE_DIR_NAMES: set[str] = {
    "CREST",
    "ESD",
    "XTB_SOLVATOR",
    ".orca_scratch",
}

_SAFE_DIR_PATTERNS: tuple[str, ...] = (
    "*_OCCUPIER",
    "*_IMAG",
)

_PREFERRED_INDEX_RE = re.compile(r"(Preferred Index:\s*)(\d+)", re.IGNORECASE)
_OVERRIDE_MARKER_RE = re.compile(r"^\(Manual Override.*\)\n?", re.MULTILINE)
_FSPE_LINE_RE = re.compile(
    r"^(FINAL SINGLE POINT ENERGY \((\d+)\)[^\n]*?)(\s*<--\s*(?:PREFERRED VALUE|OVERRIDE|was PREFERRED[^\n]*))?\s*$",
    re.MULTILINE,
)


def _downstream_stages(folder_name: str, config: dict) -> list[str]:
    """Return base names of all stages downstream of *folder_name*.

    The dependency chain is:
        initial → ox_step_1 → ox_step_2 → ...
        initial → red_step_1 → red_step_2 → ...
    An override on any stage invalidates everything after it in the chain.
    """
    base = folder_name[:-len("_OCCUPIER")] if folder_name.endswith("_OCCUPIER") else folder_name

    ox_steps = sorted(_parse_override_step_list(config.get("oxidation_steps")))
    red_steps = sorted(_parse_override_step_list(config.get("reduction_steps")))

    downstream: list[str] = []

    if base == "initial":
        # Everything depends on initial
        for s in ox_steps:
            downstream.append(f"ox_step_{s}")
        for s in red_steps:
            downstream.append(f"red_step_{s}")
    elif base.startswith("ox_step_"):
        try:
            idx = int(base.split("_")[-1])
        except ValueError:
            return []
        for s in ox_steps:
            if s > idx:
                downstream.append(f"ox_step_{s}")
    elif base.startswith("red_step_"):
        try:
            idx = int(base.split("_")[-1])
        except ValueError:
            return []
        for s in red_steps:
            if s > idx:
                downstream.append(f"red_step_{s}")

    return downstream


def _parse_override_step_list(raw_steps) -> list[int]:
    """Lightweight step-list parser (avoids importing occupier module)."""
    if not raw_steps:
        return []
    if isinstance(raw_steps, int):
        return [raw_steps] if raw_steps > 0 else []
    if isinstance(raw_steps, (list, tuple, set)):
        # The validated run config carries the lists as lists (['1', '2']);
        # their text form "['1', '2']" would parse as no step at all.
        raw_steps = ",".join(str(x) for x in raw_steps)
    tokens = str(raw_steps).replace(";", ",").split(",")
    result: list[int] = []
    for tok in tokens:
        tok = tok.strip()
        if not tok:
            continue
        try:
            v = int(tok)
            if v > 0:
                result.append(v)
        except ValueError:
            continue
    return sorted(set(result))


def _invalidate_stage_files(base_name: str, workspace_root: Path) -> None:
    """Remove .inp and .fprint files for a stage so recalc reruns it.

    The ``.out`` is deliberately kept: the stage is rerun because it is in the
    force set, not because its output is missing, and deleting a finished
    ``.out`` is what left junk in its place whenever the rerun failed. The
    recalc wrapper moves it aside and restores it unless the rerun is complete.
    The run's ``minimum_flags.json`` goes with the inputs: the rerun rebuilds
    the record from its own results (``delfin/workflows/engine/verified_minimum.py``),
    so no stage inherits a note from a run whose inputs are gone -- stale
    flags never survive into a rerun's first stage.
    """
    for suffix in (".inp", ".inp.fprint"):
        path = workspace_root / f"{base_name}{suffix}"
        if path.exists():
            try:
                path.unlink()
                logger.info("[recalc] Removed downstream %s (override cascade)", path.name)
            except Exception as exc:  # noqa: BLE001
                logger.warning("[recalc] Could not remove %s: %s", path.name, exc)
    record = workspace_root / "minimum_flags.json"
    if record.exists():
        try:
            record.unlink()
            logger.info("[recalc] Removed minimum_flags.json (override cascade: "
                        "the rerun rebuilds the record)")
        except Exception as exc:  # noqa: BLE001
            logger.warning("[recalc] Could not remove minimum_flags.json: %s", exc)


def _write_occuper_or_classic_failure_line(workspace_root: Path, failed_desc: str) -> None:
    """One line in DELFIN.txt naming why the run had no result.

    A classic ORCA job that failed (or an OCCUPIER stage without a finished
    FoB) leaves nothing to report; without this line the report of the run
    reads as a finished one.
    """
    line = f"Run failed: no result; first error: {failed_desc}"
    logger.error(line)
    target = Path(workspace_root) / "DELFIN.txt"
    try:
        target.parent.mkdir(parents=True, exist_ok=True)
        with open(target, "a", encoding="utf-8") as handle:
            handle.write(line + "\n")
    except OSError as exc:  # noqa: BLE001 - the report is written, not the failure
        logger.warning("Could not write failure line to DELFIN.txt: %s", exc)


def _parse_occupier_overrides(raw_tokens: list[str]) -> dict[str, int]:
    """Parse --occupier-override tokens into a mapping of folder -> preferred index."""
    overrides: dict[str, int] = {}
    for raw in raw_tokens:
        token_str = str(raw or "").strip()
        if not token_str:
            continue
        for entry in token_str.split(","):
            candidate = entry.strip()
            if not candidate:
                continue
            if "=" not in candidate:
                raise ValueError(f"Invalid --occupier-override entry '{candidate}' (expected <stage>=<index>).")
            folder, value = candidate.split("=", 1)
            folder = folder.strip()
            if not folder:
                raise ValueError("Missing OCCUPIER folder name in --occupier-override.")
            if not folder.endswith("_OCCUPIER"):
                folder = f"{folder}_OCCUPIER"
            try:
                idx = int(value.strip())
            except ValueError:
                raise ValueError(f"Invalid preferred index '{value}' for {folder} (must be an integer).") from None
            if idx <= 0:
                raise ValueError(f"Preferred index for {folder} must be positive.")
            overrides[folder] = idx
    return overrides


def _override_output_path(folder_name: str, workspace_root: Path) -> Path:
    base = folder_name[:-len("_OCCUPIER")] if folder_name.endswith("_OCCUPIER") else folder_name
    return (workspace_root / f"{base}.out").resolve()


#: Result codes of :func:`_rewrite_occupier_preferred_index`.
_OCC_REWRITE_OK = "ok"
_OCC_REWRITE_READ_FAILED = "read_failed"
_OCC_REWRITE_LINE_MISSING = "line_missing"


def _rewrite_occupier_preferred_index(
    occ_path: Path,
    preferred_index: int,
    folder_label: str,
    origin: str,
) -> str:
    """Rewrite one OCCUPIER.txt to a new Preferred Index, with provenance.

    The ONE mechanism a preferred-index override needs on the file: replace
    the Preferred Index line, refresh the ``(Manual Override Applied: ...)``
    marker, and retag the FINAL SINGLE POINT ENERGY listing
    (``<-- OVERRIDE`` / ``<-- was PREFERRED (pre-override)``) so the file
    records what was picked automatically vs. what the override forces.
    Both override sites call this -- the pre-OCCUPIER application in
    :func:`_apply_occupier_overrides` and the post-OCCUPIER reapplication in
    ``main`` -- so an overridden OCCUPIER.txt has the same shape no matter
    when the rewrite ran. Before this existed once, the post-OCCUPIER copy
    wrote the bare index and silently lost the marker and the retag.

    Returns ``_OCC_REWRITE_OK``, ``_OCC_REWRITE_READ_FAILED`` or
    ``_OCC_REWRITE_LINE_MISSING``; each caller decides what a miss costs it.
    A failed *write* still reports OK: the override is re-forced at runtime
    from the override map, so a file lagging behind is a warning, not a lost
    override.
    """
    try:
        content = occ_path.read_text(encoding="utf-8", errors="ignore")
    except Exception as exc:  # noqa: BLE001
        logger.error("Failed to read %s: %s", occ_path, exc)
        return _OCC_REWRITE_READ_FAILED

    # Capture the originally preferred index BEFORE rewriting, so we can
    # still flag it in the FSPE listing (traceability: what was picked
    # automatically vs. what the override forces).
    original_preferred: int | None = None
    _orig_marker = re.search(
        r"FINAL SINGLE POINT ENERGY \((\d+)\)[^\n]*<--\s*PREFERRED VALUE",
        content,
    )
    if _orig_marker:
        try:
            original_preferred = int(_orig_marker.group(1))
        except ValueError:
            original_preferred = None
    if original_preferred is None:
        _orig_idx_match = _PREFERRED_INDEX_RE.search(content)
        if _orig_idx_match:
            try:
                original_preferred = int(_orig_idx_match.group(2))
            except ValueError:
                original_preferred = None

    new_content, count = _PREFERRED_INDEX_RE.subn(rf"\g<1>{preferred_index}", content, count=1)
    if count == 0:
        logger.error("Preferred Index line not found in %s; override skipped.", occ_path)
        return _OCC_REWRITE_LINE_MISSING

    # Remove any existing override marker, then insert a fresh one
    # after the Preferred Index line.
    from datetime import date
    new_content = _OVERRIDE_MARKER_RE.sub("", new_content)
    override_marker = f"(Manual Override Applied: Index {preferred_index}, Date {date.today().isoformat()})"
    lines = new_content.splitlines(True)
    out_lines: list[str] = []
    for line in lines:
        out_lines.append(line)
        if _PREFERRED_INDEX_RE.search(line):
            out_lines.append(override_marker + "\n")
    new_content = "".join(out_lines)

    def _retag_fspe(match: re.Match) -> str:
        head = match.group(1)
        idx_str = match.group(2)
        try:
            idx_val = int(idx_str)
        except ValueError:
            return match.group(0)
        if idx_val == preferred_index:
            return f"{head} <-- OVERRIDE"
        if original_preferred is not None and idx_val == original_preferred:
            return f"{head} <-- was PREFERRED (pre-override)"
        return head

    new_content = _FSPE_LINE_RE.sub(_retag_fspe, new_content)

    try:
        if new_content != content:
            occ_path.write_text(new_content, encoding="utf-8")
        logger.info("[recalc] Set Preferred Index in %s to %d (%s)", folder_label, preferred_index, origin)
    except Exception as exc:  # noqa: BLE001
        logger.warning("Could not rewrite %s (will still force override at runtime): %s", occ_path, exc)
    return _OCC_REWRITE_OK


def _apply_occupier_overrides(
    overrides: dict[str, int],
    workspace_root: Path,
    config: dict,
    force_outputs: set[Path],
) -> bool:
    """Rewrite OCCUPIER preferred indices and refresh propagated files."""
    if not overrides:
        return True

    ok = True
    override_map = config.setdefault("_occ_preferred_override", {})
    cache = config.get('_occ_results_runtime')
    for folder_name, preferred_index in overrides.items():
        folder_path = workspace_root / folder_name
        occ_path = folder_path / "OCCUPIER.txt"
        forced_out_path = _override_output_path(folder_name, workspace_root)

        if not occ_path.exists():
            logger.error("Cannot apply --occupier-override: missing %s", occ_path)
            ok = False
            continue

        rewrite = _rewrite_occupier_preferred_index(
            occ_path, preferred_index, folder_name, "--occupier-override"
        )
        if rewrite == _OCC_REWRITE_READ_FAILED:
            ok = False
            continue
        if rewrite == _OCC_REWRITE_LINE_MISSING:
            ok = False

        if isinstance(cache, dict):
            cache.pop(folder_name, None)

        try:
            result = read_occupier_file(
                str(folder_path),
                "OCCUPIER.txt",
                None,
                None,
                None,
                config,
                verbose=False,
                preferred_index_override=preferred_index,
                skip_file_copy=False,  # Override: refresh parent input_*_OCCUPIER.xyz/.gbw to preferred index
            )
        except Exception as exc:  # noqa: BLE001
            logger.error("Failed to refresh OCCUPIER artifacts for %s: %s", folder_name, exc)
            force_outputs.discard(forced_out_path)
            ok = False
            continue

        if not result or len(result) < 3 or result[2] is None:
            logger.error(
                "Override for %s did not yield a valid preferred entry (index %s).",
                folder_name,
                preferred_index,
            )
            ok = False
            continue

        force_outputs.add(forced_out_path)
        try:
            override_map[folder_name] = int(preferred_index)
        except Exception:
            override_map[folder_name] = preferred_index

        # Fix: also record the override in .delfin_occ_auto_state.json.
        # Without this, the state file keeps the pre-override winner and
        # downstream consumers (e.g. the CO2 coordinator chain via
        # _spin_from_state_json) read the stale multiplicity, silently
        # ignoring the manual override.
        try:
            from delfin.occupier_auto import record_auto_preference, infer_parity_from_m
            from delfin.occupier_sequences import infer_species_delta
            from delfin.copy_helpers import extract_preferred_spin
            # The authoritative m/BS for the override is the winning entry
            # in OCCUPIER.txt itself (retagged "<-- OVERRIDE"), not the
            # rule-based sequence replay, which may renumber indices.
            m_val, bs_val = extract_preferred_spin(folder_path)
            if m_val is not None:
                parity = infer_parity_from_m(m_val)
                if parity is not None:
                    _delta = infer_species_delta(folder_path)
                    record_auto_preference(
                        parity, int(preferred_index), _delta,
                        m_value=m_val, bs_value=bs_val,
                        root=workspace_root,
                    )
                    logger.info(
                        "[recalc] Recorded override in auto-state: delta=%s index=%s m=%s BS=%s (%s)",
                        _delta, preferred_index, m_val, bs_val, folder_name,
                    )
        except Exception as exc:  # noqa: BLE001
            logger.warning("Could not update auto-state for %s: %s", folder_name, exc)

        # Wipe all top-level classic artefacts for this stage so the pipeline
        # rebuilds `{base}.inp` with OPT+FREQ keywords and reruns ORCA on the
        # new geometry/multiplicity/BS. The OCCUPIER folder only stores OPT
        # results (frequency_calculation_OCCUPIER=no), so promoting those
        # directly would strip Gibbs data needed for E_red/E_ox potentials.
        # Instead, let `read_xyz_and_create_input3` (engine/occupier.py)
        # regenerate the full OPT+FREQ input from the refreshed
        # `input_{folder}.xyz`/`.gbw` (copied above via skip_file_copy=False).
        #
        # The `.out` is NOT in this list. The rerun is forced by the force set
        # (added below), so removing the output is not what makes it happen --
        # and it was what lost a finished result: a rerun that failed or wrote
        # junk left that junk where the good output had been. The recalc
        # wrapper keeps it aside and restores it unless the rerun is complete.
        base_name = folder_name.replace("_OCCUPIER", "") if folder_name.endswith("_OCCUPIER") else folder_name
        for ext in ("inp", "inp.fprint", "xyz", "gbw", "hess", "engrad", "opt", "property.txt", "densities", "densitiesinfo", "bibtex"):
            p = workspace_root / f"{base_name}.{ext}"
            if p.exists():
                try:
                    p.unlink()
                    logger.info("[recalc] Removed stale %s (override → forces OPT+FREQ rerun)", p.name)
                except Exception as exc:  # noqa: BLE001
                    logger.warning("[recalc] Could not remove %s: %s", p, exc)
        # Trajectory file uses different naming
        trj = workspace_root / f"{base_name}_trj.xyz"
        if trj.exists():
            try:
                trj.unlink()
            except Exception:
                pass

    # Invalidate downstream stages so the entire chain gets recalculated
    for folder_name in overrides:
        downstream = _downstream_stages(folder_name, config)
        for ds_base in downstream:
            ds_out = (workspace_root / f"{ds_base}.out").resolve()
            force_outputs.add(ds_out)
            _invalidate_stage_files(ds_base, workspace_root)
            # Also clear the runtime cache for downstream OCCUPIER folders
            ds_folder = f"{ds_base}_OCCUPIER"
            if isinstance(cache, dict):
                cache.pop(ds_folder, None)
            logger.info(
                "[recalc] Downstream stage %s will be recalculated (cascade from override)",
                ds_base,
            )

    # Store overrides for post-OCCUPIER reapplication
    if overrides:
        config["_occ_overrides_pending_rewrite"] = dict(overrides)

    # CO2 coordination cascade: any override upstream of the CO2 species must
    # force regeneration of the CO2 workspace (new multiplicity/charge/geom)
    # and invalidate all ORCA outputs inside CO2_coordination/.
    if overrides and _is_enabled_flag(config.get("co2_coordination", "off")):
        try:
            from delfin.co2.chain_setup import species_delta_to_name
            delta = int(config.get("co2_species_delta", 0) or 0)
            co2_species = species_delta_to_name(delta)
        except Exception:
            co2_species = None

        def _folder_cascades_into(folder: str, target_species: str) -> bool:
            base = folder[:-len("_OCCUPIER")] if folder.endswith("_OCCUPIER") else folder
            if base == target_species:
                return True
            if base == "initial":
                return True
            if base.startswith("red_step_") and target_species.startswith("red_step_"):
                try:
                    return int(base.split("_")[-1]) <= int(target_species.split("_")[-1])
                except ValueError:
                    return False
            if base.startswith("ox_step_") and target_species.startswith("ox_step_"):
                try:
                    return int(base.split("_")[-1]) <= int(target_species.split("_")[-1])
                except ValueError:
                    return False
            return False

        if co2_species and any(_folder_cascades_into(f, co2_species) for f in overrides):
            co2_dir = workspace_root / "CO2_coordination"
            if co2_dir.is_dir():
                # Nuke the entire CO2 workspace — new multiplicity/charge/geometry
                # propagate in, so every downstream scan (orientation, relaxed
                # surface, final complex alignment) must be recomputed.
                # `setup_co2_from_delfin` will rebuild it from scratch.
                import shutil as _shutil
                try:
                    _shutil.rmtree(co2_dir)
                    logger.info("[recalc] Deleted CO2_coordination/ entirely (override cascade — full rebuild)")
                except Exception as exc:  # noqa: BLE001
                    logger.warning("[recalc] Could not delete %s: %s", co2_dir, exc)

    return ok

_DIR_SIGNATURES: tuple[tuple[str, ...], ...] = (
    ("XTB.inp", "output_XTB.out", "XTB.xyz"),
    ("XTB_GOAT.inp", "output_XTB_GOAT.out", "XTB_GOAT.globalminimum.xyz"),
    ("XTB_SOLVATOR.inp", "output_XTB_SOLVATOR.out", "XTB_SOLVATOR.solvator.xyz"),
    ("CREST.out", "crest_best.xyz", "initial_opt.xyz"),
)


def _dir_has_known_signature(path: Path) -> bool:
    """Check if a directory contains marker files from helper workflows."""
    try:
        if not path.is_dir():
            return False
    except OSError:
        return False

    for markers in _DIR_SIGNATURES:
        for marker in markers:
            if (path / marker).exists():
                return True
    return False


def _is_workspace_artifact(entry: Path) -> bool:
    """Return True if the given filesystem entry looks like a DELFIN artifact."""
    name = entry.name
    step_file_names, step_file_glob_patterns = _get_step_file_patterns()
    if entry.is_dir():
        if name in _SAFE_DIR_NAMES:
            return True
        if any(fnmatch.fnmatch(name, pattern) for pattern in _SAFE_DIR_PATTERNS):
            return True
        if _dir_has_known_signature(entry):
            return True
        return False

    if name in _SAFE_FILE_NAMES:
        return True
    if any(fnmatch.fnmatch(name, pattern) for pattern in _SAFE_FILE_GLOBS):
        return True
    if name in step_file_names:
        return True
    if any(fnmatch.fnmatch(name, pattern) for pattern in step_file_glob_patterns):
        return True
    return False


def _run_cleanup_subcommand(argv: list[str]) -> int:
    """Handle `delfin cleanup` invocations."""
    parser = argparse.ArgumentParser(
        prog="delfin cleanup",
        description="Remove DELFIN scratch artifacts and optionally stop ORCA jobs.",
    )
    parser.add_argument(
        "--orca",
        action="store_true",
        help="Terminate ORCA subprocesses and remove OCCUPIER scratch folders.",
    )
    parser.add_argument(
        "--dry-run",
        action="store_true",
        help="Show what would be removed without deleting files or stopping processes.",
    )
    parser.add_argument(
        "--workspace",
        default=".",
        help="Workspace directory (default: current directory).",
    )
    parser.add_argument(
        "--scratch",
        default=None,
        help="Override scratch directory (defaults to runtime dir or workspace).",
    )
    args = parser.parse_args(argv)

    workspace = resolve_path(args.workspace)
    if args.scratch:
        scratch = resolve_path(args.scratch)
    else:
        scratch = get_runtime_dir() if args.workspace == "." else workspace

    if args.orca:
        report = cleanup_orca(workspace, scratch_root=scratch, dry_run=args.dry_run)
        print(f"Workspace: {report['workspace']}")
        print(f"Scratch:   {report['scratch_root']}")
        print(f"ORCA processes detected: {report['processes_found']}")
        for entry in report["terminated_groups"]:
            print(f"  pgid {entry['pgid']}: {entry['status']} (pids={entry['pids']})")
        if report["occuper_dirs_kept"]:
            print("Kept OCCUPIER folders (resume state, not scratch):")
            for path in report["occuper_dirs_kept"]:
                print(f"  {path}")
        if report["scratch_dirs_removed"]:
            print("Removed ORCA scratch directories:")
            for path in report["scratch_dirs_removed"]:
                print(f"  {path}")
        if not args.dry_run:
            print(f"Deleted {report['files_removed']} temporary file(s).")
        else:
            print("Dry run completed — no files deleted.")
        return 0

    removed = cleanup_all(str(scratch), dry_run=args.dry_run)
    if args.dry_run:
        print(f"Dry run: cleanup would affect files under {scratch}")
    else:
        print(f"Removed {removed} temporary file(s) under {scratch}")
    return 0


def _iter_delfin_procs(workspace: Path) -> list[dict]:
    """Return DELFIN processes whose cwd matches workspace."""
    procs: list[dict] = []
    try:
        ws = workspace.resolve()
    except Exception:
        ws = workspace

    proc_root = Path("/proc")
    for pid_dir in proc_root.iterdir():
        if not pid_dir.name.isdigit():
            continue
        try:
            pid = int(pid_dir.name)
        except ValueError:
            continue
        try:
            cwd = Path(os.readlink(pid_dir / "cwd")).resolve()
        except Exception:
            continue
        if cwd != ws:
            continue

        try:
            raw_cmd = (pid_dir / "cmdline").read_bytes()
            if not raw_cmd:
                continue
            tokens = [tok for tok in raw_cmd.split(b"\0") if tok]
            text_tokens = [tok.decode(errors="ignore") for tok in tokens]
        except Exception:
            continue

        joined = " ".join(text_tokens).lower()
        if "delfin" not in joined:
            continue

        try:
            pgid = os.getpgid(pid)
        except Exception:
            pgid = None

        procs.append({
            "pid": pid,
            "pgid": pgid,
            "cmd": " ".join(text_tokens),
            "cwd": str(cwd),
        })
    return procs


def _run_co2_subcommand(argv: list[str]) -> int:
    """Handle `delfin co2` invocations."""
    parser = argparse.ArgumentParser(
        prog="delfin co2",
        description="CO2 Coordinator - Align complex, place CO2, and run orientation/distance scans.",
    )
    parser.add_argument(
        "--define",
        action="store_true",
        help="Generate CONTROL.txt and co2.xyz templates and exit.",
    )
    parser.add_argument(
        "--force",
        action="store_true",
        help="Overwrite existing files when using --define.",
    )
    parser.add_argument(
        "--recalc",
        action="store_true",
        help="Recalculate only incomplete or missing orientation scan calculations.",
    )
    parser.add_argument(
        "--charge",
        type=int,
        help="Charge for the system (replaces [CHARGE] in template).",
    )
    parser.add_argument(
        "--multiplicity",
        type=int,
        help="Multiplicity for the system (replaces [MULTIPLICITY] in template).",
    )
    parser.add_argument(
        "--solvent",
        type=str,
        help="Solvent for the system (replaces [SOLVENT] in template), e.g., DMF.",
    )
    parser.add_argument(
        "--metal",
        type=str,
        help="Metal symbol (replaces [METAL] in template), e.g., Fe.",
    )
    parser.add_argument(
        "--broken_sym",
        type=str,
        help="Additional ORCA keywords (e.g., '%%SCF BrokenSym 5,5 END' for broken symmetry).",
    )
    args = parser.parse_args(argv)

    # Import CO2_Coordinator6 main function
    try:
        from delfin.co2.CO2_Coordinator6 import main as co2_main, write_default_files
    except ImportError as exc:
        print(f"Error: Could not import CO2 Coordinator module: {exc}")
        return 1

    # Handle --define mode
    if args.define:
        try:
            write_default_files(
                charge=args.charge,
                multiplicity=args.multiplicity,
                solvent=args.solvent,
                metal=args.metal,
                broken_sym=args.broken_sym,
                overwrite=args.force,
            )
            return 0
        except Exception as exc:
            print(f"Error during CO2 template generation: {exc}")
            return 1

    # Normal run mode - execute CO2 coordinator workflow
    try:
        # Recalc is the same mode as everywhere else in DELFIN: without the
        # shared setup the coordinator gets DELFIN_CO2_RECALC but no
        # DELFIN_RECALC, and its skip test (smart_recalc.should_skip) answers
        # False for every finished angle.
        if args.recalc:
            os.environ["DELFIN_CO2_RECALC"] = "1"
            _enter_recalc_mode()
        co2_main()
        return 0
    except Exception as exc:
        print(f"Error during CO2 Coordinator execution: {exc}")
        import traceback
        traceback.print_exc()
        return 1


def _run_run_orca_subcommand(argv: list[str]) -> int:
    """Handle `delfin run_orca` invocations - run ORCA with a .inp file."""
    parser = argparse.ArgumentParser(
        prog="delfin run_orca",
        description="Run ORCA calculation with a .inp file in the current directory.",
    )
    parser.add_argument(
        "input_file",
        nargs="?",
        default=None,
        help="ORCA input file (.inp). If not specified, uses first .inp file in current directory.",
    )
    parser.add_argument(
        "--input", "-i",
        dest="input_opt",
        default=None,
        help="ORCA input file (.inp) - alternative to positional argument.",
    )
    parser.add_argument(
        "--output", "-o",
        default=None,
        help="Output file path. Defaults to <basename>.out",
    )
    args = parser.parse_args(argv)

    # Determine input file
    input_file = args.input_file or args.input_opt
    if input_file is None:
        # Search for .inp file in current directory
        inp_files = list(Path(".").glob("*.inp"))
        if not inp_files:
            print("Error: No .inp file found in current directory.")
            print("Usage: delfin run_orca [input.inp] or delfin run_orca --input input.inp")
            return 1
        if len(inp_files) > 1:
            print(f"Multiple .inp files found: {[f.name for f in inp_files]}")
            print("Please specify which file to use: delfin run_orca <filename.inp>")
            return 1
        input_file = str(inp_files[0])

    input_path = Path(input_file)
    if not input_path.exists():
        print(f"Error: Input file not found: {input_file}")
        return 1

    if not input_path.suffix.lower() == ".inp":
        print(f"Warning: Input file does not have .inp extension: {input_file}")

    # Determine output file
    if args.output:
        output_file = args.output
    else:
        output_file = str(input_path.with_suffix(".out"))

    print(f"Running ORCA with input: {input_file}")
    print(f"Output will be written to: {output_file}")

    # Run ORCA using the existing run_orca function
    success = run_orca(str(input_path), output_file)

    if success:
        print(f"ORCA calculation completed successfully.")
        print(f"Results: {output_file}")
        return 0
    else:
        print(f"ORCA calculation failed. Check {output_file} for details.")
        return 1


def _run_stop_subcommand(argv: list[str]) -> int:
    """Handle `delfin stop` invocations."""
    parser = argparse.ArgumentParser(
        prog="delfin stop",
        description="Send a signal to running DELFIN processes in a workspace (graceful stop).",
    )
    parser.add_argument(
        "--workspace",
        default=".",
        help="Workspace directory (default: current directory).",
    )
    parser.add_argument(
        "--signal",
        default="INT",
        choices=["INT", "TERM", "KILL"],
        help="Signal to send (default: INT).",
    )
    parser.add_argument(
        "--dry-run",
        action="store_true",
        help="Show matching processes without signaling.",
    )
    parser.add_argument(
        "--cleanup",
        action="store_true",
        help=(
            "After signaling, run DELFIN cleanup in the workspace (remove "
            "temporary artifacts and .orca_scratch; keep the *_OCCUPIER "
            "stage directories as resume state)."
        ),
    )
    parser.add_argument(
        "--wait-seconds",
        type=float,
        default=3.0,
        help="Seconds to wait for processes to exit before cleanup when --cleanup is set (default: 3).",
    )
    args = parser.parse_args(argv)

    workspace = resolve_path(args.workspace)
    self_pid = os.getpid()
    try:
        self_pgid = os.getpgid(self_pid)
    except Exception:
        self_pgid = None
    procs = _iter_delfin_procs(workspace)
    if not procs:
        print(f"No DELFIN process found in {workspace}")
        return 1

    sig_map = {
        "INT": signal.SIGINT,
        "TERM": signal.SIGTERM,
        "KILL": signal.SIGKILL,
    }
    sig = sig_map[args.signal]

    signaled: list[tuple[int, Optional[int], str]] = []
    for proc in procs:
        pid = proc["pid"]
        pgid = proc["pgid"]
        # Avoid signaling the stop command itself
        if pid == self_pid or (self_pgid is not None and pgid == self_pgid):
            continue
        label = f"pid={pid}, pgid={pgid}, cmd={proc['cmd']}"
        print(f"Found DELFIN: {label}")
        if args.dry_run:
            continue
        try:
            if pgid is not None and hasattr(os, "killpg"):
                os.killpg(pgid, sig)
                print(f"  Sent {args.signal} to process group {pgid}")
            else:
                os.kill(pid, sig)
                print(f"  Sent {args.signal} to pid {pid}")
            signaled.append((pid, pgid, label))
        except ProcessLookupError:
            print("  Process already exited")
        except Exception as exc:  # noqa: BLE001
            print(f"  Failed to send signal: {exc}")

    # Optional escalation if processes ignore SIGINT/TERM
    def _still_alive(items: list[tuple[int, Optional[int], str]]) -> list[tuple[int, Optional[int], str]]:
        return [(pid, pgid, lbl) for pid, pgid, lbl in items if Path(f"/proc/{pid}").exists()]

    def _send(sig_to_send: int, entries: list[tuple[int, Optional[int], str]], label: str) -> None:
        for pid, pgid, lbl in entries:
            try:
                if pgid is not None and hasattr(os, "killpg"):
                    os.killpg(pgid, sig_to_send)
                    print(f"  {label}: sent {signal.strsignal(sig_to_send)} to pgid {pgid} ({lbl})")
                else:
                    os.kill(pid, sig_to_send)
                    print(f"  {label}: sent {signal.strsignal(sig_to_send)} to pid {pid} ({lbl})")
            except ProcessLookupError:
                pass
            except Exception as exc:  # noqa: BLE001
                print(f"  {label}: failed to signal {lbl}: {exc}")

    if not args.dry_run and signaled:
        if args.wait_seconds > 0:
            deadline = time.time() + args.wait_seconds
            while time.time() < deadline:
                remaining = _still_alive(signaled)
                if not remaining:
                    break
                time.sleep(0.2)
        remaining = _still_alive(signaled)
        if remaining and args.signal == "INT":
            _send(signal.SIGTERM, remaining, "escalate")
            time.sleep(1.0)
            remaining = _still_alive(remaining)
        if remaining:
            _send(signal.SIGKILL, remaining, "force-kill")

    if args.cleanup and not args.dry_run:
        scratch = get_runtime_dir() if args.workspace == "." else workspace
        try:
            report = cleanup_orca(workspace, scratch_root=scratch, dry_run=False)
            print(f"Workspace: {report['workspace']}")
            print(f"Scratch:   {report['scratch_root']}")
            print(f"ORCA processes detected: {report['processes_found']}")
            for entry in report["terminated_groups"]:
                print(f"  pgid {entry['pgid']}: {entry['status']} (pids={entry['pids']})")
            if report["occuper_dirs_kept"]:
                print("Kept OCCUPIER folders (resume state, not scratch):")
                for path in report["occuper_dirs_kept"]:
                    print(f"  {path}")
            if report["scratch_dirs_removed"]:
                print("Removed ORCA scratch directories:")
                for path in report["scratch_dirs_removed"]:
                    print(f"  {path}")
            print(f"Deleted {report['files_removed']} temporary file(s).")
        except Exception as exc:  # noqa: BLE001
            print(f"Cleanup after stop failed: {exc}")
        try:
            removed = cleanup_all(str(scratch), dry_run=False)
            print(f"Removed {removed} temporary file(s) under {scratch}")
        except Exception as exc:  # noqa: BLE001
            print(f"Cleanup_all failed: {exc}")
    return 0


def _normalize_input_file(config, control_path: Path) -> str:
    return normalize_input_file(config, control_path)


def _safe_keep_set(control_path: Path) -> set[str]:
    """Determine filenames that must be preserved during purge."""
    keep: set[str] = {control_path.name}
    if control_path.exists():
        try:
            cfg = read_control_file(str(control_path))
            input_entry = cfg.get('input_file')
            if input_entry:
                keep.add(Path(input_entry).name)
        except Exception as exc:  # noqa: BLE001
            logger.warning("Could not parse CONTROL.txt while preparing purge: %s", exc)
    # Always keep fallback input.txt if CONTROL is missing or invalid
    keep.add("input.txt")
    # start.txt must always be purged, never kept
    keep.discard("start.txt")
    return keep


def _purge_workspace(root: Path, keep_names: set[str]) -> tuple[list[str], list[str]]:
    """Remove all workspace entries under root except keep_names."""
    removed: list[str] = []
    skipped: list[str] = []
    for entry in sorted(root.iterdir(), key=lambda p: p.name):
        name = entry.name
        if name in keep_names:
            continue
        try:
            is_symlink = entry.is_symlink()
        except OSError as exc:  # noqa: BLE001
            logger.warning("Failed to inspect %s: %s", entry, exc)
            skipped.append(name)
            continue

        try:
            if is_symlink or entry.is_file():
                entry.unlink()
            elif entry.is_dir():
                shutil.rmtree(entry)
            removed.append(name)
        except FileNotFoundError:
            continue
        except Exception as exc:  # noqa: BLE001
            logger.warning("Failed to remove %s: %s", entry, exc)
            skipped.append(name)
    return removed, skipped


def _is_delfin_workspace(root: Path) -> bool:
    """Check if the directory looks like a DELFIN workspace.

    Returns True if we find typical DELFIN artifacts (OCCUPIER folders,
    .inp/.out files, delfin_run.log, etc.), indicating this is a workspace
    where a DELFIN run has been executed.
    """
    # Check for typical DELFIN artifacts
    delfin_indicators = [
        "delfin_run.log",           # Main run log
        "initial_OCCUPIER",         # OCCUPIER folders
        "red_step_1_OCCUPIER",
        "red_step_2_OCCUPIER",
        "red_step_3_OCCUPIER",
        "ox_step_1_OCCUPIER",
        "ox_step_2_OCCUPIER",
        "ox_step_3_OCCUPIER",
        "XTB_OPT",                  # XTB folders
        "XTB_GOAT",
        "XTB_SOLVATOR",
        "CREST",
    ]

    # Check if any indicator exists
    for indicator in delfin_indicators:
        if (root / indicator).exists():
            return True

    # Check for .inp/.out files (typical ORCA outputs)
    has_inp = any(root.glob("*.inp"))
    has_out = any(root.glob("*.out"))

    if has_inp and has_out:
        return True

    # Check for ORCA temporary/output files (e.g., *.tmp, *.gbw_hs, *.scfgrad.inp)
    # These indicate an ORCA calculation has been run in this directory
    orca_patterns = ["*.tmp", "*.gbw_hs", "*.scfgrad.inp", "*.hostnames"]
    for pattern in orca_patterns:
        if any(root.glob(pattern)):
            return True

    return False


def _confirm_purge(root: Path) -> bool:
    """Confirm purge operation with safety checks."""
    # Safety check: Is this a DELFIN workspace?
    if not _is_delfin_workspace(root):
        print("⚠️  WARNING: This directory does NOT appear to be a DELFIN workspace!")
        print("   No typical DELFIN artifacts found (OCCUPIER folders, .inp/.out files, etc.)")
        print(f"   Current directory: {root.absolute()}")
        print()
        try:
            confirm = input("Are you ABSOLUTELY SURE you want to purge this directory? [yes/NO]: ")
        except EOFError:
            return False
        if confirm.strip().lower() != "yes":
            return False
        print()

    # Standard confirmation
    prompt = (
        "This will delete all files/folders in the workspace while keeping CONTROL.txt and the "
        "referenced input file. Continue? [y/N]: "
    )
    try:
        reply = input(prompt)
    except EOFError:
        return False
    if reply is None:
        return False
    return reply.strip().lower() in {"y", "yes"}


def _sync_occupier_spin_metadata(ctx: PipelineContext, config: dict) -> None:
    """Load preferred OCCUPIER multiplicity/BS for reporting."""
    occ_folder = ctx.control_file_path.parent / "initial_OCCUPIER"
    mult, bs = extract_preferred_spin(occ_folder)
    if mult is None:
        return
    ctx.extra['multiplicity_0'] = mult
    config['multiplicity_0'] = mult
    label = f"{mult} (BS {bs})" if bs else str(mult)
    ctx.extra['multiplicity_label'] = label
    config['_multiplicity_display'] = label


def _is_enabled_flag(value: object) -> bool:
    """Interpret typical ON/OFF config values."""
    return str(value or "").strip().lower() in {"on", "yes", "true", "1"}


def _run_inputs_as_read(control_file_path: Path, config: dict) -> tuple:
    """The CONTROL text and the geometry input text this run starts from (None where unreadable)."""
    try:
        control_text = control_file_path.read_text(encoding="utf-8", errors="replace")
    except OSError:
        control_text = None
    entry = str(config.get("input_file") or "input.txt").strip() or "input.txt"
    geometry_path = Path(entry) if Path(entry).is_absolute() else control_file_path.parent / entry
    try:
        geometry_text = geometry_path.read_text(encoding="utf-8", errors="replace")
    except OSError:
        geometry_text = None
    return control_text, geometry_text


def _note_control_change(config: dict, workspace_root: Path, control_text, geometry_text) -> None:
    """Tell the workflows what an edit since the last completed run reaches (recalc_control)."""
    if control_text is None:
        return
    change = recalc_control.change_since_last_run(workspace_root, control_text, geometry_text)
    config["_recalc_change"] = change
    smart = smart_recalc.smart_mode_enabled()
    smart_recalc.mark_control_edited(smart and change is not None and change.computation)
    if change is None:
        logger.info("[recalc] No record of the CONTROL the finished jobs were computed with; "
                    "finished jobs are kept as they are.")
        return
    if not change.keys and not change.input_changed:
        logger.info("[recalc] CONTROL unchanged since the last completed run.")
        return
    logger.info("[recalc] Changed since the last completed run: %s.", change.describe())
    if not smart:
        logger.warning("[recalc] Classic recalc keeps every finished job; the change reaches only "
                       "jobs that were not finished. Smart recalc computes what it changes.")
        return
    config["_recalc_rebuild_structure"] = change.structure
    config["_recalc_regenerate_fob_inputs"] = change.reaches_occupier_fobs
    config["_recalc_regenerate_main_inputs"] = change.reaches_occupier_frequency_jobs
    if change.structure:
        logger.info("[recalc] The starting structure is built again, and what follows from it.")
    elif change.reaches_occupier_frequency_jobs:
        logger.info("[recalc] ORCA inputs are written anew (OCCUPIER %s); a job whose input "
                    "changed runs again.",
                    "configurations and frequency jobs" if change.reaches_occupier_fobs
                    else "frequency jobs")
    elif change.computation:
        logger.info("[recalc] The edit reaches no OCCUPIER input; OCCUPIER keeps its finished jobs.")


def _enter_recalc_mode(force_outputs: Optional[set[Path]] = None) -> None:
    """Put this process into recalc mode: one entry point for every path.

    Recalc is not a flag a single module can honour. What a finished job is
    skipped on lives in three places: ``DELFIN_RECALC`` (``smart_recalc.
    recalc_enabled()``), the wrappers that install that skip in front of
    every ORCA/xTB call site, and the modules that captured their own
    reference to such a function at import time. A dispatch path that reaches
    its own subcommand parser before ``main()`` has run this setup gets none
    of it: it can pass a flag down, but nothing downstream consults it, and
    finished jobs are computed again while the caller believes otherwise.
    """
    # IMPORTANT: override the global bindings so all call sites use the wrappers
    global run_orca, XTB, XTB_GOAT, run_crest_workflow, XTB_SOLVATOR

    # The globals below are populated by the lazy loader; calling it here means
    # a subcommand path cannot reach this helper with them still unbound.
    _load_full_cli_dependencies()

    os.environ["DELFIN_RECALC"] = "1"
    from delfin.common.spin_parity import mark_this_run_a_recalc
    mark_this_run_a_recalc(True)

    wrappers, _reals = setup_recalc_mode(force_outputs=force_outputs)

    # Swap in wrappers in THIS module
    run_orca = wrappers["run_orca"]
    XTB = wrappers["XTB"]
    XTB_GOAT = wrappers["XTB_GOAT"]
    run_crest_workflow = wrappers["run_crest_workflow"]
    XTB_SOLVATOR = wrappers["XTB_SOLVATOR"]

    # Patch other modules that captured their own references
    patch_modules_for_recalc(wrappers)


def _run_co2_recalc_if_enabled(config: dict, workspace_root: Path) -> bool:
    """Run CO2 coordinator in recalc mode when enabled via CONTROL."""
    if not _is_enabled_flag(config.get("co2_coordination", "off")):
        return True

    co2_dir = workspace_root / "CO2_coordination"
    co2_control = co2_dir / "CONTROL.txt"

    # Recover missing CO2 workspace from current DELFIN outputs if needed.
    if not co2_control.exists():
        delta_raw = config.get("co2_species_delta", 0)
        try:
            delta = int(delta_raw)
        except Exception:
            delta = 0
        try:
            from delfin.co2.chain_setup import setup_co2_from_delfin

            logger.info(
                "[recalc] CO2 workspace missing/incomplete. Recreating CO2_coordination (delta=%s).",
                delta,
            )
            setup_co2_from_delfin(workspace_root, delta)
        except Exception as exc:  # noqa: BLE001
            logger.error("[recalc] Failed to prepare CO2 workspace: %s", exc, exc_info=True)
            return False

    logger.info("[recalc] Starting CO2 Coordinator recalc in %s", co2_dir)
    prev_cwd = Path.cwd()
    prev_env = os.environ.get("DELFIN_CO2_RECALC")
    os.environ["DELFIN_CO2_RECALC"] = "1"
    try:
        from delfin.co2.CO2_Coordinator6 import main as co2_main

        os.chdir(co2_dir)
        co2_main()
        logger.info("[recalc] CO2 Coordinator recalc finished")
        return True
    except Exception as exc:  # noqa: BLE001
        logger.error("[recalc] CO2 Coordinator recalc failed: %s", exc, exc_info=True)
        return False
    finally:
        os.chdir(prev_cwd)
        if prev_env is None:
            os.environ.pop("DELFIN_CO2_RECALC", None)
        else:
            os.environ["DELFIN_CO2_RECALC"] = prev_env




def main(argv: list[str] | None = None) -> int:
    configure_logging()
    arg_list = list(argv if argv is not None else sys.argv[1:])
    if arg_list and arg_list[0] == "cluster":
        from delfin.cluster_bench.cli import main as _cluster_main

        return _cluster_main(arg_list[1:])
    if arg_list and arg_list[0] == "review":
        from delfin.review import main as _review_main

        return _review_main(arg_list[1:])
    if arg_list and arg_list[0] == "provenance":
        from delfin.provenance_record import main as _provenance_main

        return _provenance_main(arg_list[1:])
    if arg_list and arg_list[0] == "repro":
        # One reproducibility bundle per result: export / run / scan
        # (delfin/repro_bundle.py).
        from delfin.repro_bundle import main as _repro_main

        return _repro_main(arg_list[1:])
    if arg_list[:2] == ["weddell", "pick"]:
        # The frames of an ensemble that satisfy every condition of --where, in
        # fine order (the frame query, delfin/weddell/pick.py).
        from delfin.cli_weddell_pick import main as _weddell_pick_main

        return int(_weddell_pick_main(arg_list[2:]) or 0)
    if arg_list[:2] == ["weddell", "judge"]:
        # Every frame of an ensemble, judged in parallel with progress on stderr
        # (the dashboard's SORT FRAMES wrapper, delfin/common/weddell_judge.py).
        from delfin.cli_weddell_judge import main as _weddell_judge_main

        return int(_weddell_judge_main(arg_list[2:]) or 0)
    if arg_list and arg_list[0] == "weddell":
        # Weddell, the structure judge (delfin/weddell/README.md): measure / full /
        # coverage / inspect / check on an xyz, reference-free unless a
        # reference is configured.  Same entry as delfin-weddell and
        # python -m delfin.weddell.
        from delfin.weddell.eye import main as _weddell_main

        return int(_weddell_main(arg_list[1:]) or 0)
    if arg_list and arg_list[0] == "crystal-tables":
        # The crystal-tables folder (docs/crystal_tables.md): status / verify /
        # build / install of the crystal-derived tables of MANTA, WEDDELL and
        # the ranking.
        from delfin.crystaltables.cli import main as _crystal_tables_main

        return int(_crystal_tables_main(arg_list[1:]) or 0)
    if arg_list and arg_list[0] == "doctor":
        return _run_doctor_subcommand(arg_list[1:])
    if arg_list and arg_list[0] == "qm_check":
        return _run_qm_check_subcommand(arg_list[1:])
    if arg_list and arg_list[0] == "qm_run":
        return _run_qm_run_subcommand(arg_list[1:])
    if arg_list and arg_list[0] == "csp_check":
        return _run_csp_check_subcommand(arg_list[1:])
    if arg_list and arg_list[0] == "mlp_check":
        return _run_mlp_check_subcommand(arg_list[1:])
    if arg_list and arg_list[0] == "mlp_setup":
        from delfin.mlp_tools.setup_cli import main as _mlp_setup_main

        return _mlp_setup_main(arg_list[1:])
    if arg_list and arg_list[0] == "analysis_check":
        return _run_analysis_check_subcommand(arg_list[1:])
    if arg_list and arg_list[0] == "tadf_xtb":
        return _run_tadf_xtb_subcommand(arg_list[1:])
    if arg_list and arg_list[0] in {"hyperpol", "hyperpol_xtb"}:
        return _run_hyperpol_subcommand(arg_list[1:])
    if arg_list and arg_list[0] == "gibbs-profile":
        from delfin.gibbs_profile.cli import main as _gibbs_profile_main

        return _gibbs_profile_main(arg_list[1:])
    if arg_list and arg_list[0] == "chemdarwin":
        from .chemdarwin.cli import run_cli as _chemdarwin_cli

        return _chemdarwin_cli(arg_list[1:])
    if arg_list and arg_list[0] == "chain":
        from delfin.cli_chain import main as _chain_main

        return _chain_main(arg_list[1:])
    if arg_list and arg_list[0] == "tools":
        # A thin front end to delfin.installer.main: one list, one place.
        from delfin.cli_tools import main as _tools_main

        return _tools_main(arg_list[1:])

    if arg_list and arg_list[0] in {"--version", "-V"}:
        # Answered from delfin/__init__.py, BEFORE the parser and everything it
        # binds are imported. `--version` is a question about the install, not a
        # run: on an agent-only install (the chemistry stack in `[chem]`, not in
        # the core requirements) the full loader below raises ModuleNotFoundError
        # and the question went unanswered. cli_helpers' argparse action renders
        # the same string; a test holds the two to each other.
        from delfin import __version__

        print(f"DELFIN {__version__}")
        return 0

    _load_full_cli_dependencies()
    from delfin.workflows.gpu_stage import GlobalOptStageDone

    if arg_list and arg_list[0] == "cleanup":
        return _run_cleanup_subcommand(arg_list[1:])
    if arg_list and arg_list[0] == "stop":
        return _run_stop_subcommand(arg_list[1:])
    if arg_list and arg_list[0] == "co2":
        return _run_co2_subcommand(arg_list[1:])
    if arg_list and arg_list[0] == "run_orca":
        return _run_run_orca_subcommand(arg_list[1:])
    # ---- Parse flags first; --help/--version handled by argparse automatically ----
    parser = _build_parser()
    args, unknown = parser.parse_known_args(arg_list)
    if unknown:
        logger.error("Unknown argument(s): %s", " ".join(unknown))
        return 2

    try:
        occupier_overrides = _parse_occupier_overrides(getattr(args, "occupier_override", []) or [])
    except ValueError as exc:
        logger.error(str(exc))
        return 2

    RECALC_MODE = bool(getattr(args, "recalc", False))
    report_mode = getattr(args, "report", None)
    REPORT_TEXT = report_mode == "text"
    REPORT_DOCX = report_mode == "docx"
    workspace_arg = getattr(args, "workspace", ".") or "."
    workspace_hint = resolve_path(workspace_arg)
    if getattr(args, "control", "CONTROL.txt") == "CONTROL.txt":
        control_file_path = resolve_path(workspace_hint / "CONTROL.txt")
    else:
        control_file_path = resolve_path(args.control)
    workspace_root = control_file_path.parent
    if getattr(args, "json_output", None):
        candidate = Path(args.json_output)
        json_output_path = (workspace_root / candidate).resolve() if not candidate.is_absolute() else candidate.resolve()
    else:
        json_output_path = None
    force_rerun_outputs: set[Path] = {
        _override_output_path(name, workspace_root) for name in occupier_overrides
    } if RECALC_MODE else set()

    if occupier_overrides and not RECALC_MODE:
        logger.error("--occupier-override requires --recalc.")
        return 2

    os.environ["DELFIN_RECALC"] = "1" if RECALC_MODE else "0"
    # The CONTROL check's own record of the mode (an empty manual slot of a
    # folder that already ran is a warning in a recalc), set before the
    # CONTROL is read; never read back from the environment.
    from delfin.common.spin_parity import mark_this_run_a_recalc
    mark_this_run_a_recalc(RECALC_MODE)

    if RECALC_MODE:
        _enter_recalc_mode(force_rerun_outputs)


    # Only define template and exit
    if args.define:
        create_control_file(filename=str(control_file_path),
                            input_file=args.define,
                            overwrite=args.overwrite)
        return 0

    if getattr(args, "purge", False):
        keep = _safe_keep_set(control_file_path)
        # Ensure CONTROL itself is preserved even if named differently
        keep.add(control_file_path.name)

        if not _confirm_purge(workspace_root):
            print("Purge aborted.")
            return 0

        removed, skipped = _purge_workspace(workspace_root, keep)
        print(
            f"Workspace purged (removed {len(removed)} item(s); kept: {', '.join(sorted(keep))})."
        )
        if skipped:
            print("Skipped entries (not recognized as DELFIN artifacts):")
            for name in skipped:
                print(f"  {name}")
        return 0

    # Only cleanup and exit
    if args.cleanup:
        cleanup_all(str(get_runtime_dir()))
        print("Cleanup done.")
        return 0

    # JSON-only mode: build DELFIN_Data.json and exit
    if args.json and not any([report_mode, args.imag, args.recalc, args.define, args.purge, args.cleanup, args.afp]):
        try:
            output = save_esd_data_json(workspace_root, json_output_path)
            print(f"DELFIN data JSON written to: {output}")
            return 0
        except Exception as exc:  # noqa: BLE001
            logger.error("Failed to generate DELFIN_Data.json: %s", exc, exc_info=True)
            return 1

    # AFP-only mode: generate AFP plot and exit
    if args.afp and not any([report_mode, args.imag, args.recalc, args.define, args.purge, args.cleanup]):
        from .afp_plot import generate_afp_report
        try:
            output_png = generate_afp_report(workspace_root, fwhm=args.afp_fwhm)
            if output_png:
                print(f"AFP spectrum plot saved to: {output_png}")
                return 0
            else:
                logger.error("Failed to generate AFP plot - check if S0.out, S1.out, or T1.out exist")
                return 1
        except Exception as exc:  # noqa: BLE001
            logger.error("Failed to generate AFP plot: %s", exc, exc_info=True)
            return 1

    if occupier_overrides and (report_mode or getattr(args, "imag", False)):
        logger.error("--occupier-override is only supported for normal --recalc runs (not with --report/--imag).")
        return 2

    # Handle --report mode: recompute potentials from existing outputs
    if REPORT_TEXT:
        from .cli_report import run_report_mode
        from .config import parse_control_text

        # Read CONTROL.txt without validation – report only reads values.
        try:
            config = parse_control_text(
                control_file_path.read_text(encoding="utf-8")
            )
        except FileNotFoundError:
            logger.error("CONTROL file not found: %s", control_file_path)
            logger.error("Hint: run `delfin %s --define` or pass `--control /path/to/CONTROL.txt`.", workspace_arg)
            return 2

        return run_report_mode(config)
    if REPORT_DOCX:
        from .cli_report_docx import run_docx_report_mode
        from .config import parse_control_text

        try:
            config = parse_control_text(
                control_file_path.read_text(encoding="utf-8")
            )
        except FileNotFoundError:
            logger.error("CONTROL file not found: %s", control_file_path)
            logger.error("Hint: run `delfin %s --define` or pass `--control /path/to/CONTROL.txt`.", workspace_arg)
            return 2

        return run_docx_report_mode(
            workspace_root,
            config=config,
            afp_fwhm=args.afp_fwhm,
            json_output_path=json_output_path,
        )

    # Handle --imag mode: run IMAG elimination then report
    if getattr(args, "imag", False):
        from .cli_imag import run_imag_mode

        # Read CONTROL.txt
        try:
            config = read_control_file(str(control_file_path))
        except FileNotFoundError:
            logger.error("CONTROL file not found: %s", control_file_path)
            logger.error("Hint: run `delfin %s --define` or pass `--control /path/to/CONTROL.txt`.", workspace_arg)
            return 2
        except ValueError as exc:
            logger.error("Invalid CONTROL configuration: %s", exc)
            return 2

        return run_imag_mode(config, control_file_path)

    run_log_path = control_file_path.parent / "delfin_run.log"
    if "DELFIN_GLOBAL_LOG" not in os.environ:
        os.environ["DELFIN_GLOBAL_LOG"] = str(run_log_path)
    add_file_handler(os.environ["DELFIN_GLOBAL_LOG"])

    # Log DELFIN version and git commit at the very start
    from delfin import __version__
    git_commit = get_git_commit_info() or "unknown"
    logger.info("=" * 80)
    logger.info("DELFIN v%s - Git commit: %s", __version__, git_commit)
    logger.info("=" * 80)
    logger.info("Global run log attached at %s", os.environ["DELFIN_GLOBAL_LOG"])


    # --------------------- From here: normal pipeline run with banner --------------------
    print_delfin_banner()

    # ---- Friendly checks for missing CONTROL.txt / input file ----
    # Read CONTROL.txt once and derive all settings from it
    try:
        config = read_control_file(str(control_file_path))
    except FileNotFoundError:
        logger.error("CONTROL file not found: %s", control_file_path)
        logger.error("Hint: run `delfin %s --define` or pass `--control /path/to/CONTROL.txt`.", workspace_arg)
        return 2
    except ValueError as exc:
        logger.error("Invalid CONTROL configuration: %s", exc)
        return 2

    # Auto-configure cluster resources if not explicitly set
    config = auto_configure_resources(config)

    # The structure builder reads its construction preset at import time, so the
    # environment has to carry it before anything pulls delfin.smiles_converter
    # in.  Setting it later -- inside the conversion call, where it would read
    # naturally -- is too late: by then the module has already decided which
    # builder it is.  `delfin-manta` sets it in the same place and for the same
    # reason.
    try:
        from delfin.common.manta_settings import apply_construction_env
        _manta_env = apply_construction_env(config)
    except Exception as exc:  # noqa: BLE001 - a preset must never stop a run
        logger.warning("MANTA construction preset not applied: %s", exc)
    else:
        if _manta_env:
            logger.debug("MANTA construction environment: %d flags set",
                         len(_manta_env))

    # Anchor the run in its workspace.
    #
    # ``delfin /path/to/project`` and ``delfin --control /elsewhere/CONTROL.txt``
    # name a workspace that is not the directory the command was typed in, and
    # until now every phase that writes CWD-relative work put it in the
    # CALLER's directory instead: a classic run left its ``initial.inp`` /
    # ``initial.out`` there, and ESD created ``ESD/`` there and then failed to
    # find the very ``start.txt`` the previous step had written -- the workspace
    # keeps ``start.txt``, the process was looking elsewhere.  The README says
    # results are written into the workspace; a relative name now says the same.
    # ``_finalize`` restores the previous directory, so an in-process caller
    # (delfin.api.run) is left as it was found.
    _previous_cwd = os.getcwd()
    try:
        os.chdir(workspace_root)
    except OSError as exc:  # noqa: BLE001 - a workspace that vanished must not mask the run
        logger.warning("Could not enter workspace %s: %s", workspace_root, exc)

    # Initialize global job manager with configuration
    global_mgr = get_global_manager()
    global_mgr.initialize(config)
    # Double-check signal handlers are active so Ctrl+C triggers cleanup
    global_mgr.ensure_signal_handlers()
    try:
        current_sigint = signal.getsignal(signal.SIGINT)
        if current_sigint != global_mgr._handle_sigint:
            logger.warning(
                "SIGINT handler mismatch (%s) - reinstalling DELFIN handler",
                current_sigint,
            )
            global_mgr._install_signal_handler()
            current_sigint = signal.getsignal(signal.SIGINT)
        logger.debug("Active SIGINT handler: %s", current_sigint)
    except Exception as exc:  # noqa: BLE001
        logger.debug("Could not verify SIGINT handler: %s", exc, exc_info=True)
    logger.info("Global job manager initialized")

    def _finalize(exit_code: int) -> int:
        """Shutdown global resources and perform optional cleanup before exiting."""
        try:
            global_mgr.shutdown()
            logger.info("Global job manager shutdown complete")
        except Exception as exc:  # noqa: BLE001
            logger.warning(f"Global manager shutdown raised: {exc}")

        # Leave the caller's directory as it was found: the pipeline runs in the
        # workspace (see the chdir above), and an in-process caller such as
        # delfin.api.run must not come back in a different directory.
        try:
            os.chdir(_previous_cwd)
        except OSError as exc:  # noqa: BLE001
            logger.debug("Could not restore working directory %s: %s", _previous_cwd, exc)

        if not args.no_cleanup:
            cleanup_all(str(get_runtime_dir()))
            cleanup_orca_scratch_dir()
        return exit_code

    if RECALC_MODE and occupier_overrides:
        if not _apply_occupier_overrides(occupier_overrides, workspace_root, config, force_rerun_outputs):
            return _finalize(1)

    # Store force_rerun_outputs in config so parallel_occupier.py can access it
    if RECALC_MODE and force_rerun_outputs:
        config["_recalc_force_outputs"] = force_rerun_outputs

    # What this run is computed from, compared with what the finished jobs were
    # computed from (recalc_control).  Read now: an edit made while the run is
    # going belongs to the next one.
    run_control_text, run_geometry_text = _run_inputs_as_read(control_file_path, config)
    if RECALC_MODE:
        _note_control_change(config, workspace_root, run_control_text, run_geometry_text)

    # Write the run's provenance record NOW, before the pipeline starts.
    # Everything it needs is on disk at this point (CONTROL, the geometry, the
    # DELFIN commit), and everything it records is what the run is ABOUT to be
    # made from. Until this call existed, the record was written only at the
    # end of the run, so a crash or a wall-time kill left no record at all --
    # exactly when a person needs to know what the crashed run was computing.
    # The record is marked phase="running" and replaced by a phase="complete"
    # one when the run finishes, which names it in resumed_from.
    try:
        from delfin.provenance_record import begin_record

        begin_record(workspace_root)
        logger.info("PROVENANCE.json started at %s (phase=running)", workspace_root)
    except Exception as exc:  # noqa: BLE001
        logger.warning("Failed to start PROVENANCE.json: %s", exc, exc_info=True)

    # Populate optional flags with safe defaults so reduced CONTROL files remain usable
    try:
        default_config = {
            'XTB_OPT': 'no',
            'XTB_GOAT': 'no',
            'CREST': 'no',
            'XTB_SOLVATOR': 'no',
            'calc_initial': 'yes',
            'oxidation_steps': '',
            'reduction_steps': '',
            'parallel_workflows': 'yes',
            'pal_jobs': None,
            'DONTO': 'FALSE',
            'DOSOC': 'TRUE',
            'FOLLOWIROOT': 'TRUE',
            'NACME': 'TRUE',
            'ETF': 'TRUE',
            'implicit_solvation_model': '',
            'maxcore': 3800,
            'maxiter': 125,
            'maxiter_occupier': 125,
            'mcore_E00': 10000,
            'multiplicity_0': None,
            'multiplicity_ox1': None,
            'multiplicity_ox2': None,
            'multiplicity_ox3': None,
            'multiplicity_red1': None,
            'multiplicity_red2': None,
            'multiplicity_red3': None,
            'out_files': None,
            'inp_files': None,
        }
        for key, value in default_config.items():
            config.setdefault(key, value)
    
        # A SMILES input is built into start.txt next (pipeline.normalize_input_file),
        # and the build reads multiplicity_global_opt, else multiplicity_0
        # (constructor_funnel). So the parity is checked on the SMILES count
        # before the build can use a multiplicity its electrons cannot have;
        # the check after the build repeats it on the built structure.
        smiles_converts = False
        pre_build = None
        parity_notes_logged = set()
        try:
            from delfin.utils import _parse_control_for_input_file, _smiles_the_build_reads
            from delfin.workflows.pipeline import _structure_kept_by_recalc
            input_path = _parse_control_for_input_file(str(control_file_path))
            input_text = input_path.read_text(encoding="utf-8", errors="ignore")
            # The build's own detector (pipeline.normalize_input_file).
            smiles_converts = _smiles_the_build_reads(input_text) is not None
            if smiles_converts:
                # The SMILES itself: a start.txt here may be a stale one.
                # start.txt is what the run goes on from only where
                # normalize_input_file keeps it, by its own rule
                # (pipeline._structure_kept_by_recalc: a recalc whose edit
                # does not reach the structure, the CPU job after a GPU job's
                # GOAT); a recalc that builds again (the SMILES changed)
                # counts the new SMILES. Asked on a copy of the config, as
                # normalize_input_file asks it again on the run's own.
                smiles_line = next((line.strip() for line in input_text.split("\n")
                                    if line.strip() and not line.strip().startswith(("#", "*"))),
                                   None)
                kept = bool(_structure_kept_by_recalc(dict(config), input_path.parent,
                                                      smiles_line))
                pre_build = calculate_total_electrons_txt(
                    str(control_file_path), with_source=True, before_build=not kept)
        except Exception:  # noqa: BLE001 - the run-start check below reports an unreadable input
            pre_build = None
        if pre_build is not None and len(pre_build) > 2:
            from delfin.common.spin_parity import run_start_parity_findings
            pre_errors, pre_warnings = run_start_parity_findings(
                config, pre_build[0], pre_build[2], converts_smiles=True)
            # Logged now, so a build that fails still leaves them in the log.
            for note in pre_warnings:
                parity_notes_logged.add(note)
                logger.warning("CONTROL.txt: %s", note)
            if pre_errors:
                for problem in pre_errors:
                    logger.error("CONTROL.txt: %s", problem)
                return _finalize(1)

        # Validate required files
        normalized_input = _normalize_input_file(config, control_file_path)
        success, error_code, _ = validate_required_files(config, control_file_path)
        input_file = normalized_input
        if not success:
            return _finalize(error_code)
    
        E_ref = get_E_ref(config) 
    
        NAME = (config.get('NAME') or '').strip()
    
        # Canonical file names used throughout workflows
        file_bundle = FileBundle(
            xyz_initial="initial.xyz",
            xyz_red1="red_step_1.xyz",
            xyz_red2="red_step_2.xyz",
            xyz_red3="red_step_3.xyz",
            xyz_ox1="ox_step_1.xyz",
            xyz_ox2="ox_step_2.xyz",
            xyz_ox3="ox_step_3.xyz",
            output_initial="initial.inp",
            output_absorption="absorption_td.inp",
            output_t1="t1_state_opt.inp",
            output_s1="s1_state_opt.inp",
            output_emission="emission_td.inp",
            output_ox1="ox_step_1.inp",
            output_ox2="ox_step_2.inp",
            output_ox3="ox_step_3.inp",
            output_red1="red_step_1.inp",
            output_red2="red_step_2.inp",
            output_red3="red_step_3.inp",
        )
    
        try:
            charge = int(str(config.get('charge', 0)).strip())
        except ValueError:
            logger.error("Invalid 'charge' in CONTROL.txt; falling back to 0.")
            charge = 0
        try:
            PAL = int(str(config.get('PAL', 6)).strip())
        except ValueError:
            logger.error("Invalid 'PAL' in CONTROL.txt; falling back to 6.")
            PAL = 6
        try:
            number_explicit_solv_molecules = int(str(config.get('number_explicit_solv_molecules', 0)).strip())
        except ValueError:
            logger.error("Invalid 'number_explicit_solv_molecules'; falling back to 0.")
            number_explicit_solv_molecules = 0
    
        solvent = (config.get('solvent') or '').strip()
        start_time = time.time()
    
        print(f"used Method: {config.get('method', 'UNDEFINED')}\n")
    
        metals = search_transition_metals(input_file)
        if metals:
            logger.info("Found transition metals:")
            for metal in metals:
                logger.info(metal)
        else:
            logger.info("No transition metals found in the file.")
    
        main_basisset, metal_basisset, _rel_token, _aux_jk = resolve_level_of_theory(
            metals, config
        )
    
        # Relativity is decided by DELFIN's single source of truth
        # (utils._should_use_rel) so this path and the basis-set path can
        # never drift apart. It is True for 4d/5d transition metals AND for
        # lanthanides/actinides (4f/5f) — the f-block was previously missing
        # from the local set here, so an f-block complex (e.g. Dy3+) had its
        # relativity forced off and ran with a non-relativistic basis.
        from .utils import _should_use_rel
        use_rel = _should_use_rel(metals)
        if not use_rel:
            if str(config.get('relativity', '')).lower() != 'none':
                logger.info("Light-element system (no 4d/5d/4f/5f metal) → relativity=none (ZORA/X2C/DKH is deactivated).")
            config['relativity'] = 'none'

        # Combinations ORCA 6.1.1 stops on, or computes wrongly without a word,
        # that depend on the elements (an ECP next to a Hamiltonian, an
        # element without a basis, an ECP-fitted aux set on all-electron heavy
        # atoms, spin-orbit coupling with an ECP atom): refused before any
        # input is written (delfin.common.relativity_table.system_findings).
        from delfin.common import relativity_table
        from .utils import _log_note_once, elements_of_geometry_file
        rel_errors, rel_warnings = relativity_table.system_findings(
            elements_of_geometry_file(input_file), metals, config)
        for warning in rel_warnings:
            # once per process: the writers log the same words (an actinide
            # under relativity=none) when they resolve the bases
            _log_note_once(warning)
        if rel_errors:
            for error in rel_errors:
                logger.error(error)
            return _finalize(1)

    
        electron_result = calculate_total_electrons_txt(str(control_file_path), with_source=True)
        if electron_result is None:
            logger.error(
                "Cannot determine electron count or multiplicity: the input geometry "
                "referenced by CONTROL.txt is missing or unreadable in the run directory. "
                "Aborting cleanly instead of computing on an empty geometry. Check that the "
                "input_file named in CONTROL.txt actually exists in the calculation folder "
                "(this commonly bites a recalc whose geometry file was not staged to scratch)."
            )
            return _finalize(1)
        total_electrons_txt, multiplicity_guess = electron_result[0], electron_result[1]
        count_source = electron_result[2] if len(electron_result) > 2 else "coordinates"
        # classic._manual_redox_multiplicity reads it (ELECTRON_COUNT_SOURCE_KEY).
        config['_electron_count_source'] = count_source
        try:
            total_electrons_txt = int(total_electrons_txt)
        except (TypeError, ValueError):
            logger.error("Could not parse total electrons from CONTROL.txt; assuming 0.")
            total_electrons_txt = 0
    
        total_electrons = total_electrons_txt - charge
        is_even = (total_electrons % 2 == 0)

        # A multiplicity the CONTROL sets for a redox state must fit that
        # state's electron count. Validation without a structure (a CONTROL
        # text alone) cannot count the electrons; DELFIN does here, so the
        # run stops before any job, with the message the Submit check gives.
        # Only for a key this run reads (spin_parity.redox_keys_the_run_reads)
        # and an exact count (coordinates, start.txt, or a SMILES without a
        # metal, spin_parity.smiles_count_is_exact); otherwise a warning.
        from delfin.common.spin_parity import run_start_parity_findings
        parity_errors, parity_warnings = run_start_parity_findings(
            config, total_electrons_txt, count_source,
            converts_smiles=smiles_converts or str(count_source).startswith("smiles"))
        for note in parity_warnings:
            if note in parity_notes_logged:
                continue
            logger.warning("CONTROL.txt: %s", note)
        if parity_errors:
            for problem in parity_errors:
                logger.error("CONTROL.txt: %s", problem)
            return _finalize(1)

        try:
            cfg_mult_raw = config.get('multiplicity_global_opt') if config is not None else None
            cfg_mult = int(cfg_mult_raw) if cfg_mult_raw not in (None, "") else None
            if cfg_mult is not None and cfg_mult <= 0:
                cfg_mult = None
        except (TypeError, ValueError):
            cfg_mult = None
    
        try:
            ctl_mult_raw = multiplicity_guess.strip() if isinstance(multiplicity_guess, str) else multiplicity_guess
            ctl_mult = int(ctl_mult_raw) if ctl_mult_raw not in (None, "") else None
            if ctl_mult is not None and ctl_mult <= 0:
                ctl_mult = None
        except (TypeError, ValueError):
            ctl_mult = None
    
        multiplicity = cfg_mult if cfg_mult is not None else (ctl_mult if ctl_mult is not None else (1 if is_even else 2))
    
        # Ensure optional multiplicity slots share the detected ground-state multiplicity by default
        for mult_key in (
            'multiplicity_0',
            'multiplicity_ox1',
            'multiplicity_ox2',
            'multiplicity_ox3',
            'multiplicity_red1',
            'multiplicity_red2',
            'multiplicity_red3',
        ):
            if config.get(mult_key) in (None, ''):
                config[mult_key] = multiplicity
                # method=manually tells these from values the file set
                # (classic._manual_redox_multiplicity).
                config.setdefault('_multiplicity_derived_keys', []).append(mult_key)
    
        metals_list = list(metals) if metals else []
    
        pipeline_ctx = PipelineContext(
            config=config,
            control_file_path=control_file_path,
            input_file=input_file,
            charge=charge,
            PAL=PAL,
            multiplicity=multiplicity,
            solvent=solvent,
            metals=metals_list,
            main_basisset=main_basisset,
            metal_basisset=metal_basisset,
            number_explicit_solv_molecules=number_explicit_solv_molecules,
            total_electrons_txt=total_electrons_txt,
            start_time=start_time,
            name=NAME,
            file_bundle=file_bundle,
        )
    
        raw_method = str(config.get('method', '')).strip()
        method_lower = raw_method.lower()
        esd_enabled = str(config.get('ESD_modul', 'no')).strip().lower() == 'yes'
        hyperpol_xtb_enabled = str(config.get('hyperpol_xTB', 'no')).strip().lower() == 'yes'
        tadf_xtb_enabled = str(config.get('tadf_xTB', 'no')).strip().lower() == 'yes'

        # Thermodynamics workflow requires initial calculation + FREQ
        sc_enabled_early = str(config.get('stability_constant', 'no')).strip().lower() == 'yes'
        if sc_enabled_early:
            if str(config.get('calc_initial', '')).strip().lower() == 'no':
                logger.info("[SC] thermodynamics/stability_constant=yes -> forcing calc_initial=yes")
                config['calc_initial'] = 'yes'

        method_token: Optional[str]
        if method_lower in {'', 'none', 'esd'}:
            if not esd_enabled and not hyperpol_xtb_enabled and not tadf_xtb_enabled and not sc_enabled_early:
                logger.error(
                    "No method specified in CONTROL.txt and no analysis module enabled (ESD/hyperpol_xTB/tadf_xTB). "
                    "Supported methods: classic, manually, OCCUPIER"
                )
                return _finalize(2)
            if method_lower == 'esd':
                logger.info("CONTROL.txt method 'ESD' interpreted as ESD-only mode.")
            elif esd_enabled:
                logger.info("No redox method requested; proceeding with ESD module only.")
            else:
                logger.info("No redox method requested; proceeding with xTB analysis modules.")
            config['method'] = None
            method_token = None
        else:
            canonical_method, suggestion = interpret_method_alias(raw_method)

            if canonical_method not in {'classic', 'manually', 'OCCUPIER'}:
                if suggestion is not None:
                    logger.error(
                        "Unknown method '%s'. Did you mean '%s'?",
                        raw_method,
                        suggestion,
                    )
                else:
                    logger.error("Unknown method '%s'. Supported methods: classic, manually, OCCUPIER", raw_method)
                return _finalize(2)

            if canonical_method != raw_method and canonical_method.lower() != raw_method.lower():
                logger.warning("CONTROL.txt method '%s' interpreted as '%s'.", raw_method, canonical_method)

            config['method'] = canonical_method
            method_token = canonical_method
    
    
    
    
    
        # ------------------- OCCUPIER --------------------
        if method_token == "OCCUPIER":
            if not run_occuper_phase(pipeline_ctx):
                return _finalize(1)
            _sync_occupier_spin_metadata(pipeline_ctx, config)

            # Reapply overrides after OCCUPIER completes (in case OCCUPIER rewrote OCCUPIER.txt)
            pending_rewrites = config.get("_occ_overrides_pending_rewrite")
            if isinstance(pending_rewrites, dict) and pending_rewrites:
                logger.info("[recalc] Reapplying %d OCCUPIER override(s) after OCCUPIER phase", len(pending_rewrites))
                for folder_name, preferred_index in pending_rewrites.items():
                    occ_path = workspace_root / folder_name / "OCCUPIER.txt"
                    # The one rewrite mechanism, shared with the pre-OCCUPIER
                    # application: the file keeps the override marker and the
                    # retagged FSPE listing after OCCUPIER rewrote it.
                    if occ_path.exists():
                        _rewrite_occupier_preferred_index(
                            occ_path, preferred_index, folder_name, "post-OCCUPIER"
                        )
                config.pop("_occ_overrides_pending_rewrite", None)
    
        # ------------------- classic --------------------
        if method_token == "classic":
            classic_outcome = run_classic_phase(pipeline_ctx)
            classic_result = classic_outcome.get("result") if isinstance(classic_outcome, dict) else None
            failed_jobs = getattr(classic_result, "failed", None) or {}
            # Item (3) is about a classic run whose SINGLE ORCA job failed: the
            # main result is then gone and the run must exit non-zero. The
            # gate fires on any failed scheduler job except the auxiliary ESD
            # side-jobs (esd_*), because the scheduler also injects
            # 'scheduler_error' itself when the whole scheduler crashes
            # (engine/classic.py) — that must not exit 0 either. The main
            # job is 'classic_initial'.
            main_failed = {
                job_id: reason
                for job_id, reason in failed_jobs.items()
                if not job_id.startswith("esd_")
            }
            if main_failed:
                failed_desc = ", ".join(
                    f"{job_id} ({reason})" for job_id, reason in main_failed.items()
                )
                logger.error("ORCA job failed: %s", failed_desc)
                _write_occuper_or_classic_failure_line(workspace_root, failed_desc)
                return _finalize(1)
    
    
        # ------------------- manually --------------------
        if method_token == "manually":
            run_manual_phase(pipeline_ctx)
    
        # ------------------- ESD (Excited State Dynamics) --------------------
        if esd_enabled:
            if method_token in (None, "classic"):
                # Check if ESD was already added to classic phase scheduler
                if pipeline_ctx.extra.get('esd_added_to_classic'):
                    logger.info("ESD jobs already executed in parallel with classic phase (skipping separate ESD phase)")
                else:
                    logger.info("Running ESD module...")
                    if not run_esd_phase(pipeline_ctx):
                        logger.warning("ESD module encountered issues, continuing...")
            else:
                logger.info(
                    "ESD module enabled but skipped for method '%s' (only classic/ESD-only supported).",
                    method_token,
                )

        # ------------------- hyperpol_xtb --------------------
        if hyperpol_xtb_enabled:
            logger.info("Running hyperpol_xTB phase...")
            if not run_hyperpol_xtb_phase(pipeline_ctx):
                logger.warning("hyperpol_xTB phase encountered issues, continuing...")

        # ------------------- tadf_xtb --------------------
        if tadf_xtb_enabled:
            logger.info("Running tadf_xTB phase...")
            if not run_tadf_xtb_phase(pipeline_ctx):
                logger.warning("tadf_xTB phase encountered issues, continuing...")

        # ------------------- thermodynamics --------------------
        sc_enabled = str(config.get('stability_constant', 'no')).strip().lower() == 'yes'
        if sc_enabled:
            if pipeline_ctx.extra.get("stability_constant_embedded_complete"):
                logger.info(
                    "Thermodynamics jobs already completed in parallel with OCCUPIER "
                    "(skipping separate thermodynamics phase)"
                )
            else:
                logger.info("Running thermodynamics phase...")
                if not run_stability_constant_phase(pipeline_ctx):
                    logger.warning("thermodynamics phase encountered issues, continuing...")

        # Finalize redox and emission summary
        if method_token == "OCCUPIER":
            mul0 = pipeline_ctx.extra.get('multiplicity_0')
            if mul0 is not None:
                try:
                    pipeline_ctx.multiplicity = int(mul0)
                except Exception:
                    pipeline_ctx.multiplicity = mul0  # fallback to raw value
            if '_multiplicity_display' not in config:
                label = pipeline_ctx.extra.get('multiplicity_label')
                if label:
                    config['_multiplicity_display'] = label
        elif method_token == "manually":
            try:
                pipeline_ctx.multiplicity = int(config.get('multiplicity_0', pipeline_ctx.multiplicity))
            except Exception:
                pass
        elif method_token == "classic":
            # The report states the multiplicity classic's DFT steps ran with
            # (run_classic_phase records it), not a start spin that shaped only
            # the geometry before DFT.
            ran_with = pipeline_ctx.extra.get('ground_multiplicity')
            electron_result = (None if ran_with is not None
                               else calculate_total_electrons_txt(str(control_file_path)))
            if ran_with is not None:
                pipeline_ctx.multiplicity = int(ran_with)
            elif electron_result is not None:
                try:
                    total_electrons_txt, mult_guess = electron_result
                    total_electrons_txt = int(total_electrons_txt)
                    total_electrons = total_electrons_txt - pipeline_ctx.charge
                    pipeline_ctx.multiplicity = 1 if total_electrons % 2 == 0 else 2
                except Exception:
                    pass
            else:
                logger.warning(
                    "[multiplicity classic] Could not determine electron count from %s; "
                    "keeping existing multiplicity %s.",
                    control_file_path,
                    pipeline_ctx.multiplicity,
                )
    
        summary = compute_summary(pipeline_ctx, E_ref)
    
        charge = pipeline_ctx.charge
        solvent = pipeline_ctx.solvent
        metals_list = pipeline_ctx.metals
        main_basis = pipeline_ctx.main_basisset
        metal_basis = pipeline_ctx.metal_basisset
    
        generate_summary_report(
            charge,
            summary.multiplicity,
            solvent,
            summary.E_ox,
            summary.E_ox_2,
            summary.E_ox_3,
            summary.E_red,
            summary.E_red_2,
            summary.E_red_3,
            summary.E_00_t1,
            summary.E_00_s1,
            metals_list,
            metal_basis,
            NAME,
            main_basis,
            config,
            summary.duration,
            E_ref,
            summary.esd_summary,
            output_dir=control_file_path.parent,
        )
    
        if summary.esd_summary and summary.esd_summary.has_data:
            try:
                esd_report_path = control_file_path.parent / "ESD.txt"
                generate_esd_report(summary.esd_summary, esd_report_path)
                logger.info("ESD report written to %s", esd_report_path)
            except Exception as exc:  # noqa: BLE001
                logger.warning("Failed to generate ESD.txt: %s", exc, exc_info=True)

        # Always write consolidated DELFIN JSON at the end of a run
        try:
            output_json = save_esd_data_json(workspace_root, json_output_path)
            logger.info("DELFIN data JSON written to %s", output_json)
        except Exception as exc:  # noqa: BLE001
            logger.warning("Failed to generate DELFIN_Data.json: %s", exc, exc_info=True)

        # Auto-write PROVENANCE.json alongside the run's DELFIN_Data.json.
        # finish_record stamps phase="complete" and names the provisional
        # record (written at the top of this function) in resumed_from.
        try:
            from delfin.provenance_record import finish_record

            finish_record(workspace_root)
            logger.info("PROVENANCE.json written to %s", workspace_root)
        except Exception as exc:  # noqa: BLE001
            logger.warning("Failed to write PROVENANCE.json: %s", exc, exc_info=True)

        # Generate DOCX report at the end of the run
        try:
            from delfin.cli_report_docx import run_docx_report_mode
            afp_fwhm = float(config.get('afp_fwhm', 100.0))
            logger.info("Generating DELFIN.docx report...")
            report_status = run_docx_report_mode(workspace_root, config, afp_fwhm, json_output_path)
            if report_status == 0:
                logger.info("DELFIN.docx report generated successfully")
            else:
                logger.warning("DELFIN.docx report generation returned status %d", report_status)
        except Exception as exc:  # noqa: BLE001
            logger.warning("Failed to generate DELFIN.docx: %s", exc, exc_info=True)

        if RECALC_MODE and not _run_co2_recalc_if_enabled(config, workspace_root):
            return _finalize(1)

        # A classic recalc keeps finished jobs whatever CONTROL says, so they
        # still belong to the CONTROL recorded before it.
        if run_control_text is not None and (not RECALC_MODE or smart_recalc.smart_mode_enabled()):
            recalc_control.record_completed_run(workspace_root, run_control_text, run_geometry_text)
        return _finalize(0)
    except GlobalOptStageDone as done:
        # The GPU job of an MLIP GOAT run ends here; the CPU job after it
        # runs the rest (delfin/workflows/gpu_stage.py). Not a completed
        # run: nothing is recorded for recalc_control.
        logger.info("%s", done)
        return _finalize(0)
    except KeyboardInterrupt:
        logger.warning("Execution interrupted by user; shutting down...")
        return _finalize(130)
    except Exception:
        logger.exception("Unhandled error during DELFIN run", exc_info=True)
        return _finalize(1)


if __name__ == "__main__":
    sys.exit(main())
