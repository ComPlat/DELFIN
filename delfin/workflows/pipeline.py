"""Workflow execution helpers for CLI orchestration."""

from __future__ import annotations

import difflib
import hashlib
import json
import re
import shutil
import time
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any, Dict, List, Optional, Tuple

from delfin.common.logging import get_logger
from delfin.common.paths import resolve_path
from delfin.copy_helpers import copy_if_exists, read_occupier_file
from delfin.workflows.scheduling.manager import get_global_manager
from delfin.workflows.engine.scheduler import GlobalOrcaScheduler
from delfin.workflows.engine.occupier import OccupierExecutionContext, _parse_step_list, run_occupier_orca_jobs
from delfin.workflows.engine.classic import execute_classic_workflows, execute_manually_workflows, normalize_parallel_token, WorkflowRunResult
from delfin.xtb_crest import XTB, XTB_GOAT, XTB_SOLVATOR, crest_result_unfinished, run_crest_workflow
from delfin.workflows import gpu_stage
from delfin.cli_calculations import calculate_redox_potentials, select_final_potentials
from delfin.energies import find_gibbs_energy
from delfin.esd_module import execute_esd_jobs as execute_esd_module, parse_esd_config
from delfin.esd_results import collect_esd_results, ESDSummary
from delfin.common.control_validator import resolve_occupier_compare

logger = get_logger(__name__)


def _resolve_pipeline_job_limits(*, requested_cores: int, requested_maxcore: int) -> tuple[int, int]:
    manager = get_global_manager()
    try:
        if manager.is_initialized():
            return manager.resolve_job_resources(
                requested_cores=requested_cores,
                requested_maxcore=requested_maxcore,
            )
    except Exception:
        logger.debug("Could not resolve global job limits; using requested pipeline limits", exc_info=True)
    return max(1, int(requested_cores)), max(256, int(requested_maxcore))




@dataclass
class FileBundle:
    """Collection of frequently accessed file names for workflows."""

    xyz_initial: str = "initial.xyz"
    xyz_red1: str = "red_step_1.xyz"
    xyz_red2: str = "red_step_2.xyz"
    xyz_red3: str = "red_step_3.xyz"
    xyz_ox1: str = "ox_step_1.xyz"
    xyz_ox2: str = "ox_step_2.xyz"
    xyz_ox3: str = "ox_step_3.xyz"
    output_initial: str = "initial.inp"
    output_absorption: str = "absorption_td.inp"
    output_t1: str = "t1_state_opt.inp"
    output_s1: str = "s1_state_opt.inp"
    output_emission: str = "emission_td.inp"
    output_ox1: str = "ox_step_1.inp"
    output_ox2: str = "ox_step_2.inp"
    output_ox3: str = "ox_step_3.inp"
    output_red1: str = "red_step_1.inp"
    output_red2: str = "red_step_2.inp"
    output_red3: str = "red_step_3.inp"


@dataclass
class PipelineContext:
    """Aggregated state that downstream workflow helpers rely on."""

    config: Dict[str, Any]
    control_file_path: Path
    input_file: str
    charge: int
    PAL: int
    multiplicity: int
    solvent: str
    metals: List[str]
    main_basisset: str
    metal_basisset: str
    number_explicit_solv_molecules: int
    total_electrons_txt: int
    start_time: float
    name: str
    file_bundle: FileBundle = field(default_factory=FileBundle)
    extra: Dict[str, Any] = field(default_factory=dict)

    def clone_with(self, **updates: Any) -> "PipelineContext":
        data = {
            'config': self.config,
            'control_file_path': self.control_file_path,
            'input_file': self.input_file,
            'charge': self.charge,
            'PAL': self.PAL,
            'multiplicity': self.multiplicity,
            'solvent': self.solvent,
            'metals': self.metals,
            'main_basisset': self.main_basisset,
            'metal_basisset': self.metal_basisset,
            'number_explicit_solv_molecules': self.number_explicit_solv_molecules,
            'total_electrons_txt': self.total_electrons_txt,
            'start_time': self.start_time,
            'name': self.name,
            'file_bundle': self.file_bundle,
            'extra': dict(self.extra),
        }
        data.update(updates)
        return PipelineContext(**data)


# ---------------------------------------------------------------------------
# OCCUPIER helpers
# ---------------------------------------------------------------------------

#: Sidecar file inside each ``*_OCCUPIER`` folder carrying the SHA-256 of
#: the CONTROL.txt the results were produced against.
_CONTROL_FINGERPRINT_FILE = ".control_fingerprint"


def _stamp_occupier_control(control_path: Optional[Path], occ_dir: Path) -> None:
    """Record which CONTROL.txt the OCCUPIER results in *occ_dir* were
    produced against, so a later reuse can compare it freshly."""
    if control_path is None:
        return
    try:
        digest = hashlib.sha256(Path(control_path).read_bytes()).hexdigest()
        (Path(occ_dir) / _CONTROL_FINGERPRINT_FILE).write_text(
            digest + "\n", encoding="utf-8")
    except OSError:
        # Stamping must never break the workflow itself; an unstamped
        # result simply will not be reused (see _occupier_results_fresh).
        logger.warning("Could not stamp control fingerprint in %s", occ_dir)


def _occupier_results_fresh(control_path: Optional[Path], occ_dir: Path) -> bool:
    """Grounding check for reusing existing OCCUPIER results.

    True only when the OCCUPIER.txt in *occ_dir* exists AND the control
    file it was stamped with is byte-identical to the CURRENT control
    file. Missing stamp (legacy results), a corrupted stamp, or any
    control change since the results were produced is unconfirmed
    state: fail closed, force a rerun.
    """
    occ_dir = Path(occ_dir)
    if control_path is None or not Path(control_path).is_file():
        return False
    if not (occ_dir / "OCCUPIER.txt").is_file():
        return False
    stamp_file = occ_dir / _CONTROL_FINGERPRINT_FILE
    if not stamp_file.is_file():
        return False
    try:
        stamped = stamp_file.read_text(encoding="utf-8").strip()
        current = hashlib.sha256(
            Path(control_path).read_bytes()).hexdigest()
    except (OSError, ValueError):
        return False
    return bool(stamped) and stamped == current


# DEPRECATED FUNCTIONS REMOVED:
# - _execute_oxidation_workflow (replaced by build_occupier_process_jobs)
# - _execute_reduction_workflow (replaced by build_occupier_process_jobs)
# - _should_parallelize (no longer needed with scheduler-based execution)
# - _execute_parallel_workflows (replaced by inline scheduler calls)
# - _execute_sequential_workflows (replaced by inline scheduler calls)
# - _run_occ_workflows (replaced by inline scheduler calls with proper dependency handling)


def occupier_stage_outcome(
    *,
    failed: Dict[str, str],
    produced_energies: Dict[str, float],
    folder_name: str,
) -> Dict[str, object]:
    """Classify an OCCUPIER stage's outcome from its FoB scheduler records.

    ``failed`` maps job_id -> "ExceptionClass: message" exactly as the
    scheduler's ``_mark_failed`` records them
    (``_mark_failed`` in delfin/workflows/engine/classic.py); ``produced_energies`` maps
    job_id -> parsed energy for the FoBs that finished.

    A stage whose FoBs produced NO energy is a failed stage: the run must say
    so and the CLI must exit non-zero (``run_occuper_phase`` returns False). A stage where
    some FoBs failed but others produced energies stays a successful stage —
    the choice of the best FoB is the spin selection and is not touched here.
    """
    return {
        "failed": not produced_energies,
        "failed_jobs": dict(failed),
        "first_error": next(iter(failed.values()), None),
    }


def write_occupier_failure_line(
    workspace: Path, folder_name: str, outcome: Dict[str, object]
) -> None:
    """Write the stage-failure line the run report carries (DELFIN.txt).

    One line, naming the stage and the first error text, so the report of a
    run whose ORCA jobs all failed no longer reads as a finished one.
    """
    first_error = outcome.get("first_error") or "ORCA execution error"
    line = f"OCCUPIER stage {folder_name} failed: no FoB finished; first error: {first_error}"
    logger.error(line)
    target = Path(workspace) / "DELFIN.txt"
    target.parent.mkdir(parents=True, exist_ok=True)
    with open(target, "a", encoding="utf-8") as handle:
        handle.write(line + "\n")


def _occupier_stage_folder(job_id: str) -> Optional[str]:
    """The OCCUPIER folder a scheduler job id belongs to.

    Job ids are ``{stage_prefix}_fob_{idx}`` (``_create_occupier_fob_jobs`` in delfin/occupier_flat_extraction.py),
    e.g. ``initial_fob_1`` -> ``initial_OCCUPIER``, ``ox_step_2_fob_3``
    -> ``ox_step_2_OCCUPIER``. Non-FoB ids (post-processing) and the best
    selector job ``{prefix}_fob_best``
    do not carry a stage failure: a selector raising is not a FoB that ran,
    and naming it as a failed FoB would misreport the stage.
    """
    if "_fob_" not in job_id:
        return None
    if job_id.endswith("_fob_best"):
        return None
    prefix = job_id.split("_fob_", 1)[0]
    if not prefix:
        return None
    return f"{prefix}_OCCUPIER"


def _report_occuper_stage_failures(
    manager: Any, ctx: PipelineContext, config: Dict[str, Any]
) -> bool:
    """Classify every failed FoB of a finished OCCUPIER scheduler run and
    write the report line for it.

    Returns True when at least one stage ended with NO FoB that produced an
    energy — the caller marks the phase failed so the CLI exits non-zero
    (``main`` in delfin/cli.py). A stage whose selector still chose a FoB is
    left as it was: no line is written and the choice of the best FoB (the
    spin selection) is not touched.

    The energies a FoB produced live in the runtime cache the flat FoB
    builder keeps per folder (``_occ_results_runtime``, keyed by folder name
    — delfin/workflows/engine/occupier.py).
    """
    runtime_cache = config.setdefault("_occ_results_runtime", {})
    stage_failures: Dict[str, Dict[str, str]] = {}
    for job_id, reason in manager.failed_jobs.items():
        stage_folder = _occupier_stage_folder(job_id)
        if stage_folder:
            stage_failures.setdefault(stage_folder, {})[job_id] = reason

    stage_failed = False
    workspace = ctx.control_file_path.parent
    for stage_folder, failures in stage_failures.items():
        produced_energies = runtime_cache.get(stage_folder) or {}
        outcome = occupier_stage_outcome(
            failed=failures,
            produced_energies=produced_energies,
            folder_name=stage_folder,
        )
        if outcome["failed"]:
            stage_failed = True
            write_occupier_failure_line(workspace, stage_folder, outcome)
    return stage_failed


def run_occuper_phase(ctx: PipelineContext) -> bool:
    """Execute OCCUPIER-specific preparation and post-processing."""

    config = ctx.config
    multiplicity = ctx.multiplicity
    charge = ctx.charge

    _override_skip = _keep_built_structure(config, ctx.control_file_path.parent)
    if config['XTB_OPT'] == "yes":
        if _override_skip:
            logger.info("[recalc] Skipping XTB_OPT: %s", _override_skip)
        else:
            XTB(multiplicity, charge, config)

    if config['XTB_GOAT'] == "yes":
        if _override_skip:
            logger.info("[recalc] Skipping XTB_GOAT: %s", _override_skip)
        elif _skip_xtb_goat_after_guppy(config):
            logger.info("Skipping XTB_GOAT: GUPPY already provided GOAT-refined winner geometry.")
        else:
            XTB_GOAT(multiplicity, charge, config)
    gpu_stage.stop_after_global_opt(ctx.control_file_path, config)

    if config['CREST'] == "yes":
        _run_crest_stage(ctx, charge, multiplicity, _override_skip)

    metals_list = list(ctx.metals) if isinstance(ctx.metals, (list, tuple, set)) else ([ctx.metals] if ctx.metals else [])

    if config['XTB_SOLVATOR'] == "no":
        # Run ALL OCCUPIER jobs (initial + ox/red) + post-processing in ONE scheduler run
        if "yes" in config.get("calc_initial", ""):
            print("\nOCCUPIER for the initial system:\n")

            from delfin.workflows.engine.occupier import build_flat_occupier_fob_jobs
            from delfin.workflows.engine.classic import _WorkflowManager

            # Build ALL OCCUPIER FoBs as flat top-level jobs
            # This avoids nested managers and deadlocks!
            all_jobs = build_flat_occupier_fob_jobs(config)
            sc_embedded = False
            if str(config.get("stability_constant", "no")).strip().lower() == "yes":
                from delfin.stability_constant import (
                    build_stability_constant_plan,
                    build_stability_reaction_plan,
                )

                try:
                    sc_mode = str(config.get("stability_constant_mode", "auto")).strip().lower() or "auto"
                    if sc_mode == "reaction":
                        sc_plan = build_stability_reaction_plan(
                            ctx,
                            initial_completion_dependency=config.get("_occ_initial_energy_job"),
                        )
                    else:
                        sc_plan = build_stability_constant_plan(
                            ctx,
                            initial_completion_dependency=config.get("_occ_initial_energy_job"),
                        )
                    all_jobs.extend(sc_plan.jobs)
                    sc_embedded = True
                    logger.info(
                        "[SC] Embedded thermodynamics jobs into the OCCUPIER shared scheduler "
                        "(mode=%s, initial dependency: %s).",
                        sc_mode,
                        config.get("_occ_initial_energy_job") or "none",
                    )
                except Exception as exc:  # noqa: BLE001
                    logger.warning(
                        "[SC] Could not embed thermodynamics workflow into OCCUPIER run: %s",
                        exc,
                        exc_info=True,
                    )

            if all_jobs:
                manager = _WorkflowManager(config, label="occupier_all")
                try:
                    # Check if sequential execution is requested
                    parallel_mode = normalize_parallel_token(config.get('parallel_workflows', 'auto'))
                    if parallel_mode == 'disable':
                        logger.info("[occupier_all] parallel_workflows=no → enforcing sequential execution")
                        manager.enforce_sequential_allocation()
                        if manager.pool.max_concurrent_jobs != 1:
                            manager.pool.max_concurrent_jobs = 1
                            manager.max_jobs = 1
                            manager._sync_parallel_flag()

                    for job in all_jobs:
                        manager.add_job(job)

                    manager.run()

                    if sc_embedded and "sc_postprocess" in manager.completed_jobs:
                        ctx.extra["stability_constant_embedded_complete"] = True
                        logger.info("[SC] Embedded thermodynamics workflow completed within OCCUPIER run.")
                    elif sc_embedded:
                        logger.warning(
                            "[SC] Embedded stability constant workflow did not complete inside OCCUPIER run; "
                            "the standalone SC phase remains available as fallback."
                        )

                    if manager.failed_jobs:
                        logger.warning("OCCUPIER workflows completed with failures (continuing): %s", list(manager.failed_jobs.keys()))
                        if _report_occuper_stage_failures(manager, ctx, config):
                            ctx.extra["occuper_stage_failed"] = True
                finally:
                    manager.shutdown()

            logger.info("All OCCUPIER workflows completed successfully")

            # Post-processing jobs are scheduled within the combined OCCUPIER run
            config['_used_combined_occupier'] = True
        else:
            # No initial calculation, but still run ox/red if configured
            from delfin.workflows.engine.occupier import build_flat_occupier_fob_jobs
            from delfin.workflows.engine.classic import _WorkflowManager

            # Build all jobs (OCCUPIER FoBs + post-processing) with flat architecture
            jobs = build_flat_occupier_fob_jobs(config)

            if jobs:
                manager = _WorkflowManager(config, label="occupier_workflows")
                try:
                    # Check if sequential execution is requested
                    parallel_mode = normalize_parallel_token(config.get('parallel_workflows', 'auto'))
                    if parallel_mode == 'disable':
                        logger.info("[occupier_workflows] parallel_workflows=no → enforcing sequential execution")
                        manager.enforce_sequential_allocation()
                        if manager.pool.max_concurrent_jobs != 1:
                            manager.pool.max_concurrent_jobs = 1
                            manager.max_jobs = 1
                            manager._sync_parallel_flag()

                    for job in jobs:
                        manager.add_job(job)

                    manager.run()

                    if manager.failed_jobs:
                        logger.warning("OCCUPIER workflows completed with failures (continuing): %s", list(manager.failed_jobs.keys()))
                        if _report_occuper_stage_failures(manager, ctx, config):
                            ctx.extra["occuper_stage_failed"] = True
                finally:
                    manager.shutdown()

            # Mark that we used combined execution
            config['_used_combined_occupier'] = True

        if resolve_occupier_compare(config) == "G":
            multiplicity_0, broken_sym_0, _, gbw_initial = read_occupier_file(
                "initial_OCCUPIER", "OCCUPIER.txt", None, None, None, config
            )
            ctx.extra['multiplicity_0'] = multiplicity_0
            ctx.extra['broken_sym_0'] = broken_sym_0
            ctx.extra['ground_broken_sym'] = broken_sym_0
            ctx.extra['gbw_initial'] = gbw_initial

            copy_if_exists("./initial_OCCUPIER", "initial.out", "initial.xyz")
            for step in (1, 2, 3):
                copy_if_exists(f"./ox_step_{step}_OCCUPIER", f"ox_step_{step}.out", f"ox_step_{step}.xyz")
                copy_if_exists(f"./red_step_{step}_OCCUPIER", f"red_step_{step}.out", f"red_step_{step}.xyz")

    else:  # XTB_SOLVATOR == "yes"
        calc_initial_flag = str(config.get("calc_initial", "")).strip().lower()
        initial_requested = "yes" in calc_initial_flag
        initial_folder = Path("initial_OCCUPIER")
        initial_report = initial_folder / "OCCUPIER.txt"

        initial_rerun = False
        need_occ_workflows = False

        if initial_requested or not _occupier_results_fresh(
                ctx.control_file_path, initial_folder):
            if not initial_requested and initial_report.exists():
                logger.warning(
                    "Existing OCCUPIER results in %s are unconfirmed against "
                    "the current CONTROL.txt (changed since they were "
                    "produced, or produced without a stamp); rerunning.",
                    initial_folder,
                )
            print("\nOCCUPIER for the initial system:\n")
            initial_rerun = True
            need_occ_workflows = True
        else:
            logger.info(
                "Reusing existing OCCUPIER results in %s (calc_initial=%s)",
                initial_folder,
                config.get("calc_initial"),
            )

        # The parsed CONTROL holds the step lists as lists ([1], [1, 2]) or,
        # unparsed, as text ("1,2"); one reader takes both.  ``str.strip()``
        # on the parsed list raised AttributeError, so any redox step with
        # XTB_SOLVATOR=yes ended the run before OCCUPIER started.
        _extract_steps = _parse_step_list

        # The initial OCCUPIER run (need_occ_workflows set above) does not
        # depend on redox steps: with none requested it still runs, so the
        # solvator below receives the multiplicity it selected.
        has_redox_steps = bool(
            _extract_steps(config.get("oxidation_steps"))
            or _extract_steps(config.get("reduction_steps")))
        if has_redox_steps:
            # Check if we need to run ox/red workflows
            if not need_occ_workflows:
                for step in _extract_steps(config.get("oxidation_steps")):
                    if not _occupier_results_fresh(
                            ctx.control_file_path,
                            Path(f"ox_step_{step}_OCCUPIER")):
                        need_occ_workflows = True
                        break

            if not need_occ_workflows:
                for step in _extract_steps(config.get("reduction_steps")):
                    if not _occupier_results_fresh(
                            ctx.control_file_path,
                            Path(f"red_step_{step}_OCCUPIER")):
                        need_occ_workflows = True
                        break

        if need_occ_workflows:
            logger.info("Running OCCUPIER workflows (initial + ox/red) prior to solvation")

            from delfin.workflows.engine.occupier import build_flat_occupier_fob_jobs
            from delfin.workflows.engine.classic import _WorkflowManager

            # Build ALL OCCUPIER FoBs as flat top-level jobs
            # This avoids nested managers and deadlocks!
            all_jobs = build_flat_occupier_fob_jobs(config)

            if all_jobs:
                manager = _WorkflowManager(config, label="occupier_all")
                try:
                    # Check if sequential execution is requested
                    parallel_mode = normalize_parallel_token(config.get('parallel_workflows', 'auto'))
                    if parallel_mode == 'disable':
                        logger.info("[occupier_all] parallel_workflows=no → enforcing sequential execution")
                        manager.enforce_sequential_allocation()
                        if manager.pool.max_concurrent_jobs != 1:
                            manager.pool.max_concurrent_jobs = 1
                            manager.max_jobs = 1
                            manager._sync_parallel_flag()

                    for job in all_jobs:
                        manager.add_job(job)

                    manager.run()

                    if manager.failed_jobs:
                        logger.warning("OCCUPIER workflows completed with failures (continuing): %s", list(manager.failed_jobs.keys()))
                        if _report_occuper_stage_failures(manager, ctx, config):
                            ctx.extra["occuper_stage_failed"] = True
                finally:
                    manager.shutdown()

            # Mark that we used combined execution
            config['_used_combined_occupier'] = True

            # Stamp the freshly produced results so the NEXT run can
            # judge their freshness against its own control file.
            _stamp_occupier_control(ctx.control_file_path,
                                    Path("initial_OCCUPIER"))
            for step in _extract_steps(config.get("oxidation_steps")):
                _stamp_occupier_control(
                    ctx.control_file_path,
                    Path(f"ox_step_{step}_OCCUPIER"))
            for step in _extract_steps(config.get("reduction_steps")):
                _stamp_occupier_control(
                    ctx.control_file_path,
                    Path(f"red_step_{step}_OCCUPIER"))
        elif has_redox_steps:
            logger.info("Reusing existing OCCUPIER oxidation/reduction workflows")

        multiplicity_0, broken_sym_0, _, gbw_initial = read_occupier_file(
            "initial_OCCUPIER", "OCCUPIER.txt", None, None, None, config
        )
        ctx.extra['multiplicity_0'] = multiplicity_0
        ctx.extra['broken_sym_0'] = broken_sym_0
        ctx.extra['ground_broken_sym'] = broken_sym_0
        ctx.extra['gbw_initial'] = gbw_initial

        if multiplicity_0 is None:
            # No multiplicity selected (the initial OCCUPIER stage failed or
            # left no result): the solvator is not called with None (its ORCA
            # input would read "*xyz 0 None"); the run stops and exits 1.
            line = ("XTB_SOLVATOR skipped: initial_OCCUPIER/OCCUPIER.txt gives no selected "
                    "multiplicity, so the solvator has no spin state to run with; the run stops here.")
            logger.error(line)
            with open(ctx.control_file_path.parent / "DELFIN.txt", "a", encoding="utf-8") as handle:
                handle.write(line + "\n")
            return False

        preferred_parent_xyz = Path("input_initial_OCCUPIER.xyz")
        if not preferred_parent_xyz.exists():
            logger.warning(
                "Preferred OCCUPIER geometry %s missing; falling back to start.txt for solvator run.",
                preferred_parent_xyz,
            )
            solvator_source = Path("start.txt")
        else:
            solvator_source = preferred_parent_xyz

        XTB_SOLVATOR(
            str(solvator_source.resolve()),
            multiplicity_0,
            charge,
            ctx.solvent,
            ctx.number_explicit_solv_molecules,
            config,
        )

        solvated_xyz = Path("XTB_SOLVATOR") / "XTB_SOLVATOR.solvator.xyz"
        target_parent_xyz = Path("input_initial_OCCUPIER.xyz")
        if solvated_xyz.exists():
            try:
                shutil.copyfile(solvated_xyz, target_parent_xyz)
                logger.info("Propagated solvated geometry to %s", target_parent_xyz)
            except Exception as exc:  # noqa: BLE001
                logger.warning(
                    "Failed to update %s with solvated coordinates: %s",
                    target_parent_xyz,
                    exc,
                )
        else:
            logger.warning(
                "XTB_SOLVATOR completed but %s is missing; OCCUPIER workflows will reuse unsolvated geometry.",
                solvated_xyz,
            )

    parallel_mode = normalize_parallel_token(config.get('parallel_workflows', 'auto'))
    parallel_enabled = parallel_mode != 'disable'
    metals_list = list(ctx.metals) if isinstance(ctx.metals, (list, tuple, set)) else ([ctx.metals] if ctx.metals else [])

    # Check if we already ran post-processing in combined mode
    used_combined = config.get('_used_combined_occupier', False)

    if resolve_occupier_compare(config) != "G" and not used_combined:
        # Only run separate post-processing if we didn't use combined execution
        logger.info("[pipeline] Running separate post-processing ORCA jobs")

        occ_context = OccupierExecutionContext(
            charge=charge,
            solvent=ctx.solvent,
            metals=metals_list,
            main_basisset=ctx.main_basisset,
            metal_basisset=ctx.metal_basisset,
            config=config,
        )

        scheduler = GlobalOrcaScheduler(config, label="occupier")
        try:
            occ_success = run_occupier_orca_jobs(
                occ_context,
                parallel_enabled,
                scheduler=scheduler,
            )
        finally:
            scheduler.shutdown()
        if not occ_success:
            if occ_context.failed_jobs or occ_context.skipped_jobs:
                failed_desc = ", ".join(
                    f"{job_id} ({reason})" for job_id, reason in occ_context.failed_jobs.items()
                ) or "none"
                skipped_desc = ", ".join(
                    f"{job_id} (missing {', '.join(deps) if deps else 'unknown'})"
                    for job_id, deps in occ_context.skipped_jobs.items()
                ) or "none"
                logger.warning(
                    "OCCUPIER post-processing encountered failures (continuing run). Failed jobs: %s | Skipped jobs: %s",
                    failed_desc,
                    skipped_desc,
                )
            else:
                logger.error("OCCUPIER post-processing failed; aborting run")
                return False
    elif used_combined:
        logger.info("[pipeline] Skipping separate post-processing (already done in combined mode)")

    if ctx.extra.get("occuper_stage_failed"):
        # A stage ended with NO FoB that produced an energy: the run does not
        # have a result. Returning False reaches the CLI's non-zero exit
        # (``main`` in delfin/cli.py) and skips the stages that need the OCCUPIER
        # result; the failure line is already in DELFIN.txt.
        logger.error("OCCUPIER stage failed: no FoB finished; skipping dependent stages")
        return False

    return True


# ---------------------------------------------------------------------------
# Classic / Manually workflows
# ---------------------------------------------------------------------------


def _classic_dft_multiplicity(ctx: PipelineContext) -> int:
    """The multiplicity of classic's DFT states at the CONTROL's charge.

    User decision 28.12.2026: classic computes every DFT state (initial, ox,
    red) in the lowest spin its electron parity allows, M=1 for an even and
    M=2 for an odd count, as its ox/red jobs always did. A start spin the
    CONTROL sets (multiplicity_global_opt) acts only on the geometry before
    DFT (structure build, xTB pre-optimisation, GOAT, CREST, solvator);
    ctx.multiplicity keeps it for those. Without a start spin this is
    ctx.multiplicity as before (the parity guess of the run start). High
    spin: method=OCCUPIER or manually. The run says so once, with the note
    the Submit check gives (spin_parity.classic_start_spin_note), on the
    keys the CONTROL itself sets (not the slots cli.py filled).
    """
    from delfin.common.spin_parity import classic_start_spin_note, parity_default_multiplicity
    from delfin.workflows.engine.classic import DERIVED_MULTIPLICITY_KEYS

    raw = ctx.config.get('multiplicity_global_opt')
    try:
        start = int(raw) if raw not in (None, "") else None
    except (TypeError, ValueError):
        start = None
    try:
        neutral = int(ctx.total_electrons_txt)
        charge = int(ctx.charge)
    except (AttributeError, TypeError, ValueError):
        return ctx.multiplicity
    if neutral <= 0:
        return ctx.multiplicity
    filled = set(ctx.config.get(DERIVED_MULTIPLICITY_KEYS) or ())
    as_written = {key: value for key, value in ctx.config.items() if key not in filled}
    note = classic_start_spin_note(as_written, neutral)
    if note:
        logger.warning("[classic] %s", note)
    if start is None or start <= 0:
        return ctx.multiplicity
    return parity_default_multiplicity(neutral - charge)


def run_classic_phase(ctx: PipelineContext) -> Dict[str, Any]:
    config = ctx.config
    multiplicity = ctx.multiplicity
    charge = ctx.charge

    _override_skip = _keep_built_structure(config, ctx.control_file_path.parent)
    if config['XTB_OPT'] == "yes":
        if _override_skip:
            logger.info("[recalc] Skipping XTB_OPT: %s", _override_skip)
        else:
            XTB(multiplicity, charge, config)

    if config['XTB_GOAT'] == "yes":
        if _override_skip:
            logger.info("[recalc] Skipping XTB_GOAT: %s", _override_skip)
        elif _skip_xtb_goat_after_guppy(config):
            logger.info("Skipping XTB_GOAT: GUPPY already provided GOAT-refined winner geometry.")
        else:
            XTB_GOAT(multiplicity, charge, config)
    gpu_stage.stop_after_global_opt(ctx.control_file_path, config)

    if config['CREST'] == "yes":
        _run_crest_stage(ctx, charge, multiplicity, _override_skip)

    if config['XTB_SOLVATOR'] == "yes":
        XTB_SOLVATOR(
            ctx.config.get('input_file') or 'start.txt',
            multiplicity,
            charge,
            ctx.solvent,
            ctx.number_explicit_solv_molecules,
            config,
        )

    ground_multiplicity = _classic_dft_multiplicity(ctx)
    classic_kwargs = {
        'total_electrons_txt': ctx.total_electrons_txt,
        'xyz_file': ctx.file_bundle.xyz_initial,
        'xyz_file2': ctx.file_bundle.xyz_red1,
        'xyz_file3': ctx.file_bundle.xyz_red2,
        'xyz_file4': ctx.file_bundle.xyz_ox1,
        'xyz_file8': ctx.file_bundle.xyz_ox2,
        'output_file5': ctx.file_bundle.output_ox1,
        'output_file9': ctx.file_bundle.output_ox2,
        'output_file10': ctx.file_bundle.output_ox3,
        'output_file6': ctx.file_bundle.output_red1,
        'output_file7': ctx.file_bundle.output_red2,
        'output_file8': ctx.file_bundle.output_red3,
        'solvent': ctx.solvent,
        'metals': ctx.metals,
        'metal_basisset': ctx.metal_basisset,
        'main_basisset': ctx.main_basisset,
        'broken_sym': "",
        'input_file_path': ctx.input_file,
        'output_initial': ctx.file_bundle.output_initial,
        'ground_multiplicity': ground_multiplicity,
        'include_excited_jobs': True,
    }

    parallel_mode = normalize_parallel_token(config.get('parallel_workflows', 'auto'))
    allow_parallel = parallel_mode != 'disable'
    mode_label = "parallel" if allow_parallel else "sequential"
    logger.info("[classic] Dispatching workflows to scheduler (%s mode)", mode_label)

    # Check if ESD is enabled - we need to know this before creating the scheduler
    from delfin.esd_module import parse_emission_rates, parse_esd_config
    esd_enabled, states, iscs, ics = parse_esd_config(config)
    emission_rates = parse_emission_rates(config)

    # If ESD is enabled, skip initial job (S0 from ESD replaces it)
    if esd_enabled and (states or iscs or ics or emission_rates):
        original_calc_initial = config.get('calc_initial', 'yes')
        if str(original_calc_initial).strip().lower() == 'yes':
            logger.info("ESD module enabled: skipping initial job (using S0 from ESD instead)")
            config['calc_initial'] = 'no'

    scheduler = GlobalOrcaScheduler(config, label="classic")
    try:
        # Add ESD jobs to scheduler FIRST (before execute_classic_workflows which calls run())
        # This allows ESD to run in parallel with ox/red steps after initial completes
        if esd_enabled and (states or iscs or ics or emission_rates):
            from delfin.esd_module import add_esd_jobs_to_scheduler
            add_esd_jobs_to_scheduler(
                scheduler,
                config,
                charge=charge,
                solvent=ctx.solvent,
                metals=ctx.metals if isinstance(ctx.metals, list) else [ctx.metals] if ctx.metals else [],
                main_basisset=ctx.main_basisset,
                metal_basisset=ctx.metal_basisset,
                dependency_job_id="classic_initial",
            )

            # Store ESD configuration in context for later use
            ctx.extra['esd_added_to_classic'] = esd_enabled
            ctx.extra['esd_states'] = states
            ctx.extra['esd_iscs'] = iscs
            ctx.extra['esd_ics'] = ics
            ctx.extra['esd_emission_rates'] = sorted(emission_rates)
        else:
            esd_enabled = False

        # Add classic jobs to scheduler and run all jobs together
        # execute_classic_workflows will call scheduler.run() internally
        result = execute_classic_workflows(
            config,
            allow_parallel=allow_parallel,
            scheduler=scheduler,
            **classic_kwargs,
        )

    finally:
        scheduler.shutdown()

    if not result.success:
        failed_desc = ", ".join(
            f"{job_id} ({reason})" for job_id, reason in result.failed.items()
        ) or "none"
        skipped_desc = ", ".join(
            f"{job_id} (missing {', '.join(deps) if deps else 'unknown'})"
            for job_id, deps in result.skipped.items()
        ) or "none"
        logger.warning(
            "Classic workflows completed with issues; continuing. Failed jobs: %s | Skipped jobs: %s",
            failed_desc,
            skipped_desc,
        )

    ctx.extra['classic_result'] = result
    ctx.extra['ground_multiplicity'] = ground_multiplicity

    # If ESD jobs were added, store ESD results separately for downstream processing
    if esd_enabled:
        # Extract ESD-specific results from combined result
        esd_completed = {job_id for job_id in result.completed if job_id.startswith('esd_')}
        esd_failed = {job_id: reason for job_id, reason in result.failed.items() if job_id.startswith('esd_')}
        esd_skipped = {job_id: deps for job_id, deps in result.skipped.items() if job_id.startswith('esd_')}

        ctx.extra['esd_result'] = WorkflowRunResult(
            completed=esd_completed,
            failed=esd_failed,
            skipped=esd_skipped,
        )

        if esd_failed or esd_skipped:
            logger.warning(
                "ESD jobs completed with issues in classic phase. Failed: %s | Skipped: %s",
                ", ".join(f"{jid} ({reason})" for jid, reason in esd_failed.items()) or "none",
                ", ".join(f"{jid} (deps: {', '.join(deps)})" for jid, deps in esd_skipped.items()) or "none",
            )
        elif esd_completed:
            logger.info("ESD jobs completed successfully in parallel with classic phase")
    return {'result': result, 'ground_multiplicity': ground_multiplicity}


def run_manual_phase(ctx: PipelineContext) -> Dict[str, Any]:
    config = ctx.config
    multiplicity = config.get('multiplicity_0') or ctx.multiplicity

    _override_skip = _keep_built_structure(config, ctx.control_file_path.parent)
    if config['XTB_OPT'] == "yes":
        if _override_skip:
            logger.info("[recalc] Skipping XTB_OPT: %s", _override_skip)
        else:
            XTB(multiplicity, ctx.charge, config)

    if config['XTB_GOAT'] == "yes":
        if _override_skip:
            logger.info("[recalc] Skipping XTB_GOAT: %s", _override_skip)
        elif _skip_xtb_goat_after_guppy(config):
            logger.info("Skipping XTB_GOAT: GUPPY already provided GOAT-refined winner geometry.")
        else:
            XTB_GOAT(multiplicity, ctx.charge, config)
    gpu_stage.stop_after_global_opt(ctx.control_file_path, config)

    if config['CREST'] == "yes":
        _run_crest_stage(ctx, ctx.charge, multiplicity, _override_skip)

    if config['XTB_SOLVATOR'] == "yes":
        XTB_SOLVATOR(
            ctx.config.get('input_file') or 'start.txt',
            multiplicity,
            ctx.charge,
            ctx.solvent,
            ctx.number_explicit_solv_molecules,
            config,
        )

    manual_kwargs = {
        'total_electrons_txt': ctx.total_electrons_txt,
        'xyz_file': ctx.file_bundle.xyz_initial,
        'xyz_file2': ctx.file_bundle.xyz_red1,
        'xyz_file3': ctx.file_bundle.xyz_red2,
        'xyz_file4': ctx.file_bundle.xyz_ox1,
        'xyz_file8': ctx.file_bundle.xyz_ox2,
        'output_file5': ctx.file_bundle.output_ox1,
        'output_file9': ctx.file_bundle.output_ox2,
        'output_file10': ctx.file_bundle.output_ox3,
        'output_file6': ctx.file_bundle.output_red1,
        'output_file7': ctx.file_bundle.output_red2,
        'output_file8': ctx.file_bundle.output_red3,
        'solvent': ctx.solvent,
        'metals': ctx.metals,
        'metal_basisset': ctx.metal_basisset,
        'main_basisset': ctx.main_basisset,
        'broken_sym': ctx.extra.get('ground_broken_sym', ""),
        'input_file_path': ctx.input_file,
        'output_initial': ctx.file_bundle.output_initial,
        'ground_multiplicity': config.get('multiplicity_0', 1),
        'ground_broken_sym': ctx.extra.get('ground_broken_sym', ""),
        'include_excited_jobs': True,
    }

    parallel_mode = normalize_parallel_token(config.get('parallel_workflows', 'auto'))
    allow_parallel = parallel_mode != 'disable'
    mode_label = "parallel" if allow_parallel else "sequential"
    logger.info("[manually] Dispatching workflows to scheduler (%s mode)", mode_label)
    scheduler = GlobalOrcaScheduler(config, label="manually")
    try:
        result = execute_manually_workflows(
            config,
            allow_parallel=allow_parallel,
            scheduler=scheduler,
            **manual_kwargs,
        )
    finally:
        scheduler.shutdown()

    if not result.success:
        failed_desc = ", ".join(
            f"{job_id} ({reason})" for job_id, reason in result.failed.items()
        ) or "none"
        skipped_desc = ", ".join(
            f"{job_id} (missing {', '.join(deps) if deps else 'unknown'})"
            for job_id, deps in result.skipped.items()
        ) or "none"
        logger.info(
            "Manual workflows completed with issues; continuing. Failed jobs: %s | Skipped jobs: %s",
            failed_desc,
            skipped_desc,
        )

    ctx.extra['manual_result'] = result
    ctx.multiplicity = int(config.get('multiplicity_0', ctx.multiplicity))
    return {'result': result}


# ---------------------------------------------------------------------------
# ESD (Excited State Dynamics) Module
# ---------------------------------------------------------------------------


def run_esd_phase(ctx: PipelineContext) -> bool:
    """Execute ESD calculations and store the outcome in the context."""
    config = ctx.config

    result = execute_esd_module(
        config=config,
        charge=ctx.charge,
        solvent=ctx.solvent,
        metals=ctx.metals if isinstance(ctx.metals, list) else [ctx.metals] if ctx.metals else [],
        main_basisset=ctx.main_basisset,
        metal_basisset=ctx.metal_basisset,
    )

    ctx.extra['esd_result'] = result

    # Generate UV-Vis spectrum report if ESD calculations were successful
    try:
        from delfin.reporting.uv_vis_report import generate_all_esd_uv_vis_reports
        esd_dir = Path("ESD").resolve()
        if esd_dir.exists():
            logger.info("Generating UV-Vis spectrum report from ESD results")
            generate_all_esd_uv_vis_reports(esd_dir)
    except Exception as e:
        logger.warning(f"Failed to generate UV-Vis spectrum report: {e}")

    if not result.success:
        failed_desc = ", ".join(
            f"{job_id} ({reason})" for job_id, reason in result.failed.items()
        ) or "none"
        skipped_desc = ", ".join(
            f"{job_id} (missing {', '.join(deps) if deps else 'unknown'})"
            for job_id, deps in result.skipped.items()
        ) or "none"
        logger.warning(
            "ESD module completed with issues; continuing. Failed jobs: %s | Skipped jobs: %s",
            failed_desc,
            skipped_desc,
        )
        return True

    logger.info("ESD module completed successfully")
    return True


# ---------------------------------------------------------------------------
# xTB Hyperpolarizability Phase
# ---------------------------------------------------------------------------


def run_hyperpol_xtb_phase(ctx: PipelineContext) -> bool:
    """Execute xTB-based hyperpolarizability calculation."""
    config = ctx.config
    if str(config.get('hyperpol_xTB', 'no')).strip().lower() != 'yes':
        return True

    from delfin.hyperpol import run_single_hyperpol_workflow
    from delfin.tadf_xtb import WorkflowEntry

    xyz_filename = str(config.get('hyperpol_xTB_xyz', 'start.txt')).strip()
    xyz_path = ctx.control_file_path.parent / xyz_filename
    if not xyz_path.exists():
        logger.error("hyperpol_xTB: source file '%s' not found — skipping", xyz_path)
        return False

    preopt = str(config.get('hyperpol_xTB_preopt', 'none')).strip().lower()
    engine = str(config.get('hyperpol_xTB_engine', 'std2')).strip().lower()
    use_bfw = str(config.get('hyperpol_xTB_bfw', 'no')).strip().lower() == 'yes'
    import math
    # A CONTROL value holding a comma is already a list when it arrives here
    # (_parse_control_file splits it), so the documented two-wavelength form
    # "1064,532" used to be stringified to "['1064', '532']" and die in float().
    raw_wl = config.get('hyperpol_xTB_wavelengths', '')
    parts = ([str(w) for w in raw_wl] if isinstance(raw_wl, (list, tuple))
             else str(raw_wl).split(','))
    parts = [w.strip() for w in parts if str(w).strip()]
    if parts and ' '.join(parts).lower() not in ('none', 'static'):
        wavelengths = [float(w) for w in parts]
    else:
        wavelengths = [math.inf]  # static only
    energy_window = float(config.get('hyperpol_xTB_energy_window', 15.0))
    maxcore = int(str(config.get('maxcore', 1000)).strip())
    resolved_cores, resolved_maxcore = _resolve_pipeline_job_limits(
        requested_cores=ctx.PAL,
        requested_maxcore=maxcore,
    )
    label = ctx.name or "mol"
    workdir = ctx.control_file_path.parent / "hyperpol_xtb"

    if xyz_filename.endswith('.xyz'):
        entry = WorkflowEntry(label=label, xyz_path=str(xyz_path))
    else:
        entry = WorkflowEntry(label=label, xyz_text=xyz_path.read_text(encoding="utf-8", errors="ignore"))

    try:
        result = run_single_hyperpol_workflow(
            entry,
            charge=ctx.charge,
            multiplicity=ctx.multiplicity,
            engine=engine,
            preopt=preopt,
            wavelengths_nm=wavelengths,
            energy_window_ev=energy_window,
            cores=resolved_cores,
            maxcore=resolved_maxcore,
            workdir=workdir,
            use_bfw=use_bfw,
        )
        ctx.extra['hyperpol_xtb_result'] = result

        # Write JSON summary
        import json, math as _math
        from dataclasses import asdict
        json_path = workdir / "hyperpol_xtb_summary.json"
        json_payload = {
            "hyperpol_xtb": {
                "settings": {
                    "engine": result.engine,
                    "preopt": result.preopt,
                    "charge": result.charge,
                    "multiplicity": result.multiplicity,
                    "energy_window_ev": result.energy_window_ev,
                    "bfw": use_bfw,
                    "requested_wavelengths_nm": result.requested_wavelengths_nm,
                },
                "dipole_moment": {
                    "x_au": result.dipole_x_au,
                    "y_au": result.dipole_y_au,
                    "z_au": result.dipole_z_au,
                    "total_debye": result.dipole_total_debye,
                },
                "response_points": result.response_points,
                "files": {
                    "initial_xyz": result.initial_xyz,
                    "selected_xyz": result.selected_xyz,
                    "xtb4stda_output": result.xtb4stda_output,
                    "response_output": result.response_output,
                    "beta_hrs_file": result.beta_hrs_file,
                    "beta_tensor_file": result.beta_tensor_file,
                },
            }
        }
        json_path.write_text(json.dumps(json_payload, indent=2, default=str), encoding="utf-8")
        logger.info("hyperpol_xTB JSON written to %s", json_path)

        # Write human-readable TXT report (DELFIN.txt style)
        def _fmt_beta(label, point, au_key):
            v_au = point.get(au_key)
            if v_au is None:
                return f"  {label:<36s} = n/a"
            v_esu = point.get(au_key.replace("_au", "_esu"))
            v_esu_30 = point.get(au_key.replace("_au", "_esu_30"))
            return (
                f"  {label:<36s} = {float(v_au):>12.3f} au"
                f"    ({float(v_esu):.3e} esu; {float(v_esu_30):.3f} x10^-30 esu)"
            )

        sep = "-" * 72
        lines = [
            sep,
            "DELFIN — xTB Hyperpolarizability (sTD-DFT-xTB)",
            sep,
            "",
            "Calculation settings:",
            f"  Label          = {result.label}",
            f"  Engine         = {result.engine}",
            f"  Preopt         = {result.preopt}",
            f"  Charge         = {result.charge}",
            f"  Multiplicity   = {result.multiplicity}",
            f"  Energy window  = {result.energy_window_ev} eV",
            f"  BFW            = {'yes' if use_bfw else 'no'}",
            "",
            sep,
            "Dipole moment:",
            f"  mu_x           = {result.dipole_x_au:.6f} au" if result.dipole_x_au is not None else "  mu_x           = n/a",
            f"  mu_y           = {result.dipole_y_au:.6f} au" if result.dipole_y_au is not None else "  mu_y           = n/a",
            f"  mu_z           = {result.dipole_z_au:.6f} au" if result.dipole_z_au is not None else "  mu_z           = n/a",
            f"  |mu|           = {result.dipole_total_debye:.4f} Debye" if result.dipole_total_debye is not None else "  |mu|           = n/a",
            "",
        ]
        for point in result.response_points:
            wl = point.get("wavelength_nm")
            is_static = point.get("is_static", False)
            tag = "static" if is_static else f"{float(wl):.1f} nm"
            lines.append(sep)
            lines.append(f"First hyperpolarizability ({tag}):")
            lines.append("")
            lines.append(_fmt_beta(f"beta_HRS({tag})", point, "beta_hrs_au"))
            if point.get("beta_zzz_au") is not None:
                lines.append(_fmt_beta(f"beta_zzz({tag})", point, "beta_zzz_au"))
            if point.get("beta_zzz_aligned_au") is not None:
                lines.append(_fmt_beta(f"|beta_zzz| aligned to dipole({tag})", point, "beta_zzz_aligned_au"))
            for axis in ("x", "y", "z"):
                key = f"beta_vec_{axis}_au"
                if point.get(key) is not None:
                    lines.append(_fmt_beta(f"beta_vec_{axis}({tag})", point, key))
            if point.get("dr") is not None:
                lines.append(f"  {'Depolarization ratio (DR)':<36s} = {float(point['dr']):>12.3f}")
            if point.get("beta_sq_zzz_au2") is not None:
                lines.append(f"  {'<beta_zzz^2>':<36s} = {float(point['beta_sq_zzz_au2']):>12.3f} au^2")
            if point.get("beta_sq_xzz_au2") is not None:
                lines.append(f"  {'<beta_xzz^2>':<36s} = {float(point['beta_sq_xzz_au2']):>12.3f} au^2")
            if point.get("kleinman_score_raw_rotation") is not None:
                lines.append(f"  {'Kleinman symmetry score':<36s} = {float(point['kleinman_score_raw_rotation']):>12.6f}")
            lines.append("")
        lines.append(sep)
        lines.append(f"Working directory: {result.workdir}")
        lines.append(sep)
        txt_path = workdir / "hyperpol_xtb_summary.txt"
        txt_path.write_text("\n".join(lines) + "\n", encoding="utf-8")
        logger.info("hyperpol_xTB TXT report written to %s", txt_path)

        logger.info("hyperpol_xTB phase completed in %s", workdir)
        return True
    except Exception as exc:
        logger.error("hyperpol_xTB phase failed: %s", exc, exc_info=True)
        return False


# ---------------------------------------------------------------------------
# xTB TADF Screening Phase
# ---------------------------------------------------------------------------


def run_tadf_xtb_phase(ctx: PipelineContext) -> bool:
    """Execute xTB-based TADF screening calculation."""
    config = ctx.config
    if str(config.get('tadf_xTB', 'no')).strip().lower() != 'yes':
        return True

    from delfin.tadf_xtb import WorkflowEntry, run_single_tadf_xtb

    xyz_filename = str(config.get('tadf_xTB_xyz', 'start.txt')).strip()
    xyz_path = ctx.control_file_path.parent / xyz_filename
    if not xyz_path.exists():
        logger.error("tadf_xTB: source file '%s' not found — skipping", xyz_path)
        return False

    preopt = str(config.get('tadf_xTB_preopt', 'none')).strip().lower()
    excited_method = str(config.get('tadf_xTB_excited_method', 'stda')).strip().lower()
    use_bfw = str(config.get('tadf_xTB_bfw', 'no')).strip().lower() == 'yes'
    energy_window = float(config.get('tadf_xTB_energy_window', 10.0))
    run_t1_opt = str(config.get('tadf_xTB_run_t1_opt', 'yes')).strip().lower() == 'yes'
    xtb_method = str(config.get('xTB_method', 'XTB2')).strip()
    maxcore = int(str(config.get('maxcore', 1000)).strip())
    resolved_cores, resolved_maxcore = _resolve_pipeline_job_limits(
        requested_cores=ctx.PAL,
        requested_maxcore=maxcore,
    )
    label = ctx.name or "mol"
    workdir = ctx.control_file_path.parent / "tadf_xtb"

    use_crest = (preopt == "crest")
    use_goat = (preopt == "goat")
    optimize_s0 = (preopt == "xtb")

    if xyz_filename.endswith('.xyz'):
        entry = WorkflowEntry(label=label, xyz_path=str(xyz_path))
    else:
        entry = WorkflowEntry(label=label, xyz_text=xyz_path.read_text(encoding="utf-8", errors="ignore"))

    try:
        result = run_single_tadf_xtb(
            entry,
            charge=ctx.charge,
            multiplicity=ctx.multiplicity,
            xtb_method=xtb_method,
            excited_method=excited_method,
            energy_window=energy_window,
            cores=resolved_cores,
            maxcore=resolved_maxcore,
            workdir=workdir,
            use_crest=use_crest,
            use_goat=use_goat,
            run_t1_opt=run_t1_opt,
            t1_multiplicity=3,
            optimize_s0=optimize_s0,
            use_bfw=use_bfw,
        )
        ctx.extra['tadf_xtb_result'] = result

        # Write structured JSON summary
        import json
        json_path = workdir / "tadf_xtb_summary.json"

        def _opt_f(v, d=6):
            return round(float(v), d) if v is not None else None

        json_payload = {
            "tadf_xtb": {
                "settings": {
                    "label": result.label,
                    "excited_method": result.excited_method,
                    "xtb_method": result.xtb_method,
                    "charge": result.charge,
                    "multiplicity": result.multiplicity,
                    "energy_window_ev": energy_window,
                    "preopt": preopt,
                    "bfw": use_bfw,
                    "run_t1_opt": run_t1_opt,
                },
                "excited_states": {
                    "s1_ev": _opt_f(result.s1_ev, 4),
                    "s1_nm": _opt_f(result.s1_nm, 1),
                    "s1_f_osc": _opt_f(result.s1_f_osc, 5),
                    "t1_ev": _opt_f(result.t1_ev, 4),
                    "t1_nm": _opt_f(result.t1_nm, 1),
                    "delta_est_vertical_ev": _opt_f(result.delta_est_ev, 4),
                    "first_allowed_singlet": {
                        "state": result.first_allowed_singlet_state,
                        "ev": _opt_f(result.first_allowed_singlet_ev, 4),
                        "nm": _opt_f(result.first_allowed_singlet_nm, 1),
                        "f_osc": _opt_f(result.first_allowed_singlet_f_osc, 5),
                    } if result.first_allowed_singlet_ev is not None else None,
                    "brightest_singlet": {
                        "state": result.brightest_singlet_state,
                        "ev": _opt_f(result.brightest_singlet_ev, 4),
                        "nm": _opt_f(result.brightest_singlet_nm, 1),
                        "f_osc": _opt_f(result.brightest_singlet_f_osc, 5),
                    } if result.brightest_singlet_ev is not None else None,
                },
                "energetics": {
                    "s0_xtb_energy_eh": _opt_f(result.s0_xtb_energy_eh, 8),
                    "t1_vertical_xtb_ev": _opt_f(result.t1_vertical_xtb_ev, 4),
                    "t1_adiabatic_ev": _opt_f(result.t1_adiabatic_ev, 4),
                    "t1_relaxed_ev": _opt_f(result.t1_relaxed_ev, 4),
                    "t1_relaxation_ev": _opt_f(result.t1_relaxation_ev, 4),
                    "s1_relaxed_est_ev": _opt_f(result.s1_relaxed_est_ev, 4),
                },
                "photophysics": {
                    "lambda_abs_nm": _opt_f(result.lambda_abs_nm, 1),
                    "lambda_em_s1_nm": _opt_f(result.lambda_em_s1_nm, 1),
                    "lambda_pl_est_nm": _opt_f(result.lambda_pl_est_nm, 1),
                    "stokes_shift_est_ev": _opt_f(result.stokes_shift_est_ev, 4),
                    "delta_est_relaxed_est_ev": _opt_f(result.delta_est_relaxed_est_ev, 4),
                },
                "files": {
                    "workdir": str(result.workdir),
                    "s0_xyz": result.s0_xyz,
                    "t1_opt_xyz": result.t1_opt_xyz,
                    "crest_xyz": result.crest_xyz,
                    "goat_xyz": result.goat_xyz,
                },
            }
        }
        json_path.write_text(json.dumps(json_payload, indent=2, default=str), encoding="utf-8")
        logger.info("tadf_xTB JSON written to %s", json_path)

        # Write human-readable TXT report (DELFIN.txt style)
        def _fmt(v, d=3):
            return f"{v:.{d}f}" if v is not None else "n/a"

        sep = "-" * 72
        txt_path = workdir / "tadf_xtb_summary.txt"
        lines = [
            sep,
            "DELFIN — xTB TADF Screening (sTD-DFT-xTB)",
            sep,
            "",
            "Calculation settings:",
            f"  Label             = {result.label}",
            f"  Excited method    = {result.excited_method}",
            f"  xTB method        = {result.xtb_method}",
            f"  Charge            = {result.charge}",
            f"  Multiplicity      = {result.multiplicity}",
            f"  Preopt            = {preopt}",
            f"  BFW               = {'yes' if use_bfw else 'no'}",
            f"  Energy window     = {energy_window} eV",
            f"  T1 optimization   = {'yes' if run_t1_opt else 'no'}",
            "",
            sep,
            "Vertical excited states (at S0 geometry):",
            f"  S1                = {_fmt(result.s1_ev, 4):>10s} eV    ({_fmt(result.s1_nm, 1):>8s} nm,  f = {_fmt(result.s1_f_osc, 5)})",
            f"  T1                = {_fmt(result.t1_ev, 4):>10s} eV    ({_fmt(result.t1_nm, 1):>8s} nm)",
            f"  Delta_E(S-T) vert = {_fmt(result.delta_est_ev, 4):>10s} eV",
            "",
        ]

        if result.first_allowed_singlet_ev is not None:
            lines.append(
                f"  First allowed     = S{result.first_allowed_singlet_state:<3d}"
                f" {_fmt(result.first_allowed_singlet_ev, 4):>10s} eV"
                f"    ({_fmt(result.first_allowed_singlet_nm, 1):>8s} nm,"
                f"  f = {_fmt(result.first_allowed_singlet_f_osc, 5)})"
            )
        if result.brightest_singlet_ev is not None:
            lines.append(
                f"  Brightest singlet = S{result.brightest_singlet_state:<3d}"
                f" {_fmt(result.brightest_singlet_ev, 4):>10s} eV"
                f"    ({_fmt(result.brightest_singlet_nm, 1):>8s} nm,"
                f"  f = {_fmt(result.brightest_singlet_f_osc, 5)})"
            )
        if result.first_allowed_singlet_ev is not None or result.brightest_singlet_ev is not None:
            lines.append("")

        lines.append(sep)
        lines.append("Total energies:")
        if result.s0_xtb_energy_eh is not None:
            lines.append(f"  E(S0, xTB)        = {_fmt(result.s0_xtb_energy_eh, 8):>16s} Eh")
        if result.t1_xtb_energy_eh is not None:
            lines.append(f"  E(T1, xTB)        = {_fmt(result.t1_xtb_energy_eh, 8):>16s} Eh")
        lines.append("")

        lines.append(sep)
        lines.append("Adiabatic & relaxed energetics:")
        if result.t1_vertical_xtb_ev is not None:
            lines.append(f"  E(T1, vertical)   = {_fmt(result.t1_vertical_xtb_ev, 4):>10s} eV")
        if result.t1_adiabatic_ev is not None:
            lines.append(f"  E(T1, adiabatic)  = {_fmt(result.t1_adiabatic_ev, 4):>10s} eV")
        if result.t1_relaxed_ev is not None:
            lines.append(f"  E(T1, relaxed)    = {_fmt(result.t1_relaxed_ev, 4):>10s} eV")
        if result.t1_relaxation_ev is not None:
            lines.append(f"  T1 relaxation     = {_fmt(result.t1_relaxation_ev, 4):>10s} eV")
        if result.s1_relaxed_est_ev is not None:
            lines.append(f"  E(S1, rel. est.)  = {_fmt(result.s1_relaxed_est_ev, 4):>10s} eV")
        if result.delta_est_relaxed_est_ev is not None:
            lines.append(f"  Delta_E(S-T) rel. = {_fmt(result.delta_est_relaxed_est_ev, 4):>10s} eV")
        lines.append("")

        lines.append(sep)
        lines.append("Photophysical properties:")
        lines.append(f"  lambda_abs(S0->S1)  = {_fmt(result.lambda_abs_nm, 1):>8s} nm")
        if result.lambda_em_s1_nm is not None:
            lines.append(f"  lambda_em(S1)       = {_fmt(result.lambda_em_s1_nm, 1):>8s} nm")
        lines.append(f"  lambda_PL(est.)     = {_fmt(result.lambda_pl_est_nm, 1):>8s} nm")
        if result.stokes_shift_est_ev is not None:
            lines.append(f"  Stokes shift (est.) = {_fmt(result.stokes_shift_est_ev, 4):>10s} eV")
        lines.append("")

        lines.append(sep)
        lines.append(f"Working directory: {result.workdir}")
        lines.append(sep)

        txt_path.write_text("\n".join(lines) + "\n", encoding="utf-8")
        logger.info("tadf_xTB TXT report written to %s", txt_path)

        logger.info("tadf_xTB phase completed in %s", workdir)
        return True
    except Exception as exc:
        logger.error("tadf_xTB phase failed: %s", exc, exc_info=True)
        return False


# ---------------------------------------------------------------------------
# Post-processing and reporting
# ---------------------------------------------------------------------------


def collect_gibbs_energies(ctx: PipelineContext) -> Dict[str, Optional[float]]:
    """Collect Gibbs free energies for all redox states in the pipeline run.

    Thin wrapper around the canonical helper in ``delfin.energies``. Both
    this function and ``delfin.reporting.delfin_collector.collect_gibbs_energies``
    delegate to ``collect_gibbs_energies_from_dir`` so the state-file
    mapping and fallback rules live in exactly one place.
    """
    from delfin.energies import collect_gibbs_energies_from_dir

    esd_enabled, _, _, _ = parse_esd_config(ctx.config)
    return collect_gibbs_energies_from_dir(
        ctx.control_file_path.parent,
        esd_enabled=esd_enabled,
        occupier_fallback=True,
        log_progress=True,
    )


@dataclass
class SummaryResults:
    E_ox: Optional[float]
    E_ox_2: Optional[float]
    E_ox_3: Optional[float]
    E_red: Optional[float]
    E_red_2: Optional[float]
    E_red_3: Optional[float]
    E_00_t1: Optional[float]
    E_00_s1: Optional[float]
    multiplicity: int
    duration: float
    esd_summary: Optional[ESDSummary]


def compute_summary(ctx: PipelineContext, E_ref: float) -> SummaryResults:
    # Arbeitsverzeichnis: Ordner, in dem die CONTROL-Datei liegt
    working_dir = ctx.control_file_path.parent

    energies = collect_gibbs_energies(ctx)

    missing_potential_inputs = {
        '0': ('initial.out', ['E_ox', 'E_red', 'E_ox_2', 'E_red_2', 'E_ox_3', 'E_red_3']),
        '+1': ('ox_step_1.out', ['E_ox', 'E_ox_2']),
        '+2': ('ox_step_2.out', ['E_ox_2', 'E_ox_3']),
        '+3': ('ox_step_3.out', ['E_ox_3']),
        '-1': ('red_step_1.out', ['E_red', 'E_red_2']),
        '-2': ('red_step_2.out', ['E_red_2', 'E_red_3']),
        '-3': ('red_step_3.out', ['E_red_3']),
    }

    for key, (filename, potentials) in missing_potential_inputs.items():
        value = energies.get(key)
        file_path = working_dir / filename
        if value is None and file_path.exists():
            logger.info(
                "Skipping potentials %s (Gibbs data unavailable in %s)",
                ", ".join(potentials),
                filename,
            )

    m1_avg, m2_step, m3_mix, use_flags = calculate_redox_potentials(ctx.config, energies, E_ref)
    E_ox, E_ox_2, E_ox_3, E_red, E_red_2, E_red_3 = select_final_potentials(m1_avg, m2_step, m3_mix, use_flags)

    # E_00 calculation from ESD results (if ESD module is enabled)
    E_00_t1 = None
    E_00_s1 = None
    E_00_t2 = None
    E_00_s2 = None

    esd_summary: Optional[ESDSummary] = None
    esd_enabled, esd_states, esd_iscs, esd_ics = parse_esd_config(ctx.config)
    if esd_enabled:
        esd_dir = working_dir / "ESD"
        esd_summary = collect_esd_results(esd_dir, esd_states, esd_iscs, esd_ics, config=ctx.config)

        # Calculate E_00 energies from ESD state results
        # E_00 = [E(excited) - E(S0)] + [ZPE(excited) - ZPE(S0)]
        if esd_summary and esd_summary.states:
            s0_data = esd_summary.states.get("S0")
            if s0_data and s0_data.fspe is not None and s0_data.zpe is not None:
                # E_00 for T1
                t1_data = esd_summary.states.get("T1")
                if t1_data and t1_data.fspe is not None and t1_data.zpe is not None:
                    E_00_t1 = ((t1_data.fspe - s0_data.fspe) + (t1_data.zpe - s0_data.zpe)) * 27.211386245988
                    logger.info("E_00(T1) from ESD (eV): %s", E_00_t1)

                # E_00 for S1
                s1_data = esd_summary.states.get("S1")
                if s1_data and s1_data.fspe is not None and s1_data.zpe is not None:
                    E_00_s1 = ((s1_data.fspe - s0_data.fspe) + (s1_data.zpe - s0_data.zpe)) * 27.211386245988
                    logger.info("E_00(S1) from ESD (eV): %s", E_00_s1)

                # E_00 for T2
                t2_data = esd_summary.states.get("T2")
                if t2_data and t2_data.fspe is not None and t2_data.zpe is not None:
                    E_00_t2 = ((t2_data.fspe - s0_data.fspe) + (t2_data.zpe - s0_data.zpe)) * 27.211386245988
                    logger.info("E_00(T2) from ESD (eV): %s", E_00_t2)

                # E_00 for S2
                s2_data = esd_summary.states.get("S2")
                if s2_data and s2_data.fspe is not None and s2_data.zpe is not None:
                    E_00_s2 = ((s2_data.fspe - s0_data.fspe) + (s2_data.zpe - s0_data.zpe)) * 27.211386245988
                    logger.info("E_00(S2) from ESD (eV): %s", E_00_s2)

    duration = time.time() - ctx.start_time
    return SummaryResults(
        E_ox=E_ox,
        E_ox_2=E_ox_2,
        E_ox_3=E_ox_3,
        E_red=E_red,
        E_red_2=E_red_2,
        E_red_3=E_red_3,
        E_00_t1=E_00_t1,
        E_00_s1=E_00_s1,
        multiplicity=ctx.multiplicity,
        duration=duration,
        esd_summary=esd_summary,
    )



def interpret_method_alias(raw_method: str) -> Tuple[str, Optional[str]]:
    method_aliases = {
        'classic': 'classic',
        'manual': 'manually',
        'manually': 'manually',
        'occupier': 'OCCUPIER',
        'occ': 'OCCUPIER',
        'occuper': 'OCCUPIER',
    }

    canonical_method = method_aliases.get(raw_method.lower())
    if canonical_method is None:
        suggestions = difflib.get_close_matches(raw_method, method_aliases.keys(), n=1)
        return raw_method, suggestions[0] if suggestions else None
    return canonical_method, None


def _is_truthy_token(value: Any) -> bool:
    return str(value).strip().lower() in {"yes", "true", "1", "on"}


def _skip_xtb_goat_after_guppy(config: Dict[str, Any]) -> bool:
    return _is_truthy_token(config.get("_guppy_goat_completed", "no"))


def _skip_preprocessing_for_override(config: Dict[str, Any], workdir: Path) -> bool:
    """Return True when an --occupier-override is active and upstream artefacts
    (start.txt + initial ORCA output with OK marker) already exist. In that
    case GUPPY/XTB/XTB_GOAT must not be rerun — the override only affects
    downstream stages.
    """
    if not config.get("_occ_preferred_override"):
        return False
    start_txt = workdir / "start.txt"
    initial_out = workdir / "initial.out"
    if not (start_txt.exists() and initial_out.exists()):
        return False
    try:
        from delfin import smart_recalc
        if not smart_recalc.has_ok_marker(initial_out):
            return False
    except Exception:
        return False
    return True


#: Where a built structure has been handed on: its presence means the jobs
#: that follow were computed from the structure in start.txt.
_HANDED_ON = ("initial.out", "initial_OCCUPIER", "ESD", "ox_step_1.out", "red_step_1.out",
              "ox_step_1_OCCUPIER", "red_step_1_OCCUPIER")


def _control_text_in(workdir: Path) -> str:
    try:
        return (Path(workdir) / "CONTROL.txt").read_text(encoding="utf-8", errors="replace")
    except OSError:
        return ""


def _structure_kept_by_recalc(config: Dict[str, Any], workdir: Path, smiles: Optional[str]) -> str:
    """Why a recalc keeps the structure in start.txt instead of building it again ('' when it does not).

    The finished jobs were computed from that structure.  Built again, it
    need not come out the same: MANTA's builder has changed since many
    archived runs (its xTB inputs now carry ALPB and start from other
    frames), and a smart recalc then rebuilt the structure, reran the
    sampling and GOAT, and started everything after it from a different
    geometry.  It is built again when the edit since the last completed run
    reaches it (recalc_control), and, without such a record, when a MANTA
    run's SMILES is not the one it was built from.
    """
    from delfin import smart_recalc

    # The CPU job after a GPU job's GOAT (delfin/workflows/gpu_stage.py):
    # start.txt is GOAT's result, vouched for by the marker; raises when not.
    gpu_reason = gpu_stage.kept_structure(_control_text_in(workdir), workdir)
    if gpu_reason:
        config['_global_opt_stage_kept'] = True
        return gpu_reason
    if _skip_preprocessing_for_override(config, workdir):
        return "--occupier-override active, upstream geometry reused."
    if not smart_recalc.recalc_enabled():
        return ""
    if not (workdir / "start.txt").exists() or not any((workdir / n).exists() for n in _HANDED_ON):
        return ""
    change = config.get("_recalc_change")
    if change is not None:
        # set by a smart recalc only: a classic one keeps what is finished,
        # the structure the finished jobs were computed from included
        if config.get("_recalc_rebuild_structure"):
            return ""
        return "the structure the finished jobs were computed from is kept (start.txt)."
    if smiles and _resolve_smiles_converter(config) in ("MANTA", "GUPPY", "AUTO", "BEST"):
        built_from = workdir / "guppy_input.txt"
        try:
            same = built_from.read_text(encoding="utf-8", errors="replace").strip() == smiles.strip()
        except OSError:
            same = False
        if same:
            return "the structure MANTA built for this SMILES is kept (start.txt)."
    return ""


# ---------------------------------------------------------------------------
# MLP pre-optimisation (wave19 m4, opt-in via the CONTROL key mlp_preopt).
# Off (default) nothing runs and nothing is written.  On, the start
# geometry is relaxed with the chosen ML potential BEFORE the ORCA steps;
# the result is a better starting geometry, nothing more -- every final
# energy still comes from DFT.  A failed MLP step never stops the run:
# the run continues on the original geometry and says so.
# ---------------------------------------------------------------------------

#: Thread caps for an MLP step on a shared host (no GPU assumed here;
#: GPU and heavy runs belong on the cluster via sbatch).
_MLP_PREOPT_THREADS = 2
#: Force convergence and step budget for a pre-optimisation (screening
#: quality: a few force cycles suffice; the DFT optimisation finishes it).
_MLP_PREOPT_FMAX = 0.05
_MLP_PREOPT_STEPS = 200


def _run_mlp_preoptimize(atoms, backend: str, *, charge: int, mult: int,
                         device: str = "cpu") -> dict:
    """Optimise ``atoms`` with the MLP backend; test seam, fail-closed caller."""
    from delfin.mlp_tools.calculators import optimize_geometry

    return optimize_geometry(
        atoms, backend=backend, charge=charge, mult=mult, device=device,
        fmax=_MLP_PREOPT_FMAX, steps=_MLP_PREOPT_STEPS)


def _apply_mlp_preopt(config: Dict[str, Any], start_path: Path, *,
                      charge: int, mult: int) -> Optional[dict]:
    """Relax start.txt's coordinates with the CONTROL key's MLP, when set.

    Returns the optimiser summary (truthy) when the geometry was
    replaced, None when nothing ran or the step failed -- in every None
    case start.txt keeps its original coordinates and the run proceeds.
    """
    backend = str(config.get("mlp_preopt", "none") or "none").strip().lower()
    if backend in ("", "none", "no", "off", "false"):
        return None

    from delfin.define import _coordinate_lines

    body = start_path.read_text(encoding="utf-8", errors="ignore")
    atom_lines = _coordinate_lines(body)
    if not atom_lines:
        logger.warning(
            "[mlp_preopt] %s has no coordinate block; skipping the MLP "
            "pre-optimisation and continuing on the original geometry.",
            start_path.name)
        return None

    xyz_path = start_path.with_name("mlp_preopt_start.xyz")
    xyz_path.write_text(
        f"{len(atom_lines)}\nwritten by DELFIN mlp_preopt from {start_path.name}\n"
        + "\n".join(line.strip() for line in atom_lines) + "\n",
        encoding="utf-8")

    import os
    import ase.io

    # Deliberate thread cap: an MLP step here runs on a shared login or
    # compute node, never owns it. GPU runs belong on the cluster.
    for var in ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS"):
        os.environ.setdefault(var, str(_MLP_PREOPT_THREADS))

    try:
        atoms = ase.io.read(str(xyz_path), format="xyz")
        result = _run_mlp_preoptimize(atoms, backend, charge=charge, mult=mult)
    except Exception as exc:  # noqa: BLE001 -- the ORCA run must not die here
        logger.warning(
            "[mlp_preopt] MLP pre-optimisation with %r failed: %s. "
            "Continuing the run on the original geometry of %s.",
            backend, exc, start_path.name)
        return None
    if not result.get("converged"):
        logger.warning(
            "[mlp_preopt] MLP optimisation with %r did not converge after "
            "%s steps; keeping the original geometry of %s.",
            backend, result.get("n_steps"), start_path.name)
        return None

    # Write the relaxed geometry back in DELFIN's coordinate-block format
    # (bare atom rows, no xyz header) so every downstream reader sees the
    # same shape it always has.
    relaxed = "\n".join(
        f"{sym} {pos[0]:.6f} {pos[1]:.6f} {pos[2]:.6f}"
        for sym, pos in zip(atoms.get_chemical_symbols(),
                            atoms.get_positions()))
    start_path.write_text(relaxed + "\n", encoding="utf-8")
    logger.info(
        "[mlp_preopt] Start geometry relaxed with %s (MLP E=%.4f eV, "
        "%d steps). Screening value only -- final energies come from DFT.",
        backend, result.get("energy", float("nan")), result.get("n_steps", 0))
    return result


def _keep_built_structure(config: Dict[str, Any], workdir: Path) -> str:
    """The reason normalize_input_file kept the structure, for the pre-optimisation steps after it."""
    reason = config.get("_keep_built_structure")
    if reason:
        return str(reason)
    if _skip_preprocessing_for_override(config, workdir):
        return "--occupier-override active, upstream geometry reused."
    return ""


def _run_crest_stage(ctx: "PipelineContext", charge, multiplicity, keep_reason: str) -> None:
    """The CREST stage (CREST=yes), guarded like XTB_OPT and XTB_GOAT.

    Under a recalc that keeps the structure the finished jobs were computed
    from (*keep_reason*), an earlier CREST run that did not end normally but
    left a crest_best.xyz is not started again: a new search would overwrite
    start.txt, and the recalc would then compute the finished steps again from
    another geometry.  The stage is skipped with a warning instead.  Every
    other case runs :func:`run_crest_workflow` as before (it skips a run that
    ended normally under recalc itself).
    """
    from delfin import smart_recalc

    input_file = ctx.config.get('input_file')
    if keep_reason and smart_recalc.recalc_enabled() and crest_result_unfinished(input_file or "start.txt"):
        logger.warning(
            "[recalc] Skipping CREST: %s CREST/CREST.out has no normal end (the earlier run was killed or "
            "crashed); CREST is not run again, start.txt stays.", keep_reason)
        return
    run_crest_workflow(ctx.PAL, ctx.solvent, charge, multiplicity, input_file, config=ctx.config)


def _manta_run_settings(config: Dict[str, Any]) -> Dict[str, Any]:
    """What CONTROL says about building and funnelling the frames, read once.

    Shared by the MANTA route (``_run_guppy_for_smiles``) and the constructor
    funnel (``delfin.workflows.constructor_funnel``), so a key means the same
    in both.  Moved here verbatim from ``_run_guppy_for_smiles``; it also
    resets ``_guppy_goat_completed`` as that function always did.
    """
    import os

    pal_raw = config.get('PAL') or os.environ.get('SLURM_CPUS_PER_TASK') or '40'
    maxcore_raw = config.get('maxcore') or os.environ.get('DELFIN_MAXCORE') or '6000'
    try:
        pal = int(str(pal_raw).strip())
    except (ValueError, TypeError):
        pal = 40
    try:
        maxcore = int(str(maxcore_raw).strip())
    except (ValueError, TypeError):
        maxcore = 6000

    try:
        runs = int(str(config.get('GUPPY_RUNS', 20)).strip())
    except (ValueError, TypeError):
        runs = 20
    if runs <= 0:
        runs = 20


    try:
        seed = int(str(config.get('GUPPY_SEED', 31)).strip())
    except (ValueError, TypeError):
        seed = 31

    method = str(config.get('xTB_method') or 'XTB2').strip() or 'XTB2'

    # Everything CONTROL says about the builder, and about reducing its frames to
    # the one geometry the pipeline takes, read once and in one place.  Deriving
    # any of it a second time here is how MANTA_GOAT came to be validated by the
    # control file and then ignored by the run.
    from delfin.common.manta_settings import (
        builder_options as _builder_options,
        selection_options as _selection_options,
        LAST_CONSTRUCTION as _LAST_CONSTRUCTION,
    )
    build_options = _builder_options(config)
    selection = _selection_options(config)
    goat_topk = selection['refine_topk']
    parallel_jobs = selection['parallel_jobs']
    goat_parallel_jobs = parallel_jobs
    # CREST wants a GBSA solvent name; GOAT does not use it.  Passing the
    # CONTROL solvent through means a CREST refinement runs in the same medium
    # as everything downstream instead of in the gas phase by omission.
    manta_solvent = str(config.get('solvent') or '').strip()
    # The solvation the rest of the run uses, not a switch of MANTA's own.
    # Optimising the frames in the gas phase and then running everything
    # downstream in CPCM would rank the coordination isomers under a different
    # Hamiltonian than the one that decides anything afterwards -- and for a
    # complex carrying a formal charge that is not a small difference.
    from delfin.common.solvation import solvation_keyword_for_method
    manta_solvation = solvation_keyword_for_method(
        config.get('implicit_solvation_model'), manta_solvent, method)
    # MANTA_OPT_METHOD lets the frame optimisations run at a different xtb
    # level from the rest of the run -- GFN-FF to sift a large manifold, say,
    # while xTB_method stays GFN2 for everything downstream.  Unset, it follows
    # xTB_method, which is what it did before the key existed.
    if selection['optimise_method']:
        method = str(selection['optimise_method']).strip()
        logger.info("MANTA frame optimisation uses %s (MANTA_OPT_METHOD), "
                    "not xTB_method=%s",
                    method, config.get('xTB_method'))
    config['_guppy_goat_completed'] = 'no'

    # The four keys below are validated in control_validator (:1719-1722) and were
    # never handed to run_sampling, so every run silently took the function's own
    # defaults and four documented CONTROL knobs did nothing.  run_sampling has
    # accepted all four since it was written; only the call site was missing them.
    start_strategy = str(
        config.get('MANTA_START_STRATEGY')
        or config.get('GUPPY_START_STRATEGY')
        or 'isomers').strip().lower() or 'isomers'

    def _setting(name, legacy, fallback, cast):
        """CONTROL value under the new name, the old name, or the default."""
        raw = config.get(name)
        if raw is None or str(raw).strip() == '':
            raw = config.get(legacy)
        if raw is None or str(raw).strip() == '':
            return fallback
        try:
            return cast(str(raw).strip())
        except (ValueError, TypeError):
            return fallback

    # 0 means "the complete manifold".  It is not a truncation: the builder uses
    # max_isomers * cap_mult as its pre-UFF candidate budget, so a small number
    # shrinks the search rather than just shortening the answer.
    # An absent key is 0 too (it used to fall back to 100, a silent cap the CLI
    # and the dashboard never had).
    max_isomers = _setting('MANTA_MAX_ISOMERS', 'GUPPY_MAX_ISOMERS', 0, int)
    if max_isomers <= 0:
        max_isomers = 100000
    rmsd_cutoff = _setting('MANTA_RMSD_CUTOFF', 'GUPPY_RMSD_CUTOFF', 0.3, float)
    energy_window_kcal = _setting(
        'MANTA_ENERGY_WINDOW', 'GUPPY_ENERGY_WINDOW_KCAL', 25.0, float)
    return {
        'pal': pal,
        'maxcore': maxcore,
        'runs': runs,
        'seed': seed,
        'method': method,
        'build_options': build_options,
        'selection': selection,
        'goat_topk': goat_topk,
        'parallel_jobs': parallel_jobs,
        'goat_parallel_jobs': goat_parallel_jobs,
        'manta_solvent': manta_solvent,
        'manta_solvation': manta_solvation,
        'start_strategy': start_strategy,
        'max_isomers': max_isomers,
        'rmsd_cutoff': rmsd_cutoff,
        'energy_window_kcal': energy_window_kcal,
        '_LAST_CONSTRUCTION': _LAST_CONSTRUCTION,
    }


def _refine_that_ran(selection: Dict[str, Any],
                     summary: Dict[str, Any] | None) -> str | Dict[str, Any]:
    """The refinement that actually ran, for the provenance ``methods``.

    Honesty over configuration: ``refine_topk`` 0 means no refinement was
    requested, and a summary without a ``winner_source`` means none ran --
    both record "none".  When GOAT refinement ran, the value records the
    method with the number of frames it refined (``refine_topk``), so the
    provenance says what happened, not what the CONTROL default hoped.
    """
    topk = selection.get("refine_topk") or 0
    if not topk:
        return "none"
    source = str((summary or {}).get("winner_source") or "").strip().lower()
    if source in ("", "sampling"):
        return "none"
    return {"method": source, "refined": topk}


def _write_manta_start_info(smiles: str, start_path: Path,
                            settings: Dict[str, Any]) -> None:
    """start_info.json beside start.txt for the old MANTA route (best-effort).

    This route runs GUPPY sampling with no WEDDELL judging and no isomer
    ranking, so weddel_verdict, weddel_config and the isomer fields are
    honest nulls rather than invented verdicts; the energy and its method
    come from the sampling settings, the multiplicity is the geometry's
    own -- OCCUPIER decides the spin downstream.
    """
    try:
        from delfin.common.best_version import resolved_versions

        versions = resolved_versions(smiles)
        summary = {}
        summary_path = start_path.parent / "GUPPY" / "guppy_goat_summary.json"
        if summary_path.exists():
            try:
                summary = json.loads(summary_path.read_text(encoding="utf-8"))
            except (ValueError, OSError):
                summary = {}
        # guppy_sampling writes the winner nested ("winner": {label,
        # energy_eh, multiplicity}, guppy_sampling.py:2318-2329); no writer
        # emits a top-level "winner_label".  Absent summary -> honest null,
        # never the constant fallback for a frame nobody labelled.
        winner = summary.get("winner") or {}
        label = str(winner.get("label") or "").strip() or None
        winner_energy = winner.get("energy_eh")
        selection = settings.get("selection") or {}
        # The screen method CONTROL actually set (default none when
        # everything is optimised) -- not a hard-coded "energy", which
        # states a method that did not run.
        screen = str(selection.get("screen") or "none")
        # The spin the geometry was actually made at: the summary's own
        # winner record, else the requested multiplicity list.  The list
        # lives at settings["selection"]["multiplicities"] -- the
        # top-level key is never set in production (see the review's
        # probe of _manta_run_settings).
        multiplicity = winner.get("multiplicity")
        if multiplicity is None:
            requested = (settings.get("selection") or {}).get("multiplicities") or []
            multiplicity = requested[0] if requested else None

        payload = {
            "constructor": "MANTA",
            # The version fields are JSON-native, not a str()-ed settings
            # dict: best_construction() returns build settings, and a
            # Python repr inside a JSON string is not a version.
            "constructor_version": versions.get("manta") or None,
            "frame_label": label,
            "isomer_key": None,
            "isomer_rank": None,
            "weddell_verdict": None,
            # This route runs no WEDDELL judging, so the config name is
            # also an honest null -- recording a resolved-but-unused
            # config beside a null verdict would say "judged with it".
            "weddell_config": None,
            "methods": {
                "screen": screen,
                "opt": str(settings.get("method") or "XTB2"),
                # What actually ran, not what was configured: no
                # refinement (refine_topk 0) or no refinement result is
                # "none"; when GOAT ran, the count of refined frames
                # travels with it.
                "refine": _refine_that_ran(selection, summary),
            },
            "energy": {"value": winner_energy, "method": settings.get("method")}
                       if winner_energy is not None else None,
            "multiplicity": {
                "value": multiplicity,
                "note": "geometry-only; OCCUPIER decides the spin",
            },
            "point_group": _frame_point_group(start_path),
            "smiles": smiles,
        }
        write_start_info_json(start_path, payload)
    except Exception as exc:                          # noqa: BLE001
        logger.warning("GUPPY: start_info.json not written (%s).",
                       type(exc).__name__)


def _run_guppy_for_smiles(smiles: str, start_path: Path, config: Dict[str, Any]) -> None:
    """Run GUPPY sampling for a SMILES string and write best geometry to start_path.

    Used when ``smiles_converter=GUPPY`` is selected in CONTROL.txt. After
    completion, start_path contains the lowest-energy
    XTB2-optimised geometry in DELFIN coordinate format (no XYZ header),
    ready for XTB_OPT / XTB_GOAT / GOAT / subsequent ORCA steps.
    """
    from delfin.guppy_sampling import run_sampling, _recorded_screen_method

    workdir = start_path.parent / "GUPPY"
    guppy_input = start_path.parent / "guppy_input.txt"
    guppy_output = workdir / "GUPPY_try.xyz"
    best_coord = workdir / "best_coordniation.xyz"
    guppy_settings_path = start_path.parent / "guppy_settings.json"

    guppy_input.write_text(smiles + "\n", encoding="utf-8")

    settings = _manta_run_settings(config)
    pal = settings['pal']
    maxcore = settings['maxcore']
    runs = settings['runs']
    seed = settings['seed']
    method = settings['method']
    build_options = settings['build_options']
    selection = settings['selection']
    goat_topk = settings['goat_topk']
    parallel_jobs = settings['parallel_jobs']
    goat_parallel_jobs = settings['goat_parallel_jobs']
    manta_solvent = settings['manta_solvent']
    manta_solvation = settings['manta_solvation']
    start_strategy = settings['start_strategy']
    max_isomers = settings['max_isomers']
    rmsd_cutoff = settings['rmsd_cutoff']
    energy_window_kcal = settings['energy_window_kcal']
    _LAST_CONSTRUCTION = settings['_LAST_CONSTRUCTION']

    # Everything the builder can be told.  Without this it runs on the library
    # default profile -- 20 seeds against the 60 that `delfin-manta` uses by
    # default -- so the pipeline was asking for a weaker search than the command
    # line and had no way to say otherwise.

    guppy_settings = {
        'source': 'CONTROL.txt',
        'mode': 'guppy',
        'smiles': smiles,
        'runs': runs,
        'pal': pal,
        'maxcore': maxcore,
        'parallel_jobs': parallel_jobs,
        'goat_topk': goat_topk,
        'goat_parallel_jobs': goat_parallel_jobs,
        'seed': seed,
        'method': method,
        'start_strategy': start_strategy,
        'max_isomers': max_isomers,
        'builder': dict(build_options),
        # The construction set defines the builder's output more than the
        # quality profile does -- 42 environment flags against five profile
        # numbers -- and it was applied in cli.py and recorded nowhere.  This
        # is the set that was actually applied, not the config read a second
        # time, so the record cannot disagree with the run.
        'construction': dict(_LAST_CONSTRUCTION),
        'selection': dict(selection),
        'solvent': manta_solvent,
        'solvation': manta_solvation or 'gas phase',
        # The screen method that actually ran, not the one MANTA_SCREEN
        # asked for: an ordinary xtb served GFN2 under --gxtb is the exact
        # failure the helper's verification guards against, and this is
        # where the run summary says which one answered.
        'screen_method_run': _recorded_screen_method() or 'none',
        'rmsd_cutoff': rmsd_cutoff,
        'energy_window_kcal': energy_window_kcal,
        'input_file': guppy_input.name,
        'output_file': guppy_output.name,
        'winner_file': best_coord.name,
        'start_file': start_path.name,
        'cli_command': (
            f"python -m delfin.guppy_sampling {guppy_input.name} "
            f"--runs {runs} --pal {pal} --maxcore {maxcore} "
            f"--parallel-jobs {parallel_jobs} --goat-topk {goat_topk} "
            f"--goat-parallel-jobs {goat_parallel_jobs} --seed {seed} "
            f"--method {method} --output {guppy_output.name} --workdir {workdir.name}"
        ),
    }
    guppy_settings_path.write_text(json.dumps(guppy_settings, indent=2), encoding="utf-8")

    logger.info("smiles_converter=MANTA: building and ranking structures for SMILES → %s", start_path.name)
    ret = run_sampling(
        input_file=guppy_input,
        runs=runs,
        charge=None,
        pal=pal,
        maxcore=maxcore,
        parallel_jobs=parallel_jobs,
        method=method,
        output_file=guppy_output,
        workdir=workdir,
        seed=seed,
        allow_partial=True,
        goat_topk=goat_topk,
        goat_parallel_jobs=goat_parallel_jobs,
        start_strategy=start_strategy,
        max_isomers=max_isomers,
        rmsd_cutoff=rmsd_cutoff,
        energy_window_kcal=energy_window_kcal,
        builder_options=build_options,
        rank_multiplicity=selection['multiplicity'],
        keep_frames=selection['screen_keep'],
        screen_method=selection['screen'],
        screen_explicit=selection['screen_explicit'],
        screen_above=selection['screen_above'],
        multiplicities=selection['multiplicities'],
        optimise=selection['optimise'],
        refine=selection['refine'],
        solvent=manta_solvent,
        solvation=manta_solvation,
    )
    if ret != 0:
        raise RuntimeError("GUPPY sampling returned non-zero status")

    # The settings file was written before the sampling ran, so its
    # screen_method_run was computed too early and reads 'none'.  Now the
    # screen has actually run, rewrite the key from the recorder global:
    # the artifact must name the method that was really used.
    from delfin.guppy_sampling import _recorded_screen_method_writeback
    _recorded_screen_method_writeback(guppy_settings_path)

    summary_path = workdir / "guppy_goat_summary.json"
    if summary_path.exists():
        try:
            summary = json.loads(summary_path.read_text(encoding="utf-8"))
            if str(summary.get("winner_source", "")).strip().lower() == "goat":
                config['_guppy_goat_completed'] = 'yes'
                logger.info("GUPPY GOAT refinement selected final winner; downstream XTB_GOAT will be skipped.")
        except Exception as exc:  # noqa: BLE001
            logger.warning("Failed to parse GUPPY GOAT summary (%s): %s", summary_path, exc)

    if not best_coord.exists():
        raise RuntimeError(
            "GUPPY sampling did not produce best_coordniation.xyz - "
            "check GUPPY/ subdirectory for details."
        )

    # Strip 2-line XYZ header (natoms + comment) → DELFIN coordinate format
    lines = best_coord.read_text(encoding="utf-8").splitlines()
    coord_lines = [ln for ln in lines[2:] if ln.strip()]
    start_path.write_text("\n".join(coord_lines) + "\n", encoding="utf-8")
    logger.info("GUPPY: best geometry written to %s (%d atoms)", start_path.name, len(coord_lines))
    _write_manta_start_info(smiles, start_path, settings)


def _resolve_smiles_converter(config: Dict[str, Any]) -> str:
    """Return the effective SMILES converter with legacy fallback.

    Any spelling of a mode the one list knows (delfin.common.control_validator.
    SMILES_CONVERTER_MODES, with its aliases: GUPPY is MANTA).  A bare legacy
    GUPPY=yes that never went through config parsing (config._apply_guppy_legacy
    turns it into MANTA there) still comes back as the marker 'GUPPY', as it
    always did: the CONTROL route builds it as NORMAL, the thermodynamics route
    as MANTA.
    """
    from delfin.common.control_validator import (
        SMILES_CONVERTER_ALIASES, SMILES_CONVERTER_MODES, SMILES_CONVERTER_ROUTES)

    raw_value = str(config.get('smiles_converter', '') or '').strip().upper()
    mode = SMILES_CONVERTER_ALIASES.get(raw_value, raw_value)
    if mode in SMILES_CONVERTER_MODES or mode in SMILES_CONVERTER_ROUTES:
        return mode
    if str(config.get('GUPPY', 'no')).strip().lower() == 'yes':
        return 'GUPPY'
    return 'NORMAL'


#: CONTROL keys that are new with the constructor funnel.  Any of them set --
#: or smiles_converter=AUTO|BEST, or MANTA_OPT=xtb_held_shell -- sends the
#: SMILES through delfin.workflows.constructor_funnel.  The older MANTA_* keys
#: are not among them: the CONTROL template writes them for every converter,
#: and under a non-MANTA converter they have always done nothing.
_CONSTRUCTOR_FUNNEL_KEYS = ("SELECTION", "PRESET", "MANTA_SCREEN_ORDER", "MANTA_SPIN_CARRY",
                            "MANTA_SPIN_WINDOW", "MANTA_BRANCHES", "AUTO_THOROUGH")
_CONSTRUCTOR_FUNNEL_OFF = {"", "none", "no", "off", "false", "0"}


def _apply_preset_fills(config: Dict[str, Any]) -> None:
    """Put back what PRESET filled in (control_validator records it as
    ``_preset_fills``): the template defaults merged after validation may have
    overwritten a filled key the CONTROL file itself never wrote."""
    fills = config.get('_preset_fills')
    if isinstance(fills, dict):
        for key, value in fills.items():
            config[key] = value
        if fills.get('global_optimizer'):
            from delfin.config import _apply_global_optimizer_compat
            _apply_global_optimizer_compat(config)


def _wants_constructor_funnel(config: Dict[str, Any], converter: str) -> bool:
    """Whether this SMILES goes through the constructor funnel (new path)."""
    if not config or converter == 'GUPPY':
        return converter in ('AUTO', 'BEST')
    _apply_preset_fills(config)
    if converter in ('AUTO', 'BEST'):
        return True
    for key in _CONSTRUCTOR_FUNNEL_KEYS:
        text = str(config.get(key) or '').strip()
        if text.startswith('[') and text.endswith(']'):
            continue
        if text.lower() not in _CONSTRUCTOR_FUNNEL_OFF:
            return True
    return str(config.get('MANTA_OPT') or '').strip().lower() == 'xtb_held_shell'


def _write_smiles_xyz_to_start(start_path: Path, xyz_content: str) -> None:
    """Write DELFIN-format coordinates to start.txt."""
    start_path.write_text(xyz_content, encoding='utf-8')
    coord_count = len([line for line in xyz_content.splitlines() if line.strip()])
    logger.info("Converted SMILES to XYZ coordinates in %s (%d atoms)", start_path.name, coord_count)


#: start_info.json's stable schema: both build routes (the constructor funnel
#: and the MANTA/GUPPY route) write it beside start.txt, in this key order.
#: Nothing reads it yet except the dashboard's calculation browser, which
#: shows it when present.
START_INFO_KEYS = (
    "constructor",
    "constructor_version",
    "frame_label",
    "isomer_key",
    "isomer_rank",
    "weddell_verdict",
    "weddell_config",
    "methods",
    "energy",
    "multiplicity",
    "point_group",
    "smiles",
)

#: Keys written after the schema only when the payload carries them: a result
#: a time limit cut short says so (``deadline_truncated`` and what each cut
#: stage reached); every other file is byte-identical to the schema alone.
START_INFO_OPTIONAL_KEYS = (
    "deadline_truncated",
    "deadline_cuts",
    # which built frame won a cut run (pool place, tool, emitted order, hash)
    "winner_frame",
)


def write_start_info_json(start_path: Path, payload: Dict[str, Any]) -> Path:
    """Write ``start_info.json`` beside *start_path* and return its path.

    Both build routes call this after the winner frame is written to
    start.txt, so the frame's provenance travels with it.  start.txt itself
    is never touched: coordinates only, read by OCCUPIER and the DFT modules
    exactly as before.

    Raises ``ValueError`` when a required key is absent, so a malformed
    payload never reaches the browser pretending to be complete.  A key
    present but ``None`` is honest absence -- the old MANTA route runs no
    WEDDELL judging and no isomer ranking, and writes null there rather
    than inventing a verdict.
    """
    missing = [key for key in START_INFO_KEYS if key not in payload]
    if missing:
        raise ValueError(f"start_info.json is missing '{missing[0]}'")

    info_path = start_path.parent / "start_info.json"
    record = {key: payload[key] for key in START_INFO_KEYS}
    record.update({key: payload[key] for key in START_INFO_OPTIONAL_KEYS if key in payload})
    info_path.write_text(json.dumps(record, indent=2, default=str), encoding="utf-8")
    logger.info("Wrote %s (constructor %s, frame %s).", info_path.name,
                payload["constructor"], payload["frame_label"])
    return info_path


def _frame_point_group(start_path: Path) -> Dict[str, Any]:
    """The frame's point group with its tolerance, from the coordinates in
    *start_path*.

    Uses the existing routine (delfin.manta._symmetry_detection, Tier D) on a
    mol read from the written frame itself; the tolerance is the routine's
    ``tolerance`` argument, recorded so the symbol is reproducible.
    Best-effort: ``None`` on any error, never raises.
    """
    try:
        from numpy import asarray
        from rdkit.Chem import MolFromXYZBlock
        from rdkit.Chem.rdmolops import SanitizeMol
        from delfin.manta._symmetry_detection import detect_global_point_group
        from delfin.guppy_sampling import RDKIT_AVAILABLE
        if not RDKIT_AVAILABLE:
            return None
        rows = [ln for ln in start_path.read_text(encoding="utf-8").splitlines()
                if ln.strip()]
        coords = asarray(
            [[float(v) for v in ln.split()[1:4]] for ln in rows
             if len(ln.split()) >= 4],
            dtype=float,
        )
        if coords.shape[0] < 1:
            return None
        block = f"{coords.shape[0]}\nframe\n" + "\n".join(rows) + "\n"
        mol = MolFromXYZBlock(block)
        if mol is None:
            return None
        SanitizeMol(mol)
        pg, _ops, _perms = detect_global_point_group(mol, coords)
        return {"symbol": pg or "C1", "tolerance": 0.3}
    except Exception:                                # noqa: BLE001
        return None


def build_smiles_geometry(smiles: str, converter: str, start_path: Path,
                          config: Dict[str, Any]) -> str:
    """The one SMILES-conversion dispatch: build *smiles* with *converter* and
    write the geometry to *start_path*.

    Shared by ``normalize_input_file`` (the CONTROL route) and the
    ``smiles_to_xyz`` adapter (its ``converter`` parameter), so both speak the
    same modes with the same errors -- one dispatch, not two.  Raises
    ``ValueError`` when the conversion or the write fails and returns the
    geometry text that was written (raw coordinates, no XYZ header).
    """
    from delfin.smiles_converter import (
        CONSTRUCTOR_BUILDS,
        smiles_to_xyz,
        smiles_to_xyz_quick,
        smiles_to_xyz_with,
    )

    if _wants_constructor_funnel(config, converter):
        # AUTO, BEST, or a constructor the CONTROL file sends through the
        # selection and funnel (delfin.workflows.constructor_funnel).  Only
        # keys new with that module lead here, so an older CONTROL file never
        # does.
        from delfin.workflows.constructor_funnel import run_constructor_funnel
        try:
            run_constructor_funnel(smiles, start_path, config, converter)
        except Exception as exc:  # noqa: BLE001
            logger.error("%s constructor funnel failed: %s", converter, exc)
            raise ValueError(f"{converter} constructor funnel failed: {exc}") from exc
        return start_path.read_text(encoding='utf-8')

    if converter == 'MANTA':
        try:
            _run_guppy_for_smiles(smiles, start_path, config)
        except Exception as exc:  # noqa: BLE001
            logger.error("GUPPY sampling failed: %s", exc)
            raise ValueError(f"GUPPY sampling failed: {exc}") from exc
        return start_path.read_text(encoding='utf-8')

    if converter == 'QUICK':
        xyz_content, error = smiles_to_xyz_quick(smiles)

        if error:
            logger.error("QUICK SMILES conversion failed: %s", error)
            raise ValueError(f"QUICK SMILES conversion failed: {error}")

        try:
            _write_smiles_xyz_to_start(start_path, xyz_content)
        except Exception as exc:  # noqa: BLE001
            logger.error("Could not write QUICK-converted coordinates to '%s': %s", start_path, exc)
            raise ValueError(f"Could not write QUICK-converted coordinates: {exc}") from exc
        return xyz_content

    if converter in CONSTRUCTOR_BUILDS:
        # The shared external build (delfin.common.external_builders),
        # the same one as the dashboard's buttons; its first frame.
        xyz_content, error = smiles_to_xyz_with(converter, smiles, config)

        if error:
            logger.error("%s SMILES conversion failed: %s", converter, error)
            raise ValueError(f"{converter} SMILES conversion failed: {error}")

        try:
            _write_smiles_xyz_to_start(start_path, xyz_content)
        except Exception as exc:  # noqa: BLE001
            logger.error("Could not write %s coordinates to '%s': %s", converter, start_path, exc)
            raise ValueError(f"Could not write {converter} coordinates: {exc}") from exc
        return xyz_content

    if converter in ('NORMAL', 'GUPPY'):
        # NORMAL (and the bare legacy GUPPY=yes marker, as it always was): use the
        # robust DELFIN converter first, then fall back
        # to the quick single-conformer path if the full conversion fails.
        xyz_content, error = smiles_to_xyz(smiles)

        if error:
            logger.warning("NORMAL SMILES conversion failed, trying quick fallback: %s", error)
            xyz_content, error = smiles_to_xyz_quick(smiles)

        if error:
            logger.error("NORMAL SMILES conversion failed after quick fallback: %s", error)
            raise ValueError(f"NORMAL SMILES conversion failed after quick fallback: {error}")

        try:
            _write_smiles_xyz_to_start(start_path, xyz_content)
        except Exception as exc:  # noqa: BLE001
            logger.error("Could not write converted coordinates to '%s': %s", start_path, exc)
            raise ValueError(f"Could not write converted coordinates: {exc}") from exc
        return xyz_content

    raise ValueError(f"unknown smiles_converter mode: {converter}")


def normalize_input_file(config: Dict[str, Any], control_path: Path) -> str:
    input_entry = (config.get('input_file') or 'input.txt').strip() or 'input.txt'
    entry_path = Path(input_entry)
    if entry_path.is_absolute():
        input_path = resolve_path(entry_path)
    else:
        input_path = resolve_path(control_path.parent / entry_path)

    # Check if input contains SMILES
    from delfin.smiles_converter import is_smiles_string

    is_smiles = False
    try:
        content = input_path.read_text(encoding='utf-8', errors='ignore')
        is_smiles = is_smiles_string(content)
    except Exception as exc:  # noqa: BLE001
        logger.warning("Could not check for SMILES in '%s': %s", input_path, exc)

    if input_path.suffix.lower() == '.xyz':
        target = input_path.with_suffix('.txt')
        from delfin.define import convert_xyz_to_input_txt

        convert_xyz_to_input_txt(str(input_path), str(target))
        result_path = target
    else:
        result_path = input_path

    start_path = result_path.parent / 'start.txt'

    smiles_line = None
    if is_smiles:
        for line in content.split('\n'):
            line = line.strip()
            if line and not line.startswith('#') and not line.startswith('*'):
                smiles_line = line
                break

    kept = _structure_kept_by_recalc(config, start_path.parent, smiles_line)
    config['_keep_built_structure'] = kept
    if kept:
        logger.info("[recalc] Structure not built again: %s", kept)
        if smiles_line:
            config['_guppy_goat_completed'] = 'yes'
    # Handle SMILES conversion: write XYZ directly to start.txt, keep input.txt unchanged
    elif is_smiles:
        if smiles_line:
            logger.info("Detected SMILES in %s: %s", input_path.name, smiles_line)
            converter = _resolve_smiles_converter(config)
            logger.info("Using smiles_converter=%s for %s", converter, input_path.name)

            build_smiles_geometry(smiles_line, converter, start_path, config)
        else:
            logger.warning("SMILES format detected but no valid SMILES string found")
            # Fallback to normal copy
            try:
                if result_path.resolve() != start_path.resolve():
                    shutil.copyfile(result_path, start_path)
                elif not start_path.exists():
                    shutil.copyfile(result_path, start_path)
            except Exception as exc:  # noqa: BLE001
                logger.warning("Could not create geometry backup '%s': %s", start_path, exc)
    else:
        # Normal case: copy input.txt to start.txt
        try:
            if result_path.resolve() != start_path.resolve():
                shutil.copyfile(result_path, start_path)
            elif not start_path.exists():
                shutil.copyfile(result_path, start_path)
        except Exception as exc:  # noqa: BLE001
            logger.warning("Could not create geometry backup '%s': %s", start_path, exc)

    work_path = start_path if start_path.exists() else result_path

    # Opt-in MLP pre-optimisation (wave19 m4): only when the CONTROL key
    # mlp_preopt names a backend. Off, nothing runs and nothing changes.
    # Not in the CPU job after a GPU job's GOAT: the pre-optimisation ran
    # there, before GOAT, and start.txt is GOAT's result now.
    if not config.get('_global_opt_stage_kept'):
        _apply_mlp_preopt(config, start_path, charge=int(config.get("charge", 0) or 0),
                          mult=int(config.get("multiplicity_global_opt", 1) or 1))

    config.setdefault('input_file_original', str(result_path))
    config['input_file_backup'] = str(start_path)
    config['input_file'] = str(work_path)
    return str(work_path)
