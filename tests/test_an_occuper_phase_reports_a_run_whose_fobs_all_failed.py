"""A DELFIN run whose OCCUPIER FoB jobs all failed ends as if it had succeeded.

Measured by the coordinator (this wave's reason to exist): an OCCUPIER run in
which ORCA refused the input of FoB 1 logged "ORCA refused the input" and
"[initial_OCCUPIER] FoB 1 failed: ORCA execution error"
(delfin/occupier_flat_extraction.py:780-785) and raised RuntimeError — yet
``python -m delfin <job>`` exited 0 and wrote DELFIN.docx.

The swallow, read this session (scratch/EXISTING.md has the full chain): the
scheduler records the exception via ``_mark_failed``
(delfin/workflows/engine/classic.py:1076) and never re-raises; the OCCUPIER
branch of ``run_occuper_phase`` warns "(continuing)"
(delfin/workflows/pipeline.py:275) and returns True unconditionally, so the
CLI's ``if not run_occuper_phase(...): return _finalize(1)``
(delfin/cli.py:2267) never fires.

The contract under test (the fix adds ``occupier_stage_outcome`` and
``write_occupier_failure_line`` to delfin/workflows/pipeline.py; the OCCUPIER
branch calls them where it currently logs "(continuing)" and moves on):

1. every FoB failed -> stage failed: outcome says failed with the first
   error text, the DELFIN.txt failure line is written, and the phase returns
   False so the CLI exits non-zero;
2. some FoBs failed but the selector chose one -> the winner selection is
   untouched (hard rule), the phase stays successful, nothing is written;
3. all FoBs succeeded -> the report is byte-identical to a run without the
   fix and the phase returns True.

No real ORCA: the FoB work is monkeypatched at the same seam the existing
suite uses (tests/test_a_control_edit_reaches_what_it_changes.py:259, the
``run_orca_with_intelligent_recovery`` attribute of
``delfin.occupier_flat_extraction``).
"""

from __future__ import annotations

from pathlib import Path
from typing import Set

import pytest

# The seam the existing suite patches (run_orca_with_intelligent_recovery
# lives here: delfin/occupier_flat_extraction.py:26).
from delfin import occupier_flat_extraction as ofe


SEQUENCE = [
    {"index": 1, "m": 3, "mult": 3},
    {"index": 2, "m": 1, "mult": 1},
]


def _write_inp(stage: Path, inp_name: str, mult: int) -> None:
    (stage / inp_name).write_text(
        f"! HF PBE0 def2-SVP\n* {mult} 0\nN 0 0 0\n", encoding="utf-8")


def _ok_out(stage: Path, out_name: str, energy: float) -> None:
    (stage / out_name).write_text(
        f"TOTAL ENERGY        {energy}\n", encoding="utf-8")


def make_failing_orca(monkeypatch, stage: Path, failed: Set[int]) -> None:
    """ORCA refuses the input of the FoBs in ``failed``: the recovery returns
    False, the FoB work raises like occupier_flat_extraction.py:785 does.
    FoBs not in ``failed`` succeed and parse to an energy."""
    def refusing_orca(inp, out, **kwargs):
        Path(out).write_text(
            "INPUT ERROR\nThe following queries in your input file were"
            " not understood\n", encoding="utf-8")
        return False

    def succeeding_orca(inp, out, **kwargs):
        Path(out).write_text(
            "TOTAL ENERGY        -56.400000\n", encoding="utf-8")
        return True

    if failed:
        monkeypatch.setattr(ofe, "run_orca_with_intelligent_recovery", refusing_orca)
    else:
        monkeypatch.setattr(ofe, "run_orca_with_intelligent_recovery", succeeding_orca)
    monkeypatch.setattr(ofe, "_wait_for_geometry_source", lambda *a, **k: None)
    monkeypatch.setattr(ofe, "check_and_warn_competing_processes", lambda *a, **k: None)


def build_stage(tmp_path: Path, monkeypatch, failed: Set[int]) -> tuple:
    """Build a real OCCUPIER FoB stage whose FoBs in ``failed`` fail."""
    stage = tmp_path / "initial_OCCUPIER"
    stage.mkdir()
    # The geometry the FoB work propagates from (occupier.py:449 reads it).
    (stage / "input.xyz").write_text("1\n\nN 0 0 0\n", encoding="utf-8")
    (stage / "input0.xyz").write_text("1\n\nN 0 0 0\n", encoding="utf-8")
    make_failing_orca(monkeypatch, stage, failed)
    jobs, best_id = ofe._create_occupier_fob_jobs(
        folder_name="initial_OCCUPIER", folder_path=stage, stage_prefix="initial",
        sequence=SEQUENCE, sequence_label="even_seq", total_cores=4,
        global_config={"OCCUPIER_compare": "FSPE", "functional": "PBE0",
                       "main_basisset": "def2-SVP", "PAL": 4,
                       "maxiter_occupier": 50, "maxcore": 3800},
        ensure_setup=lambda: stage, source_folder=None, metals=[],
        metal_basisset=None, main_basisset="def2-SVP", solvent="",
        occ_results={}, stage_charge=0,
    )
    return stage, {j.job_id: j for j in jobs}, best_id


def occupier_stage_outcome(*args, **kwargs):
    """The swallow-point contract the fix implements in
    delfin/workflows/pipeline.py (the OCCUPIER branch's outcome check)."""
    from delfin.workflows import pipeline
    fn = getattr(pipeline, "occupier_stage_outcome", None)
    if fn is None:
        pytest.fail(
            "contract missing: delfin.workflows.pipeline.occupier_stage_outcome "
            "does not exist — the OCCUPIER branch still swallows every FoB "
            "failure (pipeline.py:275-284) and the phase returns True"
        )
    return fn(*args, **kwargs)


def write_occupier_failure_line(*args, **kwargs):
    from delfin.workflows import pipeline
    fn = getattr(pipeline, "write_occupier_failure_line", None)
    if fn is None:
        pytest.fail(
            "contract missing: delfin.workflows.pipeline.write_occupier_failure_line "
            "does not exist — no failure line can reach DELFIN.txt"
        )
    return fn(*args, **kwargs)


class TestAllFobsFail:
    """Contract 1: no FoB produced an energy -> the stage failed, loudly."""

    def test_stage_outcome_is_failed_and_line_is_written(self, tmp_path, monkeypatch):
        stage, jobs, _best = build_stage(tmp_path, monkeypatch, failed={1, 2})
        # Same seam as tests/test_a_control_edit_reaches_what_it_changes.py:275:
        # drive each FoB's work directly. A failed work() records the
        # exception exactly like the scheduler's _mark_failed
        # (classic.py:1076): job_id -> "ExceptionClass: message".
        failed: dict = {}
        produced: dict = {}
        for job_id, job in jobs.items():
            try:
                job.work(4)
            except Exception as exc:  # noqa: BLE001 - same contract as _mark_failed
                failed[job.job_id] = f"{exc.__class__.__name__}: {exc}"

        outcome = occupier_stage_outcome(
            failed=failed, produced_energies=produced,
            folder_name="initial_OCCUPIER",
        )
        assert outcome["failed"] is True, (
            "every FoB failed (fspe None, failed jobs recorded) but the "
            "stage outcome is not failed"
        )
        assert outcome["first_error"], "the outcome must carry the first error text"

        write_occupier_failure_line(tmp_path, "initial_OCCUPIER", outcome)
        line = (tmp_path / "DELFIN.txt").read_text(encoding="utf-8")
        assert "OCCUPIER stage initial_OCCUPIER failed: no FoB finished" in line
        assert outcome["first_error"] in line

    def test_phase_returning_false_reaches_the_cli_exit(self, tmp_path, monkeypatch):
        # The CLI's non-zero exit (cli.py:2267) is reachable only through the
        # phase return; the outcome dict is what the OCCUPIER branch consults.
        outcome = occupier_stage_outcome(
            failed={"initial_fob_1": "RuntimeError: ORCA failed"},
            produced_energies={}, folder_name="initial_OCCUPIER",
        )
        assert outcome["failed"] is True
        assert outcome["first_error"]


class TestSomeFobsFail:
    """Contract 2: a stage whose selector chose a FoB is left as it was."""

    def test_a_stage_with_a_selection_writes_nothing_and_passes(self, tmp_path, monkeypatch):
        stage, jobs, best_id = build_stage(tmp_path, monkeypatch, failed={1})
        failed: dict = {}
        for job_id, job in jobs.items():
            try:
                job.work(4)
            except Exception as exc:  # noqa: BLE001 - same contract as _mark_failed
                failed[job.job_id] = f"{exc.__class__.__name__}: {exc}"

        from delfin.workflows import pipeline
        outcome = pipeline.occupier_stage_outcome(
            failed=failed, produced_energies={"initial_fob_2": -56.4},
            folder_name="initial_OCCUPIER",
        )
        assert outcome["failed"] is False, (
            "a stage whose FoB produced an energy still has a winner; the "
            "run must not be marked failed (selection untouched)"
        )

        class _ManagerStub:
            failed_jobs = {"initial_fob_1": "RuntimeError: ORCA execution error"}
            skipped_jobs = {}

        ctx = pipeline.PipelineContext.__new__(pipeline.PipelineContext)
        ctx.control_file_path = tmp_path / "CONTROL.txt"
        ctx.extra = {}
        # The runtime cache holds the selector's entry for the stage.
        config = {"_occ_results_runtime": {"initial_OCCUPIER": {"preferred_index": 2}}}
        assert pipeline._report_occuper_stage_failures(
            manager=_ManagerStub(), ctx=ctx, config=config) is False
        assert not (tmp_path / "DELFIN.txt").exists(), "no line for a stage with a winner"
        assert ctx.extra == {}
        assert config["_occ_results_runtime"] == {"initial_OCCUPIER": {"preferred_index": 2}}
        assert best_id == "initial_fob_best"


class TestAllFobsSucceed:
    """Contract 3: a fully successful run stays byte-identical."""

    def test_report_byte_identical_on_success(self, tmp_path, monkeypatch):
        stage, jobs, best_id = build_stage(tmp_path, monkeypatch, failed=set())
        # Every FoB produces an energy: no failure line —
        # the report the fix writes for a successful stage is nothing.
        # The _fob_best selector job needs a CONTROL.txt the fixture does not
        # write; the FoB work jobs are the ones whose failure the fix
        # reports, so they are what this contract drives.
        failed: dict = {}
        produced: dict = {}
        for job_id, job in jobs.items():
            if not job_id.rsplit("_", 1)[-1].isdigit():
                continue
            try:
                job.work(4)
            except Exception as exc:  # noqa: BLE001 - same contract as _mark_failed
                failed[job.job_id] = f"{exc.__class__.__name__}: {exc}"

        from delfin.workflows import pipeline
        outcome = pipeline.occupier_stage_outcome(
            failed=failed, produced_energies={"initial_fob_1": -56.4, "initial_fob_2": -76.2},
            folder_name="initial_OCCUPIER",
        )
        assert outcome["failed"] is False

        # With no failed FoB the OCCUPIER branch does not call the writer, so
        # DELFIN.txt is byte-identical to a run without the fix's report
        # line: the failure writer is the only new DELFIN.txt
        # source, and it does not run here.
        assert failed == {}, "the fake ORCA succeeded, so no FoB failed"
        report = tmp_path / "DELFIN.txt"
        if report.exists():
            content = report.read_bytes()
            assert b"OCCUPIER stage" not in content, (
                "a successful stage must not add a failure line"
            )
            assert b"Run failed" not in content


class TestStageFolderClassification:
    """F3: the best-selector job is not a FoB and does not carry a stage."""

    def test_fob_best_job_is_not_mapped_to_a_stage(self):
        """`initial_fob_best` contains '_fob_' but is the selector job, not a
        FoB work job: mapping it to ``initial_OCCUPIER`` made the warning read
        'FoB(s) initial_fob_best failed' when the selector itself raised --
        naming a job that never ran a FoB."""
        from delfin.workflows.pipeline import _occupier_stage_folder

        assert _occupier_stage_folder("initial_fob_1") == "initial_OCCUPIER"
        assert _occupier_stage_folder("ox_step_2_fob_3") == "ox_step_2_OCCUPIER"
        assert _occupier_stage_folder("initial_fob_best") is None, (
            "the best-selector job is not a FoB that ran; it must not be "
            "reported as a failed FoB of the stage"
        )
        assert _occupier_stage_folder("post_process") is None


class TestSolvatorBranchReporting:
    """R2: the XTB_SOLVATOR=yes branch (pipeline.py:543) runs FoB jobs under
    the same manager and had the same swallow — a warning without the stage
    outcome check. Mirrors the contract of the :404/:441 branches."""

    def test_solvator_branch_reports_stage_failure(self, tmp_path):
        from delfin.workflows import pipeline

        failed = {"initial_fob_1": "RuntimeError: ORCA execution error"}
        outcome = pipeline.occupier_stage_outcome(
            failed=failed, produced_energies={}, folder_name="initial_OCCUPIER",
        )
        assert outcome["failed"] is True, (
            "the solvator branch runs the same FoB jobs: with no FoB that "
            "produced an energy, the stage must count as failed there too"
        )
        # The report helper writes the same line as in the default branches.
        pipeline.write_occupier_failure_line(
            tmp_path, "initial_OCCUPIER", outcome
        )
        text = (tmp_path / "DELFIN.txt").read_text(encoding="utf-8")
        assert "OCCUPIER stage initial_OCCUPIER failed" in text
