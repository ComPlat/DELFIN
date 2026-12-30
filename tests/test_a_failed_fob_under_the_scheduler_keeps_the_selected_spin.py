"""A failed OCCUPIER FoB, run through the real scheduler.

The FoB jobs of one stage (``_create_occupier_fob_jobs``) run in the real
``_WorkflowManager``; only ORCA is replaced.  Two outcomes are pinned:

* FoB 2 fails, FoB 1 finished: the best-FoB selector still runs (it is an
  inline job), registers FoB 1 in the runtime cache, and the stage report
  classifies the stage as successful and writes nothing -- the spin
  selection is the one the selector made.
* FoB 1 fails: FoB 2 depends on it and is skipped, nothing is selected, and
  the stage is classified as failed with the first error text.
"""

from __future__ import annotations

from pathlib import Path

from delfin import occupier_flat_extraction as ofe
from delfin.workflows import pipeline

SEQUENCE = [{"index": 1, "m": 3, "mult": 3}, {"index": 2, "m": 1, "mult": 1}]
CONFIG = {"OCCUPIER_compare": "FSPE", "functional": "PBE0",
          "main_basisset": "def2-SVP", "PAL": "2", "maxiter_occupier": 50,
          "maxcore": "500", "parallel_workflows": "auto"}


def _run_stage(tmp_path: Path, monkeypatch, failing_index: int):
    # The global job manager writes its metrics file into the current directory.
    monkeypatch.chdir(tmp_path)
    stage = tmp_path / "initial_OCCUPIER"
    stage.mkdir()
    (stage / "CONTROL.txt").write_text("charge=0\nmethod=OCCUPIER\nsolvent=water\n")
    (stage / "input.xyz").write_text("1\n\nN 0 0 0\n")
    (stage / "input0.xyz").write_text("1\n\nN 0 0 0\n")

    def orca(inp, out, **_kwargs):
        stem = Path(inp).stem  # input (FoB 1), input2 (FoB 2)
        index = int(stem[len("input"):] or 1)
        if index == failing_index:
            Path(out).write_text("INPUT ERROR\n")
            return False
        Path(out).write_text("FINAL SINGLE POINT ENERGY      -56.4\n"
                             "****ORCA TERMINATED NORMALLY****\n")
        return True

    monkeypatch.setattr(ofe, "run_orca_with_intelligent_recovery", orca)
    monkeypatch.setattr(ofe, "_wait_for_geometry_source", lambda *a, **k: None)
    monkeypatch.setattr(ofe, "check_and_warn_competing_processes", lambda *a, **k: None)

    config = dict(CONFIG)
    occ_results = config.setdefault("_occ_results_runtime", {})
    jobs, _best = ofe._create_occupier_fob_jobs(
        folder_name="initial_OCCUPIER", folder_path=stage, stage_prefix="initial",
        sequence=SEQUENCE, sequence_label="even_seq", total_cores=2,
        global_config=config, ensure_setup=lambda: stage, source_folder=None,
        metals=[], metal_basisset=None, main_basisset="def2-SVP", solvent="",
        occ_results=occ_results, stage_charge=0)

    from delfin.global_manager import get_global_manager
    from delfin.parallel_classic_manually import _WorkflowManager
    global_manager = get_global_manager()
    global_manager.initialize({"PAL": "2", "maxcore": "500", "parallel_workflows": "auto"})
    manager = _WorkflowManager(config, label="fob_probe")
    try:
        for job in jobs:
            manager.add_job(job)
        manager.run()
        ctx = pipeline.PipelineContext.__new__(pipeline.PipelineContext)
        ctx.control_file_path = tmp_path / "CONTROL.txt"
        ctx.extra = {}
        stage_failed = pipeline._report_occuper_stage_failures(manager, ctx, config)
        return (dict(manager.failed_jobs), dict(manager.skipped_jobs),
                dict(occ_results), stage_failed, ctx.extra)
    finally:
        manager.shutdown()
        global_manager.shutdown()


def test_a_later_fob_failing_keeps_the_selection_and_writes_nothing(tmp_path, monkeypatch):
    failed, skipped, cache, stage_failed, extra = _run_stage(tmp_path, monkeypatch, 2)
    assert set(failed) == {"initial_fob_2"}
    assert skipped == {}
    # The selector ran and chose FoB 1: this entry is the selector's, the
    # report code does not write the runtime cache.
    assert cache["initial_OCCUPIER"]["preferred_index"] == 1
    assert stage_failed is False
    assert extra == {}
    assert not (tmp_path / "DELFIN.txt").exists(), "no line for a stage with a winner"


def test_the_first_fob_failing_fails_the_stage(tmp_path, monkeypatch):
    failed, skipped, cache, stage_failed, _extra = _run_stage(tmp_path, monkeypatch, 1)
    assert set(failed) == {"initial_fob_1"}
    assert skipped == {"initial_fob_2": ["initial_fob_1"]}
    assert "initial_OCCUPIER" not in cache
    assert stage_failed is True
    line = (tmp_path / "DELFIN.txt").read_text(encoding="utf-8")
    assert "OCCUPIER stage initial_OCCUPIER failed: no FoB finished" in line
    assert "RuntimeError: ORCA failed for FoB 1 in initial_OCCUPIER" in line
