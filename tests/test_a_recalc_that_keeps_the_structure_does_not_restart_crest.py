"""A recalc that keeps the structure does not start an unfinished CREST run again.

Since a recalc runs CREST again when CREST.out has no normal end, the CREST
stage needs the guard XTB_OPT and XTB_GOAT have: when the recalc keeps the
structure the finished jobs were computed from (start.txt plus a handed-on
result), a new search would overwrite start.txt and the recalc would compute
the finished steps again from another geometry.  The stage is skipped with a
warning.  And when CREST does run again, the files of the unfinished run are
set aside (renamed, never deleted), so a second failure leaves no foreign
crest_best.xyz behind.
"""
import inspect
import logging
from types import SimpleNamespace

import pytest

from delfin import xtb_crest
from delfin.workflows import pipeline

from test_a_killed_crest_run_is_not_taken_as_finished import BEST, KILLED_TAIL, NORMAL_TAIL, START

OTHER_BEST = "3\n  -12.999990\nC 0.1 0.0 0.0\nH 1.19 0.0 0.0\nH -0.45 0.95 0.0\n"


def _job(tmp_path, monkeypatch, crest_out_text, finished=True, recalc="1"):
    """A job folder: start.txt, CREST/ from an earlier run (crest_best.xyz +
    CREST.out), and -- when *finished* -- a handed-on DFT result
    (initial.out).  CREST stubbed: each start is recorded and writes a new
    crest_best.xyz."""
    work = tmp_path / "CREST"
    work.mkdir()
    (work / "crest_best.xyz").write_text(BEST, encoding="utf-8")
    (work / "crest_conformers.xyz").write_text(BEST + BEST, encoding="utf-8")
    if crest_out_text is not None:
        (work / "CREST.out").write_text(crest_out_text, encoding="utf-8")
    (tmp_path / "start.txt").write_text(START, encoding="utf-8")
    if finished:
        (tmp_path / "initial.out").write_text("ORCA TERMINATED NORMALLY\n", encoding="utf-8")
    calls = []

    def fake_run_tool(name, args, **kwargs):
        calls.append(name)
        kwargs["stdout"].write("CREST run\n" + NORMAL_TAIL)
        (work / "crest_best.xyz").write_text(OTHER_BEST, encoding="utf-8")

    monkeypatch.setattr(xtb_crest, "run_tool", fake_run_tool)
    monkeypatch.setattr(xtb_crest, "find_tool_executable", lambda name: "crest")
    monkeypatch.setattr(xtb_crest, "_stereo_gated_result",
                        lambda config, work, ensemble, best, input_path, label: best)
    monkeypatch.delenv("DELFIN_CENSO", raising=False)
    monkeypatch.setenv("DELFIN_RECALC", recalc)
    monkeypatch.chdir(tmp_path)
    config = {"input_file": "start.txt", "_recalc_change": {}}
    keep = pipeline._structure_kept_by_recalc(config, tmp_path, None)
    ctx = SimpleNamespace(PAL=1, solvent="water", config=config)
    return calls, keep, ctx


def test_a_finished_job_with_a_killed_crest_run_keeps_start_txt(tmp_path, monkeypatch, caplog):
    calls, keep, ctx = _job(tmp_path, monkeypatch, "CREST run\n" + KILLED_TAIL)
    assert keep, "the recalc keeps the structure of the finished job"
    with caplog.at_level(logging.WARNING):
        pipeline._run_crest_stage(ctx, 0, 1, keep)
    assert calls == []
    assert (tmp_path / "start.txt").read_text(encoding="utf-8") == START
    assert (tmp_path / "CREST" / "crest_best.xyz").read_text(encoding="utf-8") == BEST
    assert "no normal end" in caplog.text and "Skipping CREST" in caplog.text


def test_a_finished_job_with_a_normally_ended_crest_run_is_as_before(tmp_path, monkeypatch):
    calls, keep, ctx = _job(tmp_path, monkeypatch, "CREST run\n" + NORMAL_TAIL)
    pipeline._run_crest_stage(ctx, 0, 1, keep)
    assert calls == []                     # skipped inside run_crest_workflow, as before


def test_a_job_without_a_finished_result_runs_the_killed_crest_again(tmp_path, monkeypatch):
    calls, keep, ctx = _job(tmp_path, monkeypatch, "CREST run\n" + KILLED_TAIL, finished=False)
    assert not keep
    pipeline._run_crest_stage(ctx, 0, 1, keep)
    assert calls == ["crest"]


def test_without_recalc_the_guard_does_not_apply(tmp_path, monkeypatch):
    calls, _keep, ctx = _job(tmp_path, monkeypatch, "CREST run\n" + KILLED_TAIL, recalc="0")
    pipeline._run_crest_stage(ctx, 0, 1, "--occupier-override active, upstream geometry reused.")
    assert calls == ["crest"]


def test_every_crest_call_of_the_pipeline_goes_through_the_guard():
    source = inspect.getsource(pipeline)
    assert source.count("run_crest_workflow(") == 1          # only inside _run_crest_stage
    assert source.count("_run_crest_stage(ctx,") == 3        # the three phases


def test_a_restart_sets_the_unfinished_files_aside(tmp_path, monkeypatch):
    calls, _keep, ctx = _job(tmp_path, monkeypatch, "CREST run\n" + KILLED_TAIL, finished=False)
    pipeline._run_crest_stage(ctx, 0, 1, "")
    work = tmp_path / "CREST"
    assert calls == ["crest"]
    assert (work / "crest_best_aborted_1.xyz").read_text(encoding="utf-8") == BEST
    assert (work / "crest_conformers_aborted_1.xyz").read_text(encoding="utf-8") == BEST + BEST
    assert (work / "CREST_aborted_1.out").read_text(encoding="utf-8") == "CREST run\n" + KILLED_TAIL
    assert (work / "crest_best.xyz").read_text(encoding="utf-8") == OTHER_BEST


def test_set_aside_never_overwrites_an_earlier_set(tmp_path):
    work = tmp_path
    (work / "crest_best_aborted_1.xyz").write_text("first", encoding="utf-8")
    (work / "crest_best.xyz").write_text("second", encoding="utf-8")
    moved = xtb_crest._set_aside_unfinished_crest(work)
    assert [p.name for p in moved] == ["crest_best_aborted_2.xyz"]
    assert (work / "crest_best_aborted_1.xyz").read_text(encoding="utf-8") == "first"
    assert (work / "crest_best_aborted_2.xyz").read_text(encoding="utf-8") == "second"


def test_a_normally_ended_run_is_not_set_aside_when_crest_runs_without_recalc(tmp_path, monkeypatch):
    calls, _keep, ctx = _job(tmp_path, monkeypatch, "CREST run\n" + NORMAL_TAIL, finished=False, recalc="0")
    pipeline._run_crest_stage(ctx, 0, 1, "")
    assert calls == ["crest"]
    assert not list((tmp_path / "CREST").glob("*_aborted_*"))


@pytest.mark.parametrize("text, unfinished", [
    ("CREST run\n" + KILLED_TAIL, True), ("CREST run\n" + NORMAL_TAIL, False), (None, True)],
    ids=["killed", "normal-end", "no-crest-out"])
def test_crest_result_unfinished_reads_the_folder_next_to_the_input(tmp_path, monkeypatch, text, unfinished):
    _job(tmp_path, monkeypatch, text)
    assert xtb_crest.crest_result_unfinished("start.txt") is unfinished
    assert xtb_crest.crest_result_unfinished(str(tmp_path / "start.txt")) is unfinished
