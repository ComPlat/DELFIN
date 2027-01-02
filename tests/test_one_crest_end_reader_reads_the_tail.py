"""One reader decides whether a CREST run ended normally, and it reads the tail.

``delfin.agent.run_evidence.crest_terminated_normally`` is the only place that
reads CREST's normal-termination line: the recalc skip of
``run_crest_workflow``, ``crest_result_unfinished`` (the recalc guard of the
pipeline CREST stage), the CREST adapter and the tadf_xtb CREST stage all ask
it.  It reads the last :data:`CREST_TAIL_BYTES` of the output, so a long
search's output is never read whole, and a line cut by the window start is
not taken for the marker.

The tadf_xtb CREST stage carries the pipeline's guard: under a recalc that
keeps the structure the stage handed on to the later stages, an earlier run
without a normal end is not started again; when CREST does run again over
an unfinished run, its files are set aside as ``<stem>_aborted_<n>``.
"""
from __future__ import annotations

import hashlib
import inspect
import json
import logging
from pathlib import Path

import pytest

from delfin import tadf_xtb, xtb_crest
from delfin.agent import run_evidence

MARKER = " CREST terminated normally.\n"
BEST = "3\n  -11.5\nO 0.0 0.0 0.0\nH 0.96 0.0 0.0\nH -0.24 0.93 0.0\n"
OTHER_BEST = "3\n  -11.2\nO 0.0 0.0 0.0\nH 0.99 0.0 0.0\nH -0.30 0.90 0.0\n"
# A killed run: the last sub-step's timing block, no final line.
KILLED = "CREST run\n * wall-time:     0 d,  0 h,  0 min,  1.234 sec\n"


def _tail_bytes() -> int:
    return getattr(run_evidence, "CREST_TAIL_BYTES", None) or 0


def _reader():
    return run_evidence.crest_terminated_normally


# ---------------------------------------------------------------------------
# The tail read
# ---------------------------------------------------------------------------

def test_the_tail_window_is_64_kib():
    assert run_evidence.CREST_TAIL_BYTES == 64 * 1024


def test_a_large_output_with_the_marker_near_its_end_is_accepted(tmp_path: Path):
    """2 MB of search output, the marker, then 30 KiB after it: inside a
    64 KiB tail, outside an 8 KiB one."""
    out = tmp_path / "CREST.out"
    after = ("   timing line after the end\n" * 1100)[: 30 * 1024]
    out.write_text(("x" * 99 + "\n") * 20000 + MARKER + after, encoding="utf-8")
    assert out.stat().st_size > 2_000_000
    assert _reader()(out) is True


def test_a_marker_only_outside_the_tail_is_not_accepted(tmp_path: Path):
    """The marker sits early; more than the tail window follows it.  A reader
    of the whole file would accept it."""
    out = tmp_path / "CREST.out"
    after = "y" * 99 + "\n"
    n_after = (64 * 1024) // len(after) + 20
    out.write_text("head\n" + MARKER + after * n_after, encoding="utf-8")
    assert _reader()(out) is False


def test_a_line_cut_by_the_window_start_is_not_the_marker(tmp_path: Path):
    """The window starts inside a line that ends with the marker phrase; the
    remaining fragment alone would match as a whole line."""
    window = _tail_bytes() or 64 * 1024
    line = "not ok: CREST terminated normally.\n"
    fragment = "CREST terminated normally.\n"   # what the window sees of it
    prefix_len = len(line) - len(fragment)
    filler_after = "z" * (window - len(fragment) - 1) + "\n"
    head = "h" * 100 + "\n"
    out = tmp_path / "CREST.out"
    out.write_text(head + line + filler_after, encoding="utf-8")
    # the window starts exactly at the fragment
    assert out.stat().st_size - window == len(head) + prefix_len
    assert _reader()(out) is False


def test_a_marker_line_that_starts_at_the_window_start_is_read(tmp_path: Path):
    """The window starts exactly at the start of the marker line (the byte
    before it is a newline): that line is whole and counts."""
    window = _tail_bytes() or 64 * 1024
    filler_after = "z" * (window - len(MARKER) - 1) + "\n"
    head = "h" * 100 + "\n"
    out = tmp_path / "CREST.out"
    out.write_text(head + MARKER + filler_after, encoding="utf-8")
    assert out.stat().st_size - window == len(head)
    assert _reader()(out) is True


def test_a_one_line_output_holding_only_the_marker_is_accepted(tmp_path: Path):
    """An output shorter than the window is read from its first byte; its
    first line is a whole line."""
    out = tmp_path / "CREST.out"
    out.write_text(MARKER, encoding="utf-8")
    assert _reader()(out) is True


def test_a_real_crest_output_is_accepted_and_its_cut_copy_is_not(tmp_path: Path):
    real = Path(__file__).parent / "fixtures" / "crest_real" / "h2o_quick_CREST.out"
    assert _reader()(real) is True
    cut = tmp_path / "CREST.out"
    cut.write_text(real.read_text(encoding="utf-8").rsplit("CREST terminated", 1)[0],
                   encoding="utf-8")
    assert _reader()(cut) is False


# ---------------------------------------------------------------------------
# One implementation: xtb_crest delegates
# ---------------------------------------------------------------------------

def test_xtb_crest_has_no_reader_of_its_own():
    assert xtb_crest.crest_terminated_normally is run_evidence.crest_terminated_normally
    assert not hasattr(xtb_crest, "_crest_ended_normally")
    assert not hasattr(xtb_crest, "_CREST_TAIL_BYTES")
    for module in (xtb_crest, tadf_xtb):
        assert "CREST terminated normally" not in inspect.getsource(module), module.__name__


def _crest_folder(tmp_path: Path, crest_out: str) -> Path:
    work = tmp_path / "CREST"
    work.mkdir()
    (work / "crest_best.xyz").write_text(BEST, encoding="utf-8")
    (work / "CREST.out").write_text(crest_out, encoding="utf-8")
    (tmp_path / "start.txt").write_text(BEST, encoding="utf-8")
    return work


@pytest.mark.parametrize("verdict", [True, False])
def test_crest_result_unfinished_asks_the_one_reader(tmp_path, monkeypatch, verdict):
    work = _crest_folder(tmp_path, "whatever\n")
    asked = []

    def fake(path):
        asked.append(Path(path))
        return verdict

    monkeypatch.setattr(xtb_crest, "crest_terminated_normally", fake)
    assert xtb_crest.crest_result_unfinished(str(tmp_path / "start.txt")) is (not verdict)
    assert asked == [work / "CREST.out"]


@pytest.mark.parametrize("verdict, runs", [(True, []), (False, ["crest"])])
def test_the_recalc_skip_asks_the_one_reader(tmp_path, monkeypatch, verdict, runs):
    work = _crest_folder(tmp_path, "whatever\n")
    calls = []

    def fake_run_tool(name, args, **kwargs):
        calls.append(name)
        kwargs["stdout"].write("CREST run\n" + MARKER)
        (work / "crest_best.xyz").write_text(OTHER_BEST, encoding="utf-8")

    monkeypatch.setattr(xtb_crest, "crest_terminated_normally", lambda path: verdict)
    monkeypatch.setattr(xtb_crest, "run_tool", fake_run_tool)
    monkeypatch.setattr(xtb_crest, "find_tool_executable", lambda name: "crest")
    monkeypatch.setattr(xtb_crest, "_stereo_gated_result",
                        lambda config, work, ensemble, best, input_path, label: best)
    monkeypatch.delenv("DELFIN_CENSO", raising=False)
    monkeypatch.setenv("DELFIN_RECALC", "1")
    monkeypatch.chdir(tmp_path)
    xtb_crest.run_crest_workflow(1, "water", 0, 1, input_file="start.txt")
    assert calls == runs


# ---------------------------------------------------------------------------
# The tadf_xtb CREST stage: the guard of the pipeline CREST stage
# ---------------------------------------------------------------------------

class _Crest:
    """Stands in for the crest executable; records each start."""

    def __init__(self, tail: str = "CREST run\n" + MARKER, best: str = BEST):
        self.calls = 0
        self.tail = tail
        self.best = best

    def __call__(self, name, args, *, cwd=None, stdout=None, **_kwargs):
        assert name == "crest"
        self.calls += 1
        (Path(cwd) / "crest_best.xyz").write_text(self.best, encoding="utf-8")
        (Path(cwd) / "crest_conformers.xyz").write_text(self.best * 2, encoding="utf-8")
        stdout.write(self.tail)


def _tadf_crest(tmp_path: Path, monkeypatch, crest: _Crest, recalc: str):
    monkeypatch.setattr(tadf_xtb, "run_tool", crest)
    monkeypatch.setenv("DELFIN_RECALC", recalc)
    monkeypatch.delenv("DELFIN_SMART_RECALC", raising=False)
    source = tmp_path / "input.xyz"
    if not source.exists():
        source.write_text(BEST, encoding="utf-8")
    return tadf_xtb._run_crest(source, tmp_path / "run", charge=0, multiplicity=1, cores=1)


def _a_finished_stage_then_a_killed_rerun(tmp_path, monkeypatch):
    """A finished stage (stamped, structure handed on), then a run without
    recalc that was killed during CREST: the stage folder holds that run's
    intermediate crest_best.xyz and a CREST.out without the end line."""
    _tadf_crest(tmp_path, monkeypatch, _Crest(), recalc="0")
    stage = tmp_path / "run" / "crest"
    (stage / "crest_best.xyz").write_text(OTHER_BEST, encoding="utf-8")
    (stage / "CREST.out").write_text(KILLED, encoding="utf-8")
    return stage


def test_tadf_recalc_keeps_the_handed_on_structure_of_a_killed_rerun(tmp_path, monkeypatch, caplog):
    stage = _a_finished_stage_then_a_killed_rerun(tmp_path, monkeypatch)
    crest = _Crest(best=OTHER_BEST)
    with caplog.at_level(logging.WARNING):
        out, final = _tadf_crest(tmp_path, monkeypatch, crest, recalc="1")
    assert crest.calls == 0
    assert final == tmp_path / "run" / "crest_best.xyz"
    assert final.read_text(encoding="utf-8") == BEST
    assert (stage / "CREST.out").read_text(encoding="utf-8") == KILLED
    assert "no normal end" in caplog.text


def test_tadf_recalc_runs_crest_again_when_the_structure_was_changed(tmp_path, monkeypatch):
    """The handed-on structure differs from the one the stage recorded: it is
    not the structure of the finished stage, so nothing is kept."""
    stage = _a_finished_stage_then_a_killed_rerun(tmp_path, monkeypatch)
    (tmp_path / "run" / "crest_best.xyz").write_text(OTHER_BEST, encoding="utf-8")
    crest = _Crest()
    _tadf_crest(tmp_path, monkeypatch, crest, recalc="1")
    assert crest.calls == 1
    assert (stage / "crest_best_aborted_1.xyz").read_text(encoding="utf-8") == OTHER_BEST
    assert (stage / "CREST_aborted_1.out").read_text(encoding="utf-8") == KILLED
    assert (stage / "crest_conformers_aborted_1.xyz").exists()


def test_tadf_recalc_runs_crest_again_when_the_structure_is_missing(tmp_path, monkeypatch):
    stage = _a_finished_stage_then_a_killed_rerun(tmp_path, monkeypatch)
    (tmp_path / "run" / "crest_best.xyz").unlink()
    crest = _Crest()
    _, final = _tadf_crest(tmp_path, monkeypatch, crest, recalc="1")
    assert crest.calls == 1
    assert final.read_text(encoding="utf-8") == BEST
    assert (stage / "CREST_aborted_1.out").read_text(encoding="utf-8") == KILLED


def test_tadf_recalc_with_an_old_stamp_runs_crest_again(tmp_path, monkeypatch):
    """A stamp written before the structure was recorded carries no digest:
    it cannot say which structure the later stages used."""
    stage = _a_finished_stage_then_a_killed_rerun(tmp_path, monkeypatch)
    stamp = stage / ("CREST.out" + tadf_xtb._STAGE_STAMP_SUFFIX)
    record = json.loads(stamp.read_text(encoding="utf-8"))
    record.pop("structure")
    stamp.write_text(json.dumps(record), encoding="utf-8")
    crest = _Crest()
    _tadf_crest(tmp_path, monkeypatch, crest, recalc="1")
    assert crest.calls == 1


def test_tadf_recalc_with_an_old_stamp_and_no_structure_runs_crest_again(tmp_path, monkeypatch):
    stage = _a_finished_stage_then_a_killed_rerun(tmp_path, monkeypatch)
    stamp = stage / ("CREST.out" + tadf_xtb._STAGE_STAMP_SUFFIX)
    record = json.loads(stamp.read_text(encoding="utf-8"))
    record.pop("structure")
    stamp.write_text(json.dumps(record), encoding="utf-8")
    (tmp_path / "run" / "crest_best.xyz").unlink()
    crest = _Crest()
    _tadf_crest(tmp_path, monkeypatch, crest, recalc="1")
    assert crest.calls == 1


def test_tadf_recalc_runs_crest_again_when_its_input_changed(tmp_path, monkeypatch):
    """Another request (a changed input geometry) is not the recorded stage:
    its handed-on structure is not kept."""
    _a_finished_stage_then_a_killed_rerun(tmp_path, monkeypatch)
    (tmp_path / "input.xyz").write_text(OTHER_BEST, encoding="utf-8")
    crest = _Crest()
    _tadf_crest(tmp_path, monkeypatch, crest, recalc="1")
    assert crest.calls == 1


def test_tadf_without_recalc_runs_crest_and_sets_the_unfinished_run_aside(tmp_path, monkeypatch):
    stage = _a_finished_stage_then_a_killed_rerun(tmp_path, monkeypatch)
    crest = _Crest()
    _tadf_crest(tmp_path, monkeypatch, crest, recalc="0")
    assert crest.calls == 1
    assert (stage / "crest_best_aborted_1.xyz").read_text(encoding="utf-8") == OTHER_BEST
    assert (stage / "crest_best.xyz").read_text(encoding="utf-8") == BEST


def test_tadf_sets_nothing_aside_after_a_normal_end(tmp_path, monkeypatch):
    _tadf_crest(tmp_path, monkeypatch, _Crest(), recalc="0")
    crest = _Crest()
    _tadf_crest(tmp_path, monkeypatch, crest, recalc="0")
    assert crest.calls == 1
    assert not list((tmp_path / "run" / "crest").glob("*_aborted_*"))


def test_tadf_recalc_keeps_a_normally_ended_stage(tmp_path, monkeypatch):
    _tadf_crest(tmp_path, monkeypatch, _Crest(), recalc="0")
    crest = _Crest(best=OTHER_BEST)
    _, final = _tadf_crest(tmp_path, monkeypatch, crest, recalc="1")
    assert crest.calls == 0
    assert final.read_text(encoding="utf-8") == BEST


def test_the_stamp_records_the_handed_on_structure(tmp_path, monkeypatch):
    _tadf_crest(tmp_path, monkeypatch, _Crest(), recalc="0")
    stamp = tmp_path / "run" / "crest" / ("CREST.out" + tadf_xtb._STAGE_STAMP_SUFFIX)
    record = json.loads(stamp.read_text(encoding="utf-8"))
    assert record["structure"] == hashlib.sha256(BEST.encode("utf-8")).hexdigest()
