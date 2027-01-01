"""--recalc skips CREST only when CREST finished the run.

CREST.out is opened before CREST starts and crest_best.xyz is written while the
search still runs, so a job killed in the middle of CREST leaves both files
behind.  The recalc skip used to test only that the two files exist and so
took the intermediate best structure of a killed run as the result.  It now
also needs CREST's normal-termination line at the end of CREST.out.

The CREST.out tails below are copied from real CREST 3.0.2 outputs: one that
ended by itself, and one killed at a wall limit after a sub-step had printed
its own timing block (that block is no end of the run).
"""
from pathlib import Path

import pytest

from delfin import xtb_crest

NORMAL_TAIL = """\
 Geometry optimization      ...      218 min, 23.611 sec ( 81.263%)
 Molecular dynamics (MD)    ...        5 min,  6.516 sec (  1.901%)
 Genetic crossing (GC)      ...        7 min, 52.551 sec (  2.931%)
 I/O and setup              ...        0 min,  4.856 sec (  0.030%)
 ------------------------------------------------------------------
 * wall-time:     0 d,  4 h, 28 min, 44.962 sec
 *  cpu-time:     1 d, 10 h, 21 min, 51.821 sec
 * ratio c/w:     7.672 speedup
 ------------------------------------------------------------------
 * Total number of energy+grad calls: 834789

 CREST terminated normally.
"""

KILLED_TAIL = """\
 * wall-time:     1 d,  6 h, 31 min, 13.572 sec
 *  cpu-time:     9 d, 23 h,  8 min, 35.981 sec
 * ratio c/w:     7.836 speedup
> Corresponding to approximately 8.150 sec per processed structure

CREGEN> running RMSDs ... done.
CREGEN> E lowest :  -168.12926
 6052 structures remain within     6.00 kcal/mol window
"""

BEST = "3\n  -12.345670\nC 0.0 0.0 0.0\nH 1.09 0.0 0.0\nH -0.55 0.95 0.0\n"
START = "C 0.0 0.0 0.0\nH 1.09 0.0 0.0\nH -0.55 0.95 0.0\n"


def _stage(tmp_path, monkeypatch, crest_out_text, recalc="1"):
    """A job folder after an earlier CREST stage: start.txt, CREST/ with
    crest_best.xyz and CREST.out.  Returns the list the stubbed CREST call
    appends to (one entry per CREST start)."""
    work = tmp_path / "CREST"
    work.mkdir()
    (work / "crest_best.xyz").write_text(BEST, encoding="utf-8")
    if crest_out_text is not None:
        (work / "CREST.out").write_text(crest_out_text, encoding="utf-8")
    start = tmp_path / "start.txt"
    start.write_text(START, encoding="utf-8")
    calls = []

    def fake_run_tool(name, args, **kwargs):
        calls.append(name)
        kwargs["stdout"].write("CREST run\n" + NORMAL_TAIL)
        (work / "crest_best.xyz").write_text(BEST, encoding="utf-8")

    monkeypatch.setattr(xtb_crest, "run_tool", fake_run_tool)
    monkeypatch.setattr(xtb_crest, "find_tool_executable", lambda name: "crest")
    monkeypatch.setattr(xtb_crest, "_stereo_gated_result",
                        lambda config, work, ensemble, best, input_path, label: best)
    monkeypatch.delenv("DELFIN_CENSO", raising=False)
    monkeypatch.setenv("DELFIN_RECALC", recalc)
    monkeypatch.chdir(tmp_path)
    xtb_crest.run_crest_workflow(1, "water", 0, 1, input_file=str(start))
    return calls


def test_a_killed_crest_run_is_run_again_under_recalc(tmp_path, monkeypatch):
    calls = _stage(tmp_path, monkeypatch, "CREST run\n" + KILLED_TAIL)
    assert calls == ["crest"]
    assert xtb_crest.crest_terminated_normally(tmp_path / "CREST" / "CREST.out")


def test_a_crest_run_that_ended_normally_stays_skipped(tmp_path, monkeypatch):
    calls = _stage(tmp_path, monkeypatch, "CREST run\n" + NORMAL_TAIL)
    assert calls == []


def test_an_empty_crest_out_is_no_finished_run(tmp_path, monkeypatch):
    # CREST.out is created empty before CREST writes a line
    assert _stage(tmp_path, monkeypatch, "") == ["crest"]


def test_without_recalc_crest_always_runs(tmp_path, monkeypatch):
    assert _stage(tmp_path, monkeypatch, "CREST run\n" + NORMAL_TAIL, recalc="0") == ["crest"]


@pytest.mark.parametrize("text, ended", [
    (NORMAL_TAIL, True),
    (KILLED_TAIL, False),
    ("", False),
    # a long search writes megabytes; the line is read at the end
    (("x" * 120 + "\n") * 40000 + NORMAL_TAIL, True),
    # the timing block of a sub-step is no end of the run
    (NORMAL_TAIL.replace(" CREST terminated normally.\n", ""), False),
], ids=["normal-end", "killed", "empty", "long-output", "no-final-line"])
def test_the_normal_end_is_read_from_the_end_of_crest_out(tmp_path, text, ended):
    out = tmp_path / "CREST.out"
    out.write_text(text, encoding="utf-8")
    assert xtb_crest.crest_terminated_normally(out) is ended


def test_a_missing_crest_out_is_no_finished_run(tmp_path):
    assert xtb_crest.crest_terminated_normally(tmp_path / "CREST.out") is False
