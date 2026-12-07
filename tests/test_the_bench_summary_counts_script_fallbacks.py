"""The bench summary counts script-fallback use, and the count is honest.

RED ON THE BASE, for the reason named: ``summarise_run`` on origin/main
returns no ``n_script_fallbacks`` key at all — the metric does not exist
there (arm a2's report claimed it had landed; ``git grep`` on the branch
tip finds nothing, and this test is the proof it did not). It passes on
this branch, which adds the one key in the one place that rolls a run up.

WHAT THE COUNT MEANS, and what it must never be: not a quality verdict
and not a signal match against the answer text. It counts the scored
tasks whose trajectory carried a tool call that wrote a script file —
the office failure measured in the O1 sessions: the tool path broke and
the attempt fell back to "a correct script the shell could not run".
A run that answered in chat counts nothing here; a run that reached the
file it was asked for counts nothing here either.

"NOBODY COUNTED" IS NOT "NOTHING HAPPENED": a row the runner wrote
itself carries no ``script_fallback_calls``, because the runner does not
build that key -- so a summary over real rows must answer None, never 0.
"""
from __future__ import annotations

import pytest

from delfin.agent import benchmark as bm


def _row_with_fallback(task_id: str, *, calls: list[dict]) -> dict:
    """A scored row whose trajectory carried the named tool calls."""
    row = {
        "task_id": task_id, "model": "m", "profile_name": "",
        "mode": "solo", "ts": 0.0,
        "success": True, "quality_0_100": 80,
        "components": {}, "duration_s": 1.0, "cost_usd": 0.01,
        "input_tokens": 0, "output_tokens": 0, "tool_calls": 0,
        "matched_signals": [], "violated_signals": [],
        "missing_signals": [], "budget_violations": [], "error": "",
        "script_fallback_calls": calls,
    }
    return row


def test_summary_names_the_script_fallback_key():
    """RED on base: the key does not exist in that summary at all."""
    rows = [
        _row_with_fallback("a", calls=[]),
    ]
    s = bm.summarise_run(rows)
    assert "n_script_fallbacks" in s, (
        "the summary does not count script fallbacks — the metric is "
        "missing, and a run that fell back to a script reports clean")


def test_summary_counts_one_per_task_that_fell_back():
    """Two tasks fell back, one answered in chat: the count is 2."""
    rows = [
        _row_with_fallback("a", calls=[{"name": "write_file"}]),
        _row_with_fallback("b", calls=[]),
        _row_with_fallback("c", calls=[{"name": "write_file"},
                                       {"name": "read_document"}]),
    ]
    s = bm.summarise_run(rows)
    assert s["n_script_fallbacks"] == 2


def test_summary_excludes_unmeasured_tasks_from_the_count():
    """An unmeasured task never got the chance to fall back: excluded,
    the same stance the pass rate takes (scored = not unmeasured)."""
    fallback_row = _row_with_fallback("a", calls=[{"name": "write_file"}])
    fallback_row["unmeasured"] = True
    s = bm.summarise_run([fallback_row,
                          _row_with_fallback("b", calls=[])])
    assert s["n_script_fallbacks"] == 0


def test_empty_run_reports_zero_not_none():
    """A run that scored nothing has nothing that fell back — the same
    sentence as n_silent_ends = 0 in the empty case."""
    s = bm.summarise_run([])
    assert s["n_script_fallbacks"] == 0


def test_a_row_the_runner_wrote_reports_not_counted_not_zero():
    """The defect this guards: a REAL row answers None, not 0.

    ``score_outcome`` is the runner's own scoring path and builds a
    ``BenchmarkResult``; ``summarise_run`` reads its declared fields. That
    row carries no ``script_fallback_calls``, so before this the counter
    summed an always-empty list and reported 0 -- the same sentence as
    "nothing fell back", in the summary a baseline is compared against.
    Reported on origin/main as 0; must be None here.
    """
    task = bm.Task(id="p", task_class="office", mode="office", prompt="p")
    row = bm.score_outcome(task, bm.Trajectory(text="ok")).__dict__
    assert "script_fallback_calls" not in row, (
        "the runner now builds the key -- this test's premise is stale, "
        "and the counter can be measured instead of declared")
    s = bm.summarise_run([row])
    assert s["n_script_fallbacks"] is None, (
        "a row that never recorded its fallbacks reported 0 fell back; "
        "'nobody counted' is not 'nothing happened'")

