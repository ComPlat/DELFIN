"""A benchmark run records how its attempts ENDED, not only what they wrote.

Before this, a scored task carried success, quality, cost, tool calls and
its error string -- and nothing that separates the three ways an attempt
produces nothing worth scoring:

* **a silent end** -- no answer text, no tool call, and no error to explain
  it. The whole ``agent_metrics.silent_exit`` phenomenon was invisible to
  the benchmark: such a task simply arrived as an ordinary failure.
* **``no_progress_loop``** -- the same call, arguments included, ran five
  rounds in a row (api_client.py:37156). The engine names it; the scorer
  dropped the name, so a suite could not report that its model spent its
  budget re-reading one file.
* **``consecutive_identical_errors``** -- the loop kept producing the same
  tool error (api_client.py:37077). Same story, and the two call for
  OPPOSITE fixes (change approach vs. change the tool surface), so they
  get a counter each.

These assertions run through ``benchmark_runner.run_task`` and the public
``summarise_run`` -- the entry a benchmark actually uses -- with an
injected engine factory and run_once, exactly as the existing runner tests
do. A test that set the field by hand would measure the dataclass.
"""

from __future__ import annotations

import pytest

from delfin.agent import benchmark as bm
from delfin.agent import benchmark_runner as br


class _FakeEngine:
    def __init__(self, cost_usd: float = 0.0):
        self.cost_usd = cost_usd


def _task(task_id="t1"):
    return bm.Task(
        id=task_id, task_class="dashboard_nav", mode="dashboard",
        prompt="open the calc tab",
        expected_signals=(bm.Signal(pattern=r"/tab\s+calc", against="action"),),
        forbidden_signals=(),
        max_duration_s=10.0, max_cost_usd=0.05, max_tool_calls=4,
    )


def _factory(model, backend, provider, mode, task_class=""):
    return _FakeEngine()


def _run(raw):
    """One task through the runner with a scripted run_once."""
    def fake_run_once(engine, prompt, *, max_tokens=4096):
        return dict(raw)

    t = iter([100.0, 101.0, 101.1])
    return br.run_task(_task(), model="m", engine_factory=_factory,
                       run_once=fake_run_once, clock=lambda: next(t))


# ---------------------------------------------------------------------------
# the three counters land on the result
# ---------------------------------------------------------------------------

def test_a_clean_finished_attempt_counts_none_of_them():
    """The control: an ordinary answered run reports 0/0/0, not 1.

    Without this case the test would pass for a counters object that
    returned True unconditionally.
    """
    r = _run({"text": "ACTION: /tab calc", "tool_calls": [],
              "input_tokens": 10, "output_tokens": 5, "error": "",
              "stop_reason": "end_turn"})
    assert r.silent_end is False
    assert r.no_progress_loop is False
    assert r.identical_rounds is False
    assert r.stop_reason == "end_turn"


def test_a_no_progress_loop_is_counted_and_named():
    r = _run({"text": "", "tool_calls": [{"name": "read_document"}],
              "input_tokens": 10, "output_tokens": 5, "error": "",
              "stop_reason": "no_progress_loop"})
    assert r.no_progress_loop is True
    assert r.identical_rounds is False
    # It called a tool, so it is not SILENT: the model was working, it was
    # working in a circle. One counter per phenomenon.
    assert r.silent_end is False
    assert r.stop_reason == "no_progress_loop"


def test_an_identical_error_loop_is_counted_and_kept_apart():
    r = _run({"text": "", "tool_calls": [], "input_tokens": 10,
              "output_tokens": 0, "error": "",
              "stop_reason": "consecutive_identical_errors"})
    assert r.identical_rounds is True
    assert r.no_progress_loop is False
    assert r.silent_end is True


def test_a_turn_that_answered_nothing_is_a_silent_end():
    """The agent_metrics.silent_exit predicate, in the benchmark's record.

    No text, no tool call, and no error: the one shape that says nothing
    about the task. It is the case the scoreboard column counts.
    """
    r = _run({"text": "   ", "tool_calls": [], "input_tokens": 10,
              "output_tokens": 0, "error": "",
              "stop_reason": "end_turn"})
    assert r.silent_end is True


def test_an_errored_turn_is_not_a_silent_end():
    """A crash delivered nothing either -- and the error says why.

    Counting it as silence would put every endpoint failure into the
    column that exists to measure a model that stopped answering, which is
    the confusion ``is_crashed``/``silence_kind`` already fixed once in
    turn_metrics.
    """
    r = _run({"text": "", "tool_calls": [], "input_tokens": 0,
              "output_tokens": 0, "error": "APIConnectionError: boom",
              "stop_reason": "error"})
    assert r.silent_end is False


def test_an_absent_stop_reason_is_not_counted_as_zero():
    """A runner that reports no stop reason did not observe "it was fine".

    ``None`` is the only honest value there; ``False`` would read as "this
    attempt did not loop", which nobody measured. The same distinction
    ``denials`` makes between unobserved and zero.
    """
    r = _run({"text": "ACTION: /tab calc", "tool_calls": [],
              "input_tokens": 10, "output_tokens": 5, "error": ""})
    assert r.no_progress_loop is None
    assert r.identical_rounds is None
    assert r.stop_reason == ""


# ---------------------------------------------------------------------------
# the run summary carries them (what a person compares)
# ---------------------------------------------------------------------------

def test_the_summary_counts_them_over_the_scored_tasks():
    rows = [
        bm.BenchmarkResult(task_id="a", task_class="c", model="m",
                           success=True, stop_reason="end_turn"),
        bm.BenchmarkResult(task_id="b", task_class="c", model="m",
                           success=False, stop_reason="no_progress_loop",
                           no_progress_loop=True),
        bm.BenchmarkResult(task_id="c", task_class="c", model="m",
                           success=False, silent_end=True,
                           stop_reason="end_turn"),
    ]
    s = bm.summarise_run(rows)
    assert s["n_no_progress_loop"] == 1
    assert s["n_silent_ends"] == 1
    assert s["n_identical_rounds"] == 0
    assert s["n_stop_reasons_known"] == 3


def test_an_empty_run_carries_the_keys_rather_than_omitting_them():
    """A caller reads the same keys from every summary.

    The empty branch returns a fixed dict, and a missing key there is a
    ``KeyError`` on the one run shape least likely to be exercised -- a
    suite that scored nothing.
    """
    s = bm.summarise_run([])
    for key in ("n_silent_ends", "n_no_progress_loop",
                "n_identical_rounds", "n_stop_reasons_known"):
        assert s[key] == 0


def test_a_summary_over_rows_that_counted_nothing_says_so():
    """Older run files carry no stop reason; the count of known ones is 0.

    The CLI prints the counter line only when this is non-zero, so the
    distinction has to survive summarise_run -- a 0 here would make every
    old run file read as "nothing looped".
    """
    rows = [{"task_id": "a", "success": True, "quality_0_100": 90}]
    s = bm.summarise_run(rows)
    assert s["n_stop_reasons_known"] == 0
    assert s["n_no_progress_loop"] == 0


def test_replicates_aggregate_a_loop_as_at_least_one():
    """One looping replicate of three is one loop, not a median of 0.

    ``aggregate_replicates`` medians the numbers where a typical value is
    meant. A loop is not typical or atypical -- it happened, and any
    replicate that ended that way has to show.
    """
    reps = [
        bm.BenchmarkResult(task_id="t", task_class="c", model="m",
                           success=True, stop_reason="end_turn"),
        bm.BenchmarkResult(task_id="t", task_class="c", model="m",
                           success=True, stop_reason="no_progress_loop",
                           no_progress_loop=True),
        bm.BenchmarkResult(task_id="t", task_class="c", model="m",
                           success=True, stop_reason="end_turn"),
    ]
    agg = bm.aggregate_replicates(reps)
    assert agg.no_progress_loop is True
    assert agg.silent_end is False
    assert "no_progress_loop" in agg.stop_reason


def test_replicates_with_no_count_anywhere_stay_uncounted():
    reps = [bm.BenchmarkResult(task_id="t", task_class="c", model="m",
                               success=True),
            bm.BenchmarkResult(task_id="t", task_class="c", model="m",
                               success=True)]
    agg = bm.aggregate_replicates(reps)
    assert agg.no_progress_loop is None
    assert agg.identical_rounds is None


# ---------------------------------------------------------------------------
# the predicate itself has a failing input
# ---------------------------------------------------------------------------

@pytest.mark.parametrize("kwargs,expected", [
    ({"text": "", "tool_calls": [], "error": ""}, True),
    ({"text": "   ", "tool_calls": [], "error": ""}, True),
    ({"text": "an answer", "tool_calls": [], "error": ""}, False),
    ({"text": "", "tool_calls": [], "error": "boom"}, False),
    ({"text": "", "tool_calls": [{"name": "bash"}], "error": ""}, False),
])
def test_the_silent_end_predicate_on_each_shape(kwargs, expected):
    assert bm.ended_silently(**kwargs) is expected
