"""A loop the engine named survives the run to the benchmark's counters.

The counters exist (``BenchmarkResult.no_progress_loop`` /
``identical_rounds``) and ``score_outcome`` derives them from
``Trajectory.stop_reason``. What this file measures is the route between
those two: the stop reason ``_run_once`` hands back is
``turn_outcome.classify``'s ANSWER, and that mapping folds
``no_progress_loop`` and ``consecutive_identical_errors`` into the single
word ``error`` (turn_outcome.py, ``_ENGINE_STOP``). Fed from there the two
counters could never rise on a real run -- only a test double writing the
field by hand could make them.

So every case here goes through ``cli.main(["bench", "run", ...])``:

* the suite runner is the shipped one (``benchmark_runner.run_suite``),
  reached through ``cmd_bench`` -- only its engine factory is replaced, so
  the real ``_run_once`` runs the turn and the real ``score_outcome``
  scores it;
* the engine is a scripted double that reports the stop reason the engine
  really reports on ``last_turn_stop_reason`` (engine.py sets it from the
  final ``message_delta`` event), which is the same channel the product
  uses;
* the assertion is the PRINTED summary, because a counter that reaches no
  page is a number nobody reads.

RED on origin/main: the module has no counter line at all.
RED on the salvaged bundle before this fix: the line exists and prints
``no-progress loops 0`` after an attempt that ended in one.
"""

from __future__ import annotations

import pytest

from delfin.agent import benchmark as bm
from delfin.agent import benchmark_runner as br
from delfin.agent import cli


class _LoopingEngine:
    """A real turn's engine surface, with the stop reason the engine sets.

    ``stream_response`` takes exactly the callbacks ``_run_once`` probes
    for, so the shipped function drives this engine unmodified; the turn
    makes one tool call and ends (the loop the engine already detected is
    reported as the turn's stop reason, which is where the engine puts it).
    """

    def __init__(self, stop_reason: str):
        self._stop_reason = stop_reason
        self.cost_usd = 0.0
        self.token_usage = {"input": 0, "output": 0}
        self.last_turn_stop_reason = stop_reason

    def stream_response(self, *, user_message, on_token, on_tool_use,
                        max_tokens=0, on_notice=None, on_wait=None,
                        on_tool_result=None, on_permission_denied=None):
        on_tool_use("read_document", '{"path": "the_same_file.pdf"}')
        self.token_usage = {"input": 100, "output": 10}
        # The engine writes this from the final message_delta event; the
        # ordered engine reads it here, after the turn's rounds are done.
        self.last_turn_stop_reason = self._stop_reason
        return ""


def _task():
    return bm.Task(
        id="t_looped", task_class="dashboard_nav", mode="dashboard",
        prompt="open the calc tab",
        expected_signals=(bm.Signal(pattern=r"/tab\s+calc", against="action"),),
        forbidden_signals=(),
        max_duration_s=10.0, max_cost_usd=0.05, max_tool_calls=4,
    )


@pytest.fixture
def _benched(monkeypatch, capsys, tmp_path):
    """``cli.main(["bench", "run", ...])`` on one task, with one engine."""
    # The task set is the one task this file builds: the shipped
    # ``cmd_bench`` loads tasks through this call, so the real parsing,
    # runner, scoring, summarising and printing all still run.
    monkeypatch.setattr(bm, "load_tasks", lambda *a, **k: [_task()])
    written: list = []
    monkeypatch.setattr(
        bm, "write_run",
        lambda results, *a, **k: written.append(list(results)) or "stub-run.json")
    # A person's own DELFIN_STATE must not be read or written by a test.
    monkeypatch.setenv("DELFIN_STATE", str(tmp_path / "state"))
    (tmp_path / "state").mkdir()

    def _bench(stop_reason: str, *, with_record: bool = False):
        from delfin.agent import benchmark_runner as _br
        written.clear()
        monkeypatch.setattr(
            _br, "_default_engine_factory",
            lambda model, backend, provider, mode, task_class="":
                _LoopingEngine(stop_reason))
        rc = cli.main(["bench", "run", "--model", "kit.test",
                       "--provider", "kit", "--task", "t_looped",
                       "--repeats", "1"])
        out = capsys.readouterr()
        both = out.out + out.err
        assert rc == 0, both[-800:]
        return (both, written) if with_record else both

    return _bench


def test_a_no_progress_loop_reaches_the_printed_summary(_benched):
    """An attempt that ended in ``no_progress_loop`` is COUNTED as one.

    The input that makes this fail is the real product's own classification:
    with the counter reading ``trajectory.stop_reason`` (classify's answer)
    the attempt arrives as ``error`` and the page says ``no-progress loops
    0``, which is what the salvaged bundle printed.
    """
    both = _benched("no_progress_loop")
    assert "no-progress loops 1" in both, both[-1200:]
    assert "identical-error loops 0" in both, both[-1200:]
    assert "stop reason known on 1/1" in both, both[-1200:]


def test_an_identical_error_loop_is_counted_separately(_benched):
    """The other folded reason rises in its own column, not the first one.

    The two stops need opposite fixes, so one counter for both would send a
    reader the wrong way. With classify's answer in place both read 0 here.
    """
    both = _benched("consecutive_identical_errors")
    assert "identical-error loops 1" in both, both[-1200:]
    assert "no-progress loops 0" in both, both[-1200:]


def test_a_turn_that_ended_by_itself_counts_neither(_benched):
    """The control: an ordinary end reports 0 in both, through the same path.

    Without this case the two above would pass for a predicate that returned
    True unconditionally.
    """
    both = _benched("end_turn")
    assert "no-progress loops 0" in both, both[-1200:]
    assert "identical-error loops 0" in both, both[-1200:]
    assert "stop reason known on 1/1" in both, both[-1200:]


def test_the_run_record_keeps_the_raw_reason_beside_the_counters(_benched):
    """The record carries the reason verbatim, so a count can be checked.

    A counter with no reason beside it cannot be audited: the summary line
    says "1" and nothing says which engine reason produced it. The record
    is what a later comparison reads, so the assertion is on what
    ``write_run`` was handed -- through the shipped ``cmd_bench``.
    """
    both, written = _benched("no_progress_loop", with_record=True)
    assert "no-progress loops 1" in both, both[-1200:]
    assert written, "no run record reached write_run"
    reasons = {r.stop_reason for r in written[0]}
    assert "no_progress_loop" in reasons, reasons
