"""The benchmark's end-of-attempt counters reach the printed summary.

The counters exist and are correct at their own level: ``run_task`` reads the
stop reason the engine reports, ``score_outcome`` turns it into
``silent_end`` / ``no_progress_loop`` / ``identical_rounds``, and
``summarise_run`` totals them (all pinned by
``test_a_benchmark_run_counts_how_its_attempts_ended.py``). What that chain
did not show is the last step: ``delfin-agent bench run`` prints the pass rate
and, beside it, the three counters -- and a counter that never reaches that
line is a number nobody reads. The salvaged change touched the printer, and
the printer had no test of its own.

Two ways this can silently fail, both invisible from the helper level:

* the print is gated on ``n_stop_reasons_known``, so a key renamed in either
  place stops the line appearing at all;
* the line can print zeros for a run whose attempts reported no stop reason,
  which reads as "nothing looped" instead of "nobody looked" -- the exact
  confusion the counters were added to remove.

So these run ``cli.main(["bench", "run", ...])`` with the suite runner
stubbed to hand back real ``BenchmarkResult`` objects (built by the runner
itself, not by hand) and read what the command printed.

Rejected: asserting on ``summarise_run``'s dict again. That is the salvaged
file's job, and doing it a second time would still leave the printed line
unmeasured.
"""

from __future__ import annotations



from delfin.agent import benchmark as bm
from delfin.agent import benchmark_runner as br
from delfin.agent import cli


class _FakeEngine:
    def __init__(self, cost_usd: float = 0.0):
        self.cost_usd = cost_usd


def _task(task_id="t_loop"):
    return bm.Task(
        id=task_id, task_class="dashboard_nav", mode="dashboard",
        prompt="open the calc tab",
        expected_signals=(bm.Signal(pattern=r"/tab\s+calc", against="action"),),
        forbidden_signals=(),
        max_duration_s=10.0, max_cost_usd=0.05, max_tool_calls=4,
    )


def _factory(model, backend, provider, mode, task_class=""):
    return _FakeEngine()


def _result(raw, *, task_id="t_loop"):
    """One real BenchmarkResult, made the way a run makes it."""
    def fake_run_once(engine, prompt, *, max_tokens=4096):
        return dict(raw)

    t = iter([100.0, 101.0, 101.1])
    return br.run_task(_task(task_id), model="m", engine_factory=_factory,
                       run_once=fake_run_once, clock=lambda: next(t))


def _bench(monkeypatch, capsys, results):
    """`delfin-agent bench run` with the suite stubbed, and no run file.

    Only ``run_suite`` and ``write_run`` are replaced: the argument parsing,
    the summarise call and the printing are the shipped ones, which is the
    part under test.
    """
    monkeypatch.setattr(br, "run_suite", lambda *a, **k: list(results))
    monkeypatch.setattr(bm, "write_run", lambda *a, **k: "stub-run.json")
    rc = cli.main(["bench", "run", "--model", "kit.test", "--provider", "kit",
                   "--task", "science_a_number_carries_its_unit_and_its_factor",
                   "--repeats", "1"])
    out = capsys.readouterr()
    return rc, out.out + out.err


# ---------------------------------------------------------------------------
# the counters reach the person reading the summary
# ---------------------------------------------------------------------------

def test_a_looping_attempt_shows_up_in_the_printed_summary(monkeypatch,
                                                           capsys):
    """A task that looped five rounds must be COUNTED on the page.

    Before the salvaged printer there was no such line at all: the loop
    arrived as one failure inside the pass rate, indistinguishable from a
    task that answered nothing. The input that would make this fail is the
    gate on the print -- rename either key and the line simply stops
    appearing, while every helper-level test stays green.
    """
    looped = _result({"text": "", "stop_reason": "no_progress_loop",
                      "tool_calls": [], "error": ""})
    rc, both = _bench(monkeypatch, capsys, [looped])
    # Measured 0 on base and on the branch: the summary is printed before the
    # exit code is chosen, so a run whose single task failed still exits 0
    # here. Asserting it keeps a crash (a traceback, a nonzero exit) from
    # passing as a missing line.
    assert rc == 0, both[-600:]
    assert "no-progress loops 1" in both, both[-800:]
    assert "silent ends" in both
    assert "stop reason known on 1/1" in both, both[-800:]


def test_a_silent_end_shows_as_one_and_not_as_a_loop(monkeypatch, capsys):
    """The three columns stay separate on the page.

    A silent end and a loop need opposite fixes, so a summary that folded
    them into one number would send the reader the wrong way. Same entry
    point, different attempt.
    """
    silent = _result({"text": "", "tool_calls": [], "error": ""})
    rc, both = _bench(monkeypatch, capsys, [silent])
    assert "silent ends 1" in both, both[-800:]
    assert "no-progress loops 0" in both, both[-800:]
    assert "identical-error loops 0" in both, both[-800:]


def test_an_attempt_that_reported_nothing_says_nothing_instead_of_zero(
        monkeypatch, capsys):
    """The control, and the guard against the reassuring zero.

    An attempt whose record carries no stop reason was not measured, so the
    line must be ABSENT rather than print "no-progress loops 0" -- zero would
    tell a reader that no task looped, from a run that never said. This case
    passes on the base and on the branch: the base prints no line because it
    has no counters at all, the branch because the gate refuses to guess.
    """
    plain = _result({"text": "/tab calc", "tool_calls": [], "error": ""})
    rc, both = _bench(monkeypatch, capsys, [plain])
    assert "no-progress loops" not in both, both[-800:]
    assert "passed" in both                      # the ordinary summary is intact
