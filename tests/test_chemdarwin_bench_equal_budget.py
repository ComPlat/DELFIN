"""The benchmark really compares at equal budget, and only the product can say so.

The defect this file pins down was measured, not imagined.  ``Problem`` promised
that "one ``evaluate`` call is the unit of budget", so a strategy "cannot buy
more search by evaluating more candidates inside its own steps".  That promise
was FALSE: the driver counted its own loop iterations, and the GA's internal
sorting called ``problem.evaluate`` ~3000 times during an arm credited with 200
evaluations (measured with a counting wrapper: 3185 calls for a declared budget
of 200, against 200 for the random baseline).  The published comparison was
therefore not equal-budget at all.

These tests drive ``delfin.agent.cli.main(["chemdarwin", ...])`` -- the entry
point a person types -- so what is measured is the product's behaviour, not a
helper's.  The counting problem is injected through the seam's own API
(``run_arm``), because the CLI's built-in problem is arithmetic and the point
is the DRIVER's budget accounting, which is identical for any problem.
"""

from __future__ import annotations

import io
import json
from contextlib import redirect_stderr, redirect_stdout

from delfin.agent import cli
from delfin.agent.chemdarwin import benchmark


def _run(argv: list[str]) -> tuple[int, str, str]:
    out, err = io.StringIO(), io.StringIO()
    with redirect_stdout(out), redirect_stderr(err):
        code = cli.main(argv)
    return code, out.getvalue(), err.getvalue()


class CountingProblem:
    """OneMax with a counter: the real number of ``evaluate`` calls is visible."""

    name = "counting_onemax"

    def __init__(self, length: int = 20) -> None:
        self._inner = benchmark.Onemax(length=length)
        self.calls = 0

    def initial(self, rng):
        return self._inner.initial(rng)

    def evaluate(self, candidate) -> float:
        self.calls += 1
        return self._inner.evaluate(candidate)


def test_a_strategy_that_evaluates_internally_pays_from_the_same_budget():
    """The GA may not spend 16x the budget the random arm is held to.

    This is the assertion the pre-fix code failed: the GA called ``evaluate``
    thousands of times for a declared budget of 200.
    """
    budget = 200
    counts = {}
    for strategy in (benchmark.RandomMutationStrategy(), benchmark.GaStrategy()):
        problem = CountingProblem(length=20)
        record = benchmark.run_arm(problem, strategy, budget=budget, seed=1)
        counts[strategy.name] = (problem.calls, record.budget)

    for arm, (calls, recorded) in counts.items():
        assert calls <= budget, (
            f"{arm} really evaluated {calls} candidates for a budget of {budget}"
        )
        assert recorded <= budget, (
            f"{arm} recorded {recorded} evaluations against a budget of {budget}"
        )


def test_the_recorded_budget_is_what_was_actually_measured():
    """The row's ``budget`` number is the meter's count, not the loop's.

    A reader checks equal budget by comparing these numbers, so a number that
    understated the real spend is the specific failure being guarded against.
    """
    problem = CountingProblem(length=20)
    record = benchmark.run_arm(
        problem, benchmark.GaStrategy(), budget=200, seed=1)
    assert record.budget == problem.calls, (
        f"record says {record.budget} evaluations, the problem saw "
        f"{problem.calls}"
    )


def test_both_arms_spend_the_same_budget_end_to_end_through_the_cli():
    """Equal budget as a person sees it: every printed row carries the budget.

    The CLI is the product path; the numbers asserted are read out of the JSON
    report, which is the form another team's harness consumes.
    """
    code, stdout, stderr = _run(["chemdarwin", "bench", "--json",
                                 "--budget", "50",
                                 "--seed", "1", "--seed", "2"])
    assert code == 0, f"exit {code}; stderr={stderr}"
    report = json.loads(stdout)
    rows = report["records"]
    assert len(rows) == 4, rows
    assert {row["budget"] for row in rows} == {50}, (
        f"arms did not all spend 50 evaluations: "
        f"{[(r['strategy'], r['budget']) for r in rows]}"
    )
    assert {row["over_budget_calls"] for row in rows} == {0}, (
        "a shipped arm tried to evaluate past its budget: "
        f"{[(r['strategy'], r['over_budget_calls']) for r in rows]}"
    )


def test_an_arm_that_tries_to_overspend_is_stopped_and_reported():
    """A hostile/buggy strategy cannot buy extra search; the refusal is recorded.

    Without this the meter could be present and still do nothing: the point is
    that the overrun is BOTH prevented and visible in the record.
    """
    class Greedy:
        """Evaluates 100 candidates per proposal, ignoring the budget."""

        name = "greedy"

        def mutate(self, parent, *, rng, problem):
            best = parent
            for _ in range(100):
                cand = tuple(rng.randint(0, 1) for _ in parent)
                problem.evaluate(cand)
            return best

    record = benchmark.run_arm(
        CountingProblem(length=20), Greedy(), budget=30, seed=1)
    assert record.budget <= 30, record.budget
    assert record.over_budget_calls > 0, (
        "the arm evaluated past its budget and the record did not say so"
    )


def test_the_run_terminates_even_when_the_strategy_keeps_proposing_one_candidate():
    """The loop ends with the budget, not with a strategy's cooperation.

    A free cache hit was the first attempt at this meter, and it hung: an arm
    that re-proposed the same candidate never spent its budget, so the driver's
    loop had no reason to end.  This test would have caught that.
    """
    class Stuck:
        name = "stuck"

        def mutate(self, parent, *, rng, problem):
            return parent

    record = benchmark.run_arm(
        CountingProblem(length=5), Stuck(), budget=25, seed=1)
    assert record.budget == 25, record.budget


def test_the_ga_still_beats_or_matches_nothing_worse_than_the_baseline_reports():
    """Whatever the arms find, the record states a metric and not a bare claim.

    This is deliberately NOT "GA wins": the recorded run is what decides that.
    It asserts only that both arms produce a number a reader can compare, which
    is what makes the file's absence of a superiority claim honest.
    """
    report = benchmark.run_benchmark(budget=60, seeds=(1, 2, 3))
    for arm in ("random_mutation", "ga"):
        assert report.best_of_run_mean(arm) is not None, arm
        assert len(report.rows_for(arm)) == 3, arm
