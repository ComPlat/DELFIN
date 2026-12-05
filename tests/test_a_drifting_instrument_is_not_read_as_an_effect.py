"""A noise baseline that drifts one way withholds the verdict.

Second review of #1003 (2026-12-05): the sides run one after the other, so
an instrument that drifts during a run moves the head side one way on
unchanged code; measured at N=100, a -0.05 head-side drift was called
"worse" 36% of the time and -0.10 85%, while the flip rate barely moved.
The baseline now records the direction of its churn, and a one-sided
baseline -- or one that does not record it -- withholds the verdict.
"""
from __future__ import annotations

from delfin.agent import bench_ab as AB


def _task(i, base, head):
    return AB.TaskAB(task_id=f"t{i}", base=AB.SideResult(passes=base),
                     head=AB.SideResult(passes=head))


def _report(tasks, noise):
    return AB.ABReport(base=AB.Side(name="base", ref="a", commit="a" * 40),
                       head=AB.Side(name="head", ref="b", commit="b" * 40),
                       tasks=tasks, repeat=3, model="m1", noise=noise)


def _collapse(n=8):
    return [_task(i, [True] * 3, [False] * 3) for i in range(n)]


def test_a_same_commit_run_that_moved_one_way_records_its_drift():
    drifting = [_task(i, [True] * 3, [True, True, False]) for i in range(8)]
    steady = ([_task(i, [True] * 3, [True, True, False]) for i in range(4)]
              + [_task(i + 4, [True, True, False], [True] * 3) for i in range(4)])
    d = AB.measure_flip_rate(drifting)
    assert (d["n_drift_up"], d["n_drift_down"]) == (0, 8)
    assert d["drift_p"] < AB.DECISION_ALPHA
    assert AB.measure_flip_rate(steady)["drift_p"] == 1.0


def test_a_drifting_baseline_withholds_the_verdict():
    """Red before: the collapse below was called WORSE on a drifting baseline."""
    noise = AB.measure_flip_rate(
        [_task(i, [True] * 3, [True, True, False]) for i in range(8)])
    decision = _report(_collapse(), noise).decision
    assert decision["verdict"] == AB.DECISION_NOT_SHOWN, decision
    assert "drifts" in decision["reason"]


def test_a_baseline_without_its_direction_is_re_measured_first():
    """Fail closed: a baseline that predates the field cannot show steadiness."""
    decision = _report(_collapse(), {"flip_rate": 0.1, "n_tasks": 8}).decision
    assert decision["verdict"] == AB.DECISION_NOT_SHOWN, decision
    assert "re-measure" in decision["reason"]


def test_a_steady_baseline_still_lets_the_test_decide():
    """The control: the guard does not withhold every verdict."""
    noise = {"flip_rate": 0.1, "n_tasks": 8, "drift_p": 1.0}
    assert _report(_collapse(), noise).decision["verdict"] == AB.DECISION_WORSE
