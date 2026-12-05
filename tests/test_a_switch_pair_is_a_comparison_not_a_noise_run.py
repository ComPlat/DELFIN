"""A switch pair runs one commit on purpose and is still a comparison.

#1003 (the paired sign test with a noise baseline) and #1021 (bench ab
--switch, a same-commit pair whose axis is an environment switch) met in one
bundle: the same-commit rule of the first would have made every switch pair
a noise measurement that can never decide, and the gate would have refused it.
"""
from __future__ import annotations

from delfin.agent import bench_ab as AB


def _report(switch):
    tasks = [AB.TaskAB(task_id=f"t{i}", base=AB.SideResult(passes=[True] * 3),
                       head=AB.SideResult(passes=[False] * 3)) for i in range(8)]
    return AB.ABReport(base=AB.Side(name="base", ref="HEAD", commit="c" * 40),
                       head=AB.Side(name="head", ref="HEAD", commit="c" * 40),
                       tasks=tasks, repeat=3, model="m1", switch=switch,
                       noise={"flip_rate": 0.1, "n_tasks": 8, "drift_p": 1.0})


def test_a_switch_pair_on_one_commit_is_decided():
    decision = _report({"DELFIN_AUTO_VERIFY": "1"}).decision
    assert decision["verdict"] == AB.DECISION_WORSE, decision


def test_a_plain_same_commit_pair_still_decides_nothing():
    decision = _report({}).decision
    assert decision["verdict"] == AB.DECISION_NOT_SHOWN
    assert "SAME COMMIT" in decision["reason"]


def test_the_gate_does_not_refuse_a_switch_pair_for_its_one_commit(tmp_path):
    import subprocess
    subprocess.run(["git", "init", "-q", str(tmp_path)], check=True)
    subprocess.run(["git", "-C", str(tmp_path), "-c", "user.name=t", "-c",
                    "user.email=t@t", "commit", "-q", "--allow-empty", "-m", "x"],
                   check=True)
    opts = {"base": "HEAD", "head": "HEAD", "repeat": 3,
            "noise_from": "noise.json", "switch": {"DELFIN_AUTO_VERIFY": "1"}}
    assert AB.gate_refusal(opts, repo=tmp_path) == ""
    assert "different commits" in AB.gate_refusal({**opts, "switch": {}},
                                                  repo=tmp_path)
