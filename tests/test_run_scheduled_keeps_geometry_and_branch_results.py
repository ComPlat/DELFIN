"""Pipeline.run_scheduled: the initial geometry reaches the first step, and
every branch step's result is collected under its own id.

The scheduler is replaced by a manager that runs the jobs in submission order
(which respects their dependencies) and run_step by a fake; nothing external
is started.
"""

from __future__ import annotations

from pathlib import Path

import pytest

from delfin.tools import _runner
from delfin.tools._types import StepResult, StepStatus
from delfin.tools.pipeline import Pipeline
from delfin.workflows.engine import classic
from delfin.workflows.scheduling import manager as sched_manager


class _SequentialManager:
    def __init__(self, config, label=""):
        self.jobs = []

    def add_job(self, job):
        self.jobs.append(job)

    def execute(self):
        for job in self.jobs:
            job.work(1)


class _ReadyGlobal:
    def is_initialized(self):
        return True


@pytest.fixture
def calls(monkeypatch, tmp_path):
    seen = []

    def fake_run_step(step_name, *, geometry=None, cores=1, work_dir=None, **kw):
        seen.append((step_name, geometry))
        out = None
        if kw.get("emits"):
            out = tmp_path / f"{kw['emits']}.xyz"
        return StepResult(step_name=step_name, status=StepStatus.SUCCESS, geometry=out, work_dir=work_dir)

    monkeypatch.setattr(_runner, "run_step", fake_run_step)
    monkeypatch.setattr(classic, "_WorkflowManager", _SequentialManager)
    monkeypatch.setattr(sched_manager, "get_global_manager", lambda: _ReadyGlobal())
    return seen


def test_initial_geometry_reaches_the_first_step(calls, tmp_path):
    start = tmp_path / "input.xyz"
    pipe = Pipeline("p", base_dir=tmp_path)
    pipe.add("a").add("b", emits="b_out").add("c")
    res = pipe.run_scheduled(geometry=start, work_dir=tmp_path / "w")
    assert [r.status for r in res.results] == [StepStatus.SUCCESS] * 3
    # a gets the initial geometry; b emits nothing new for a, so b gets the
    # initial geometry too; c gets b's output.
    assert calls == [("a", start), ("b", start), ("c", tmp_path / "b_out.xyz")]


def test_every_branch_step_is_collected(calls, tmp_path):
    pipe = Pipeline("p", base_dir=tmp_path)
    pipe.add("trunk", emits="t")
    br = pipe.branch("x")
    br.add("x1", emits="x1").add("x2").add("x3")
    res = pipe.run_scheduled(geometry=tmp_path / "input.xyz", work_dir=tmp_path / "w")
    branch = res.branch_results["x"]
    assert [r.status for r in branch.results] == [StepStatus.SUCCESS] * 3
    assert [r.step_name for r in branch.results] == ["x1", "x2", "x3"]
    # x2 runs on x1's output, x3 still on x1's (x2 produced none).
    assert calls[1:] == [
        ("x1", tmp_path / "t.xyz"),
        ("x2", tmp_path / "x1.xyz"),
        ("x3", tmp_path / "x1.xyz"),
    ]


def test_flow_control_steps_are_refused_before_anything_runs(calls, tmp_path):
    pipe = Pipeline("p", base_dir=tmp_path)
    pipe.add("a")
    pipe.branch("x").add_if(lambda results, last: False, "b")
    with pytest.raises(ValueError, match="x:b"):
        pipe.run_scheduled(work_dir=tmp_path / "w")
    assert calls == []


def test_sub_pipeline_pass_geometry_false_is_honoured(calls, tmp_path):
    sub = Pipeline("sub", base_dir=tmp_path)
    sub.add("s1")
    pipe = Pipeline("p", base_dir=tmp_path)
    pipe.add("a", emits="a")
    pipe.add_sub_pipeline(sub, pass_geometry=False)
    pipe.run(geometry=tmp_path / "input.xyz", work_dir=tmp_path / "w")
    assert ("s1", None) in calls
