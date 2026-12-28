"""A slurm-backed application keeps the geometry it was submitted with.

``Runtime.submit_application(geometry=...)`` handed the geometry to the local
backend thread but the slurm branch dropped it: the RunRecord carried no
geometry, the sbatch payload passed only ``(run_id, store_base)`` and
``execute_run`` called ``pipeline.run(cores, work_dir)`` with no geometry.  A
slurm application whose first step needs an input geometry therefore started
geometry-less while the identical local run succeeded.

No real queue is touched: sbatch is faked and the compute-node payload is
called directly.
"""

from __future__ import annotations

import time
from pathlib import Path

import pytest

from delfin.tools import Application, OutputSpec, Pipeline
from delfin.tools._application import register_application
from delfin.tools._base import StepAdapter
from delfin.tools._registry import register
from delfin.tools._runtime import RunStatus, RunStore, Runtime, execute_run
from delfin.tools._types import StepStatus


class _NeedsGeometry(StepAdapter):
    name = "rs_geom_required_step"
    description = "fails unless its input geometry is present"
    produces_geometry = False

    def execute(self, work_dir, *, geometry=None, cores=1, **kwargs):
        start = time.monotonic()
        if geometry is None or not Path(geometry).is_file():
            return self._make_result(
                self.name, StepStatus.FAILED, work_dir, start,
                error="geometry is required",
            )
        return self._make_result(
            self.name, StepStatus.SUCCESS, work_dir, start,
            data={"geometry_name": Path(geometry).name},
        )


register(_NeedsGeometry())


def _app() -> Application:
    pipe = Pipeline("rs_geom_pipe")
    pipe.add("rs_geom_required_step", label="calc")
    return Application.from_pipeline(
        pipe, name="rs_geom_app",
        outputs=(OutputSpec("geometry_name", step="calc", key="geometry_name",
                            type="str"),),
    )


@pytest.fixture
def fake_sbatch(monkeypatch):
    state = {"calls": []}

    class Done:
        def __init__(self, returncode=0, stdout="", stderr=""):
            self.returncode, self.stdout, self.stderr = returncode, stdout, stderr

    def run(cmd, *args, **kwargs):
        cmd = [str(part) for part in cmd]
        state["calls"].append(cmd)
        if "--test-only" in cmd:
            return Done(stderr="sbatch: Job 1 to start at 2026-09-16T21:20:09 in partition cpu")
        return Done(stdout="Submitted batch job 4711\n")

    monkeypatch.setattr("subprocess.run", run)
    monkeypatch.setattr("shutil.which", lambda name=None: "/usr/bin/sbatch")
    monkeypatch.setattr("delfin.user_settings.load_settings", lambda *a, **k: {})
    monkeypatch.setenv("DELFIN_SLURM_PARTITIONS", "cpu")
    return state


def test_a_slurm_run_carries_its_geometry_to_the_compute_node(fake_sbatch, tmp_path):
    register_application(_app())
    xyz = tmp_path / "input.xyz"
    xyz.write_text("2\ntest\nH 0.0 0.0 0.0\nH 0.0 0.0 0.74\n")
    store = RunStore(tmp_path / "runs")
    runtime = Runtime(store)

    handle = runtime.submit_application(
        "rs_geom_app", geometry=str(xyz), backend="slurm",
        work_dir=tmp_path / "wd",
    )
    assert store.get(handle.id).metrics.get("slurm_job_id") == "4711"

    # What the sbatch payload runs on the compute node.
    execute_run(handle.id, str(store.base))

    done = store.get(handle.id)
    assert done.status == RunStatus.SUCCESS.value, done.error
    assert done.outputs["geometry_name"] == "input.xyz"


def test_the_local_backend_with_the_same_geometry_succeeds(tmp_path):
    """Control: the local path already carried the geometry on both trees."""
    register_application(_app())
    xyz = tmp_path / "input.xyz"
    xyz.write_text("2\ntest\nH 0.0 0.0 0.0\nH 0.0 0.0 0.74\n")
    store = RunStore(tmp_path / "runs")
    runtime = Runtime(store)

    handle = runtime.submit_application(
        "rs_geom_app", geometry=str(xyz), backend="local",
        work_dir=tmp_path / "wd",
    )
    done = handle.wait(timeout=10)
    assert done.status == RunStatus.SUCCESS.value, done.error
    assert done.outputs["geometry_name"] == "input.xyz"
