"""A slurm-backed application run must start with the geometry it was given.

``Runtime.submit_application`` accepts ``geometry`` and hands it to the local
payload thread, but the slurm branch dropped it: the persisted RunRecord
carried no geometry, and ``execute_run`` — the payload the sbatch job runs on
the compute node — called ``pipeline.run(cores, work_dir)`` without one.  An
application whose first step needs an input geometry therefore started
geometry-less on the cluster while the identical local run succeeded.

The sbatch call is faked (the seam is the same ``shutil.which``/
``subprocess.run`` the submit path itself uses); everything else — the real
submit, the real store, the real ``execute_run``, the real ``pipeline.run``
and ``run_step`` — is the product path.
"""

from __future__ import annotations

import subprocess
import time
from pathlib import Path
from typing import Any, Optional

import pytest

from delfin.tools import _runtime as rt
from delfin.tools._application import (
    Application,
    OutputSpec,
    register_application,
)
from delfin.tools._base import StepAdapter
from delfin.tools._serialize import to_dict
from delfin.tools._types import StepResult, StepStatus
from delfin.tools.pipeline import Pipeline


class GeometrySpyAdapter(StepAdapter):
    """Records the geometry the step actually received, as an output."""

    name = "f1_spy"
    description = "spy on geometry"
    produces_geometry = False

    def execute(self, work_dir: Path, *, geometry: Optional[Path] = None,
                cores: int = 1, **kwargs: Any) -> StepResult:
        return self._make_result(
            self.name, StepStatus.SUCCESS, work_dir, time.monotonic(),
            data={"got": str(geometry) if geometry is not None else None},
        )


@pytest.fixture(autouse=True)
def _registries(monkeypatch):
    from delfin.tools import _registry, _application
    old_reg, old_disc = dict(_registry._REGISTRY), _registry._DISCOVERED
    old_apps, old_adisc = dict(_application._APP_REGISTRY), _application._APP_DISCOVERED
    _registry._DISCOVERED = True
    _application._APP_DISCOVERED = True
    _registry._REGISTRY.clear()
    _registry.register(GeometrySpyAdapter())
    _application._APP_REGISTRY.clear()
    yield
    _registry._REGISTRY.clear()
    _registry._REGISTRY.update(old_reg)
    _registry._DISCOVERED = old_disc
    _application._APP_REGISTRY.clear()
    _application._APP_REGISTRY.update(old_apps)
    _application._APP_DISCOVERED = old_adisc


@pytest.fixture
def store_dir(tmp_path) -> Path:
    d = tmp_path / "runs"
    d.mkdir()
    return d


@pytest.fixture
def geom(tmp_path) -> Path:
    g = tmp_path / "geom.xyz"
    g.write_text("1\nf1\nH 0.0 0.0 0.0\n")
    return g


@pytest.fixture
def app() -> Application:
    p = Pipeline("f1_pipe")
    p.add("f1_spy", label="s1")
    return register_application(Application(
        name="f1_app",
        spec=to_dict(p),
        outputs=(OutputSpec(name="got", step="s1", key="got"),),
    ))


@pytest.fixture
def fake_slurm(monkeypatch):
    """sbatch exists and accepts the script; the job id comes back."""
    import shutil as _shutil

    monkeypatch.setattr(_shutil, "which",
                        lambda exe: "/usr/bin/sbatch" if exe == "sbatch" else None)
    calls: list = []

    def _run(cmd, *a, **k):
        calls.append(cmd)
        return subprocess.CompletedProcess(cmd, 0, stdout="Submitted batch job 4242\n",
                                           stderr="")

    monkeypatch.setattr(subprocess, "run", _run)
    return calls


def _submit(store, tmp_path, geom, backend):
    runtime = rt.Runtime(store=store)
    handle = runtime.submit_application(
        "f1_app", geometry=geom, work_dir=tmp_path / "wd", backend=backend,
    )
    return handle.id


def test_the_slurm_record_keeps_the_geometry_and_the_payload_uses_it(
        store_dir, app, geom, fake_slurm):
    """Red on base: metrics has no geometry, and the step receives None."""
    store = rt.RunStore(store_dir)
    run_id = _submit(store, Path(store_dir), geom, "slurm")

    rec = store.get(run_id)
    assert rec is not None
    assert rec.metrics.get("geometry") == str(geom), (
        "the submitted geometry must travel in the persisted record — the "
        "compute node reads it there; base stored "
        f"{rec.metrics.get('geometry')!r}"
    )

    rt.execute_run(run_id, store_base=str(store_dir))

    rec = store.get(run_id)
    assert rec.status == rt.RunStatus.SUCCESS.value, rec.error
    assert rec.outputs["got"] == str(geom.resolve()), (
        "the first step must receive the submitted geometry; it got "
        f"{rec.outputs['got']!r}"
    )


def test_execute_run_records_a_failing_payload(store_dir):
    """execute_run's failure path persists status/error through update()."""
    store = rt.RunStore(store_dir)
    store.save(rt.RunRecord(id="nope", kind="application", name="not_registered",
                            created_at=rt._now(), work_dir=str(store_dir),
                            metrics={"cores": 1, "backend": "slurm"}))
    with pytest.raises(ValueError, match="unknown application"):
        rt.execute_run("nope", store_base=str(store_dir))
    rec = store.get("nope")
    assert rec.status == rt.RunStatus.FAILED.value
    assert "unknown application" in rec.error


def test_a_local_run_still_gets_its_geometry(store_dir, app, geom):
    """Control: the local path already worked — passes on base and branch."""
    store = rt.RunStore(store_dir)
    run_id = _submit(store, Path(store_dir), geom, "local")
    runtime = rt.Runtime(store=store)
    for _ in range(200):
        rec = store.get(run_id)
        if rec and rec.done:
            break
        time.sleep(0.05)
    assert rec.status == rt.RunStatus.SUCCESS.value, rec.error
    assert rec.outputs["got"] == str(geom.resolve())
