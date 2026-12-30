"""The stuck-job kill must stay inside the stuck job's own directory.

A job without ``working_dir`` used to fall back to the current directory, so
the staged kill signalled every ORCA process group below it, including
healthy sibling jobs. Only fake processes are used here: process collection
and ``os.killpg`` are replaced, nothing is signalled.
"""

from __future__ import annotations

import os
from pathlib import Path
from types import SimpleNamespace

import pytest

from delfin.cleanup import ProcessInfo
from delfin.workflows.scheduling import pool as pool_mod


class _RunningFuture:
    def cancel(self) -> bool:  # already running: cannot be cancelled
        return False


def _fake_pool(job_id: str):
    return SimpleNamespace(_futures={job_id: _RunningFuture()})


def _job(job_id: str, working_dir):
    return pool_mod.PoolJob(
        job_id=job_id,
        cores_min=1,
        cores_optimal=1,
        cores_max=1,
        memory_mb=100,
        priority=pool_mod.JobPriority.NORMAL,
        execute_func=lambda **_: None,
        args=(),
        kwargs={},
        working_dir=working_dir,
    )


@pytest.fixture
def recorder(monkeypatch, tmp_path):
    calls = {"roots": [], "killpg": [], "groups": []}
    sibling = ProcessInfo(pid=999_991, pgid=999_991, cmdline="orca sibling.inp", cwd=tmp_path / "sibling")

    def fake_collect(roots):
        roots = [Path(r) for r in roots]
        calls["roots"].append(roots)
        return [sibling]

    def fake_killpg(pgid, sig):
        calls["killpg"].append((pgid, sig))

    def fake_groups(procs):
        calls["groups"].append(list(procs))
        return []

    monkeypatch.setattr(pool_mod, "_collect_orca_processes", fake_collect)
    monkeypatch.setattr(pool_mod, "_terminate_process_groups", fake_groups)
    monkeypatch.setattr(os, "killpg", fake_killpg)
    monkeypatch.chdir(tmp_path)
    return calls


@pytest.mark.parametrize("force", [False, True])
def test_job_without_working_dir_signals_nothing(recorder, force):
    job = _job("stuck-1", None)
    pool_mod.DynamicCorePool._terminate_stuck_job(_fake_pool("stuck-1"), "stuck-1", job, force=force)
    assert recorder["roots"] == []
    assert recorder["killpg"] == []
    assert recorder["groups"] == []


def test_job_with_working_dir_is_scoped_to_that_dir(recorder, tmp_path):
    own = tmp_path / "job_a"
    own.mkdir()
    job = _job("stuck-2", own)
    pool_mod.DynamicCorePool._terminate_stuck_job(_fake_pool("stuck-2"), "stuck-2", job, force=False)
    assert recorder["roots"] == [[own.resolve()]]
    assert len(recorder["killpg"]) == 1
