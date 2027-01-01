"""The classic workflow scheduler returns, however fast or however hard a job ends.

``_WorkflowManager._submit`` used to call ``pool.submit_job`` first and add the
job to ``_inflight`` second. A job that failed fast (missing input file)
could finish in between: ``_mark_failed`` removed nothing, the job was then
added and never removed again, and ``run()`` waited for it forever at 0 % CPU
until the walltime (audit GJM 2026-12-26, H4). A job ending in ``SystemExit``
was neither completed nor failed and had the same effect (M6).

The submitting thread is held after ``submit_job`` until the job has been
marked failed -- with an event, not a sleep, so the interleaving is forced.
"""

from __future__ import annotations

import threading

import pytest

from delfin.workflows.engine.classic import WorkflowJob, _WorkflowManager
from delfin.workflows.scheduling.manager import GlobalJobManager

_CFG = {"PAL": 2, "maxcore": 256, "pal_jobs": 2,
        "enable_performance_metrics": "no", "enable_adaptive_parallelism": "no"}


@pytest.fixture
def h4_global_manager(monkeypatch):
    for name in ("DELFIN_DISABLE_STDIN_MONITOR", "DELFIN_DISABLE_SIGINT_WATCHDOG",
                 "DELFIN_DISABLE_WAKEUP_FD"):
        monkeypatch.setenv(name, "1")
    GlobalJobManager.reset()
    mgr = GlobalJobManager()
    mgr.initialize(dict(_CFG))
    yield mgr
    GlobalJobManager.reset()


def _h4_run_returns(wm: _WorkflowManager, seconds: float) -> bool:
    t = threading.Thread(target=wm.run, daemon=True)
    t.start()
    t.join(timeout=seconds)
    return not t.is_alive()


def test_a_job_that_fails_before_submit_returns_does_not_hang_run(h4_global_manager):
    wm = _WorkflowManager({"PAL": 2, "maxcore": 256}, label="h4")
    marked = threading.Event()
    real_mark_failed = wm._mark_failed

    def mark_failed_and_tell(job_id, exc):
        real_mark_failed(job_id, exc)
        marked.set()

    wm._mark_failed = mark_failed_and_tell
    real_submit = wm.pool.submit_job

    def submit_and_lose_the_cpu(job):
        jid = real_submit(job)
        assert marked.wait(5), "job never ran"
        return jid

    wm.pool.submit_job = submit_and_lose_the_cpu

    def fails_fast(cores):
        raise FileNotFoundError("upstream file missing")

    wm.add_job(WorkflowJob(job_id="esd_T1", work=fails_fast, description="fast fail",
                           cores_min=1, cores_optimal=1, cores_max=1))
    assert _h4_run_returns(wm, 5.0), (
        f"run() still waiting; failed={sorted(wm._failed)} inflight={sorted(wm._inflight)}")
    assert set(wm.failed_jobs) == {"esd_T1"}
    assert not wm._inflight


def test_a_job_ending_in_system_exit_is_failed_and_run_returns(h4_global_manager):
    wm = _WorkflowManager({"PAL": 2, "maxcore": 256}, label="m6")

    def exits(cores):
        raise SystemExit(2)

    wm.add_job(WorkflowJob(job_id="esd_S0", work=exits, description="sys.exit",
                           cores_min=1, cores_optimal=1, cores_max=1))
    assert _h4_run_returns(wm, 5.0), f"run() still waiting; inflight={sorted(wm._inflight)}"
    assert "esd_S0" in wm.failed_jobs
    assert "SystemExit" in wm.failed_jobs["esd_S0"]


def test_a_refused_submit_leaves_nothing_in_flight(h4_global_manager):
    wm = _WorkflowManager({"PAL": 2, "maxcore": 256}, label="refused")

    def pool_refuses_the_job(job):
        raise RuntimeError("Cannot submit job: pool is shutting down")

    wm.pool.submit_job = pool_refuses_the_job
    job = WorkflowJob(job_id="esd_T1", work=lambda cores: None, description="x",
                      cores_min=1, cores_optimal=1, cores_max=1)
    with pytest.raises(RuntimeError):
        wm._submit(job)
    assert not wm._inflight


class _SetWithoutCleanup(set):
    """An _inflight set whose defensive clean-up in run() does nothing."""

    def difference_update(self, *others):  # noqa: D401 - deliberately inert
        return None


def test_the_order_alone_keeps_run_from_hanging(h4_global_manager):
    """Without run()'s defensive clean-up, the submit order must suffice.

    The clean-up hides a wrong order (submit first, mark in flight second);
    with it switched off, only marking the job in flight before the pool can
    finish it keeps run() from waiting forever.
    """
    wm = _WorkflowManager({"PAL": 2, "maxcore": 256}, label="h4-order")
    wm._inflight = _SetWithoutCleanup()
    marked = threading.Event()
    real_mark_failed = wm._mark_failed

    def mark_failed_and_tell(job_id, exc):
        real_mark_failed(job_id, exc)
        marked.set()

    wm._mark_failed = mark_failed_and_tell
    real_submit = wm.pool.submit_job

    def submit_and_lose_the_cpu(job):
        jid = real_submit(job)
        assert marked.wait(5), "job never ran"
        return jid

    wm.pool.submit_job = submit_and_lose_the_cpu

    def fails_fast(cores):
        raise FileNotFoundError("upstream file missing")

    wm.add_job(WorkflowJob(job_id="esd_T1", work=fails_fast, description="fast fail",
                           cores_min=1, cores_optimal=1, cores_max=1))
    assert _h4_run_returns(wm, 5.0), (
        f"run() still waiting; failed={sorted(wm._failed)} inflight={sorted(wm._inflight)}")
    assert not wm._inflight
