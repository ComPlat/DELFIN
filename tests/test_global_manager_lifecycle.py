"""The global job manager serves several runs in one process.

A notebook, a dashboard kernel or a ``run_scheduled`` chain runs DELFIN more
than once in a process (audit GJM 2026-12-26, M4):

* After an interrupt the shut-down pool stayed attached; the next
  ``initialize()`` with the same configuration "reused" it and every
  ``submit_job`` raised "pool is shutting down" (repro R3a).
* Completed/failed counters were process-wide: a clean second run was
  reported failed for the first run's failure (repro R3d).
"""

from __future__ import annotations

import signal
import threading

import pytest

from delfin.workflows.scheduling.manager import GlobalJobManager
from delfin.workflows.scheduling.pool import JobPriority, PoolJob

_CFG = {"PAL": 2, "maxcore": 256, "pal_jobs": 2,
        "enable_performance_metrics": "no", "enable_adaptive_parallelism": "no"}


@pytest.fixture
def m4_manager(monkeypatch):
    for name in ("DELFIN_DISABLE_STDIN_MONITOR", "DELFIN_DISABLE_SIGINT_WATCHDOG",
                 "DELFIN_DISABLE_WAKEUP_FD"):
        monkeypatch.setenv(name, "1")
    GlobalJobManager.reset()
    mgr = GlobalJobManager()
    mgr.initialize(dict(_CFG))
    yield mgr
    GlobalJobManager.reset()


def _m4_job(job_id, func=None):
    job = PoolJob(job_id=job_id, cores_min=1, cores_optimal=1, cores_max=1, memory_mb=256,
                  priority=JobPriority.NORMAL, execute_func=func or (lambda **_: None),
                  args=(), kwargs={})
    job.suppress_pool_logs = True
    return job


def test_initialize_after_interrupt_builds_a_live_pool(m4_manager):
    first = m4_manager.pool
    m4_manager._perform_interrupt_shutdown(signal.SIGINT)
    m4_manager.initialize(dict(_CFG))
    assert m4_manager.pool is not first
    assert not m4_manager.pool._shutdown
    ran = threading.Event()
    m4_manager.pool.submit_job(_m4_job("after_interrupt", lambda **_: ran.set()))
    assert ran.wait(5)


def test_failures_of_an_earlier_run_do_not_fail_a_later_one(m4_manager):
    pool = m4_manager.pool

    def boom(**_):
        raise RuntimeError("run 1 failure")

    pool.submit_job(_m4_job("run1_job", boom))
    assert pool.wait_for_completion(timeout=5) is False
    m4_manager.initialize(dict(_CFG))           # second run, same process
    assert m4_manager.pool is pool              # same configuration: pool kept
    pool.submit_job(_m4_job("run2_job"))
    assert pool.wait_for_completion(timeout=5) is True
    assert pool.get_status()["failed_jobs"] == 0


def test_a_nested_initialize_keeps_the_running_runs_failures(m4_manager):
    pool = m4_manager.pool
    hold = threading.Event()

    def boom(**_):
        raise RuntimeError("outer failure")

    pool.submit_job(_m4_job("outer_failed", boom))
    pool.wait_for_completion(timeout=5)
    pool.submit_job(_m4_job("outer_running", lambda **_: hold.wait(10)))
    try:
        m4_manager.initialize(dict(_CFG))       # e.g. nested OCCUPIER, jobs still running
        assert "outer_failed" in pool._failed_jobs
    finally:
        hold.set()
        pool.wait_for_completion(timeout=5)


def test_shutdown_after_an_interrupt_still_waits_for_the_job_threads(m4_manager):
    """The interrupt worker keeps the pool reference (review C1).

    It used to set ``self.pool = None`` after ``pool.shutdown(wait=False)``.
    The main thread's ``shutdown()`` then found no pool and returned at once,
    while job threads were still in their ``finally`` blocks -- the caller
    went on to clean up scratch directories under them (or hit an
    AttributeError between its check and its call).
    """
    pool = m4_manager.pool
    calls = []
    real_shutdown = pool.shutdown

    def recording_shutdown(wait=True, cancel_pending=False):
        calls.append({"wait": wait, "cancel_pending": cancel_pending})
        return real_shutdown(wait=wait, cancel_pending=cancel_pending)

    pool.shutdown = recording_shutdown
    in_job = threading.Event()
    release = threading.Event()
    finished = threading.Event()

    def job_still_cleaning_up(**_):
        in_job.set()
        try:
            return None
        finally:
            release.wait()
            finished.set()

    pool.submit_job(_m4_job("cleaning_up", job_still_cleaning_up))
    assert in_job.wait(5)
    m4_manager._perform_interrupt_shutdown(signal.SIGINT)
    assert m4_manager.pool is pool        # still reachable for shutdown()
    release.set()
    m4_manager.shutdown()
    # The interrupt's shutdown did not wait; the main thread's one did.
    assert calls == [{"wait": False, "cancel_pending": True},
                     {"wait": True, "cancel_pending": False}], calls
    assert finished.is_set(), "shutdown() returned while a job thread was still running"
    assert m4_manager.pool is None


def test_an_initialize_between_signal_and_worker_gets_a_live_pool(m4_manager):
    """The handler fixes the pool it interrupts (review N1).

    The interrupt worker read self.pool only after killing the processes.
    An initialize() in between -- the main thread goes on while the worker
    works -- reused the old pool, which the worker then shut down (every
    submit of the new run raised again), or the worker shut down the pool
    the new run had just built.
    """
    old = m4_manager.pool
    m4_manager._interrupt_wake_fd = None          # run the worker's part by hand, later
    m4_manager._kill_tracked_groups_from_signal = lambda: None
    m4_manager._signal_interrupt(signal.SIGINT, b"")
    m4_manager.initialize(dict(_CFG))              # the main thread is faster
    new = m4_manager.pool
    assert new is not old, "initialize() reused the pool the signal interrupted"
    m4_manager._finish_interrupt(signal.SIGINT)    # the worker, late
    assert old._shutdown
    assert not new._shutdown, "the worker shut down the pool built after the signal"
    ran = threading.Event()
    new.submit_job(_m4_job("after_the_late_worker", lambda **_: ran.set()))
    assert ran.wait(5)
