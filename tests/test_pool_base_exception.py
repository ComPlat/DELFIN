"""A pool job that ends in SystemExit is a failed job.

``_job_completed`` caught only ``Exception``: a job raising ``SystemExit``
(``sys.exit`` inside a library call) was neither completed nor failed, the
waiters were not woken, and ``wait_for_completion()`` reported success
(audit GJM 2026-12-26, M6; repro R2b').
"""

from __future__ import annotations

import logging
import threading

from delfin.workflows.scheduling.pool import DynamicCorePool, JobPriority, PoolJob


def _m6_pool(cores=2, max_jobs=1):
    return DynamicCorePool(total_cores=cores, total_memory_mb=10**6, max_jobs=max_jobs,
                           config={"enable_performance_metrics": "no",
                                   "enable_adaptive_parallelism": "no"})


def _m6_job(job_id, func):
    job = PoolJob(job_id=job_id, cores_min=1, cores_optimal=1, cores_max=1, memory_mb=256,
                  priority=JobPriority.NORMAL, execute_func=func, args=(), kwargs={})
    job.suppress_pool_logs = True
    return job


def test_system_exit_in_a_job_is_booked_as_failed(caplog):
    pool = _m6_pool()
    try:
        def exits(**_):
            raise SystemExit(1)

        with caplog.at_level(logging.CRITICAL):
            pool.submit_job(_m6_job("first", exits))
            ok = pool.wait_for_completion(timeout=5)
        with pool._lock:
            completed, failed = list(pool._completed_jobs), list(pool._failed_jobs)
        assert failed == ["first"], (completed, failed)
        assert ok is False
        assert pool.get_status()["allocated_cores"] == 0
    finally:
        pool.shutdown(wait=True)


def test_the_pool_keeps_running_jobs_after_a_system_exit():
    pool = _m6_pool()
    ran = threading.Event()
    try:
        def exits(**_):
            raise SystemExit(1)

        pool.submit_job(_m6_job("first", exits))
        pool.submit_job(_m6_job("second", lambda **_: ran.set()))
        assert ran.wait(5)
        pool.wait_for_completion(timeout=5)
        assert "second" in pool._completed_jobs
    finally:
        pool.shutdown(wait=True)
