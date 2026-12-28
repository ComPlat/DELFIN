"""A start that does not happen never counts as one, and never loses a job.

``_start_best_fitting_job_locked`` drains the whole queue, starts the first
job that fits and puts the rest back. Two gaps (review of the GJM fixes,
2026-12-27, B1/B2):

* ``_start_job`` books cores and the running set before
  ``executor.submit``. If that raised (executor shut down, interpreter
  exiting), the cores stayed booked for a job that never ran, the job was
  gone, and so was every drained job behind it.
* A job whose allocation no longer fit when ``_start_job`` re-checked went
  back to the queue, but the round still counted as "started": the jobs
  behind it were not tried, and the caller was told a job had started.
"""

from __future__ import annotations

import pytest

from delfin.workflows.scheduling.pool import DynamicCorePool, JobPriority, PoolJob


def _b_pool():
    pool = DynamicCorePool(total_cores=4, total_memory_mb=10**6, max_jobs=4,
                           config={"enable_performance_metrics": "no",
                                   "enable_adaptive_parallelism": "no"})
    pool._try_rebalance_resources = lambda: None
    pool._should_attempt_schedule = lambda: False
    return pool


def _b_job(job_id, cores, priority=JobPriority.NORMAL):
    job = PoolJob(job_id=job_id, cores_min=cores, cores_optimal=cores, cores_max=cores,
                  memory_mb=256, priority=priority, execute_func=lambda **_: None,
                  args=(), kwargs={})
    job.suppress_pool_logs = True
    job.queue_time = 0.0
    return job


def _b_queued_ids(pool):
    return sorted(item[3].job_id for item in list(pool._job_queue.queue))


def test_a_refused_executor_submit_books_nothing_and_keeps_every_job():
    pool = _b_pool()
    try:
        first = _b_job("first", 2, JobPriority.HIGH)
        second = _b_job("second", 1)
        pool._job_queue.put((first.priority.value, 0.0, 0, first))
        pool._job_queue.put((second.priority.value, 0.0, 1, second))

        def refuse(fn):
            raise RuntimeError("cannot schedule new futures after interpreter shutdown")

        pool._executor.submit = refuse
        with pytest.raises(RuntimeError):
            pool._try_start_best_fitting_job()
        assert pool._allocated_cores == 0
        assert pool._allocated_memory == 0
        assert not pool._running_jobs
        assert _b_queued_ids(pool) == ["first", "second"]
    finally:
        del pool._executor.submit
        pool.shutdown(wait=True)


def test_a_job_that_no_longer_fits_does_not_end_the_round():
    pool = _b_pool()
    try:
        big = _b_job("big", 2, JobPriority.HIGH)
        small = _b_job("small", 1)
        # The allocation for "big" was computed against an older state: more
        # cores than the pool owns now. _start_job puts it back.
        real_alloc = pool._calculate_optimal_allocation
        pool._calculate_optimal_allocation = (
            lambda job: 8 if job.job_id == "big" else real_alloc(job))
        pool._job_queue.put((big.priority.value, 0.0, 0, big))
        pool._job_queue.put((small.priority.value, 0.0, 1, small))
        assert pool._try_start_best_fitting_job() is True
        assert pool.wait_for_completion(timeout=5, job_ids=["small"])
        assert "small" in pool._completed_jobs
        assert _b_queued_ids(pool) == ["big"]
    finally:
        with pool._job_queue.mutex:
            pool._job_queue.queue.clear()
        pool.shutdown(wait=True)


def test_nothing_started_is_reported_as_nothing_started():
    pool = _b_pool()
    try:
        big = _b_job("big", 2)
        pool._calculate_optimal_allocation = lambda job: 8
        pool._job_queue.put((big.priority.value, 0.0, 0, big))
        assert pool._try_start_best_fitting_job() is False
        assert _b_queued_ids(pool) == ["big"]
        assert pool._allocated_cores == 0
    finally:
        with pool._job_queue.mutex:
            pool._job_queue.queue.clear()
        pool.shutdown(wait=True)
