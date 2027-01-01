"""A child job running on borrowed cores gives back only what it took.

``return_borrowed_cores`` sets the child's ``borrowed_cores`` to 0; the
release that followed tested exactly that field and handed the child's cores
and memory to the POOL as well -- cores the parent still held. An unrelated
job then started on them (audit GJM 2026-12-26, M3; repro R2d: pool 4/8
while the parent held 8).
"""

from __future__ import annotations

import threading

from delfin.workflows.scheduling.pool import DynamicCorePool, JobPriority, PoolJob


def _m3_job(job_id, cmin, copt, func, parent=None):
    job = PoolJob(job_id=job_id, cores_min=cmin, cores_optimal=copt, cores_max=copt,
                  memory_mb=256, priority=JobPriority.NORMAL, execute_func=func,
                  args=(), kwargs={})
    job.suppress_pool_logs = True
    if parent is not None:
        job.parent_job_id = parent
    return job


def _m3_wait_until(predicate, seconds=3.0):
    import time
    end = time.monotonic() + seconds
    while time.monotonic() < end:
        if predicate():
            return True
        time.sleep(0.01)
    return predicate()


def test_child_with_borrowed_cores_frees_nothing_from_the_pool():
    pool = DynamicCorePool(total_cores=8, total_memory_mb=10**7, max_jobs=4,
                           config={"enable_performance_metrics": "no",
                                   "enable_adaptive_parallelism": "no"})
    hold_parent = threading.Event()
    child_done = threading.Event()
    third_started = threading.Event()
    try:
        pool.submit_job(_m3_job("parent", 4, 8, lambda **_: hold_parent.wait(10)))
        assert _m3_wait_until(lambda: "parent" in pool._running_jobs)
        assert pool._allocated_cores == 8
        pool.submit_job(_m3_job("child", 4, 4, lambda **_: child_done.set(), parent="parent"))
        assert child_done.wait(3)
        assert _m3_wait_until(lambda: "child" not in pool._running_jobs)
        assert pool._allocated_cores == 8, "the parent still holds all 8 cores"
        assert pool._allocated_memory == 256

        pool.submit_job(_m3_job("third", 4, 4, lambda **_: third_started.set()))
        assert not third_started.wait(0.5), "a job started on cores the parent holds"
    finally:
        hold_parent.set()
        pool.shutdown(wait=True)
    assert pool._allocated_cores == 0
    assert pool._allocated_memory == 0
