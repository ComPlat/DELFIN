"""A job the pool counts as running has a thread to run on; a deliberate slot limit holds.

The executor was created ``pal_jobs`` wide, but workflows raise
``max_concurrent_jobs`` above that (``determine_effective_slots``). The pool
then reserved cores for jobs that sat in the executor's queue with no thread
(audit GJM 2026-12-26, H3; repro R2c: "running" 4 holding 8 cores, 2
executing). Adaptive parallelism recovered towards the configured value and
undid a workflow's deliberate 1.
"""

from __future__ import annotations

import threading

from delfin.workflows.scheduling.pool import DynamicCorePool, JobPriority, PoolJob


def _h3_pool(cores, max_jobs, adaptive="no"):
    return DynamicCorePool(total_cores=cores, total_memory_mb=10**7, max_jobs=max_jobs,
                           config={"enable_performance_metrics": "no",
                                   "enable_adaptive_parallelism": adaptive})


def _h3_job(job_id, func, cores=1):
    job = PoolJob(job_id=job_id, cores_min=cores, cores_optimal=cores, cores_max=cores,
                  memory_mb=256, priority=JobPriority.NORMAL, execute_func=func,
                  args=(), kwargs={})
    job.suppress_pool_logs = True
    return job


def test_slots_above_pal_jobs_do_not_hold_idle_cores():
    pool = _h3_pool(cores=8, max_jobs=2)      # pal_jobs = 2
    pool.max_concurrent_jobs = 4              # what determine_effective_slots may set
    executing = []
    lock = threading.Lock()
    hold = threading.Event()
    four = threading.Event()

    def work(i, **_):
        with lock:
            executing.append(i)
            if len(executing) == 4:
                four.set()
        hold.wait(10)

    try:
        for i in range(4):
            pool.submit_job(_h3_job(f"occ_{i}", lambda _i=i, **k: work(_i), cores=2))
        four.wait(3)
        status = pool.get_status()
        with lock:
            n_exec = len(executing)
        assert status["running_jobs"] == n_exec == 4, (status["running_jobs"], n_exec)
    finally:
        hold.set()
        pool.shutdown(wait=True)


def test_the_slot_limit_never_exceeds_the_executor():
    pool = _h3_pool(cores=8, max_jobs=2)
    try:
        pool.max_concurrent_jobs = 1000
        assert pool.max_concurrent_jobs <= pool._executor._max_workers
        assert pool.max_concurrent_jobs == 8
    finally:
        pool.shutdown(wait=True)


def _h3_book(pool, completed, failed):
    with pool._lock:
        pool._completed_jobs[:] = [f"c{i}" for i in range(completed)]
        pool._failed_jobs[:] = [f"f{i}" for i in range(failed)]


def test_adaptive_parallelism_keeps_a_deliberate_one():
    pool = _h3_pool(cores=8, max_jobs=4, adaptive="yes")
    try:
        pool.max_concurrent_jobs = 1          # a workflow chose sequential
        _h3_book(pool, completed=20, failed=0)
        for _ in range(5):
            with pool._lock:
                pool._check_failure_rate_and_adapt()
        assert pool.max_concurrent_jobs == 1
    finally:
        pool.shutdown(wait=True)


def test_adaptive_parallelism_still_backs_off_and_recovers_to_the_configured_value():
    pool = _h3_pool(cores=8, max_jobs=4, adaptive="yes")
    try:
        _h3_book(pool, completed=4, failed=6)   # 60 % failures
        with pool._lock:
            pool._check_failure_rate_and_adapt()
        assert pool.max_concurrent_jobs == 1
        _h3_book(pool, completed=100, failed=6)
        seen = []
        for _ in range(5):
            with pool._lock:
                pool._check_failure_rate_and_adapt()
            seen.append(pool.max_concurrent_jobs)
        assert seen == [2, 3, 4, 4, 4]
    finally:
        pool.shutdown(wait=True)


def test_a_deliberate_limit_survives_a_failure_back_off():
    pool = _h3_pool(cores=8, max_jobs=2, adaptive="yes")
    try:
        pool.max_concurrent_jobs = 6          # a workflow chose 6 slots
        _h3_book(pool, completed=6, failed=4)  # 40 %: halve
        with pool._lock:
            pool._check_failure_rate_and_adapt()
        assert pool.max_concurrent_jobs == 3
        _h3_book(pool, completed=100, failed=4)
        for _ in range(5):
            with pool._lock:
                pool._check_failure_rate_and_adapt()
        assert pool.max_concurrent_jobs == 6
    finally:
        pool.shutdown(wait=True)
