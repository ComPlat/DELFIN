"""wait_for_completion waits for every awaited job, and for the caller's own if asked.

1. A drained job sat in neither the queue nor the running set while the
   scheduler computed its allocation; ``wait_for_completion`` saw an idle pool
   and returned with none of the results (audit GJM 2026-12-26, M2; repro R1b:
   True after 0.000 s with 0/3 results).
2. It waited for the whole shared pool -- the jobs of every other workflow.
   ``job_ids=`` waits for the caller's own.
3. Called from inside a pool job it waited for that job itself, until the
   walltime. It now says so at once.
"""

from __future__ import annotations

import threading
import time

import pytest

from delfin.workflows.scheduling.pool import DynamicCorePool, JobPriority, PoolJob


def _m2_pool(cores=4, max_jobs=4):
    return DynamicCorePool(total_cores=cores, total_memory_mb=10**7, max_jobs=max_jobs,
                           config={"enable_performance_metrics": "no",
                                   "enable_adaptive_parallelism": "no"})


def _m2_job(job_id, func):
    job = PoolJob(job_id=job_id, cores_min=1, cores_optimal=1, cores_max=1, memory_mb=256,
                  priority=JobPriority.NORMAL, execute_func=func, args=(), kwargs={})
    job.suppress_pool_logs = True
    return job


def test_wait_does_not_return_while_a_job_is_between_queue_and_start():
    pool = _m2_pool()
    done = []
    lock = threading.Lock()
    draining = threading.Event()
    real_alloc = pool._calculate_optimal_allocation
    first = [True]

    def stalled_alloc(job):
        if first[0]:
            first[0] = False
            draining.set()
            time.sleep(0.5)  # the scheduler thread is descheduled mid-drain
        return real_alloc(job)

    def m2_record_result(i, **_):
        with lock:
            done.append(i)

    pool._calculate_optimal_allocation = stalled_alloc
    try:
        for i in range(3):
            pool.submit_job(_m2_job(f"GUPPY_RUN_{i:02d}", lambda _i=i, **k: m2_record_result(_i)))
        assert draining.wait(3)
        ok = pool.wait_for_completion(timeout=10)
        with lock:
            seen = len(done)
        assert seen == 3, f"returned {ok} with {seen}/3 results"
        assert ok is True
    finally:
        pool.shutdown(wait=True)


def test_wait_for_own_job_ids_does_not_wait_for_other_workflows():
    pool = _m2_pool()
    other = threading.Event()
    try:
        pool.submit_job(_m2_job("red_step_1", lambda **_: other.wait(10)))
        own = [pool.submit_job(_m2_job(f"ox_{i}", lambda **_: None)) for i in range(2)]
        t0 = time.monotonic()
        ok = pool.wait_for_completion(timeout=5, job_ids=own)
        assert time.monotonic() - t0 < 3
        assert ok is True
        assert "red_step_1" in pool._running_jobs
    finally:
        other.set()
        pool.shutdown(wait=True)


def test_wait_for_own_job_ids_reports_only_their_failures():
    pool = _m2_pool()
    try:
        def boom(**_):
            raise RuntimeError("someone else's failure")

        pool.submit_job(_m2_job("other_failed", boom))
        pool.wait_for_completion(timeout=5)
        own = [pool.submit_job(_m2_job("mine", lambda **_: None))]
        assert pool.wait_for_completion(timeout=5, job_ids=own) is True

        mine_fails = [pool.submit_job(_m2_job("mine_fails", boom))]
        assert pool.wait_for_completion(timeout=5, job_ids=mine_fails) is False
    finally:
        pool.shutdown(wait=True)


def test_wait_from_inside_a_pool_job_raises():
    pool = _m2_pool()
    seen = []
    try:
        def nested(**_):
            try:
                pool.wait_for_completion(timeout=1)
            except RuntimeError as exc:
                seen.append(exc)
            else:
                seen.append(None)

        pool.submit_job(_m2_job("hyperpol_batch", nested))
        pool.wait_for_completion(timeout=10)
        assert len(seen) == 1
        assert isinstance(seen[0], RuntimeError), seen
        assert "hyperpol_batch" in str(seen[0])
    finally:
        pool.shutdown(wait=True)


def test_a_pool_job_may_wait_for_the_jobs_it_submitted():
    pool = _m2_pool()
    results = []
    try:
        def parent(**_):
            ids = [pool.submit_job(_m2_job(f"child_{i}", lambda **k: None)) for i in range(2)]
            results.append(pool.wait_for_completion(timeout=5, job_ids=ids))

        pool.submit_job(_m2_job("parent", parent))
        pool.wait_for_completion(timeout=10)
        assert results == [True]
    finally:
        pool.shutdown(wait=True)


def test_wait_for_its_own_id_from_inside_raises():
    pool = _m2_pool()
    seen = []
    try:
        def selfish(**_):
            with pytest.raises(RuntimeError):
                pool.wait_for_completion(timeout=1, job_ids=["selfish"])
            seen.append(True)

        pool.submit_job(_m2_job("selfish", selfish))
        pool.wait_for_completion(timeout=10)
        assert seen == [True]
    finally:
        pool.shutdown(wait=True)
