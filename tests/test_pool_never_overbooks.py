"""Two scheduling threads cannot both take the same free cores.

``_try_start_best_fitting_job`` drained the queue, computed the allocation
and started the job under separate holds of the pool lock. The scheduler
thread, the resource monitor and completion callbacks all run it; two of them
saw the same free cores and both started (audit GJM 2026-12-26, M1; repro
R1a: 60 of 40 cores allocated).

The interleaving is forced with events: the first thread is held right after
computing its allocation while the second schedules another job.
"""

from __future__ import annotations

import threading

from delfin.workflows.scheduling.pool import DynamicCorePool, JobPriority, PoolJob


def _m1_job(job_id, cores, func):
    job = PoolJob(job_id=job_id, cores_min=cores, cores_optimal=cores, cores_max=cores,
                  memory_mb=256, priority=JobPriority.NORMAL, execute_func=func,
                  args=(), kwargs={})
    job.suppress_pool_logs = True
    job.queue_time = 0.0
    return job


def test_two_schedulers_cannot_both_take_the_free_cores():
    pool = DynamicCorePool(total_cores=40, total_memory_mb=10**7, max_jobs=4,
                           config={"enable_performance_metrics": "no",
                                   "enable_adaptive_parallelism": "no"})
    # Only the two threads below schedule.
    pool._try_rebalance_resources = lambda: None
    pool._should_attempt_schedule = lambda: False
    hold = threading.Event()
    in_window = threading.Event()
    release = threading.Event()
    real_alloc = pool._calculate_optimal_allocation
    peak = [0]
    real_start = pool._start_job

    def alloc_then_stall(job):
        cores = real_alloc(job)
        if job.job_id == "A_opt":
            in_window.set()
            release.wait(1.0)     # descheduled right here (I/O stall)
        return cores

    def start_and_measure(job, cores):
        started = real_start(job, cores)
        peak[0] = max(peak[0], pool._allocated_cores)
        return started

    pool._calculate_optimal_allocation = alloc_then_stall
    pool._start_job = start_and_measure
    try:
        a = _m1_job("A_opt", 30, lambda **_: hold.wait(10))
        b = _m1_job("B_opt", 30, lambda **_: hold.wait(10))
        pool._job_queue.put((a.priority.value, 0.0, 0, a))
        t1 = threading.Thread(target=pool._try_start_best_fitting_job)
        t1.start()
        assert in_window.wait(3)
        pool._job_queue.put((b.priority.value, 0.0, 1, b))
        t2 = threading.Thread(target=pool._try_start_best_fitting_job)
        t2.start()
        t2.join(0.5)
        release.set()
        t1.join(5)
        t2.join(5)
        assert peak[0] <= 40, f"{peak[0]}/40 cores allocated"
        assert pool._allocated_cores <= 40
        assert len(pool._running_jobs) == 1
    finally:
        hold.set()
        pool.shutdown(wait=True)
