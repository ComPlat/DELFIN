"""No job disappears silently when the pool shuts down.

``_start_job`` returned without a word for a job it could no longer start,
and ``shutdown`` left queued jobs behind unreported -- a waiter could not
tell them from jobs that ran (audit GJM 2026-12-26, L5). They are booked as
cancelled now, logged by id, and a wait for them reports failure.
"""

from __future__ import annotations

import logging
import threading
import time

from delfin.workflows.scheduling.pool import DynamicCorePool, JobPriority, PoolJob


def _l5_pool():
    return DynamicCorePool(total_cores=2, total_memory_mb=10**6, max_jobs=2,
                           config={"enable_performance_metrics": "no",
                                   "enable_adaptive_parallelism": "no"})


def _l5_job(job_id, cores, func):
    job = PoolJob(job_id=job_id, cores_min=cores, cores_optimal=cores, cores_max=cores,
                  memory_mb=256, priority=JobPriority.NORMAL, execute_func=func,
                  args=(), kwargs={})
    job.suppress_pool_logs = True
    return job


def test_a_job_still_queued_at_shutdown_is_reported(caplog):
    pool = _l5_pool()
    hold = threading.Event()
    try:
        pool.submit_job(_l5_job("big_running", 2, lambda **_: hold.wait(10)))
        end = time.monotonic() + 3
        while "big_running" not in pool._running_jobs and time.monotonic() < end:
            time.sleep(0.01)
        pool.submit_job(_l5_job("waits_for_cores", 2, lambda **_: None))
        with caplog.at_level(logging.WARNING):
            pool.shutdown(wait=False)
        assert any("waits_for_cores" in r.getMessage() and "cancelled" in r.getMessage()
                   for r in caplog.records), [r.getMessage() for r in caplog.records]
        assert pool.wait_for_completion(timeout=2, job_ids=["waits_for_cores"]) is False
    finally:
        hold.set()


def test_a_job_the_pool_can_no_longer_start_is_reported(caplog):
    pool = _l5_pool()
    pool.shutdown(wait=True)
    job = _l5_job("late", 1, lambda **_: None)
    with caplog.at_level(logging.WARNING):
        pool._start_job(job, 1)
    assert any("late" in r.getMessage() and "cancelled" in r.getMessage()
               for r in caplog.records), [r.getMessage() for r in caplog.records]
    assert pool.get_status()["allocated_cores"] == 0


def test_a_waiter_never_sees_a_drained_job_before_it_is_booked():
    """Drain and cancel-booking are one critical section (review C2).

    ``_cancel_queued_jobs`` took the jobs out of the queue first and booked
    them cancelled under the lock afterwards. A ``wait_for_completion`` for
    such a job that looked in between found it neither queued, running nor
    booked -- and returned True, as if it had run.
    """
    pool = _l5_pool()
    hold = threading.Event()
    seen = {}
    try:
        pool.submit_job(_l5_job("big_running", 2, lambda **_: hold.wait(10)))
        end = time.monotonic() + 3
        while "big_running" not in pool._running_jobs and time.monotonic() < end:
            time.sleep(0.01)
        pool.submit_job(_l5_job("queued", 2, lambda **_: None))
        real_get = pool._job_queue.get_nowait

        def take_then_let_a_waiter_look():
            item = real_get()
            if item[3].job_id == "queued":
                # The job is out of the queue and not booked yet: a waiter
                # gets 0.3 s to answer right now.
                waiter = threading.Thread(
                    target=lambda: seen.update(
                        result=pool.wait_for_completion(timeout=3, job_ids=["queued"])),
                    daemon=True)
                waiter.start()
                waiter.join(0.3)
                seen["answered_in_window"] = not waiter.is_alive()
                seen["waiter"] = waiter
            return item

        pool._job_queue.get_nowait = take_then_let_a_waiter_look
        pool._cancel_queued_jobs("test")
        seen["waiter"].join(5)
        assert seen.get("answered_in_window") is False, seen
        assert seen["result"] is False, seen
    finally:
        hold.set()
        pool.shutdown(wait=True)


def test_a_job_submitted_during_shutdown_is_refused_or_booked():
    """The shutdown check and the put are one critical section (review N2).

    submit_job checked _shutdown and put the job into the queue without the
    pool lock. A child job submitted while the pool shut down could land in
    the queue after the last drain: neither queued for anyone nor booked, so
    wait(job_ids) and shutdown(wait=True) hung on it. Here shutdown runs
    right when the submit is about to put, and gets every chance to finish
    first.
    """
    pool = _l5_pool()
    real_put = pool._job_queue.put
    stopper = {}

    def put_while_the_pool_shuts_down(item, *a, **k):
        if item[3].job_id == "late_child" and "thread" not in stopper:
            stopper["thread"] = threading.Thread(
                target=lambda: pool.shutdown(wait=False, cancel_pending=True), daemon=True)
            stopper["thread"].start()
            stopper["thread"].join(3)   # done, unless the submit holds the pool lock
        return real_put(item, *a, **k)

    pool._job_queue.put = put_while_the_pool_shuts_down
    refused = False
    try:
        pool.submit_job(_l5_job("late_child", 1, lambda **_: None))
    except RuntimeError:
        refused = True
    stopper["thread"].join(10)
    assert not stopper["thread"].is_alive()
    if not refused:
        assert pool._job_outcomes.get("late_child") == "cancelled", (
            "the job is in no queue and not booked: a waiter would hang on it")
        assert pool.wait_for_completion(timeout=2, job_ids=["late_child"]) is False
    assert pool._job_queue.qsize() == 0
