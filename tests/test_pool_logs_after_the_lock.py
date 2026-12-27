"""A stalled log write never stops the scheduler.

The pool logged while holding its lock (job failures, starts, adaptive
parallelism, orphaned children). When the write blocks -- /home stalled, a
full pipe -- every thread that needs the lock stops with it: the scheduler,
completion callbacks, ``get_status``, ``submit_job``. It also widened every
race window in the pool (audit GJM 2026-12-26, L4).
"""

from __future__ import annotations

import logging
import threading

from delfin.workflows.scheduling import pool as pool_mod
from delfin.workflows.scheduling.pool import DynamicCorePool, JobPriority, PoolJob


class _StallingLogHandler(logging.Handler):
    def __init__(self):
        super().__init__(level=logging.ERROR)
        self.entered = threading.Event()
        self.release = threading.Event()

    def emit(self, record):
        if "failed" in record.getMessage():
            self.entered.set()
            self.release.wait(10)


def test_get_status_answers_while_a_failure_is_being_logged():
    pool = DynamicCorePool(total_cores=2, total_memory_mb=10**6, max_jobs=2,
                           config={"enable_performance_metrics": "no",
                                   "enable_adaptive_parallelism": "no"})
    handler = _StallingLogHandler()
    pool_mod.logger.addHandler(handler)
    answered = []
    try:
        def boom(**_):
            raise RuntimeError("job failed fast")

        job = PoolJob(job_id="esd_T1", cores_min=1, cores_optimal=1, cores_max=1,
                      memory_mb=256, priority=JobPriority.NORMAL, execute_func=boom,
                      args=(), kwargs={})
        job.suppress_pool_logs = True
        pool.submit_job(job)
        assert handler.entered.wait(5), "the failure was never logged"
        # The completion thread is now stuck inside the log write.
        t = threading.Thread(target=lambda: answered.append(pool.get_status()), daemon=True)
        t.start()
        t.join(1.0)
        assert answered, "get_status blocked behind a log write under the pool lock"
        assert answered[0]["failed_jobs"] == 1
    finally:
        handler.release.set()
        pool_mod.logger.removeHandler(handler)
        pool.shutdown(wait=True)


def test_a_deferred_record_names_its_caller(caplog):
    """Records written after the lock keep the function and line of the call.

    Deferred records were re-logged at the flush, so every one of them
    named _deferring_logs as its function (review of the GJM fixes, N7).
    """
    def books_under_the_lock():
        with pool_mod._deferring_logs():
            pool_mod._pool_log(logging.WARNING, "deferred %s", "record")

    def logs_without_the_lock():
        pool_mod._pool_log(logging.WARNING, "direct record")

    with caplog.at_level(logging.WARNING, logger=pool_mod.logger.name):
        books_under_the_lock()
        logs_without_the_lock()
    by_message = {r.getMessage(): r for r in caplog.records}
    assert by_message["deferred record"].funcName == "books_under_the_lock"
    assert by_message["direct record"].funcName == "logs_without_the_lock"
    assert by_message["deferred record"].pathname == __file__
