"""The pool writes down what it did, so a stall can be recognised afterwards.

Before, the metrics knew per job type only a duration counted from the core
reservation; no wait, no queue length, no CPU time, no time stamps -- and a
new ``performance_metrics_<ts>.txt`` in the current directory at every
``wait_for_completion``. A stalled run (/home hanging, SIGSTOP, overbooking)
could not be told from slow computing (audit GJM 2026-12-26, M8).

Now each run writes one event log (``pool_events_<stamp>.jsonl``) and one
summary in its run directory: per job the wait, start, end, cores, CPU time
and queue length, and a heartbeat with the efficiency of the held cores.
"""

from __future__ import annotations

import json
import logging
import threading
import time

from delfin.workflows.scheduling import pool as pool_mod
from delfin.workflows.scheduling.pool import DynamicCorePool, JobPriority, PoolJob


def _m8_pool(run_dir, cores=2, max_jobs=2):
    return DynamicCorePool(total_cores=cores, total_memory_mb=10**6, max_jobs=max_jobs,
                           config={"enable_performance_metrics": "yes",
                                   "enable_adaptive_parallelism": "no"},
                           metrics_dir=run_dir)


def _m8_job(job_id, cores, func):
    job = PoolJob(job_id=job_id, cores_min=cores, cores_optimal=cores, cores_max=cores,
                  memory_mb=256, priority=JobPriority.NORMAL, execute_func=func,
                  args=(), kwargs={})
    job.suppress_pool_logs = True
    return job


def _m8_events(run_dir):
    files = sorted(run_dir.glob("pool_events_*.jsonl"))
    assert len(files) == 1, files
    return [json.loads(line) for line in files[0].read_text().splitlines()]


def test_events_carry_wait_time_cores_and_cpu(tmp_path, monkeypatch):
    elsewhere = tmp_path / "cwd"
    elsewhere.mkdir()
    monkeypatch.chdir(elsewhere)
    run_dir = tmp_path / "run"
    run_dir.mkdir()
    pool = _m8_pool(run_dir)
    first_running = threading.Event()

    def busy_first(**_):
        first_running.set()
        end = time.monotonic() + 0.4
        while time.monotonic() < end:
            pass

    try:
        pool.submit_job(_m8_job("first", 2, busy_first))
        assert first_running.wait(5)
        pool.submit_job(_m8_job("second", 2, lambda **_: None))   # waits for the cores
        assert pool.wait_for_completion(timeout=10)
        assert pool.wait_for_completion(timeout=10)               # a second wait ...
    finally:
        pool.shutdown(wait=True)

    events = _m8_events(run_dir)
    kinds = [e["event"] for e in events]
    assert kinds.count("submit") == 2 and kinds.count("start") == 2 and kinds.count("end") == 2
    assert kinds[-1] == "shutdown"
    start = {e["job_id"]: e for e in events if e["event"] == "start"}
    end = {e["job_id"]: e for e in events if e["event"] == "end"}
    submit = {e["job_id"]: e for e in events if e["event"] == "submit"}
    assert start["second"]["wait_s"] >= 0.3          # it waited for "first"
    assert start["second"]["cores"] == 2
    assert submit["second"]["queue_len"] >= 1
    assert end["first"]["status"] == "completed"
    assert end["first"]["thread_cpu_s"] >= 0.2       # the busy loop's own CPU
    assert end["first"]["run_s"] >= 0.4
    for e in events:
        assert isinstance(e["t"], float)
    # ... one summary per run, in the run directory, none in the CWD.
    assert len(list(run_dir.glob("performance_metrics_*.txt"))) == 1
    assert list(elsewhere.iterdir()) == []
    summary = next(run_dir.glob("performance_metrics_*.txt")).read_text()
    assert "Wait for cores:" in summary and "Peak cores held:  2/2" in summary


def test_a_failed_job_ends_failed_in_the_event_log(tmp_path):
    pool = _m8_pool(tmp_path)
    try:
        def boom(**_):
            raise ValueError("bad input")

        pool.submit_job(_m8_job("broken", 1, boom))
        pool.wait_for_completion(timeout=5)
    finally:
        pool.shutdown(wait=True)
    end = [e for e in _m8_events(tmp_path) if e["event"] == "end"]
    assert end[0]["status"] == "failed" and end[0]["error"] == "ValueError"


def test_heartbeat_reports_low_efficiency_for_a_sleeping_job(tmp_path, monkeypatch, caplog):
    from delfin.workflows.scheduling import pool_metrics

    cpu = iter([100.0] + [100.0] * 1000)                 # no CPU used at all
    monkeypatch.setattr(pool_metrics, "tree_cpu_seconds", lambda *a, **k: next(cpu))
    monkeypatch.setattr(DynamicCorePool, "HEARTBEAT_S", 0.0)
    pool = _m8_pool(tmp_path)
    hold = threading.Event()
    try:
        pool.submit_job(_m8_job("stalled", 2, lambda **_: hold.wait(10)))
        end = time.monotonic() + 3
        while "stalled" not in pool._running_jobs and time.monotonic() < end:
            time.sleep(0.01)
        time.sleep(0.05)
        with caplog.at_level(logging.WARNING, logger=pool_mod.logger.name):
            pool._heartbeat()
    finally:
        hold.set()
        pool.shutdown(wait=True)
    beats = [e for e in _m8_events(tmp_path) if e["event"] == "heartbeat"]
    held = [b for b in beats if b["cores_held"] == 2]
    assert held, f"no heartbeat while the job held its cores: {beats}"
    assert held[-1]["efficiency"] == 0.0
    assert held[-1]["running"] == 1
    assert any("stall" in r.getMessage() for r in caplog.records)


def test_the_global_manager_writes_the_metrics_into_the_run_directory(tmp_path, monkeypatch):
    for name in ("DELFIN_DISABLE_STDIN_MONITOR", "DELFIN_DISABLE_SIGINT_WATCHDOG",
                 "DELFIN_DISABLE_WAKEUP_FD"):
        monkeypatch.setenv(name, "1")
    monkeypatch.chdir(tmp_path)
    from delfin.workflows.scheduling.manager import GlobalJobManager
    GlobalJobManager.reset()
    try:
        mgr = GlobalJobManager()
        mgr.initialize({"PAL": 2, "maxcore": 256, "pal_jobs": 2,
                        "enable_adaptive_parallelism": "no"})
        mgr.pool.submit_job(_m8_job("one", 1, lambda **_: None))
        mgr.pool.wait_for_completion(timeout=5)
    finally:
        GlobalJobManager.reset()
    assert len(list(tmp_path.glob("pool_events_*.jsonl"))) == 1
    assert len(list(tmp_path.glob("performance_metrics_*.txt"))) == 1


def test_short_jobs_do_not_walk_proc_per_job(tmp_path, monkeypatch):
    """Per job only cheap clocks; the process tree is read by the heartbeat.

    With the executor as wide as the cores, hundreds of short xtb jobs
    would each walk /proc/self/task/*/children twice (review of the GJM
    fixes, 2026-12-27, D).
    """
    from delfin.workflows.scheduling import pool_metrics

    pool = _m8_pool(tmp_path, cores=4, max_jobs=4)
    reads = []
    monkeypatch.setattr(pool_metrics, "tree_cpu_seconds",
                        lambda *a, **k: reads.append(1) or 0.0)
    try:
        ids = [pool.submit_job(_m8_job(f"short_{i}", 1, lambda **_: None)) for i in range(50)]
        assert pool.wait_for_completion(timeout=20, job_ids=ids)
    finally:
        pool.shutdown(wait=True)
    ends = [e for e in _m8_events(tmp_path) if e["event"] == "end"]
    assert len(ends) == 50
    assert len(reads) <= 2, f"{len(reads)} process-tree reads for 50 jobs"
