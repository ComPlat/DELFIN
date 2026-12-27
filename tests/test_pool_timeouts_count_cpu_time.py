"""Job timeouts: off unless asked for, chosen by declared kind, counted in CPU time.

Before (audit GJM 2026-12-26, H2): a config without ``enable_job_timeouts``
switched the wall-clock kill on (GUPPY and the dashboard build minimal
configs); the limit was guessed from the job id ('sp' is in
'esd_phosp_T1_S0', so a phosphorescence rate job got the 3 h single-point
limit); the clock was the wall clock, so a /home stall, an overbooked node
or SIGSTOP killed healthy jobs; and a pool reused by a later run kept the
first run's kill policy.

User decision (2026-12-26, "Aus + CPU-Zeit"): missing key = off; the kind
is declared at submission; where timeouts are on they count the CPU time of
the job's processes, with a generous wall-clock backstop.

Nothing is signalled here: the kill is replaced by a recorder; the CPU
test starts and stops its own ``yes`` and ``sleep`` processes.
"""

from __future__ import annotations

import logging
import signal
import subprocess
import time

import pytest

from delfin.workflows.scheduling import pool as pool_mod
from delfin.workflows.scheduling.pool import DynamicCorePool, JobPriority, PoolJob

HOUR = 3600.0


def _h2_pool(monkeypatch, **config):
    base = {"enable_performance_metrics": "no", "enable_adaptive_parallelism": "no"}
    base.update(config)
    pool = DynamicCorePool(total_cores=4, total_memory_mb=10**6, max_jobs=2, config=base)
    killed = []
    monkeypatch.setattr(pool, "_terminate_stuck_job",
                        lambda job_id, job, force=False: killed.append((job_id, force)))
    return pool, killed


def _h2_running(pool, job_id, wall_s, cores=2, **fields):
    job = PoolJob(job_id=job_id, cores_min=cores, cores_optimal=cores, cores_max=cores,
                  memory_mb=100, priority=JobPriority.NORMAL, execute_func=lambda **_: None,
                  args=(), kwargs={})
    job.allocated_cores = cores
    job.actual_start_time = time.time() - wall_s
    for name, value in fields.items():
        setattr(job, name, value)
    with pool._lock:
        pool._running_jobs[job_id] = job
    return job


def _h2_check(pool):
    with pool._lock:
        pool._detect_stuck_jobs()


def test_missing_key_means_no_timeout(monkeypatch):
    pool, killed = _h2_pool(monkeypatch)          # no enable_job_timeouts at all
    try:
        _h2_running(pool, "guppy_xtb_7", wall_s=500 * HOUR)
        _h2_check(pool)
        assert pool.enable_job_timeouts is False
        assert killed == []
    finally:
        with pool._lock:
            pool._running_jobs.clear()
        pool.shutdown(wait=True)


def test_phosp_is_not_a_single_point(monkeypatch):
    pool, _ = _h2_pool(monkeypatch, enable_job_timeouts="yes")
    try:
        phosp = _h2_running(pool, "esd_phosp_T1_S0", wall_s=0)
        opt_in_name = _h2_running(pool, "trunk_03_opt_freq", wall_s=0)
        declared_sp = _h2_running(pool, "anything", wall_s=0, kind="sp")
        declared_opt = _h2_running(pool, "x", wall_s=0, kind="opt")
        declared_freq = _h2_running(pool, "y", wall_s=0, kind="freq")
        assert pool._get_job_timeout(phosp) == 36 * HOUR   # the largest limit, never the sp one
        assert pool._get_job_timeout(opt_in_name) == 36 * HOUR
        assert pool._get_job_timeout(declared_sp) == pool.sp_timeout
        assert pool._get_job_timeout(declared_opt) == pool.opt_timeout
        assert pool._get_job_timeout(declared_freq) == pool.frequency_timeout
    finally:
        with pool._lock:
            pool._running_jobs.clear()
        pool.shutdown(wait=True)


def test_a_waiting_job_is_not_killed_by_the_wall_clock(monkeypatch):
    pool, killed = _h2_pool(monkeypatch, enable_job_timeouts="yes", sp_timeout_hours=1,
                            job_timeout_hours=1)
    try:
        # 2 h on the wall clock, but only a minute of CPU on its 2 cores:
        # /home hung, or the process was stopped.
        _h2_running(pool, "stalled", wall_s=2 * HOUR, kind="sp", cpu_clock_s=60.0)
        _h2_check(pool)
        assert killed == []
    finally:
        with pool._lock:
            pool._running_jobs.clear()
        pool.shutdown(wait=True)


def test_a_job_past_its_cpu_limit_is_stopped(monkeypatch):
    pool, killed = _h2_pool(monkeypatch, enable_job_timeouts="yes", sp_timeout_hours=1)
    try:
        # 1.5 h of CPU per core in 1.6 h: it computed, and past its limit.
        _h2_running(pool, "long_sp", wall_s=1.6 * HOUR, kind="sp", cpu_clock_s=2 * 1.5 * HOUR)
        _h2_check(pool)
        assert killed == [("long_sp", False)]
    finally:
        with pool._lock:
            pool._running_jobs.clear()
        pool.shutdown(wait=True)


def test_the_wall_clock_backstop_stops_a_job_blocked_for_good(monkeypatch):
    pool, killed = _h2_pool(monkeypatch, enable_job_timeouts="yes", sp_timeout_hours=1)
    factor = DynamicCorePool.WALL_BACKSTOP_FACTOR
    try:
        _h2_running(pool, "below", wall_s=(factor - 0.5) * HOUR, kind="sp", cpu_clock_s=1.0)
        _h2_running(pool, "no_reading", wall_s=(factor - 0.5) * HOUR, kind="sp")
        _h2_check(pool)
        assert killed == []
        _h2_running(pool, "blocked", wall_s=(factor + 0.5) * HOUR, kind="sp", cpu_clock_s=1.0)
        _h2_check(pool)
        assert killed == [("blocked", False)]
    finally:
        with pool._lock:
            pool._running_jobs.clear()
        pool.shutdown(wait=True)


def test_the_cpu_clock_counts_a_busy_process_and_not_a_stopped_one(monkeypatch):
    pool, _ = _h2_pool(monkeypatch, enable_job_timeouts="yes")
    busy = subprocess.Popen(["yes"], stdout=subprocess.DEVNULL)
    idle = subprocess.Popen(["yes"], stdout=subprocess.DEVNULL)
    idle.send_signal(signal.SIGSTOP)                     # stopped, like a SIGSTOP'd ORCA
    try:
        busy_job = _h2_running(pool, "busy", wall_s=0)
        idle_job = _h2_running(pool, "idle", wall_s=0)
        pool.note_job_process("busy", busy.pid)
        pool.note_job_process("idle", idle.pid)
        pool.note_job_process("not_running", busy.pid)   # no such job: ignored
        time.sleep(0.6)
        pool._sample_job_cpu_clocks()
        assert busy_job.cpu_clock_s is not None and busy_job.cpu_clock_s >= 0.2
        assert idle_job.cpu_clock_s is not None and idle_job.cpu_clock_s < 0.1
        first = busy_job.cpu_clock_s
        busy.kill()
        busy.wait(5)
        pool._sample_job_cpu_clocks()                    # gone: its last reading stays
        assert busy_job.cpu_clock_s == pytest.approx(first)
    finally:
        for proc in (busy, idle):
            if proc.poll() is None:
                proc.kill()
                proc.wait(5)
        with pool._lock:
            pool._running_jobs.clear()
        pool.shutdown(wait=True)


def test_a_subprocess_registered_by_a_job_thread_counts_for_that_job(monkeypatch):
    for name in ("DELFIN_DISABLE_STDIN_MONITOR", "DELFIN_DISABLE_SIGINT_WATCHDOG",
                 "DELFIN_DISABLE_WAKEUP_FD"):
        monkeypatch.setenv(name, "1")
    from delfin.workflows.scheduling.manager import GlobalJobManager
    GlobalJobManager.reset()
    proc = subprocess.Popen(["sleep", "30"])
    try:
        mgr = GlobalJobManager()
        mgr.initialize({"PAL": 2, "maxcore": 256, "pal_jobs": 2,
                        "enable_performance_metrics": "no"})
        seen = {}

        def job_body(**_):
            token = mgr.register_subprocess(proc, label="fake orca")
            with mgr.pool._lock:
                seen["pids"] = list(mgr.pool._running_jobs["orca_job"].process_ids)
            mgr.unregister_subprocess(token)

        mgr.pool.submit_job(PoolJob(job_id="orca_job", cores_min=1, cores_optimal=1,
                                    cores_max=1, memory_mb=100, priority=JobPriority.NORMAL,
                                    execute_func=job_body, args=(), kwargs={}))
        assert mgr.pool.wait_for_completion(timeout=10)
        assert [pid for pid, _ in seen["pids"]] == [proc.pid]
    finally:
        proc.kill()
        proc.wait(5)
        GlobalJobManager.reset()


def test_reused_pool_takes_the_new_timeout_settings(monkeypatch):
    for name in ("DELFIN_DISABLE_STDIN_MONITOR", "DELFIN_DISABLE_SIGINT_WATCHDOG",
                 "DELFIN_DISABLE_WAKEUP_FD"):
        monkeypatch.setenv(name, "1")
    from delfin.workflows.scheduling.manager import GlobalJobManager
    GlobalJobManager.reset()
    try:
        mgr = GlobalJobManager()
        # First initialize in the process: a minimal config (GUPPY-like).
        mgr.initialize({"PAL": 2, "maxcore": 256, "pal_jobs": 2,
                        "enable_performance_metrics": "no"})
        first_pool = mgr.pool
        assert first_pool.enable_job_timeouts is False
        # The real run, same resources: its CONTROL decides the kill policy.
        mgr.initialize({"PAL": 2, "maxcore": 256, "pal_jobs": 2,
                        "enable_performance_metrics": "no",
                        "enable_job_timeouts": "yes", "sp_timeout_hours": 2})
        assert mgr.pool is first_pool
        assert mgr.pool.enable_job_timeouts is True
        assert mgr.pool.sp_timeout == 2 * HOUR
    finally:
        GlobalJobManager.reset()


def test_the_classic_workflow_hands_the_declared_kind_to_the_pool(monkeypatch):
    for name in ("DELFIN_DISABLE_STDIN_MONITOR", "DELFIN_DISABLE_SIGINT_WATCHDOG",
                 "DELFIN_DISABLE_WAKEUP_FD"):
        monkeypatch.setenv(name, "1")
    import threading
    from delfin.workflows.engine.classic import WorkflowJob, _WorkflowManager
    from delfin.workflows.scheduling.manager import GlobalJobManager
    GlobalJobManager.reset()
    try:
        GlobalJobManager().initialize({"PAL": 2, "maxcore": 256, "pal_jobs": 2,
                                       "enable_performance_metrics": "no"})
        wm = _WorkflowManager({"PAL": 2, "maxcore": 256}, label="h2")
        kinds = {}
        real_submit = wm.pool.submit_job

        def submit_and_note(job):
            kinds[job.job_id] = job.kind
            return real_submit(job)

        wm.pool.submit_job = submit_and_note
        wm.add_job(WorkflowJob(job_id="esd_phosp_T1_S0", work=lambda cores: None,
                               description="phosphorescence", cores_min=1, cores_optimal=1,
                               cores_max=1))
        wm.add_job(WorkflowJob(job_id="freq_job", work=lambda cores: None, description="f",
                               cores_min=1, cores_optimal=1, cores_max=1, kind="freq"))
        t = threading.Thread(target=wm.run, daemon=True)
        t.start()
        t.join(10)
        assert not t.is_alive()
        assert kinds == {"esd_phosp_T1_S0": None, "freq_job": "freq"}
    finally:
        GlobalJobManager.reset()


def test_a_job_without_a_kind_gets_the_largest_limit(monkeypatch):
    """No kind: never stopped earlier than under any limit that could apply (E1).

    With opt_timeout_hours=48 and job_timeout_hours=36, an optimisation that
    declares no kind must not be cut at 36 h: before the kinds, the old name
    guess gave it 48 h, and it finished.
    """
    pool, killed = _h2_pool(monkeypatch, enable_job_timeouts="yes", opt_timeout_hours=48,
                            job_timeout_hours=36)
    try:
        undeclared = _h2_running(pool, "trunk_02_opt", wall_s=41 * HOUR,
                                 cpu_clock_s=2 * 40 * HOUR)   # 40 h CPU per core
        assert pool._get_job_timeout(undeclared) == 48 * HOUR
        _h2_check(pool)
        assert killed == []
    finally:
        with pool._lock:
            pool._running_jobs.clear()
        pool.shutdown(wait=True)


def test_fractional_hours_are_kept(monkeypatch):
    pool, _ = _h2_pool(monkeypatch, enable_job_timeouts="yes", sp_timeout_hours="1.5")
    try:
        assert pool.sp_timeout == 1.5 * HOUR
    finally:
        pool.shutdown(wait=True)


def test_a_later_run_without_the_keys_does_not_inherit_an_earlier_yes(monkeypatch):
    """Each initialize() states the whole kill policy (E3).

    A run with enable_job_timeouts=yes and sp_timeout_hours=1, then a run in
    the same process (same resources, so the pool is reused) whose config
    names neither key: timeouts are off again and the limits are back at
    their defaults.
    """
    for name in ("DELFIN_DISABLE_STDIN_MONITOR", "DELFIN_DISABLE_SIGINT_WATCHDOG",
                 "DELFIN_DISABLE_WAKEUP_FD"):
        monkeypatch.setenv(name, "1")
    from delfin.workflows.scheduling.manager import GlobalJobManager
    GlobalJobManager.reset()
    try:
        mgr = GlobalJobManager()
        mgr.initialize({"PAL": 2, "maxcore": 256, "pal_jobs": 2,
                        "enable_performance_metrics": "no",
                        "enable_job_timeouts": "yes", "sp_timeout_hours": 1})
        pool = mgr.pool
        assert pool.enable_job_timeouts is True and pool.sp_timeout == 1 * HOUR
        mgr.initialize({"PAL": 2, "maxcore": 256, "pal_jobs": 2,
                        "enable_performance_metrics": "no"})
        assert mgr.pool is pool
        assert pool.enable_job_timeouts is False
        assert pool.sp_timeout == 3 * HOUR   # the CONTROL template value
    finally:
        GlobalJobManager.reset()


@pytest.mark.parametrize("bad", ["nan", "inf", "-inf", 0, -2, "", "ten"])
def test_a_limit_that_is_no_positive_number_falls_back_to_the_default(monkeypatch, caplog, bad):
    """nan, inf and values <= 0 are ignored with a warning (re-review, E).

    float('nan') parsed fine; as the first argument of max() it made the
    undeclared jobs' limit nan, and every comparison with nan is false:
    timeouts silently off. 0 or a negative value stopped every job at once.
    """
    with caplog.at_level(logging.WARNING):
        pool, _ = _h2_pool(monkeypatch, enable_job_timeouts="yes", job_timeout_hours=bad)
    try:
        assert pool.job_timeout_default == 36 * HOUR
        undeclared = _h2_running(pool, "anything", wall_s=0)
        assert pool._get_job_timeout(undeclared) == 36 * HOUR
        assert any("job_timeout_hours" in r.getMessage() for r in caplog.records)
    finally:
        with pool._lock:
            pool._running_jobs.clear()
        pool.shutdown(wait=True)


def test_the_fallbacks_are_the_values_the_control_help_names(monkeypatch):
    """A config without the keys runs with the CONTROL template's limits.

    The pool fell back to 24/12/36/6 h while the template, the manual and
    the CONTROL key help say 36/14/36/3 h (re-review, E).
    """
    from delfin.common.control_advisory_keys import ADVISORY_KEYS

    named = {row[0]: row[2] for row in ADVISORY_KEYS}
    pool, _ = _h2_pool(monkeypatch)
    try:
        for key, attr, _default in pool._TIMEOUT_KEYS:
            assert getattr(pool, attr) == float(named[key]) * HOUR, key
    finally:
        pool.shutdown(wait=True)
