"""Tests for the proactive SLURM job monitor.

Contract: opt-in (disabled by default → daemon refuses to run), the
watch loop is LLM-free, diagnosis is a single read-only turn that can be
disabled separately, findings round-trip for the dashboard banner, and
the PID lock prevents double daemons.  No SLURM and no LLM needed —
squeue/sacct and the engine are injectable.
"""

from __future__ import annotations

import json
import os
import time

import pytest

from delfin.agent import job_monitor as jm


_ON = {"agent": {"job_monitor": {"enabled": True}}}
_OFF = {"agent": {"job_monitor": {"enabled": False}}}


# ---------------------------------------------------------------------------
# Opt-in: default OFF, daemon refuses while disabled
# ---------------------------------------------------------------------------

def test_default_settings_disabled():
    from delfin.user_settings import DEFAULT_SETTINGS
    cfg = DEFAULT_SETTINGS["agent"]["job_monitor"]
    assert cfg["enabled"] is False          # token safety: explicit opt-in
    assert cfg["auto_diagnose"] is True
    assert cfg["interval_s"] >= 60
    # dedicated diagnosis provider/model configurable, empty = agent default
    assert cfg["provider"] == "" and cfg["model"] == ""


def test_run_loop_exits_immediately_when_disabled():
    assert jm.run_loop(settings=_OFF, max_iterations=99) == 0


def test_monitor_settings_reads_dedicated_model():
    cfg = jm.monitor_settings({"agent": {"job_monitor": {
        "enabled": True, "provider": "kit", "model": "azure.gpt-5-nano"}}})
    assert cfg["provider"] == "kit"
    assert cfg["model"] == "azure.gpt-5-nano"


# ---------------------------------------------------------------------------
# Watch list + LLM-free failure detection
# ---------------------------------------------------------------------------

def _fake_run(squeue: str = "", sacct: str = ""):
    def run(cmd):
        if cmd[0] == "squeue":
            return squeue
        if cmd[0] == "sacct":
            return sacct
        return ""
    return run


def test_watch_add_remove_roundtrip(tmp_path):
    wp = tmp_path / "watched.json"
    jm.add_watch("111", "/calc/a", path=wp)
    jm.add_watch("222", path=wp)
    assert set(jm.load_watched(wp)["jobs"]) == {"111", "222"}
    jm.remove_watch("111", path=wp)
    assert set(jm.load_watched(wp)["jobs"]) == {"222"}


def test_failed_job_produces_one_finding(tmp_path):
    wp = tmp_path / "watched.json"
    jm.add_watch("4976064", str(tmp_path), path=wp)
    run = _fake_run(sacct="4976064  FAILED\n")
    findings = jm.check_once(path=wp, run_fn=run)
    assert len(findings) == 1
    assert findings[0].job_id == "4976064"
    assert findings[0].state == "FAILED"
    # No duplicate alarm on the next poll (state already recorded).
    assert jm.check_once(path=wp, run_fn=run) == []


def test_running_and_completed_jobs_do_not_alert(tmp_path):
    wp = tmp_path / "watched.json"
    jm.add_watch("1", path=wp)
    jm.add_watch("2", path=wp)
    run = _fake_run(squeue="1 RUNNING\n", sacct="2  COMPLETED\n")
    assert jm.check_once(path=wp, run_fn=run) == []


def test_error_signature_scan_finds_the_reported_venv_case(tmp_path):
    err = tmp_path / "delfin_4976064.err"
    err.write_text(
        "slurm_script: line 287: /scratch/.../delfin_venv/bin/activate: "
        "No such file or directory\n"
    )
    labels = jm.scan_error_signatures(str(tmp_path))
    assert "venv-activation-failed" in labels


def test_signature_scan_handles_missing_folder():
    assert jm.scan_error_signatures("/does/not/exist") == []


# ---------------------------------------------------------------------------
# Agent-registered jobs (per-workspace watch list for the tool layer)
# ---------------------------------------------------------------------------

def _agent_watch_file(ws):
    return ws / ".delfin" / "agent_watched_jobs.json"


def test_register_agent_job_classifies_and_persists(tmp_path):
    e1 = jm.register_agent_job(tmp_path, "4976064", "opt freq run")
    e2 = jm.register_agent_job(tmp_path, "a1b2c3d4", "background xtb scan")
    assert e1["kind"] == "slurm"
    assert e2["kind"] == "bash"
    stored = jm.load_watched(_agent_watch_file(tmp_path))
    assert set(stored["jobs"]) == {"4976064", "a1b2c3d4"}
    assert stored["jobs"]["4976064"]["description"] == "opt freq run"
    assert stored["jobs"]["4976064"]["folder"] == str(tmp_path)


def test_check_agent_jobs_reports_slurm_completion_once(tmp_path):
    jm.register_agent_job(tmp_path, "111", "prod run")
    run = _fake_run(sacct="111  COMPLETED\n")
    done = jm.check_agent_jobs(tmp_path, run_fn=run)
    assert len(done) == 1
    assert done[0]["job_id"] == "111"
    assert done[0]["kind"] == "slurm"
    assert done[0]["ok"] is True and done[0]["state"] == "COMPLETED"
    # Exactly once — the entry is removed from the persistent watch file,
    # so even a fresh process after a restart reports nothing.
    assert jm.check_agent_jobs(tmp_path, run_fn=run) == []


def test_check_agent_jobs_failed_slurm_carries_signatures(tmp_path):
    (tmp_path / "delfin_222.err").write_text(
        "slurm_script: /x/delfin_venv/bin/activate: "
        "No such file or directory\n")
    jm.register_agent_job(tmp_path, "222", "prod run")
    done = jm.check_agent_jobs(tmp_path, run_fn=_fake_run(sacct="222  FAILED\n"))
    assert done[0]["ok"] is False and done[0]["state"] == "FAILED"
    assert "venv-activation-failed" in done[0]["signatures"]


def test_check_agent_jobs_running_slurm_not_reported(tmp_path):
    jm.register_agent_job(tmp_path, "333", "still running")
    run = _fake_run(squeue="333 RUNNING\n")
    assert jm.check_agent_jobs(tmp_path, run_fn=run) == []
    # Entry stays watched for the next check.
    assert "333" in jm.load_watched(_agent_watch_file(tmp_path))["jobs"]


def test_check_agent_jobs_bash_job_roundtrip(tmp_path, monkeypatch):
    from delfin.agent import bash_jobs as BJ
    monkeypatch.setattr(BJ, "_INDEX_PATH", tmp_path / "bash_jobs_index.json")
    ws = tmp_path / "ws"
    ws.mkdir()
    job = BJ.get_registry().start("echo done", cwd=str(ws), workspace=ws)
    jm.register_agent_job(ws, job.job_id, "quick check")
    deadline = time.monotonic() + 10
    while job.poll() is None and time.monotonic() < deadline:
        time.sleep(0.05)
    done = jm.check_agent_jobs(ws, run_fn=_fake_run())
    assert len(done) == 1
    assert done[0]["job_id"] == job.job_id
    assert done[0]["kind"] == "bash"
    assert done[0]["state"] == "FINISHED"
    assert done[0]["exit_code"] == 0 and done[0]["ok"] is True
    assert jm.check_agent_jobs(ws, run_fn=_fake_run()) == []


def test_check_agent_jobs_prunes_stale_entries(tmp_path):
    jm.register_agent_job(tmp_path, "444", "long forgotten")
    p = _agent_watch_file(tmp_path)
    data = jm.load_watched(p)
    data["jobs"]["444"]["added_at"] = time.time() - 8 * 24 * 3600
    jm.save_watched(data, p)
    assert jm.check_agent_jobs(tmp_path, run_fn=_fake_run()) == []
    assert jm.load_watched(p)["jobs"] == {}


# ---------------------------------------------------------------------------
# Findings log round-trip (dashboard banner source)
# ---------------------------------------------------------------------------

def test_findings_roundtrip_and_since_filter(tmp_path):
    fp = tmp_path / "findings.jsonl"
    f1 = jm.Finding("1", "/a", "FAILED", ts=100.0)
    f2 = jm.Finding("2", "/b", "TIMEOUT", ts=200.0)
    jm.record_finding(f1, path=fp)
    jm.record_finding(f2, path=fp)
    assert len(jm.load_findings(path=fp)) == 2
    newer = jm.load_findings(since=150.0, path=fp)
    assert [r["job_id"] for r in newer] == ["2"]


# ---------------------------------------------------------------------------
# Diagnosis: injectable engine, read-only, separately disableable
# ---------------------------------------------------------------------------

def test_auto_diagnose_off_spends_zero_tokens():
    calls = []
    f = jm.diagnose_finding(
        jm.Finding("1", "/x", "FAILED"),
        settings={"agent": {"job_monitor": {"enabled": True,
                                             "auto_diagnose": False}}},
        engine_factory=lambda *a, **k: calls.append(1),
    )
    assert calls == []                      # engine never built
    assert "no LLM" in f.summary


def test_diagnosis_uses_engine_and_records_summary(monkeypatch):
    class _FakeEngine:
        def stream_response(self, *, user_message, on_token, **kw):
            assert "READ-ONLY" in user_message
            on_token("Ursache: venv-Tarball nicht entpackt. Fix: …")

    saved = {}
    monkeypatch.setattr(
        "delfin.agent.session_store.save_session",
        lambda sid, **kw: saved.update({"sid": sid, **kw}),
    )
    f = jm.diagnose_finding(
        jm.Finding("4976064", "/calc/test", "FAILED",
                   signatures=["venv-activation-failed"]),
        settings=_ON,
        engine_factory=lambda folder, settings: _FakeEngine(),
    )
    assert "venv-Tarball" in f.summary
    assert f.diagnosis_session.startswith("monitor-4976064-")
    assert saved["sid"] == f.diagnosis_session
    assert "🚨" in saved.get("title", "")
    # Resumable with its context: the engine's history holds the diagnosis
    # (the prompt marked as the monitor's own), in the job's folder.
    from delfin.agent.harness_rows import is_harness_row
    rows = saved["engine_messages"]
    assert [r["role"] for r in rows] == ["user", "assistant"]
    assert is_harness_row(rows[0]) and "READ-ONLY" in rows[0]["content"]
    assert "venv-Tarball" in rows[1]["content"]
    assert saved["workspace"] == "/calc/test"


def test_diagnosis_attaches_fix_assessment_zero_tokens(monkeypatch, tmp_path):
    # An OOM kill (no ORCA error in output) with a real CONTROL.txt ->
    # the finding carries a prepared one-click memory fix, even with
    # auto_diagnose OFF (LLM-free).
    (tmp_path / "CONTROL.txt").write_text("PAL=40\nmaxcore=9000\n")
    f = jm.diagnose_finding(
        jm.Finding("555", str(tmp_path), "FAILED",
                   signatures=["out-of-memory"]),
        settings={"agent": {"job_monitor": {"enabled": True,
                                             "auto_diagnose": False}}},
        engine_factory=lambda *a, **k: (_ for _ in ()).throw(
            AssertionError("engine must not be built when auto_diagnose off")),
    )
    assert f.fix.get("fix_class") == "slurm_resource"
    assert f.fix.get("one_click") is True
    assert f.fix["fix"]["control_new"] == "maxcore=13500"


def test_diagnosis_failure_is_contained(monkeypatch):
    # Isolate the session store — without this the test writes a REAL
    # "🚨 Job 9 failed" session into the user's ~/.delfin/agent_sessions
    # (which confused a live user once).
    monkeypatch.setattr(
        "delfin.agent.session_store.save_session",
        lambda sid, **kw: None,
    )

    def _boom(folder, settings):
        raise RuntimeError("no api key")
    f = jm.diagnose_finding(jm.Finding("9", "/x", "FAILED"),
                            settings=_ON, engine_factory=_boom)
    assert "diagnosis failed" in f.summary   # never raises


# ---------------------------------------------------------------------------
# PID lock: single instance
# ---------------------------------------------------------------------------

def test_pid_lock_blocks_second_instance(tmp_path):
    pp = tmp_path / "monitor.pid"
    assert jm.acquire_pid_lock(pp) is True          # we own it
    # The record names this process's own life (pid + start + host).
    assert json.loads(pp.read_text())["pid"] == os.getpid()
    assert jm.acquire_pid_lock(pp) is False         # same live pid → blocked
    jm.release_pid_lock(pp)
    assert not pp.exists()


def test_stale_pid_is_reclaimed(tmp_path):
    pp = tmp_path / "monitor.pid"
    pp.write_text("999999999")                       # definitely dead
    assert jm.acquire_pid_lock(pp) is True
    jm.release_pid_lock(pp)


# ---------------------------------------------------------------------------
# Job-kind classification must not depend on the id's shape
# ---------------------------------------------------------------------------


def test_all_digit_bash_job_is_not_mistaken_for_slurm(tmp_path, monkeypatch):
    """~2 % of 8-hex-char ids are all digits. Classifying by shape filed
    those as SLURM jobs, so their completion was polled via squeue/sacct
    forever and never reported (CI flake 2026-07-29, one run in ~43)."""
    from delfin.agent import bash_jobs as BJ
    monkeypatch.setattr(BJ, "_INDEX_PATH", tmp_path / "bash_jobs_index.json")
    ws = tmp_path / "ws"
    ws.mkdir()
    job = BJ.get_registry().start("echo done", cwd=str(ws), workspace=ws)
    # Force the pathological shape for this job.
    digit_id = "48153092"
    with BJ.get_registry()._lock:
        BJ.get_registry()._jobs[digit_id] = job

    entry = jm.register_agent_job(ws, digit_id, "digit-shaped bash job")
    assert entry["kind"] == "bash"

    deadline = time.monotonic() + 10
    while job.poll() is None and time.monotonic() < deadline:
        time.sleep(0.05)
    done = jm.check_agent_jobs(ws, run_fn=_fake_run())
    assert [d["job_id"] for d in done] == [digit_id]
    assert done[0]["kind"] == "bash" and done[0]["ok"] is True


def test_unknown_numeric_id_still_counts_as_slurm(tmp_path):
    entry = jm.register_agent_job(tmp_path, "4646143", "a real slurm job")
    assert entry["kind"] == "slurm"


def test_generated_bash_job_ids_are_never_all_digits():
    from delfin.agent import bash_jobs as BJ
    reg = BJ.get_registry()
    for _ in range(200):
        assert not reg._new_job_id().isdigit()
