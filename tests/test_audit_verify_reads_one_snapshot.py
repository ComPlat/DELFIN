"""`audit verify` reads one snapshot: a live appender is never tampering.

The defect (outage 2026-12-18): under about 100 concurrent swarm agents,
unattended starts were refused at random with "audit log: 2 problem(s) ...
(line N: head; line N: anchor)", N the LAST record, and the same verify a
few seconds later called the log intact. ``_scan`` read the log bytes, then
the ``.head`` file, then the trust-store anchor without the flock on
``<log>.lock`` that ``_append_chained`` holds while it writes all three. An
append landing between those reads leaves the head and anchor describing
bytes the reader did not read.

The fix pinned here: under the append's lock (shared), the reader takes the
log's size, head, anchor and checkpoint, releases the lock, and verifies
bytes ``[0:size]`` against them. Appends only add after ``size``.

RED on the base, each for the reason named:
* N=200 full and N=200 bounded verifies under a live appender report false
  ``head``/``anchor`` problems;
* a lock held past the deadline is reported intact (``ok`` True);
* the posture layer with the lock held says ACTIVE.

Controls (green on both): an edited line and a cut tail are still found.
"""
from __future__ import annotations

import subprocess
import sys
import time
from pathlib import Path

import pytest

from conftest import child_env

from delfin.agent import audit_log as AL

ROOT = Path(__file__).resolve().parents[1]
N_VERIFIES = 200

_APPENDER = r"""
import sys
from pathlib import Path
from delfin.agent import audit_log as AL
log, stop = Path(sys.argv[1]), Path(sys.argv[2])
i = 0
print("go", flush=True)
while not stop.exists():
    AL.append(AL.make_record(tool="bash", decision="auto",
                             command="echo %d" % i), log_path=log)
    i += 1
"""

_HOLDER = r"""
import fcntl, sys, time
fd = open(sys.argv[1] + ".lock", "a+")
fcntl.flock(fd.fileno(), fcntl.LOCK_EX)
print("held", flush=True)
time.sleep(float(sys.argv[2]))
"""


@pytest.fixture
def home(tmp_path, monkeypatch):
    """One private HOME for this process and every child: the trust store
    (and so the account key that signs records and anchors) is shared by
    the appender and the verifier, and the real home is never touched."""
    from delfin.agent import trust_store
    env = child_env(tmp_path)
    home = Path(env["HOME"])
    (home / ".delfin").mkdir(parents=True, exist_ok=True)
    monkeypatch.setenv("HOME", str(home))
    monkeypatch.delenv("DELFIN_AGENT_SESSION", raising=False)
    monkeypatch.setattr(trust_store, "store_dir",
                        lambda: home / ".delfin" / "trust_store")
    trust_store.forget_cached_keys()
    yield env
    trust_store.forget_cached_keys()


def _log(tmp_path: Path, n: int = 20) -> Path:
    path = tmp_path / "state" / "audit.log"
    path.parent.mkdir(parents=True, exist_ok=True)
    for i in range(n):
        AL.append(AL.make_record(tool="bash", decision="auto",
                                 command=f"warm {i}"), log_path=path)
    return path


def _end_marker_problems(log: Path, env: dict, tmp_path: Path, *,
                         bounded: bool) -> tuple[int, int, int]:
    """(false head/anchor problems, verifies, records the appender added)."""
    stop = tmp_path / f"stop-{bounded}"
    before = AL.verify(log)["records"]
    child = subprocess.Popen(
        [sys.executable, "-c", _APPENDER, str(log), str(stop)],
        env=env, cwd=str(ROOT), stdout=subprocess.PIPE, text=True)
    false = 0
    try:
        assert child.stdout.readline().strip() == "go"
        time.sleep(0.2)           # the appender is past its imports
        for _ in range(N_VERIFIES):
            rep = AL.verify(log, bounded=bounded)
            assert not rep.get("busy"), rep["notes"]
            false += sum(p["kind"] in ("head", "anchor")
                         for p in rep["problems"])
    finally:
        stop.touch()
        child.wait(timeout=60)
    after = AL.verify(log)
    assert after["ok"], after["problems"]
    return false, N_VERIFIES, after["records"] - before


@pytest.mark.parametrize("bounded", [False, True], ids=["full", "bounded"])
@pytest.mark.person_side
def test_a_live_appender_never_reads_as_a_cut_tail(home, tmp_path, bounded):
    log = _log(tmp_path)
    false, runs, added = _end_marker_problems(log, home, tmp_path,
                                              bounded=bounded)
    print(f"\n{'bounded' if bounded else 'full'}: {false} false head/anchor "
          f"problem(s) in {runs} verifies; appender added {added} records")
    assert added > 0, "the appender wrote nothing while verify ran"
    assert false == 0, (f"{false} false head/anchor problem(s) in {runs} "
                        "verifies of an untouched log under a live appender")


# ---------------------------------------------------------------------------
# Controls: a real edit and a real cut are still found
# ---------------------------------------------------------------------------

def test_an_edited_line_is_still_found(home, tmp_path):
    log = _log(tmp_path, 5)
    data = log.read_bytes()
    log.write_bytes(data.replace(b"warm 2", b"warm 9", 1))
    kinds = {p["kind"] for p in AL.verify(log)["problems"]}
    assert kinds & {"chain", "mac"}, kinds


def test_a_cut_tail_is_still_found(home, tmp_path):
    log = _log(tmp_path, 5)
    lines = log.read_bytes().splitlines(keepends=True)
    log.write_bytes(b"".join(lines[:-1]))
    rep = AL.verify(log)
    kinds = {p["kind"] for p in rep["problems"]}
    assert kinds & {"head", "anchor"}, kinds
    assert not rep.get("busy")


# ---------------------------------------------------------------------------
# A held lock is busy: never intact, never tampered
# ---------------------------------------------------------------------------

def _hold(log: Path, env: dict, seconds: float) -> subprocess.Popen:
    child = subprocess.Popen([sys.executable, "-c", _HOLDER, str(log),
                              str(seconds)], env=env, stdout=subprocess.PIPE,
                             text=True)
    assert child.stdout.readline().strip() == "held"
    return child


def test_a_held_lock_is_busy_not_intact(home, tmp_path, monkeypatch):
    from delfin.agent import audit_snapshot
    monkeypatch.setattr(audit_snapshot, "READ_LOCK_TIMEOUT_S", 0.2)
    log = _log(tmp_path, 3)
    holder = _hold(log, home, 3.0)
    try:
        reps = [AL.verify(log), AL.verify(log, bounded=True)]
    finally:
        holder.kill()
        holder.wait(timeout=10)
    for rep in reps:
        assert rep.get("busy") is True, rep
        assert rep["ok"] is False, "a held lock was reported intact"
        assert rep["problems"] == [], "busy was reported as a tamper finding"
    assert "busy" in AL.format_verify(reps[:1])
    assert "NOT intact" not in AL.format_verify(reps[:1])
    # Released: the same log is intact again.
    assert AL.verify(log)["ok"] is True


def test_the_posture_retries_once_then_refuses_as_busy(home, tmp_path,
                                                       monkeypatch):
    from delfin.agent import audit_snapshot, security_posture as SP
    monkeypatch.setattr(audit_snapshot, "READ_LOCK_TIMEOUT_S", 0.2)
    monkeypatch.setattr(SP, "_BUSY_RETRY_S", 0.0, raising=False)
    log = _log(tmp_path, 3)
    monkeypatch.setattr(AL, "_default_log_path", lambda: log)
    calls = []
    real = AL.verify

    def counting(*a, **kw):
        calls.append(kw.get("bounded", False))
        return real(*a, **kw)

    monkeypatch.setattr(AL, "verify", counting)
    holder = _hold(log, home, 3.0)
    try:
        layer = SP._audit_log()
    finally:
        holder.kill()
        holder.wait(timeout=10)
    assert len(calls) == 2, calls
    assert layer.state == SP.UNAVAILABLE, layer
    assert "busy" in layer.detail.lower(), layer.detail
    assert "edited" not in layer.detail and "TAMPER" not in layer.detail


def test_the_posture_passes_when_the_retry_gets_the_lock(home, tmp_path,
                                                         monkeypatch):
    from delfin.agent import security_posture as SP
    log = _log(tmp_path, 3)
    monkeypatch.setattr(AL, "_default_log_path", lambda: log)
    seq = iter([{"path": str(log), "ok": False, "busy": True, "records": 0,
                 "problems": [], "notes": []}])
    real = AL.verify
    monkeypatch.setattr(AL, "verify",
                        lambda *a, **kw: next(seq, None) or real(*a, **kw))
    monkeypatch.setattr(SP, "_BUSY_RETRY_S", 0.0, raising=False)
    assert SP._audit_log().state == SP.ACTIVE
