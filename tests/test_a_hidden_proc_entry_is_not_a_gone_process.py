"""A protected process whose /proc entry is hidden is not a gone process.

On a host that mounts /proc with ``hidepid=invisible`` (the cluster login
nodes since the December 2026 maintenance), a non-dumpable process -- every
DELFIN process after ``process_guard.protect()`` -- is invisible under /proc
to the user's other processes, its own children included, while
``kill(pid, 0)`` still reaches it. The dashboard kernel's lifeline check
read that as "the launcher is gone" and ended the kernel in its first cell:
"Kernel died while waiting for execute reply".

The hidden entry is simulated by making the /proc read fail exactly as the
kernel answers it (ENOENT); the process itself is real and alive.
"""

from __future__ import annotations

import json
import os
import subprocess
import sys

import pytest

from delfin.agent import lifeline, proc_identity, process_guard


@pytest.fixture
def register(tmp_path, monkeypatch):
    monkeypatch.setattr(process_guard, "_DIR", tmp_path / "agent_processes")
    (tmp_path / "agent_processes").mkdir()

    def write(pid: int, ticks, **extra) -> None:
        rec = {"pid": pid, "ticks": ticks, "host": process_guard._host(),
               "uid": os.getuid(), "kind": "dashboard launcher", **extra}
        process_guard._record_path(pid).write_text(json.dumps(rec))
    return write


@pytest.fixture
def child():
    proc = subprocess.Popen([sys.executable, "-c", "import time; time.sleep(60)"])
    try:
        yield proc
    finally:
        proc.kill()
        proc.wait()


def _hide(monkeypatch, pid: int) -> None:
    real = proc_identity._read_stat

    def read(p):
        if int(p) == pid:
            raise FileNotFoundError(2, "No such file or directory", f"/proc/{p}/stat")
        return real(p)
    monkeypatch.setattr(proc_identity, "_read_stat", read)


def test_a_hidden_registered_process_keeps_its_identity(register, child, monkeypatch):
    real_ticks = proc_identity.start_ticks(child.pid)
    assert real_ticks is not None            # visible before it is hidden
    register(child.pid, real_ticks)
    _hide(monkeypatch, child.pid)
    assert proc_identity.start_ticks(child.pid) == real_ticks
    assert lifeline._alive(child.pid, real_ticks) is True


def test_the_dashboard_kernel_keeps_a_hidden_launcher_as_its_lifeline(
        register, child, monkeypatch):
    """The failure as it was seen: the lifeline names a live, protected
    launcher, and the kernel's watch must not fire."""
    ticks = proc_identity.start_ticks(child.pid)
    register(child.pid, ticks)
    _hide(monkeypatch, child.pid)
    monkeypatch.setenv(lifeline.ENV_PID, str(child.pid))
    monkeypatch.setenv(lifeline.ENV_TICKS, str(ticks))
    assert lifeline.current() == (child.pid, ticks)
    assert lifeline._alive(*lifeline.current()) is True


def test_a_hidden_process_without_a_record_is_still_unknown(register, child, monkeypatch):
    _hide(monkeypatch, child.pid)
    assert proc_identity.start_ticks(child.pid) is None


def test_a_record_for_a_pid_nobody_holds_vouches_for_nothing(register, monkeypatch):
    proc = subprocess.Popen([sys.executable, "-c", "pass"])
    proc.wait()                               # reaped: the pid is free
    register(proc.pid, 12345)
    _hide(monkeypatch, proc.pid)
    assert proc_identity.start_ticks(proc.pid) is None
    assert lifeline._alive(proc.pid, 12345) is False


def test_a_new_life_under_the_same_pid_is_not_the_recorded_one(register, child, monkeypatch):
    ticks = proc_identity.start_ticks(child.pid)
    register(child.pid, ticks + 1)            # the record of an earlier life
    _hide(monkeypatch, child.pid)
    assert lifeline._alive(child.pid, ticks) is False


def test_a_record_written_by_another_account_is_not_read(register, child, monkeypatch):
    ticks = proc_identity.start_ticks(child.pid)
    register(child.pid, ticks, uid=os.getuid() + 1)
    _hide(monkeypatch, child.pid)
    assert proc_identity.start_ticks(child.pid) is None


def test_a_visible_process_is_still_read_from_proc_not_the_record(register, child):
    ticks = proc_identity.start_ticks(child.pid)
    register(child.pid, ticks + 999)          # a wrong record must not win
    assert proc_identity.start_ticks(child.pid) == ticks


def test_uid_of_a_hidden_process_of_ours_is_ours(child, monkeypatch):
    from pathlib import Path
    real = Path.read_text

    def read_text(self, *a, **k):
        if str(self) == f"/proc/{child.pid}/status":
            raise FileNotFoundError(2, "No such file or directory", str(self))
        return real(self, *a, **k)
    monkeypatch.setattr(Path, "read_text", read_text)
    assert process_guard.uid_of(child.pid) == os.getuid()


def test_the_emergency_stop_register_keeps_a_hidden_live_process(register, child, monkeypatch):
    """registered_here dropped every record whose /proc it could not read,
    so on such a host the emergency stop found no dashboard kernel."""
    ticks = proc_identity.start_ticks(child.pid)
    register(child.pid, ticks)
    _hide(monkeypatch, child.pid)
    assert [r["pid"] for r in process_guard.registered_here()] == [child.pid]


@pytest.mark.skipif(not sys.platform.startswith("linux"), reason="prctl is Linux")
def test_a_protected_child_is_known_to_its_parent_on_this_host(register, tmp_path):
    """Real: a child protects itself (registering in the test's register) and
    its parent asks for its start time. On a hidepid=invisible host this is
    the hidden path end to end; on any other host /proc answers directly.
    Either way the answer must be the child's own."""
    script = (
        "import sys, time\n"
        "from pathlib import Path\n"
        "from delfin.agent import process_guard, proc_identity\n"
        f"process_guard._DIR = Path({str(process_guard._DIR)!r})\n"
        "process_guard.protect('test child')\n"
        "print(proc_identity.start_ticks(__import__('os').getpid()), flush=True)\n"
        "time.sleep(30)\n")
    proc = subprocess.Popen([sys.executable, "-c", script], stdout=subprocess.PIPE,
                            text=True, env={**os.environ, "DELFIN_PROCESS_GUARD": ""})
    try:
        own = int(proc.stdout.readline())
        assert proc_identity.start_ticks(proc.pid) == own
        assert lifeline._alive(proc.pid, own) is True
    finally:
        proc.kill()
        proc.wait()
