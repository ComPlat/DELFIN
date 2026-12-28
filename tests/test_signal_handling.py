"""Ctrl+C always reaches the main thread, never deadlocks and is never swallowed.

Audit GJM 2026-12-26, M5:

* The stdin monitor called the SIGINT handler in its own thread: the pool
  was shut down, the KeyboardInterrupt was swallowed in that thread, the main
  thread went on, and every later Ctrl+C returned silently ("cleanup already
  in progress") -- the process could no longer be stopped with Ctrl+C
  (repro R3b).
* The handler shut the pool down itself, which takes ``queue.Queue.mutex``.
  A signal arriving while the main thread was inside ``Queue.put`` (a submit
  loop) waited for a lock its own thread held: a hang only SIGKILL ended
  (repro R5).

Each case runs in a child process: signal handlers belong to a main thread,
and a hang must end in a timeout, not in a stuck test worker.
"""

from __future__ import annotations

import json
import os
import subprocess
import sys
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]

_PRELUDE = """
import json, os, signal, sys, threading, time
os.environ["DELFIN_DISABLE_SIGINT_WATCHDOG"] = "1"
os.environ["DELFIN_DISABLE_WAKEUP_FD"] = "1"
import logging
logging.basicConfig(level=logging.CRITICAL)
CFG = {"PAL": 2, "maxcore": 256, "pal_jobs": 2,
       "enable_performance_metrics": "no", "enable_adaptive_parallelism": "no"}

def until(predicate, seconds):
    end = time.monotonic() + seconds
    while time.monotonic() < end and not predicate():
        time.sleep(0.02)
    return predicate()
"""

_MONITOR_CHILD = _PRELUDE + """
os.environ.pop("DELFIN_DISABLE_STDIN_MONITOR", None)
read_end, write_end = os.pipe()

class _PipeAsStdin:
    fileno = staticmethod(lambda: read_end)

sys.stdin = _PipeAsStdin()
real_isatty = os.isatty
os.isatty = lambda fd: fd == read_end or real_isatty(fd)
from delfin.workflows.scheduling.manager import GlobalJobManager
mgr = GlobalJobManager()
mgr.initialize(dict(CFG))
pool = mgr.pool
out = {}
try:
    os.write(write_end, b"\\x03")      # raw Ctrl+C byte from the terminal
    time.sleep(3)
    out["first"] = "main thread went on"
except KeyboardInterrupt:
    out["first"] = "interrupted"
out["pool_shut_down"] = until(lambda: pool._shutdown, 3)
try:
    os.kill(os.getpid(), signal.SIGINT)   # the user presses Ctrl+C again
    time.sleep(2)
    out["second"] = "swallowed"
except KeyboardInterrupt:
    out["second"] = "interrupted"
print(json.dumps(out), flush=True)
os._exit(0)
"""

_MUTEX_CHILD = _PRELUDE + """
os.environ["DELFIN_DISABLE_STDIN_MONITOR"] = "1"
from delfin.workflows.scheduling.manager import GlobalJobManager
mgr = GlobalJobManager()
mgr.initialize(dict(CFG))
pool = mgr.pool

def hang_guard():
    time.sleep(8)
    print(json.dumps({"hang": True}), flush=True)
    os._exit(3)

threading.Thread(target=hang_guard, daemon=True).start()
out = {}
with pool._job_queue.mutex:          # the main thread is "inside" Queue.put()
    try:
        mgr._handle_sigint(signal.SIGINT, None)
        out["handler"] = "returned"
    except KeyboardInterrupt:
        out["handler"] = "interrupted"
out["pool_shut_down"] = until(lambda: pool._shutdown, 3)
out["pool_kept"] = mgr.pool is pool   # shutdown() still reaches it
try:
    mgr._handle_sigint(signal.SIGINT, None)
    out["second"] = "swallowed"
except KeyboardInterrupt:
    out["second"] = "interrupted"
print(json.dumps(out), flush=True)
os._exit(0)
"""


def _run_signal_child(tmp_path: Path, name: str, code: str) -> dict:
    script = tmp_path / name
    script.write_text(code, encoding="utf-8")
    env = dict(os.environ)
    env["PYTHONPATH"] = str(REPO) + os.pathsep + env.get("PYTHONPATH", "")
    proc = subprocess.run(
        [sys.executable, str(script)],
        stdin=subprocess.DEVNULL,
        stdout=subprocess.PIPE,
        stderr=subprocess.PIPE,
        start_new_session=True,
        cwd=str(tmp_path),
        env=env,
        timeout=120,
    )
    lines = proc.stdout.decode(errors="replace").strip().splitlines()
    assert lines, proc.stderr.decode(errors="replace")[-2000:]
    out = json.loads(lines[-1])
    out["returncode"] = proc.returncode
    return out


def test_ctrl_c_from_the_monitor_interrupts_the_main_thread_and_again(tmp_path):
    out = _run_signal_child(tmp_path, "monitor_child.py", _MONITOR_CHILD)
    assert out["returncode"] == 0, out
    assert out["first"] == "interrupted", out
    assert out["pool_shut_down"] is True, out
    assert out["second"] == "interrupted", out


def test_the_interrupt_path_needs_no_queue_mutex(tmp_path):
    out = _run_signal_child(tmp_path, "mutex_child.py", _MUTEX_CHILD)
    assert out.get("hang") is not True, "handler deadlocked on the queue mutex"
    assert out["returncode"] == 0, out
    assert out["handler"] == "interrupted"
    # The pool is shut down outside the handler, once the mutex is free.
    assert out["pool_shut_down"] is True
    # The reference stays for the main thread's shutdown(); the next
    # initialize() replaces the shut-down pool.
    assert out["pool_kept"] is True
    assert out["second"] == "interrupted"


def test_the_signal_kill_skips_processes_that_have_ended(monkeypatch):
    """A tracked process that already ended is not signalled (review C3).

    Its pid -- or its process group -- may belong to another program by now.
    The handler reads ``returncode`` (set by an earlier wait) and never
    calls ``poll()``: no waitpid inside a signal handler.
    """
    from types import SimpleNamespace

    from delfin.workflows.scheduling import manager as manager_mod

    killed = []
    monkeypatch.setattr(manager_mod.os, "killpg", lambda pgid, sig: killed.append(pgid))
    monkeypatch.setattr(manager_mod.os, "kill", lambda pid, sig: killed.append(pid))
    monkeypatch.setattr(manager_mod, "_signal_safe_write", lambda message: None)
    polled = []
    ended = SimpleNamespace(returncode=0, poll=lambda: polled.append("ended"))
    running = SimpleNamespace(returncode=None, poll=lambda: polled.append("running"))
    fake = SimpleNamespace(_tracked_processes={
        "a": SimpleNamespace(pid=999_001, pgid=999_001, process=ended),
        "b": SimpleNamespace(pid=999_002, pgid=999_002, process=running),
    })
    manager_mod.GlobalJobManager._kill_tracked_groups_from_signal(fake)
    assert killed == [999_002]
    assert polled == []


def test_a_second_interrupt_kills_groups_registered_since_the_first():
    """The repeated Ctrl+C / SIGTERM kills before it raises (review N3).

    An ORCA run registered between the first and the second Ctrl+C was left
    running by the second one, which only raised.
    """
    from types import SimpleNamespace

    import pytest

    from delfin.workflows.scheduling import manager as manager_mod

    for handler_name in ("_handle_sigint", "_handle_sigterm"):
        kills = []
        fake = SimpleNamespace(
            _shutdown_requested=SimpleNamespace(is_set=lambda: True),
            _kill_tracked_groups_from_signal=lambda: kills.append("killed"))
        with pytest.raises(KeyboardInterrupt):
            getattr(manager_mod.GlobalJobManager, handler_name)(fake, 2, None)
        assert kills == ["killed"], handler_name
