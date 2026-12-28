"""The Ctrl+C byte monitor costs nothing where no terminal is attached.

Every sbatch job (stdin /dev/null, no controlling tty), every ``nohup`` run
and every dashboard start (``start_new_session=True``) used to run the stdin
monitor anyway. ``select()`` reports /dev/null and a pipe at EOF readable at
once, ``read()`` returns ``b''``, and the loop went straight back to
``select()``: one thread at 100 % CPU for the whole run, competing for the GIL
with the main thread (audit GJM 2026-12-26, H1: 3.00 s CPU in 3.00 s idle).

Each case runs in a child process in a new session, so there is no
controlling terminal whatever terminal runs the suite.
"""

from __future__ import annotations

import json
import os
import subprocess
import sys
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]

_PRELUDE = """
import json, os, sys, threading, time
os.environ.pop("DELFIN_DISABLE_STDIN_MONITOR", None)
os.environ["DELFIN_DISABLE_SIGINT_WATCHDOG"] = "1"
os.environ["DELFIN_DISABLE_WAKEUP_FD"] = "1"
import logging
logging.basicConfig(level=logging.CRITICAL)
from delfin.workflows.scheduling.manager import GlobalJobManager

def monitors():
    return [t for t in threading.enumerate()
            if t.name == "delfin-stdin-monitor" and t.is_alive()]

def idle_cpu(seconds):
    t0 = time.process_time()
    time.sleep(seconds)
    return time.process_time() - t0
"""

_DEVNULL_CHILD = _PRELUDE + """
ever = []
real_start = threading.Thread.start
def recording_start(self):
    ever.append(self.name)       # a monitor that ends at once still counts
    return real_start(self)
threading.Thread.start = recording_start
GlobalJobManager.reset()
GlobalJobManager()
time.sleep(0.2)
started = len(monitors())
cpu = idle_cpu(1.0)
print(json.dumps({"cpu": cpu, "monitors": started,
                  "ever_started": ever.count("delfin-stdin-monitor")}))
"""

_EOF_CHILD = _PRELUDE + """
read_end, write_end = os.pipe()

class _PipeAsStdin:
    fileno = staticmethod(lambda: read_end)

sys.stdin = _PipeAsStdin()
real_isatty = os.isatty
os.isatty = lambda fd: fd == read_end or real_isatty(fd)  # a terminal ...
GlobalJobManager.reset()
GlobalJobManager()
time.sleep(0.2)
started = len(monitors())
os.close(write_end)                                       # ... that hangs up
deadline = time.monotonic() + 3.0
while monitors() and time.monotonic() < deadline:
    time.sleep(0.05)
cpu = idle_cpu(1.0)
print(json.dumps({"cpu": cpu, "started": started, "alive_after_eof": len(monitors())}))
"""


def _run_stdin_child(tmp_path: Path, name: str, code: str) -> dict:
    script = tmp_path / name
    script.write_text(code, encoding="utf-8")
    env = dict(os.environ)
    env["PYTHONPATH"] = str(REPO) + os.pathsep + env.get("PYTHONPATH", "")
    env.pop("DELFIN_DISABLE_STDIN_MONITOR", None)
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
    assert proc.returncode == 0, proc.stderr.decode(errors="replace")[-2000:]
    return json.loads(proc.stdout.decode().strip().splitlines()[-1])


def test_no_monitor_and_no_cpu_when_stdin_is_dev_null(tmp_path):
    out = _run_stdin_child(tmp_path, "devnull_child.py", _DEVNULL_CHILD)
    assert out["monitors"] == 0
    # Not started at all -- not merely ended at the first EOF (the /dev/tty
    # fallback goes with it: no terminal, no monitor).
    assert out["ever_started"] == 0, out
    # Before the fix: ~1.0 s of CPU in 1.0 s of idle.
    assert out["cpu"] < 0.3, out


def test_the_monitor_drops_a_terminal_at_eof_and_ends(tmp_path):
    out = _run_stdin_child(tmp_path, "eof_child.py", _EOF_CHILD)
    assert out["started"] == 1
    assert out["alive_after_eof"] == 0, out
    assert out["cpu"] < 0.3, out
