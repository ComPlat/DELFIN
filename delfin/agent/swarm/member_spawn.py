"""A swarm member is started detached: no child of the process that started it.

``wave._launch`` runs in whatever process asks for a member -- the tick
service, a terminal, or the swarm's MCP server, which is itself a child of
an interactive client. A member started as a direct child of the MCP server
already had a session, a process group and a service-manager scope of its
own, a log file for its streams and no stdin; it still had the server as its
parent. Measured 2026-12-26: about 32 members started or resumed through the
MCP server (parent chain member -> MCP server -> client -> shell -> tmux)
ended within two minutes of each other, twice, with no result line and no
stop reason, when the client side was restarted. A shutdown that walks the
process tree by parent pid finds every such member, whatever its session.

The member is therefore started through a launcher that starts it and exits
at once: the member is re-parented to the user's service manager (or init),
which also collects its exit, and no process tree rooted at the caller holds
it any more. What stays the same:

* the member leads a session and process group of its own (``setsid``), so
  ``wave.stop`` and the emergency stop reach it and its children with
  ``killpg(pid)``, exactly as before;
* stdin is /dev/null and stdout/stderr are the caller's log file, handed
  down as file descriptors -- no pipe of the caller's is held;
* no parent-death signal follows: the kernel clears ``PR_SET_PDEATHSIG`` on
  every fork, and nothing here sets one;
* the pid recorded is the MEMBER's (reported by the launcher over a pipe
  that closes before the launcher exits), so ``member_alive``, the
  fingerprint and the ended detection read the same process as before.

The launcher runs with ``python -I``: it imports only the standard library
and must not take modules from the member's ``PYTHONPATH`` or cwd. The
member itself gets the environment it is given, unchanged.
"""
from __future__ import annotations

import os
import select
import subprocess
import sys
import time

#: Seconds the launcher may take to report the member's pid.
REPORT_S = 120.0

#: The launcher: start argv[2:] in a session of its own, with the streams
#: this process was given, write its pid to fd argv[1], and exit. The pipe's
#: write end is not inherited by the member (``close_fds``), so the caller's
#: read ends when the launcher does.
_LAUNCHER = (
    "import os, subprocess, sys\n"
    "w = int(sys.argv[1])\n"
    "p = subprocess.Popen(sys.argv[2:], stdin=subprocess.DEVNULL, "
    "start_new_session=True, close_fds=True)\n"
    "os.write(w, str(p.pid).encode())\n"
    "os.close(w)\n"
    "os._exit(0)\n"
)


class Detached:
    """The started member, in the shape the launch site hands on: ``pid`` (the
    member's own), ``args`` (its argv). Not a child of this process: its exit
    status is collected by whoever adopted it, so ``poll``/``wait`` answer
    only whether it still runs (``-1`` once it has ended)."""

    returncode = None

    def __init__(self, pid: int, args: list[str]):
        self.pid = pid
        self.args = args

    def poll(self):
        try:
            os.kill(self.pid, 0)
        except ProcessLookupError:
            self.returncode = -1
            return -1
        except OSError:
            return None
        try:
            with open(f"/proc/{self.pid}/stat", encoding="ascii") as fh:
                if fh.read().rsplit(")", 1)[1].split()[0] == "Z":
                    self.returncode = -1
                    return -1
        except (OSError, IndexError):
            pass
        return None

    def wait(self, timeout: float | None = None):
        deadline = None if timeout is None else time.monotonic() + timeout
        while self.poll() is None:
            if deadline is not None and time.monotonic() > deadline:
                raise subprocess.TimeoutExpired(self.args, timeout)
            time.sleep(0.05)
        return self.returncode


def _read_report(fd: int) -> bytes:
    out = b""
    deadline = time.monotonic() + REPORT_S
    while True:
        left = deadline - time.monotonic()
        if left <= 0:
            return out
        ready, _, _ = select.select([fd], [], [], left)
        if not ready:
            return out
        chunk = os.read(fd, 64)
        if not chunk:
            return out
        out += chunk


def spawn(argv: list[str], *, cwd: str, env: dict, stdout=None, stderr=None) -> Detached:
    """Start ``argv`` detached (see the module text); the member's handle.

    ``stdout``/``stderr`` are what the member writes to (the log file and
    ``subprocess.STDOUT``); stdin is /dev/null. Raises ``OSError`` when the
    member could not be started: the launcher's own traceback is then in the
    log."""
    argv = [str(a) for a in argv]
    r, w = os.pipe()
    try:
        launcher = subprocess.Popen(
            [sys.executable, "-I", "-c", _LAUNCHER, str(w), *argv],
            cwd=cwd, env=env, stdin=subprocess.DEVNULL, stdout=stdout,
            stderr=stderr, pass_fds=(w,), start_new_session=True)
        os.close(w)
        w = -1
        report = _read_report(r)
        if not report:               # a launcher that hangs is not left behind
            launcher.kill()
        launcher.wait()
    finally:
        os.close(r)
        if w >= 0:
            os.close(w)
    try:
        pid = int(report.decode("ascii").strip())
    except ValueError:
        raise OSError(f"the member's launcher reported no pid; argv {argv[:3]}") from None
    return Detached(pid, argv)
