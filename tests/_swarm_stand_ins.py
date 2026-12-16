"""What a swarm fixture owes the machine it runs on.

Input
    ``monkeypatch``, the ``wave`` module, and the stand-in member script a
    fixture wrote into its own ``tmp_path``.

Output
    ``started_by(monkeypatch, wave)``: the list every member process the
    product launches during the test is appended to.
    ``end_stand_ins(launched, script)``: those of them still running that
    script are ended; their pids are returned.
    ``no_signal_for_a_fabricated_pid(monkeypatch)``: the lowest pid a fixture
    may write into a fabricated member record.

Semantics
    A stand-in member is a real process (``python member.py -p sleep:120``)
    the product launches in its own session, so nothing ends it when the test
    returns: it sat out its sleep after the test, on the runner and on a
    shared host. The launches are recorded where the product hands its child
    to the reaper (``wave._keep_child``, the one launch site), so the
    teardown ends the processes THIS test started and looks at no other. A
    recorded pid is signalled only while /proc still shows it running the
    fixture's own script -- a path inside the test's ``tmp_path``, which no
    other process shares; where /proc cannot say, only a child this process
    has not seen end.

    A fabricated member record carries a pid nobody started. The product
    must never signal one (``wave.stop`` signals only a pid it has shown to
    be the member), and the tripwire makes the test that reaches ``kill`` or
    ``killpg`` with such a number fail instead of signalling whoever holds
    it: ``os.kill``/``os.killpg`` are wrapped for the test, pass every other
    pid through, and raise for a fabricated one. Signal 0 passes: it asks and
    sends nothing.

Rejected alternatives
    Finding the stand-ins by scanning every /proc/<pid>/cmdline for the
    script: 0.25 s per scan on a host with 8600 processes, paid by every test
    of the fixture whether it launched anything or not.
"""

from __future__ import annotations

import os
import signal
import time
from pathlib import Path

#: The first pid of the range fixtures fabricate member records from.
FABRICATED_FROM = 900000
#: ...and its end: the range is the fixtures' own, not every high pid.
FABRICATED_TO = 900999


def started_by(monkeypatch, wave) -> list:
    """Record every member process ``wave`` launches for the rest of the
    test; the list they are appended to."""
    launched: list = []
    keep = wave._keep_child

    def _keep(proc):
        launched.append(proc)
        return keep(proc)

    monkeypatch.setattr(wave, "_keep_child", _keep)
    return launched


def _runs(pid: int, script: Path):
    """Whether ``pid`` runs ``script`` now; None where /proc cannot say."""
    try:
        argv = Path(f"/proc/{pid}/cmdline").read_bytes().split(b"\0")
    except FileNotFoundError:
        return False if Path("/proc/self").exists() else None
    except OSError:
        return None
    return str(script).encode() in argv


def end_stand_ins(launched, script) -> list[int]:
    """End the processes in ``launched`` that still run ``script``; their
    pids."""
    script = Path(script)
    ended = []
    for proc in launched:
        runs = _runs(proc.pid, script)
        if runs is None:
            runs = proc.poll() is None
        if not runs:
            continue
        try:
            os.kill(proc.pid, signal.SIGKILL)
        except OSError:
            continue
        ended.append(proc.pid)
    deadline = time.time() + 5.0
    while time.time() < deadline and any(_runs(pid, script) for pid in ended):
        time.sleep(0.02)
    return ended


def no_signal_for_a_fabricated_pid(monkeypatch) -> int:
    """Make ``os.kill``/``os.killpg`` raise for a fabricated pid for the rest
    of the test; returns :data:`FABRICATED_FROM`."""
    real_kill, real_killpg = os.kill, os.killpg

    def _refuse(pid, sig, how):
        if sig and FABRICATED_FROM <= int(pid) <= FABRICATED_TO:
            raise AssertionError(
                f"{how}({pid}, ...) on a fabricated member pid: whoever holds "
                f"that number on this machine would have been signalled")

    def kill(pid, sig):
        _refuse(pid, sig, "os.kill")
        return real_kill(pid, sig)

    def killpg(pgid, sig):
        _refuse(pgid, sig, "os.killpg")
        return real_killpg(pgid, sig)

    monkeypatch.setattr(os, "kill", kill)
    monkeypatch.setattr(os, "killpg", killpg)
    return FABRICATED_FROM
