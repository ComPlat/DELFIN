"""Is that process still the one we meant?

A pid is a number the system hands out again. Anything that writes a pid
down and reads it back later -- a dashboard note, a scratch directory, a
job record -- is asking about a process that may have ended while some
stranger took its number. Answering with ``os.kill(pid, 0)`` alone sends
somebody to a port nothing listens on, or keeps a dead session's scratch
for ever.

The start time settles it: a pid plus the moment that process began is a
name no later process shares. Linux hands it over in /proc; everywhere
else ``ps`` answers the same question; where neither does, the answer
degrades to the plain pid check -- never wrong in the other direction.

This module exists so there is exactly ONE reader of that fact. It was
extracted from ``where.py``, which asked it first about the dashboard
note, when the scratch directories needed the same answer: two copies of
one answer drift, and a test pins the pair.
"""

from __future__ import annotations

import os
import socket
import subprocess
from pathlib import Path
from typing import Optional


def start_ticks(pid) -> Optional[int]:
    """*pid*'s start time in clock ticks since boot, or None off Linux.

    Field 22 of ``/proc/<pid>/stat``, and it must be counted from the
    LAST closing bracket. Field 2 is the command name in brackets and may
    contain spaces, so splitting the whole line and taking index 21 reads
    a different field for those processes. Measured on a binary named
    ``a b``: the whole-line split answered 0 -- the boot moment -- where
    the real value was 26055418, which is a job reported as having run
    for the machine's entire uptime.
    """
    try:
        pid = int(pid)
    except (TypeError, ValueError):
        return None
    if pid <= 0:
        return None
    try:
        stat = Path(f"/proc/{pid}/stat").read_text(encoding="utf-8")
        return int(stat[stat.rindex(")") + 1:].split()[19])
    except (FileNotFoundError, PermissionError):
        return _registered_start_ticks(pid)
    except (OSError, IndexError, ValueError):
        return None


def boot_epoch() -> Optional[float]:
    """The moment this machine booted, in seconds since the epoch (None off
    Linux, or when ``/proc/stat`` cannot be read).

    The ONE reader of ``/proc/stat``'s ``btime`` -- the boot moment, whole
    seconds -- so the two questions that need it cannot drift apart:
    :func:`start_epoch` converts a process's start ticks into a date with it,
    and the swarm tick asks whether a member's log stopped growing BEFORE it
    (a member the host's reboot ended, not the member's own ending).
    ``tests/test_one_reader_of_a_process_start_time.py`` refuses a second
    place that turns ticks into a date; this is the same rule one level down,
    and the file is named there.
    """
    try:
        for line in Path("/proc/stat").read_text(encoding="utf-8").splitlines():
            if line.startswith("btime "):
                return float(int(line.split()[1]))
    except (OSError, ValueError, IndexError):
        return None
    return None


def start_epoch(pid) -> float | None:
    """When *pid* began, in seconds since the epoch, or None off Linux.

    :func:`start_ticks` counted from the boot moment ``btime`` that
    ``/proc/stat`` names, which :func:`boot_epoch` is the one reader of. It is
    comparable with a ``time.time()`` written down by whoever started the
    process, which :func:`start_ticks` alone is not: a record that holds only
    the wall-clock moment of its launch can still tell its own process from a
    later holder of the same pid. The resolution is one clock tick plus the
    second ``btime`` is rounded to.
    """
    ticks = start_ticks(pid)
    if ticks is None:
        return None
    boot = boot_epoch()
    if boot is None:
        return None
    try:
        return boot + ticks / float(os.sysconf("SC_CLK_TCK"))
    except (OSError, ValueError):
        return None


def _registered_start_ticks(pid: int) -> Optional[int]:
    """The start time a PROTECTED process of ours recorded about itself.

    ``process_guard.protect()`` makes a DELFIN process non-dumpable. Where
    /proc is mounted ``hidepid=invisible`` (the cluster login nodes since
    the December 2026 maintenance), a non-dumpable process's /proc entry
    is then invisible to every other process of the user, its own children
    included, while ``kill(pid, 0)`` still reaches it. Read as "gone", that
    ended every dashboard kernel in its first cell: the kernel's lifeline
    check could not see the launcher it lives under.

    A protected process writes its own start time (read from /proc/self,
    which it always sees) into the register the emergency stop reads. That
    record answers for it here -- only for a pid that exists and that this
    user may signal, so a process of another user, or a pid nobody holds,
    is never vouched for by a leftover file.
    """
    try:
        from . import process_guard
        rec = process_guard.hidden_record(pid)
        ticks = (rec or {}).get("ticks")
        return int(ticks) if ticks is not None else None
    except (ValueError, TypeError, ImportError):
        return None


def state(pid) -> Optional[str]:
    """The process state letter of *pid* (``R``, ``S``, ``Z``, ...), or None
    when ``/proc/<pid>/stat`` cannot be read (hidden, gone, no /proc).

    The ONE reader of that letter, taken from the passage after the LAST
    closing bracket -- the command name is in brackets and may contain
    spaces, the reason :func:`start_ticks` counts from there too.
    """
    try:
        stat = Path(f"/proc/{int(pid)}/stat").read_text(encoding="utf-8")
        return stat[stat.rindex(")") + 1:].split()[0]
    except (OSError, TypeError, ValueError, IndexError):
        return None


#: State letters of a process that has ended although its number still
#: answers ``kill(pid, 0)``: ``Z`` an exited child nobody collected yet,
#: ``X``/``x`` a dead task.
_ENDED_STATES = frozenset({"Z", "X", "x"})


def exited_child(pid) -> bool:
    """Whether *pid* is THIS process's own exited, uncollected child.

    Asks the kernel with ``waitid(P_PID, pid, WEXITED|WNOWAIT|WNOHANG)``,
    which reports without collecting: the exit status stays where its
    owner will read it, so a ``Popen`` waiting for the same child still
    gets the real code. ``waitpid(pid, WNOHANG)`` would answer the same
    question and take the status -- measured: a child that exited 3 then
    answered ``Popen.wait()`` with 0.

    It also answers where ``/proc`` does not: a protected (non-dumpable)
    process under ``hidepid=invisible`` has no readable ``stat``, and this
    is the one fact about it that stays. Every other relation to the pid
    -- a stranger's, a running child of ours, one already collected -- is
    refused by the kernel with ``ECHILD`` or reported as not exited yet.
    """
    try:
        info = os.waitid(os.P_PID, int(pid),
                         os.WEXITED | os.WNOWAIT | os.WNOHANG)
    except (ChildProcessError, AttributeError, TypeError, ValueError):
        return False
    except OSError:
        return False
    return info is not None


def ended(pid) -> bool:
    """Whether *pid* has ended while its number can still be signalled.

    Two answers, because neither covers the other: the kernel knows its
    own exited child where ``/proc`` cannot be read (:func:`exited_child`),
    and the state letter knows an ended process that is not our child
    (:func:`state`). ``None`` from either is "no answer", never "alive".
    """
    return exited_child(pid) or state(pid) in _ENDED_STATES


#: How far a process may have begun after the moment written down beside its
#: pid and still be the one written down: the launcher's ``Popen`` precedes
#: its ``time.time()``, so the true gap is negative; ``btime`` is a whole
#: second and the start a clock tick, so the slack covers the rounding.
BEGAN_SLACK_S = 5.0


def began_by(pid, at: float) -> bool:
    """Whether the process holding ``pid`` now began no later than ``at``
    (seconds since the epoch, within :data:`BEGAN_SLACK_S`).

    A process that began after the moment a record was written cannot be
    the process the record names: the number was handed out again. True
    where the start cannot be read (no /proc), so a host that cannot answer
    keeps the plain pid check.

    Extracted from ``swarm/wave.py`` (2026-12-11), where it lived beside
    ``wave.alive``; it reads the start time, and this module is the one
    reader of that fact -- which is exactly what it decides here.
    """
    began = start_epoch(pid)
    return began is None or began <= float(at) + BEGAN_SLACK_S


#: How long before the moment a record wrote down as its launch the process it
#: names may have begun. The launcher writes ``time.time()`` right after its
#: ``Popen`` returns, so the true gap is milliseconds; a process a minute or
#: more older than its record was running before the record's launch and is
#: somebody else's.
BEGAN_BEFORE_S = 60.0


def not_the_process(pid, proc_start: str = "", started=None) -> str:
    """Why the process holding ``pid`` now cannot be shown to be the one a
    record names, or "" when it can. For an act that cannot be taken back --
    a signal -- where :func:`alive` and :func:`began_by` are for looking.

    Those two answer "yes" where the start cannot be read, which is right for
    a look and wrong for a signal: a number nobody can vouch for is somebody
    else's process until shown otherwise. Here every doubt is a reason:

    * a written fingerprint (``proc_start``) must be readable now and equal;
    * without one, the wall-clock launch moment (``started``) must enclose the
      process's own start: no later than :data:`BEGAN_SLACK_S` after it, no
      earlier than :data:`BEGAN_BEFORE_S` before it;
    * a record with neither names a number and nothing else.
    """
    try:
        pid = int(pid or 0)
    except (TypeError, ValueError):
        pid = 0
    if pid <= 0:
        return "the record names no pid"
    written = proc_start if isinstance(proc_start, str) else ""
    if written:
        now = process_start(pid)
        if not now:
            return f"the start of pid {pid} cannot be read"
        return "" if now == written else (
            f"pid {pid} began at {now}, the record's process at {written}")
    if isinstance(started, (int, float)) and not isinstance(started, bool):
        began = start_epoch(pid)
        if began is None:
            return f"the start of pid {pid} cannot be read"
        if began > float(started) + BEGAN_SLACK_S:
            return f"pid {pid} began after the record was written"
        if began < float(started) - BEGAN_BEFORE_S:
            return f"pid {pid} was running before the record's launch"
        return ""
    return "the record holds neither a start fingerprint nor a launch time"


def process_start(pid: int) -> str:
    """A fingerprint telling one life of *pid* from the next, or "".

    The value is opaque -- compare it, do not read it. It is clock ticks
    since boot on Linux and a date from ``ps`` elsewhere, and neither is
    comparable with the other.
    """
    try:
        pid = int(pid)
    except (TypeError, ValueError):
        return ""
    if pid <= 0:
        return ""
    ticks = start_ticks(pid)
    if ticks is not None:
        return str(ticks)
    try:
        out = subprocess.run(["ps", "-o", "lstart=", "-p", str(pid)],
                             capture_output=True, text=True, timeout=2)
    except Exception:
        return ""
    return out.stdout.strip() if out.returncode == 0 else ""


def alive(pid, proc_start: str = "", host: str = "") -> Optional[bool]:
    """True/False on this machine, None when it cannot be asked.

    *host* is the machine the pid was written on. A pid from another one
    means nothing here, and guessing costs somebody their running work.
    """
    if host and host != socket.gethostname():
        return None
    try:
        pid = int(pid or 0)
    except (TypeError, ValueError):
        return False
    if pid <= 0:
        return False
    try:
        os.kill(pid, 0)
    except ProcessLookupError:
        return False
    except PermissionError:
        return True
    except OSError:
        return None
    # An exited child retains its PID until the parent waits for it. kill(0)
    # and its start time still succeed, but it can no longer serve a port.
    # A proxy process cannot reap a preview launched by a separate kernel.
    # The state letter is read in ONE place (:func:`state`); an unreadable
    # entry leaves None, which falls through to the portable check below.
    if state(pid) in _ENDED_STATES:
        return False
    # The number is in use -- by the same process, or by whatever the
    # system handed it to next.
    written = str(proc_start or "")
    now = process_start(pid)
    if written and now and written != now:
        return False
    return True
