"""The single-instance pid lock of the DELFIN daemons.

``job_monitor``, ``bug_watcher``, ``scheduler_daemon`` and ``forge watch``
each keep one pid file under ``~/.delfin`` so that only one copy runs.
The lock used to read the file, decide and then write (two simultaneous
starts both won), and it held a bare pid judged with ``kill(pid, 0)``,
which a pid reused after a reboot passes forever. Here the file is
claimed atomically, records which life of which pid on which host holds
it, and is judged by :mod:`delfin.agent.proc_identity`; a stale record is
removed only through the safe break step
(:func:`delfin.agent.lock_break.break_stale_lock`).

``job_monitor.acquire_pid_lock`` / ``release_pid_lock`` are the daemons'
entry points and delegate here; every reader of a pid file asks
:func:`pid_lock_running` or :func:`pid_lock_pid`.
"""
from __future__ import annotations

import json
import os
import time
from pathlib import Path

from . import proc_identity as _proc_identity


#: How often one acquire may break a demonstrably stale lock before it
#: gives up (the loop bound of the session lock's same shape,
#: ``session_store.acquire_session_lock`` — a different mechanism, so the
#: number is this lock's own). Contention this persistent is a live
#: competitor; refusing is the safe answer.
_PID_LOCK_BREAK_TRIES = 3

#: A lock whose holder cannot be asked (dead pid we cannot see, a lock
#: written on another login node) is stale after this long. The session
#: lock judges unknowable holders by age for the same reason; the number
#: is read here, where a pid-file lock is judged, by nothing else.
_PID_LOCK_MAX_AGE_S = 3600.0


def _pid_lock_payload() -> str:
    """The record the lock file holds: WHICH LIFE of which pid, on which
    host, at what moment. A bare pid says nothing after a reboot, when the
    system hands every number out again."""
    from .session_store import _this_host
    return json.dumps({"pid": os.getpid(),
                       "proc_start": _proc_identity.process_start(os.getpid()),
                       "host": _this_host(),
                       "ts": time.time()})


def _read_pid_lock_record(p: Path):
    """``(pid, proc_start, host, ts)`` from the record at ``p``; None when
    the file is ABSENT.

    A bare integer — a file written before this record existed — reads as
    ``(pid, "", "", mtime)``: the guard then judges with what it still has
    (:func:`_legacy_lock_is_stale`). A present-but-unusable file is
    ``(0, "", "", mtime)`` — evidence of a stale lock, not of another
    claimer; the two must not share an answer, the difference
    ``session_store._read_lock`` draws for the same reason.
    """
    try:
        raw = _read_pid_lock_text(p)
    except FileNotFoundError:
        return None
    except OSError:
        return (0, "", "", time.time())
    return _parse_pid_lock_record(raw, _pid_lock_mtime(p))


#: The largest pid a Linux system hands out (``pid_max`` cannot exceed
#: 2**22). A number outside 1..2**22 names no process and reads as stale.
_PID_MAX = 2 ** 22


def _read_pid_lock_text(p: Path) -> str:
    """The file's text; bytes that are not UTF-8 never raise (they make
    the record unusable, which is stale). The safe break step reads the
    same way, so its recheck compares like with like."""
    return p.read_bytes().decode("utf-8", "surrogateescape")


def _parse_pid_lock_record(raw: str, mtime: float):
    """The record :func:`_read_pid_lock_record` describes, from its text.

    Whatever the text holds -- a crafted file, digits that ``int`` refuses,
    a pid too large for the kernel -- this returns a record; an unusable
    one has pid 0."""
    text = raw.strip()
    try:
        if text.isascii() and text.isdigit():
            rec = (int(text), "", "", mtime)
        else:
            info = json.loads(text)
            rec = (int(info.get("pid", 0) or 0),
                   str(info.get("proc_start", "") or ""),
                   str(info.get("host", "") or ""),
                   float(info.get("ts", 0) or 0) or mtime)
    except (TypeError, ValueError, AttributeError, OverflowError):
        return (0, "", "", mtime)
    return rec if 0 < rec[0] <= _PID_MAX else (0, "", "", mtime)


def _pid_lock_mtime(p: Path) -> float:
    try:
        return p.stat().st_mtime
    except OSError:
        return time.time()


#: The launch lines of the daemons that take a pid lock. A bare-pid file
#: names a number, not a program; these are the only commands that write
#: one, so a holder whose launch line names none of them cannot be a
#: daemon holding its own lock. The in-process form (``delfin-agent bug
#: watch``) has no module token, hence the watch-word rule.
_DAEMON_MODULE_SPELLS = ("delfin.agent.job_monitor",
                         "delfin.agent.bug_watcher",
                         "delfin.agent.scheduler_daemon")


def _cmdline_names_a_delfin_daemon(pid: int):
    """True/False for a readable launch line, None when it cannot be read
    (gone, hidden, no /proc) — never read None as False."""
    try:
        raw = Path(f"/proc/{int(pid)}/cmdline").read_bytes()
    except (OSError, ValueError):
        return None
    tokens = [t.decode("utf-8", "replace")
              for t in raw.split(b"\x00") if t]
    if not tokens:
        return None
    if any(spell in tok for tok in tokens for spell in _DAEMON_MODULE_SPELLS):
        return True
    if "watch" in tokens and any(
            tok.rsplit("/", 1)[-1].startswith("delfin") for tok in tokens):
        return True
    return False


def _legacy_lock_is_stale(pid: int, wrote_at: float) -> bool:
    """Whether a pre-identity (bare-pid) lock is demonstrably not held.

    The fingerprint that settles reuse is in the record now; this judges
    the files written before it, from the two facts that remain:

    * the current holder of the number began AFTER the file was written —
      a daemon that wrote the file cannot have begun after it
      (``proc_identity.began_by``, the reboot case);
    * the holder's launch line names no DELFIN daemon — ``kill(pid, 0)``
      cannot tell the daemon from the stranger that took its number.

    An unreadable launch line is no evidence, and neither is an
    unreadable start time: what cannot be shown stale stays held.
    """
    if not _proc_identity.began_by(pid, wrote_at):
        return True
    return _cmdline_names_a_delfin_daemon(pid) is False


def _judge_pid_lock(p: Path) -> tuple[str, int]:
    """``("held"|"stale"|"absent", pid)`` for the lock file at ``p``.

    ONE judge for every reader of a pid lock (acquire, release, status),
    so no two of them can disagree about whether the daemon runs. Held
    means a holder this host cannot show to be gone; stale is evidence,
    never a guess: a dead pid, a pid whose number came round again
    (``proc_identity.alive`` compares the recorded start), a holder that
    began after its own file, a foreign lock older than the age bound, or
    a file nobody can own.
    """
    return _judge_pid_lock_record(_read_pid_lock_record(p))


def _judge_pid_lock_record(rec) -> tuple[str, int]:
    """:func:`_judge_pid_lock` for a record already read."""
    if rec is None:
        return ("absent", 0)
    pid, start, host, ts = rec
    if not pid:
        return ("stale", 0)
    verdict = _proc_identity.alive(pid, start, host)
    if verdict is None:
        # Unaskable from here — a pid written on another login node (the
        # host field), or a holder whose /proc entry is hidden: judge by
        # age, and do not assume dead.
        if time.time() - ts > _PID_LOCK_MAX_AGE_S:
            return ("stale", pid)
        return ("held", pid)
    if verdict is True:
        if not start and _legacy_lock_is_stale(pid, ts):
            return ("stale", pid)
        return ("held", pid)
    return ("stale", pid)


def acquire_pid_lock(path: Path) -> bool:
    """Single-instance guard. True = we own the lock now.

    The claim is ATOMIC: it uses the session lock's primitive
    (``session_store._claim_lock_file``, temp file + ``os.link``). The old
    code read the file, decided, then wrote — two simultaneous starts both
    read "no holder", both wrote, both believed they owned the lock. The
    record names WHICH LIFE of the pid it holds (start fingerprint, host),
    so a number the system handed out again after a reboot is no longer
    read as a running daemon that blocks every start.
    """
    from .lock_break import break_stale_lock
    from .session_store import _claim_lock_file
    p = path
    p.parent.mkdir(parents=True, exist_ok=True)
    for _attempt in range(_PID_LOCK_BREAK_TRIES):
        if _claim_lock_file(p, _pid_lock_payload()):
            return True
        try:
            raw = _read_pid_lock_text(p)
        except FileNotFoundError:
            continue      # gone between claim and read: retry the claim
        except OSError:
            return False  # a lock nobody can read is not ours to break
        state, _pid = _judge_pid_lock_record(
            _parse_pid_lock_record(raw, _pid_lock_mtime(p)))
        if state == "held":
            return False
        # Demonstrably stale. Removing it by path would delete whatever
        # sits there by now -- a racer that broke the same stale record a
        # moment earlier has claimed the file since, and both would own
        # the lock. The safe break step removes the file only while it
        # still holds the record judged here, and puts anything else back.
        if break_stale_lock(p, raw, lambda text, _aside: text) == "busy":
            return False
    return False


def release_pid_lock(path: Path) -> None:
    """Drop the lock — ours only. A record naming another process (or our
    own pid in another, ended life) is left where it is."""
    p = path
    rec = _read_pid_lock_record(p)
    if rec is None:
        return
    pid, start, _host, _ts = rec
    if pid != os.getpid():
        return
    if start and start != _proc_identity.process_start(os.getpid()):
        return
    try:
        p.unlink()
    except OSError:
        pass


def pid_lock_pid(path: Path) -> int:
    """The pid RECORDED in the lock file — even when its holder is gone.
    0 when the file names nothing usable. A report that wants to probe the
    number itself (``stop_all`` reads ``/proc/<pid>/cmdline``) reads it
    here; whether the holder still holds the lock is
    :func:`pid_lock_running`'s question."""
    rec = _read_pid_lock_record(path)
    return 0 if rec is None else rec[0]


def pid_lock_running(path: Path) -> tuple[bool, int]:
    """``(running, pid)`` of the daemon that holds the lock at ``path``,
    judged by :func:`_judge_pid_lock` — the same answer ``acquire_pid_lock``
    acts on. For every reader of a pid lock file (``monitor_status``,
    ``scheduler_daemon.daemon_status``, ``stop_all.status``)."""
    state, pid = _judge_pid_lock(path)
    return (state == "held", pid if state == "held" else 0)
