"""The audit log's one lock, and the consistent snapshot a verify reads.

Input: the path of an audit log. The lock is ``flock`` on ``<log>.lock``.

Output: :func:`chain_lock`, the lock every writer AND reader of a log takes,
and :func:`take`, which yields a :class:`Snapshot` of the log: an open file
descriptor, the size the log had, and the end markers that describe that size
-- the ``.head`` file, the trust store's anchor and (for a bounded verify)
the trust store's checkpoint.

Why. ``audit_log._append_chained`` writes the line, then the head file, then
the anchor, all under this lock. A reader that read the three without it
could land between the writes and see a log longer than its markers, which
reads as a cut or rewritten tail. Measured 2026-12-18 under one live
appender: 382 false ``head``/``anchor`` problems in 200 full verifies and 338
in 200 bounded ones; under about 100 swarm agents this refused unattended
starts at random.

The snapshot. Under the lock (SHARED: readers do not exclude each other) the
reader opens the log and takes its size, the head, the anchor and the
checkpoint; then it releases the lock and verifies bytes ``[0:size]`` through
the descriptor it opened. Appends only add bytes after ``size``, and a
rotation renames the file the descriptor still holds, so the bytes and the
markers describe the same log. A writer waits for the few small reads of the
snapshot, never for the read of the whole log.

Busy. A reader waits at most :data:`READ_LOCK_TIMEOUT_S`. A lock held past
that yields a snapshot with ``busy`` set: nothing was read, so the answer is
neither "intact" nor "tampered" (``busy_report``).

Where no lock can be taken (no ``flock`` on this platform or file system, or
a lock file this account cannot open -- where no writer of this account can
append either) the reader proceeds unlocked, as every reader did before, and
``audit_log._just_grew`` still covers the in-flight window there.

Rejected: holding the lock for the whole verify (it blocks every writer for
the read of a multi-megabyte log), and ``bash_jobs.cross_process_lock`` (it is
exclusive-only and proceeds unlocked at its deadline, which for a tamper check
would turn "could not look" into "looked").
"""
from __future__ import annotations

import os
import threading
from contextlib import contextmanager
from dataclasses import dataclass
from pathlib import Path
from typing import Iterator, Optional

try:
    import fcntl as _fcntl
except ImportError:          # pragma: no cover - non-POSIX
    _fcntl = None

#: How long a reader waits for the lock before it reports busy. One append
#: holds it for one line and three small marker writes; a wait this long is a
#: writer stuck, or a lock held by something else.
READ_LOCK_TIMEOUT_S = 2.0

#: Between attempts of a reader's non-blocking take. Short, so a reader
#: finds the gaps between appends of a busy writer.
_POLL_S = 0.002

#: Lock files this thread holds now. A flock taken on a second descriptor
#: conflicts with the first even in one process, so a reader nested inside
#: a writer's hold (``audit_restart`` scans the log it is about to restart)
#: would wait on itself and report busy. The holder already excludes every
#: other writer, so the nested reader reads under that hold.
_HELD = threading.local()


def lock_path(path: Path) -> Path:
    """The lock file beside ``path``: one spelling, one lock."""
    path = Path(path)
    return path.with_name(path.name + ".lock")


@contextmanager
def chain_lock(path: Path, *, shared: bool = False,
               timeout: Optional[float] = None) -> Iterator[bool]:
    """Hold the log's lock for the body; yield whether it may proceed.

    A writer (the default: exclusive, no deadline) waits as long as it takes
    -- other appends are what it waits for -- and a lock file it cannot open
    raises, as the append always did. A file system without ``flock`` still
    lets it write.

    A reader (``shared=True`` with a ``timeout``) yields False when the lock
    is still held at the deadline: the caller reports busy. It yields True
    when the lock is held, and also when there is no lock to take (see the
    module docstring).
    """
    from .audit_log import _open_private      # lazy: audit_log imports this
    # A reader never creates the lock file: a report does not change what it
    # reports on, and a log with no lock file beside it has no writer here
    # (the append creates the lock before it creates the log).
    held = _HELD.__dict__.setdefault("paths", set())
    key = os.path.realpath(str(lock_path(path)))
    if key in held:
        yield True
        return
    flags = os.O_RDONLY if shared else os.O_RDWR | os.O_CREAT
    try:
        fd = _open_private(lock_path(path), flags)
    except OSError:
        if not shared:
            raise
        yield True
        return
    try:
        if _fcntl is None:
            yield True
            return
        mode = _fcntl.LOCK_SH if shared else _fcntl.LOCK_EX
        got = _acquire(fd, mode, timeout)
        if got and not shared:      # only an exclusive hold covers a nested read
            held.add(key)
        try:
            yield got
        finally:
            held.discard(key)
    finally:
        os.close(fd)            # releases the flock with the descriptor


def _acquire(fd: int, mode: int, timeout: Optional[float]) -> bool:
    """Take ``mode`` on ``fd``; False only when the deadline passed.

    The loop lives in :mod:`delfin.agent.file_lock` (one place, 2026-12);
    this is the audit reader's action: an unexpected error is a file
    system without locks -- an unlocked read is still a read, so True.
    Contention here is classified by exception type, as it always was:
    a plain BlockingIOError means held, EACCES does not.
    """
    from . import file_lock

    def _held(exc: OSError) -> bool:
        return isinstance(exc, (BlockingIOError, InterruptedError))

    return file_lock.flock_with_deadline(fd, mode, timeout, poll_s=_POLL_S,
                                         busy=_held, on_unexpected=True)


@dataclass
class Snapshot:
    """What a verify reads, taken in one hold of the lock."""

    fd: Optional[int] = None        # the log, open; None when absent/refused
    size: int = 0
    head: Optional[dict] = None
    anchor: Optional[dict] = None
    anchor_error: str = ""
    checkpoint: Optional[dict] = None
    checkpoint_error: str = ""
    error: Optional[OSError] = None  # the log could not be opened (not ENOENT)
    busy: bool = False


@contextmanager
def take(path: Path, *, bounded: bool = False) -> Iterator[Snapshot]:
    """Yield the :class:`Snapshot` of ``path``; closes its descriptor after."""
    from . import audit_log as al
    snap = Snapshot()
    with chain_lock(path, shared=True, timeout=READ_LOCK_TIMEOUT_S) as ok:
        if not ok:
            snap.busy = True
        else:
            try:
                snap.fd = al._open_private(path, os.O_RDONLY)
                snap.size = os.fstat(snap.fd).st_size
            except FileNotFoundError:
                pass
            except OSError as exc:
                snap.error = exc
            snap.head = al._read_head(path)
            snap.anchor, snap.anchor_error = al._read_anchor(path)
            if bounded and snap.size > al.CHECKPOINT_BYTES:
                snap.checkpoint, snap.checkpoint_error = \
                    al._read_checkpoint(path)
    try:
        yield snap
    finally:
        if snap.fd is not None:
            os.close(snap.fd)


def read_span(fd: int, offset: int, size: int) -> bytes:
    """Bytes ``[offset:size]`` of the open log: the snapshot's bytes only,
    never what a writer appended after it."""
    chunks, pos = [], max(0, min(int(offset), size))
    while pos < size:
        chunk = os.pread(fd, min(1 << 20, size - pos), pos)
        if not chunk:
            break
        chunks.append(chunk)
        pos += len(chunk)
    return b"".join(chunks)


def busy_report(path: Path) -> dict:
    """The verify report when the lock could not be taken: no verdict.

    ``busy`` True, ``ok`` False and ``problems`` EMPTY: nothing was read, so
    nothing is certified intact and nothing is accused of an edit.
    """
    return {"path": str(path), "ok": False, "busy": True, "records": 0,
            "chained": 0, "legacy": 0, "keyed": 0, "unkeyed": 0,
            "problems": [], "verified_from": 0, "bytes_checked": 0,
            "notes": [f"busy: another process held {lock_path(path).name} "
                      f"for over {READ_LOCK_TIMEOUT_S:g} s, so the log and "
                      "its end markers were not read as one snapshot -- NOT "
                      "verified, and not a finding about the log"]}


__all__ = ["READ_LOCK_TIMEOUT_S", "Snapshot", "busy_report", "chain_lock",
           "lock_path", "read_span", "take"]
