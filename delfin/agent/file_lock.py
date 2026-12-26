"""One ``flock``-with-deadline acquire loop, shared by every state file.

Three modules grew the same loop independently (2026-12 sweep x-one-place):
``endpoint_gate._FileLock``, its byte-identical twin ``daily_quota._FileLock``,
and ``audit_snapshot._acquire``. The loop is the boring part -- take the lock
non-blocking, poll, stop at a deadline -- and copies of it had already begun
to drift (poll interval 0.02 s vs 0.002 s, one line over the width the other
kept). What genuinely differs per user is the *deadline action*: what happens
when the deadline passes, and what an unexpected ``OSError`` means. That
decision stays at each call site; the loop lives only here. The gate's
and the quota's identical give-up action (``TimeoutError``) is
:class:`DeadlineLock`, so neither module keeps a lock class of its own.

The kernel releases an ``flock`` when the descriptor closes or the holder
dies, so nothing here tracks owners -- a wedged holder shows up as this
function returning ``False``, which is each caller's cue to fail or proceed
by its own policy. ``bash_jobs.cross_process_lock`` deliberately keeps its
own loop: its give-up action is to proceed UNLOCKED under a lease, a policy
this helper's contract cannot express (see the one-place test).
"""
from __future__ import annotations

import errno
import os
import time
from pathlib import Path
from typing import Callable, Optional

try:
    import fcntl as _fcntl
except ImportError:          # pragma: no cover - non-POSIX
    _fcntl = None

#: Errno a non-blocking ``flock`` reports when somebody else holds the
#: lock (EWOULDBLOCK and EAGAIN are the same value; EACCES appears on some
#: platforms for the same situation).
BUSY_ERRNOS = (errno.EWOULDBLOCK, errno.EAGAIN, errno.EACCES)

#: Between attempts. Short enough that a caller whose holder releases
#: quickly barely notices the wait.
POLL_S = 0.02


def _busy_by_errno(exc: OSError) -> bool:
    """The default reading of a ``flock`` error: these errnos mean
    "someone holds it, retry"; anything else is a real error."""
    return exc.errno in BUSY_ERRNOS


def flock_with_deadline(fd: int, mode: int, timeout: Optional[float], *,
                        poll_s: float = POLL_S,
                        busy: Optional[Callable[[OSError], bool]] = None,
                        on_unexpected: Optional[bool] = None,
                        ) -> bool:
    """Take ``mode`` on ``fd``, retrying until ``timeout`` seconds passed.

    ``True`` when the lock was taken, ``False`` when the deadline passed
    while it was still held by someone else -- the caller's own deadline
    action (raise, skip, proceed) is deliberately not made here. Any error
    the caller's ``busy`` predicate does not classify as contention is the
    *unexpected* case: by default it propagates unchanged; a caller for
    which "this file system has no locks" is an answer rather than an
    error passes ``on_unexpected=True`` (a reader that may proceed
    unlocked) or ``False``. ``timeout=None`` means the same as
    :func:`flock_blocking`.

    ``busy`` receives every :class:`OSError` from the non-blocking try and
    returns whether to keep waiting; the default is :func:`_busy_by_errno`.
    """
    if _fcntl is None:
        raise ImportError("flock needs POSIX fcntl")   # fail closed
    if timeout is None:
        return flock_blocking(fd, mode)
    check = busy if busy is not None else _busy_by_errno
    deadline = time.monotonic() + timeout
    while True:
        try:
            _fcntl.flock(fd, mode | _fcntl.LOCK_NB)
            return True
        except OSError as exc:
            if not check(exc):
                if on_unexpected is None:
                    raise
                return on_unexpected
            if time.monotonic() >= deadline:
                return False
            time.sleep(poll_s)


def flock_blocking(fd: int, mode: int) -> bool:
    """Take ``mode`` and wait as long as it takes; True once the call
    returned, including an error-swallowed pass (no deadline to fail)."""
    if _fcntl is None:
        raise ImportError("flock needs POSIX fcntl")   # fail closed
    try:
        _fcntl.flock(fd, mode)
    except OSError:
        pass                # a file system without locks: still written
    return True


class DeadlineLock:
    """An exclusive ``flock`` on a lock file, given up after *timeout* s.

    The state lock ``endpoint_gate`` and ``daily_quota`` each carried as a
    byte-identical ``_FileLock`` class: the lock file is created 0600, the
    lock is taken with :func:`flock_with_deadline`, a deadline that passes
    raises ``TimeoutError("state lock busy: <path>")``, an error that is
    not contention propagates, and on every failure the descriptor is
    closed before the exception leaves.
    """

    def __init__(self, path: Path, timeout: float) -> None:
        self._path = path
        self._timeout = timeout

    def __enter__(self) -> "DeadlineLock":
        if _fcntl is None:
            raise ImportError("flock needs POSIX fcntl")   # fail closed
        self._fd = os.open(str(self._path), os.O_RDWR | os.O_CREAT, 0o600)
        try:
            got = flock_with_deadline(self._fd, _fcntl.LOCK_EX, self._timeout)
        except BaseException:
            os.close(self._fd)
            raise
        if not got:
            os.close(self._fd)
            raise TimeoutError(f"state lock busy: {self._path}") from None
        return self

    def __exit__(self, *exc) -> None:
        try:
            _fcntl.flock(self._fd, _fcntl.LOCK_UN)
        finally:
            os.close(self._fd)
