"""``file_lock.flock_with_deadline`` takes, waits, and gives up -- and says
which of the three happened.

Red on origin/main for the plain reason it names: ``delfin/agent/file_lock``
does not exist there yet -- the module is the one-place owner this package
lifted the loop into, and every test below drives it.

Contention is produced with a SECOND file descriptor on the same file in
this very process: two ``os.open`` calls make two open file descriptions,
and a ``flock`` taken on one conflicts with the other even inside one
process (the fact ``audit_snapshot._HELD`` exists to work around). No
subprocess, no timing below tens of milliseconds, no host dependency.

What is NOT tested here is each site's deadline action -- that lives at
the callers and is pinned in
``test_a_busy_state_lock_still_says_busy_the_same_way.py``.
"""
from __future__ import annotations

import errno
import fcntl
import os
import time

import pytest

from delfin.agent import file_lock


def _open(tmp_path, name="x.lock"):
    return os.open(str(tmp_path / name), os.O_RDWR | os.O_CREAT, 0o600)


@pytest.fixture
def fd(tmp_path):
    handle = _open(tmp_path)
    yield handle
    os.close(handle)


def test_a_free_lock_is_taken_at_once(fd):
    assert file_lock.flock_with_deadline(
        fd, fcntl.LOCK_EX, 5.0) is True
    file_lock.flock_blocking(fd, fcntl.LOCK_UN)


def test_a_held_lock_times_out_and_says_false(tmp_path):
    """Held by another descriptor past the deadline: the helper returns
    False -- the caller decides what busy means, the helper does not."""
    holder = _open(tmp_path)
    taken = file_lock.flock_with_deadline(
        holder, fcntl.LOCK_EX, 5.0)
    assert taken is True
    try:
        start = time.monotonic()
        got = file_lock.flock_with_deadline(
            _open(tmp_path), fcntl.LOCK_EX, 0.2, poll_s=0.01)
        waited = time.monotonic() - start
    finally:
        os.close(holder)
    assert got is False
    assert waited >= 0.1, "returned busy before the deadline had a chance"


def test_a_lock_released_while_waiting_is_taken(tmp_path):
    """The loop RETRIES: a holder that lets go inside the deadline must
    not turn into a busy answer. (Mutant: give up on the first failure.)"""
    holder = _open(tmp_path)
    assert file_lock.flock_with_deadline(holder, fcntl.LOCK_EX, 5.0) is True

    import threading
    threading.Timer(0.05, os.close, args=(holder,)).start()
    fd2 = _open(tmp_path)
    try:
        got = file_lock.flock_with_deadline(fd2, fcntl.LOCK_EX, 3.0,
                                            poll_s=0.01)
    finally:
        os.close(fd2)
    assert got is True


def test_an_unexpected_error_propagates_by_default(fd, monkeypatch):
    """Not contention -> the caller's problem, unchanged. The state-file
    sites depend on this: a real error must not read as 'busy'."""
    boom = OSError(errno.EBADF, "bad descriptor")

    def fake_flock(h, mode):
        if mode & fcntl.LOCK_NB:
            raise boom

    monkeypatch.setattr(fcntl, "flock", fake_flock)
    with pytest.raises(OSError) as seen:
        file_lock.flock_with_deadline(fd, fcntl.LOCK_EX, 0.2, poll_s=0.01)
    assert seen.value is boom


def test_on_unexpected_answers_instead_of_raising(fd, monkeypatch):
    """The audit reader's policy: no locks here -> proceed unlocked (True).
    A caller wanting refusal passes False."""
    def fake_flock(h, mode):
        raise OSError(errno.EPERM, "no flock here")

    monkeypatch.setattr(fcntl, "flock", fake_flock)
    assert file_lock.flock_with_deadline(
        fd, fcntl.LOCK_EX, 0.2, poll_s=0.01, on_unexpected=True) is True
    assert file_lock.flock_with_deadline(
        fd, fcntl.LOCK_EX, 0.2, poll_s=0.01, on_unexpected=False) is False


def test_busy_predicate_overrides_the_errno_reading(fd, monkeypatch):
    """audit_snapshot classifies contention by exception TYPE (a bare
    EACCES OSError is unexpected there). The predicate closes the gap;
    here an EACCES counts as busy, so the wait ends False, not raised."""
    def fake_flock(h, mode):
        raise OSError(errno.EACCES, "held")

    monkeypatch.setattr(fcntl, "flock", fake_flock)
    assert file_lock.flock_with_deadline(
        fd, fcntl.LOCK_EX, 0.1, poll_s=0.01,
        busy=lambda exc: exc.errno == errno.EACCES) is False


def test_timeout_none_waits_like_the_blocking_call(fd):
    """timeout=None routes to the blocking take (audit writers always
    waited); an error there is swallowed the way _acquire always did."""
    assert file_lock.flock_blocking(fd, fcntl.LOCK_EX) is True
    file_lock.flock_blocking(fd, fcntl.LOCK_UN)


@pytest.mark.parametrize("errno_value", sorted(set(file_lock.BUSY_ERRNOS)))
def test_the_default_busy_reading_covers_every_contended_errno(fd, monkeypatch,
                                                               errno_value):
    """A default-reading copy that drops EACCES would silently turn a
    platform's contention answer into a raised error at the state-lock
    sites. All of BUSY_ERRNOS must wait, and end False at the deadline.
    """
    def fake_flock(h, mode):
        raise OSError(errno_value, "held")

    monkeypatch.setattr(fcntl, "flock", fake_flock)
    assert file_lock.flock_with_deadline(fd, fcntl.LOCK_EX, 0.1,
                                         poll_s=0.01) is False


def test_blocking_swallows_a_lockless_filesystem(fd, monkeypatch):
    def fake_flock(h, mode):
        raise OSError(errno.EPERM, "no flock here")

    monkeypatch.setattr(fcntl, "flock", fake_flock)
    assert file_lock.flock_blocking(fd, fcntl.LOCK_EX) is True


def test_a_module_without_posix_fcntl_refuses_instead_of_claiming_a_lock(
        tmp_path, monkeypatch):
    """No fcntl (non-POSIX) is NOT "the lock was taken": both entry points
    raise ImportError. Silencing either raise turns the wait loop into an
    AttributeError on ``None`` -- a caller that reads "no such module" as a
    lockless filesystem would write its state file unlocked."""
    monkeypatch.setattr(file_lock, "_fcntl", None)
    fd = _open(tmp_path)
    try:
        with pytest.raises(ImportError):
            file_lock.flock_with_deadline(fd, fcntl.LOCK_EX, 1.0)
        with pytest.raises(ImportError):
            file_lock.flock_blocking(fd, fcntl.LOCK_EX)
    finally:
        os.close(fd)


def test_a_deadline_hit_exactly_gives_up_without_another_attempt(
        fd, monkeypatch):
    """The boundary: contention seen at EXACTLY the deadline is busy, full
    stop -- no sleep-and-retry. ``>`` instead of ``>=`` loses the exact
    second and takes the lock the caller already decided to give up on, so
    the deadline stops being a bound on how long the wait can cost.

    The clock is a stand-in so the equality case is reached exactly, which
    a wall clock can never land on: the holder releases at the very instant
    the deadline passes."""
    class _Clock:
        def __init__(self, steps):
            self._steps = list(steps)
            self.slept = 0.0

        def monotonic(self):
            if len(self._steps) > 1:
                return self._steps.pop(0)
            return self._steps[0]

        def sleep(self, seconds):
            self.slept += seconds

    clock = _Clock([0.0, 1.0])          # deadline computed at 0, seen at 1.0
    monkeypatch.setattr(file_lock, "time", clock)
    calls = []

    def fake_flock(h, mode):
        calls.append(mode)
        if len(calls) == 1:
            raise OSError(errno.EWOULDBLOCK, "held right up to the deadline")
        return 0                        # the holder let go at that instant

    monkeypatch.setattr(fcntl, "flock", fake_flock)
    got = file_lock.flock_with_deadline(fd, fcntl.LOCK_EX, 1.0)
    assert got is False, "the deadline was not honoured at the exact second"
    assert clock.slept == 0.0, "it slept and retried after the deadline passed"
