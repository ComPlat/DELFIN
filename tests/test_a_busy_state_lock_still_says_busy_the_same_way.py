"""A busy state lock still says busy the same way.

The flock-with-deadline loop moved out of ``endpoint_gate`` and
``daily_quota`` into ``file_lock`` (one place), but every visible answer
stayed: the TimeoutError text, the fd being closed on the way out, the
0o600 mode of the lock file, the public callers' swallowing. Nothing on
main pinned any of that -- this file does, and it passes IDENTICALLY on
origin/main and on the merged branch (the control of the move).

These drive the product entry points (``report_result`` is what the
stream loop calls after every request; ``count``/``correct_from_429`` are
the quota's whole public surface) -- not the lock helper.
"""
from __future__ import annotations

import errno
import fcntl
import json
import os

import pytest

from delfin.agent import daily_quota as DQ
from delfin.agent import endpoint_gate as G


URL = "https://kit.example.org/api/v1"


@pytest.fixture
def runtime(monkeypatch, tmp_path):
    """A private runtime directory, as the gate suites resolve it."""
    rt = tmp_path / "rt"
    rt.mkdir()
    monkeypatch.setenv("DELFIN_RUNTIME_DIR", str(rt))
    monkeypatch.delenv("DELFIN_ENDPOINT_MAX_CONCURRENCY", raising=False)
    monkeypatch.delenv("DELFIN_ENDPOINT_PER_MODEL_LIMIT", raising=False)
    monkeypatch.setattr("delfin.user_settings.load_settings", lambda: {})
    return rt


class _RateLimit(Exception):
    """Shaped like the provider exception the stream loop reports."""
    status_code = 429


def _hold(path):
    """Another open file description holding the flock, same process --
    a second os.open conflicts with the first (that is why
    audit_snapshot._HELD exists)."""
    fd = os.open(str(path), os.O_RDWR | os.O_CREAT, 0o600)
    fcntl.flock(fd, fcntl.LOCK_EX | fcntl.LOCK_NB)
    return fd


def _hold_forever(monkeypatch):
    """Make every _FileLock give up at a deadline that has already
    passed: the real lock is untouched, the code path is the busy one."""
    real = fcntl.flock

    def fake_flock(fd, mode):
        if mode & fcntl.LOCK_NB:
            raise OSError(errno.EWOULDBLOCK, "held by the fixture")
        return real(fd, mode)

    monkeypatch.setattr(fcntl, "flock", fake_flock)


# -- the gate's state lock ----------------------------------------------------

def test_the_gate_lock_file_is_created_read_only_for_the_owner(runtime):
    """The lock's MODE is part of the contract: 0o600, never 0o644."""
    g = G.EndpointGate(URL, "m")
    assert g.enabled
    G.report_result(g, base_url=URL, model="m", exception=_RateLimit())
    lock = g._dir() / "state.lock"
    assert lock.is_file(), "the congestion path did not take the state lock"
    assert oct(lock.stat().st_mode & 0o777) == "0o600"


def test_a_congested_result_still_halves_under_the_lock(runtime):
    """No contention: the product path folds the result exactly as
    before (control -- the ordinary path of the moved loop). The default
    limit is 16; one congestion signal halves it to 8."""
    g = G.EndpointGate(URL, "m")
    G.report_result(g, base_url=URL, model="m", exception=_RateLimit())
    state = json.loads((g._dir() / "state.json").read_text(encoding="utf-8"))
    assert state["limit"] == 8
    assert g.current_limit() == 8


def test_a_busy_state_lock_raises_the_same_text_with_no_fd_leak(
        runtime, monkeypatch):
    """Deadline passed while held: TimeoutError with the verbatim
    'state lock busy: <path>' text, and the half-open descriptor closed
    on the way out (main closed it; the lift must keep closing it)."""
    closed = []
    real_close = os.close

    def spy_close(fd):
        closed.append(fd)
        return real_close(fd)

    monkeypatch.setattr(os, "close", spy_close)
    monkeypatch.setattr(G, "_STATE_LOCK_TIMEOUT_S", 0.05)
    path = runtime / "state.lock"
    holder = _hold(path)
    try:
        with pytest.raises(TimeoutError) as seen:
            with G._FileLock(path):
                pass
    finally:
        fcntl.flock(holder, fcntl.LOCK_UN)
        real_close(holder)
    assert str(seen.value) == f"state lock busy: {path}"
    # the fd _FileLock opened is among those closed -- nothing leaked
    assert closed, "the busy path leaked its descriptor"


def test_report_result_swallows_a_busy_gate_lock(runtime, monkeypatch):
    """The stream loop's contract: report_result NEVER raises. With every
    lock attempt refused, it answers None and leaves the configured limit
    standing."""
    _hold_forever(monkeypatch)
    monkeypatch.setattr(G, "_STATE_LOCK_TIMEOUT_S", 0.01)
    g = G.EndpointGate(URL, "m")
    before = g.current_limit()
    G.report_result(g, base_url=URL, model="m", exception=_RateLimit())
    assert g.current_limit() == before


def test_a_real_lock_error_propagates_and_closes_the_fd(runtime, monkeypatch):
    """Not contention (here: EBADF from the filesystem): the gate's lock
    re-raises it instead of waiting, and closes the descriptor it opened
    on the way out -- exactly what main's inline loop did in its
    unexpected-errno branch. Passes on main: it is a control, and it
    kills any lift that forgets the cleanup around the helper call."""
    closed = []
    real_close = os.close

    def spy_close(fd):
        closed.append(fd)
        return real_close(fd)

    monkeypatch.setattr(os, "close", spy_close)

    def fake_flock(fd, mode):
        raise OSError(errno.EBADF, "descriptor gone")

    monkeypatch.setattr(fcntl, "flock", fake_flock)
    path = runtime / "gate_state.lock"
    with pytest.raises(OSError) as seen:
        with G._FileLock(path):
            pass
    assert seen.value.errno == errno.EBADF
    assert closed, "the error path leaked its descriptor"


# -- the quota's counter lock --------------------------------------------------

def test_the_quota_lock_file_is_0600(runtime):
    DQ.count("kit", n=1)
    key = DQ._provider_key("kit")
    lock = DQ.root_dir() / key / "state.lock"
    assert lock.is_file()
    assert oct(lock.stat().st_mode & 0o777) == "0o600"


def test_count_answers_none_when_the_lock_is_busy(runtime, monkeypatch):
    """count must never break a request: busy lock -> None, still no
    exception (the same swallowing main had)."""
    _hold_forever(monkeypatch)
    monkeypatch.setattr(DQ, "_STATE_LOCK_TIMEOUT_S", 0.01)
    assert DQ.count("kit", n=1) is None


def test_the_quota_lock_raises_the_same_text_with_no_fd_leak(
        runtime, monkeypatch):
    """Directly on the quota's own lock: same TimeoutError text as the
    gate's, fd closed on the way out. The public count() swallows the
    error, so only this pins its TYPE and TEXT."""
    closed = []
    real_close = os.close

    def spy_close(fd):
        closed.append(fd)
        return real_close(fd)

    monkeypatch.setattr(os, "close", spy_close)
    monkeypatch.setattr(DQ, "_STATE_LOCK_TIMEOUT_S", 0.05)
    path = runtime / "q.lock"
    holder = _hold(path)
    try:
        with pytest.raises(TimeoutError) as seen:
            with DQ._FileLock(path):
                pass
    finally:
        fcntl.flock(holder, fcntl.LOCK_UN)
        real_close(holder)
    assert str(seen.value) == f"state lock busy: {path}"
    assert closed, "the busy path leaked its descriptor"


def test_a_real_quota_lock_error_propagates_and_closes_the_fd(
        runtime, monkeypatch):
    """The quota twin of the gate's cleanup test: an error that is NOT
    contention must propagate unchanged AND close the descriptor the
    wrapper opened. If the bare raise after os.close were dropped, the
    helper's answer would be swallowed with it and ``if not got`` would
    fail on an unbound ``got`` (UnboundLocalError, not the OSError below)
    -- the with-body would never even run. Asserting the error IS the
    injected object pins propagation, not just that some error appeared.
    Passes on main as the control of the move; it kills the dropped-raise
    copy."""
    closed = []
    real_close = os.close

    def spy_close(fd):
        closed.append(fd)
        return real_close(fd)

    monkeypatch.setattr(os, "close", spy_close)

    boom = OSError(errno.EPERM, "no flock here")

    def fake_flock(fd, mode):
        raise boom

    monkeypatch.setattr(fcntl, "flock", fake_flock)
    path = runtime / "q_state.lock"
    with pytest.raises(OSError) as seen:
        with DQ._FileLock(path):
            pass
    assert seen.value is boom, "the real error was replaced, not propagated"
    assert closed, "the error path leaked its descriptor"


def test_correct_from_429_answers_none_when_the_lock_is_busy(
        runtime, monkeypatch):
    body = ("Daily request quota exceeded: 2,001 / 2,000 requests today; "
            "resets 2030-01-01T00:00:00Z")
    _hold_forever(monkeypatch)
    monkeypatch.setattr(DQ, "_STATE_LOCK_TIMEOUT_S", 0.01)
    assert DQ.correct_from_429("kit", body=body) is None


def test_a_quiet_count_still_increments(runtime):
    """Control on the ordinary path: the counter moves under the lock as
    before."""
    used = DQ.count("kit", n=2)
    assert used == 2
    assert DQ.count("kit", n=1) == 3


# -- the audit reader's action -------------------------------------------------

def test_the_audit_reader_proceeds_on_a_filesystem_without_locks(monkeypatch):
    """audit_snapshot._acquire's original reading, pinned verbatim (this
    passes on main too -- it is the control of the third lift): any error
    that is not a bare BlockingIOError/InterruptedError is "no flock
    here", and an unlocked read is still a read, so True. An EACCES is
    exactly that: the main code fell through to ``except OSError:
    return True``, the merged code says so through ``on_unexpected``."""
    import errno as _errno
    import fcntl as _fcntl
    import os

    from delfin.agent import audit_snapshot as AS

    def fake_flock(fd, mode):
        raise OSError(_errno.EACCES, "no flock here")

    monkeypatch.setattr(_fcntl, "flock", fake_flock)
    fd = os.open(os.devnull, os.O_RDONLY)
    try:
        assert AS._acquire(fd, _fcntl.LOCK_SH, 0.05) is True
    finally:
        os.close(fd)


def test_the_audit_reader_still_reports_busy_when_held(monkeypatch):
    """Contention (BlockingIOError) past the deadline stays False -- the
    busy report a verify needs; only the NO-LOCKS case is True."""
    import errno as _errno
    import fcntl as _fcntl
    import os

    from delfin.agent import audit_snapshot as AS

    def fake_flock(fd, mode):
        raise BlockingIOError(_errno.EWOULDBLOCK, "held")

    monkeypatch.setattr(_fcntl, "flock", fake_flock)
    fd = os.open(os.devnull, os.O_RDONLY)
    try:
        assert AS._acquire(fd, _fcntl.LOCK_SH, 0.05) is False
    finally:
        os.close(fd)


def test_an_audit_writer_waits_for_the_holder_instead_of_giving_up(
        tmp_path):
    """A writer (timeout=None) BLOCKS until the holder lets go -- the one
    answer the chain append depends on (it must never write a line
    unlocked, and "busy" is not an option for the appender). Passes on
    main, where _acquire(…, None) called the plain blocking flock; it
    kills any lift that turns the no-deadline branch into a 0 s busy
    wait. Holds are on the 0.15 s scale, asserted at 0.1 s."""
    import fcntl
    import os
    import threading
    import time

    from delfin.agent import audit_snapshot as AS

    log = tmp_path / "audit.log"
    log.write_bytes(b"")
    holder = os.open(str(AS.lock_path(log)),
                     os.O_RDWR | os.O_CREAT, 0o600)
    fcntl.flock(holder, fcntl.LOCK_EX | fcntl.LOCK_NB)
    threading.Timer(0.15, os.close, args=(holder,)).start()
    start = time.monotonic()
    with AS.chain_lock(log) as ok:      # the writer's entry: no deadline
        got = ok
    waited = time.monotonic() - start
    assert got is True, "the writer was refused instead of waiting"
    assert waited >= 0.1, "it did not actually wait for the holder"
