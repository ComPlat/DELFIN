"""A retired job manager leaves no thread and no signal handler behind.

``delfin.cli.main`` starts the global job manager for the whole process: a
SIGINT watchdog thread and handlers for SIGINT and SIGTERM. In a run they end
at exit. In the suite the watchdog stayed, polling with ``time.sleep``; a
later test that replaced ``time.sleep`` with a no-op turned it into a busy
loop, and one test file took 252-621 s in CI instead of 32 s. ``reset()`` now
ends the thread and puts the handlers back, the watchdog waits on an event,
and the suite resets the manager after every test (conftest).
"""

from __future__ import annotations

import signal
import threading
import time

import pytest

from delfin.workflows.scheduling.manager import GlobalJobManager


def _watchdogs():
    return [t for t in threading.enumerate()
            if t.name == "delfin-sigint-watchdog" and t.is_alive()]


def _handlers():
    return signal.getsignal(signal.SIGINT), signal.getsignal(signal.SIGTERM)


def _wait_until_none(seconds):
    end = time.monotonic() + seconds
    while _watchdogs() and time.monotonic() < end:
        time.sleep(0.01)
    return _watchdogs()


@pytest.fixture(autouse=True, scope="module")
def _the_suite_took_down_what_the_tests_left():
    """Checked after conftest's per-test teardown: the last test below leaves
    its manager running on purpose."""
    assert _watchdogs() == []
    before = _handlers()
    yield
    assert _wait_until_none(0.8) == []
    assert GlobalJobManager._instance is None
    assert _handlers() == before


def _start():
    manager = GlobalJobManager()
    manager.ensure_signal_handlers()
    assert len(_watchdogs()) == 1
    return manager


def test_reset_ends_the_watchdog_at_once_and_restores_the_handlers():
    before = _handlers()
    manager = _start()
    assert _handlers() == (manager._handle_sigint, manager._handle_sigterm)
    GlobalJobManager.reset()
    # Woken, not left to finish its 1 s interval.
    assert _wait_until_none(0.8) == []
    assert _handlers() == before


def test_reset_leaves_a_handler_installed_since_alone():
    def _theirs(signum, frame):
        raise AssertionError("not called")

    before = _handlers()
    _start()
    signal.signal(signal.SIGTERM, _theirs)
    try:
        GlobalJobManager.reset()
        assert _handlers() == (before[0], _theirs)
    finally:
        signal.signal(signal.SIGTERM, before[1])


def test_the_watchdog_never_calls_time_sleep(monkeypatch):
    seen = []
    real = time.sleep

    def _sleep(seconds):
        if threading.current_thread().name == "delfin-sigint-watchdog":
            seen.append(seconds)
        real(seconds)

    monkeypatch.setattr(time, "sleep", _sleep)
    _start()
    real(0.3)
    assert seen == []


def test_a_manager_a_test_leaves_running():
    """Left running for the module fixture above to find gone."""
    _start()


def test_reset_ends_the_stdin_monitor(monkeypatch):
    """The Ctrl+C byte monitor reads stdin or the tty in a loop of its own;
    a retired manager's monitor must not keep reading for the next one."""
    import os
    import sys

    read_end, write_end = os.pipe()

    class _Stdin:
        def fileno(self):
            return read_end

    monkeypatch.setattr(sys, "stdin", _Stdin())
    # The monitor starts only on a terminal; the pipe stands in for one.
    real_isatty = os.isatty
    monkeypatch.setattr(os, "isatty", lambda fd: fd == read_end or real_isatty(fd))
    try:
        _start()
        monitors = [t for t in threading.enumerate()
                    if t.name == "delfin-stdin-monitor" and t.is_alive()]
        assert len(monitors) == 1
        GlobalJobManager.reset()
        monitors[0].join(timeout=3.0)
        assert not monitors[0].is_alive()
    finally:
        os.close(write_end)
        os.close(read_end)
