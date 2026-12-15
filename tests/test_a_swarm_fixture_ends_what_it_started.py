"""The two duties ``_swarm_stand_ins`` gives a swarm fixture, on real processes.

A fixture's stand-in member is a real process in its own session, and a
fabricated member record carries a pid nobody started. Measured before this
helper: one serial run of four swarm test files left four ``sleep:120``
stand-ins running after their tests, and a stop over fabricated records
called ``killpg`` on pids 900000 and up, which on a host with ``pid_max``
4194304 can be a process.
"""

from __future__ import annotations

import os
import signal
import subprocess
import sys

import pytest

import _swarm_stand_ins as stand_ins


def _stand_in(script) -> subprocess.Popen:
    script.write_text("import time\ntime.sleep(120)\n")
    return subprocess.Popen([sys.executable, str(script)],
                            stdin=subprocess.DEVNULL, start_new_session=True)


@pytest.mark.skipif(not os.path.isdir("/proc/self"),
                    reason="no /proc on this host: what a recorded pid runs "
                           "now is read from /proc/<pid>/cmdline")
def test_the_fixtures_own_stand_ins_are_ended_and_nothing_else(tmp_path):
    mine = [_stand_in(tmp_path / "member.py") for _ in range(2)]
    (tmp_path / "other").mkdir()
    other = _stand_in(tmp_path / "other" / "member.py")
    try:
        # ``other`` is in the list too: a recorded pid that does not run the
        # fixture's script (the number went to another process) is left alone.
        ended = stand_ins.end_stand_ins([*mine, other], tmp_path / "member.py")
        assert sorted(ended) == sorted(p.pid for p in mine), ended
        for p in mine:
            assert p.wait(timeout=10) == -signal.SIGKILL
        assert other.poll() is None, "a process not running the script was ended"
        assert stand_ins.end_stand_ins(mine, tmp_path / "member.py") == []
    finally:
        for p in (*mine, other):
            if p.poll() is None:
                p.kill()
            p.wait(timeout=10)


def test_the_launches_of_a_test_are_recorded_where_the_product_starts_them(
        monkeypatch):
    from delfin.agent.swarm import wave
    kept = []
    monkeypatch.setattr(wave, "_keep_child", lambda proc: kept.append(proc) or proc)
    launched = stand_ins.started_by(monkeypatch, wave)
    token = object()
    assert wave._keep_child(token) is token
    assert launched == [token] and kept == [token]


def test_a_signal_for_a_fabricated_pid_fails_the_test(monkeypatch):
    first = stand_ins.no_signal_for_a_fabricated_pid(monkeypatch)
    assert first == stand_ins.FABRICATED_FROM
    for send in (os.kill, os.killpg):
        with pytest.raises(AssertionError, match="fabricated member pid"):
            send(first + 3, signal.SIGTERM)
    # Every other pid still gets its signal, and asking (signal 0) sends none.
    child = subprocess.Popen([sys.executable, "-c", "import time; time.sleep(120)"],
                             stdin=subprocess.DEVNULL)
    try:
        os.kill(child.pid, signal.SIGTERM)
        assert child.wait(timeout=10) == -signal.SIGTERM
    finally:
        if child.poll() is None:
            child.kill()
            child.wait(timeout=10)
    try:
        os.kill(first + 3, 0)
    except OSError:
        pass
