"""The breaker turn (``<lock>.breaking``) of :mod:`delfin.agent.lock_break`
can neither be jammed by a planted sidecar nor stolen from a live breaker.

A caged command that can write ``.git`` can plant the sidecar of
``index.lock``. Whatever it plants (a dangling symlink, a directory, a
file that cannot be removed, a file dated years ahead), the break must
end within the turn wait, without a busy loop, and must not follow or
remove what is not a regular file. A breaker that is slow but alive keeps
its turn, and a breaker never ends a turn that is no longer its own.

Red on the head before owner records: the planted cases spun at full CPU
for ever, the future-dated sidecar blocked every break, and a live breaker
past the stale age lost its turn while its end deleted the successor's.
"""
from __future__ import annotations

import json
import os
import socket
import threading
import time

import pytest

from delfin.agent import lock_break as LB


def _bounded_break(lock, judged="old", bound=5.0):
    """Run one break in a daemon thread; (outcome, wall s, thread cpu s)."""
    box = {}

    def run():
        t, c = time.monotonic(), time.thread_time()
        box["r"] = LB.break_stale_lock(lock, judged, lambda text, _p: text)
        box["wall"], box["cpu"] = time.monotonic() - t, time.thread_time() - c

    th = threading.Thread(target=run, daemon=True)
    th.start()
    th.join(bound)
    assert not th.is_alive(), "the break never ended (spin on the sidecar)"
    return box["r"], box["wall"], box["cpu"]


@pytest.fixture
def lock(tmp_path, monkeypatch):
    monkeypatch.setattr(LB, "_SIDECAR_WAIT_S", 0.5)
    p = tmp_path / "x.lock"
    p.write_text("old", encoding="utf-8")
    return p


def _side(lock):
    return lock.with_name(lock.name + ".breaking")


def test_a_dangling_symlink_sidecar_is_busy_and_left_alone(lock, tmp_path):
    os.symlink(str(tmp_path / "nowhere"), _side(lock))
    outcome, wall, cpu = _bounded_break(lock)
    assert outcome == "busy" and lock.read_text() == "old"
    assert os.path.islink(_side(lock)) and not (tmp_path / "nowhere").exists()
    assert cpu < 0.5 * wall + 0.1, f"busy loop: {cpu:.2f}s cpu in {wall:.2f}s"


def test_an_old_directory_sidecar_is_busy_and_left_alone(lock):
    _side(lock).mkdir()
    then = time.time() - 3600
    os.utime(_side(lock), (then, then))
    outcome, wall, cpu = _bounded_break(lock)
    assert outcome == "busy" and _side(lock).is_dir()
    assert cpu < 0.5 * wall + 0.1, f"busy loop: {cpu:.2f}s cpu in {wall:.2f}s"


def test_a_stale_sidecar_that_cannot_be_moved_ends_in_busy(lock, monkeypatch):
    _side(lock).write_text("")
    then = time.time() - 3600
    os.utime(_side(lock), (then, then))
    real_rename, real_unlink = os.rename, os.unlink

    def refuse(fn):
        def wrapped(src, *a, **k):
            if str(src) == str(_side(lock)):
                raise PermissionError(1, "Operation not permitted", str(src))
            return fn(src, *a, **k)
        return wrapped

    monkeypatch.setattr(LB.os, "rename", refuse(real_rename))
    monkeypatch.setattr(LB.os, "unlink", refuse(real_unlink))
    from pathlib import Path
    monkeypatch.setattr(Path, "unlink",
                        lambda self, missing_ok=False: refuse(real_unlink)(self))
    outcome, wall, cpu = _bounded_break(lock)
    assert outcome == "busy" and lock.read_text() == "old"
    assert cpu < 0.5 * wall + 0.1, f"busy loop: {cpu:.2f}s cpu in {wall:.2f}s"


def test_a_sidecar_dated_far_ahead_counts_as_stale(lock):
    _side(lock).write_text("")
    ahead = time.time() + 10 * 365 * 86400
    os.utime(_side(lock), (ahead, ahead))
    outcome, _wall, _cpu = _bounded_break(lock)
    assert outcome == "broken"
    assert not lock.exists() and not _side(lock).exists()


def test_a_fresh_sidecar_of_an_ended_breaker_is_taken_over(lock):
    import subprocess
    import sys
    child = subprocess.Popen([sys.executable, "-c", "pass"])
    child.wait()
    _side(lock).write_text(json.dumps({"pid": child.pid, "start": "1",
                                       "host": socket.gethostname(),
                                       "nonce": "dead"}))
    outcome, _wall, _cpu = _bounded_break(lock)
    assert outcome == "broken" and not _side(lock).exists()


def test_a_slow_live_breaker_keeps_its_turn_past_the_stale_age(
        lock, monkeypatch):
    """B1 holds its turn longer than the stale age; B2, arriving meanwhile,
    must wait rather than take the turn over, and B1's end must not delete
    a sidecar B2 created after it."""
    monkeypatch.setattr(LB, "_SIDECAR_STALE_S", 0.2)
    monkeypatch.setattr(LB, "_SIDECAR_WAIT_S", 5.0)
    inside, overlap, done = set(), [], {}

    def breaker(name, hold_s):
        def tok(raw, _path):
            inside.add(name)
            if len(inside) > 1:
                overlap.append(sorted(inside))
            time.sleep(hold_s)
            inside.discard(name)
            return "not-judged"            # keep the lock: turns under test
        done[name] = LB.break_stale_lock(lock, "old", tok)

    b1 = threading.Thread(target=breaker, args=("B1", 1.0), daemon=True)
    b1.start()
    time.sleep(0.4)                        # B1's sidecar is now past 0.2 s
    b2 = threading.Thread(target=breaker, args=("B2", 0.3), daemon=True)
    b2.start()
    b1.join(10)
    b2.join(10)
    assert overlap == [], f"two breakers inside one turn: {overlap}"
    assert done == {"B1": "reclaimed", "B2": "reclaimed"}
    assert not _side(lock).exists() and lock.read_text() == "old"


def test_a_turn_ends_only_while_the_sidecar_is_still_its_own(lock):
    side, record = LB._take_turn(lock)
    successor = json.dumps({"pid": os.getpid(), "nonce": "successor"})
    os.unlink(side)
    side.write_text(successor)             # the turn passed on meanwhile
    LB._end_turn(side, record)
    assert side.read_text() == successor
    assert [p.name for p in lock.parent.iterdir()
            if p.name.startswith(side.name + ".")] == []
