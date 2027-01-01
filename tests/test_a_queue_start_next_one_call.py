"""The queue starter: one start per call, MAXQ honoured, kill switch, lock,
quiet window -- all driven through the real verb handler.

Red on origin/main: ``delfin/agent/swarm/start_gate.py`` does not exist there
(``git grep -c "" -- delfin/agent/swarm/start_gate.py`` -> exit 1), so every
import of it fails and no assertion about the queue can run.

Every test drives the real product path -- ``cli_swarm.main(["swarm",
"queue", "start-next", ...])`` for the verb, ``start_gate.start_next`` for
the one-call semantics -- with stand-in inputs under $TMPDIR: no live swarm,
no host state, no network.
"""
from __future__ import annotations

import json
import time
from pathlib import Path

from conftest import child_env

import pytest

from delfin.agent import cli_swarm
from delfin.agent.swarm import start_gate
from delfin.agent.swarm.start_gate import (
    GateError, QueueFull, QueueQuiet, QueueStopped)


@pytest.fixture
def env(tmp_path, monkeypatch):
    """An isolated waves root, HOME and queue file; the gate itself reads
    its settings from the cfg passed in, so nothing host-bound is read."""
    waves = tmp_path / "waves"
    waves.mkdir()
    monkeypatch.setenv("HOME", str(tmp_path))
    monkeypatch.setattr("delfin.agent.swarm.wave._DEFAULTS",
                        dict(__import__("delfin.agent.swarm.wave",
                                        fromlist=["x"])._DEFAULTS,
                             waves_root=str(waves)))
    queue = tmp_path / "queue.json"
    return tmp_path, waves, queue


def _cfg(tmp, queue, **overrides):
    base = dict(start_gate.DEFAULTS,
                start_gate_queue_file=str(queue),
                start_gate_queue_kill_switch="",
                start_gate_quiet_window="",
                start_gate_queue_max_alive=0,
                start_gate_host_light={})  # the light block off
    base.update(overrides)
    return base


def _run(waves, name):
    """A run directory with a readable tasks.json (the starter needs it)."""
    d = waves / name
    d.mkdir(parents=True, exist_ok=True)
    (d / "tasks.json").write_text(json.dumps([{"id": "t1"}]))
    return name


# -- one start per call --------------------------------------------------------------

def test_start_next_starts_only_the_head(env, monkeypatch):
    """One call starts the queue's head run only; the rest stay queued."""
    tmp, waves, queue = env
    _run(waves, "r1"); _run(waves, "r2"); _run(waves, "r3")
    queue.write_text(json.dumps(["r1", "r2", "r3"]))
    cfg = _cfg(tmp, queue, start_gate_host_light={})
    started = []

    def _fake_h_start(run, tasks, repo, *rest):
        started.append(run)
        # ``h_start`` returns a JSON string (``mcp_server._answer``); the
        # stand-in must look like the handler or it proves the stand-in.
        return json.dumps({"ok": True, "run": run})

    import delfin.agent.swarm.mcp_server as M
    monkeypatch.setattr(M, "h_start", _fake_h_start)
    # the gate itself: pass (the per-refusal tests prove the refusals)
    monkeypatch.setattr(start_gate, "check",
                        lambda spec, run="", **kw: start_gate.Verdict(0, ""))
    out = start_gate.start_next(cfg)
    assert out["started"] == "r1"
    assert out["queue_left"] == ["r2", "r3"]
    assert started == ["r1"], "one call must start exactly the head run"


def test_empty_queue_is_not_a_refusal(env):
    """An empty queue answers 'the queue is empty', rc 0 -- not an error."""
    tmp, waves, queue = env
    queue.write_text(json.dumps([]))
    cfg = _cfg(tmp, queue)
    out = start_gate.start_next(cfg)
    assert out["started"] == ""
    assert "empty" in out["why"]


def test_unreadable_queue_file_fails_closed(env):
    """A queue file that cannot be read is a refusal, never an empty queue
    (fail closed): rc 1, reason names the file."""
    tmp, waves, queue = env
    queue.write_text("{ not json")
    cfg = _cfg(tmp, queue)
    with pytest.raises(GateError) as exc:
        start_gate.start_next(cfg)
    assert "queue file" in str(exc.value)


# -- MAXQ -----------------------------------------------------------------------------

def test_maxq_holds_the_queue(env, monkeypatch):
    """MAXQ alive queue-started runs: the queue waits (rc 13)."""
    tmp, waves, queue = env
    _run(waves, "r1"); _run(waves, "r2")
    queue.write_text(json.dumps(["r1", "r2"]))
    cfg = _cfg(tmp, queue, start_gate_queue_max_alive=1)
    # r1 has a live member: the queue's alive count is 1 == MAXQ
    monkeypatch.setattr("delfin.agent.swarm.wave.live_members",
                        lambda *a, **kw: [{"run": "r1", "alive": True}])
    with pytest.raises(QueueFull) as exc:
        start_gate.start_next(cfg)
    assert exc.value.rc == 13


# -- kill switch ----------------------------------------------------------------------

def test_kill_switch_holds_the_queue(env):
    """The kill-switch file exists: rc 11, nothing is started."""
    tmp, waves, queue = env
    kill = tmp / "KILL"
    kill.write_text("")
    cfg = _cfg(tmp, queue, start_gate_queue_kill_switch=str(kill))
    with pytest.raises(QueueStopped) as exc:
        start_gate.start_next(cfg)
    assert exc.value.rc == 11
    assert "kill switch" in str(exc.value)


def test_swarm_stop_holds_the_queue(env, monkeypatch):
    """The swarm's own emergency stop holds the queue too."""
    tmp, waves, queue = env
    (waves / "EMERGENCY_STOPPED").write_text("")
    cfg = _cfg(tmp, queue)
    with pytest.raises(QueueStopped):
        start_gate.start_next(cfg)


# -- quiet window ---------------------------------------------------------------------

def test_quiet_window_is_a_setting_not_a_constant(env):
    """The window comes from the setting; empty is off everywhere."""
    tmp, waves, queue = env
    cfg = _cfg(tmp, queue, start_gate_quiet_window="")
    assert start_gate._quiet_now(cfg) is False
    # inside the window: "from-to" minutes of the hour
    import datetime
    inside = datetime.datetime(2026, 1, 1, 10, 25).timestamp()
    cfg2 = _cfg(tmp, queue, start_gate_quiet_window="20-35")
    assert start_gate._quiet_now(cfg2, now=inside) is True
    outside = datetime.datetime(2026, 1, 1, 10, 40).timestamp()
    assert start_gate._quiet_now(cfg2, now=outside) is False


def test_quiet_window_refusal_carries_its_code(env, monkeypatch):
    """A start inside the window refuses with the starter's code (rc 12)."""
    tmp, waves, queue = env
    _run(waves, "r1")
    queue.write_text(json.dumps(["r1"]))
    cfg = _cfg(tmp, queue, start_gate_quiet_window="0-60")  # every minute
    with pytest.raises(QueueQuiet) as exc:
        start_gate.start_next(cfg)
    assert exc.value.rc == 12


# -- the lock -------------------------------------------------------------------------

def test_two_calls_never_overlap(env, monkeypatch, tmp_path):
    """The lock (wave._flock) is held for the whole call: two real
    processes never overlap. A thread cannot prove this -- flock is per
    open file description and two threads share the module-level fcntl --
    so the second call runs as a child process that cannot take the lock
    the parent holds."""
    tmp, waves, queue = env
    _run(waves, "r1")
    queue.write_text(json.dumps(["r1"]))
    cfg = _cfg(tmp, queue)
    # The child reads its config from ~/.delfin_settings.json (HOME=tmp), so
    # write the same settings there: waves_root, the queue file, and the
    # start_gate keys. The child's real gate then refuses (no light file),
    # which is safe: it never reaches a member start.
    (tmp / ".delfin_settings.json").write_text(json.dumps(
        {"agent": {"swarm": cfg}}))
    from delfin.agent.swarm import wave
    lock_path = queue.parent / ".queue-start.lock"
    # _flock is a contextmanager: __enter__ opens the file and takes the
    # flock, __exit__ releases it (measured on the base).
    held_cm = wave._flock(lock_path)
    held = held_cm.__enter__()
    assert held is True, "the parent did not take the lock"
    import subprocess
    import sys
    import os
    child = subprocess.Popen(
        [sys.executable, "-c",
         "import sys; sys.path.insert(0, '.');"
         "from delfin.agent.swarm import start_gate;"
         "raise SystemExit(start_gate.cmd_queue_main([]))"],
        stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True,
        # The suite's own isolated child environment (conftest.child_env: a
        # private HOME, DELFIN_SCRATCH_STATE, no credentials) -- this child
        # imports start_gate, so without it the child resolves its ~/.delfin
        # sinks against the real home. This test's own tmp keeps its
        # settings file where the child reads it.
        env={**child_env(tmp_path), "PYTHONPATH": str(tmp), "HOME": str(tmp)})
    # The child must NOT finish while the lock is held (it waits for the
    # lock; wave._flock default waits, it does not give up).
    try:
        child.wait(timeout=0.5)
        out, err = child.communicate()
        raise AssertionError(
            f"the child ran while the lock was held: {out!r} {err!r}")
    except subprocess.TimeoutExpired:
        pass  # the child is still waiting for the lock: correct
    finally:
        held_cm.__exit__(None, None, None)  # let the child through
    try:
        out, err = child.communicate(timeout=30)
    except subprocess.TimeoutExpired:
        child.kill()
        out, err = child.communicate()
        raise AssertionError("the child never finished after the lock freed")
    # The child completed after the lock freed. Its own gate refuses (no
    # light file), so it exits non-zero WITHOUT starting a member -- that is
    # the safe outcome; what this test proves is the lock serialised it.
    assert child.returncode != 0 or "started" in out, \
        f"the child gave no coherent answer after the lock freed: {out!r}"


# -- the verb through the real entry point --------------------------------------------

def test_queue_verb_through_cli(env, monkeypatch):
    """``delfin-agent swarm queue start-next`` reaches the starter and
    returns the gate's refusal code (a refused gate rc, not a crash)."""
    tmp, waves, queue = env
    _run(waves, "r1")
    queue.write_text(json.dumps(["r1"]))
    cfg = _cfg(tmp, queue)
    monkeypatch.setattr(start_gate, "settings", lambda c=None: cfg)
    # the gate refuses (rc 6, the orphan rule): the verb exits 6
    monkeypatch.setattr(start_gate, "check",
                        lambda spec, run="", **kw:
                        start_gate.Verdict(6, "orphans > 0"))
    rc = cli_swarm.main(["queue", "start-next"])
    assert rc == 6


def test_queue_verb_success_through_cli(env, monkeypatch):
    """With the gate passing and a live start, the verb exits 0 and prints
    the starter's answer."""
    tmp, waves, queue = env
    _run(waves, "r1")
    queue.write_text(json.dumps(["r1"]))
    cfg = _cfg(tmp, queue)
    monkeypatch.setattr(start_gate, "settings", lambda c=None: cfg)
    monkeypatch.setattr(start_gate, "check",
                        lambda spec, run="", **kw: start_gate.Verdict(0, ""))
    import delfin.agent.swarm.mcp_server as M
    monkeypatch.setattr(M, "h_start",
                        lambda run, tasks, repo, *rest: json.dumps({"ok": True}))
    rc = cli_swarm.main(["queue", "start-next"])
    assert rc == 0


def test_queue_verb_unknown_verbatim_refuses(env):
    """``queue`` with anything but start-next is a usage refusal (rc 2)."""
    import argparse
    ns = argparse.Namespace(queue_cmd="stop-everything")
    rc = start_gate.cmd_queue(ns)
    assert rc == 2