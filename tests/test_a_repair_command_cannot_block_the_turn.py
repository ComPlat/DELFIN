"""A repair command cannot eat the turn, and leaves nothing when it ends.

``repair._apply_command`` ran the doctor's declared fix line with
``subprocess.run(command, shell=True, text=True, capture_output=True)``:
no timeout, stdin inherited, no session of its own. Applied from
``delfin-agent doctor --repair`` (cli) or the dashboard's /doctor repair
button, one such step blocked the whole call forever -- and a line
containing ``read`` waited on the parent's stdin, which is the terminal
the human is typing into.

Expected after routing the launch through ``contained_run.run_shell``:

* stdin is /dev/null, so a command that waits on input gets EOF and the
  step returns bounded -- whatever the terminal feeding DELFIN is doing;
* when the command ends, its whole process group ends with it, so a
  backgrounded child does not outlive the repair step;
* the result dict keeps its exact shape (ok / status / output / undo) --
  pinned by the control test, which passes on both trees.
"""
from __future__ import annotations

import os
import threading
import time

import pytest

from delfin.agent import repair as R


def _alive(pid: int) -> bool:
    try:
        os.kill(pid, 0)
    except ProcessLookupError:
        return False
    try:
        with open(f"/proc/{pid}/stat") as fh:
            return fh.read().split(")")[-1].split()[0] != "Z"
    except OSError:
        return True


def _wait_dead(pid, s=8.0):
    end = time.monotonic() + s
    while time.monotonic() < end and _alive(pid):
        time.sleep(0.05)
    return not _alive(pid)


def _command_step(command: str) -> dict:
    return {"id": 1, "check": "c", "kind": "command", "what": "w",
            "undo": "u", "command": command}


@pytest.fixture
def stdin_open_pipe():
    """fd 0 replaced by a pipe nobody writes to, restored after.

    pytest's fd-capture replaces fd 0 with an EMPTY FILE, so a child of
    the old code inherits an at-EOF stdin and its ``read`` returns at
    once -- the inherited-stdin bug would never show. A real terminal (or
    a pipe that stays open) is what blocks; this makes the child's stdin
    exactly that on both trees, so the test measures the launch, not the
    harness.
    """
    read_fd, write_fd = os.pipe()
    saved = os.dup(0)
    os.dup2(read_fd, 0)
    os.close(read_fd)
    try:
        yield
    finally:
        os.dup2(saved, 0)
        os.close(saved)
        os.close(write_fd)   # EOF for any child the test leaked


def test_a_command_that_waits_on_input_returns_bounded(stdin_open_pipe):
    # The brief's red case: step command 'read x'. Inherited stdin keeps
    # it alive forever (the pipe never writes); stdin /dev/null gives EOF.
    box: dict = {}

    def _run():
        box["outcome"] = R.apply(_command_step("read x; echo done"),
                                 approved=True)

    t = threading.Thread(target=_run, daemon=True)
    t.start()
    t.join(timeout=20)
    assert not t.is_alive(), "apply blocked on the step's stdin"
    outcome = box["outcome"]
    assert outcome["ok"] and "done" in outcome["output"]


def test_a_command_that_backgrounds_work_leaves_no_orphans(tmp_path):
    # The sleep writes to /dev/null so the captured pipes close when the
    # step's shell exits: on main the backgrounded sleep then survives the
    # step (reparented to init); through the owner its group ends with it.
    pidfile = tmp_path / "pid"
    step = _command_step(f"sleep 60 >/dev/null 2>&1 & echo $! > {pidfile}; exit 0")
    outcome = R.apply(step, approved=True)
    assert outcome["ok"], outcome
    deadline = time.monotonic() + 3.0
    pids: list[int] = []
    while time.monotonic() < deadline:
        try:
            pids = [int(p) for p in pidfile.read_text().split()]
        except OSError:
            pids = []
        if pids:
            break
        time.sleep(0.05)
    assert pids, "the step never recorded the child it started"
    for pid in pids:
        assert _wait_dead(pid), f"repair-step child {pid} outlived the step"


def test_the_command_timeout_is_generous_and_named():
    # Installs are slow: the bounded wait must not cut a pip install off.
    # The bound is a named constant, generous by construction.
    assert R.REPAIR_COMMAND_TIMEOUT_S >= 600


def test_a_command_that_overruns_its_time_returns_bounded(monkeypatch):
    # The timeout branch of _apply_command is a live path: with the bound
    # lowered, a hanging step comes back as a failed step carrying the
    # output so far -- apply() never raises and never waits for the hang.
    monkeypatch.setattr(R, "REPAIR_COMMAND_TIMEOUT_S", 0.6)
    outcome = R.apply(_command_step("echo first; sleep 60"), approved=True)
    assert outcome["ok"] is False
    assert "timed out" in outcome["status"]
    assert "first" in outcome["output"]


def test_the_launch_carries_the_generous_timeout(monkeypatch):
    # Without any patching, the step's launch is handed the real constant
    # (not None: an unbounded wait is the bug this fixes).
    import subprocess as sp

    from delfin.agent import repair as mod
    seen = {}

    def _spy(command, timeout=None):
        seen["timeout"] = timeout
        return sp.CompletedProcess(command, 0, "", "")

    monkeypatch.setattr(mod._contained, "run_shell", _spy)
    R.apply(_command_step("true"), approved=True)
    assert seen["timeout"] == mod.REPAIR_COMMAND_TIMEOUT_S >= 600


def test_the_result_shape_survives_the_move():
    # Control/pin (green on both trees): exit code, stdout+stderr merge,
    # status text, check/what/undo passthrough.
    ok = R.apply(_command_step("echo out; echo err >&2"), approved=True)
    assert ok["ok"] is True and ok["status"] == "ok"
    assert "out" in ok["output"] and "err" in ok["output"]
    bad = R.apply(_command_step("echo o; exit 4"), approved=True)
    assert bad["ok"] is False and bad["status"] == "exit 4"
    assert (bad["check"], bad["what"], bad["undo"]) == ("c", "w", "u")
