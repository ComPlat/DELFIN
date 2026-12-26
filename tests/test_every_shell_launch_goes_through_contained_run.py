"""Every shell=True launch goes through contained_run.run_shell.

Two launches bypassed ``delfin.agent.contained_run.run_shell`` on the
baseline, each with a measured consequence:

* ``status_line.render_status_line`` ran the user's statusLine command with
  ``subprocess.run(cmd, shell=True, timeout=...)``. The timeout ended only
  ``/bin/sh``; a background child of the statusLine command survived each
  refresh, so every status refresh orphaned one more process. RED on the
  baseline: ``sleep 30 & ...; sleep 30`` with ``timeout_s=0.3`` leaves both
  sleeps alive after ``render_status_line`` returns. GREEN on the branch:
  the whole process group is ended and the render returns "".

* ``repair._apply_command`` ran the declared remedy line with
  ``subprocess.run(command, shell=True, ...)`` with no timeout and no
  session. The command shared the caller's session and could block the
  turn forever. RED on the baseline: the child is in the caller's session,
  and a 0.5 s budget is not applied (the command runs to completion). GREEN
  on the branch: the child leads its own session, a generous named
  ``REPAIR_COMMAND_TIMEOUT_S`` (900 s) bounds it, a timed-out step returns
  ``ok=False`` naming the bound, and nothing it started survives.

Behaviour that is merely moved is pinned here too (green on both): output
text and order, exit-status wording, ``ok`` flag, inherited environment,
statusLine stdin payload and the 240-char cap.
"""

from __future__ import annotations

import json
import os
import sys
import time
from pathlib import Path

from delfin.agent import contained_run
from delfin.agent import repair
from delfin.agent import status_line as SL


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


def _wait_dead(pid: int, s: float = 6.0) -> bool:
    end = time.monotonic() + s
    while time.monotonic() < end and _alive(pid):
        time.sleep(0.05)
    return not _alive(pid)


def _kill_leftover(pids: list[int]) -> None:
    for pid in pids:
        try:
            os.kill(pid, 9)
        except OSError:
            pass


def _pids_in(path: Path) -> list[int]:
    if not path.exists():
        return []
    return [int(x) for x in path.read_text().split() if x.strip().isdigit()]


def _status_line_home(tmp_path, command: str, **spec):
    home = tmp_path / "home"
    (home / ".delfin").mkdir(parents=True, exist_ok=True)
    sl = {"command": command, **spec}
    (home / ".delfin" / "settings.json").write_text(
        json.dumps({"statusLine": sl}), encoding="utf-8")
    return home


def _render(tmp_path, monkeypatch, command: str, **spec) -> tuple[str, str]:
    home = _status_line_home(tmp_path, command, **spec)
    monkeypatch.setattr(SL.Path, "home", classmethod(lambda cls: home))
    ws = tmp_path / "ws"
    ws.mkdir(exist_ok=True)
    ctx = SL.StatusContext(workspace=ws, mode="default")
    return SL.render_status_line(ctx), str(ws)


# ---------------------------------------------------------------------------
# statusLine: the whole process group ends, no orphans on refresh
# ---------------------------------------------------------------------------

def test_a_statusline_command_leaves_no_orphan_on_timeout(tmp_path, monkeypatch):
    """RED on the baseline: subprocess.run(timeout=) killed only /bin/sh, so
    both sleeps survived the render. GREEN: contained_run.run_shell ends the
    whole group."""
    pidfile = tmp_path / "pids"
    cmd = (f"sleep 30 & echo $! >> {pidfile}; "
           f"sleep 30 & echo $! >> {pidfile}; sleep 30")
    try:
        out, _ = _render(tmp_path, monkeypatch, cmd, timeout_s=0.3)
        pids = _pids_in(pidfile)
        assert len(pids) >= 2, f"expected the command to start its children, got {pids}"
        assert out == ""
        dead = [_wait_dead(pid) for pid in pids]
        assert all(dead), f"orphaned statusLine children still alive: {pids} {dead}"
    finally:
        _kill_leftover(_pids_in(pidfile))


def test_a_statusline_command_left_running_after_exit_is_ended(tmp_path, monkeypatch):
    """A background child launched with ``&`` must not outlive the render even
    when the shell itself exits normally."""
    pidfile = tmp_path / "pids"
    cmd = f"sleep 30 & echo $! >> {pidfile}; echo done"
    try:
        out, _ = _render(tmp_path, monkeypatch, cmd, timeout_s=5.0)
        assert out == "done"
        pids = _pids_in(pidfile)
        assert pids, "the command must have started the background sleep"
        assert all(_wait_dead(pid) for pid in pids), f"orphan survived: {pids}"
    finally:
        _kill_leftover(_pids_in(pidfile))


# ---------------------------------------------------------------------------
# statusLine: moved behaviour pinned (green on both sides)
# ---------------------------------------------------------------------------

def test_a_statusline_command_keeps_output_trim_and_cap(tmp_path, monkeypatch):
    out, _ = _render(tmp_path, monkeypatch, "printf '  CUSTOM  '")
    assert out == "CUSTOM"
    out_long, _ = _render(tmp_path, monkeypatch, "printf '%0300d' 0")
    assert len(out_long) == 240
    out_fail, _ = _render(tmp_path, monkeypatch, "exit 1")
    assert out_fail == ""


def test_a_statusline_command_receives_the_payload_and_the_environment(
        tmp_path, monkeypatch):
    monkeypatch.setenv("DELFIN_STATUS_ENV_PROBE", "inherited-ok")
    cmd = (f"{sys.executable} -c \"import json,sys,os; "
           "p=json.load(sys.stdin); "
           "print(p['mode']+'|'+os.environ['DELFIN_STATUS_ENV_PROBE'])\"")
    out, _ = _render(tmp_path, monkeypatch, cmd)
    assert out == "default|inherited-ok"


def test_a_statusline_command_runs_in_the_workspace_directory(
        tmp_path, monkeypatch):
    """The statusLine command runs with cwd = the context's workspace; with
    no workspace the launcher gets no cwd and the command still runs."""
    out, ws = _render(tmp_path, monkeypatch, "pwd")
    assert out == ws, (out, ws)
    home = _status_line_home(tmp_path, "printf 'no-ws-ok'")
    monkeypatch.setattr(SL.Path, "home", classmethod(lambda cls: home))
    ctx = SL.StatusContext(workspace=None, mode="default")
    assert SL.render_status_line(ctx) == "no-ws-ok"


def test_a_statusline_timeout_still_renders_empty(tmp_path, monkeypatch):
    t0 = time.monotonic()
    out, _ = _render(tmp_path, monkeypatch, "sleep 30", timeout_s=0.2)
    assert out == ""
    # The timeout must actually bound the render: a 30 s sleep with a 0.2 s
    # budget returns in about a second, never after the sleep ends.
    assert time.monotonic() - t0 < 8.0


# ---------------------------------------------------------------------------
# repair command step: bounded, own session, group ended
# ---------------------------------------------------------------------------

def _repair_step(command: str) -> dict:
    row = {"check": "test runner", "status": "WARN", "detail": "d",
           "fix": "f", "command": command}
    return repair.plan([row])[0]


def test_repair_command_runs_in_its_own_session():
    """RED on baseline: subprocess.run inherited the caller's session.
    GREEN: contained_run.run_shell starts a new session."""
    step = _repair_step(
        f"{sys.executable} -c 'import os; print(os.getsid(0))'")
    result = repair.apply(step, approved=True)
    assert result["ok"] is True, result
    assert int(result["output"].strip()) != os.getsid(0)


def test_repair_command_timeout_is_applied_and_ends_the_group(
        tmp_path, monkeypatch):
    """RED on baseline: no timeout existed (the step ran to completion and
    reported ok=True). GREEN: a 0.5 s bound ends it and its background
    child, and the step reports ok=False naming the bound."""
    monkeypatch.setattr(repair, "REPAIR_COMMAND_TIMEOUT_S", 0.5,
                        raising=False)
    pidfile = tmp_path / "pids"
    cmd = f"sleep 6 & echo $! >> {pidfile}; sleep 6"
    step = _repair_step(cmd)
    try:
        result = repair.apply(step, approved=True)
        assert result["ok"] is False, result
        assert "timed out" in result["status"], result
        pids = _pids_in(pidfile)
        assert pids, "background child should have started before the bound"
        assert all(_wait_dead(pid) for pid in pids), f"orphan survived: {pids}"
    finally:
        _kill_leftover(_pids_in(pidfile))


# ---------------------------------------------------------------------------
# repair command step: moved behaviour pinned (green on both sides)
# ---------------------------------------------------------------------------

def test_repair_command_output_status_and_env_are_kept(monkeypatch):
    monkeypatch.setenv("DELFIN_REPAIR_ENV_PROBE", "inherited-ok")
    step = _repair_step(
        f"{sys.executable} -c 'import os; print(\"out\", os.environ[\"DELFIN_REPAIR_ENV_PROBE\"]); "
        "import sys; print(\"err\", file=sys.stderr); sys.exit(3)'")
    result = repair.apply(step, approved=True)
    assert result["ok"] is False
    assert result["status"] == "exit 3"
    assert result["output"].startswith("out inherited-ok")
    assert "err" in result["output"]
    assert result["kind"] == "command"
    assert result["undo"] == step["undo"]


def test_repair_command_exit_zero_is_ok():
    step = _repair_step(f"{sys.executable} -c 'pass'")
    result = repair.apply(step, approved=True)
    assert result["ok"] is True
    assert result["status"] == "ok"


# ---------------------------------------------------------------------------
# the owner is the only shell launcher
# ---------------------------------------------------------------------------

def test_the_owner_is_contained_run_run_shell():
    out = contained_run.run_shell("echo shell-ok", timeout=10)
    assert out.returncode == 0 and out.stdout.strip() == "shell-ok"
