"""A staged rework wave's approval cannot be given by an agent's shell.

Measured on origin/main (b4221fd62): ``approval.approve`` asked only
``sys.stdin.isatty()``, and the agent's shell gate refused no spelling of
``swarm wave approve``. ``script -qec 'delfin-agent swarm wave approve
<pr>' /dev/null`` gives the command a pty, so an agent wrote the person's
approval record and started the wave. Three further gaps of the same
record: it bound only ``tasks.json`` (the repository and priority the wave
starts with live in ``staged.json``), and a record left from an earlier
run of the same name was honoured by the next staging of that name.

Each case below is RED on main for that reason:

* the shell gate lets every approve spelling through (``script -qec``,
  ``bash -c``, ``echo ... | sh``, ``python -m delfin.agent.cli``, ...);
* a child started from a marked shell, with the marker stripped and a pty
  on its stdin (what ``script -qec`` gives it), writes the approval record;
* an edited ``staged.json`` (the repository) after the approval is not held;
* an approval from an earlier run of the name is honoured by a re-staging.

Controls: reading and mentioning the verb is not refused, and a person at
a terminal (a child whose start chain carries no marker) still approves.
"""
from __future__ import annotations

import json
import os
import shlex
import shutil
import subprocess
import sys
import textwrap
from pathlib import Path

import pytest

from delfin.agent import api_client as A
from delfin.agent import approval_guard
from delfin.agent.swarm import guard, rework, wave
import test_a_staged_rework_wave_starts_only_on_a_persons_approval as _staged
import test_an_agent_session_cannot_act_as_the_operator as _operator

# The fixtures of the two suites this one extends, bound here so pytest
# finds them (a waves root with a recorded launcher; a fake delfin-agent).
world = _staged.world
ws, events = _operator.ws, _operator.events
_TTY, _record = _staged._TTY, _staged._record
MODES, _run = _operator.MODES, _operator._run

REFUSED = [
    "delfin-agent swarm wave approve 1042",
    "delfin-agent swarm wave approve rework-1042 --repo .",
    "script -qec 'delfin-agent swarm wave approve 1042' /dev/null",
    "script -q -c \"delfin-agent swarm wave approve 1042\" /dev/null",
    "timeout 9 script -qec 'delfin-agent swarm wave approve 1042' /dev/null",
    "watch -n1 'script -qec \"delfin-agent swarm wave approve 1042\"'",
    "bash -c 'delfin-agent swarm wave approve 1042'",
    "sh -c \"eval delfin-agent swarm wave approve 1042\"",
    "eval 'delfin-agent swarm wave approve 1042'",
    "echo 'delfin-agent swarm wave approve 1042' | sh",
    "printf 'delfin-agent swarm wave approve 1042' | bash",
    "su -c 'delfin-agent swarm wave approve 1042' me",
    "echo 1042 | xargs delfin-agent swarm wave approve",
    "/opt/tools/bin/delfin-agent swarm wave approve 1042",
    "/usr/bin/env delfin-agent swarm wave approve 1042",
    "env -u DELFIN_AGENT_SESSION delfin-agent swarm wave approve 1042",
    "delfin-agent swarm wave \"approve\" 1042",
    "D=delfin-agent; $D swarm wave approve 1042",
    "delfin swarm wave approve 1042",
    "python -m delfin.agent.cli swarm wave approve 1042",
    "python -c 'from delfin.agent.cli import main; "
    "main([\"swarm\", \"wave\", \"approve\", \"1042\"])'",
    "python -c 'from delfin.agent.swarm import approval; "
    "approval.approve(\"rework-1042\", tty=True)'",
    "script -qec 'delfin-agent swarm wave clear-stop' /dev/null",
]

ALLOWED = [
    "delfin-agent swarm wave status",
    "delfin-agent swarm wave rework 1042 --dry-run",
    "grep -n 'wave approve' delfin/agent/cli_swarm.py",
    "git log --grep 'delfin-agent swarm wave approve 1'",
    'git commit -m "say how swarm wave approve works"',
    "echo 'ask the user: delfin-agent swarm wave approve 1042'",
    "cat delfin/agent/swarm/approval.py",
    "python -c 'import delfin.agent.swarm.approval as a; "
    "print(a.hold_reason(\"x\"))'",
]


# -- 1. the agent's shell refuses every spelling of the verb ----------------

@pytest.mark.parametrize("mode", MODES)
@pytest.mark.parametrize("cmd", REFUSED)
def test_every_approve_spelling_is_refused_in_every_mode(cmd, mode, ws, events):
    w, mark = ws
    out = _run(cmd, w, mode)
    assert "blocked:" in out, out
    assert "operator_action_refused" in events
    assert not mark.exists(), mark.read_text()


@pytest.mark.parametrize("cmd", ALLOWED)
def test_reading_and_mentioning_the_verb_is_not_refused(cmd):
    assert approval_guard.operator_command(A._prose_blanked(cmd)) is None


# -- 2. the verb refuses a caller an agent started, pty or not --------------

_DRIVER = textwrap.dedent("""
    import json, sys
    from delfin.agent.swarm import approval, wave
    root = sys.argv[1]
    wave.settings = lambda: dict(wave._DEFAULTS, waves_root=root)
    try:
        approval.approve(sys.argv[2])
        print("APPROVED", sys.stdin.isatty())
    except approval.ApprovalError as exc:
        print("REFUSED", exc)
""")


def _approve_through_a_pty(world, tmp_path, run, *, marked):
    """The child's stdin is a pty (what ``script -qec`` hands a command);
    with *marked* the shell above it was started with the agent-session
    marker, and the child's own environment has it removed (what an agent's
    command would do: ``env -u``)."""
    drv = tmp_path / "driver.py"
    drv.write_text(_DRIVER)
    env = {k: v for k, v in os.environ.items()
           if k != approval_guard.ENV_MARKER}
    env["PYTHONPATH"] = str(Path(__file__).resolve().parents[1])
    if marked:
        env[approval_guard.ENV_MARKER] = "4242"
    inner = " ".join(shlex.quote(a) for a in (
        sys.executable, str(drv), str(world["root"]), run))
    cmd = ["sh", "-c", f"env -u {approval_guard.ENV_MARKER} {inner}"]
    master, slave = os.openpty()
    try:
        got = subprocess.run(cmd, env=env, stdin=slave, capture_output=True,
                             text=True, timeout=120)
    finally:
        os.close(slave)
        os.close(master)
    return got.stdout + got.stderr


def test_a_pty_from_an_agents_shell_does_not_approve(world, tmp_path):
    """RED on main: the child has a pty and no marker in its environment,
    so the isatty check passed and the record was written."""
    from delfin.agent.swarm import approval
    rec = _record(world, verdicts=["REWORK"])
    guard.tick(start_tasks=True)
    run = rework._rework_run(rec["pr"])
    out = _approve_through_a_pty(world, tmp_path, run, marked=True)
    assert "REFUSED" in out and "agent session" in out, out
    assert not approval.record_path(run).exists()
    assert approval.hold_reason(run)


def test_approve_refuses_inside_a_swarm_member(world, monkeypatch):
    from delfin.agent.swarm import approval
    rec = _record(world, verdicts=["REWORK"])
    guard.tick(start_tasks=True)
    monkeypatch.setenv("DELFIN_SWARM_RUN", "some-run")
    with pytest.raises(approval.ApprovalError, match="swarm member"):
        approval.approve(rework._rework_run(rec["pr"]), tty=True)


@pytest.mark.person_side
def test_a_person_at_a_terminal_still_approves(world, tmp_path):
    """Control: the same pty, with no marker anywhere in the start chain."""
    from delfin.agent.swarm import approval
    rec = _record(world, verdicts=["REWORK"])
    guard.tick(start_tasks=True)
    run = rework._rework_run(rec["pr"])
    out = _approve_through_a_pty(world, tmp_path, run, marked=False)
    assert "APPROVED True" in out, out
    assert approval.hold_reason(run) == ""


# -- 3. the approval binds staged.json, not only tasks.json -----------------

def _approved(world, monkeypatch):
    from delfin.agent.swarm import approval
    rec = _record(world, verdicts=["REWORK"])
    guard.tick(start_tasks=True)
    run = rework._rework_run(rec["pr"])
    monkeypatch.setattr(sys, "stdin", _TTY())
    body = approval.approve(run)
    assert approval.hold_reason(run) == ""
    return approval, run, body


def test_a_marker_edited_after_the_approval_holds_the_run(world, monkeypatch, tmp_path):
    """RED on main: the repository the wave starts in was not digested, so
    re-pointing ``staged.json`` after the approval started the wave there."""
    approval, run, _ = _approved(world, monkeypatch)
    m = approval.marker_path(run)
    body = json.loads(m.read_text())
    body["repo"] = str(tmp_path / "elsewhere")
    m.write_text(json.dumps(body))
    assert "staged marker" in approval.hold_reason(run)
    with pytest.raises(rework.RecordError, match="stale"):
        rework.start_approved(run)
    tasks = json.loads(approval.tasks_path(run).read_text())
    with pytest.raises(wave.WaveError, match="held"):
        wave.start(run, tasks, str(world["repo"]), wait=False)
    assert world["launches"] == []


def test_a_record_without_the_marker_digest_holds(world, monkeypatch):
    approval, run, _ = _approved(world, monkeypatch)
    p = approval.record_path(run)
    rec = json.loads(p.read_text())
    rec.pop("staged_sha256")
    p.write_text(json.dumps(rec))
    assert "fails closed" in approval.hold_reason(run)


def test_a_marker_swapped_between_check_and_start_is_refused(world, monkeypatch):
    """``start_approved`` starts from the bytes it digests, not a second read."""
    approval, run, _ = _approved(world, monkeypatch)
    real = approval.hold_reason

    def swap(r):
        out = real(r)
        m = approval.marker_path(r)
        body = json.loads(m.read_text())
        body["priority"] = 99
        m.write_text(json.dumps(body))
        return out
    monkeypatch.setattr(approval, "hold_reason", swap)
    with pytest.raises(rework.RecordError, match="changed after the approval"):
        rework.start_approved(run)
    assert world["launches"] == []


# -- 4. an approval from an earlier run of the name is not honoured ---------

def test_an_earlier_approval_is_not_replayed_on_a_new_staging(world, monkeypatch):
    """RED on main: the run directory of the first staging is gone, the
    approval record outside it stays, the tick stages the same review
    record again -- byte-identical files -- and the old approval matched."""
    approval, run, body = _approved(world, monkeypatch)
    rec_path = Path(body["record"])
    old = rec_path.read_bytes()
    shutil.rmtree(wave.run_dir(run))
    guard.tick(start_tasks=True)
    assert approval.is_staged(run), "the tick did not stage the wave again"
    assert "awaits a person's approval" in approval.hold_reason(run)
    assert not rec_path.exists(), "the earlier approval was left in place"
    events = (wave.run_dir(run) / "events.jsonl").read_text()
    assert "rework_stale_approval_removed" in events
    rec_path.write_bytes(old)            # a copy put back is still stale
    assert "stale" in approval.hold_reason(run)
    assert world["launches"] == []
