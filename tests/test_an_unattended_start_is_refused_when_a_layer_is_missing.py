"""An unattended start is REFUSED when a layer it needs does not hold.

Input: ``cli.main`` (the product's entry point) with the arguments a swarm
member, the SSH door and a person all use, and ``scheduler_daemon.run_entry``
for a scheduled fire. The detectors are forced, one layer at a time.

Output: the exit code, what reached stderr, whether a turn was made, and the
audit record the accepted exception left behind.

Why this test exists. ``isolation_posture.apply_at_start`` lowers a
``bypassPermissions`` start to ``default`` when no layer holds a command, and
the run continues. For a person who typed the command that is right -- they
are at the terminal the notice goes to. For a swarm member, the door or a
scheduled fire nobody typed it and nobody reads the banner, so the run
proceeded with less protection than the person believed, silently.

What is pinned here:

* a machine-started bypass run on a host with no cage is refused (exit 2),
  names the filesystem cage, and makes no turn;
* a person's own ``--unattended`` bypass run keeps the documented lowering
  (the control: it must pass on the base too);
* an unattended start whose audit log cannot be written is refused;
* the person's own accepted exception in the settings lets the start go
  ahead and leaves a record of it -- an exception nobody can find is the
  silent downgrade this replaces;
* a scheduled fire with the same gap fails its fire instead of running.

The mode is read from the arguments, not from ``kit_permissions.mode``:
``apply_at_start`` has already lowered it by the time the check runs.
"""

from __future__ import annotations

import io
import types
from pathlib import Path

import pytest

from delfin.agent import cli as agent_cli
from delfin.agent import security_posture as SP


# ---------------------------------------------------------------------------
# Harness: the real cmd_run, with only the engine and the turn stubbed
# ---------------------------------------------------------------------------

class _Engine:
    """The parts of an engine `cmd_run` and the start check touch."""

    session_id = "sess-posture-1"
    token_usage = {"input": 1, "output": 1}

    def __init__(self, workspace: Path, mode: str):
        from delfin.agent import api_client as A
        self.kit_permissions = A.KitToolPermissions(workspace=workspace,
                                                    mode=mode)
        self.messages = [{"role": "user", "content": "x"}]

    def set_kit_permission_mode(self, mode):
        self.kit_permissions.mode = mode
        return True

    def record_cycle_outcome(self, *a, **k):
        return None

    def export_state(self):
        return {"engine_state": {}}


def _no_layer(monkeypatch, *, log_writable=True):
    """No filesystem layer on this host; the audit log's state as asked."""
    from delfin.agent import api_client as A
    from delfin.agent import shell_sandbox
    from delfin.agent import audit_log
    monkeypatch.setattr(shell_sandbox, "_bwrap_functional", lambda: False)
    monkeypatch.setattr(shell_sandbox, "_landlock_functional", lambda: False)
    monkeypatch.setattr(A, "_seatbelt_functional", lambda: False)
    monkeypatch.setattr(A.shutil, "which", lambda name, *a, **k: None)
    monkeypatch.setattr(shell_sandbox, "_process_cage_enabled", lambda: False)
    from delfin.agent import isolation_posture as IP
    monkeypatch.setattr(IP, "_layer", lambda: "")
    monkeypatch.setattr(audit_log, "verify",
                        lambda path=None: {"path": "", "ok": True,
                                           "records": 0, "chained": 0,
                                           "legacy": 0, "problems": [],
                                           "notes": []})
    real_access = audit_log.os.access
    if not log_writable:
        monkeypatch.setattr(audit_log.os, "access",
                            lambda path, mode: False)
    else:
        monkeypatch.setattr(audit_log.os, "access", real_access)


@pytest.fixture()
def home(tmp_path, monkeypatch):
    h = tmp_path / "home"
    (h / ".delfin").mkdir(parents=True)
    monkeypatch.setenv("HOME", str(h))
    monkeypatch.delenv("DELFIN_SWARM_RUN", raising=False)
    monkeypatch.delenv("DELFIN_REMOTE_CLIENT", raising=False)
    monkeypatch.setattr(Path, "home", classmethod(lambda cls: h))
    yielded = {"home": h, "settings": {"agent": {}}}
    monkeypatch.setattr("delfin.user_settings.load_settings",
                        lambda *a, **k: yielded["settings"])
    return yielded


def _run_cli(monkeypatch, tmp_path, mode="bypassPermissions", *, extra=(),
             run_once=None):
    """`cmd_run` through cli.main; returns (rc, ran, stderr)."""
    ws = tmp_path / "ws"
    ws.mkdir(exist_ok=True)
    holder = {}
    ran = []

    def _build(args):
        holder["engine"] = _Engine(ws, args.permission_mode or "default")
        return holder["engine"]

    def _default_run_once(engine, prompt, **kw):
        ran.append(engine.kit_permissions.mode)
        return {"text": "done", "tool_calls": [], "input_tokens": 1,
                "output_tokens": 1, "error": "", "session_id": "sess-posture-1"}

    monkeypatch.setattr(agent_cli, "_build_engine", _build)
    monkeypatch.setattr(agent_cli, "_run_once", run_once or _default_run_once)
    monkeypatch.setattr(agent_cli, "_save_session", lambda *a, **k: "s")
    monkeypatch.setattr(agent_cli, "_resume_or_create", lambda *a, **k: None)
    monkeypatch.setattr("sys.stdin", io.TextIOWrapper(io.BytesIO(b"")))
    monkeypatch.chdir(Path.cwd())
    argv = ["-p", "do it", "--permission-mode", mode, "--unattended",
            "--cwd", str(ws), *extra]
    return agent_cli.main(argv), ran


# ---------------------------------------------------------------------------
# The refusal, and the control it must not widen into
# ---------------------------------------------------------------------------

def test_a_machine_started_bypass_run_without_a_cage_is_refused(
        home, monkeypatch, tmp_path, capsys):
    """A swarm member: nobody typed the bypass, nobody reads the banner."""
    _no_layer(monkeypatch)
    monkeypatch.setenv("DELFIN_SWARM_RUN", "w1")
    rc, ran = _run_cli(monkeypatch, tmp_path)
    err = capsys.readouterr().err
    assert rc == 2, err
    assert ran == [], "a refused start must make no turn"
    assert "REFUSED" in err, err
    assert "filesystem cage" in err, err
    assert "nothing was run and no turn was made" in err, err


def test_the_refusal_names_the_swarm_as_what_started_it(
        home, monkeypatch, tmp_path, capsys):
    _no_layer(monkeypatch)
    monkeypatch.setenv("DELFIN_SWARM_RUN", "w1")
    _run_cli(monkeypatch, tmp_path)
    err = capsys.readouterr().err
    assert "swarm member" in err, err
    assert "bypassPermissions" in err, err


def test_the_door_is_refused_too(home, monkeypatch, tmp_path, capsys):
    """``remote_gate.start_task`` sets DELFIN_REMOTE_CLIENT on the run."""
    _no_layer(monkeypatch)
    monkeypatch.setenv("DELFIN_REMOTE_CLIENT", "claude-code")
    rc, ran = _run_cli(monkeypatch, tmp_path)
    err = capsys.readouterr().err
    assert rc == 2 and ran == [], err
    assert "the remote door" in err, err


def test_a_persons_own_unattended_bypass_run_still_runs(
        home, monkeypatch, tmp_path, capsys):
    """The control: this passes on the base too, by design.

    ``isolation_posture`` lowers the start to ``default`` and says so; the
    person is at the terminal that notice goes to. Requiring the cage of
    every unattended start would stop the long runs that path exists for.
    """
    _no_layer(monkeypatch)
    rc, ran = _run_cli(monkeypatch, tmp_path)
    err = capsys.readouterr().err
    assert rc == 0, err
    assert ran == ["default"], ran
    assert "NOT isolated" in err, err
    assert "posture" not in err.lower(), err


@pytest.mark.parametrize("mode", ["default", "acceptEdits", "plan"])
def test_a_machine_started_run_in_an_asking_mode_is_not_refused(
        home, monkeypatch, tmp_path, capsys, mode):
    """Only bypass needs the cage: the other modes ask, or refuse to write."""
    _no_layer(monkeypatch)
    monkeypatch.setenv("DELFIN_SWARM_RUN", "w1")
    rc, ran = _run_cli(monkeypatch, tmp_path, mode=mode)
    err = capsys.readouterr().err
    assert rc == 0, err
    assert ran == [mode], (ran, err)
    assert "REFUSED" not in err, err


# ---------------------------------------------------------------------------
# The other required layer: the audit log
# ---------------------------------------------------------------------------

def test_an_unattended_start_without_a_writable_audit_log_is_refused(
        home, monkeypatch, tmp_path, capsys):
    """A person's own unattended run, no cage needed, but nothing recorded."""
    _no_layer(monkeypatch, log_writable=False)
    rc, ran = _run_cli(monkeypatch, tmp_path, mode="default")
    err = capsys.readouterr().err
    assert rc == 2, err
    assert ran == [], "a refused start must make no turn"
    assert "audit log" in err, err


# ---------------------------------------------------------------------------
# The person's explicit, recorded exception
# ---------------------------------------------------------------------------

def test_the_persons_exception_lets_the_run_go_and_is_recorded(
        home, monkeypatch, tmp_path, capsys):
    """``allow_missing`` with the exact layer: the run proceeds, on record."""
    _no_layer(monkeypatch)
    monkeypatch.setenv("DELFIN_SWARM_RUN", "w1")
    home["settings"] = {"agent": {"security_posture": {
        "allow_missing": ["filesystem_cage"]}}}
    written = []
    from delfin.agent import audit_log, security_events
    monkeypatch.setattr(audit_log, "append",
                        lambda record, **k: written.append(dict(record)))
    events = []
    monkeypatch.setattr(security_events, "record",
                        lambda kind, tool, detail, **k:
                        events.append((kind, tool, detail)))
    rc, ran = _run_cli(monkeypatch, tmp_path)
    err = capsys.readouterr().err
    assert rc == 0, err
    assert ran == ["default"], ran
    assert written, "the accepted exception was not written to the audit log"
    assert written[0]["decision"] == "exception"
    assert written[0]["layers"] == ["filesystem_cage"]
    assert written[0]["source"] == "swarm member"
    assert [e for e in events if e[0] == "posture_exception"], events


def test_an_exception_for_another_layer_does_not_lift_this_refusal(
        home, monkeypatch, tmp_path, capsys):
    """A key that names a different layer excuses nothing.

    This is the case that keeps the exception from becoming a blanket yes:
    accepting MCP isolation (a reported-only layer) must not lift the cage.
    """
    _no_layer(monkeypatch)
    monkeypatch.setenv("DELFIN_SWARM_RUN", "w1")
    home["settings"] = {"agent": {"security_posture": {
        "allow_missing": ["mcp_isolation"]}}}
    rc, ran = _run_cli(monkeypatch, tmp_path)
    err = capsys.readouterr().err
    assert rc == 2 and ran == [], err
    assert "filesystem cage" in err, err


def test_an_unknown_layer_key_in_the_exception_excuses_nothing(home):
    got = SP.exceptions_in_settings(
        {"agent": {"security_posture": {"allow_missing": ["everything"]}}})
    assert got == []


def test_the_posture_exception_kind_is_a_known_security_event():
    """A recorded kind with no label is an event the panel cannot show."""
    from delfin.agent import security_events
    assert "posture_exception" in security_events.known_kinds()


# ---------------------------------------------------------------------------
# A scheduled fire: the same rule, as a failed fire
# ---------------------------------------------------------------------------

def test_a_scheduled_fire_without_the_layer_fails_instead_of_running(
        home, monkeypatch, tmp_path):
    """``scheduler_daemon.run_entry`` -- the schedule and wake-up path."""
    from delfin.agent import scheduler_daemon as SD
    _no_layer(monkeypatch)
    ws = tmp_path / "ws"
    ws.mkdir()
    entry = types.SimpleNamespace(id="e1", workspace=str(ws),
                                  prompt="check the build", reason="",
                                  budget_usd=0.0)
    made = []

    def _factory(workspace, settings=None):
        eng = _Engine(ws, "default")
        made.append(eng)
        return eng

    ran = []
    monkeypatch.setattr(agent_cli, "_run_once",
                        lambda *a, **k: ran.append(1) or {
                            "text": "", "tool_calls": [], "error": ""})
    monkeypatch.setattr(agent_cli, "_save_session", lambda *a, **k: "s")
    _no_layer(monkeypatch, log_writable=False)
    with pytest.raises(RuntimeError) as exc:
        SD.run_entry(entry, settings={"agent": {}}, engine_factory=_factory)
    assert "audit log" in str(exc.value), str(exc.value)
    assert ran == [], "a refused fire must make no turn"
