"""A scheduled fire that asked for bypass is refused where no cage holds.

Input: ``scheduler_daemon.run_entry``, the schedule and wake-up path, with
``agent.scheduler.permission_mode = "bypassPermissions"`` and
``agent.scheduler.unattended = true`` in the settings -- the scheduler's
spelling of ``--permission-mode bypassPermissions --unattended``. The
detectors are forced to report that no filesystem layer holds a command.

Output: whether the fire raised, whether any turn was made, and the words of
the refusal.

Why this test exists. ``isolation_posture.apply_at_start`` lowers a bypass
start to ``default`` before ``run_entry`` reads ``kit_permissions.mode``.
``security_posture._required`` asks the cage of a bypass start by
``asked_mode`` precisely because of that lowering, and ``cli.cmd_run`` passes
it from the arguments. The scheduler does not: it passes no ``asked_mode``,
so the check reads the already-lowered ``default`` and lets the fire run while
``delfin-agent run`` refuses the same start. The scheduler's guard therefore
held for the audit log only, and not for the cage it was written to protect.
"""

from __future__ import annotations

import types
from pathlib import Path

import pytest

from delfin.agent import cli as agent_cli


class _Engine:
    """The parts `run_entry` and the start check touch."""

    session_id = "sess-sched-1"

    def __init__(self, workspace: Path, mode: str):
        from delfin.agent import api_client as A
        self.kit_permissions = A.KitToolPermissions(workspace=workspace,
                                                    mode=mode)
        self.messages = []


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
    if log_writable:
        monkeypatch.setattr(audit_log.os, "access",
                            lambda path, mode: True)


def _settings():
    return {"agent": {"scheduler": {"permission_mode": "bypassPermissions",
                                    "unattended": True}}}


def _entry(ws: Path):
    return types.SimpleNamespace(id="e1", workspace=str(ws),
                                 prompt="check the build", reason="",
                                 budget_usd=0.0)


def test_a_scheduled_bypass_fire_is_refused_where_no_cage_holds(
        monkeypatch, tmp_path):
    """The scheduler door asks the same question `delfin-agent run` asks."""
    from delfin.agent import scheduler_daemon as SD
    _no_layer(monkeypatch)
    ws = tmp_path / "ws"
    ws.mkdir()

    def _factory(workspace, settings=None):
        # What the scheduler builds: the mode it resolved, then lowered.
        eng = _Engine(ws, SD.scheduled_permission_mode(_settings()))
        from delfin.agent.isolation_posture import apply_at_start
        apply_at_start(eng, can_ask=False)
        return eng

    ran = []
    monkeypatch.setattr(agent_cli, "_run_once",
                        lambda *a, **k: ran.append(1) or {
                            "text": "", "tool_calls": [], "error": ""})
    monkeypatch.setattr(agent_cli, "_save_session", lambda *a, **k: "s")

    with pytest.raises(RuntimeError) as exc:
        SD.run_entry(_entry(ws), settings=_settings(), engine_factory=_factory)
    msg = str(exc.value)
    assert "filesystem cage" in msg, msg
    assert ran == [], "a refused fire must make no turn"


def test_a_scheduled_default_fire_still_runs_when_the_layers_hold(
        monkeypatch, tmp_path):
    """The control: an ordinary fire is not refused by the bypass rule.

    Passes on the base and on the fix -- the refusal above must bite on the
    bypass case only, not on every scheduled fire.
    """
    from delfin.agent import scheduler_daemon as SD
    ws = tmp_path / "ws"
    ws.mkdir()

    def _factory(workspace, settings=None):
        return _Engine(ws, "default")

    ran = []
    monkeypatch.setattr(agent_cli, "_run_once",
                        lambda *a, **k: ran.append(1) or {
                            "text": "", "tool_calls": [], "error": ""})
    monkeypatch.setattr(agent_cli, "_save_session", lambda *a, **k: "s")
    monkeypatch.setattr(SD, "_posture_ok_for_test", lambda: None,
                        raising=False)
    out = SD.run_entry(_entry(ws), settings={"agent": {}},
                       engine_factory=_factory)
    assert ran == [1], "the control fire must make its turn"
    assert isinstance(out, dict)
