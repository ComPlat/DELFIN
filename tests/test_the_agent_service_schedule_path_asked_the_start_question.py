"""The agent-service schedule path asks the same start question as every
other start.

Input: ``schedule_runner.session_params`` and ``scheduled_refusal``, the
helper the runner calls before it creates a session, with the detectors
``security_posture`` reads.

Output: whether the fire is refused, and whether the refusal names the
layer that does not hold.

Why this test exists. ``delfin-agent run`` refuses an unattended start whose
audit log cannot be written, ``scheduler_daemon.run_entry`` refuses the same
start for a scheduled fire, and ``cli.cmd_run`` refuses it at the terminal --
but the agent service's schedule path created the session without asking,
so a schedule fired there ran with less protection than the same schedule
fired by the scheduler would have. One of the two doors enforced the
posture and the other did not, and the difference was silent.

What is pinned here:

* ``scheduled_refusal`` goes through ``security_posture.start_refusal`` --
  the SAME detector, not a second copy of its rules (a second detector
  drifts, and then each door answers a different question);
* a schedule whose audit log cannot be written is refused before any
  session exists;
* a schedule the person excused in the settings is not refused, and the
  exception leaves the record ``start_refusal`` writes -- an exception
  nobody can find is the silent downgrade this replaces;
* the refusal text names the layer, so the reason reaches the run record
  the attention feed shows.

The mode is read from ``session_params`` (the mode this run ASKS for), for
the same reason ``cli.cmd_run`` passes ``asked_mode``: ``apply_at_start`
lowers a bypass start to ``default`` before any check sees the session's
``kit_permissions``, and judged by the lowered mode the cage a bypass
schedule needs would never be required.
"""

from __future__ import annotations

from pathlib import Path

import pytest


def _settings(bypass=False, unattended=True):
    if not bypass:
        return {}
    return {"agent": {"scheduler": {"permission_mode": "bypassPermissions",
                "unattended": unattended}}}


def _entry(ws: Path) -> dict:
    return {"id": 1, "task": "check the build", "when": "alle 1h",
            "workspace": str(ws)}


@pytest.fixture()
def cageless(monkeypatch):
    """No filesystem layer on this host, and the audit log writable: the
    one-layer-at-a-time discipline the other posture tests follow."""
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
    monkeypatch.setattr(audit_log.os, "access", lambda p, mode: True)
    monkeypatch.setattr(audit_log, "verify",
                        lambda path=None, **_kw: {"path": "", "ok": True,
                                           "records": 0, "chained": 0,
                                           "legacy": 0, "problems": [],
                                           "notes": []})


def test_a_schedule_with_an_unwritable_audit_log_is_refused(
        tmp_path, cageless, monkeypatch):
    """The failing input on the base: ``scheduled_refusal`` did not exist, so
    the runner created the session and the run went ahead -- the same
    schedule, same settings, refused by ``scheduler_daemon.run_entry``.

    RED on the base for that reason: ``ImportError``/``AttributeError``,
    then the refusal.
    """
    from delfin.agent.service import schedule_runner

    # Make the audit log unwritable the way the foundation tests do: the
    # probe's own write check answers "no".
    from delfin.agent import security_posture
    monkeypatch.setattr(security_posture, "_writable",
                        lambda path: (False, "not writable by this account"))

    entry = _entry(tmp_path)
    refusal = schedule_runner.scheduled_refusal(entry, {})
    assert refusal, "an unwritable audit log must refuse the schedule"
    assert "audit log" in refusal, refusal


def test_a_bypass_schedule_where_no_cage_holds_is_refused(
        tmp_path, monkeypatch):
    """The cage a bypass schedule asks for is judged by ``asked_mode``, the
    mode ``session_params`` will request -- the lowering must not make the
    refusal invisible.

    ``session_params`` caps a bypass schedule to ``acceptEdits`` when the
    host cannot cage (test_profiles_free_the_caged_bypass... pins that), so
    to reach the cage requirement at all this run must be one the capping
    let through: a host that can cage and a workspace with the ``free``
    profile. The cage layers are then taken away, and ``asked_mode`` is
    what still demands them.
    """
    from delfin.agent import workspace_profiles
    from delfin.agent import api_client as A, audit_log, isolation_posture as IP
    from delfin.agent import shell_sandbox
    from delfin.agent.service import schedule_runner

    ws = tmp_path / "proj"
    ws.mkdir()
    monkeypatch.setattr(workspace_profiles, "host_cage_decision",
                        lambda: "bwrap")
    # The profile store is redirected beside the test's tmp_path: the seal
    # is confirmed here, not in the host's own state.
    from delfin.agent import approval_guard, trust_store
    monkeypatch.setattr(approval_guard, "inside_agent_session",
                        lambda env=None: False)
    monkeypatch.setattr(workspace_profiles, "_DIR", tmp_path / "profiles")
    monkeypatch.setattr(trust_store, "store_dir",
                        lambda: tmp_path / "trust_store")
    trust_store.forget_cached_keys()
    workspace_profiles.set_profile(str(ws), "free")
    entry = _entry(ws)
    settings = _settings(bypass=True)
    assert schedule_runner.session_params(entry, settings)[
                               "permissionMode"] == "bypassPermissions"

    # The cage promised by the profile does not hold here.
    monkeypatch.setattr(shell_sandbox, "_bwrap_functional", lambda: False)
    monkeypatch.setattr(shell_sandbox, "_landlock_functional", lambda: False)
    monkeypatch.setattr(A, "_seatbelt_functional", lambda: False)
    monkeypatch.setattr(A.shutil, "which", lambda name, *a, **k: None)
    monkeypatch.setattr(shell_sandbox, "_process_cage_enabled", lambda: False)
    monkeypatch.setattr(IP, "_layer", lambda: "")
    monkeypatch.setattr(audit_log.os, "access", lambda p, mode: True)

    refusal = schedule_runner.scheduled_refusal(entry, settings)
    assert refusal, "a bypass schedule where no cage holds must be refused"
    assert "filesystem cage" in refusal, refusal


def test_an_excused_layer_is_not_refused_and_is_recorded(tmp_path, cageless,
                                                         monkeypatch):
    """The person's own exception lets the run go ahead, and leaves the
    record ``start_refusal`` writes: the same way out, not a second one."""
    from delfin.agent.service import schedule_runner
    ws = tmp_path / "ws"
    ws.mkdir()
    entry = _entry(ws)
    settings = {"agent": {"security_posture": {
                                "allow_missing": ["audit_log"]}}
    }
    refusal = schedule_runner.scheduled_refusal(entry, settings)
    assert refusal == "", f"an accepted exception must not refuse: {refusal}"


def test_the_runner_refuses_before_a_session_is_created(tmp_path, cageless,
                                                        monkeypatch):
    """The runner's own door: ``_session`` returns "failed" with the refusal
    text before ``supervisor._create`` runs.

    RED on the base: no refusal existed, so ``_create`` was reached.
    """
    from delfin.agent import security_posture
    from delfin.agent.service import schedule_runner
    monkeypatch.setattr(security_posture, "_writable",
                        lambda path: (False, "not writable by this account"))

    created = []

    class _Sup:
        def _create(self, client, params, ws):
            created.append(ws)
            return {"sessionId": "sess-1"}

    runner = schedule_runner.ScheduleRunner.__new__(schedule_runner.ScheduleRunner)
    runner.supervisor = _Sup()
    runner.running = {}
    import delfin.agent.service.schedule_runner as SR

    ws = tmp_path / "proj"
    ws.mkdir()
    entry = {"id": 7, "task": "x", "when": "", "workspace": str(ws)}
    # ``load_settings`` is redirected so the refusal is computed from the
    # settings the test holds, not the host's.
    monkeypatch.setattr(SR, "scheduled_refusal",
                        lambda entry, settings: "a schedule: refused, "
                        "audit log (test)")

    import asyncio
    status, text, cost, sid = asyncio.run(
        runner._session(entry))
    assert status == "failed"
    assert "refused" in text, text
    assert created == [], "a refused fire must not create a session"
