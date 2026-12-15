"""A start that PROMISED the cage is refused where no layer can keep it.

Input: Claude Code's SSH door -- the one entry point that both asks for
``bypassPermissions`` and states, in its own docstring, that the task "stays
inside the agent's cage" -- driven through ``remote_gate.start_task``.

Output: the refusal (or the job it creates), what reached the security-event
record, and whether a job directory exists at all afterwards.

Why this test exists. ``start_task`` checked nothing about isolation, and
``isolation_posture.apply_at_start`` lowers a ``bypassPermissions`` child to
``default`` where no layer holds a command. So a task the door promised would
be caged ran with nothing holding it, and only the child's own exit code --
read later, by a caller polling JSON -- could say so. The door's caller is
Claude Code on someone's PC: it reads JSON, not a banner, and nobody is at a
terminal there. A notice is not a refusal.

What is pinned here:

* a bypass task on a host with no layer is refused with the filesystem cage
  named, and leaves no job behind;
* the person's accepted exception in the settings lets it start and leaves a
  ``posture_exception`` record -- an exception nobody can find is the silent
  downgrade this replaces;
* a typo in that exception excuses nothing;
* the controls still pass: the same task starts on a host whose layer
  answers, and ``default`` -- which asks per command and promises nothing --
  is untouched even where there is no cage.

The host is simulated only through the functions the product decides with
(``api_client._bwrap_functional`` and friends, ``isolation_posture._layer``),
so what is pinned is DELFIN's behaviour and not what this machine happens to
have installed.
"""

from __future__ import annotations

import json
from pathlib import Path

import pytest

from delfin.agent import api_client as A
from delfin.agent import shell_sandbox
from delfin.agent import remote_gate as G
from delfin.agent import security_posture as SP


# ---------------------------------------------------------------------------
# One simulated host, described through the product's own probes
# ---------------------------------------------------------------------------

def _simulate_host(monkeypatch, tmp_path, *, cage=False):
    """A host whose filesystem layer answers (``cage``) or does not.

    Every probe the product consults is set here, so no layer can be found by
    accident and the test says the same thing wherever it runs.
    """
    monkeypatch.setattr(shell_sandbox, "_bwrap_functional", lambda: cage)
    monkeypatch.setattr(shell_sandbox, "_landlock_functional", lambda: False)
    monkeypatch.setattr(A, "_seatbelt_functional", lambda: False)
    monkeypatch.setattr(shell_sandbox, "_process_cage_enabled", lambda: False)
    from delfin.agent import isolation_posture as IP
    monkeypatch.setattr(IP, "_layer", lambda: ("bwrap" if cage else ""))
    monkeypatch.setattr(
        A, "child_network_enforcement",
        lambda: {"layer": "socket guard", "enforced": True, "partial": False,
                 "notice": "network only through the egress proxy"})
    from delfin.agent import mcp_isolation as MI
    monkeypatch.setattr(MI, "builtin_isolation_enabled",
                        lambda settings=None: False)
    from delfin.agent import credentials as CR
    monkeypatch.setattr(CR, "configured_store", lambda: "auto")
    monkeypatch.setattr(CR, "keyring_status",
                        lambda: {"usable": True, "backend": "SecretService",
                                 "reason": ""})
    home = tmp_path / "home"
    (home / ".delfin").mkdir(parents=True, exist_ok=True)
    monkeypatch.setenv("HOME", str(home))
    monkeypatch.setattr(Path, "home", classmethod(lambda cls: home))
    from delfin.agent import audit_log
    monkeypatch.setattr(audit_log, "_default_log_path",
                        lambda: home / ".delfin" / "audit.log")
    monkeypatch.setattr(
        audit_log, "verify",
        lambda path=None: {"path": str(home / ".delfin" / "audit.log"),
                           "ok": True, "records": 0, "chained": 0,
                           "legacy": 0, "problems": [], "notes": []})
    A.set_bash_isolation_override("")
    return home


@pytest.fixture(autouse=True)
def _no_override_leaks(monkeypatch):
    A.set_bash_isolation_override("")
    for var in ("DELFIN_SWARM_RUN", "DELFIN_REMOTE_CLIENT"):
        monkeypatch.delenv(var, raising=False)
    yield
    A.set_bash_isolation_override("")


@pytest.fixture()
def settings(monkeypatch):
    """The person's settings, read through ``user_settings.load_settings``."""
    holder = {"data": {"agent": {}}}
    monkeypatch.setattr("delfin.user_settings.load_settings",
                        lambda *a, **k: holder["data"])
    return holder


def _allow(settings_holder, *layers):
    settings_holder["data"] = {
        "agent": {SP.SETTING: {"allow_missing": list(layers)}}}


def _door_on(monkeypatch, tmp_path, *, max_mode="bypassPermissions"):
    """The door switched on for this person, under the temporary home."""
    cfg = tmp_path / "home" / ".config" / "delfin" / "claude-access.json"
    cfg.parent.mkdir(parents=True, exist_ok=True)
    cfg.write_text(json.dumps({"enabled": True, "max_mode": max_mode,
                               "workspace": "door-work"}), encoding="utf-8")
    monkeypatch.setattr(G, "config_path", lambda: cfg)
    monkeypatch.setattr(G, "_on_login_node", lambda: True)
    monkeypatch.setattr(G, "_submit", lambda argv, folder, jdir, env: "77")
    # What the door sets on the child it starts, so the child's own check
    # reads the same source this one does.
    monkeypatch.setenv("DELFIN_REMOTE_CLIENT", "claude-code")
    return cfg


# ---------------------------------------------------------------------------
# The refusal, the exception, and the controls
# ---------------------------------------------------------------------------

def test_a_bypass_task_at_the_door_is_refused_where_no_layer_holds(
        settings, monkeypatch, tmp_path):
    """The promise the door's docstring has always made, now kept or refused."""
    _simulate_host(monkeypatch, tmp_path)
    _door_on(monkeypatch, tmp_path)
    jobs = tmp_path / "home" / ".delfin" / "claude_jobs"
    with pytest.raises(G.Refused) as excinfo:
        G.start_task("compute it", mode="bypassPermissions")
    text = str(excinfo.value)
    assert "REFUSED" in text, text
    assert "filesystem cage" in text, text
    assert "nothing was run and no turn was made" in text, text
    assert not (jobs.exists() and any(jobs.iterdir())), (
        "a refused task must leave no job behind")


def test_the_persons_exception_lets_the_door_start_and_records_it(
        settings, monkeypatch, tmp_path):
    """Accepting the gap in the settings is allowed and findable afterwards."""
    _simulate_host(monkeypatch, tmp_path)
    _door_on(monkeypatch, tmp_path)
    _allow(settings, "filesystem_cage")
    from delfin.agent import security_events as SE
    SE.clear()
    assert G.start_task("compute it", mode="bypassPermissions")["job_id"]
    kinds = [e.kind for e in SE.recent()]
    assert "posture_exception" in kinds, kinds
    record = SE.recent()[kinds.index("posture_exception")]
    assert "filesystem_cage" in record.detail, record.detail


def test_an_exception_naming_no_layer_excuses_nothing(
        settings, monkeypatch, tmp_path):
    """A typo must not open the door."""
    _simulate_host(monkeypatch, tmp_path)
    _door_on(monkeypatch, tmp_path)
    _allow(settings, "filesytem_cage")
    assert SP.exceptions_in_settings() == []
    with pytest.raises(G.Refused):
        G.start_task("compute it", mode="bypassPermissions")


def test_the_same_bypass_task_starts_where_the_layer_holds(
        settings, monkeypatch, tmp_path):
    """The control: a host that can keep the promise starts the task.

    Without this, the refusal above could be a door that never starts
    anything, which would prove nothing.
    """
    _simulate_host(monkeypatch, tmp_path, cage=True)
    _door_on(monkeypatch, tmp_path)
    answer = G.start_task("compute it", mode="bypassPermissions")
    assert answer["job_id"]
    assert answer["slurm_job"] == "77"


def test_an_asking_mode_at_the_door_is_untouched(
        settings, monkeypatch, tmp_path):
    """``default`` asks per command, so a missing cage does not refuse it:
    the rule is about the mode that promises confinement, not about making
    the door unusable on a host without one."""
    _simulate_host(monkeypatch, tmp_path)
    _door_on(monkeypatch, tmp_path)
    assert G.start_task("compute it", mode="default")["job_id"]
