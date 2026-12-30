"""Characterization: the three headless-engine factories and their contracts.

The bug watcher, the job monitor and the scheduler daemon each build a
headless ``AgentEngine`` from the user settings. These tests pin, with a
recording stand-in for ``AgentEngine``, EXACTLY what each factory passes to
it and what it does after construction — across every settings edge case —
so the copies can be merged into one keeper only if every pinned value
survives. A merge that changes any value here is wrong.

The security-critical pins: the watcher and the monitor start READ-ONLY
(``permission_mode == "plan"`` — a headless analysis must never mutate);
the scheduler starts in the mode its own opt-in resolves to, and after
construction runs the isolation posture check exactly once, with a
failing check swallowed (the engine is still returned).
"""
from __future__ import annotations

import json
from pathlib import Path

import pytest

import delfin.agent.bug_watcher as bw
import delfin.agent.job_monitor as jm
import delfin.agent.scheduler_daemon as sd
import delfin.user_settings as us


class RecordingEngine:
    """Stands in for AgentEngine, records its kwargs.

    Carries just enough surface for the monitor's diagnose path and the
    scheduler's run_entry (the same surface test_scheduler_daemon's
    FakeEngine has), so the PUBLIC callers can drive the real factory.
    """

    def __init__(self, **kw):
        self.kwargs = dict(kw)
        self.session_id = ""
        self.token_usage = {"input": 1, "output": 1}
        self.prompts: list[str] = []

    def stream_response(self, *, user_message="", on_token=None, **_kw):
        self.prompts.append(user_message)
        if on_token:
            on_token("done")
        return "done"

    def export_state(self):
        return {"mode": "solo", "engine_messages": [],
                "token_usage": dict(self.token_usage), "cost_usd": 0.0}

    def record_cycle_outcome(self, *a, **k):
        pass


@pytest.fixture
def keys(monkeypatch):
    """Every keyed provider gets a distinct stand-in key."""
    from delfin.agent import credential_read

    def _read(name, env_fallback=True):
        return "key-of-" + name
    monkeypatch.setattr(credential_read, "read_credential", _read)


@pytest.fixture
def fake_engine(monkeypatch):
    """AgentEngine replaced everywhere (all three factories import it at
    call time from delfin.agent.engine)."""
    made: list[RecordingEngine] = []
    cls = type("RecordingEngine", (RecordingEngine,), {
        "__init__": lambda self, **kw: (
            RecordingEngine.__init__(self, **kw), made.append(self))[-1]})
    monkeypatch.setattr("delfin.agent.engine.AgentEngine", cls)
    return made


@pytest.fixture
def predictable_security(monkeypatch):
    """No managed policy on any path, isolation pinned to 'holds' — the
    same host-independence pins tests/test_the_security_wave_holds_together
    uses, so the resolved mode comes from the settings alone."""
    from delfin.agent import isolation_posture as IP
    from delfin.agent import managed_policy as MP
    monkeypatch.setattr(IP, "isolation_status",
                        lambda perms=None: IP.IsolationStatus(True,
                                                              layer="bwrap"))
    monkeypatch.delenv(MP.ENV_VAR, raising=False)
    monkeypatch.setattr(MP, "_PATHS_OVERRIDE", ())
    MP.clear_cache()
    yield
    MP.clear_cache()


@pytest.fixture
def load_raises(monkeypatch):
    def _boom(*a, **k):
        raise RuntimeError("settings unreadable")
    monkeypatch.setattr(us, "load_settings", _boom)


# --- drivers: public module-level factory, and the public callers ---------

def _watcher_kwargs(settings, root="/repo"):
    return bw._default_engine_factory(root, settings).kwargs


def _monitor_kwargs(settings, folder="/calc"):
    return jm._default_engine_factory(folder, settings).kwargs


def _scheduler_kwargs(settings, workspace="/ws"):
    return sd._default_engine_factory(workspace, settings).kwargs


# --- settings None with load_settings raising ------------------------------

@pytest.mark.parametrize("driver,expect_repo", [
    (_watcher_kwargs, Path(".")),      # root "" -> Path(".")
    (_monitor_kwargs, Path(".")),
])
def test_a_broken_settings_file_still_builds_a_read_only_engine(
        fake_engine, keys, load_raises, driver, expect_repo):
    """load_settings raising is swallowed: the engine is built from empty
    settings — agent default provider 'kit', backend 'api', READ-ONLY."""
    kw = driver(None, "")
    assert kw["model"] == ""
    assert kw["provider"] == "kit"
    assert kw["api_key"] == "key-of-KIT_TOOLBOX_API_KEY"
    assert kw["backend"] == "api"
    assert kw["permission_mode"] == "plan"
    assert kw["repo_dir"] == expect_repo
    assert kw["mode"] == "solo"


def test_the_scheduler_builds_from_empty_settings_when_the_file_is_broken(
        fake_engine, keys, load_raises, predictable_security, tmp_path):
    eng = sd._default_engine_factory(str(tmp_path / "w"), None)
    assert eng.kwargs["permission_mode"] == "default"
    # scheduled_permission_mode({}) -> "default": a broken settings file
    # never inherits a persisted mode.
    assert eng.kwargs["repo_dir"] == (tmp_path / "w").resolve()
    assert eng.kwargs["provider"] == "kit"


# --- settings None loads the user settings ---------------------------------

def test_settings_none_loads_the_user_settings(fake_engine, keys, monkeypatch):
    """A factory called without settings reads them — the model in the
    settings file reaches the engine; passing {} explicitly does not."""
    def _loaded(*a, **k):
        return {"agent": {"provider": "blablador", "model": "alias-fast"}}
    monkeypatch.setattr(us, "load_settings", _loaded)
    assert _monitor_kwargs(None, "/c")["model"] == "alias-fast"
    assert _watcher_kwargs(None, "/r")["model"] == "alias-fast"
    assert _scheduler_kwargs(None)["model"] == "alias-fast"


# --- settings without the 'agent' key --------------------------------------

def test_settings_without_an_agent_section_are_treated_as_empty(
        fake_engine, keys):
    for kw in (_watcher_kwargs({"other": 1}, "/r"),
               _monitor_kwargs({"other": 1}, "/c")):
        assert kw["model"] == "" and kw["backend"] == "api"
        assert kw["permission_mode"] == "plan"


# --- dedicated section model, set and unset --------------------------------

def test_a_dedicated_monitor_model_overrides_the_agent_model(
        fake_engine, keys):
    kw = _monitor_kwargs({"agent": {"provider": "blablador",
                                    "model": "alias-fast",
                                    "job_monitor": {"model": "gpt-5"}}})
    assert kw["model"] == "gpt-5"
    # The agent's provider belongs to the agent's model — a model of the
    # monitor's own names its own provider.
    assert kw["provider"] == "openai"
    assert kw["api_key"] == "key-of-OPENAI_API_KEY"


def test_a_dedicated_watcher_model_overrides_the_agent_model(
        fake_engine, keys):
    kw = _watcher_kwargs({"agent": {"model": "alias-fast",
                                    "bug_watcher": {"model": "kit.glm-5"}}})
    assert kw["model"] == "kit.glm-5"
    assert kw["provider"] == "kit"
    assert kw["api_key"] == "key-of-KIT_TOOLBOX_API_KEY"


def test_without_a_section_model_the_agent_model_and_provider_are_used(
        fake_engine, keys):
    for kw in (_watcher_kwargs({"agent": {"provider": "blablador",
                                          "model": "alias-fast"}}, "/r"),
               _monitor_kwargs({"agent": {"provider": "blablador",
                                          "model": "alias-fast"}}, "/c"),
               _scheduler_kwargs({"agent": {"provider": "blablador",
                                            "model": "alias-fast"}})):
        assert kw["model"] == "alias-fast"
        assert kw["provider"] == "blablador"
        assert kw["api_key"] == "key-of-BLABLADOR_API_KEY"


# --- backend precedence -----------------------------------------------------

def test_the_section_backend_wins_over_the_agent_backend(fake_engine, keys):
    kw = _monitor_kwargs({"agent": {"backend": "cli",
                                    "job_monitor": {"backend": "goat"}}})
    assert kw["backend"] == "goat"
    kw = _watcher_kwargs({"agent": {"backend": "cli",
                                    "bug_watcher": {"backend": "goat"}}}, "/r")
    assert kw["backend"] == "goat"


def test_the_agent_backend_is_used_when_the_section_names_none(
        fake_engine, keys):
    s = {"agent": {"backend": "cli"}}
    assert _monitor_kwargs(s, "/c")["backend"] == "cli"
    assert _watcher_kwargs(s, "/r")["backend"] == "cli"
    assert _scheduler_kwargs(s)["backend"] == "cli"


def test_no_backend_anywhere_means_api(fake_engine, keys):
    assert _monitor_kwargs({}, "/c")["backend"] == "api"
    assert _watcher_kwargs({}, "/r")["backend"] == "api"
    assert _scheduler_kwargs({})["backend"] == "api"


def test_an_empty_agent_backend_still_means_api(fake_engine, keys):
    assert _scheduler_kwargs({"agent": {"backend": ""}})["backend"] == "api"


# --- permission modes: identical mechanism, deliberate values ---------------

def test_watcher_and_monitor_engines_are_read_only_plan(fake_engine, keys):
    """The security pin: a headless analysis engine must never mutate."""
    assert _watcher_kwargs({}, "/r")["permission_mode"] == "plan"
    assert _monitor_kwargs({}, "/c")["permission_mode"] == "plan"


def test_the_scheduler_starts_in_the_mode_it_resolves_itself(
        fake_engine, keys, predictable_security):
    s_acc = {"agent": {"scheduler": {"permission_mode": "acceptEdits"}}}
    assert _scheduler_kwargs(s_acc)["permission_mode"] == "acceptEdits"
    assert _scheduler_kwargs({})["permission_mode"] == "default"
    # bypass needs the explicit unattended opt-in, like the CLI doors
    s_b = {"agent": {"scheduler": {"permission_mode": "bypassPermissions"}}}
    assert _scheduler_kwargs(s_b)["permission_mode"] == "default"
    s_b["agent"]["scheduler"]["unattended"] = True
    assert _scheduler_kwargs(s_b)["permission_mode"] == "bypassPermissions"


def test_the_scheduler_mode_equals_its_own_resolver(
        fake_engine, keys):
    """No host policy pins here: whatever scheduled_permission_mode
    resolves is exactly what reaches the engine."""
    for s in ({}, {"agent": {}},
              {"agent": {"scheduler": {"permission_mode": "plan"}}}):
        assert (_scheduler_kwargs(s)["permission_mode"]
                == sd.scheduled_permission_mode(s))


# --- repo_dir treatment ------------------------------------------------------

def test_watcher_and_monitor_keep_the_root_verbatim(fake_engine, keys):
    """No expanduser, no resolve: a literal '~/x' stays literal — the
    engines receive roots their callers already resolved."""
    assert _watcher_kwargs({}, "")["repo_dir"] == Path(".")
    assert _monitor_kwargs({}, "")["repo_dir"] == Path(".")
    assert _watcher_kwargs({}, "~/x")["repo_dir"] == Path("~/x")
    assert _monitor_kwargs({}, "~/x")["repo_dir"] == Path("~/x")
    assert _watcher_kwargs({}, "rel/x")["repo_dir"] == Path("rel/x")


def test_the_scheduler_expands_and_resolves_its_workspace(
        fake_engine, keys, tmp_path):
    assert (_scheduler_kwargs({}, "~/x")["repo_dir"]
            == Path("~/x").expanduser().resolve())
    assert (_scheduler_kwargs({}, str(tmp_path))["repo_dir"]
            == tmp_path.resolve())
    assert _scheduler_kwargs({}, "")["repo_dir"] == Path.cwd()


# --- isolation posture: scheduler only, once, failures swallowed ------------

@pytest.fixture
def posture(monkeypatch):
    from delfin.agent import isolation_posture as IP
    calls = []
    monkeypatch.setattr(IP, "apply_at_start",
                        lambda engine, *, can_ask: (
                            calls.append((engine, can_ask)) or ["notice"]))
    return calls


def test_only_the_scheduler_runs_the_isolation_check(fake_engine, keys,
                                                     posture):
    eng = sd._default_engine_factory("/ws", {})
    assert len(posture) == 1
    assert posture[0][0] is eng
    assert posture[0][1] is False          # nobody can be asked headlessly
    posture.clear()
    bw._default_engine_factory("/r", {})
    jm._default_engine_factory("/c", {})
    assert posture == []


def test_a_failing_isolation_check_is_swallowed_but_the_engine_survives(
        fake_engine, keys, monkeypatch):
    from delfin.agent import isolation_posture as IP

    def _boom(engine, *, can_ask):
        raise RuntimeError("posture reader exploded")
    monkeypatch.setattr(IP, "apply_at_start", _boom)
    eng = sd._default_engine_factory("/ws", {})
    assert isinstance(eng, RecordingEngine)


# --- the PUBLIC callers build the same engine --------------------------------

def test_analyze_report_builds_the_read_only_engine(fake_engine, keys,
                                                    tmp_path):
    rep = tmp_path / "r1"
    rep.mkdir()
    (rep / "report.json").write_text(json.dumps(
        {"schema": "delfin-bug-report/1", "description": "it crashed",
         "model": "m", "mode": "solo"}), encoding="utf-8")
    repo = tmp_path / "fixrepo"
    out = bw.analyze_report(
        rep,
        settings={"agent": {"bug_watcher": {"send_reports": "always",
                                            "fix_repo": str(repo)}}})
    assert out == "done"
    kw = fake_engine[-1].kwargs
    assert kw["repo_dir"] == Path(str(repo))     # _fix_repo, expanduser only
    assert kw["permission_mode"] == "plan"
    assert kw["mode"] == "solo"


def test_diagnose_finding_builds_the_read_only_engine(fake_engine, keys,
                                                      tmp_path, monkeypatch):
    from delfin.agent import session_store as SS
    monkeypatch.setattr(SS, "_SESSIONS_DIR", tmp_path / "sessions",
                        raising=False)
    f = jm.Finding(job_id="12", folder=str(tmp_path), state="failed",
                   signatures=["scf"], ts=1.0)
    out = jm.diagnose_finding(
        f, settings={"agent": {"job_monitor": {"model": "gpt-5"}}})
    assert out.summary == "done"
    kw = fake_engine[-1].kwargs
    assert kw["model"] == "gpt-5"
    assert kw["permission_mode"] == "plan"
    assert kw["repo_dir"] == Path(str(tmp_path))


def test_run_entry_fires_through_the_default_factory(
        fake_engine, keys, predictable_security, tmp_path, monkeypatch):
    from delfin.agent import scheduler as S
    from delfin.agent import session_store as SS
    monkeypatch.setattr(SS, "_SESSIONS_DIR", tmp_path / "sessions",
                        raising=False)
    ws = tmp_path / "ws"
    ws.mkdir()
    sch = S.Scheduler(path=tmp_path / "cron.json")
    ent = sch.schedule_once(delay_seconds=60, prompt="do the thing",
                            workspace=str(ws))
    res = sd.run_entry(ent, settings={
        "agent": {"scheduler": {"permission_mode": "acceptEdits"}}})
    kw = fake_engine[-1].kwargs
    assert kw["repo_dir"] == ws.resolve()
    assert kw["permission_mode"] == "acceptEdits"
    assert kw["mode"] == "solo"
    assert res["session_id"]
