"""The three headless-engine factory names must share ONE keeper body.

RED ON THE BASE for the reason in its name: before the merge,
``delfin.agent.job_monitor`` has no ``headless_engine`` attribute (the
``monkeypatch.setattr`` below raises AttributeError), and even with the
name invented, each ``_default_engine_factory`` still carried its own copy
of the construction — patching the keeper would not change what the public
name produced. That drift is a security defect waiting to happen: the
copies decide which provider a background engine talks to, which key it
gets, and whether it may write (watcher/monitor must stay ``plan``).

The control test at the bottom passes on the base AND the branch: the
public names stay module attributes (callers and tests keep patching
them) and keep building their pinned permission modes, whichever body
they use.
"""
from __future__ import annotations

import importlib

import pytest

import delfin.agent.job_monitor as jm
import delfin.agent.scheduler_daemon as sd


class _RecordingEngine:
    def __init__(self, **kw):
        self.kwargs = dict(kw)


@pytest.fixture
def fake_engine(monkeypatch):
    made: list[_RecordingEngine] = []

    class _Cls(_RecordingEngine):
        def __init__(self, **kw):
            super().__init__(**kw)
            made.append(self)
    monkeypatch.setattr("delfin.agent.engine.AgentEngine", _Cls)
    return made


def _keeper_probe(record):
    def headless_engine(root, *, settings, section_cfg, permission_mode,
                        resolve_root=False):
        record.append({"root": root, "settings": settings,
                       "section_cfg": section_cfg,
                       "permission_mode": permission_mode,
                       "resolve_root": resolve_root})
        return "SENTINEL-ENGINE"
    return headless_engine


@pytest.mark.parametrize("module_name", [
    "bug_watcher", "job_monitor", "scheduler_daemon"])
def test_the_public_factory_name_delegates_to_the_keeper(
        module_name, monkeypatch):
    """Patch the ONE keeper; every public factory name must go through it,
    with its deliberate differences passed as arguments."""
    mod = importlib.import_module("delfin.agent." + module_name)
    seen: list[dict] = []
    monkeypatch.setattr(jm, "headless_engine", _keeper_probe(seen))
    root = {"bug_watcher": "/repo", "job_monitor": "/calc",
            "scheduler_daemon": "/ws"}[module_name]
    out = mod._default_engine_factory(root, {})
    assert out == "SENTINEL-ENGINE", (
        f"{module_name}._default_engine_factory still carries its own "
        f"construction body instead of calling job_monitor.headless_engine")
    assert len(seen) == 1
    rec = seen[0]
    assert rec["root"] == root
    assert rec["settings"] == {}
    # The security-relevant argument: read-only for watcher and monitor,
    # the scheduler's own resolver for the daemon.
    expected_mode = ("plan" if module_name != "scheduler_daemon"
                     else sd.scheduled_permission_mode({}))
    assert rec["permission_mode"] == expected_mode
    # The workspace handling the scheduler needs and the watchers must not
    # get: expanduser+resolve.
    assert rec["resolve_root"] is (module_name == "scheduler_daemon")
    # The model/backend source each call site chose reaches the keeper as
    # its section config: the dedicated watcher/monitor section (always
    # carries the backend key), or the agent section verbatim for the
    # scheduler.
    if module_name == "scheduler_daemon":
        assert rec["section_cfg"] == {}
    else:
        assert "backend" in rec["section_cfg"]


def test_control_the_public_names_keep_building_their_pinned_modes(
        fake_engine, monkeypatch):
    """Passes on the base AND the branch: the names exist as module
    attributes (patchable by callers/tests) and their engines keep the
    pinned permission modes, regardless of where the body lives."""
    import delfin.agent.bug_watcher as bw
    from delfin.agent import credential_read
    from delfin.agent import managed_policy as MP
    monkeypatch.setattr(credential_read, "read_credential",
                        lambda name, env_fallback=True: "k")
    # The scheduler's resolver must come from the settings alone, not from
    # a policy file this host may or may not carry.
    monkeypatch.delenv(MP.ENV_VAR, raising=False)
    monkeypatch.setattr(MP, "_PATHS_OVERRIDE", ())
    MP.clear_cache()
    assert bw._default_engine_factory("/r", {}).kwargs["permission_mode"] \
        == "plan"
    assert jm._default_engine_factory("/c", {}).kwargs["permission_mode"] \
        == "plan"
    assert (sd._default_engine_factory("/ws", {})
            .kwargs["permission_mode"] == "default")
    assert len(fake_engine) == 3
    MP.clear_cache()
