"""A model on ``agent.swarm.excluded_models`` (shipped: ``kit.*``) is not started.

Measured over every swarm run to 2026-12-27: kit.glm-5.3-flash stalled 104
times per 100 calls and kit.deepseek-v4-flash 46; a member started there
spends its session waiting. The start gate (``roster.held_by_roster``, the
door ``wave.start`` and the resume both ask) refuses a model the operator's
exclusion list matches, with a sentence naming the setting; emptying the
list is the override.

Driven through ``wave.start`` with the endpoint's listing unreadable, which
the gate treats as "allow" -- so on main the kit member starts.
"""
from __future__ import annotations

import json

import pytest

from delfin.agent.swarm import roster, wave
from tests import test_a_start_on_a_model_the_endpoint_no_longer_lists_is_refused as _gate

_task = _gate._task
_roster_waves = _gate.waves


@pytest.fixture
def waves(_roster_waves, monkeypatch):
    # No listing can be read: the endpoint gate allows every model, so only
    # the exclusion list can refuse.
    monkeypatch.setattr(roster, "_listing", lambda provider, fetched: set())
    return _roster_waves


def _events(run):
    p = wave.run_dir(run) / "events.jsonl"
    return [json.loads(x) for x in p.read_text().splitlines() if x.strip()]


def test_a_kit_model_is_not_started_by_default(waves):
    out = wave.start("k1", [_task("m1", "kit.glm-5.3-flash")],
                     str(waves["repo"]), wait=False)
    assert out["started"] == [], out
    assert out["waiting"] == ["m1"], out
    ev = [e for e in _events("k1") if e["kind"] == "start_refused"]
    assert len(ev) == 1 and "agent.swarm.excluded_models" in ev[0]["why"], ev


def test_another_model_of_the_same_provider_still_starts(waves):
    """Control: the list matches model ids, not the provider."""
    out = wave.start("k2", [_task("m1", "alias-served-flash")],
                     str(waves["repo"]), wait=False)
    assert out["started"] == ["m1"], out


def test_an_emptied_list_is_the_override(waves, monkeypatch):
    cfg = dict(wave.settings(), excluded_models=[])
    monkeypatch.setattr(wave, "settings", lambda: dict(cfg))
    out = wave.start("k3", [_task("m1", "kit.deepseek-v4-flash")],
                     str(waves["repo"]), wait=False)
    assert out["started"] == ["m1"], out


def test_the_shipped_default_and_the_users_setting_reach_the_gate(monkeypatch):
    """The default is a setting like every other swarm key: ``wave.settings``
    passes the user's value through (an unknown key would be dropped)."""
    assert wave._DEFAULTS["excluded_models"] == ["kit.*"]
    monkeypatch.setattr("delfin.user_settings.load_settings",
                        lambda: {"agent": {"swarm": {"excluded_models": ["x.*"]}}})
    assert wave.settings()["excluded_models"] == ["x.*"]
    assert roster.excluded_model("X.Model")
    assert not roster.excluded_model("kit.glm-5.3-flash")
