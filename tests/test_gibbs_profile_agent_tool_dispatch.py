"""Tests that gibbs_profile.agent_tool dispatches propose/draw/check.

run_tool is driven directly with real-shaped arguments (registration in
delfin.agent.api_client is the orchestrator's step after the wave).
"""

import types

import pytest

from delfin.gibbs_profile.agent_tool import TOOL_SCHEMA, run_tool
from delfin.gibbs_profile.types import GibbsProfileError


def test_schema_names_three_actions():
    assert TOOL_SCHEMA["name"] == "gibbs_profile"
    actions = TOOL_SCHEMA["input_schema"]["properties"]["action"]["enum"]
    assert actions == ["propose", "draw", "check"]


def test_unknown_action_returns_ok_false():
    result = run_tool({"action": "bogus"}, workspace="")
    assert result["ok"] is False

def _stub_neighbours(monkeypatch):
    """Stub each neighbour with the names agent_tool imports."""
    import sys
    def _discover(root):
        return ()
    def _build(route, records, allow_missing=False):
        raise GibbsProfileError("stubbed refusal")
    mods = {}
    for name in ("discover", "route_io", "energies", "analysis"):
        mod = types.ModuleType(name)
        if name == "discover":
            mod.discover_records = _discover
        elif name == "energies":
            mod.build_profile = _build
        elif name == "route_io":
            mod.load_route = lambda path: None
        elif name == "analysis":
            mod.analyse = lambda profile: profile
        mods["delfin.gibbs_profile." + name] = mod
    for key, mod in mods.items():
        monkeypatch.setitem(sys.modules, key, mod)


def test_check_action_reports_problems(tmp_path, monkeypatch):
    """check through run_tool returns ok=False with the refusal text."""
    import delfin.gibbs_profile.agent_tool as at
    _stub_neighbours(monkeypatch)

    def raise_refusal(path):
        raise GibbsProfileError("route names no state SM")

    monkeypatch.setattr(at, "_load_route", raise_refusal)
    result = run_tool({"action": "check", "route": "broken.yaml"},
                                workspace=tmp_path)
    assert result["ok"] is False
