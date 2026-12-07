"""Tests that gibbs_profile.agent_tool dispatches propose/draw/check.

run_tool is driven directly with real-shaped arguments (registration in
delfin.agent.api_client is the orchestrator's step after the wave).
"""

import pytest

from delfin.gibbs_profile.agent_tool import TOOL_SCHEMA, run_tool


def test_schema_names_three_actions():
    assert TOOL_SCHEMA["name"] == "gibbs_profile"
    actions = TOOL_SCHEMA["input_schema"]["properties"]["action"]["enum"]
    assert actions == ["propose", "draw", "check"]


def test_unknown_action_returns_ok_false():
    result = run_tool({"action": "bogus"}, workspace="")
    assert result["ok"] is False

def _stub_neighbours(monkeypatch):
    import sys
    for name in ("discover", "route_io", "energies", "analysis"):
        monkeypatch.setitem(sys.modules, "delfin.gibbs_profile." + name,
                            types.ModuleType(name))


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
