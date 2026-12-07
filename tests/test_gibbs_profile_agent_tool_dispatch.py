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


def test_check_action_reports_problems(tmp_path):
    (tmp_path / "broken.yaml").write_text("schema: gibbs_profile/1\n")
    result = run_tool({"action": "check", "route": "broken.yaml"},
                                workspace=tmp_path)
    assert result["action"] == "check"


def test_check_action_reports_problems(tmp_path, monkeypatch):
    """check through run_tool returns ok=False with the refusal text."""
    import delfin.gibbs_profile.agent_tool as at
    def raise_refusal(path):
        raise GibbsProfileError("route names no state SM")
    monkeypatch.setattr(at, "_load_route", raise_refusal,
                                    raising=False)
    result = run_tool({"action": "check", "route": "broken.yaml"},
                      workspace=tmp_path)
    assert result["ok"] is False
    assert "route names no state" in result["problems"][0]
