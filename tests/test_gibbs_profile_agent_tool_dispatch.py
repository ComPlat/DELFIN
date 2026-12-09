"""The ``gibbs_profile`` agent tool: each action, its gates, its refusals.

A model reads the tool's result, so every refusal must come back as
``{"ok": False, "error": ...}`` and never as an exception; a path the
caller's gate refuses must be refused before anything is read or written;
and an electronic-energy route must reach the model as ``dE``, never as
``dG``. Runs on a copy of the synthetic indolizine fixture in ``tmp_path``.
"""

from __future__ import annotations

import shutil
from pathlib import Path

import pytest

from delfin.gibbs_profile.agent_tool import TOOL_SCHEMA, run_tool

FIXTURE = (Path(__file__).parent / "fixtures" / "gibbs_profile" / "synthetic"
           / "indolizine")


@pytest.fixture()
def ws(tmp_path):
    """A workspace holding ``route.yaml`` and ``rxn/``."""
    target = tmp_path / "ws"
    shutil.copytree(FIXTURE, target)
    return target


def test_the_schema_names_the_three_actions():
    assert TOOL_SCHEMA["name"] == "gibbs_profile"
    actions = TOOL_SCHEMA["input_schema"]["properties"]["action"]["enum"]
    assert sorted(actions) == ["check", "export", "propose"]


def test_export_returns_the_table_with_its_unit_and_the_files(ws):
    result = run_tool({"action": "export", "formats": ["csv", "json"]},
                      workspace=ws)
    assert result["ok"], result
    assert result["units"] == "kcal/mol"
    labels = [c["label"] for c in result["table"]["columns"]]
    assert "dG (kcal/mol)" in labels, labels
    assert sorted(result["written"]) == ["csv", "json"]
    for path in result["written"].values():
        assert Path(path).is_file()
        assert Path(path).parent == ws / "gibbs_profile"
    assert "298.15 K" in result["summary"]


def test_an_electronic_route_reaches_the_model_as_de_not_dg(ws):
    route = ws / "route.yaml"
    route.write_text(route.read_text("utf-8").replace(
        "energy: gibbs", "energy: electronic", 1), encoding="utf-8")
    result = run_tool({"action": "export", "formats": ["json"]},
                      workspace=ws)
    assert result["ok"], result
    labels = [c["label"] for c in result["table"]["columns"]]
    assert any(label.startswith("dE (") for label in labels), labels
    assert not any(label.startswith("dG") for label in labels), labels


def test_propose_then_check_through_the_tool(ws):
    proposed = run_tool({"action": "propose", "root": "rxn",
                         "route": "proposed.yaml"}, workspace=ws)
    assert proposed["ok"], proposed
    assert (ws / "proposed.yaml").is_file()
    checked = run_tool({"action": "check", "route": "proposed.yaml"},
                       workspace=ws)
    assert checked["ok"], checked
    assert checked["states"] == proposed["states"]


def test_an_unknown_action_is_refused_as_a_result():
    result = run_tool({"action": "draw"}, workspace=".")
    assert result == {"ok": False, "action": "draw",
                      "error": result["error"]}
    assert "propose" in result["error"]


def test_a_missing_route_is_an_error_result_not_an_exception(tmp_path):
    result = run_tool({"action": "export", "route": "absent.yaml"},
                      workspace=tmp_path)
    assert result["ok"] is False
    assert "absent.yaml" in result["error"]
    assert not (tmp_path / "gibbs_profile").exists()


def test_propose_without_a_root_is_refused(ws):
    result = run_tool({"action": "propose"}, workspace=ws)
    assert result["ok"] is False and "root" in result["error"]


def test_a_refused_write_writes_nothing(ws):
    def no_writes(path):
        return "outside the write scope"

    result = run_tool({"action": "export"}, workspace=ws,
                      may_write=no_writes)
    assert result["ok"] is False
    assert "outside the write scope" in result["error"]
    assert not (ws / "gibbs_profile").exists()

    result = run_tool({"action": "propose", "root": "rxn",
                       "route": "new.yaml"}, workspace=ws,
                      may_write=no_writes)
    assert result["ok"] is False
    assert not (ws / "new.yaml").exists()


def test_a_refused_read_of_the_outputs_folder_stops_the_export(ws):
    rxn = (ws / "rxn").resolve()

    def no_outputs(path):
        return "denied" if Path(path).resolve() == rxn else None

    result = run_tool({"action": "export"}, workspace=ws,
                      may_read=no_outputs)
    assert result["ok"] is False and "denied" in result["error"]
    assert not (ws / "gibbs_profile").exists()
