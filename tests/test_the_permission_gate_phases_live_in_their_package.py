"""The permission gate's phases live in ``delfin/agent/permission_gate``, held
as the gate was held inside ``api_client.py``.

``_DocToolExecutor._run_permission_gate`` was one function of 1,372 lines.
It is now a short orchestrator; the phases are functions of one call
object in the package. What this file checks is what the move must not
lose: the package is protected wherever ``api_client.py`` is (the
self-modification guard, a swarm spec's write scope, the landing's
mutant rule, the coverage report), it imports nothing from
``api_client`` (a helper replaced there is the one every phase uses), and
the orchestrator stays short. The verdicts themselves are pinned by
``tests/test_the_permission_gate_keeps_its_verdicts.py``.
"""
from __future__ import annotations

import ast
import inspect
from pathlib import Path

import pytest

from delfin.agent import api_client as api
from delfin.agent import permission_gate as pg

ROOT = Path(__file__).resolve().parents[1]
PKG = ROOT / "delfin" / "agent" / "permission_gate"
GLOB = "delfin/agent/permission_gate/**"
FILES = sorted(PKG.glob("*.py"))


def test_the_self_modification_guard_protects_every_phase():
    perms = api.KitToolPermissions(workspace="/tmp")
    assert GLOB in api._DEFAULT_PATH_PROTECTED_GLOBS
    for f in FILES:
        rel = f.relative_to(ROOT).as_posix()
        assert perms.matches_path_protected(rel) is True, rel


def test_a_swarm_spec_cannot_claim_the_package():
    from delfin.agent.swarm.spec import PROTECTED_GLOBS, SpecError, validate_spec
    assert GLOB in PROTECTED_GLOBS
    with pytest.raises(SpecError, match="protected"):
        validate_spec({"goal": "g", "packages": [
            {"name": "A", "owned": ["delfin/agent/permission_gate/**"]}]})


def test_a_surviving_mutant_in_the_package_blocks_a_landing():
    from delfin.agent.swarm.landcheck import SECURITY_RELEVANT_MODULES
    assert "delfin/agent/permission_gate/" in SECURITY_RELEVANT_MODULES


def test_the_coverage_report_names_every_phase_module():
    listed = set((ROOT / ".github" / "ci" / "security-modules.txt")
                 .read_text().split())
    missing = [f.relative_to(ROOT).as_posix() for f in FILES
               if f.relative_to(ROOT).as_posix() not in listed]
    assert not missing, missing


def test_the_package_imports_nothing_from_api_client():
    for f in FILES:
        for node in ast.walk(ast.parse(f.read_text())):
            if isinstance(node, ast.ImportFrom):
                names = [a.name for a in node.names]
                assert "api_client" not in (node.module or "") and \
                    "api_client" not in names, f"{f.name}:{node.lineno}"
            elif isinstance(node, ast.Import):
                assert not any("api_client" in a.name for a in node.names), \
                    f"{f.name}:{node.lineno}"


def test_a_helper_replaced_on_api_client_is_the_one_a_phase_uses(
        tmp_path, monkeypatch):
    monkeypatch.setattr(api, "_leaked_call_markup",
                        lambda name, args: "replaced on api_client")
    perms = api.KitToolPermissions(workspace=tmp_path, mode="default")
    out = api._DocToolExecutor()._run_permission_gate(
        "bash", {"command": "ls"}, perms)
    assert out == "replaced on api_client"


def test_the_orchestrator_stays_short_and_runs_the_phases_in_order():
    src = inspect.getsource(api._DocToolExecutor._run_permission_gate)
    assert len(src.splitlines()) <= 100
    assert [p.__name__ for p in pg.BEFORE_THE_TOOL] == [
        "before_the_tool_rules", "locked_network_tool", "web_egress",
        "locked_run_tests"]
    assert [p.__name__ for p in pg.BASH] == [
        "deny_tier", "egress_and_ledger", "own_dialogs", "github_rules",
        "publish_consent", "bypass", "admissions", "ask_or_refuse"]


def test_first_returns_the_first_verdict_and_none_is_a_verdict():
    call = object()
    assert pg.first(call, (lambda c: pg.NEXT, lambda c: None,
                           lambda c: "late")) is None
    assert pg.first(call, (lambda c: pg.NEXT,)) is pg.NEXT
    assert repr(pg.NEXT) == "NEXT"
