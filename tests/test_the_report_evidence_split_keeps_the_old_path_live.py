"""The report-evidence split keeps the old path live, patches included.

``delfin/agent/subagents.py`` was 6894 lines. The pure constants, predicates
and claim scanners were extracted into ``delfin/agent/subagent_evidence.py``,
and the parent re-imports them under their old names.

That move has one failure mode worth a test, and it is silent. If the parent
had *copied* the helpers instead of re-importing them -- or if the callers had
moved into the new module -- then ``delfin.agent.subagents.collect_report_evidence``
and the object the verification code actually calls would be two different
things. Every test that patches the old path would still pass, because a
monkeypatch on a name nobody reads does nothing: the real function runs, and
the "scanner crashed" cases simply stop crashing without any assertion
noticing.

So the tests below check two separate facts:

* the helpers live in the new module and the old path hands back the SAME
  objects (``is``, not ``==``), which is what makes a patch on the old path
  reach the moved code; and
* a patch on the old path still changes the production result -- driven
  through ``SubagentResult.to_payload``, the real call chain a finished
  delegate's payload passes through, not through the helper directly.

The first is red on the base this split was made from (the module does not
exist there). The second holds on both trees on purpose: it is the control
that would catch a future extraction breaking the seam.
"""
from __future__ import annotations

import ast
import pathlib

from delfin.agent import subagents as sa

REPO = pathlib.Path(__file__).resolve().parents[1]
NEW = REPO / "delfin" / "agent" / "subagent_evidence.py"

#: Names the extraction moved, one per kind: a class, a constant, a predicate
#: and a scanner. Each must resolve on the old path to the new module's object.
MOVED = [
    "ReportClaim",
    "_WRITE_TOOL_NAMES",
    "_VERIFY_MAX_TEXT",
    "_writes_anything",
    "_output_shows_failures",
    "_declared_paths",
    "scan_report_test_claims",
    "scan_report_completion_claims",
]


def _payload(text: str, calls=None) -> dict:
    return {"subagent_type": "general-purpose", "description": "check it",
            "final_text": text, "tool_calls": list(calls or [])}


# ---------------------------------------------------------------------------
# The split happened, and the old path hands back the new module's objects
# ---------------------------------------------------------------------------

def test_the_pure_helpers_now_live_in_their_own_module():
    """Red on the base: the module does not exist before the extraction."""
    from delfin.agent import subagent_evidence as ev

    for name in MOVED:
        assert hasattr(ev, name), f"{name} did not move to subagent_evidence"
    # ...and the parent still exposes every one of them under its old name.
    for name in MOVED:
        assert hasattr(sa, name), f"{name} disappeared from the old path"


def test_the_old_path_and_the_new_module_are_one_object():
    """``is``, not ``==``: a copy would leave a patch on the old path dead."""
    from delfin.agent import subagent_evidence as ev

    shared = [getattr(sa, n) for n in MOVED]
    moved = [getattr(ev, n) for n in MOVED]
    for name, old, new in zip(MOVED, shared, moved):
        assert old is new, (
            f"subagents.{name} is not subagent_evidence.{name}; the parent "
            f"copied it instead of re-importing it, so a monkeypatch on the "
            f"old path no longer reaches the code that runs")


def test_the_new_module_imports_nothing_from_api_client():
    """The extraction must not hand the new module an api_client dependency.

    ``api_client`` imports ``subagents``; ``_paths_in_grep_hits`` reaches
    ``_paths_in_grep_output`` through a function-local import for that reason,
    and it deliberately stayed in the parent.
    """
    tree = ast.parse(NEW.read_text(encoding="utf-8"))
    offenders = []
    for node in ast.walk(tree):
        if isinstance(node, ast.ImportFrom) and node.module \
                and "api_client" in node.module:
            offenders.append(ast.unparse(node))
        elif isinstance(node, ast.Import):
            offenders += [ast.unparse(node) for a in node.names
                          if "api_client" in a.name]
    assert offenders == [], f"subagent_evidence imports api_client: {offenders}"

    from delfin.agent import subagent_evidence as ev
    assert not hasattr(ev, "_paths_in_grep_hits"), (
        "_paths_in_grep_hits carries the api_client import and must stay in "
        "the parent")


def test_the_new_module_imports_nothing_back_from_subagents():
    """The direction is ``subagents -> subagent_evidence``, never the reverse.

    A module-level import back would be an import-time cycle, which
    ``tests/fixtures/import_time_cycles.txt`` refuses; and it is the failure
    that turns a one-way extraction into two modules that cannot be imported
    in isolation. Red on the base for the same reason as the split itself:
    ``subagent_evidence`` does not exist there.
    """
    tree = ast.parse(NEW.read_text(encoding="utf-8"))
    forbidden = {"subagents"}
    offenders = []
    for node in tree.body:  # MODULE level: a lazy in-function import is not
        if isinstance(node, ast.ImportFrom) and node.level == 1:  # a cycle
            if (node.module or "").split(".")[0] in forbidden:
                offenders.append(ast.unparse(node))
        elif isinstance(node, ast.Import):
            for alias in node.names:
                parts = alias.name.split(".")
                if parts[:2] == ["delfin", "agent"]:
                    parts = parts[2:]
                if parts and parts[0] in forbidden:
                    offenders.append(ast.unparse(node))
    assert offenders == [], (
        f"subagent_evidence imports back from subagents: {offenders} -- the "
        f"split must stay one-way")

    # And the parent really does load the new module (the re-export is live).
    parent = ast.parse((REPO / "delfin" / "agent" / "subagents.py")
                       .read_text(encoding="utf-8"))
    assert any(isinstance(n, ast.ImportFrom) and n.level == 1
               and n.module == "subagent_evidence" for n in parent.body), (
        "subagents.py no longer imports subagent_evidence; the re-export that "
        "keeps the old path live is gone")


# ---------------------------------------------------------------------------
# The seam: a patch on the old path still bites through the production chain
# ---------------------------------------------------------------------------

def _explode(*_a, **_k):
    raise RuntimeError("scanner broke")


def test_a_patch_on_the_old_path_still_bites_the_production_chain(monkeypatch):
    """Control (green on both trees): the seam the extraction had to preserve.

    Driven through ``SubagentResult.to_payload`` -- the call a finished
    delegate's result takes -- so this measures the wiring, not the helper.
    """
    clean = sa.SubagentResult(
        subagent_type="general-purpose", description="d",
        final_text="All tests pass.",
        tool_calls=[{"name": "run_tests", "input": {"path": "t.py"},
                     "output": "12 passed"}]).to_payload()
    assert clean["verification"]["status"] == "checked"

    monkeypatch.setattr(sa, "collect_report_evidence", _explode)
    broken = sa.SubagentResult(
        subagent_type="general-purpose", description="d",
        final_text="All tests pass.",
        tool_calls=[{"name": "run_tests", "input": {"path": "t.py"},
                     "output": "12 passed"}]).to_payload()

    assert broken["verification"]["status"] == "unavailable", (
        "the patch on subagents.collect_report_evidence did not reach the "
        "verifier -- the callers moved away from the name the tests patch")
    assert broken.get("verification_notice"), "a silent failure is the failure"


def test_a_patch_on_the_old_path_reaches_a_moved_scanner(monkeypatch):
    """Control (green on both trees): the scanners moved, their caller did not."""
    calls = [{"name": "run_tests", "input": {"path": "t.py"},
              "output": "12 passed"}]
    assert sa.verify_subagent_report(
        _payload("All tests pass.", calls))["status"] == "checked"

    monkeypatch.setattr(sa, "scan_report_test_claims", _explode)
    verdict = sa.verify_subagent_report(_payload("All tests pass.", calls))
    assert verdict["status"] == "unavailable", (
        "a patch on the re-exported scanner did not bite the verifier that "
        "now imports it from subagent_evidence")
