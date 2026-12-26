"""The unattended-policy docs say what is actually wired.

Finding F6 (x2-18): ``delfin/agent/unattended_policy.py`` claimed in its
module docstring to be "called by the gate where a confirmation dialog would
otherwise open (api_client, _classifier_second_opinion, 21440+)", and
``docs/unattended_mode.md`` repeated the claim. No product module imports
the policy: the live unattended behaviour is ``api_client._turn_lockout``
(the third-refusal pause) and ``_no_watcher_floor`` /
``watcher_floor.no_watcher_floor``.

RED on origin/main: the docstring still claims the gate caller and the docs
still say the policy makes the decision.
GREEN after: both say plainly the module is not wired and name the real
live path; the source scan shows no product module imports it; the live
path still behaves as the corrected docs describe.
"""

from __future__ import annotations

import ast
from pathlib import Path

import delfin.agent as _agent_pkg
import delfin.agent.unattended_policy as up


def _product_importers() -> list[str]:
    """Product modules (delfin/**) that import unattended_policy."""
    root = Path(_agent_pkg.__file__).resolve().parents[1]
    hits = []
    for path in root.rglob("*.py"):
        if path.name == "unattended_policy.py":
            continue
        try:
            tree = ast.parse(path.read_text(encoding="utf-8", errors="replace"))
        except SyntaxError:
            continue
        for node in ast.walk(tree):
            if isinstance(node, ast.Import):
                for alias in node.names:
                    if "unattended_policy" in alias.name:
                        hits.append(str(path))
            elif isinstance(node, ast.ImportFrom):
                mod = node.module or ""
                if ("unattended_policy" in mod
                        or any(a.name == "unattended_policy"
                               for a in node.names)):
                    hits.append(str(path))
    return sorted(set(hits))


def test_the_policy_docstring_and_docs_say_it_is_not_wired():
    doc = up.__doc__ or ""
    assert "NOT WIRED" in doc, "module docstring must say the policy is not wired"
    assert "called by the gate" not in doc, (
        "the docstring still claims a gate caller no code has")
    repo_root = Path(_agent_pkg.__file__).resolve().parents[2]
    docs = repo_root / "docs" / "unattended_mode.md"
    body = docs.read_text(encoding="utf-8")
    assert "NOT wired" in body, "docs/unattended_mode.md must state the status"
    assert "_turn_lockout" in body, (
        "the docs must name the live unattended pause path")
    assert _product_importers() == [], (
        "the docs say the module is not wired but a product module imports "
        f"it: {_product_importers()}")


def _perms(tmp_path, monkeypatch):
    from delfin.agent import api_client as A
    monkeypatch.setattr(A, "_bash_runs_caged", lambda perms: False)
    monkeypatch.setattr(
        A, "_classifier_settings",
        lambda: {"model": "m", "rules": [], "broad": False})
    ws = tmp_path / "wt"
    ws.mkdir()
    p = A.KitToolPermissions(workspace=ws.resolve(), mode="bypassPermissions")
    p.classifier_runner = lambda prompt, model: (
        "DECISION: refuse\nREASON: not the user's task")
    p.classifier_messages = [{"role": "user",
                              "content": "build and test the pipeline"}]
    p.confirm_callback = None          # nobody at the terminal
    return A, p


def test_the_live_pause_path_is_turn_lockout_not_the_policy(
        tmp_path, monkeypatch):
    """The behaviour the corrected docs describe is the one that runs: three
    refusals then a pause from _turn_lockout, and unattended_policy.decide
    is never called."""
    A, perms = _perms(tmp_path, monkeypatch)

    def _boom(*a, **k):
        raise AssertionError(
            "unattended_policy.decide was called: the gate does wire it now")

    monkeypatch.setattr(up, "decide", _boom)
    ex = A._DocToolExecutor()
    out = []
    for cmd in ("cmd-one --flag", "cmd-two --flag", "cmd-three --flag",
                "cmd-four --flag"):
        out.append(ex._classifier_second_opinion(
            perms, "bash", {"command": cmd}, "bypassPermissions"))
    locked = out[-1]
    assert locked and "PAUSED" in locked and "operator" in locked
