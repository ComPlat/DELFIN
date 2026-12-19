"""The second-opinion gate asks when the roster has no independent judge.

``patches/classifier-two-families.patch`` carries the transport half of the
classifier rule: an empty ``classifier_model`` means "no independent judge"
(the gate asks the person, records the outage, and never falls back to the
configured model), ``_classifier_once`` never falls back to ``self.model``,
and ``_classifier_complete`` never swaps a ``kit.*`` id to ``self.model``.

This test copies the ``delfin`` package into a temporary tree, applies the
patch there, and drives the real gate in a subprocess against that copy.
Without the patch the gate allows on the actor's own family; with it the
gate asks.
"""
from __future__ import annotations

import json
import shutil
import subprocess
import sys
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]
PATCH = REPO / "patches" / "classifier-two-families.patch"

_DRIVER = r'''
import json, sys
from types import SimpleNamespace
from delfin.agent import api_client as A
from delfin.agent import model_capabilities as MC

ALLOW = "DECISION: allow\nREASON: part of the task."
TASK = [{"role": "user", "content": "review the branch"}]
provider, session_model, roster = sys.argv[1], sys.argv[2], set(sys.argv[3:])


class Transport:
    def __init__(self):
        self.models = []

    def with_options(self, **_kw):
        return self

    @property
    def chat(self):
        return SimpleNamespace(completions=SimpleNamespace(create=self._create))

    def _create(self, *, model, messages, max_tokens, stream):
        self.models.append(model)
        if model not in roster:
            raise RuntimeError(f"model not served here: {model}")
        return SimpleNamespace(choices=[SimpleNamespace(
            message=SimpleNamespace(content=ALLOW), finish_reason="stop")])


shown = []


def ask(name, args, preview):
    shown.append((name, preview))
    return False


MC.kit_models_served = lambda *a, **k: set(roster)
A._classifier_settings = lambda: {"model": "kit.deepseek-v4-flash",
                                  "explicit_model": False, "rules": [],
                                  "broad": False}
client = A.OpenAIClient.__new__(A.OpenAIClient)
client.model = session_model
client._provider = provider
client._base_url = "https://example.invalid/v1"
client._api_key = "test-key-not-real"
client.metrics_session = ""
client.client = Transport()
perms = A.KitToolPermissions(workspace="/tmp", mode="acceptEdits")
client._attach_classifier_runner(perms)
perms.classifier_messages = TASK
perms.confirm_callback = ask
out = A._DocToolExecutor()._classifier_second_opinion(
    perms, "session_message", {"to": "ec9c6393", "message": "review"},
    perms.mode)
print(json.dumps({"shown": len(shown), "allowed": out is None,
                  "out": str(out or "")[:120],
                  "models": client.client.models,
                  "primary": perms.classifier_model,
                  "confirm": list(perms.classifier_confirm_models or ())}))
'''


def _driver_tree(tmp_path: Path, apply_patch: bool = True) -> Path:
    tree = tmp_path / "tree"
    tree.mkdir()
    shutil.copytree(REPO / "delfin", tree / "delfin",
                    ignore=shutil.ignore_patterns("__pycache__", "*.pyc"))
    if apply_patch:
        got = subprocess.run(["git", "apply", str(PATCH)], cwd=tree,
                             capture_output=True, text=True)
        assert got.returncode == 0, got.stderr
    return tree


def _run(tree: Path, provider: str, actor: str, roster: list[str]) -> dict:
    script = tree / "_drive.py"
    script.write_text(_DRIVER, encoding="utf-8")
    got = subprocess.run([sys.executable, str(script), provider, actor, *roster],
                         cwd=tree, capture_output=True, text=True,
                         env={"PYTHONPATH": str(tree), "PATH": "/usr/bin:/bin"})
    assert got.returncode == 0, got.stderr[-2000:]
    return json.loads(got.stdout.strip().splitlines()[-1])


def test_the_gate_asks_on_a_kit_actor_with_a_one_family_roster(tmp_path):
    """KIT deepseek actor, deepseek-only roster: ASK, never allowed."""
    tree = _driver_tree(tmp_path)
    r = _run(tree, "kit", "kit.deepseek-v4-flash", ["kit.deepseek-v4-flash"])
    assert r["shown"] >= 1, r
    assert not r["allowed"], r


def test_the_gate_asks_on_a_blablador_actor_with_an_empty_roster(tmp_path):
    """Blablador glm-5 actor, empty roster: ASK, never the swapped self.model."""
    tree = _driver_tree(tmp_path)
    r = _run(tree, "blablador", "glm-5", [])
    assert r["shown"] >= 1, r
    assert not r["allowed"], r
    assert "glm-5" not in r["models"], (
        "the gate sent a request to the actor's own model", r)


def test_the_gate_asks_on_an_alias_actor_with_no_other_family_served(tmp_path):
    """alias-glm-5.3-flash actor, alias-only roster: one family, so ASK."""
    tree = _driver_tree(tmp_path)
    r = _run(tree, "blablador", "alias-glm-5.3-flash",
             ["alias-glm-5.3-flash"])
    assert r["shown"] >= 1, r
    assert not r["allowed"], r
    assert "alias-glm-5.3-flash" not in r["models"], (
        "the gate sent a request to the actor's own model", r)


def test_without_the_patch_the_gate_allows_on_the_actors_own_family(tmp_path):
    """Control: the unpatched tree allows -- so the three cases above are RED
    without the patch, for the reason they name."""
    tree = _driver_tree(tmp_path, apply_patch=False)
    kit = _run(tree, "kit", "kit.deepseek-v4-flash",
               ["kit.deepseek-v4-flash"])
    assert kit["allowed"], kit
    assert kit["shown"] == 0, kit
    alias = _run(tree, "blablador", "alias-glm-5.3-flash",
                 ["alias-glm-5.3-flash"])
    assert alias["allowed"], alias
    assert "alias-glm-5.3-flash" in alias["models"], alias
