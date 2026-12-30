"""The modules split out of ``delfin/agent/engine.py`` stay part of the engine.

``delfin/agent/engine_parts`` holds mixins that ``AgentEngine`` inherits.  The
split was a pure move, so three things must hold for as long as it exists:

* every member a part defines is reached through ``AgentEngine`` as the SAME
  object (``AgentEngine.x is Part.x``) -- the engine does not shadow it with a
  second copy, and a monkeypatch on ``AgentEngine`` still bites;
* no part imports ``delfin.agent.engine`` at module level (that would be an
  import cycle: engine.py imports the parts);
* each part imports on its own, in a fresh interpreter, before the engine.
"""
from __future__ import annotations

import ast
import inspect
import subprocess
import sys
from pathlib import Path

import pytest

from delfin.agent.engine import AgentEngine

ROOT = Path(__file__).resolve().parents[1]
PARTS = sorted(p for p in (ROOT / "delfin" / "agent" / "engine_parts").glob("*.py")
               if p.name != "__init__.py")


def _mixins():
    return [k for k in AgentEngine.__mro__[1:]
            if k.__module__.startswith("delfin.agent.engine_parts.")]


def test_every_part_is_inherited():
    modules = {k.__module__.rsplit(".", 1)[1] for k in _mixins()}
    assert modules == {p.stem for p in PARTS}


@pytest.mark.parametrize("mixin", _mixins(), ids=lambda k: k.__name__)
def test_a_part_member_is_the_engines_member(mixin):
    own = [n for n in vars(mixin) if not (n.startswith("__") and n.endswith("__"))]
    assert own
    shadowed = [n for n in own if n in vars(AgentEngine)]
    assert not shadowed, f"AgentEngine defines these again: {shadowed}"
    for name in own:
        assert inspect.getattr_static(AgentEngine, name) is vars(mixin)[name], name


def test_a_monkeypatch_on_the_engine_still_bites(monkeypatch):
    eng = AgentEngine.__new__(AgentEngine)
    monkeypatch.setattr(AgentEngine, "_turn_describes_intent", lambda self: "patched")
    assert eng._turn_describes_intent() == "patched"
    monkeypatch.undo()
    assert "_turn_describes_intent" not in vars(AgentEngine)


@pytest.mark.parametrize("path", PARTS, ids=lambda p: p.name)
def test_a_part_does_not_import_the_engine(path):
    tree = ast.parse(path.read_text(encoding="utf-8"))
    for node in tree.body:
        if isinstance(node, ast.ImportFrom):
            target = "." * node.level + (node.module or "")
            assert target not in ("..engine", "delfin.agent.engine"), target
            assert not (target == ".." and any(a.name == "engine" for a in node.names))
        if isinstance(node, ast.Import):
            assert all(a.name != "delfin.agent.engine" for a in node.names)


@pytest.mark.parametrize("path", PARTS, ids=lambda p: p.name)
def test_a_part_imports_first_in_a_fresh_interpreter(path, tmp_path):
    from conftest import child_env

    module = f"delfin.agent.engine_parts.{path.stem}"
    out = subprocess.run(
        [sys.executable, "-c",
         f"import {module}, sys; print('delfin.agent.engine' in sys.modules)"],
        cwd=ROOT, env=child_env(tmp_path), capture_output=True, text=True,
        timeout=120)
    assert out.returncode == 0, out.stderr
    assert out.stdout.strip() == "False"


# --- step 2: the steering and status blocks (engine_parts/steering_blocks.py)

_STEERING_CONSTANTS = ("_STEERING_ROLES", "_MID_TURN_STEERING_KEYS",
                       "_DRAINED_STEERING_KEYS", "_MAX_STEERING_REFRESHES",
                       "_FOREIGN_TASKS_TURN_CAP")


@pytest.mark.parametrize("name", _STEERING_CONSTANTS)
def test_a_moved_steering_constant_is_the_engines_constant(name):
    """The constants left engine.py with the blocks; the old path still
    hands out the same object, so ``engine.X`` and the part agree."""
    from delfin.agent import engine
    from delfin.agent.engine_parts import steering_blocks

    assert getattr(engine, name) is getattr(steering_blocks, name)


def test_the_steering_part_is_inherited():
    from delfin.agent.engine_parts.steering_blocks import SteeringBlocksMixin

    assert SteeringBlocksMixin in AgentEngine.__mro__
    for name in ("_steering_blocks", "_drain_turn_steering",
                 "_build_context_status_block", "_note_stray_write"):
        assert name not in vars(AgentEngine), name
        assert getattr(AgentEngine, name) is vars(SteeringBlocksMixin)[name]


def test_a_monkeypatch_on_the_engine_bites_inside_a_moved_block(monkeypatch):
    """A moved block calls its helpers through ``self``: a patch on
    ``AgentEngine`` reaches it, and undoing it restores the part's own."""
    from delfin.agent.engine_parts.steering_blocks import SteeringBlocksMixin

    eng = AgentEngine.__new__(AgentEngine)
    eng.messages = [{"role": "user", "content": "hello"}]
    assert eng._build_unmet_delegation_block() == ""
    monkeypatch.setattr(AgentEngine, "_delegation_was_requested",
                        lambda self: True)
    assert eng._build_unmet_delegation_block().startswith(
        "# Open request: delegation")
    monkeypatch.undo()
    assert AgentEngine._delegation_was_requested \
        is SteeringBlocksMixin._delegation_was_requested
    assert eng._build_unmet_delegation_block() == ""


def test_a_moved_lazy_import_reaches_its_own_module(monkeypatch):
    """The moved bodies import lazily one package level deeper; a patch on
    the module they import from still bites at call time."""
    from delfin.agent import repo_error_hints

    monkeypatch.setattr(repo_error_hints, "user_hint",
                        lambda text: f"hint for {text}")
    eng = AgentEngine.__new__(AgentEngine)
    eng._note_repo_errors("worktree")
    assert eng._build_repo_errors_block() == "hint for worktree"


def test_the_moved_steering_constants_keep_their_values():
    """The move carried the values unchanged: which roles get the blocks,
    which re-send mid-turn, which drain, the refresh ceiling and how late
    the open-work notice may come (the values on the commit before)."""
    from delfin.agent import engine

    assert engine._STEERING_ROLES == ("solo_agent", "dashboard_agent",
                                      "office_agent")
    assert engine._MID_TURN_STEERING_KEYS == frozenset({
        "context_status", "open_tasks", "unmet_delegation", "unmet_tasklist",
        "finished_jobs", "finished_subagents", "budget", "answered"})
    assert engine._DRAINED_STEERING_KEYS == ("finished_jobs",
                                             "finished_subagents", "answered")
    assert engine._MAX_STEERING_REFRESHES == 6
    assert engine._FOREIGN_TASKS_TURN_CAP == 7
