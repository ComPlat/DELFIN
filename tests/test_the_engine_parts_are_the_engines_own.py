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
