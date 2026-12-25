"""The modules split out of ``delfin/agent/office.py`` stay behind its surface.

``delfin/agent/office_parts`` holds the office layer by responsibility;
``delfin/agent/office.py`` re-exports every name they define, because the
tool layer, the dashboard viewers and the tests import from
``delfin.agent.office``. The split was a pure move, so three things must hold
for as long as it exists:

* every name a part defines is importable from ``delfin.agent.office`` as the
  SAME object (no second copy, no stale constant);
* no part imports ``delfin.agent.office`` (that would be an import cycle:
  office.py imports the parts);
* each part imports on its own, in a fresh interpreter, before office.py.
"""
from __future__ import annotations

import ast
import importlib
import subprocess
import sys
from pathlib import Path

import pytest

from delfin.agent import office

ROOT = Path(__file__).resolve().parents[1]
PARTS = sorted(p for p in (ROOT / "delfin" / "agent" / "office_parts").glob("*.py")
               if p.name != "__init__.py")


def _defined(path: Path) -> list[str]:
    names = []
    for node in ast.parse(path.read_text(encoding="utf-8")).body:
        if isinstance(node, (ast.FunctionDef, ast.AsyncFunctionDef, ast.ClassDef)):
            names.append(node.name)
        elif isinstance(node, ast.Assign):
            names += [t.id for t in node.targets if isinstance(t, ast.Name)]
        elif isinstance(node, ast.AnnAssign) and isinstance(node.target, ast.Name):
            names.append(node.target.id)
    return names


def test_there_are_parts():
    assert PARTS


@pytest.mark.parametrize("path", PARTS, ids=lambda p: p.name)
def test_every_name_of_a_part_is_the_office_name(path):
    part = importlib.import_module(f"delfin.agent.office_parts.{path.stem}")
    names = _defined(path)
    assert names
    missing = [n for n in names if not hasattr(office, n)]
    assert not missing, f"office.py does not re-export {missing}"
    other = [n for n in names if getattr(office, n) is not getattr(part, n)]
    assert not other, f"office.py holds another object for {other}"


@pytest.mark.parametrize("path", PARTS, ids=lambda p: p.name)
def test_a_part_does_not_import_the_office_module(path):
    for node in ast.walk(ast.parse(path.read_text(encoding="utf-8"))):
        if isinstance(node, ast.ImportFrom):
            target = "." * node.level + (node.module or "")
            assert target not in ("..office", "delfin.agent.office"), target
            assert not (target in ("..", "delfin.agent")
                        and any(a.name == "office" for a in node.names))
        if isinstance(node, ast.Import):
            assert all(a.name != "delfin.agent.office" for a in node.names)


@pytest.mark.parametrize("path", PARTS, ids=lambda p: p.name)
def test_a_part_imports_first_in_a_fresh_interpreter(path, tmp_path):
    from conftest import child_env

    module = f"delfin.agent.office_parts.{path.stem}"
    out = subprocess.run(
        [sys.executable, "-c",
         f"import {module}, sys; print('delfin.agent.office' in sys.modules)"],
        cwd=ROOT, env=child_env(tmp_path), capture_output=True, text=True,
        timeout=120)
    assert out.returncode == 0, out.stderr
    assert out.stdout.strip() == "False"
