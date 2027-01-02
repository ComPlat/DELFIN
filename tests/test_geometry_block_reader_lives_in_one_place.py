"""The ORCA geometry readers live in ONE place each.

Two mechanisms, two owners:

* the ``.out`` ``CARTESIAN COORDINATES (ANGSTROEM)`` block parser lives in
  :mod:`delfin.tools.geometry_edit` (``_cartesian_blocks`` /
  ``last_geometry_rows`` / ``trajectory_xyz``);
* the ``<base>.xyz`` beside ``<base>.out`` reader lives in
  :mod:`delfin.orca_read` (``_beside_xyz_text`` / ``_final_geometry_text``).

A second copy of either one is how claim checking came to read the FIRST
block of an optimisation while every other reader took the last. The scan
walks ``delfin/`` with ``ast`` and fails when a function outside the owner
parses the block or reads the beside-xyz itself. The allow-list holds the
owner and the sites the package deliberately leaves alone, each with its
reason. A seeded copy in a temp tree proves the scan can still see one.
"""
from __future__ import annotations

import ast
from pathlib import Path

from delfin.tools import geometry_edit

REPO = Path(__file__).resolve().parent.parent
PACKAGE = REPO / "delfin"

_HEADER = "CARTESIAN COORDINATES"

#: Functions allowed to parse a CARTESIAN COORDINATES block, -> reason.
BLOCK_ALLOWED = {
    "delfin/tools/geometry_edit.py::_cartesian_blocks":
        "owner: the one .out coordinate-block parser",
    "delfin/tools/geometry_edit.py::last_geometry_rows":
        "owner: positions on the last header and hands that block to "
        "_cartesian_blocks, so only the last block is parsed",
    "delfin/build_up_complex.py::extract_optimized_xyz":
        "KEEP site (brief): the metal-complex builder's last-block regex "
        "extractor, a different mechanism (writes a docked xyz file)",
}

#: Functions allowed to read <base>.xyz beside the .out themselves.
BESIDE_ALLOWED = {
    "delfin/orca_read.py::_beside_xyz_text":
        "owner: the one beside-xyz text reader",
}


def _doc_node(fn: ast.AST):
    body = getattr(fn, "body", [])
    if (body and isinstance(body[0], ast.Expr)
            and isinstance(body[0].value, ast.Constant)
            and isinstance(body[0].value.value, str)):
        return body[0].value
    return None


def _strings(fn: ast.AST):
    doc = _doc_node(fn)
    return [n.value for n in ast.walk(fn)
            if isinstance(n, ast.Constant) and isinstance(n.value, str)
            and n is not doc]


def _calls_attr(fn: ast.AST, *attrs) -> bool:
    return any(isinstance(n, ast.Call) and isinstance(n.func, ast.Attribute)
               and n.func.attr in attrs for n in ast.walk(fn))


def _marker_names(tree: ast.Module) -> set:
    """Module-level names bound to a string holding the block header."""
    out = set()
    for node in tree.body:
        if isinstance(node, ast.Assign):
            for target in node.targets:
                if isinstance(target, ast.Name) and any(
                        isinstance(v, ast.Constant) and isinstance(v.value, str)
                        and _HEADER in v.value for v in ast.walk(node.value)):
                    out.add(target.id)
    return out


def _names(fn: ast.AST) -> set:
    return {n.id for n in ast.walk(fn) if isinstance(n, ast.Name)}


def _parses_a_coordinate_block(fn: ast.AST, markers: set) -> bool:
    """The function names the block header and splits or searches lines."""
    if not any(_HEADER in s for s in _strings(fn)):
        if not (_names(fn) & markers):
            return False
    return _calls_attr(fn, "split", "splitlines", "find", "rfind",
                       "findall", "search", "match")


def _reads_beside_xyz(fn: ast.AST) -> bool:
    """The function forms ``<base>.xyz`` and reads that path as text."""
    assigned = set()
    for node in ast.walk(fn):
        if isinstance(node, ast.Assign) and isinstance(node.value, ast.Call):
            func = node.value.func
            if (isinstance(func, ast.Attribute)
                    and func.attr == "with_suffix"
                    and any(isinstance(a, ast.Constant) and a.value == ".xyz"
                            for a in node.value.args)):
                assigned |= {t.id for t in node.targets
                             if isinstance(t, ast.Name)}
    if not assigned:
        return False
    for node in ast.walk(fn):
        if not isinstance(node, ast.Call):
            continue
        func = node.func
        if isinstance(func, ast.Attribute) and func.attr == "read_text":
            if isinstance(func.value, ast.Name) and func.value.id in assigned:
                return True
        if isinstance(func, ast.Name) and func.id == "open":
            if (node.args and isinstance(node.args[0], ast.Name)
                    and node.args[0].id in assigned):
                return True
    return False


def scan(root: Path) -> tuple[set, set]:
    """``(block_parsers, beside_readers)`` found under ``root``."""
    blocks: set = set()
    beside: set = set()
    for path in sorted(root.rglob("*.py")):
        try:
            src = path.read_text(encoding="utf-8", errors="ignore")
        except OSError:
            continue
        if "CARTESIAN" not in src and "with_suffix" not in src:
            continue
        try:
            tree = ast.parse(src)
        except SyntaxError:
            continue
        markers = _marker_names(tree)
        rel = path.relative_to(root.parent if root.name == "delfin"
                               else root).as_posix()
        for fn in ast.walk(tree):
            if not isinstance(fn, (ast.FunctionDef, ast.AsyncFunctionDef)):
                continue
            key = f"{rel}::{fn.name}"
            if _parses_a_coordinate_block(fn, markers):
                blocks.add(key)
            if _reads_beside_xyz(fn):
                beside.add(key)
    return blocks, beside


def test_the_coordinate_block_is_parsed_only_by_its_owner():
    blocks, _ = scan(PACKAGE)
    extra = sorted(blocks - set(BLOCK_ALLOWED))
    assert not extra, (
        "a second CARTESIAN COORDINATES block parser appeared outside "
        f"delfin/tools/geometry_edit.py: {extra}; read the block through "
        "delfin.tools.geometry_edit.last_geometry_rows")
    stale = sorted(set(BLOCK_ALLOWED) - blocks)
    assert not stale, f"allow-list names a function that no longer parses: {stale}"


def test_the_beside_xyz_is_read_only_by_its_owner():
    _, beside = scan(PACKAGE)
    extra = sorted(beside - set(BESIDE_ALLOWED))
    assert not extra, (
        "a second <base>.xyz reader appeared outside delfin/orca_read.py: "
        f"{extra}; read it through delfin.orca_read._beside_xyz_text")
    stale = sorted(set(BESIDE_ALLOWED) - beside)
    assert not stale, f"allow-list names a function that no longer reads: {stale}"


def test_the_owner_is_the_one_the_callers_import():
    """The product callers resolve to the owner's function, not a local copy."""
    from delfin.agent import claim_locator, energy_profile
    from delfin.gibbs_profile import discover
    from delfin import nmr_spectrum

    assert geometry_edit.last_geometry_rows is not None
    for module in (claim_locator, energy_profile, discover, nmr_spectrum):
        assert not hasattr(module, "last_geometry_rows"), module.__name__


def test_the_allow_list_cannot_hide_a_copy_beside_the_owner(tmp_path: Path):
    """Seeded control: a copy of the block parse in a temp tree is found."""
    (tmp_path / "copy.py").write_text(
        'HEADER = "CARTESIAN COORDINATES (ANGSTROEM)"\n'
        "def grab(text):\n"
        "    at = text.rfind(HEADER)\n"
        "    return text[at:].splitlines()\n",
        encoding="utf-8")
    (tmp_path / "beside.py").write_text(
        "def read_it(out):\n"
        "    p = out.with_suffix('.xyz')\n"
        "    return p.read_text()\n",
        encoding="utf-8")
    blocks, beside = scan(tmp_path)
    assert blocks == {"copy.py::grab"}
    assert beside == {"beside.py::read_it"}
