"""A marker taxonomy that is not held to the code is a document about nothing.

Input: ``tests/TAXONOMY.md`` and the code that decides which markers exist --
the ``addinivalue_line("markers", ...)`` registrations in
``tests/conftest.py`` and every ``pytest.mark.<name>`` / ``add_marker(...)``
in ``tests/``.

Output: `tests/TAXONOMY.md` and the suite agree, in both directions:

- a marker the suite uses or registers, and the taxonomy does not list, fails
  -- so a new kind of test cannot appear without saying what it means;
- a marker the taxonomy lists, and the suite neither uses nor registers,
  fails -- so the document cannot describe a marker that no longer exists.

Both are read from the code, never from a hand-kept list in this file: the
registrations come from ``tests/conftest.py``'s own calls, and the uses from
an AST walk of ``tests/``. A list here would be a third copy to drift.

Why the AST and not pytest's collected items: the fast gate runs
``-m "not slow"``, so the ``slow``-marked tests are not in ``session.items``
at all, and a check over collected items would go quiet about exactly the
markers that decide what the gate skips. Reading the source sees every one.

Semantics pinned here: the marker set is what the code says it is; the table
is what the reader is told; and neither may name something the other does not.
``test_a_marker_nobody_documented_is_reported`` and
``test_a_documented_marker_nobody_uses_is_reported`` fail on a table that has
drifted, so this is not a test that can only agree with itself.

Not machine-bound: the oracle is two files in this repository and an AST
walk of ``tests/``. Nothing here asks what this host has installed.
"""

from __future__ import annotations

import ast
import functools
import re
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]
TESTS = REPO / "tests"
TAXONOMY = TESTS / "TAXONOMY.md"
CONFTEST = TESTS / "conftest.py"

#: pytest's own markers, plus the ones plugins this suite installs register.
#: They are not DELFIN's to define, so the taxonomy may leave them out; the
#: check for "used but undocumented" skips them. Kept apart from the table so
#: a plugin's marker is not mistaken for a taxonomy gap.
_NOT_DELFINS = frozenset({
    "parametrize", "usefixtures", "skip", "skipif", "xfail", "filterwarnings",
    "timeout", "no_cover", "anyio", "tryfirst", "trylast",
})


def _pytest_aliases(tree: ast.Module) -> set[str]:
    """Every module-level name ``pytest`` is bound to in this module."""
    names = {"pytest"}
    for node in ast.walk(tree):
        if isinstance(node, ast.Import):
            for alias in node.names:
                if alias.name == "pytest" and alias.asname:
                    names.add(alias.asname)
    return names


def _markers_in(path: Path) -> set[str]:
    """Markers this file both uses and applies from a hook.

    ``@pytest.mark.slow`` is an attribute chain rooted at the pytest alias;
    ``item.add_marker(pytest.mark.slow)`` is the same name inside a call. Both
    are read, because a marker applied by ``pytest_collection_modifyitems``
    (``slow``, ``private_fixtures``) is not written as a decorator anywhere.

    A file whose text contains neither ``.mark.`` nor ``add_marker`` is not
    parsed at all. That is a syntactic fact, not a heuristic: every marker
    access is an attribute chain through ``mark`` or a registration call, so
    neither spelling can occur without one of those substrings. It keeps the
    walk over ~3 700 files to the ~1 100 that can hold a marker.
    """
    text = path.read_text(encoding="utf-8")
    if ".mark." not in text and "add_marker" not in text:
        return set()
    tree = ast.parse(text)
    aliases = _pytest_aliases(tree)
    # ``from pytest import mark [as m]`` binds ``mark`` itself.
    marks = {a.asname or a.name for n in ast.walk(tree)
             if isinstance(n, ast.ImportFrom) and n.module == "pytest"
             for a in n.names if a.name == "mark"}
    found: set[str] = set()
    for node in ast.walk(tree):
        if (isinstance(node, ast.Call) and isinstance(node.func, ast.Attribute)
                and node.func.attr == "add_marker" and node.args
                and isinstance(node.args[0], ast.Constant)
                and isinstance(node.args[0].value, str)):
            found.add(node.args[0].value)        # item.add_marker("slow")
            continue
        if not isinstance(node, ast.Attribute):
            continue
        via_pytest = (isinstance(node.value, ast.Attribute)
                      and node.value.attr == "mark"
                      and isinstance(node.value.value, ast.Name)
                      and node.value.value.id in aliases)
        via_mark = isinstance(node.value, ast.Name) and node.value.id in marks
        if via_pytest or via_mark:
            found.add(node.attr)
    return found


@functools.lru_cache(maxsize=1)
def _used_markers() -> frozenset[str]:
    """Every marker name the suite mentions, from the source of ``tests/``.

    Read once per session: this walks ~3 700 files, and four checks ask the
    same question. The tree does not change during a run.
    """
    used: set[str] = set()
    for path in sorted(TESTS.rglob("*.py")):
        if "__pycache__" in path.parts:
            continue
        try:
            used |= _markers_in(path)
        except SyntaxError as exc:                   # fail closed, not quiet
            raise AssertionError(
                f"{path} does not parse, so its markers are unknown: {exc}"
            ) from exc
    return frozenset(used)


@functools.lru_cache(maxsize=1)
def _registered_markers() -> frozenset[str]:
    """The markers ``tests/conftest.py`` registers, from its own calls.

    Read from the AST rather than by importing conftest: importing it would
    run the module's side effects, and a registration that only happens at
    configure time is exactly what a reader needs to see.
    """
    tree = ast.parse(CONFTEST.read_text(encoding="utf-8"))
    names: set[str] = set()
    for node in ast.walk(tree):
        if not (isinstance(node, ast.Call)
                and isinstance(node.func, ast.Attribute)
                and node.func.attr == "addinivalue_line"
                and len(node.args) >= 2):
            continue
        key, value = node.args[0], node.args[1]
        if not (isinstance(key, ast.Constant) and key.value == "markers"):
            continue
        if not (isinstance(value, ast.Constant) and isinstance(value.value, str)):
            raise AssertionError(
                f"a marker registration in tests/conftest.py:{node.lineno} is "
                "not a string literal, so this check cannot read it"
            )
        names.add(value.value.split(":", 1)[0].strip())
    return names


#: A table row naming a marker. The name is backticked and the header row's
#: first cell is not, which is what keeps `| marker | ... |` from being read
#: as a row for a marker literally called "marker".
_ROW = re.compile(r"^\|\s*`([a-z_][a-z0-9_]*)`\s*\|", re.M)


def _documented_markers() -> set[str]:
    """The markers the taxonomy's table lists, one row each."""
    text = TAXONOMY.read_text(encoding="utf-8")
    block = re.search(r"<!-- markers:start -->(.*?)<!-- markers:end -->",
                      text, re.S)
    assert block, (
        "tests/TAXONOMY.md has no markers:start / markers:end block, so there "
        "is nothing this check can read the table from"
    )
    return set(_ROW.findall(block.group(1)))


def test_the_taxonomy_exists_and_has_a_readable_table():
    """A missing or unreadable table is a failure, never an empty answer."""
    assert TAXONOMY.is_file(), (
        "tests/TAXONOMY.md is missing: nothing says what a marker means"
    )
    documented = _documented_markers()
    assert documented, "the taxonomy's marker table is empty"
    assert {"slow", "private_fixtures", "fake_agent_cli"} <= documented, (
        "the three markers tests/conftest.py registers are not all described: "
        f"{sorted(documented)}"
    )


def test_every_registered_marker_is_documented():
    """A marker the suite registers and the reader is not told about.

    ``slow`` moves a test out of the merge gate; a reader who does not know
    that will put a heavy test in the fast suite and wonder why CI takes
    twenty minutes.
    """
    missing = _registered_markers() - _documented_markers()
    assert not missing, (
        f"{sorted(missing)} is registered in tests/conftest.py but not in "
        "tests/TAXONOMY.md; say what it means and when to use it"
    )


def test_every_used_marker_is_documented():
    """``pytest.mark.<name>`` in ``tests/`` and no row in the taxonomy."""
    missing = _used_markers() - _documented_markers() - _NOT_DELFINS
    assert not missing, (
        f"{sorted(missing)} is used in tests/ but the taxonomy does not list "
        "it; a marker nobody documented is a marker nobody can use correctly"
    )


def test_no_documented_marker_is_unknown_to_the_suite():
    """The other direction: a row for a marker no test uses or registers.

    This is what keeps the table from describing a marker that was removed,
    which reads as current guidance and is not.
    """
    known = _used_markers() | _registered_markers()
    stale = _documented_markers() - known
    assert not stale, (
        f"{sorted(stale)} is listed in tests/TAXONOMY.md but no test uses it "
        "and tests/conftest.py does not register it; remove the row or the "
        "drift it describes"
    )


def test_every_delfin_marker_in_use_is_registered():
    """A marker used in tests/ that conftest does not register only warns
    (no --strict-markers here), so a typo or a removed registration ran green
    (review of #1104)."""
    unregistered = _used_markers() - _NOT_DELFINS - _registered_markers()
    assert not unregistered, (
        f"{sorted(unregistered)} is used in tests/ but tests/conftest.py does "
        "not register it")


def test_every_registered_marker_is_used():
    """A registration nothing applies describes a marker that is gone."""
    unused = _registered_markers() - _used_markers()
    assert not unused, (
        f"{sorted(unused)} is registered in tests/conftest.py but no test or "
        "hook applies it")


def test_a_marker_nobody_documented_is_reported(tmp_path, monkeypatch):
    """The check itself, on a tree that has drifted.

    ``_used_markers`` reads ``tests/`` from this module's tree; the taxonomy
    reader is pointed at a temp file with one row removed, which is exactly
    the state the rule exists to catch. Without this, a check that silently
    compared a set to itself would pass forever.
    """
    import test_the_marker_taxonomy_cannot_drift as g

    text = TAXONOMY.read_text(encoding="utf-8")
    stripped = text.replace("| `fake_agent_cli`", "| `something_else`")
    assert stripped != text, "the table no longer has a fake_agent_cli row"
    fake = tmp_path / "TAXONOMY.md"
    fake.write_text(stripped, encoding="utf-8")
    monkeypatch.setattr(g, "TAXONOMY", fake)

    missing = g._used_markers() - g._documented_markers() - g._NOT_DELFINS
    assert "fake_agent_cli" in missing, (
        "removing a row from the table did not make the marker undocumented, "
        f"so the comparison is not doing anything: {sorted(missing)}"
    )


def test_a_documented_marker_nobody_uses_is_reported(tmp_path, monkeypatch):
    """The reverse drift, driven the same way: an added row for a marker the
    suite has never heard of must show up as stale."""
    import test_the_marker_taxonomy_cannot_drift as g

    text = TAXONOMY.read_text(encoding="utf-8")
    fake = tmp_path / "TAXONOMY.md"
    fake.write_text(
        text.replace("<!-- markers:end -->",
                     "| `a_marker_that_never_was` | invented | never |\n"
                     "<!-- markers:end -->"),
        encoding="utf-8")
    monkeypatch.setattr(g, "TAXONOMY", fake)

    known = g._used_markers() | g._registered_markers() | g._NOT_DELFINS
    stale = g._documented_markers() - known
    assert "a_marker_that_never_was" in stale, (
        f"an invented row was not reported as stale: {sorted(stale)}"
    )
