"""The package tree the README shows matches the package that exists.

README.md's "Package layout" block is prose a person maintains by hand, and
until this file existed nothing compared it with ``delfin/``: it listed 18 of
the 27 subpackages that hold Python, omitting ``chemdarwin`` (9 modules),
``lab`` (29), ``messenger`` (19), ``remote`` (10), ``cluster_bench`` (9),
``orca_knowledge`` (8), ``ml_train`` (6), ``watchpost`` (5) and others. A
reader looking for where the lab, the messenger or the remote runner lives
found no entry, and a new subpackage could be added without the README ever
noticing.

The rule, and why it is this rule rather than "every path in the README
exists": **every top-level subpackage of ``delfin/`` that contains Python
code appears in the tree, and the tree names nothing that is not there.**
The first half is what is false today and what a split must not worsen (a
split that adds ``delfin/<new>/`` teaches nobody where it is otherwise); the
second half fails on a tree line that survived a rename, which is the
opposite defect and needs the same file to be edited.

Why top level and not every nested directory: the block is a layout a
person reads to find where a thing lives, and it illustrates ``tools/`` as
"the step and pipeline system, 72 step adapters" rather than listing
``tools/adapters``, ``tools/templates`` and ``tools/_science_rules``. A
rule over every depth would not be a layout check but a directory listing
that churns on every added subdirectory, and the churn is how a pin gets
edited without being read. Depth 1 still fails for the defect that matters:
a new area of the package that nobody can find.

Directories without Python are not required and are not forbidden: an entry
must correspond to something in ``delfin/``, but ``submit_templates/`` -- a
tree line whose files are not Python -- is a legitimate entry, so the
"nothing declared that is not there" half accepts any real directory. That
is what keeps the test from being an assertion about how many lines the tree
has, which would have to be edited by whoever moves a file.

What would make it fail, stated so the assertion is known to be able to
fail: adding ``delfin/newthing/mod.py`` without a tree line fails the first
half; deleting ``delfin/co2/`` and keeping ``co2/`` in the tree fails the
second; renaming ``delfin/lab`` to ``delfin/laboratory`` in the README only
fails both at once.
"""
from __future__ import annotations

import re
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
README = ROOT / "README.md"
PACKAGE = ROOT / "delfin"

#: Directories that are not part of the layout a reader is being told about:
#: build/pycache leftovers and the assets that are not code. ``__pycache__``
#: is generated; the rest hold no Python and are not packages in the sense
#: the README's tree is describing.
_IGNORED_DIRS = {"__pycache__"}

#: The heading the tree lives under. The tree is the first fenced block after
#: it, which is how the README is laid out and is asserted below rather than
#: assumed.
_HEADING = "### Package layout"


def _tree_block() -> list[str]:
    """The lines of the README's package-layout fenced block."""
    lines = README.read_text(encoding="utf-8").splitlines()
    try:
        start = next(i for i, ln in enumerate(lines)
                     if ln.strip() == _HEADING)
    except StopIteration:  # pragma: no cover - the heading is pinned below
        raise AssertionError(
            f"README.md has no {_HEADING!r} heading; the tree it carries "
            "cannot be located, so this test cannot answer")
    fence = next((i for i in range(start, len(lines))
                  if lines[i].strip().startswith("```")), None)
    assert fence is not None, (
        f"no fenced block after {_HEADING!r}; expected the package tree")
    end = next((i for i in range(fence + 1, len(lines))
                if lines[i].strip() == "```"), None)
    assert end is not None, "the package-layout fence is never closed"
    return lines[fence + 1:end]


def _tree_entries(block: list[str]) -> set[str]:
    """Directory names the tree declares, from lines like ``  agent/``.

    The tree is indented, and ``workflows/`` carries its children one level
    deeper (``engine/``, ``scheduling/``, ``contrib/``) -- those are entries
    under ``workflows``, not under ``delfin``, so a full path is
    reconstructed from the indentation rather than flattening every name to
    a top-level directory (which would call ``engine/`` a missing
    ``delfin/engine``).
    """
    out: set[str] = set()
    stack: list[tuple[int, str]] = []
    for line in block:
        m = re.match(r"^(\s*)([A-Za-z_][A-Za-z0-9_]*)/", line)
        if not m:
            continue
        indent, name = len(m.group(1)), m.group(2)
        while stack and stack[-1][0] >= indent:
            stack.pop()
        components = [n for _, n in stack] + [name]
        # The tree's root line names the package itself (``delfin/``), so it
        # is the base every other entry is relative to -- not a component of
        # their path. Leaving it in turned every entry into ``delfin/agent``
        # and resolved it against ``delfin/delfin/agent``.
        if components == [PACKAGE.name]:
            stack.append((indent, name))
            continue
        stack.append((indent, name))
        out.add("/".join(components[1:]) if components[0] == PACKAGE.name
                else "/".join(components))
    return out


def _code_packages() -> set[str]:
    """Top-level subpackages of ``delfin/`` that hold a module of their own.

    Depth 1 on purpose: the block is a layout, not a directory listing (see
    the module docstring).

    A bare ``__init__.py`` does not count. It makes a directory an importable
    package, and it is written for asset and notebook directories exactly so
    that they can be installed -- ``notebooks/`` ships a ``.ipynb``,
    ``voila_assets/`` ships what the dashboard serves. Neither is an area of
    code a reader looks for in a layout, and requiring them would put a line
    in the tree for every packaging marker, which is how the tree comes to be
    edited without being read.
    """
    out = set()
    for child in PACKAGE.iterdir():
        if not child.is_dir() or child.name in _IGNORED_DIRS:
            continue
        modules = [p for p in child.rglob("*.py")
                   if p.name != "__init__.py"
                   and not _IGNORED_DIRS.intersection(
                       p.relative_to(PACKAGE).parts)]
        if modules:
            out.add(child.name)
    return out


def test_the_readme_tree_lists_every_subpackage_that_holds_code():
    declared = _tree_entries(_tree_block())
    missing = sorted(_code_packages() - declared)
    assert not missing, (
        "these delfin/ subpackages hold Python and have no line in the "
        "README package-layout tree: " + ", ".join(missing) +
        ". Add them to README.md's 'Package layout' block (or generate it).")


def test_the_readme_tree_names_nothing_that_does_not_exist():
    declared = _tree_entries(_tree_block())
    phantom = sorted(p for p in declared if not (PACKAGE / p).exists())
    assert not phantom, (
        "the README package-layout tree names directories that are not in "
        "delfin/: " + ", ".join(phantom) +
        ". A tree line left behind by a rename reads as a promise about a "
        "directory that is not there.")


def test_the_tree_is_the_block_the_other_tests_read():
    """The locator found the block, so the two tests above measured something.

    Without this, a README edit that removed the heading would make
    ``_tree_block`` raise, and a version that returned ``[]`` instead would
    make the first test pass with an empty tree and the second vacuous --
    the shape of an assertion that cannot fail.
    """
    block = _tree_block()
    assert block, "the package-layout block is empty"
    assert "delfin/" in block[0], (
        f"the first line of the block is {block[0]!r}, not the 'delfin/' "
        "root line; the fenced block after the heading is not the tree")
