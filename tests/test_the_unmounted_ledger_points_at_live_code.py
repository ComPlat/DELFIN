"""The unmounted-capability ledger must point at code that is there.

`tests/fixtures/unmounted_capabilities.txt` is the ledger that decides
whether a capability counts as unreachable, and its comment blocks are where
the reason for each row lives -- they are read as fact by the next person or
agent working the row. Two ways it can rot, both measured on 2026-11-25:

  * a comment names a file that was later DELETED. `shared_tmp.py` and its
    five test files went in a92ed6e36; the `map_to_host` and
    `bwrap_substitution` notes still describe `tests/test_shared_tmp_wiring.py`
    as a live strict-xfail contract waiting for wiring. A wave then plans
    work against a contract that does not exist.
  * a row's `file:line` anchor drifts as the file grows, so the pointer lands
    on an unrelated line (6 of 9 rows did: `role_tool_surface_report` said
    12107, the definition is at 12667). FIXED 2026-12-08: the anchor is the
    symbol's NAME in its file, resolved by AST, so a line number is no longer
    read -- and the rows no longer spell one. A `file:line` row is still
    accepted during the transition, by name only.

Input: the ledger file and the source tree -- no model, no cage, nothing
installed. Output: which rows do not resolve.

This file holds the ONE reader of the ledger's rows (:func:`_rows`). The
reachability ratchet loads this module by path and calls it, so the same file
cannot be parsed two ways by two suites. It stays stdlib-only on purpose: the
land stage copies this file verbatim into a planted mini repository whose
``delfin/`` package shadows the real one (measured: importing the product
there raises ImportError), so a product helper could not be imported here.

A path is checked only when it is written root-relative (`delfin/...`,
`tests/...`): a bare `build.py` or `engine.py` in prose is an example command,
not a pointer, and `/tmp/...` / `../x.txt` are shell operands inside a quoted
command. That keeps the check to the one claim it can actually make.
"""
from __future__ import annotations

import ast
import re
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
LEDGER = Path(__file__).resolve().parent / "fixtures" / "unmounted_capabilities.txt"

#: A root-relative path to a tracked source file, as the notes cite one.
_PATH_RE = re.compile(
    r"\b((?:delfin|tests|docs|scripts|tools)/[A-Za-z0-9_./-]*\.(?:py|md|txt))\b")


def _commented_paths() -> list[str]:
    out: list[str] = []
    for line in LEDGER.read_text().splitlines():
        if not line.lstrip().startswith("#"):
            continue
        out += _PATH_RE.findall(line)
    return out


#: A row's third column no longer carries a LINE. The anchor is the symbol's
#: name in its file: a line number is a fact about the file's length, not
#: about the code, so every insertion above a definition broke the row and a
#: person had to repair it by hand (five PRs on 2026-12-08 needed exactly
#: that). The spelling is ``<tier>\t<name>\t<path>``.
#:
#: The old ``<path>:<line>`` spelling is still ACCEPTED during the transition,
#: because branches opened before the change carry it. It is accepted and the
#: line is IGNORED -- an old row is checked by name only, exactly like a new
#: one, so a stale line can neither pass nor fail a row.
_OLD_ANCHOR = re.compile(r"^(?P<path>.+?):(?P<line>\d+)$")


def _rows(path: Path | None = None) -> list[tuple[str, str, str]]:
    """``(tier, name, path)`` for every data row of *path*.

    The ONE reader of this fixture's rows in the repository: the reachability
    ratchet loads this module by path and calls it, so the two cannot parse
    the same file two ways. ``path`` defaults to the checked-in ledger and
    exists so a caller can read a fixture tree's copy with the same code.

    A row with fewer than three tab-separated columns is refused rather than
    skipped: a malformed row must not silently drop a name out of the ledger
    (which would turn it into a "new orphan") or out of the ratchet.
    """
    rows = []
    for lineno, line in enumerate((path or LEDGER).read_text().splitlines(), 1):
        line = line.strip()
        if not line or line.startswith("#"):
            continue
        parts = line.split("\t")
        if len(parts) != 3:
            raise ValueError(
                f"{(path or LEDGER).name} row {lineno} has {len(parts)} "
                f"tab-separated column(s), not 3 (tier, name, path): "
                f"{line!r}")
        tier, name, where = parts
        anchor = _OLD_ANCHOR.match(where.strip())
        rows.append((tier.strip(), name.strip(),
                     anchor.group("path") if anchor else where.strip()))
    return rows


def _definition_lines(path: Path, name: str) -> set[int]:
    """Lines where ``name`` is bound at module level or as a class method."""
    tree = ast.parse(path.read_text())
    found: set[int] = set()
    for node in tree.body:
        if isinstance(node, (ast.FunctionDef, ast.AsyncFunctionDef,
                             ast.ClassDef)):
            if node.name == name:
                found.add(node.lineno)
            if isinstance(node, ast.ClassDef):
                for sub in node.body:
                    if getattr(sub, "name", None) == name and isinstance(
                            sub, (ast.FunctionDef, ast.AsyncFunctionDef)):
                        found.add(sub.lineno)
        elif isinstance(node, ast.Assign):
            if any(isinstance(t, ast.Name) and t.id == name
                   for t in node.targets):
                found.add(node.lineno)
        elif isinstance(node, ast.AnnAssign):
            if getattr(node.target, "id", None) == name:
                found.add(node.lineno)
    return found


def test_the_ledger_exists_and_holds_rows():
    """Control on both sides of the fix: the file is there and readable, so
    the two tests below assert something."""
    assert LEDGER.is_file(), LEDGER
    assert _rows(), "the ledger holds no data rows"


def test_a_note_cites_a_file_that_still_exists():
    """A reason that points at a deleted file cannot be checked, and reads
    as a live obligation. Failing input: a comment naming a test file that a
    later commit deleted."""
    dead = sorted({p for p in _commented_paths() if not (ROOT / p).exists()})
    assert not dead, (
        f"{len(dead)} cited path(s) no longer exist: "
        + ", ".join(dead)
        + " -- say what happened to them instead of leaving the pointer.")


@pytest.mark.parametrize("tier,name,path", _rows(), ids=[r[1] for r in _rows()])
def test_a_row_anchor_lands_on_its_definition(tier, name, path):
    """The row names a symbol in a file, so the symbol must BE defined there.

    Failing input, one per way the row can rot: the definition is renamed, it
    is deleted, or it moves to another file. The row is checked by NAME only
    -- a line number, whether the row spells one or not, is not consulted,
    because a line is a fact about the file's length and not about the code.
    """
    target = ROOT / path
    assert target.is_file(), (
        f"{path} does not exist, so {name} cannot be anchored there")
    got = _definition_lines(target, name)
    assert got, (
        f"{name} is not defined in {path} -- renamed, deleted, or moved to "
        f"another file. Re-anchor the row on the name's new home.")


def _raw_anchors(path: Path | None = None) -> list[tuple[str, str]]:
    """``(name, raw third column)`` for every data row, before normalising.

    Exposed for a caller that has to say whether a row SPELLED a line, which
    the normalised view cannot answer -- the new suite uses it on the real
    ledger. There is deliberately no test here that requires the checked-in
    ledger to be line-free: this file is copied verbatim into planted trees
    that carry the old spelling on purpose (branches opened before the change
    still write it, requirement 2), so such a test would fail there instead of
    measuring them. The migration is asserted by the suite that reads only
    this checkout: ``tests/test_the_ledger_anchors_a_row_by_the_symbols_name.py``.
    """
    out = []
    for line in (path or LEDGER).read_text().splitlines():
        line = line.strip()
        if not line or line.startswith("#"):
            continue
        parts = line.split("\t")
        if len(parts) == 3:
            out.append((parts[1].strip(), parts[2].strip()))
    return out
