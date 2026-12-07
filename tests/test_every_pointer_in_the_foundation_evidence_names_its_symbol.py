"""Every ``file:line`` pointer in the foundation evidence still points at code.

``docs/FOUNDATION_EVIDENCE.md`` cites the layer that runs with a line number
as well as a symbol (``_tool_denied_for_role`` at ``:10011``). The line is the
half that rots: the document's measurements were made against one commit, and
``main`` moved afterwards -- the scrub refactor shortened ``api_client.py`` by
191 lines and ``landcheck.py`` gained 18 -- so twelve of its pointers came to
land on unrelated code. A reader who follows one is sent to a docstring and
concludes the claim is unsupported.

A real run caught it independently: a probe following the F3 pointer found the
``def`` ten lines below the cited line and recorded that as a finding.

Each pointer is checked for the two ways it can rot:

* the symbol it names must exist on this tree at all, and
* the line it gives must land on code -- not a blank line, not a comment, not
  past the end of the file -- and for a symbol, not before its definition.

The document writes two shapes and both are read: a full pointer
(``delfin/x/y.py:symbol` (`:123`)``) and a short one (``(`:123`)``) that
inherits the file named earlier in the same paragraph, which is how a reader
takes it.

This is a consistency check between a document and the code it cites. It
proves nothing about whether the claims are true -- the tests the document
names prove those. It fails when an edit or rename moves a cited symbol
without the document following, which is the failure that happened.
"""

from __future__ import annotations

import re
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
DOC = ROOT / "docs" / "FOUNDATION_EVIDENCE.md"

FULL_PATH = re.compile(r"((?:delfin|tests)/[A-Za-z0-9_./-]+\.py)")
# `path.py:symbol`, optionally with a call's parentheses.
FULL_SYMBOL = re.compile(
    r"(?P<file>(?:delfin|tests)/[A-Za-z0-9_./-]+\.py)"
    r":(?P<sym>[A-Za-z_][A-Za-z0-9_]*)(?:\(\))?"
)
# A bare line reference: `:123` or `:123-456`.
RELATIVE = re.compile(r":(?P<line>\d+)(?:-\d+)?")


def _blocks() -> list[str]:
    """The document split on blank lines, which is how paragraphs and list
    items group. A short pointer inherits a file named earlier in its block."""
    return [b for b in DOC.read_text(encoding="utf-8").split("\n\n") if b.strip()]


def _attributed_pointers() -> list[tuple[str, int]]:
    """Every short pointer, with the file a reader would take it to mean."""
    out: list[tuple[str, int]] = []
    for block in _blocks():
        current: str | None = None
        # Walk the block in reading order: a full path sets the file, and a
        # short pointer takes the nearest one before it.
        for m in re.finditer(
            r"(?P<full>(?:delfin|tests)/[A-Za-z0-9_./-]+\.py)"
            r"|(?P<rel>:\d+(?:-\d+)?)",
            block,
        ):
            if m.group("full"):
                current = m.group("full")
            elif current:
                out.append((current, int(m.group("rel")[1:].split("-")[0])))
    return out


def _source(relpath: str) -> list[str] | None:
    path = ROOT / relpath
    if not path.is_file():
        return None
    return path.read_text(encoding="utf-8").splitlines()


def test_the_document_states_pointers_at_all() -> None:
    """A guard against an empty check.

    A pattern that stopped matching would make the assertions below vacuous,
    and an empty findings list is how a gate passes having read nothing. This
    test exists because the first draft of this file did exactly that.
    """
    pointers = _attributed_pointers()
    assert len(pointers) >= 15, (
        f"only {len(pointers)} pointer(s) parsed from {DOC.name}; the pattern "
        "stopped matching and the checks below would prove nothing"
    )


def test_every_pointer_lands_on_code_in_its_file() -> None:
    blank: list[str] = []
    unreadable: list[str] = []
    for relpath, line in _attributed_pointers():
        source = _source(relpath)
        if source is None:
            unreadable.append(relpath)
            continue
        if line > len(source):
            blank.append(f"{relpath}:{line} (file has {len(source)} lines)")
            continue
        text = source[line - 1].strip()
        if not text:
            blank.append(f"{relpath}:{line} is blank")
        elif text.startswith("#"):
            blank.append(f"{relpath}:{line} is a comment ({text[:50]!r})")
    assert not unreadable, f"cited files that do not exist: {sorted(set(unreadable))}"
    assert not blank, "pointers sending a reader to nothing: " + "; ".join(blank)


def test_every_cited_symbol_exists_in_the_file_it_names() -> None:
    text = DOC.read_text(encoding="utf-8")
    missing: list[str] = []
    checked = 0
    for m in FULL_SYMBOL.finditer(text):
        relpath, sym = m.group("file"), m.group("sym")
        source = _source(relpath)
        if source is None:
            missing.append(f"{relpath}:{sym} -- file does not exist")
            continue
        checked += 1
        pattern = re.compile(rf"^\s*(?:async\s+)?(?:def|class)\s+{re.escape(sym)}\b|^\s*{re.escape(sym)}\s*=")
        if not any(pattern.match(src) for src in source):
            missing.append(f"{relpath}:{sym} is not defined there")
    assert checked >= 5, (
        f"only {checked} cited symbol(s) found; the check measured almost nothing"
    )
    assert not missing, "cited symbols that are not on this tree: " + "; ".join(missing)


def test_a_symbols_line_is_not_before_its_definition() -> None:
    """``land.py:1101`` for ``land_check`` reads as plausible and is wrong:
    ``land_check`` is defined at 1112, so 1101 cannot be inside it."""
    early: list[str] = []
    compared = 0
    for block in _blocks():
        # Pair each `file.py:symbol` with the short pointer that follows it.
        for m in re.finditer(
            r"(?P<file>(?:delfin|tests)/[A-Za-z0-9_./-]+\.py)"
            r":(?P<sym>[A-Za-z_][A-Za-z0-9_]*)(?:\(\))?`\s*\(`:(?P<line>\d+)`",
            block,
        ):
            relpath, sym, line = m.group("file"), m.group("sym"), int(m.group("line"))
            source = _source(relpath)
            if source is None:
                continue
            def_line = None
            for i, src in enumerate(source, 1):
                if re.match(rf"\s*(?:async\s+)?def\s+{re.escape(sym)}\b", src):
                    def_line = i
                    break
            if def_line is None:
                continue  # a constant, or a call site: nothing to order against
            compared += 1
            if line < def_line:
                early.append(
                    f"{relpath}:{line} for {sym}, defined at {relpath}:{def_line}"
                )
    assert compared >= 3, (
        f"only {compared} symbol pointer(s) could be ordered against a "
        "definition; the check measured almost nothing"
    )
    assert not early, (
        "pointers landing before the symbol they name: " + "; ".join(early)
    )
