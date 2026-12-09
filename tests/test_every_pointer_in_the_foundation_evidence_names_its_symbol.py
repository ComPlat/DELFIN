"""Every code pointer in the foundation evidence names a symbol, not a line.

``test-evidence/the-foundation-claims.md`` records what four foundation claims
rest on and points at the code for each. It first wrote those pointers as
``file:line``, and
the lines rotted: the document's measurements were made against one commit and
``main`` moved afterwards — the scrub refactor shortened ``api_client.py`` by 191
lines and ``landcheck.py`` gained 18 — so twelve of its pointers came to land on
unrelated code. A reader who follows one is sent to a docstring and rightly
concludes the claim is unsupported.

A real run caught it independently: a probe following the F3 pointer found the
``def`` ten lines below the cited line and recorded that as a finding. The land
stage's line-drift check caught the other half: a test that reads line numbers
fails the moment an unrelated pull request inserts one at the top of the file,
which makes it a test of the file's formatting rather than of the document.

So the document gives no line numbers at all, and this file enforces that. The
property it pins is the one that does not rot:

* no pointer gives a line number (the shape that rots, and that no longer
  appears), and
* every ``file.py:symbol`` pointer names a symbol that is defined in that file.

This is a consistency check between a document and the code it cites. It proves
nothing about whether the claims are true — the tests the document names prove
those. It fails when a rename or a move drops a cited symbol without the
document following, which is the drift that happened.
"""

from __future__ import annotations

import re
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
DOC = ROOT / "test-evidence" / "the-foundation-claims.md"

#: ``path.py:symbol`` — the pointer shape the document is required to use.
SYMBOL_POINTER = re.compile(
    r"`(?P<file>(?:delfin|tests)/[A-Za-z0-9_./-]+\.py)"
    r":(?P<sym>[A-Za-z_][A-Za-z0-9_]*)(?:\(\))?`"
)
#: ``(`:123`)`` — the semi-relative line pointer the document used to carry.
LINE_POINTER = re.compile(r":(?P<line>\d+)(?:-\d+)?")
#: ``line 405`` / ``lines 12-18`` — the same rot written as prose.
#:
#: The ``:123`` shape was removed with the pointers, and this file's pattern
#: cannot see the prose spelling. A branch then re-added ``posture_report()``
#: to the document as "``posture_report()`` (line 405)" and every test here
#: stayed green: the citation named a symbol (fine) and gave its line as words.
#: The line was right the day it was written and was the exact thing the
#: document's own header forbids, because the next unrelated change moves it.
PROSE_LINE_POINTER = re.compile(r"\blines?\s+(?P<line>\d+)(?:\s*-\s*\d+)?", re.I)

#: A fenced block, with or without a language tag, up to its closing fence.
_UNFENCED = re.compile(r"^```.*?^```[^\n]*$", re.DOTALL | re.MULTILINE)


def _document() -> str:
    """The document, with fenced blocks removed.

    A citation is prose. Code and probe output inside a ``` fence is not a
    citation, and reading it as one mistakes a Python format spec for a line
    number: ``f"{tag:34}"`` and ``detail[:60]`` matched as pointers ``:34`` and
    ``:60``, and a document that inlines its probes -- which this one must, its
    probes live in a gitignored directory -- could not pass at all. The fence
    is also the one place a ``file.py:symbol`` string is *output*, not a claim
    about where a symbol lives, so excluding it from both checks is right for
    both.

    Applied to the whole document, not to one test: the two checks ask about
    the same text, and a filter in one of them would leave the other reading
    code as prose.
    """
    text = DOC.read_text(encoding="utf-8")
    return _UNFENCED.sub("", text)


def _source(relpath: str) -> list[str] | None:
    path = ROOT / relpath
    if not path.is_file():
        return None
    return path.read_text(encoding="utf-8").splitlines()


def _is_defined(sym: str, source: list[str]) -> bool:
    """A ``def``/``class``, a module-level assignment, or a ``self.x`` field."""
    pattern = re.compile(
        rf"^\s*(?:async\s+)?(?:def|class)\s+{re.escape(sym)}\b"
        rf"|^\s*{re.escape(sym)}\s*(?::[^=]+)?="
        rf"|^\s*self\.{re.escape(sym)}\s*(?::[^=]+)?="
    )
    return any(pattern.match(src) for src in source)


def test_the_document_states_symbol_pointers_at_all() -> None:
    """A guard against an empty check.

    A pattern that stopped matching would make the assertions below vacuous, and
    an empty findings list is how a gate passes having read nothing. This test
    exists because the first draft of this file read the document with a pattern
    that matched nothing and pytest reported the whole file as SKIPPED — green,
    having measured nothing.
    """
    pointers = SYMBOL_POINTER.findall(_document())
    assert len(pointers) >= 8, (
        f"only {len(pointers)} `file.py:symbol` pointer(s) parsed from "
        f"{DOC.name}; the pattern stopped matching and the checks below would "
        "prove nothing"
    )


def test_no_pointer_gives_a_line_number() -> None:
    """The shape that rots, and the one this bundle removed.

    A ``:123`` pointer is what sent a real-run probe ten lines short of
    ``_tool_denied_for_role``, and a test that verifies one fails when an
    unrelated change inserts a line anywhere above it.
    """
    found = LINE_POINTER.findall(_document())
    assert not found, (
        "the document gives line numbers again, which rot on the next unrelated "
        f"change and which this document's own header says it does not carry: "
        f"{sorted(set(found))[:10]}"
    )


def test_no_prose_line_number_creeps_back_in() -> None:
    """``line 405`` is the same rot as ``:405``, and only the prose shape returned.

    Measured, not supposed: this branch's own document said
    "``posture_report()`` (line 405 — added after the branch real run's
    ``gap-pins`` probe found it missing from this list)". 405 was correct on
    the commit that wrote it, the pointer checks above all passed — the
    citation names a symbol, which is what they require — and the only thing
    wrong with it was the number, which is what the header forbids. The
    allowed shape is ``delfin/agent/security_posture.py:posture_report``.

    Fenced blocks are excluded by :func:`_document`, so the probe output that
    quotes ORCA-style ``(line 2: chain)`` text is not a citation and is not
    counted here.
    """
    found = [m.group(0) for m in PROSE_LINE_POINTER.finditer(_document())]
    assert not found, (
        "the document gives line numbers as words, which rot exactly as the "
        f"`file:line` shape did: {found[:10]}. Cite the symbol "
        "(`path.py:symbol`), never where it currently sits."
    )


def test_every_cited_symbol_exists_in_the_file_it_names() -> None:
    text = _document()
    missing: list[str] = []
    unreadable: list[str] = []
    checked = 0
    for m in SYMBOL_POINTER.finditer(text):
        relpath, sym = m.group("file"), m.group("sym")
        source = _source(relpath)
        if source is None:
            unreadable.append(f"{relpath}:{sym} -- file does not exist")
            continue
        checked += 1
        if not _is_defined(sym, source):
            missing.append(f"{relpath}:{sym} is not defined there")
    assert not unreadable and not missing, (
        "cited symbols that are not on this tree: "
        + "; ".join(unreadable + missing)
    )
    assert checked >= 8, (
        f"only {checked} cited symbol(s) checked; the check measured almost nothing"
    )
