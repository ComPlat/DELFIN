"""A `.py` write that does not parse is told where, in the same turn.

Field report 2026-12-07: long-file writes carried foreign tokens (Japanese
characters, random words) into Python modules and the package delivered
nothing. The write itself must not be refused -- the model fixes the file --
but the result has to say what is wrong and where.

What was measured on the base (2026-12-07, this host, `write_file` driven
through `_doc_executor`, ruff 0.16.3 on PATH):

    "File created: bad.py ... \n\nDiagnostics after this edit:\n
     3:1 invalid-syntax [error] unindent does not match ..."

and with no ruff on PATH:

    "File created: bad.py ... \n\nDiagnostics after this edit:
     diagnostics unavailable: ruff not found"

So the base DID report the syntax error when ruff was there, but never the
offending line, and reported nothing at all when ruff was not. Both halves
are the defect the report names: a line number in an 800-line file does not
locate a foreign token, and a syntax error is a property of the TEXT, which
`ast` answers in-process and cannot be unavailable.

Red on the base: the offending line is absent from the result, and with no
ruff on PATH the result says "ruff not found" instead of naming the error.
Green on the branch: the result names the line, the column and the line's
text, with or without ruff.

Controls, green on both sides: a valid `.py` write carries no syntax
finding, and a broken `.md`/`.txt` write carries none either (the check is
Python's).
"""
from __future__ import annotations

import os
from pathlib import Path

import pytest

from delfin.agent import diagnostics as diag
from delfin.agent.api_client import KitToolPermissions, _doc_executor

#: A broken module whose error line carries the marker the result must
#: quote back: a foreign token inside an otherwise valid line.
_BROKEN = ("def f():\n"
           "    total = 1\n"
           "    return total + 2 \u30c6\u30b9\u30c8\n")

#: The line the error points at, as the model has to see it.
_OFFENDING = "return total + 2 \u30c6\u30b9\u30c8"


@pytest.fixture
def workspace(tmp_path) -> Path:
    ws = tmp_path / "ws"
    ws.mkdir()
    diag.reset_unavailability_note()
    return ws


@pytest.fixture
def no_ruff(tmp_path, monkeypatch) -> Path:
    """A PATH with no ruff on it: the case where the base said nothing.

    Not a ``skipif`` on what the host has: the directory is built here, so
    the test states the same case on every machine.
    """
    empty = tmp_path / "no-tools"
    empty.mkdir()
    monkeypatch.setenv("PATH", str(empty))
    return empty


def _write(workspace, name: str, text: str) -> str:
    perms = KitToolPermissions(workspace=workspace, mode="default")
    return _doc_executor.execute(
        "write_file", {"path": str(workspace / name), "content": text}, perms)


def _diagnostics_block(out: str) -> str:
    """What the result says about diagnostics, without the diff above it.

    The write result carries a diff, and a diff of a short file quotes
    every added line -- so a test that searched the whole result found the
    offending line on the BASE too and proved nothing. The claim is about
    the diagnostics block, and that is what is searched.
    """
    marker = "Diagnostics after this edit:"
    return out[out.index(marker):] if marker in out else ""


def test_the_offending_line_and_column_are_in_the_write_result(workspace):
    """The s19 case: a foreign token on a line, being written.

    Red on the base: there the diagnostics block is
    ``3:22 invalid-syntax [error] Simple statements must be separated by
    newlines or semicolons`` -- the line the token is on is never quoted,
    so in a file of hundreds of lines the model has a number and no line.
    """
    out = _write(workspace, "mod.py", _BROKEN)
    assert out.startswith("File created:"), out
    block = _diagnostics_block(out)
    assert "invalid-syntax" in block, out
    # The line the error points at, quoted back to the model.
    assert _OFFENDING in block, out
    # ...and where on it: the diagnostics block carries line:column.
    assert "3:22 invalid-syntax" in block, out
    # The file IS written: a write is reported, never refused.
    assert (workspace / "mod.py").read_text() == _BROKEN


def test_without_ruff_the_error_is_still_named(workspace, no_ruff):
    """The half that fails closed: the parse needs no installed tool.

    Red on the base, where this result is exactly
    "diagnostics unavailable: ruff not found".
    """
    out = _write(workspace, "mod.py", _BROKEN)
    assert "ruff not found" not in out, out
    block = _diagnostics_block(out)
    assert "invalid-syntax" in block, out
    assert _OFFENDING in block, out


def test_a_valid_python_write_reports_no_syntax_finding(workspace, no_ruff):
    """Control, green on both sides: nothing is invented for a good file."""
    out = _write(workspace, "ok.py", "def f():\n    return 1\n")
    assert out.startswith("File created:"), out
    assert "invalid-syntax" not in out, out
    assert "SyntaxError" not in out, out


def test_a_broken_markdown_write_reports_no_syntax_finding(workspace, no_ruff):
    """Control: the check is Python's and stays off other languages.

    Red on a naive version of this change that parsed every suffix -- which
    is why the control is here and not assumed.
    """
    out = _write(workspace, "notes.md", "# title\n\nnot python at all {{{\n")
    assert out.startswith("File created:"), out
    assert "invalid-syntax" not in out, out


def test_an_edit_over_a_broken_line_reports_it_once(workspace, no_ruff):
    """One defect, one finding: ruff's row and the parse's row are the same.

    The branch inserts the parse finding in place of ruff's
    ``invalid-syntax`` row, so the result must carry exactly one row for
    one syntax error and not two spellings of it.

    Red on the base for this test's own reason: with no ruff on PATH the
    base reports no ``invalid-syntax`` at all (its note is "ruff not
    found"), so the count is 0 there -- nothing named the error.
    """
    target = workspace / "mod.py"
    target.write_text("def f():\n    return 1\n")
    perms = KitToolPermissions(workspace=workspace, mode="default")
    _doc_executor.execute("read_file", {"path": str(target)}, perms)
    out = _doc_executor.execute(
        "edit_file",
        {"path": str(target), "old_string": "    return 1",
         "new_string": "    return 1 2 3"}, perms)
    assert out.count("invalid-syntax") == 1, out
