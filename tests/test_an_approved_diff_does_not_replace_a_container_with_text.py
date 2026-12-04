"""An approved diff must not turn a container into text.

The direct write path refuses a container (`write_text_file` raises
`BinaryWriteRefused`). The diff-approval path stages a change and applies
it later in `pending_changes.approve`, which writes with
`_atomic_write_workspace` — a second writer that never asks what the file
is. A PDF is the case that gets through: its bytes are valid UTF-8 with no
NUL, so the hash the approval compares still matches and nothing stops it.

The route under test is the `/approve` builtin, which is what a person
types; `pending_changes.approve` is called by it at
`repl_commands.py:1243`.
"""

from __future__ import annotations

import types
from pathlib import Path

import pytest

from delfin.agent import pending_changes as pc
from delfin.agent import repl_commands

# A minimal, uncompressed, pure-ASCII PDF: a real document whose bytes are
# valid UTF-8 and contain no NUL. Compressed or binary-heavy containers are
# stopped earlier by the approval's hash check, so this is the population
# in which the missing guard is observable.
A_PDF = b"""%PDF-1.4
1 0 obj<</Type/Catalog>>endobj
trailer<</Root 1 0 R>>
%%EOF
"""


@pytest.fixture
def home(monkeypatch, tmp_path):
    monkeypatch.setattr(Path, "home", lambda: tmp_path / "home")
    (tmp_path / "home").mkdir()
    return tmp_path / "home"


@pytest.fixture
def ws(tmp_path):
    d = tmp_path / "ws"
    d.mkdir()
    return d


def _ctx(ws: Path, session_id: str = "s1"):
    """The smallest object the `/approve` builtin reads."""
    engine = types.SimpleNamespace(session_id=session_id)
    return types.SimpleNamespace(engine=engine, workspace=ws)


def test_approving_a_staged_pdf_does_not_replace_it_with_text(home, ws):
    target = ws / "notes.pdf"
    target.write_bytes(A_PDF)

    # What diff-approval mode does: read the file as text, stage new text.
    from delfin.agent import text_files
    shape = text_files.read_text_file(target)
    rec = pc.stage("s1", tool="write_file", path=str(target),
                   old_text=shape.text, new_text="not a pdf any more\n")
    assert "error" not in rec, rec

    result = repl_commands._approve(_ctx(ws), rec["id"])

    after = target.read_bytes()
    assert after.startswith(b"%PDF-"), (
        "an approved diff replaced a PDF with text: "
        f"{after[:40]!r}")
    assert after == A_PDF, "the document changed although the write was refused"
    assert "applied" not in result.output.lower() or "not applied" in result.output.lower(), (
        f"the builtin reported the change as applied: {result.output!r}")


def test_approving_a_normal_text_edit_still_applies(home, ws):
    """The control: the refusal must not stop ordinary approved edits."""
    target = ws / "notes.txt"
    target.write_text("one line\n", encoding="utf-8")

    rec = pc.stage("s1", tool="edit_file", path=str(target),
                   old_text="one line\n", new_text="one line, edited\n")
    assert "error" not in rec, rec

    result = repl_commands._approve(_ctx(ws), rec["id"])

    assert target.read_text(encoding="utf-8") == "one line, edited\n"
    assert "applied" in result.output.lower(), result.output
