"""A text write never replaces a binary file, and undo restores exact bytes.

Two defects, both measured through the real tool dispatch
(``_DocToolExecutor.execute``, which is what ``_dispatch`` sends
``write_file`` to), both on an ordinary user file rather than a fixture:

1. The model was asked to split an `.xlsx` into one sheet per
   collaborator. It wrote ``{"path": "namen.xlsx", "content":
   "placeholder"}``. The tool answered "File overwritten" and the
   workbook was gone — the tool that exists to protect the user's data
   was the one that destroyed it. Nothing refused: after the write the
   file was 11 bytes of text and every later read was "correct".

2. It then called ``undo_changes(scope="last")``. The file came back at
   exactly its original SIZE and was corrupt — ``zipfile`` said "Bad
   magic number for central directory" and openpyxl refused it. The
   journal had re-encoded the pre-image in the convention of the file as
   it looked AFTER the write, so the bytes stored were not the bytes the
   user had. The same mechanism corrupted a plain cp1252 text file
   without any container involved: the write fell back to UTF-8, and the
   undo restored the old text in the NEW encoding, doubling every
   non-ASCII byte while reporting success.

Both are asserted through the executor, with a control case that must
keep working on the unfixed tree.
"""

from __future__ import annotations

import hashlib
import json
from pathlib import Path

import openpyxl
import pytest

from delfin.agent.api_client import KitToolPermissions, _DocToolExecutor


def _sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def _perms(ws: Path, sid: str) -> KitToolPermissions:
    p = KitToolPermissions(workspace=ws, mode="default")
    p.task_session_id = sid
    return p


def _workbook(path: Path, rows: int = 40) -> bytes:
    """A real .xlsx, as a person's spreadsheet program would leave it."""
    wb = openpyxl.Workbook()
    ws = wb.active
    ws.title = "Namen"
    ws.append(["Name", "Betrag"])
    for i in range(rows):
        ws.append([f"Person {i:03d}", i * 3])
    wb.save(path)
    return path.read_bytes()


@pytest.fixture
def ws(tmp_path) -> Path:
    d = tmp_path / "ws"
    d.mkdir()
    return d


# ---------------------------------------------------------------------------
# 1. write_file refuses to put text over a container
# ---------------------------------------------------------------------------

def test_write_file_refuses_to_replace_a_workbook_with_text(ws):
    book = ws / "namen.xlsx"
    original = _workbook(book)
    before = _sha(book)

    ex = _DocToolExecutor()
    perms = _perms(ws, "s-binary")
    # A session reads the sheet first — that is the only way it learns the
    # names — so the read-before-write guard is satisfied and the write
    # reaches the content check instead of being stopped by bookkeeping.
    ex.execute("read_document", {"path": "namen.xlsx"}, perms)

    out = json.loads(ex.execute(
        "write_file", {"path": "namen.xlsx", "content": "placeholder"}, perms))

    assert "error" in out, out
    assert "zip container" in out["error"], out["error"]
    # The message has to name a route that works, or the model retries.
    assert "openpyxl" in out["error"], out["error"]
    assert _sha(book) == before, "the workbook's bytes changed"
    assert book.read_bytes() == original
    # And it is still a workbook, not merely the same length.
    assert openpyxl.load_workbook(book).active.max_row == 41


def test_edit_file_refuses_too_so_the_guard_cannot_be_stepped_around(ws):
    """write_file is not the only text writer undo covers.

    A model that found write_file refused could reach the same bytes
    through edit_file. The refusal lives where all the text writers meet,
    so it holds for this one as well — and the workbook is untouched.
    """
    book = ws / "namen.xlsx"
    original = _workbook(book)
    before = _sha(book)

    ex = _DocToolExecutor()
    perms = _perms(ws, "s-binary-edit")
    ex.execute("read_document", {"path": "namen.xlsx"}, perms)
    out = json.loads(ex.execute("edit_file", {
        "path": "namen.xlsx",
        "old_string": "xl/_rels/workbook.xml.rels",
        "new_string": "xl/_rels/WORKBOOK.xml.rels",
        "replace_all": True,
    }, perms))

    assert "error" in out, out
    assert "zip container" in out["error"], out["error"]
    assert _sha(book) == before
    assert book.read_bytes() == original


# ---------------------------------------------------------------------------
# The control: text writes are untouched, and a NEW file is still created
# ---------------------------------------------------------------------------

def test_a_text_file_is_still_written_normally(ws):
    note = ws / "notiz.txt"
    note.write_bytes(b"eins\nzwei\n")

    ex = _DocToolExecutor()
    perms = _perms(ws, "s-text")
    ex.execute("read_file", {"path": "notiz.txt"}, perms)
    out = ex.execute("write_file",
                     {"path": "notiz.txt", "content": "eins\nZWEI\n"}, perms)

    assert out.startswith("File overwritten"), out
    assert note.read_bytes() == b"eins\nZWEI\n"


def test_a_new_file_with_a_binary_suffix_is_still_created(ws):
    """The guard is about REPLACING content, not about the file name.

    Nothing is lost by writing new text, and refusing here would break
    every legitimate "write me a csv" request.
    """
    out_path = ws / "export.csv"

    ex = _DocToolExecutor()
    perms = _perms(ws, "s-new")
    out = ex.execute("write_file",
                     {"path": "export.csv", "content": "Name,Betrag\n"}, perms)

    assert out.startswith("File created"), out
    assert out_path.read_bytes() == b"Name,Betrag\n"


# ---------------------------------------------------------------------------
# 2. undo restores the exact bytes
# ---------------------------------------------------------------------------

def test_undo_restores_a_text_file_the_write_re_encoded(tmp_path):
    """The encoding the write chose is not the one the file had.

    A cp1252 file whose new text needs a character cp1252 cannot hold is
    rewritten as UTF-8 — correctly, and the note says so. The pre-image
    must still come back as cp1252: it is what the file WAS, and the undo
    of a write must not silently re-encode bytes the model never touched.
    """
    ws = tmp_path / "ws"
    ws.mkdir()
    f = ws / "messung.txt"
    f.write_bytes("Temperatur: 20 °C, Café\n".encode("cp1252"))
    original = f.read_bytes()

    ex = _DocToolExecutor()
    perms = _perms(ws, "s-reenc")
    ex.execute("read_file", {"path": "messung.txt"}, perms)
    write = ex.execute("write_file",
                       {"path": "messung.txt", "content": "Temperatur: 20 Ω\n"},
                       perms)
    assert "UTF-8" in write, write          # the write did change the encoding
    assert f.read_bytes() != original

    undo = json.loads(ex.execute("undo_changes", {"scope": "last"}, perms))

    assert undo["conflicts"] == [], undo["conflicts"]
    assert undo["reverted"] == [str(f)], undo
    assert f.read_bytes() == original, (
        "the undo restored the text in the NEW encoding: "
        f"{f.read_bytes()!r} instead of {original!r}")


@pytest.mark.parametrize("tool,arguments", [
    ("edit_file", {"old_string": "20 °C", "new_string": "20 Ω"}),
    ("multi_edit", {"edits": [{"old_string": "20 °C",
                               "new_string": "20 Ω"}]}),
])
def test_the_other_writers_that_undo_covers_are_exact_too(tmp_path, tool,
                                                          arguments):
    """write_file is not the only writer the undo journal records.

    A model that cannot write over a file can still EDIT it, and the
    restore has to be just as exact there — the pre-image travels the
    same way regardless of which tool asked for the write.
    """
    ws = tmp_path / "ws"
    ws.mkdir()
    f = ws / "messung.txt"
    f.write_bytes("Temperatur: 20 °C\n".encode("cp1252"))
    original = f.read_bytes()

    ex = _DocToolExecutor()
    perms = _perms(ws, f"s-{tool}")
    ex.execute("read_file", {"path": "messung.txt"}, perms)
    ex.execute(tool, {"path": "messung.txt", **arguments}, perms)
    assert f.read_bytes() != original, f"{tool} changed nothing to undo"

    undo = json.loads(ex.execute("undo_changes", {"scope": "last"}, perms))

    assert undo["conflicts"] == [], undo["conflicts"]
    assert f.read_bytes() == original, (
        f"{tool}: the undo wrote {f.read_bytes()!r} instead of {original!r}")


def test_the_two_defects_together_lose_nothing(ws):
    """The sequence from the report, end to end, on a real workbook.

    write_file is now refused, so the destructive write cannot happen at
    all; the undo of a change that DID land on a text file still returns
    the exact bytes. This is the assertion the run needed: after both
    calls the workbook is bit-identical and still opens.
    """
    book = ws / "namen.xlsx"
    original = _workbook(book)
    note = ws / "notizen.txt"
    note.write_bytes("Zeile eins\nZeile zwei\n".encode("utf-8"))
    note_original = note.read_bytes()

    ex = _DocToolExecutor()
    perms = _perms(ws, "s-both")
    ex.execute("read_document", {"path": "namen.xlsx"}, perms)
    ex.execute("read_file", {"path": "notizen.txt"}, perms)

    refused = json.loads(ex.execute(
        "write_file", {"path": "namen.xlsx", "content": "placeholder"}, perms))
    assert "error" in refused, refused

    ex.execute("write_file",
               {"path": "notizen.txt", "content": "Zeile eins\nZEILE ZWEI\n"},
               perms)
    json.loads(ex.execute("undo_changes", {"scope": "last"}, perms))

    assert _sha(book) == hashlib.sha256(original).hexdigest()
    assert openpyxl.load_workbook(book).active.max_row == 41
    assert note.read_bytes() == note_original
