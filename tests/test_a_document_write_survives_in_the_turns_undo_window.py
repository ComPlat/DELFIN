"""A document write and a tool write in one turn are both undone by the turn.

Finding F3 (x2-51): ``ToolContext.turn_seqs_for`` returned the per-session
list whenever it was non-empty and fell back to the flat list only when it
was empty. A tool write feeds BOTH lists (``note_change_seq``), while a
document write's capture path (``_capture_binary_change``, draft_email /
create_docx / ...) appends ONLY to the flat list. So a turn that wrote a
document and then a text file had its document seq dropped, and
``undo_changes(scope="turn")`` reverted the text file and left the document.

The test drives the real executor: ``draft_email`` (a document write), then
``write_file`` (a tool write), then ``undo_changes(scope="turn")``.

RED on origin/main: the .eml stays on disk after the turn undo.
GREEN after: both files are reverted.
CONTROL (passes on both): a turn with tool writes only still reverts both.
"""

from __future__ import annotations

import json

import pytest

from delfin.agent.api_client import KitToolPermissions, _DocToolExecutor


@pytest.fixture(autouse=True)
def _isolated_state(tmp_path, monkeypatch):
    home = tmp_path / "home"
    (home / ".delfin").mkdir(parents=True)
    monkeypatch.setenv("HOME", str(home))
    monkeypatch.setenv("DELFIN_STATE", str(home / ".delfin"))
    return home


def _perms(ws):
    p = KitToolPermissions(workspace=ws, mode="acceptEdits")
    p.task_session_id = "sess-turn"
    p.confirm_callback = lambda name, args, preview: True
    return p


def test_a_document_write_and_a_tool_write_are_both_undone_in_one_turn(tmp_path):
    ws = tmp_path / "ws"
    ws.mkdir()
    ex = _DocToolExecutor()
    perms = _perms(ws)

    out = json.loads(ex.execute(
        "draft_email",
        {"path": "anfrage.eml", "to": "a@example.org", "subject": "S",
         "body": "B"},
        perms))
    assert out.get("status") == "ok", out
    assert (ws / "anfrage.eml").exists()

    note = ws / "note.txt"
    note.write_text("user\n", encoding="utf-8")
    perms.read_tracker[str(note)] = note.stat().st_mtime
    ex.execute("write_file", {"path": "note.txt", "content": "agent\n"}, perms)
    assert note.read_text(encoding="utf-8") == "agent\n"

    undone = json.loads(ex.execute("undo_changes", {"scope": "turn"}, perms))
    assert not (ws / "anfrage.eml").exists(), (
        "the turn undo left the document write behind: "
        f"{undone}")
    assert note.read_text(encoding="utf-8") == "user\n", undone


def test_a_tool_writes_only_turn_still_undoes_its_files(tmp_path):
    """Control: the ordinary case, unchanged."""
    ws = tmp_path / "ws"
    ws.mkdir()
    ex = _DocToolExecutor()
    perms = _perms(ws)
    a, b = ws / "a.txt", ws / "b.txt"
    for f in (a, b):
        f.write_text("user\n", encoding="utf-8")
        perms.read_tracker[str(f)] = f.stat().st_mtime
    ex.execute("write_file", {"path": "a.txt", "content": "agent\n"}, perms)
    ex.execute("write_file", {"path": "b.txt", "content": "agent\n"}, perms)

    json.loads(ex.execute("undo_changes", {"scope": "turn"}, perms))
    assert a.read_text(encoding="utf-8") == "user\n"
    assert b.read_text(encoding="utf-8") == "user\n"


def test_a_turn_undo_never_takes_another_sessions_tool_write():
    # The merge shares only the writes no session owns (document
    # captures); a tool write of session B stays out of A's window.
    from types import SimpleNamespace

    from delfin.agent.tool_context import ToolContext
    ctx = ToolContext()
    ctx.note_change_seq({"seq": 1}, SimpleNamespace(task_session_id="A"))
    ctx.note_change_seq({"seq": 2}, SimpleNamespace(task_session_id="B"))
    ctx._turn_change_seqs.append(3)  # a document capture: flat list only
    assert ctx.turn_seqs_for("A") == [1, 3]
    assert ctx.turn_seqs_for("B") == [2, 3]
