"""A subagent's newer turn does not hide its parent's open step from the resume note.

Input: delfin/agent/step_journal.py (start_step, render_resume_note).

Before: the note kept only the open steps of the journal's newest turn.
A subagent clones its parent's permissions (same task_session_id), so it
journals into the parent's session file, and its engine renews the turn
key at each of its own turns. While the parent's turn sat inside a call
(a ``git commit``), the child's turns took higher numbers; after a crash
the note named only the child's step, as "step 1", and the commit that
may have run was gone from it.

After: every start records the writing process; the note keeps the open
steps of the newest turn and of the process that wrote it, and names the
turn with the step number when the open steps span turns.
"""
from __future__ import annotations

import json

import pytest

from delfin.agent import session_store, step_journal


@pytest.fixture()
def sessions(tmp_path, monkeypatch):
    d = tmp_path / "sess"
    monkeypatch.setattr(session_store, "_SESSIONS_DIR", d)
    return d


def test_the_parent_open_commit_survives_a_child_turn(sessions):
    parent = step_journal.auto_start(
        "s1", tool="git_commit", arguments={"message": "land the fix"},
        turn_key="PARENT")
    child_a = step_journal.auto_start(
        "s1", tool="grep_file", arguments={"pattern": "x"}, turn_key="CHILD1")
    step_journal.auto_finish("s1", child_a, ok=True, result="")
    child_b = step_journal.auto_start(
        "s1", tool="grep_file", arguments={"pattern": "y"}, turn_key="CHILD2")
    assert parent["turn"] < child_b["turn"]          # the shape of the bug
    note = step_journal.render_resume_note("s1")
    assert note is not None
    assert "land the fix" in note
    assert "CHECK BEFORE REPEATING" in note
    assert f"step 1 of turn {parent['turn']} (git_commit" in note
    assert f"step 1 of turn {child_b['turn']} (grep_file" in note


def test_an_open_step_of_an_earlier_process_stays_out(sessions, monkeypatch):
    step_journal.auto_start("s1", tool="bash",
                            arguments={"command": "old submit"},
                            turn_key="A")
    monkeypatch.setitem(step_journal._PROC, "pid", None)   # restart
    step_journal.auto_start("s1", tool="bash",
                            arguments={"command": "new submit"},
                            turn_key="B")
    note = step_journal.render_resume_note("s1")
    assert note and "new submit" in note and "old submit" not in note
    assert "of turn" not in note                     # one turn: plain number


def test_a_journal_written_before_the_process_field_keeps_the_newest_turn(
        sessions):
    step_journal.start_step("s1", turn=1, step=1, tool="bash",
                            arguments={"command": "old"})
    step_journal.start_step("s1", turn=2, step=1, tool="bash",
                            arguments={"command": "new"})
    path = step_journal.journal_path("s1")
    rows = [json.loads(line) for line in path.read_text().splitlines()]
    for row in rows:
        row.pop("proc", None)
    path.write_text("".join(json.dumps(r) + "\n" for r in rows))
    note = step_journal.render_resume_note("s1")
    assert note and "'new'" in note and "'old'" not in note
