"""A session branches at a checkpoint: a new session, the cut conversation,
and a copy of the workspace restored to that point.

WHAT IS DRIVEN. The product's door, ``delfin.agent.cli.main``: three real
turns of ONE session with the real tools and the real journals (the harness
from ``test_a_session_rewinds_to_a_step_with_its_files``), then
``delfin-agent sessions branch SID --at T2.end``.

WHAT IS ASSERTED, and why each assertion could fail:

* a NEW session id exists, forked from the source, with the conversation
  ending at the checkpoint's own rows (``engine_messages`` and
  ``chat_messages`` compared with the source's saved state at T2);
* the workspace copy contains exactly the bytes the T2 state had -- the
  turn-3 edit of a.txt is undone in the copy, while the original still holds
  the turn-3 bytes;
* the original session's workspace, session record, step journal and change
  journal are byte-identical before and after the branch (hashes, not
  mtimes);
* a workspace over the 200 MiB cap (a sparse 201 MiB file) is refused with
  its measured size, and nothing is copied and no session is created;
* a control (``sessions checkpoints --json``) passes on the base and the
  branch, so the red on the base comes from the missing verb.
"""

from __future__ import annotations

import hashlib
import json
import os
import stat
from pathlib import Path

import pytest

from tests import _core_parity_support as H
from tests.test_a_session_rewinds_to_a_step_with_its_files import Session


def _call(name: str, args: dict) -> "H.Call":
    return H.Call(0, "c1", name, args)


def _snapshot_files(root: Path) -> dict[str, bytes]:
    """Every regular file and symlink under ``root``, by relative path."""
    out: dict[str, bytes] = {}
    for p in sorted(root.rglob("*")):
        rel = p.relative_to(root).as_posix()
        if p.is_symlink():
            out[rel] = os.readlink(p).encode("utf-8")
        elif p.is_file():
            out[rel] = p.read_bytes()
    return out


def _snapshot_tree_bytes(paths) -> dict[str, str]:
    """sha256 of every file in the listed files and directories."""
    out: dict[str, str] = {}
    for p in paths:
        p = Path(p)
        if p.is_file():
            out[str(p)] = hashlib.sha256(p.read_bytes()).hexdigest()
        elif p.is_dir():
            for q in sorted(p.rglob("*")):
                if q.is_file():
                    out[str(q)] = hashlib.sha256(q.read_bytes()).hexdigest()
    return out


def _session_file(session_id: str) -> Path:
    from delfin.agent import session_store as ss
    return Path(ss._SESSIONS_DIR) / f"{session_id}.json"


def _session_journal_paths(session_id: str) -> list[Path]:
    from delfin.agent import change_journal as cj
    from delfin.agent import step_journal as sj
    paths = list(sj.journal_files(session_id))
    paths.append(cj._session_dir(session_id))
    return paths


def _apparent_bytes(root: Path) -> int:
    total = 0
    for dirpath, dirnames, filenames in os.walk(root, followlinks=False):
        for name in dirnames + filenames:
            p = os.path.join(dirpath, name)
            try:
                st = os.lstat(p)
            except OSError:
                continue
            if stat.S_ISREG(st.st_mode) or stat.S_ISLNK(st.st_mode):
                total += st.st_size
    return total


def _three_turns_recording_t2(s):
    """Turn 1 writes a.txt; turn 2 writes then edits b.txt; turn 3 edits
    a.txt.  Returns the files, engine rows and chat rows at the end of turn 2,
    before turn 3 changes a.txt again.
    """
    rc = s.turn([
        H.tool_round([_call("write_file", {"path": "a.txt", "content": "a1\n"})]),
        H.answer("wrote a"),
    ], "write a")
    assert rc == 0, f"turn 1: rc={rc} err={s.stderr!r}"

    rc = s.turn([
        H.tool_round([_call("write_file", {"path": "b.txt", "content": "b1\n"})]),
        H.tool_round([_call("read_file", {"path": "b.txt"})]),
        H.tool_round([_call("edit_file", {"path": "b.txt",
                                          "old_string": "b1", "new_string": "b2"})]),
        H.answer("wrote and edited b"),
    ], "write and edit b")
    assert rc == 0, f"turn 2: rc={rc} err={s.stderr!r}"

    t2_files = _snapshot_files(s.workspace)
    saved = s.saved()
    t2_engine = [dict(m) for m in (saved.get("engine_messages") or [])]
    t2_chat = [dict(m) for m in (saved.get("chat_messages") or [])]

    rc = s.turn([
        H.tool_round([_call("read_file", {"path": "a.txt"})]),
        H.tool_round([_call("edit_file", {"path": "a.txt",
                                          "old_string": "a1", "new_string": "a2"})]),
        H.answer("edited a"),
    ], "edit a")
    assert rc == 0, f"turn 3: rc={rc} err={s.stderr!r}"
    return t2_files, t2_engine, t2_chat


@pytest.fixture
def session(monkeypatch, tmp_path):
    return Session(monkeypatch, tmp_path)


def test_branch_starts_a_new_session_at_the_checkpoint_and_copies_the_workspace(session):
    """``sessions branch SID --at T2.end``: new id, cut conversation, copy
    restored to T2, original untouched."""
    t2_files, t2_engine, t2_chat = _three_turns_recording_t2(session)
    assert t2_files == {"a.txt": b"a1\n", "b.txt": b"b2\n"}, t2_files
    sid = session.saved()["session_id"]
    original_files_before = _snapshot_files(session.workspace)
    assert original_files_before["a.txt"] == b"a2\n", (
        "the fixture did not leave the turn-3 state in the original")
    original_journals_before = _snapshot_tree_bytes(
        [_session_file(sid), *_session_journal_paths(sid)])
    original_engine_before = [dict(m) for m in session.engine()]

    rc, out, err = session.cli(["sessions", "branch", sid, "--at", "T2.end"])
    assert rc == 0, f"stdout={out!r} stderr={err!r}"

    branch_dirs = list(session.workspace.parent.glob("ws.branch-*"))
    assert len(branch_dirs) == 1, f"branch workspaces: {branch_dirs}"
    new_ws = branch_dirs[0]
    assert str(new_ws) in out, f"the output does not name the workspace: {out!r}"

    from delfin.agent import session_store as ss
    rows = ss.list_sessions(limit=50)
    forked = []
    for row in rows:
        rid = row.get("session_id")
        if rid and rid != sid:
            data = ss.load_session(rid) or {}
            if data.get("forked_from") == sid:
                forked.append((rid, data))
    assert len(forked) == 1, f"forked sessions: {[(r, d.get('forked_from')) for r, d in forked]}"
    new_id, new_data = forked[0]
    assert new_id in out, f"the output does not name the new session: {out!r}"
    assert Path(new_data.get("workspace") or "") == new_ws

    assert new_data.get("engine_messages") == t2_engine, (
        "the branched conversation does not end at the checkpoint's rows")
    assert new_data.get("chat_messages") == t2_chat, (
        "the branched chat does not end at the checkpoint's rows")
    assert not (new_data.get("rewind_dropped_engine") or []), (
        "the branch kept the rows after the checkpoint as dropped history")
    assert _snapshot_files(new_ws) == t2_files, (
        "the copied workspace is not the T2 state")

    # The original is untouched: workspace bytes and every journal file.
    assert _snapshot_files(session.workspace) == original_files_before
    assert _snapshot_tree_bytes(
        [_session_file(sid), *_session_journal_paths(sid)]
    ) == original_journals_before
    original_after = ss.load_session(sid) or {}
    assert list(original_after.get("engine_messages") or []) == original_engine_before


def test_branch_refuses_over_the_cap_with_the_measured_size_and_copies_nothing(session):
    """A 201 MiB sparse file in the workspace refuses the branch with the
    measured size; no copy and no new session is left behind."""
    from tests.test_a_session_rewinds_to_a_step_with_its_files import _two_turns
    _two_turns(session, None)
    sid = session.saved()["session_id"]
    big_bytes = 201 * 1024 * 1024
    sparse = session.workspace / "sparse.bin"
    with open(sparse, "wb") as fh:
        fh.truncate(big_bytes)
    total = _apparent_bytes(session.workspace)
    assert total > 200 * 1024 * 1024

    from delfin.agent import session_store as ss
    sessions_dir = Path(ss._SESSIONS_DIR)
    session_files_before = sorted(p.name for p in sessions_dir.glob("*.json"))
    a_before = (session.workspace / "a.txt").read_bytes()
    b_before = (session.workspace / "b.txt").read_bytes()
    engine_before = session.engine()

    rc, out, err = session.cli(["sessions", "branch", sid, "--at", "T1.end"])
    text = out + err
    assert rc != 0, f"an over-cap branch must not exit 0: {text!r}"
    assert "refused" in text.lower(), text
    assert str(total) in text, f"the refusal does not name the measured size {total}: {text!r}"
    assert "200" in text, f"the refusal does not name the cap: {text!r}"

    assert list(session.workspace.parent.glob("ws.branch-*")) == []
    assert sorted(p.name for p in sessions_dir.glob("*.json")) == session_files_before
    assert (session.workspace / "a.txt").read_bytes() == a_before
    assert (session.workspace / "b.txt").read_bytes() == b_before
    assert sparse.stat().st_size == big_bytes
    original_after = ss.load_session(sid) or {}
    assert list(original_after.get("engine_messages") or []) == engine_before


def test_control_the_checkpoint_index_lists_this_session(session):
    """The pre-existing index still works on base and branch."""
    from tests.test_a_session_rewinds_to_a_step_with_its_files import _two_turns
    _two_turns(session, None)
    sid = session.saved()["session_id"]
    rc, out, err = session.cli(["sessions", "checkpoints", sid, "--json"])
    assert rc == 0, f"stdout={out!r} stderr={err!r}"
    ids = [row["id"] for row in json.loads(out)]
    assert "T1.S1" in ids and "T2.end" in ids, ids


def test_branch_at_an_early_step_keeps_the_prompt_and_no_later_answer(session):
    """Branch at ``T1.S1`` (mid-turn): the conversation ends after the tool
    result of turn 1's first step, with the turn's prompt kept, one user row
    and no assistant reply; no dropped rows are carried in the new record."""
    from delfin.agent import session_store as ss
    rc = session.turn([
        H.tool_round([_call("write_file", {"path": "a.txt", "content": "a1\n"})]),
        H.answer("wrote a"),
    ], "write a")
    assert rc == 0, f"turn 1: rc={rc} err={session.stderr!r}"
    sid = session.saved()["session_id"]

    rc, out, err = session.cli(["sessions", "branch", sid, "--at", "T1.S1"])
    assert rc == 0, f"stdout={out!r} stderr={err!r}"
    rows = [r for r in ss.list_sessions(limit=50) if r["session_id"] != sid]
    assert len(rows) == 1, rows
    data = ss.load_session(rows[0]["session_id"]) or {}
    chat = data.get("chat_messages") or []
    assert [m.get("role") for m in chat] == ["user"], chat
    assert chat[0].get("content") == "write a", chat
    engine = data.get("engine_messages") or []
    assert len(engine) == 3, [m.get("role") for m in engine]
    assert engine[-1].get("role") == "tool", engine[-1]
    assert not (data.get("rewind_dropped_chat") or []), data.get("rewind_dropped_chat")
    assert not (data.get("rewind_dropped_engine") or []), data.get("rewind_dropped_engine")


def test_branch_refuses_an_existing_destination_and_leaves_it_alone(session, tmp_path):
    """``--workspace`` naming an existing directory is refused by name; the
    directory keeps its contents and no new session is created."""
    from tests.test_a_session_rewinds_to_a_step_with_its_files import _two_turns
    from delfin.agent import session_store as ss
    _two_turns(session, None)
    sid = session.saved()["session_id"]
    existing = tmp_path / "already"
    existing.mkdir()
    (existing / "keep.txt").write_text("keep\n")
    before = sorted(p.name for p in Path(ss._SESSIONS_DIR).glob("*.json"))

    rc, out, err = session.cli(
        ["sessions", "branch", sid, "--at", "T1.end", "--workspace", str(existing)])
    text = out + err
    assert rc != 0, f"an existing destination must be refused: {text!r}"
    assert "refused" in text.lower(), text
    assert "already exists" in text, text
    assert (existing / "keep.txt").read_text() == "keep\n"
    assert sorted(p.name for p in existing.iterdir()) == ["keep.txt"]
    assert sorted(p.name for p in Path(ss._SESSIONS_DIR).glob("*.json")) == before


def test_branch_refuses_a_hand_edited_file_and_cleans_up_the_copy(session):
    """A file the person edited after the agent wrote it is a conflict: the
    branch is refused, the copy and the forked session are removed, and the
    original (with the person's bytes) is untouched."""
    from tests.test_a_session_rewinds_to_a_step_with_its_files import _two_turns
    from delfin.agent import session_store as ss
    _two_turns(session, None)
    sid = session.saved()["session_id"]
    hand = "edited by hand\n"
    (session.workspace / "b.txt").write_text(hand)
    before = sorted(p.name for p in Path(ss._SESSIONS_DIR).glob("*.json"))
    from delfin.agent import change_journal as cj
    undo_before = sorted(p.name for p in cj._undo_root().glob("*"))

    rc, out, err = session.cli(["sessions", "branch", sid, "--at", "T1.end"])
    text = out + err
    assert rc != 0, f"a conflicting branch must be refused: {text!r}"
    assert "refused" in text.lower(), text
    assert "conflict" in text.lower(), text
    assert "b.txt" in text, text
    assert list(session.workspace.parent.glob("ws.branch-*")) == []
    assert sorted(p.name for p in Path(ss._SESSIONS_DIR).glob("*.json")) == before
    assert sorted(p.name for p in cj._undo_root().glob("*")) == undo_before
    assert (session.workspace / "b.txt").read_text() == hand


def test_branch_copies_an_overlay_trash_record_into_the_copy_state(session):
    """A change-journal record from the overlay (``root``/``trash``) is
    relocated onto the copy: its ``trash`` points inside the COPY's own
    workspace-state directory, the original trash stays where it was, and a
    restore on the copy takes the original's pre-image."""
    from tests.test_a_session_rewinds_to_a_step_with_its_files import _two_turns
    from delfin.agent import change_journal as cj
    from delfin.agent import overlay_workspace as ow
    from delfin.agent import session_store as ss
    from delfin.agent import trash_paths as tp

    _two_turns(session, None)
    sid = session.saved()["session_id"]
    ws = session.workspace
    target = ws / "a.txt"
    target.write_text("a2-overlay\n")
    trash = Path(tp.trash_dir(str(ws))) / "cmd-1" / "a.txt"
    trash.parent.mkdir(parents=True, exist_ok=True)
    trash.write_text("a1\n")
    _e, ph, sig, tree = ow.post_state(str(target))
    assert cj.record_overlay_changes(sid, [{
        "tool": "bash", "path": str(target), "kind": "modified",
        "entry": "file", "root": str(ws), "trash": str(trash),
        "post_hash": ph, "post_sig": sig, "post_tree": tree}])

    rc, out, err = session.cli(["sessions", "branch", sid, "--at", "T1.end"])
    assert rc == 0, f"stdout={out!r} stderr={err!r}"
    rows = [r for r in ss.list_sessions(limit=50) if r["session_id"] != sid]
    assert len(rows) == 1, rows
    new_id = rows[0]["session_id"]
    new_ws = Path(ss.load_session(new_id)["workspace"])
    child = cj.list_changes(new_id)
    moved = [r for r in child if r.get("tool") == "bash"]
    assert len(moved) == 1, child
    rec = moved[0]
    assert Path(rec["path"]) == new_ws / "a.txt", rec
    assert Path(rec["root"]) == new_ws, rec
    state = tp._state(str(new_ws))
    assert str(rec["trash"]).startswith(state), (rec["trash"], state)
    assert str(rec["trash"]) != str(trash)
    # The copy was restored from its own relocated trash, not the original's.
    assert (new_ws / "a.txt").read_text() == "a1\n"
    assert trash.exists() and trash.read_text() == "a1\n"
    assert target.read_text() == "a2-overlay\n"


def test_branch_replaces_a_stale_staging_directory_and_succeeds(session, tmp_path):
    """A leftover ``.<name>.tmp-<pid>`` staging directory from an interrupted
    copy is cleared before the copy, so the branch still succeeds."""
    from tests.test_a_session_rewinds_to_a_step_with_its_files import _two_turns
    from delfin.agent import session_store as ss
    _two_turns(session, None)
    sid = session.saved()["session_id"]
    dst = tmp_path / "copy"
    stage = dst.parent / f".{dst.name}.tmp-{os.getpid()}"
    stage.mkdir()
    (stage / "stale.txt").write_text("stale\n")

    rc, out, err = session.cli(
        ["sessions", "branch", sid, "--at", "T1.end", "--workspace", str(dst)])
    assert rc == 0, f"stdout={out!r} stderr={err!r}"
    assert not stage.exists(), "the stale staging directory was left behind"
    assert (dst / "a.txt").exists() and not (dst / "stale.txt").exists()
    rows = [r for r in ss.list_sessions(limit=50) if r["session_id"] != sid]
    assert len(rows) == 1, rows


def test_branch_cuts_a_chatless_session_where_save_session_would_keep_it(session):
    """A session with no chat rows bypasses save_session's history-keep guard
    (which only clears when the chat shrank); the branch's own cut must still
    land: the new record ends at the checkpoint's engine rows."""
    from tests.test_a_session_rewinds_to_a_step_with_its_files import _two_turns
    from delfin.agent import session_store as ss
    _two_turns(session, None)
    sid = session.saved()["session_id"]
    # T1.S1 keeps 3 engine rows of 8 (less than half), and an empty chat gives
    # save_session's history-keep guard nothing shorter to clear on -- so the
    # guard would restore the stored 8 rows unless the branch writes directly.
    rec = ss.load_session(sid) or {}
    rec["chat_messages"] = []
    saved_path = Path(ss._SESSIONS_DIR) / f"{sid}.json"
    ss._atomic_write_text(saved_path, json.dumps(rec, ensure_ascii=False, indent=1))
    t1_engine = [dict(m) for m in (rec.get("engine_messages") or [])[:3]]
    assert len(t1_engine) * 2 < len(rec.get("engine_messages") or []), (
        "the fixture did not cut the engine to less than half at T1.S1")

    rc, out, err = session.cli(["sessions", "branch", sid, "--at", "T1.S1"])
    assert rc == 0, f"stdout={out!r} stderr={err!r}"
    rows = [r for r in ss.list_sessions(limit=50) if r["session_id"] != sid]
    assert len(rows) == 1, rows
    data = ss.load_session(rows[0]["session_id"]) or {}
    assert data.get("engine_messages") == t1_engine, (
        "the branch kept rows after the checkpoint (the history-keep guard ran)")
    assert (data.get("chat_messages") or []) == [], data.get("chat_messages")


def test_branch_fails_closed_when_the_copy_raises_and_leaves_no_partial_copy(session):
    """A named pipe in the workspace makes copytree raise: the branch is
    refused as a copy failure with nothing left behind — no partial copy, no
    staging directory, no new session."""
    from tests.test_a_session_rewinds_to_a_step_with_its_files import _two_turns
    from delfin.agent import session_store as ss
    _two_turns(session, None)
    sid = session.saved()["session_id"]
    dst = session.workspace.parent / "copy"
    os.mkfifo(session.workspace / "pipe")
    before = sorted(p.name for p in Path(ss._SESSIONS_DIR).glob("*.json"))

    rc, out, err = session.cli(
        ["sessions", "branch", sid, "--at", "T1.end", "--workspace", str(dst)])
    text = out + err
    assert rc != 0, f"a failed copy must not exit 0: {text!r}"
    assert "refused" in text.lower(), text
    assert "branch failed" in text.lower(), text
    assert not dst.exists(), "a partial destination was left behind"
    stage = dst.parent / f".{dst.name}.tmp-{os.getpid()}"
    assert not stage.exists(), "the staging directory was left behind"
    assert sorted(p.name for p in Path(ss._SESSIONS_DIR).glob("*.json")) == before


def test_branch_refuses_a_workspace_inside_its_source_and_leaves_the_source_alone(session):
    """``--workspace`` inside the source workspace would copy the source into
    itself (a copy that recurses until the path is too long) and leave a stray
    directory in the original. It is refused by name before anything is
    copied; the source keeps exactly its files and no session is created."""
    from tests.test_a_session_rewinds_to_a_step_with_its_files import _two_turns
    from delfin.agent import session_store as ss
    _two_turns(session, None)
    sid = session.saved()["session_id"]
    before_files = _snapshot_files(session.workspace)
    before_sessions = sorted(p.name for p in Path(ss._SESSIONS_DIR).glob("*.json"))

    rc, out, err = session.cli(
        ["sessions", "branch", sid, "--at", "T1.end",
         "--workspace", str(session.workspace / "sub" / "copy")])
    text = out + err
    assert rc != 0, f"a nested destination must be refused: {text!r}"
    assert "nest" in text.lower(), text
    assert _snapshot_files(session.workspace) == before_files
    assert not (session.workspace / "sub").exists(), "a stray directory was left in the source"
    assert sorted(p.name for p in Path(ss._SESSIONS_DIR).glob("*.json")) == before_sessions
