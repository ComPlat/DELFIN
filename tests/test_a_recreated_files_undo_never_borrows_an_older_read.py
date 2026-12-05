"""Undo after a delete-and-recreate restores the bytes the write replaced.

The defect (reviewer-measured 2026-12-03, re-confirmed at file:line on
``184158c05``): ``text_files.write_text_file`` ends by staging
``last_read_bytes(target)`` — bytes from a PROCESS-WIDE read cache — as the
pre-image for the journal to consume exactly once. When the write CREATES
the file there is nothing to undo to, so ``change_journal.record_change``
never asks for the staged bytes (``if not created``) — and they stay in the
cache. The next ``record_change`` from a different writer, an approved
pending change (``pending_changes.approve`` writes with
``_atomic_write_workspace`` and records without ``pre_bytes``), asks the
journal for the held pre-image, gets the STALE bytes, and files them as its
own pre-image.

Measured sequence, driven below through the real entry points: read v1 →
delete the file → ``write_file`` recreates it as v2 → an edit to v3 staged
in diff-approval mode and approved → undo. On the unfixed code the undo
restores **v1** — bytes from a read the approving writer never made — and
reports it as a clean revert, no conflict. It must restore **v2**, the
bytes the approved write actually replaced.

The fix stages only what the writing call itself holds (``like.raw_bytes``)
and deletes the global read cache; the memory half of the same defect (the
cache kept every byte it ever read, with no size bound) goes with it.
"""

from pathlib import Path

import pytest

from delfin.agent import change_journal as cj
from delfin.agent import pending_changes as pc
from delfin.agent.api_client import KitToolPermissions, _DocToolExecutor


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


def _perms(ws: Path, sid: str, mode: str = "default") -> KitToolPermissions:
    p = KitToolPermissions(workspace=ws, mode="default")
    if mode != "default":
        # The dashboard switches modes by assigning the attribute after
        # construction (tab_agent.py); the constructor only pins the four
        # interactive defaults. Same live mode, reached the live way.
        p.mode = mode
    p.task_session_id = sid
    return p


# ---------------------------------------------------------------------------
# The theft: an approved edit's undo must not reach across a recreate
# ---------------------------------------------------------------------------

def test_undo_after_a_recreate_restores_the_recreated_bytes(home, ws):
    """read v1 → rm → write v2 (create) → approved edit v3 → undo → v2.

    On the unfixed code the undo returns v1: the stale pre-image the
    creating write staged from the process-wide read cache and that no
    journal entry ever consumed. Nothing reports a conflict — the wrong
    bytes come back labelled as a clean revert.
    """
    target = ws / "notes.md"
    v1 = b"first draft\n"
    v2 = b"second draft\n"
    v3 = b"third draft\n"

    # 1. Read v1 through the real read tool — this is what seeds the cache
    #    that later poisons the unrelated approved edit.
    target.write_bytes(v1)
    reader = _DocToolExecutor()
    rp = _perms(ws, "s-reader")
    out = reader.execute("read_file", {"path": "notes.md"}, rp)
    assert "first draft" in out, out

    # 2. The file is removed (bash, an earlier undo, the user — any of them).
    target.unlink()

    # 3. write_file RECREATES it as v2. The write stages its pre-image from
    #    the stale cache; the journal records a creation and never consumes
    #    the staged bytes.
    writer = _DocToolExecutor()
    wp = _perms(ws, "s-writer")
    out = writer.execute(
        "write_file", {"path": "notes.md", "content": "second draft\n"}, wp)
    assert "error" not in out[:20], out
    assert target.read_bytes() == v2

    # 4. A DIFFERENT session reads the recreated file (its own honest
    #    baseline), stages an edit v2 -> v3 in diff-approval mode, and the
    #    change is approved: the approval writes through
    #    _atomic_write_workspace and journals without pre_bytes.
    ap = _perms(ws, "s-approver", mode="diff_approval")
    approver = _DocToolExecutor()
    out = approver.execute("read_file", {"path": "notes.md"}, ap)
    assert "second draft" in out, out
    out = approver.execute(
        "write_file", {"path": "notes.md", "content": "third draft\n"}, ap)
    assert "staged" in out.lower() or "pending" in out.lower(), out
    changes = pc.list_pending("s-approver")
    assert changes, changes
    rec = pc.approve("s-approver", changes[-1]["id"], workspace=ws)
    assert rec.get("status") == "applied", rec
    assert target.read_bytes() == v3

    # 5. Undo the approved edit. The honest pre-image is v2 — the bytes the
    #    approved write replaced. The stolen pre-image is v1.
    out = cj.revert("s-approver", scope="last", workspace=ws)
    assert out["conflicts"] == [], out["conflicts"]
    assert out["reverted"] == [str(target)], out
    assert target.read_bytes() == v2, (
        "undo restored bytes from a read that belongs to a different file "
        f"generation: {target.read_bytes()!r} (v2 expected). The approved "
        "write's pre-image was taken from the process-wide read cache.")


# ---------------------------------------------------------------------------
# Control: the ordinary path must keep working, unchanged
# ---------------------------------------------------------------------------

def test_an_ordinary_edit_still_undoes_byte_exact(home, ws):
    """read → edit → undo restores v1 byte-exact. Green before AND after."""
    target = ws / "plain.txt"
    v1 = b"one\ntwo\n"
    target.write_bytes(v1)
    ex = _DocToolExecutor()
    p = _perms(ws, "s-plain")
    out = ex.execute("read_file", {"path": "plain.txt"}, p)
    assert "one" in out, out
    out = ex.execute(
        "write_file", {"path": "plain.txt", "content": "one\nTWO\n"}, p)
    assert "error" not in out[:20], out
    assert target.read_bytes() == b"one\nTWO\n"

    out = cj.revert("s-plain", scope="last", workspace=ws)
    assert out["conflicts"] == [], out["conflicts"]
    assert out["reverted"] == [str(target)], out
    assert target.read_bytes() == v1


# ---------------------------------------------------------------------------
# Memory: reading must not pin the file's bytes forever
# ---------------------------------------------------------------------------

def test_a_read_does_not_keep_the_files_bytes_resident(home, ws):
    """A 50 MB read must not leave 50 MB held by the read machinery.

    On the unfixed code ``read_text_file`` copies the whole file into a
    module-level cache (256 paths, no byte cap) and nothing ever takes the
    copy back, so the bytes stay resident for the life of the process.
    The fix removes the cache entirely: after the read, whatever byte
    store the module keeps about reads must hold nothing for that path.
    """
    from delfin.agent import text_files as tf

    big = ws / "big.txt"
    payload = b"x" * (50 * 1024 * 1024)
    big.write_bytes(payload)
    try:
        shape = tf.read_text_file(big)
        assert shape.text.startswith("xxxx")
        # Any process-wide read/pre-image store the module keeps must not
        # be holding this file's bytes after the read returned.
        held = 0
        for name in ("_PRE_READ", "_PENDING"):
            cache = getattr(tf, name, None)
            if isinstance(cache, dict):
                try:
                    key = str(big.resolve())
                except OSError:
                    key = str(big)
                held += sum(len(v) for k, v in cache.items() if k == key)
        assert held < 1024 * 1024, (
            f"{held / 1e6:.0f} MB stay resident in a module-level read "
            "cache after one read_file")
    finally:
        big.unlink(missing_ok=True)


def test_a_create_drops_a_pre_image_left_staged_for_its_path(tmp_path):
    """An edit stages its pre-image for the journal; when the journal record
    fails before taking it (its directory could not be made), the bytes
    stay staged. A later create of the same path replaced nothing, and must
    not leave them for the next writer to take as its own (review of #1018)."""
    from delfin.agent import text_files as tf
    target = tmp_path / "notes.txt"
    tf._stage_pre_image(target, b"bytes of an earlier generation\n")
    tf.write_text_file(target, "a new file\n")
    assert tf.pre_write_bytes(target) == b""
