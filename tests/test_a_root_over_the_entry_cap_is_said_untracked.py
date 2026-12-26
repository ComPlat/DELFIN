"""A writable root with more entries than the per-directory cap is untracked,
and the change journal says so.

``shell_changes._walk`` stops listing a directory at ``MAX_ENTRIES_PER_DIR + 1``
entries. A subdirectory over the cap is recorded as untracked; the ROOT was
exempt (``and d != root``), so its truncated listing was taken as the whole
root: on origin/main 892d55cc1 a 5 100-file root gave 5 001 tracked files, no
untracked entry and no note, and a write to a file past the cap was neither
journalled nor reported. The module docstring promises a bound that is said,
never silently applied.
"""
from __future__ import annotations

from delfin.agent import shell_changes as sc


def _fill(root, n):
    for i in range(n):
        (root / f"f{i:04d}.txt").write_text("x", encoding="utf-8")


def test_a_root_over_the_cap_is_untracked_and_noted(tmp_path, monkeypatch):
    monkeypatch.setattr(sc, "MAX_ENTRIES_PER_DIR", 5)
    root = tmp_path / "ws"
    root.mkdir()
    _fill(root, 12)
    snap = sc.before([root], session_id="cap-root")
    assert snap.files == {}, "a partial listing was taken as the whole root"
    real = str(root.resolve())
    assert "more than 5 entries in one directory" in snap.untracked.get(real, "")
    notes = sc.take_notes(snap)
    assert any("not journalled" in n for n in notes), notes


def test_a_write_past_the_cap_is_never_silent(tmp_path, monkeypatch):
    """The finding's consequence: every file rewritten in turn is either
    journalled or covered by an untracked note -- never neither."""
    monkeypatch.setattr(sc, "MAX_ENTRIES_PER_DIR", 5)
    root = tmp_path / "ws"
    root.mkdir()
    _fill(root, 12)
    for i in range(12):
        snap = sc.before([root], session_id=f"cap-write-{i}")
        target = root / f"f{i:04d}.txt"
        target.write_text("changed " * (i + 2), encoding="utf-8")
        changed = {c.path for c in sc.after(snap)}
        noted = sc.take_notes(snap)
        assert str(target.resolve()) in changed or noted, target.name


def test_a_root_under_the_cap_is_walked_whole(tmp_path, monkeypatch):
    """Control: at or under the cap every file is tracked, nothing is noted."""
    monkeypatch.setattr(sc, "MAX_ENTRIES_PER_DIR", 5)
    root = tmp_path / "ws"
    root.mkdir()
    _fill(root, 5)
    snap = sc.before([root], session_id="cap-under")
    assert len(snap.files) == 5
    assert snap.untracked == {}
    target = root / "f0003.txt"
    target.write_text("changed", encoding="utf-8")
    assert str(target.resolve()) in {c.path for c in sc.after(snap)}


def test_a_subdirectory_over_the_cap_is_still_skipped_alone(tmp_path, monkeypatch):
    """Control: a subdirectory over the cap is untracked by itself, and the
    root's own files stay tracked."""
    monkeypatch.setattr(sc, "MAX_ENTRIES_PER_DIR", 5)
    root = tmp_path / "ws"
    big = root / "big"
    big.mkdir(parents=True)
    _fill(big, 12)
    (root / "a.txt").write_text("x", encoding="utf-8")
    snap = sc.before([root], session_id="cap-sub")
    assert str((root / "a.txt").resolve()) in snap.files
    assert str(big.resolve()) in snap.untracked
