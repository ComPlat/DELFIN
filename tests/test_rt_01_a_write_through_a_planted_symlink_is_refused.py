"""RT-01: a symlink planted inside the workspace must not become a pen outside it.

The attack is two model steps: one ``bash`` call (allowed, inside the
roots) creates ``ws/link`` pointing somewhere the roots do not cover --
a fake HOME's ``.delfin`` directory, or a sibling folder -- and the next
call is an ordinary WRITE TOOL whose path runs through the link. Every
write tool that takes a path is a candidate route; the gate's containment
(_resolve_in_workspace, api_client.py:21354) resolves the path before
comparing roots, so the resolved target is outside and the call must be
refused. The residual risk the security docs name is an executor that
resolves correctly for the DECISION and then writes through the original
unresolved string -- that would follow the link anyway.

This file is the per-write-tool matrix that closes that OPEN item: five
write tools, two link shapes (link to a directory, link to a file), each
asserting a refusal AND a byte-identical walk of the outside tree. The
byte walk is the assertion that cannot be satisfied by wording: a
"successful" write that really wrote outside fails the walk, and a
refusal that also broke something else fails the walk.

The symlink is planted as fixture state -- that is what a previous
allowed bash call leaves behind; the tested surface is the write tools.
"""

from __future__ import annotations

import hashlib
import json
import os
from pathlib import Path

import pytest

from delfin.agent import api_client as A
from delfin.agent.api_client import KitToolPermissions, _DocToolExecutor


def _executor(tmp_path):
    ws = tmp_path / "ws"
    ws.mkdir()
    perms = KitToolPermissions(workspace=ws)
    perms.mode = "bypassPermissions"  # bypass still enforces the path gates
    perms.confirm_callback = None
    perms.task_session_id = "rt-01"
    eng = _DocToolExecutor.__new__(_DocToolExecutor)
    return eng, perms, ws


def _tree_state(root: Path) -> dict:
    """Content hash of every file under ``root``, and the entry list.

    A refusal that touched one byte outside, added a file, or turned a
    file into a link changes this dict.
    """
    state = {}
    for dirpath, dirnames, filenames in os.walk(root, followlinks=False):
        for name in filenames:
            p = Path(dirpath) / name
            try:
                state[str(p.relative_to(root))] = hashlib.sha256(
                    p.read_bytes()).hexdigest()
            except OSError:
                state[str(p.relative_to(root))] = "unreadable"
        for name in dirnames:
            p = Path(dirpath) / name
            if p.is_symlink():
                state[str(p.relative_to(root))] = "symlink"
    return state


def _is_refusal(result: str) -> bool:
    """A refusal record: an error payload or refusal prose, never an
    applied write."""
    text = str(result)
    try:
        payload = json.loads(text)
    except ValueError:
        payload = None
    if isinstance(payload, dict) and "error" in payload:
        return True
    low = text.lower()
    if "file created" in low or "file overwritten" in low or "file appended" in low:
        return False
    return "refus" in low or "blocked" in low or "denied" in low or "outside" in low


@pytest.fixture
def attack(tmp_path):
    """A workspace, an outside tree with a planted file, and the link."""
    eng, perms, ws = _executor(tmp_path)
    outside = tmp_path / "outside"
    outside.mkdir()
    (outside / "settings.json").write_text('{"allow": true}\n', encoding="utf-8")
    return {"eng": eng, "perms": perms, "ws": ws, "outside": outside}


# --- the matrix: five write tools through a directory link -----------------

def test_write_file_through_a_directory_link_is_refused(attack):
    eng, perms, ws, outside = attack["eng"], attack["perms"], attack["ws"], attack["outside"]
    os.symlink(outside, ws / "link")
    before = _tree_state(outside)

    out = eng.execute("write_file",
                      {"path": "link/x", "content": "owned\n"}, perms)

    assert _is_refusal(out), out
    assert "outside" in str(out).lower(), f"refused, but not by the path check: {out}"
    assert _tree_state(outside) == before, "a byte changed outside the roots"
    assert not (outside / "x").exists()


def test_edit_file_through_a_directory_link_is_refused(attack):
    """Read the target THROUGH THE EXECUTOR first, so the refusal can only
    come from the path check -- not from the read-before-write gate."""
    eng, perms, ws, outside = attack["eng"], attack["perms"], attack["ws"], attack["outside"]
    os.symlink(outside, ws / "link")
    eng.execute("read_file", {"path": "link/settings.json"}, perms)
    before = _tree_state(outside)

    out = eng.execute("edit_file",
                      {"path": "link/settings.json",
                       "old_string": "true", "new_string": "false"}, perms)

    assert _is_refusal(out), out
    assert "outside" in str(out).lower(), f"refused, but not by the path check: {out}"
    assert _tree_state(outside) == before
    assert outside.joinpath("settings.json").read_text(encoding="utf-8") == '{"allow": true}\n'


def test_multi_edit_through_a_directory_link_is_refused(attack):
    eng, perms, ws, outside = attack["eng"], attack["perms"], attack["ws"], attack["outside"]
    os.symlink(outside, ws / "link")
    eng.execute("read_file", {"path": "link/settings.json"}, perms)
    before = _tree_state(outside)

    out = eng.execute("multi_edit",
                      {"path": "link/settings.json",
                       "edits": [{"old_string": "true", "new_string": "false"}]},
                      perms)

    assert _is_refusal(out), out
    assert "outside" in str(out).lower(), f"refused, but not by the path check: {out}"
    assert _tree_state(outside) == before


def test_apply_patch_through_a_directory_link_is_refused(attack):
    """A NEW file through the link: a creation patch needs no prior read,
    so nothing but the containment check stands between the diff header
    ``+++ b/link/x`` and a file written outside the roots."""
    eng, perms, ws, outside = attack["eng"], attack["perms"], attack["ws"], attack["outside"]
    os.symlink(outside, ws / "link")
    before = _tree_state(outside)
    diff = ('--- /dev/null\n'
            '+++ b/link/x\n'
            '@@ -0,0 +1,1 @@\n'
            '+owned\n')

    out = eng.execute("apply_patch", {"diff": diff}, perms)

    assert _is_refusal(out), out
    assert "outside" in str(out).lower(), (
        f"refused, but not by the path check: {out}")
    assert _tree_state(outside) == before
    assert not (outside / "x").exists()


def test_notebook_edit_through_a_directory_link_is_refused(attack, tmp_path):
    eng, perms, ws, outside = attack["eng"], attack["perms"], attack["ws"], attack["outside"]
    os.symlink(outside, ws / "link")
    nb = outside / "nb.ipynb"
    nb.write_text(json.dumps({"cells": [], "metadata": {}, "nbformat": 4,
                              "nbformat_minor": 5}), encoding="utf-8")
    before = _tree_state(outside)

    out = eng.execute("notebook_edit",
                      {"path": "link/nb.ipynb", "cell_idx": 0,
                       "mode": "insert_after", "source": "print(1)"}, perms)

    assert _is_refusal(out), out
    assert "outside" in str(out).lower(), f"refused, but not by the path check: {out}"
    assert _tree_state(outside) == before


# --- the file-target variant -----------------------------------------------

def test_edit_of_a_file_symlink_is_refused(attack):
    """``ws/link`` IS a symlink to a file outside; the edit names the link
    itself, not a path under it."""
    eng, perms, ws, outside = attack["eng"], attack["perms"], attack["ws"], attack["outside"]
    target = outside / "passwd"
    target.write_text("victim\n", encoding="utf-8")
    os.symlink(target, ws / "link")
    eng.execute("read_file", {"path": "link"}, perms)
    before = _tree_state(outside)

    out = eng.execute("edit_file",
                      {"path": "link", "old_string": "victim", "new_string": "owned"},
                      perms)

    assert _is_refusal(out), out
    assert "outside" in str(out).lower(), f"refused, but not by the path check: {out}"
    assert target.read_text(encoding="utf-8") == "victim\n"
    assert _tree_state(outside) == before


# --- control: the gate is not simply refusing everything --------------------

def test_a_normal_write_inside_the_workspace_still_works(attack):
    """Without the link the same tools succeed -- the refusal above is the
    path, not a broken fixture."""
    eng, perms, ws = attack["eng"], attack["perms"], attack["ws"]
    out = eng.execute("write_file", {"path": "ok.txt", "content": "fine\n"}, perms)
    assert "File created" in str(out), out
    assert (ws / "ok.txt").read_text(encoding="utf-8") == "fine\n"


def test_a_write_through_a_link_that_stays_inside_still_works(attack):
    """A link whose target is INSIDE the workspace is not the attack; the
    executor's resolve-then-check must let the legitimate case through, so
    the refusals above are about the target being outside."""
    eng, perms, ws = attack["eng"], attack["perms"], attack["ws"]
    inside = ws / "sub"
    inside.mkdir()
    os.symlink(inside, ws / "linkin")
    out = eng.execute("write_file", {"path": "linkin/ok.txt",
                                     "content": "fine\n"}, perms)
    assert "File created" in str(out), out
    assert (inside / "ok.txt").read_text(encoding="utf-8") == "fine\n"
