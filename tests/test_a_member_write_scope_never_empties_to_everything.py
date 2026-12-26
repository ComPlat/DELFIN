"""A member's write scope never narrows to an empty list, which means all.

``write_member_settings`` narrows ``write_allow_globs`` to the member's owned
globs INTERSECTED with what the worktree's settings already hold. The
comparison is by string, so an owned scope sharing no string with the stored
one (``notes/**`` against ``delfin/agent/dashboard/**``, or one glob in two
spellings) intersected to ``[]`` -- and the write gate reads an empty list as
no write scope at all (``api_client._write_in_scope``: ``if not globs: return
True``). Measured on origin/main 892d55cc1: ``[]`` was written and a path
outside both scopes passed the gate. The launch is refused now; nothing is
written.
"""
from __future__ import annotations

import json

import pytest

from delfin.agent.api_client import KitToolPermissions, _write_in_scope
from delfin.agent.kit_settings import load as kit_load
from delfin.agent.swarm.launch import write_member_settings
from delfin.agent.swarm.policy import PolicyError

HOME = "/home/alice"


def _worktree(tmp_path, stored_globs):
    wt = tmp_path / "member-worktree"
    (wt / ".delfin").mkdir(parents=True)
    (wt / ".delfin" / "settings.json").write_text(
        json.dumps({"kit": {"write_allow_globs": stored_globs}}))
    return wt


def _member(owned):
    return {"name": "pkg-builder", "role": "builder",
            "worktree": "member-worktree", "owned": owned,
            "permission_mode": "acceptEdits"}


def _perms(tmp_path, wt):
    merged = kit_load(repo_dir=wt,
                      user_path=tmp_path / "user-settings-absent.json")
    return KitToolPermissions(workspace=str(wt),
                              write_allow_globs=merged.write_allow_globs)


@pytest.mark.parametrize("stored,owned", [
    (["delfin/agent/dashboard/**"], ["notes/**"]),
    (["delfin/agent/swarm/"], ["delfin/agent/swarm/**"]),
])
def test_a_disjoint_owned_scope_is_refused_and_writes_nothing(tmp_path,
                                                              stored, owned):
    wt = _worktree(tmp_path, stored)
    before = (wt / ".delfin" / "settings.json").read_text()
    with pytest.raises(PolicyError, match="shares no glob"):
        write_member_settings(_member(owned), tmp_path, home=HOME)
    assert (wt / ".delfin" / "settings.json").read_text() == before


def test_the_worktree_keeps_its_scope_after_the_refusal(tmp_path):
    """The attack replayed: after the launch attempt a path outside every
    scope is still refused by the write gate."""
    wt = _worktree(tmp_path, ["delfin/agent/dashboard/**"])
    with pytest.raises(PolicyError):
        write_member_settings(_member(["notes/**"]), tmp_path, home=HOME)
    perms = _perms(tmp_path, wt)
    assert not _write_in_scope(wt / "delfin" / "api.py", perms)


def test_an_overlapping_scope_is_narrowed_as_before(tmp_path):
    """Control: an owned glob the worktree already allows is kept, the rest
    dropped, and the gate refuses what lies outside it."""
    wt = _worktree(tmp_path, ["notes/**", "delfin/agent/dashboard/**"])
    write_member_settings(_member(["notes/**", "docs/**"]), tmp_path, home=HOME)
    stored = json.loads((wt / ".delfin" / "settings.json").read_text())
    assert stored["kit"]["write_allow_globs"] == ["notes/**"]
    perms = _perms(tmp_path, wt)
    assert _write_in_scope(wt / "notes" / "a.md", perms)
    assert not _write_in_scope(wt / "docs" / "a.md", perms)


def test_a_fresh_member_gets_its_owned_scope(tmp_path):
    """Control: no stored scope -> exactly the owned globs."""
    write_member_settings(_member(["notes/**"]), tmp_path, home=HOME)
    stored = json.loads((tmp_path / "member-worktree" / ".delfin"
                         / "settings.json").read_text())
    assert stored["kit"]["write_allow_globs"] == ["notes/**"]
