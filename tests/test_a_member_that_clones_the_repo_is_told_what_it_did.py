"""A member that clones the repository inside its worktree is told what it did.

Field report 2026-12-07: a member created full repository copies inside its
worktree (``baseref/``, ``baserepo/``) to compare against a base. The worktree
went dirty, and the member was resumed with the generic note -- "commit the
work that belongs to your task, or discard what does not belong" -- which for a
clone is the wrong repair: ``git add baserepo/`` records a pointer to a commit
and none of the copy's files, so the branch is refused at the land stage and
the member is told to do the thing that gets it refused.

Two halves, one for each place the field report asks for:

  * ``stages`` -- the resume note names the repository, so the member reads
    what it did and how to undo it;
  * ``land`` -- the land gate refuses a branch that COMMITTED one, naming the
    path (``tests/test_the_land_gate_refuses_an_ignored_or_nested_path.py``
    carries that half; the case here is the note).

Driven through ``stages.advance`` -- the stage entry the guard's tick calls --
on the planted repository of the harness suite, with only the model resume
replaced (a test cannot wait for a member session).

Red on the base: the note is the generic one and names no repository, so the
first assertion fails there. The control (a dirty worktree with ordinary files)
passes on both, which is what keeps a note that says "repository" about every
untidy worktree from passing this file.
"""

from __future__ import annotations

import json
import subprocess

import pytest

from delfin.agent.swarm import stages, wave

# The planted repository is the harness suite's published fixture: importing
# it keeps ONE definition of "a member's worktree" rather than a second fake.
from test_the_harness_runs_the_landers_self_check import (   # noqa: F401
    RUN, TID, Repo, _git)


@pytest.fixture
def repo(tmp_path, monkeypatch):
    return Repo(tmp_path, monkeypatch)


@pytest.fixture
def resumed(monkeypatch):
    """The resume seam: records the note the member would be woken with."""
    notes: list[str] = []

    def fake(run, tid, note="", **kw):
        notes.append(note)
        return {"resumed": True}

    monkeypatch.setattr(wave, "resume", fake)
    return notes


def _advance() -> dict:
    return {r["id"]: r for r in stages.advance(RUN)}


def _other_repo(repo):
    """A repository whose top-level names are NOT the member's tree's.

    A clone of the member's own repository is a copy of the tree, which the
    stage now moves aside under scratch/ instead of holding the member
    (``_move_tree_copies``); the note below is for every other repository the
    member leaves in its worktree, which that move leaves counted as work.
    """
    other = repo.root / "other"
    other.mkdir()
    _git("init", "-q", "-b", "main", cwd=other)
    (other / "notes.txt").write_text("not this repository's tree\n")
    _git("add", "-A", cwd=other)
    _git("commit", "-qm", "other", cwd=other)
    return other


def _clone_inside(repo) -> None:
    """A repository inside the member's worktree, as the field case made one --
    not committed, which is how a member leaves it."""
    subprocess.run(["git", "clone", "-q", str(_other_repo(repo)),
                    str(repo.wt / "baserepo")],
                   check=True, capture_output=True)


def test_the_resume_note_names_a_repository_the_member_made(repo, resumed):
    """The field case: an untracked clone in the worktree."""
    _clone_inside(repo)
    rows = _advance()
    assert rows[TID]["did"] == "resumed: uncommitted work", rows[TID]
    assert resumed, "the member was not resumed"
    note = resumed[0]
    assert "baserepo/" in note, note
    # The sentence says WHAT it is and what NOT to do with it -- the generic
    # note's "git add the files" is precisely the repair that turns the copy
    # into a gitlink nobody can review -- and names the act that clears the
    # hold (move it out of the worktree).
    assert "SECOND REPOSITORY in" in note, note
    assert "do not `git add` it" in note, note
    assert "move each one out of the worktree" in note, note
    # And the repository is not ALSO handed the commit advice: a note that
    # says both leaves the member to pick the repair that gets it refused.
    assert "commit the work that belongs" not in note.lower(), note


def test_an_ordinary_dirty_worktree_gets_the_generic_note(repo, resumed):
    """CONTROL. Files that are not a repository are told the ordinary thing.

    The input that would make this fail: a note that says "repository" about
    any untidy worktree, which would train a member to ignore the sentence.
    """
    repo.change("loose.txt", "a file, not a repository\n")
    _advance()
    assert resumed, "the member was not resumed"
    note = resumed[0]
    assert "loose.txt" in note, note
    assert "SECOND REPOSITORY" not in note, note


def test_a_second_worktree_counts_as_a_repository_too(repo, resumed):
    """A linked worktree has a ``.git`` FILE, not a directory.

    The field report names ``git worktree add`` beside ``git clone``: the
    check reads both forms, because a bare ``.git`` directory test would miss
    the linked worktree -- the shape that carries the same review problem.
    """
    other = _other_repo(repo)
    _git("worktree", "add", "-q", "--detach", str(repo.wt / "basecopy"),
         "HEAD", cwd=other)
    _advance()
    assert resumed, "the member was not resumed"
    assert "basecopy/" in resumed[0], resumed[0]
    assert "SECOND REPOSITORY in" in resumed[0], resumed[0]
    assert "do not `git add` it" in resumed[0], resumed[0]


def test_the_note_is_the_one_a_member_actually_receives(repo, resumed):
    """The note reaches the member through ``wave.resume``, not only the file.

    The hold is a second pass: a member that ends dirty is resumed ONCE with
    the note, and held if it ends dirty again. This asserts the first pass --
    the note the member reads -- rather than the marker a person reads later.
    """
    _clone_inside(repo)
    rows = _advance()
    assert rows[TID]["why"] == "1 uncommitted path(s)", rows[TID]
    assert resumed and "baserepo/" in resumed[0]
    # And the second pass is the HOLD, with the names in the worktree for the
    # integrator: the note does not make the member final.
    rows = _advance()
    assert rows[TID]["did"] == "held as dirty", rows[TID]
    body = (repo.wt / "scratch" / "UNCOMMITTED.md").read_text()
    assert "baserepo/" in body, body
