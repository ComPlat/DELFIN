"""A base git cannot read is "NOT known", never "no nested repository".

``_added_or_nested_refusal`` answers whether a branch adds a nested
repository by comparing the ``160000`` gitlinks in two trees. When ``git
ls-tree`` fails -- a base ref that does not resolve, a repository that is
being repacked, a pipe that closed -- the answer it must give is the
fail-closed sentence: whether the branch carries a repository is *not known*.
Dropping that ``raise`` leaves the function reading an empty stdout, which is
the same input as a tree with no gitlink in it, so a branch that smuggled a
repository in answers as clean. That is the shape the landing rules name:
a guard that cannot run refuses and says why; it never returns an empty
answer.

Red on the base: ``delfin/agent/swarm/land.py`` has no
``_added_or_nested_refusal`` there (the land gate has no such check), so this
module fails at import rather than passing.

Real git, not a fake: the worktree is an actual repository whose base ref
does not exist, so ``git ls-tree`` fails for the reason a real one fails and
the assertion is about the component a branch runs against.
"""
from __future__ import annotations

import subprocess

import pytest

from delfin.agent.swarm import land as pr_bot

PERSON = "person@example.org"


def _git(*args, cwd):
    r = subprocess.run(["git", *args], cwd=cwd, capture_output=True, text=True)
    assert r.returncode == 0, r.stderr
    return r.stdout


@pytest.fixture
def worktree(tmp_path, monkeypatch):
    """A real repository with one commit, under a HOME of its own."""
    home = tmp_path / "home"
    home.mkdir()
    for key, value in {
        "GIT_AUTHOR_NAME": "person", "GIT_AUTHOR_EMAIL": PERSON,
        "GIT_COMMITTER_NAME": "person", "GIT_COMMITTER_EMAIL": PERSON,
        "GIT_CONFIG_GLOBAL": str(tmp_path / "gitconfig"),
        "HOME": str(home),
    }.items():
        monkeypatch.setenv(key, value)
    repo = home / "repo"
    repo.mkdir(parents=True)
    _git("init", "-q", "-b", "main", cwd=repo)
    (repo / "kept.txt").write_text("one\n")
    _git("add", "-A", cwd=repo)
    _git("commit", "-qm", "base", cwd=repo)
    return repo


def test_an_unreadable_base_is_not_known_rather_than_clean(worktree):
    """The decisive case: git cannot read the base, so nothing is known."""
    said = pr_bot._added_or_nested_refusal(worktree, "origin/no-such-ref")
    assert said, ("an unreadable base answered as clean -- a branch's nested "
                  "repository would land unexamined")
    assert "NOT known" in said, said
    assert "nested repository" in said, said
    # It must name WHY, or a reader cannot tell a broken ref from a policy.
    assert "ls-tree" in said, said


def test_a_readable_base_with_no_gitlink_is_clean(worktree):
    """Control, the other way: the same call with a base git can read."""
    said = pr_bot._added_or_nested_refusal(worktree, "HEAD")
    assert said == "", f"an ordinary tree was refused: {said}"


def test_a_real_gitlink_in_the_branch_is_named(worktree, tmp_path):
    """And the guard is not passing everything: a real repository is found."""
    inner = worktree / "copies" / "inner"
    inner.mkdir(parents=True)
    _git("init", "-q", cwd=inner)
    (inner / "x.txt").write_text("x\n")
    _git("add", "-A", cwd=inner)
    _git("commit", "-qm", "inner", cwd=inner)
    _git("add", "copies", cwd=worktree)   # records the gitlink, no contents
    _git("commit", "-qm", "add a nested repository", cwd=worktree)
    said = pr_bot._added_or_nested_refusal(worktree, "HEAD~1")
    assert said, "a branch that adds a nested repository answered as clean"
    assert "copies/inner" in said, said
