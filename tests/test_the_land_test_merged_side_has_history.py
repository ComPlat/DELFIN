"""The land test's merged side must be a commit with a parent.

``git merge-tree`` writes a tree. The duty checks that tree out as a worktree,
which needs a commit, so it makes one with ``commit-tree`` -- and a
``commit-tree`` with no ``-p`` produces a PARENTLESS commit. The base side of
the same comparison is a real worktree with the repository's full history.

A consuming test that reads history therefore passes on the base and fails on
the merged side, whatever the bundle contains: ``bench ab --base HEAD~1``
cannot resolve ``HEAD~1``, and ``git log -- <file>`` answers one commit where
the history holds more. Two suites on main do exactly that, so the duty
reported five reds against a bundle that does not touch either file.

The fix is to give the made commit the base as its parent, so both sides of
the comparison see the same history. This test drives ``worktree_of_tree``
itself and asks git what it produced.
"""

from __future__ import annotations

import subprocess
import pytest


def _git(cwd, *args: str) -> str:
    return subprocess.run(["git", *args], cwd=str(cwd), check=True,
                          capture_output=True, text=True).stdout.strip()


@pytest.fixture()
def a_repository_with_history(tmp_path):
    """A repo with two commits, on a branch -- so ``HEAD~1`` can resolve."""
    repo = tmp_path / "repo"
    repo.mkdir()
    _git(repo, "init", "-q")
    _git(repo, "config", "user.email", "test@invalid")
    _git(repo, "config", "user.name", "Test")
    _git(repo, "config", "commit.gpgsign", "false")
    (repo / "first.txt").write_text("one\n", encoding="utf-8")
    _git(repo, "add", "-A")
    _git(repo, "commit", "-qm", "first")
    (repo / "second.txt").write_text("two\n", encoding="utf-8")
    _git(repo, "add", "-A")
    _git(repo, "commit", "-qm", "second")
    return repo


def test_the_made_commit_has_the_base_as_its_parent(
        a_repository_with_history, tmp_path):
    """The duty must not hand a consuming test a commit with no history.

    Fails when ``worktree_of_tree`` runs ``commit-tree`` without ``-p``: the
    made commit is then a root, ``cat-file -p`` names no parent, and the tree
    is checked out with no history at all.
    """
    from delfin.agent.swarm import landcheck

    repo = a_repository_with_history
    base = _git(repo, "rev-parse", "HEAD")
    tree = _git(repo, "rev-parse", "HEAD^{tree}")
    dest = tmp_path / "merged"

    landcheck.worktree_of_tree(repo, tree, dest, parents=(base,))

    parents = _git(dest, "rev-list", "--parents", "-n", "1", "HEAD").split()[1:]
    assert parents == [base], (
        "the merged side was checked out as a commit whose parent(s) are "
        f"{parents or 'none (a root commit)'}; the base is {base}. A "
        "parentless commit has no history, so a consuming test that reads "
        "one fails here and passes on the base side.")


def test_history_reaches_back_through_the_made_commit(
        a_repository_with_history, tmp_path):
    """``HEAD~1`` must resolve on the merged side, as it does on the base.

    This is the shape the two suites on main use (``bench ab --base HEAD~1``).
    With a parentless commit ``HEAD~1`` does not resolve and the pair is
    refused; with the base as parent it resolves to the base itself.
    """
    from delfin.agent.swarm import landcheck

    repo = a_repository_with_history
    base = _git(repo, "rev-parse", "HEAD")
    tree = _git(repo, "rev-parse", "HEAD^{tree}")
    dest = tmp_path / "merged"

    landcheck.worktree_of_tree(repo, tree, dest, parents=(base,))

    assert _git(dest, "rev-parse", "--verify", "HEAD~1") == base
    # And the file history is the real one, not a single made-up commit.
    assert len(_git(dest, "log", "--format=%H", "--", "first.txt").split()) == 1
