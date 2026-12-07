"""The merged worktree must carry HISTORY, not just a snapshot.

``worktree_of_tree`` turns the merged tree object into a real worktree so both
sides of the land check can be asked the same questions. It made that worktree
from a commit with no parent -- ``git commit-tree <tree>`` and no ``-p`` -- so
the merged side was a ROOT commit: it had the right files and no history at all.

The cost is not cosmetic. A test whose input is ``git log`` then sees a
different repository on the two sides and the difference is reported as the
bundle's own failure. Measured on a real landing (w210): the release's
``test_every_template_in_the_history_still_validates`` failed on the merged side
with ``assert 1 >= 15`` -- one commit visible against the base worktree's 121 --
and the verdict read ``fails only once merged with current main``. The bundle's
diff did not touch that test or its input.

A parentless commit also makes ``git worktree add`` refuse a second checkout of
it, because a branch may be checked out once and a root commit is the one case
where git cannot tell two checkouts apart by their ``HEAD``.
"""
from __future__ import annotations

import subprocess
from pathlib import Path

import pytest

from delfin.agent.swarm import landcheck


def _git(*args, cwd) -> str:
    done = subprocess.run(["git", *args], cwd=cwd, capture_output=True, text=True)
    assert done.returncode == 0, (args, done.returncode, done.stderr[-400:])
    return done.stdout


@pytest.fixture()
def a_repo_with_two_commits(tmp_path):
    """A repository whose HEAD has a parent, and a second tree to merge."""
    repo = tmp_path / "src"
    repo.mkdir()
    _git("init", "-q", "-b", "main", cwd=repo)
    _git("config", "user.email", "t@example.invalid", cwd=repo)
    _git("config", "user.name", "t", cwd=repo)
    (repo / "kept.txt").write_text("first\n")
    _git("add", "-A", cwd=repo)
    _git("commit", "-q", "-m", "the first commit", cwd=repo)
    (repo / "second.txt").write_text("second\n")
    _git("add", "-A", cwd=repo)
    _git("commit", "-q", "-m", "the second commit", cwd=repo)
    return repo


def test_the_merged_worktree_keeps_the_history_it_stands_on(
        a_repo_with_two_commits, tmp_path):
    """The merged worktree must see the commits the base stands on.

    ``git log --oneline`` in the merged worktree is what every history-reading
    invariant test asks. A parentless merged commit answers ONE commit; the base
    it was merged onto answers two. The assertion below is the difference, and
    the number two is the repository's own count rather than a constant.
    """
    repo = a_repo_with_two_commits
    head = _git("rev-parse", "HEAD", cwd=repo).strip()
    tree = _git("rev-parse", "HEAD^{tree}", cwd=repo).strip()
    want = len(_git("log", "--format=%H", cwd=repo).split())
    assert want == 2, f"the fixture should hold two commits, not {want}"

    dest = tmp_path / "merged" / "wt"
    dest.parent.mkdir(parents=True)
    rootless = tmp_path / "rootless" / "wt"
    rootless.parent.mkdir(parents=True)
    try:
        landcheck.worktree_of_tree(repo, tree, dest, parent=head)
        got = len(_git("log", "--format=%H", cwd=dest).split())
        # The property the failing invariant actually needs: the base's commits
        # are REACHABLE from the merged worktree. The merged commit sits on top
        # of them, so the count is the base's plus one -- but the count is a
        # symptom, and ancestry is the thing to assert.
        reachable = subprocess.run(
            ["git", "merge-base", "--is-ancestor", head, "HEAD"],
            cwd=dest, capture_output=True, text=True).returncode == 0
        # The same tree and fixture WITHOUT a parent: the only difference is the
        # argument, so the comparison below is the parameter's effect and not
        # the fixture's. This is what makes the assertion a test rather than a
        # restatement of how git works.
        landcheck.worktree_of_tree(repo, tree, rootless)
        without = len(_git("log", "--format=%H", cwd=rootless).split())
        without_reachable = subprocess.run(
            ["git", "merge-base", "--is-ancestor", head, "HEAD"],
            cwd=rootless, capture_output=True, text=True).returncode == 0
    finally:
        for one in (dest, rootless):
            subprocess.run(["git", "worktree", "remove", "--force", str(one)],
                           cwd=repo, capture_output=True, text=True)

    assert without == 1 and not without_reachable, (
        f"with no parent the merged commit must be a root commit holding no "
        f"history, got {without} commit(s) and reachable={without_reachable}; "
        f"the comparison below rests on that"
    )
    assert reachable and got == want + 1, (
        f"the base's own commit is not reachable from the merged worktree "
        f"({got} commit(s) where the base has {want} plus the merged one): the "
        f"merged side then has no history, so every test that reads git log "
        f"answers about a different repository and the difference is reported "
        f"as the bundle's failure"
    )


def test_without_a_parent_the_merged_worktree_is_root(a_repo_with_two_commits,
                                                      tmp_path):
    """The control: the parameter is what carries the history, not the fixture.

    Without ``parent`` the helper still behaves as it did, so this pins the
    DEFAULT rather than the fix -- and it is what makes the test above a test:
    the same fixture, the same call, one argument apart, two different answers.
    """
    repo = a_repo_with_two_commits
    tree = _git("rev-parse", "HEAD^{tree}", cwd=repo).strip()
    want = len(_git("log", "--format=%H", cwd=repo).split())

    dest = tmp_path / "rootless" / "wt"
    dest.parent.mkdir(parents=True)
    try:
        landcheck.worktree_of_tree(repo, tree, dest)
        got = len(_git("log", "--format=%H", cwd=dest).split())
    finally:
        subprocess.run(["git", "worktree", "remove", "--force", str(dest)],
                       cwd=repo, capture_output=True, text=True)

    assert got == 1, (
        f"with no parent the merged commit is a root commit and git log sees "
        f"{got} commit(s) of {want}; that is the behaviour the fix exists for"
    )
