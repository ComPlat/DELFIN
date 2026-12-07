"""The merged worktree shows the repository's HISTORY, not a one-commit project.

A land-test checks out the bundle merged with current main and runs the suites
that consume it there. Those suites include the repository's own invariants,
and several of them read HISTORY: ``test_every_control_file_delfin_shipped_
still_runs`` walks ``git log -- delfin/define.py`` and requires at least as many
distinct shipped templates as there are fixtures on disk.

The merged worktree was checked out from a throwaway commit with NO parent. Its
tree was right -- byte-identical to the branch's -- and its log was a single
commit, so the history invariant failed there and nowhere else. Measured on the
w186 bundle: ``assert 1 >= 15`` (1 revision of ``delfin/define.py`` where the
branch's checkout sees 121), reported as "fails only once merged with current
main" -- the one direction this gate must never get wrong, because it blames a
bundle for a difference the harness created.
"""

from __future__ import annotations

import pytest

from delfin.agent import safe_git
from delfin.agent.swarm import landcheck


def _git(repo, *args) -> str:
    out = safe_git.run(list(args), str(repo), text=True, timeout=120)
    assert out.returncode == 0, out.stderr
    return (out.stdout or "").strip()


@pytest.fixture
def repo(tmp_path):
    """A repository with a real history: three commits touching one file."""
    root = tmp_path / "repo"
    root.mkdir()
    _git(root, "init", "-q", "-b", "main", ".")
    for n, body in enumerate(("first", "second", "third"), start=1):
        (root / "history.txt").write_text(body + "\n", encoding="utf-8")
        _git(root, "add", "history.txt")
        env = {"GIT_AUTHOR_NAME": "t", "GIT_AUTHOR_EMAIL": "t@invalid",
               "GIT_COMMITTER_NAME": "t", "GIT_COMMITTER_EMAIL": "t@invalid",
               "GIT_AUTHOR_DATE": f"2026-01-0{n}T00:00:00 +0000",
               "GIT_COMMITTER_DATE": f"2026-01-0{n}T00:00:00 +0000"}
        made = safe_git.run(["commit", "-m", body], str(root), text=True,
                            timeout=120, env=env)
        assert made.returncode == 0, made.stderr
    return root


def _tree_of(repo, rev="HEAD") -> str:
    return _git(repo, "rev-parse", f"{rev}^{{tree}}")


def test_a_merged_commit_whose_tree_is_the_branch_exposes_the_whole_history(repo):
    """The decisive line: the commit built for the merged tree carries parents.

    The tree is the branch's own tree, so the ONLY difference between the two
    commits below is whether a parent was named -- which is exactly the defect.
    """
    head = _git(repo, "rev-parse", "HEAD")
    tree = _tree_of(repo, head)

    parented = landcheck.commit_of_tree(repo, tree, (head,))
    parentless = _git(repo, "commit-tree", tree, "-m", "no parents")

    assert _tree_of(repo, parented) == tree == _tree_of(repo, parentless), \
        "both commits carry the same tree, so the tree is not what differs"

    seen = _git(repo, "log", "--format=%H", parented, "--", "history.txt").split()
    assert len(seen) == 3, (
        "the merged worktree must see the repository's three revisions of the "
        f"file, not {len(seen)}: a land-test that shows one commit runs the "
        "history invariants against a one-commit project")

    # The control case, and it is the defect itself: the same tree committed
    # with no parent shows ONE revision. Without this line the assertion above
    # would pass for a reason other than the parents (a test that cannot fail).
    alone = _git(repo, "log", "--format=%H", parentless, "--", "history.txt").split()
    assert len(alone) == 1, "a parentless commit is a one-commit repository"


def test_the_merged_worktree_is_built_with_the_branch_and_the_base(repo):
    """``_merged_parents`` names both commits, and never guesses at a ref."""
    head = _git(repo, "rev-parse", "HEAD")
    base = _git(repo, "rev-parse", "HEAD~1")
    result = {"head": head, "merged": {"base_sha": base}}
    specs = landcheck._merged_parents(result)

    # Both commits are named, in the order ``commit-tree`` takes them; a spec
    # that is empty is skipped by ``commit_of_tree`` rather than passed to git
    # as a revision.
    assert specs == (base, head)

    # A base that did not resolve (the refresh failed) leaves an empty spec in
    # place of the base, and only the bundle's HEAD survives.
    assert landcheck._merged_parents({"head": head, "merged": {"base_sha": ""}}) == ("", head)


def test_a_tree_that_does_not_merge_is_not_silently_a_commit(repo):
    """A failing ``commit-tree`` raises; it never returns an empty oid.

    Fail closed: an empty commit id would be checked out as a worktree at some
    other revision (or not at all), and the run would measure a tree nobody
    asked about.
    """
    with pytest.raises(RuntimeError):
        landcheck.commit_of_tree(repo, "0" * 40, (_git(repo, "rev-parse", "HEAD"),))
