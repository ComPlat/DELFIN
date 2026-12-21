"""A nested repository is never moved as a "copy of the tree".

The w286 defect: a member left a LINKED WORKTREE inside its own tree
(`.worktree-a1`, the same shape `tests/test_a_nested_worktree_in_a_member_tree_is_held.py`
holds). The scan half answers it as a nested repository, but `_is_a_copy_of_the_tree`
also said YES -- a worktree is a checkout of the same repository, so it carries the
repository's top-level names -- and `_move_tree_copies` moved it under
`scratch/moved-out-of-the-tree/`, emptied ``loose`` and let the member be marked
final with a second repository nested in its tree.

The fix: a path the scan half confirms a repository is never a copy candidate.
Measured 2026-12-10: `_is_a_copy_of_the_tree(repo, ".worktree-a1") == True` on the
unfixed tree, and the mover answered ``moved: ['.worktree-a1']``.
"""

import subprocess
import tempfile
from pathlib import Path

from delfin.agent.swarm import stages


def _repo_with_nested_worktree() -> tuple[Path, str]:
    """A repository with one commit, a nested linked worktree, and the
    ignore rules the w166 field case carries."""
    tmp = tempfile.mkdtemp()
    repo = Path(tmp) / "repo"
    repo.mkdir()

    def git(*a, cwd=None):
        subprocess.run(["git", *a], cwd=cwd or repo, check=True,
                       capture_output=True)

    git("init", "-b", "main")
    (repo / "f.txt").write_text("x")
    (repo / "g.txt").write_text("y")
    subprocess.run(["git", "add", "."], cwd=repo, check=True)
    subprocess.run(["git", "-c", "user.name=t", "-c", "user.email=t@example.org", "commit", "-qm", "init"], cwd=repo, check=True)
    base = subprocess.run(["git", "rev-parse", "main"], cwd=repo,
                          capture_output=True, text=True).stdout.strip()
    git("worktree", "add", "-q", "-b", "nested-a1", ".worktree-a1")
    (repo / ".gitignore").write_text("scratch/\n.worktree-*/\n")
    subprocess.run(["git", "add", ".gitignore"], cwd=repo, check=True)
    subprocess.run(["git", "-c", "user.name=t", "-c", "user.email=t@example.org", "commit", "-qm", "ignore"], cwd=repo, check=True)
    return repo, base


def test_a_nested_worktree_is_never_moved_as_a_tree_copy():
    repo, base = _repo_with_nested_worktree()
    # The scan half holds the nested repository -- this is the premise.
    loose = stages.uncommitted(repo, base)
    assert ".worktree-a1/" in loose, loose
    # The mover moves NOTHING and keeps the path as work, so the hold can fire.
    kept, moved = stages._move_tree_copies("r1", "p1-a1", repo, loose, base)
    assert moved == [], moved
    assert kept == loose, kept
    # The nested repository is still on disk: never deleted, never relocated.
    assert (repo / ".worktree-a1" / ".git").exists()


def test_a_real_tree_copy_is_still_moved(tmp_path, monkeypatch):
    """The control: the w166 shape (a plain copy, no .git) is still moved."""
    tmp = tempfile.mkdtemp()
    repo = Path(tmp) / "repo"
    repo.mkdir()

    def git(*a, cwd=None):
        subprocess.run(["git", *a], cwd=cwd or repo, check=True,
                       capture_output=True)

    git("init", "-b", "main")
    (repo / "f.txt").write_text("x")
    (repo / "g.txt").write_text("y")
    subprocess.run(["git", "add", "."], cwd=repo, check=True)
    subprocess.run(["git", "-c", "user.name=t", "-c", "user.email=t@example.org", "commit", "-qm", "init"], cwd=repo, check=True)
    base = subprocess.run(["git", "rev-parse", "main"], cwd=repo,
                          capture_output=True, text=True).stdout.strip()
    # A plain copy of the tree: no .git, so no nested repository.
    copy = repo / ".green-1"
    copy.mkdir()
    (copy / "f.txt").write_text("x")
    (copy / "g.txt").write_text("y")
    (repo / ".gitignore").write_text("scratch/\n.worktree-*/\n.green-*/\n")
    subprocess.run(["git", "add", ".gitignore"], cwd=repo, check=True)
    subprocess.run(["git", "-c", "user.name=t", "-c", "user.email=t@example.org", "commit", "-qm", "ignore"], cwd=repo, check=True)

    loose = ["f.txt", "g.txt"]
    # wave.record resolves the run dir through wave.settings()["waves_root"];
    # point it at a throwaway root -- the move is the claim under test, not
    # the bookkeeping.
    import delfin.agent.swarm.wave as wave
    root = str(tmp_path / "waves")
    (Path(root) / "r1").mkdir(parents=True)
    # monkeypatch, not an assignment: a bare ``wave.settings = ...`` outlives
    # this test and every later wave test then reads a one-key settings dict.
    monkeypatch.setattr(wave, "settings", lambda: {"waves_root": root})
    kept, moved = stages._move_tree_copies("r1", "p1-a1", repo,
                                           [".green-1/", *loose], base)
    assert moved == [".green-1"], moved
    assert ".green-1" not in kept
