"""A history sweep knows when the history it read is not the project's.

The sweep in ``test_every_control_file_delfin_shipped_still_runs.py`` counts how
many CONTROL templates the repository's git history holds and compares that
with the templates kept beside it.  That comparison is only about the project
when the history IS the project's.

A tree checked out from ``git commit-tree`` is one parentless commit: it is how
the land stage builds the tree it measures -- a bundle merged with current main
-- and ``git log`` in it reports the whole project as a single entry.  Measured
2026-12-07: the sweep found 1 template where the fixtures hold 15, and the
count assertion failed a bundle that touched nothing in this file.  A land gate
that fails on its own checkout teaches a member to distrust it, and the next
member explains a real failure away.

So the sweep names that checkout for what it is.  Two things have to stay true,
and each has its own test below: the truncated checkout is recognised (not
failed), and a repository with REAL history keeps the sweep and its count
assertion -- a guard that skips whenever the sweep looked thin is a guard that
silences the very failure it was written for.
"""

from __future__ import annotations

import subprocess
import sys
from pathlib import Path

import pytest

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO / "tests"))


def _sweep():
    """The sweep module's guard helpers, looked up when a test runs, not at import.

    Resolved late on purpose.  Imported at module level, this file would fail to
    COLLECT against the base -- ``_history_gap`` is not there yet -- and every
    function below would read as "not red on the base" because none of them ran
    at all.  Looked up per test, each one runs and fails for its own reason.
    Where the guard genuinely is absent the test says so plainly instead of
    reporting a check it did not make.
    """
    module = pytest.importorskip(
        "test_every_control_file_delfin_shipped_still_runs",
        reason="the sweep module is not importable here")
    missing = [name for name in ("_commits_in", "_history_gap", "_history_is_truncated")
               if not hasattr(module, name)]
    assert not missing, (
        f"the sweep module has no {missing}: the guard that names a checkout whose "
        "history is not the project's is absent, so a truncated checkout is swept "
        "as if it held the project's history")
    return module


def _git(repo: Path, *args: str) -> None:
    subprocess.run(["git", *args], cwd=repo, capture_output=True, text=True,
                   timeout=120, check=True)


def _a_repository(tmp_path: Path, commits: int) -> Path:
    """A throwaway repository with ``commits`` commits, the first parentless."""
    tmp_path.mkdir(parents=True, exist_ok=True)
    _git(tmp_path, "init", "-q", ".")
    for n in range(commits):
        (tmp_path / f"note_{n}.txt").write_text(f"{n}\n", encoding="utf-8")
        _git(tmp_path, "add", "-A")
        subprocess.run(["git", "-c", "user.name=t", "-c", "user.email=t@invalid",
                        "commit", "-qm", f"commit {n}"], cwd=tmp_path,
                       capture_output=True, text=True, timeout=120, check=True)
    return tmp_path


def test_one_parentless_commit_is_named_as_a_truncated_history(tmp_path):
    """The land stage's checkout is one parentless commit, and is skipped.

    This is the shape the gate measures: ``git merge-tree`` writes a tree, and
    ``git commit-tree`` makes it a commit with no parent.  ``git rev-list
    --count HEAD`` there is 1, and a sweep of it is not a sweep of the project.
    """
    repo = _a_repository(tmp_path, commits=1)
    sweep = _sweep()

    assert sweep._commits_in(repo) == 1
    assert sweep._history_is_truncated(repo), (
        "a single parentless commit was treated as the project's history, so "
        "the sweep's count assertion would report the checkout as a defect")


def test_a_repository_with_real_history_is_swept_not_skipped(tmp_path):
    """Two commits are history, and the guard must not reach for the skip.

    The failure this test exists for: a guard written as "skip when the sweep
    found little" would also skip a checkout whose history is real and whose
    sweep is BROKEN.  ``<= 1`` is what keeps the count assertion alive.
    """
    repo = _a_repository(tmp_path, commits=2)
    sweep = _sweep()

    assert sweep._commits_in(repo) == 2
    assert not sweep._history_is_truncated(repo), (
        "a repository with two commits was called truncated, so a real sweep "
        "would be skipped and its count assertion would never run")


def test_a_directory_that_is_no_repository_is_not_measured(tmp_path):
    """No repository at all is "0", which the sweep already skips on.

    ``_commits_in`` answers 0 rather than raising when git cannot read the
    directory, so a checkout without history stays the case the sweep's
    existing skip names instead of becoming an error in a guard.
    """
    sweep = _sweep()
    assert sweep._commits_in(tmp_path) == 0
    assert not sweep._history_is_truncated(tmp_path), (
        "a directory with no repository was called a truncated history, so an "
        "unreadable checkout would pass the sweep silently instead of skipping "
        "it explicitly")


def test_a_shallow_clone_is_named_shallow_not_parentless(tmp_path):
    """A shallow clone's boundary commit also has no parent -- git says which.

    ``--depth 1`` leaves ``git rev-list --count HEAD`` at 1 AND a boundary
    commit that reports no parent, so counting parents would call a shallow
    clone a parentless checkout: both are "the project's history is not here",
    and both are skipped, but the sweep must name which one a person has.
    Git's own ``--is-shallow-repository`` is what tells them apart.
    """
    src = _a_repository(tmp_path / "src", commits=3)
    clone = tmp_path / "shallow"
    subprocess.run(["git", "clone", "-q", "--depth", "1", f"file://{src}", str(clone)],
                   capture_output=True, text=True, timeout=180, check=True)
    sweep = _sweep()

    assert sweep._commits_in(clone) == 1, "the clone did not come out shallow"
    assert sweep._history_gap(clone) == "shallow", (
        "a shallow clone was not named shallow, so a person would be told their "
        "checkout was built by the gate when it was cloned with a depth")
    assert sweep._history_is_truncated(clone)

