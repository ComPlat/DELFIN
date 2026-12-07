"""A removal may not destroy a file no commit holds, and may not reach a row
the plan did not name.

WHAT THIS PROTECTS. Two independent reviews of the sprawl rework reproduced
these on the draft. Both are the same defect shape: the rule that decided a
row was safe is asked in one place and the removal happens in another, and
what the second place cannot see it deletes.

* ``git status --porcelain`` does not list **ignored** files, so a worktree
  holding ``results/energy.out`` under a gitignored ``results/`` read as clean
  and ``git worktree remove`` deleted the file. Git exits 0 and says nothing.
  There is no undo for that file: it was never in a commit.
* ``git worktree prune --expire=now`` is repository-wide. Removing one row whose
  directory was gone therefore also dropped the admin entry of a worktree the
  plan never named.

Measured on the untouched tree (git 2.43.0, ``scratch/probe_git_behaviour.py``):
porcelain is ``''`` while ``--ignored`` says ``'!! results/'``; the ``remove``
exits 0 and the file is gone; a targeted ``remove`` of a directory-less entry
leaves a second such entry's admin directory in place, so the prune call was
never needed.

EVERY TEST DRIVES THE PRODUCT FUNCTION -- ``branch_cleanup.candidates`` and
``branch_cleanup.delete``, which the dashboard's Clean up view and
``delfin-dev sprawl`` both call -- and reads the repository back with git.

Universal: the repository is planted in ``tmp_path``; no network, no ``gh``.
"""

from __future__ import annotations

import json
import os
import shutil
import subprocess
import time
from pathlib import Path

import pytest

from delfin.dashboard import branch_cleanup as BC

_ENV = {**os.environ, "GIT_CONFIG_GLOBAL": os.devnull,
        "GIT_CONFIG_SYSTEM": os.devnull,
        # Everything the fixture writes is old, so the age rule cannot be what
        # keeps or offers a row: the rule under test is the only one left.
        "GIT_AUTHOR_DATE": "2020-01-01T00:00:00 +0000",
        "GIT_COMMITTER_DATE": "2020-01-01T00:00:00 +0000"}


def _git(cwd, *args, check=True) -> str:
    out = subprocess.run(
        ["git", "-c", "user.email=t@t", "-c", "user.name=t", *args],
        cwd=str(cwd), env=_ENV, check=check, capture_output=True, text=True)
    return out.stdout.strip()


def _commit(cwd, name) -> str:
    (cwd / name).write_text(name + "\n")
    _git(cwd, "add", name)
    _git(cwd, "commit", "-q", "-m", name)
    return _git(cwd, "rev-parse", "HEAD")


@pytest.fixture
def repo(tmp_path, monkeypatch):
    """A checkout whose ``main`` is also its ``origin/main``, aged out."""
    monkeypatch.setenv("HOME", str(tmp_path / "home"))
    (tmp_path / "home").mkdir()
    co = tmp_path / "checkout"
    co.mkdir()
    _git(co, "init", "-q", "-b", "main", ".")
    _commit(co, "base.txt")
    (co / ".gitignore").write_text("results/\n")
    _git(co, "add", ".gitignore")
    _git(co, "commit", "-q", "-m", "ignore results/")
    _git(co, "remote", "add", "origin", str(co))
    _git(co, "update-ref", "refs/remotes/origin/main", _git(co, "rev-parse", "main"))
    return co


def _merged_worktree(repo, path, branch):
    """A worktree on *branch*, merged into ``origin/main`` and clean."""
    _git(repo, "worktree", "add", "-q", str(path), "-b", branch)
    _commit(path, f"{branch}.txt")
    _git(repo, "merge", "-q", "--no-ff", "-m", f"merge {branch}", branch)
    _git(repo, "update-ref", "refs/remotes/origin/main", _git(repo, "rev-parse", "main"))
    return path


def _admin_entries(repo) -> set[str]:
    common = _git(repo, "rev-parse", "--path-format=absolute", "--git-common-dir")
    root = os.path.join(common, "worktrees")
    return set(os.listdir(root)) if os.path.isdir(root) else set()


def _listed(repo) -> set[str]:
    raw = _git(repo, "worktree", "list", "--porcelain")
    return {line.split(" ", 1)[1] for line in raw.splitlines()
            if line.startswith("worktree ")}


def _ignore_state(path) -> None:
    """Make ``.delfin/`` invisible to ``git status`` in the fixture.

    The hold records live under it. Without this the tree is untracked-dirty in
    name only, and "kept" would come from the dirty rule rather than from the
    hold the test is about.
    """
    exclude = Path(_git(path, "rev-parse", "--git-path", "info/exclude"))
    exclude.parent.mkdir(parents=True, exist_ok=True)
    exclude.write_text((exclude.read_text() if exclude.exists() else "")
                       + "\n.delfin/\n")


def _write_session_sidecar(path) -> None:
    """The record ``session_worktree.write_worktree_sidecar`` writes.

    Written here field for field (path, host, the owning pid and its start
    time) rather than by calling the writer, so the test does not depend on a
    ``SessionWorktreeInfo`` shape it would then have to keep in step.
    """
    from delfin.agent import proc_identity
    _ignore_state(path)
    side = Path(path) / ".delfin" / "session_worktree.json"
    side.parent.mkdir(parents=True, exist_ok=True)
    side.write_text(json.dumps({
        "path": str(path),
        "pid": os.getpid(),
        "proc_start": proc_identity.process_start(os.getpid()),
        "host": proc_identity.socket.gethostname(),
    }))


def _write_job_registry(path) -> None:
    """One live background job whose registered cwd is *path*."""
    from delfin.agent import bash_jobs
    _ignore_state(path)
    registry = Path(bash_jobs._registry_path(path))
    registry.parent.mkdir(parents=True, exist_ok=True)
    machine = bash_jobs.this_machine()
    registry.write_text(json.dumps({"jobs": {"job-1": {
        "pid": os.getpid(),
        "command": "sleep 600",
        "cwd": str(path),
        "started_at": time.time(),
        "host": machine["host"],
        "boot_id": machine["boot_id"],
        "wall_timeout": 3600,
    }}}))


# ---------------------------------------------------------------------------
# Item 1: a file no commit holds is not "clean"
# ---------------------------------------------------------------------------

def test_a_worktree_holding_only_an_ignored_file_is_kept_and_refused(repo,
                                                                    tmp_path):
    """The ignored file is the only thing standing between the row and git.

    FALSIFIED by the untouched tree in two ways, both asserted here: the row is
    offered (so the plan would name it) and ``delete`` removes it, and the file
    is gone afterwards with nothing in the undo log that brings it back.
    """
    wt = _merged_worktree(repo, tmp_path / "wt-ignored", "feat-ignored")
    (wt / "results").mkdir()
    (wt / "results" / "energy.out").write_text("-76.0\n")

    cands, kept = BC.candidates(repo, gh=None)
    paths = {c.path for c in cands if c.kind == "worktree"}
    assert str(wt) not in paths, (
        "a worktree holding an ignored file was offered for deletion")
    why = {k.name: k.why for k in kept}[str(wt)]
    assert "ignored" in why, why
    assert "results/" in why, (
        "the reason must name what would be lost, not just that something "
        f"would be: {why!r}")

    # The refusal is the second half: a caller that hands the row over anyway
    # (a stale plan, a direct call) must not get it removed either.
    report = BC.delete(repo, [BC.Candidate("worktree", str(wt),
                                           _git(wt, "rev-parse", "HEAD"),
                                           "handed over by a stale plan",
                                           path=str(wt), branch="feat-ignored")])
    assert not report.deleted
    assert report.skipped and "ignored" in report.skipped[0][1], report.skipped
    assert (wt / "results" / "energy.out").read_text() == "-76.0\n"


def test_a_worktree_whose_ignored_files_are_only_git_internals_stays_clean(repo,
                                                                          tmp_path):
    """The control that keeps the new rule from swallowing every worktree.

    A linked worktree carries a ``.git`` *file* pointing at its admin
    directory, and nothing else ignored. If the rule read "any ignored entry at
    all", this row would be kept and the Clean up view would offer nothing.
    """
    wt = _merged_worktree(repo, tmp_path / "wt-plain", "feat-plain")

    cands, kept = BC.candidates(repo, gh=None)
    assert str(wt) in {c.path for c in cands if c.kind == "worktree"}, (
        f"a clean worktree was kept: "
        f"{ {k.name: k.why for k in kept}.get(str(wt))!r}")


# ---------------------------------------------------------------------------
# Item 2: a removal reaches only the row it names
# ---------------------------------------------------------------------------

def test_removing_one_lost_worktree_leaves_the_others_admin_entry(repo,
                                                                  tmp_path):
    """Two entries whose directories are gone; only one is planned.

    FALSIFIED by ``git worktree prune --expire=now``: it drops every prunable
    entry, so the unplanned one disappears from ``git worktree list`` too.
    """
    planned = tmp_path / "wt-planned"
    unplanned = tmp_path / "wt-unplanned"
    for path in (planned, unplanned):
        _git(repo, "worktree", "add", "-q", "--detach", str(path), "main")
        shutil.rmtree(path)

    cands, _ = BC.candidates(repo, gh=None)
    row = next(c for c in cands if c.path == str(planned))
    report = BC.delete(repo, [row])

    assert [d["name"] for d in report.deleted] == [str(planned)]
    assert str(planned) not in _listed(repo)
    assert str(unplanned) in _listed(repo), (
        "an entry the plan never named was pruned with the one it did")
    assert "wt-unplanned" in _admin_entries(repo)


# ---------------------------------------------------------------------------
# Item 3: the re-check at deletion asks everything the listing asked
# ---------------------------------------------------------------------------

def test_a_worktree_that_moved_since_the_listing_is_refused(repo, tmp_path):
    """A new commit on the branch after the listing, handed over as listed.

    FALSIFIED by comparing the sha only for detached worktrees: a branch
    worktree was re-checked for "still merged" alone, and a commit pushed onto
    the branch after the merge is not in ``origin/main``, so a row that moved
    was removed with work on it.
    """
    wt = _merged_worktree(repo, tmp_path / "wt-moved", "feat-moved")
    cands, _ = BC.candidates(repo, gh=None)
    row = next(c for c in cands if c.path == str(wt))

    _commit(wt, "after-the-listing.txt")   # the branch moves under the plan

    report = BC.delete(repo, [row])
    assert not report.deleted, report.deleted
    assert _git(wt, "rev-parse", "HEAD") != row.sha
    assert wt.exists() and (wt / "after-the-listing.txt").exists()


def _handed_over(path, branch) -> "BC.Candidate":
    """The Candidate a stale plan row rebuilds into: the facts, no re-reading."""
    return BC.Candidate("worktree", str(path), _git(path, "rev-parse", "HEAD"),
                        "handed over by a stale plan", path=str(path),
                        branch=branch)


def test_a_worktree_a_session_owns_is_refused_when_handed_to_delete(repo,
                                                                    tmp_path):
    """The hold the report applies is applied again at deletion.

    FALSIFIED by a ``delete`` that asks ``in_use`` only: the session sidecar is
    not a process, so nothing appears to be running in the tree and the row was
    removed under the session that owns it.
    """
    wt = _merged_worktree(repo, tmp_path / "wt-session", "feat-session")
    _write_session_sidecar(wt)

    # The report agrees it is held (asserted by the sprawl suite too); this
    # test is about the second question, at deletion.
    sidecar = wt / ".delfin" / "session_worktree.json"
    assert sidecar.is_file(), "the fixture did not write the real sidecar"

    report = BC.delete(repo, [_handed_over(wt, "feat-session")])
    assert not report.deleted, report.deleted
    assert report.skipped and "agent session" in report.skipped[0][1], (
        report.skipped)
    assert wt.exists()


def test_a_worktree_a_running_job_owns_is_refused_when_handed_to_delete(repo,
                                                                        tmp_path):
    """Same second question, for the background-job registry.

    FALSIFIED by a ``delete`` that asks ``in_use`` only: the job's process is
    this test process, whose working directory is the test runner's, not the
    worktree -- exactly the case ``jobs_holding_worktree`` exists to catch.
    """
    wt = _merged_worktree(repo, tmp_path / "wt-job", "feat-job")
    _write_job_registry(wt)

    report = BC.delete(repo, [_handed_over(wt, "feat-job")])
    assert not report.deleted, report.deleted
    assert report.skipped and "background job" in report.skipped[0][1], (
        report.skipped)
    assert wt.exists()
