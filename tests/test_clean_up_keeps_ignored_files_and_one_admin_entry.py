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

Measured on the untouched tree (git 2.43.0, a planted repository):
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


def _age_entry(repo, path) -> None:
    """Date the ``.git/worktrees/<name>`` entry of *path* back to 2020.

    A worktree whose directory is gone is offered only once its entry is
    older than the window (``branch_cleanup.vanished_refusal``): a tree moved
    with ``mv`` looks gone too.
    """
    common = _git(repo, "rev-parse", "--path-format=absolute", "--git-common-dir")
    want = os.path.realpath(str(path))
    old = 1577836800.0                       # 2020-01-01, the fixture's date
    for entry in Path(common, "worktrees").iterdir():
        gitdir = entry / "gitdir"
        if gitdir.is_file() and os.path.realpath(
                os.path.dirname(gitdir.read_text().strip())) == want:
            for item in [*entry.rglob("*"), entry]:
                os.utime(item, (old, old))
            return
    raise AssertionError(f"no worktree entry names {path}")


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
        _age_entry(repo, path)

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

    A PIN, green on main as well: ``branch_cleanup.delete`` already compared
    the sha of every worktree whose directory exists. The defect lived in the
    draft's own re-check in ``sprawl``, which this bundle deletes in favour of
    ``delete``; the test keeps the check ``sprawl --apply`` now relies on.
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


# ---------------------------------------------------------------------------
# The ignored-file rule: what it may skip, and what it does when it cannot ask
# ---------------------------------------------------------------------------

def test_a_worktree_a_suite_ran_in_stays_removable(repo, tmp_path):
    """Caches a tool rebuilds are not work, wherever in the tree they sit.

    ``git status --untracked-files=all`` names the FILES inside an ignored
    directory (``.pytest_cache/v/cache/nodeids``), not the directory. A rule
    that compares only the last path component against the cache names
    therefore sees ``nodeids`` and ``index.js`` and keeps the tree for ever --
    every worktree a test suite ran in, which is the case the exclusion list
    exists for.

    FALSIFIED on the lander's head (basename matching): the row is kept with
    "it holds ignored files no commit records: .pytest_cache/...". On main
    this is green because main has no ignored-file rule at all; it is the
    control that the new rule does not swallow every used worktree.
    """
    (repo / ".gitignore").write_text(
        "results/\n.pytest_cache/\nnode_modules/\n__pycache__/\n")
    _git(repo, "add", ".gitignore")
    _git(repo, "commit", "-q", "-m", "ignore the caches")
    _git(repo, "update-ref", "refs/remotes/origin/main",
         _git(repo, "rev-parse", "main"))
    wt = _merged_worktree(repo, tmp_path / "wt-suite", "feat-suite")
    for rel in (".pytest_cache/v/cache/nodeids", ".pytest_cache/CACHEDIR.TAG",
                "node_modules/pkg/index.js", "pkg/__pycache__/m.cpython-311.pyc"):
        (wt / rel).parent.mkdir(parents=True, exist_ok=True)
        (wt / rel).write_text("derived\n")
    assert "!! .pytest_cache/v/cache/nodeids" in _git(
        wt, "status", "--porcelain", "--ignored", "--untracked-files=all"), (
        "the fixture did not plant an ignored cache file")

    cands, kept = BC.candidates(repo, gh=None)
    assert str(wt) in {c.path for c in cands if c.kind == "worktree"}, (
        "a worktree holding only rebuildable caches was kept: "
        f"{ {k.name: k.why for k in kept}.get(str(wt))!r}")


def test_a_cache_name_does_not_excuse_a_result_inside_it(repo, tmp_path):
    """The other side of the rule above: a result file is work even when a
    directory ABOVE it is not a cache and the file merely sits next to one.

    ``results/run1/energy.out`` beside ``results/run1/__pycache__/`` must
    still keep the tree, and the cache beside it must not be named.

    A CONTROL, green before and after the path-component fix: it fails for a
    fix that skips an entry when a cache name appears anywhere in its string,
    or one that drops the whole ``results/`` subtree with its cache.
    """
    (repo / ".gitignore").write_text("results/\n__pycache__/\n")
    _git(repo, "add", ".gitignore")
    _git(repo, "commit", "-q", "-m", "ignore results and caches")
    _git(repo, "update-ref", "refs/remotes/origin/main",
         _git(repo, "rev-parse", "main"))
    wt = _merged_worktree(repo, tmp_path / "wt-mixed", "feat-mixed")
    (wt / "results" / "run1" / "__pycache__").mkdir(parents=True)
    (wt / "results" / "run1" / "__pycache__" / "x.pyc").write_text("c")
    (wt / "results" / "run1" / "energy.out").write_text("-76.0\n")

    cands, kept = BC.candidates(repo, gh=None)
    assert str(wt) not in {c.path for c in cands if c.kind == "worktree"}
    why = {k.name: k.why for k in kept}[str(wt)]
    assert "results/run1/energy.out" in why, why
    assert "x.pyc" not in why, why


def test_a_failed_ignored_listing_refuses_instead_of_reading_clean(
        repo, tmp_path, monkeypatch):
    """A guard that cannot run refuses; it never reports "nothing ignored".

    The ignored listing is a git call like any other, and git can time out
    (a results tree of a million files), be refused by ``safe_git``, or fail.
    ``branch_list._out`` turns every such failure into ``""``, and ``""``
    read as "no ignored files" hands the tree to ``git worktree remove`` --
    which deletes ignored files without a word. Only the ``--ignored`` call is
    made to fail here; every other git call is real.

    FALSIFIED on the lander's head: the row is offered, ``delete`` removes
    it, and ``results/energy.out`` is gone.
    """
    from delfin.dashboard import branch_list as BL

    wt = _merged_worktree(repo, tmp_path / "wt-unlisted", "feat-unlisted")
    (wt / "results").mkdir()
    (wt / "results" / "energy.out").write_text("-76.0\n")

    real = BL._git

    def git_whose_ignored_listing_times_out(cwd, *args, **kw):
        if "--ignored" in args:
            return subprocess.CompletedProcess(
                ["git", *args], 124, "", "git status did not finish within 30 s")
        return real(cwd, *args, **kw)

    monkeypatch.setattr(BL, "_git", git_whose_ignored_listing_times_out)

    cands, kept = BC.candidates(repo, gh=None)
    assert str(wt) not in {c.path for c in cands if c.kind == "worktree"}, (
        "a worktree whose ignored files could not be listed was offered")
    why = {k.name: k.why for k in kept}[str(wt)]
    assert "could not be listed" in why and "did not finish" in why, why

    report = BC.delete(repo, [_handed_over(wt, "feat-unlisted")])
    assert not report.deleted, report.deleted
    assert report.skipped and "could not be listed" in report.skipped[0][1], (
        report.skipped)
    assert (wt / "results" / "energy.out").read_text() == "-76.0\n"


def test_a_row_called_prunable_whose_directory_exists_is_fully_rechecked(
        repo, tmp_path):
    """``prunable`` is a fact about the tree NOW, not a field a caller sends.

    A plan row written while a directory was missing, or edited by hand, can
    carry ``prunable: true`` for a tree that exists. Taking the per-entry
    ``worktree remove`` on that word skipped the sha, the holds and the
    ignored-file rule, and git's own clean check does not protect ignored
    files. FALSIFIED on the lander's head: the tree is removed and the
    ignored ``results/energy.out`` with it.
    """
    wt = _merged_worktree(repo, tmp_path / "wt-claimed", "feat-claimed")
    (wt / "results").mkdir()
    (wt / "results" / "energy.out").write_text("-76.0\n")

    row = BC.Candidate("worktree", str(wt), _git(wt, "rev-parse", "HEAD"),
                       "a plan row that says its directory is gone",
                       path=str(wt), branch="feat-claimed", prunable=True)
    report = BC.delete(repo, [row])
    assert not report.deleted, report.deleted
    assert report.skipped and "ignored" in report.skipped[0][1], report.skipped
    assert (wt / "results" / "energy.out").read_text() == "-76.0\n"


def test_the_service_listing_carries_the_reason_a_row_was_kept(repo, tmp_path,
                                                              monkeypatch):
    """``branch_ops.cleanup_candidates`` is the listing the service (and so the
    phone) and ``/branch cleanup`` read, and it must survive a kept row.

    It read ``Kept.reason``, a field ``Kept`` never had (it is ``why``), so
    the first kept row raised ``AttributeError`` and the whole listing failed.
    Pre-existing on main, but this bundle keeps more rows (ignored files, a
    branch whose worktree stays), so the crash would meet more repositories.
    FALSIFIED on main and on the lander's head: AttributeError.
    """
    from delfin.agent import branch_ops
    from delfin.dashboard import branch_list as BL

    monkeypatch.setenv(BL.GH_ENV, "off")      # offline: no pull-request query
    wt = _merged_worktree(repo, tmp_path / "wt-listed", "feat-listed")
    (wt / "results").mkdir()
    (wt / "results" / "energy.out").write_text("-76.0\n")

    cands, kept = branch_ops.cleanup_candidates(repo)
    assert str(wt) not in {c["path"] for c in cands}
    reasons = {k["name"]: k["reason"] for k in kept}
    assert "results/energy.out" in reasons[str(wt)], reasons


# ---------------------------------------------------------------------------
# Review round 2026-12-08: delete asks the commit again; one test worktree
# removal touches one entry
# ---------------------------------------------------------------------------

def test_a_detached_tree_whose_commit_left_every_ref_is_refused_by_delete(
        repo, tmp_path):
    """The dashboard's own path: listed while ``main`` held the commit.

    ``candidates`` offered the tree ("detached at a commit origin/main
    contains"); ``main`` and ``origin/main`` then rewound by one commit.
    Removing the tree now removes its reflog, the last thing naming that
    commit.

    FALSIFIED on the review head: ``delete`` did not ask "commits on no
    branch" again and removed the tree.
    """
    _commit(repo, "tip.txt")
    _git(repo, "update-ref", "refs/remotes/origin/main", _git(repo, "rev-parse", "main"))
    wt = tmp_path / "wt-at-tip"
    _git(repo, "worktree", "add", "-q", "--detach", str(wt), "main")
    cands, _ = BC.candidates(repo, gh=None)
    row = next(c for c in cands if c.path == str(wt))

    _git(repo, "reset", "-q", "--hard", "HEAD~1")
    _git(repo, "update-ref", "refs/remotes/origin/main", _git(repo, "rev-parse", "main"))

    report = BC.delete(repo, [row])
    assert not report.deleted, report.deleted
    assert wt.exists()
    assert "on no branch" in report.skipped[0][1], report.skipped


def test_a_vanished_entry_handed_to_delete_is_asked_again(repo, tmp_path):
    """A row naming a gone directory, built by hand: delete asks the ref.

    FALSIFIED on the review head: every row whose directory was missing went
    straight to ``worktree remove``, and the detached tree's own commit was
    then on no ref.
    """
    wt = tmp_path / "wt-moved"
    _git(repo, "worktree", "add", "-q", "--detach", str(wt), "main")
    sha = _commit(wt, "lonely.txt")
    os.rename(wt, tmp_path / "elsewhere")
    _age_entry(repo, wt)

    row = BC.Candidate("worktree", str(wt), sha, "its directory is gone",
                       path=str(wt), prunable=True)
    report = BC.delete(repo, [row])
    assert not report.deleted, report.deleted
    assert str(wt) in _listed(repo)
    assert "on no branch" in report.skipped[0][1], report.skipped


def test_removing_a_test_worktree_leaves_every_other_entry(repo, tmp_path):
    """``branch_ops.remove_test_worktree`` reaches only the tree it names.

    FALSIFIED on the review head: after the removal it ran a repository-wide
    ``git worktree prune --expire=now``, which dropped the entry of a tree
    nobody named -- one moved away, whose commit then had no ref.
    """
    from delfin.agent import branch_ops

    test_wt = tmp_path / "wt-test"
    _git(repo, "worktree", "add", "-q", "--detach", str(test_wt), "main")
    moved = tmp_path / "wt-moved-away"
    _git(repo, "worktree", "add", "-q", "--detach", str(moved), "main")
    _commit(moved, "lonely.txt")
    os.rename(moved, tmp_path / "somewhere-else")

    assert branch_ops.remove_test_worktree(repo, test_wt) is True
    assert not test_wt.exists()
    assert str(test_wt) not in _listed(repo)
    assert str(moved) in _listed(repo), (
        "removing one test worktree pruned an entry nobody named")
