"""The worktree lock/unlock decisions, called directly.

``wave._launch`` locks a member worktree and ``wave._worktree_back`` unlocks
it before a re-add; the decision lives in ``delfin/agent/swarm/wtlock.py``.
The mutation gate draws a mutant from a DECISIVE changed line -- an ``if``
condition, a ``bool`` return -- and judges it by the tests the bundle adds. A
bare ``try/except/pass`` carries no such line, so these tests call the two
helpers DIRECTLY (real git, temporary directories, no model, no network) and
assert the exact outcome each guard decides. Each test is red on the base by
absence: the module did not exist there.

Every host seam is pinned (git identity via env, a temporary repo): no live
repository state, no host cage, no network, no skip that hides the claim.
"""
from __future__ import annotations

import os
import shutil
import subprocess

import pytest

from delfin.agent.swarm import wtlock

GIT_ENV = {**os.environ,
           "GIT_CONFIG_GLOBAL": os.devnull, "GIT_CONFIG_SYSTEM": os.devnull,
           "GIT_AUTHOR_NAME": "t", "GIT_AUTHOR_EMAIL": "t@x.invalid",
           "GIT_COMMITTER_NAME": "t", "GIT_COMMITTER_EMAIL": "t@x.invalid"}


def _git(repo, *args):
    return subprocess.run(["git", *args], cwd=repo, env=GIT_ENV,
                          capture_output=True, text=True)


class _SpyGit:
    """Runs the real git and records every ``(repo, *args)`` it was called
    with, so a test can observe whether the guard let the lock/unlock call
    happen at all -- the guard's whole effect is to skip the call."""

    def __init__(self):
        self.calls = []

    def __call__(self, repo, *args):
        self.calls.append((repo, args))
        return _git(repo, *args)

    def verbs(self):
        return [a[:2] for _repo, a in self.calls]


@pytest.fixture
def repo(tmp_path):
    """A git repository on ``main`` with one commit -- the shape the wave's
    own lock tests use. A plain ``git init``, no host state."""
    root = tmp_path / "repo"
    root.mkdir()
    for args in (["init", "-q", "-b", "main"],
                 ["config", "user.email", "t@example.org"],
                 ["config", "user.name", "t"]):
        subprocess.run(["git", *args], cwd=root, check=True, env=GIT_ENV,
                       capture_output=True)
    (root / "README").write_text("r\n")
    subprocess.run(["git", "add", "."], cwd=root, check=True, env=GIT_ENV,
                   capture_output=True)
    subprocess.run(["git", "commit", "-qm", "init"], cwd=root, check=True,
                   env=GIT_ENV, capture_output=True)
    return root


def _add_worktree(repo, name):
    """Create a registered worktree at ``repo.parent/<name>`` on a fresh
    branch. Returns the worktree path."""
    wt = repo.parent / name
    r = _git(repo, "worktree", "add", "-q", "-b", f"wt-{name}", str(wt), "main")
    assert r.returncode == 0, r.stderr
    return wt


def _locked_reason(repo, wt):
    marker = repo / ".git" / "worktrees" / wt.name / "locked"
    return marker.read_text().strip() if marker.is_file() else None


def _registered(repo, wt):
    out = _git(repo, "worktree", "list", "--porcelain").stdout
    return any(line.startswith("worktree ") and line[len("worktree "):] == str(wt)
               for line in out.splitlines())


def test_lock_writes_the_exact_reason_naming_run_and_member(repo):
    """``lock_member_worktree`` writes the marker ``swarm member <run>/<tid>``
    -- the exact string, run id and member id both. This is the assertion the
    ``--reason`` spelling turns on: a mutant that drops ``--reason`` leaves no
    marker, a reason without the ids fails the equality."""
    wt = _add_worktree(repo, "alpha")
    spy = _SpyGit()
    wtlock.lock_member_worktree(repo, wt, "run7", "m3", spy)
    assert _locked_reason(repo, wt) == "swarm member run7/m3", (
        "the lock marker is not the exact 'swarm member <run>/<tid>' string")


def test_lock_skips_the_call_when_the_worktree_directory_is_missing(repo):
    """The ``if not wt.exists()`` guard. With the directory gone the helper
    must NOT call git to lock: the guard's whole effect is to skip the call, so
    a recording spy is what observes it. The mutant negates the guard, the lock
    call fires, and the spy records a ``worktree lock`` verb -- this test then
    fails. A registration created by the fixture is NOT what the guard guards;
    the guard guards the CALL."""
    wt = _add_worktree(repo, "bravo")
    shutil.rmtree(wt)                       # the directory is gone
    assert not wt.exists(), "fixture: the directory must be gone"
    spy = _SpyGit()
    wtlock.lock_member_worktree(repo, wt, "run7", "m3", spy)
    assert spy.verbs() == [], (
        f"the negated guard made a git call for a missing directory: {spy.calls}")
    assert _locked_reason(repo, wt) is None, (
        "the negated guard locked a worktree whose directory does not exist")


def test_unlock_lifts_the_lock_of_a_registered_worktree(repo):
    """``unlock_member_worktree`` lifts the lock of a registration that is
    there. It calls ``git worktree unlock`` directly -- there is no guard to
    skip, because the unlock already answers for a registration whose
    directory is gone. A mutant that made the helper skip the call would leave
    the lock in place and this test fails."""
    wt = _add_worktree(repo, "charlie")
    wtlock.lock_member_worktree(repo, wt, "run7", "m3", _git)
    assert _locked_reason(repo, wt) == "swarm member run7/m3"
    spy = _SpyGit()
    wtlock.unlock_member_worktree(repo, wt, spy)
    assert spy.verbs() == [("worktree", "unlock")], (
        f"unlock did not make the one git call it exists for: {spy.calls}")
    assert _locked_reason(repo, wt) is None, (
        "the unlock left the lock in place")


def test_unlock_of_an_unregistered_path_makes_the_call_and_swallows(repo):
    """A path with NO registration: ``git worktree unlock`` answers and the
    ``except`` swallows it, so the helper makes the call and does not raise.
    This is the no-guard behaviour the removal of the registration guard
    rests on -- a mutant that re-added a guard skipping the call would record
    no verb and fail here."""
    missing = repo.parent / "no-such-worktree"
    assert not _registered(repo, missing), "fixture: nothing registered here"
    spy = _SpyGit()
    wtlock.unlock_member_worktree(repo, missing, spy)   # must not raise
    assert spy.verbs() == [("worktree", "unlock")], (
        f"unlock skipped the call for an unregistered path: {spy.calls}")


def test_registration_exists_answers_for_the_worktree_list(repo):
    """``_registration_exists`` reads ``git worktree list --porcelain`` and
    answers for the registration, whether or not the directory is present --
    the case the unlock must handle (a locked registration with a missing
    directory is still listed). The ``flip_return`` and path-comparison
    mutants flip one of its three returns; this test asserts the present
    answer (twice, with and without the directory) and the absent answer."""
    wt = _add_worktree(repo, "delta")
    assert wtlock._registration_exists(repo, wt) is True
    shutil.rmtree(wt)                       # directory gone, registration stays
    assert wtlock._registration_exists(repo, wt) is True, (
        "a registered worktree with a missing directory must still be found")
    missing = repo.parent / "no-such-worktree"
    assert wtlock._registration_exists(repo, missing) is False


def test_registration_exists_answers_false_when_git_cannot_list(repo):
    """The list-failure fallback: a path git cannot list is not the same
    answer as a repo with no such worktree -- both are ``False``, but the
    mutant that flips the fallback's ``return False`` to ``True`` would claim
    a registration where git answered nothing. A directory that is not a
    repository makes ``git worktree list`` fail (rc != 0), so the helper must
    answer ``False``; the flipped mutant answers ``True`` and this test
    fails. RED only when that fallback is mutated."""
    not_a_repo = repo.parent / "not-a-repo"
    not_a_repo.mkdir()
    assert wtlock._registration_exists(not_a_repo, not_a_repo / "wt") is False, (
        "a repo git cannot list must answer False, not claim a registration")