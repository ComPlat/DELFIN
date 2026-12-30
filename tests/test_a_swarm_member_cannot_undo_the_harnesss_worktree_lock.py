"""A member's worktree is locked by the harness while the member works in it.

Measured 2026-12-04: members ran `git worktree prune` from their own bash
tool. Inside the member cage /tmp and the home directory are fresh tmpfs, so
every worktree whose directory lies there looks missing, and the prune
deleted its administrative entry under the SHARED <repo>/.git/worktrees/.
Twice that day a person's working checkout lost its git link mid-work and
answered "fatal: not a git repository". `git config
gc.worktreePruneExpire never` does not stop a plain prune (measured);
`git worktree lock` does (measured on git 2.43: the entry survives a prune,
with the directory present or missing).

`wave._launch` therefore locks the worktree it creates, with the run and
member in the reason. Measured 2026-12-28 for this rebuild: a LOCKED
registration also survives `worktree prune` when its directory is GONE, and
`worktree add` then refuses "a missing but locked worktree" (rc 128) -- so
`_worktree_back`, which prunes stale registrations before re-adding, unlocks
first. Without the unlock a resume after a directory loss raises straight
out of `_launch` again, the failure `_worktree_back` exists to fix.

Driven through the product entry point (``wave.start`` -> ``_launch``) with
a stand-in member process, real git worktrees, no model and no network.
Red on origin/main (1d254bc98): the harness did not lock -- measured there
too: the registration was gone after a prune.
"""
from __future__ import annotations

import os
import shutil
import subprocess
import sys
import time

import pytest

from delfin.agent.swarm import guard, wave

GIT_ENV = {**os.environ,
           "GIT_CONFIG_GLOBAL": os.devnull, "GIT_CONFIG_SYSTEM": os.devnull,
           "GIT_AUTHOR_NAME": "t", "GIT_AUTHOR_EMAIL": "t@x.invalid",
           "GIT_COMMITTER_NAME": "t", "GIT_COMMITTER_EMAIL": "t@x.invalid"}

_MEMBER = """
import os, sys, time
args = sys.argv[1:]
wt = args[args.index("--cwd") + 1]
os.chdir(wt)
time.sleep(0.2)
print("ok")
"""


@pytest.fixture
def waves(tmp_path, monkeypatch):
    """A waves root, a repository on ``main``, and a stand-in member process
    -- the shape ``test_a_wave_is_run_through_delfin.py`` uses, because the
    lock has to be measured where the harness creates the worktree. Every
    host seam is pinned: no live repository state, no host cage, no network."""
    root = tmp_path / "waves"
    repo = tmp_path / "repo"
    repo.mkdir()
    for args in (["init", "-q", "-b", "main"],
                 ["config", "user.email", "t@example.org"],
                 ["config", "user.name", "t"]):
        subprocess.run(["git", *args], cwd=repo, check=True, env=GIT_ENV,
                       capture_output=True)
    (repo / "README").write_text("r\n")
    subprocess.run(["git", "add", "."], cwd=repo, check=True, env=GIT_ENV,
                   capture_output=True)
    subprocess.run(["git", "commit", "-qm", "init"], cwd=repo, check=True,
                   env=GIT_ENV, capture_output=True)
    member = tmp_path / "member.py"
    member.write_text(_MEMBER)
    cfg = dict(wave._DEFAULTS, waves_root=str(root), min_available_gb=0,
               max_load_per_core=1e9,
               slice=f"delfin-test-{os.getpid()}.slice")
    monkeypatch.setattr(wave, "settings", lambda: dict(cfg))
    monkeypatch.setattr(wave, "_sweep_real_runs", lambda: [])
    monkeypatch.setattr(wave, "held_by_mass_failure", lambda model: None)
    monkeypatch.setattr(guard, "_systemctl",
                        lambda *a: subprocess.CompletedProcess(a, 0, "", ""))
    monkeypatch.setattr(wave, "_scoped", lambda cmd, cfg: cmd)
    monkeypatch.setattr(wave, "_refuse_on_a_login_node", lambda: None)
    monkeypatch.setattr(wave, "member_argv",
                        lambda run, task, session="", cfg=None, python=None:
                        [sys.executable, str(member), "--cwd",
                         str(wave.run_dir(run) / task["id"])])
    monkeypatch.setattr(guard, "_attention", lambda *a, **k: None)
    return {"root": root, "repo": repo}


def _git(repo, *args):
    return subprocess.run(["git", *args], cwd=repo, env=GIT_ENV,
                          capture_output=True, text=True)


def _wait_ended(run, tid, timeout=30):
    deadline = time.time() + timeout
    while time.time() < deadline:
        a = wave.load_state(run)["agents"].get(tid)
        if a and not wave.alive(a["pid"]):
            return a
        time.sleep(0.05)
    raise AssertionError(f"{run}/{tid} did not end")


def _task(tid, brief="work"):
    return {"id": tid, "brief": brief, "base": "main"}


def test_the_harness_locks_the_worktree_it_creates(waves):
    """Present at start, with the reason that names the member, and it is
    what stops a prune -- driven, because that is the whole point."""
    out = wave.start("r1", [_task("a")], waves["repo"], wait=False)
    assert out["started"] == ["a"], out
    _wait_ended("r1", "a")
    wt = wave.run_dir("r1") / "a"
    listed = _git(waves["repo"], "worktree", "list")
    assert listed.returncode == 0, listed.stderr
    assert str(wt) in listed.stdout and " locked" in listed.stdout, listed.stdout

    # The lock is what stops a prune: driven, because that is the whole point.
    _git(waves["repo"], "worktree", "prune", "-v")
    assert (waves["repo"] / ".git" / "worktrees" / "a").is_dir(), (
        "a prune removed a locked member worktree's registration")


def test_a_prune_cannot_take_the_registration_when_the_directory_is_gone(waves):
    """The cage's condition, measured: inside a member cage /tmp is a fresh
    tmpfs, so the harness's worktree directory reads as missing and a prune
    must not delete the registration (2026-12-04: two people's checkouts
    broke this way)."""
    out = wave.start("r2", [_task("b")], waves["repo"], wait=False)
    assert out["started"] == ["b"], out
    _wait_ended("r2", "b")
    wt = wave.run_dir("r2") / "b"
    hidden = wt.with_name("b-hidden")
    wt.rename(hidden)                      # the directory the cage cannot see
    try:
        _git(waves["repo"], "worktree", "prune", "-v")
        assert (waves["repo"] / ".git" / "worktrees" / "b").is_dir(), (
            "a prune removed a locked member worktree's registration "
            "while its directory was invisible")
    finally:
        hidden.rename(wt)


def test_a_resume_over_an_intact_worktree_keeps_the_lock_and_the_branch(waves):
    """The resume path when the directory is INTACT: ``_launch`` skips
    ``_worktree_back`` and locks only if unlocked -- so a second lock is never
    attempted (git refuses one, rc 128, measured) and the branch and any
    commits the member left behind are untouched. Without the lock at all,
    this test's ``locked`` assertion fails; the guard that keeps a prior lock
    is covered by that same assertion, since only a kept lock shows it."""
    out = wave.start("r4", [_task("d")], waves["repo"], wait=False)
    assert out["started"] == ["d"], out
    _wait_ended("r4", "d")
    wt = wave.run_dir("r4") / "d"
    (wt / "work.txt").write_text("y\n")
    _git(wt, "add", "work.txt")
    _git(wt, "commit", "-qm", "member work")
    # The resume arrives over an intact directory: the registration is
    # there, so _launch must keep it locked and must not lose the branch.
    res = wave.resume("r4", "d", "continue", wait_for_room=False)
    assert res.get("resumed") is True, res
    _wait_ended("r4", "d")
    listed = _git(waves["repo"], "worktree", "list")
    assert listed.returncode == 0, listed.stderr
    assert str(wt) in listed.stdout and " locked" in listed.stdout, listed.stdout
    head = _git(wt, "rev-parse", "--abbrev-ref", "HEAD")
    assert head.stdout.strip() == "wave/r4/d", head.stderr
    assert "member work" in _git(wt, "log", "--oneline", "-1").stdout


def test_a_resume_after_a_directory_loss_re_adds_and_relocks(waves):
    """The measured interaction this rebuild fixes: a locked registration
    survives ``worktree prune`` even with the directory missing, and
    ``worktree add`` then refuses "a missing but locked worktree" (rc 128,
    measured on git 2.43). ``_worktree_back`` unlocks before it prunes, so
    the member comes back on its branch with the lock renewed."""
    out = wave.start("r3", [_task("c")], waves["repo"], wait=False)
    assert out["started"] == ["c"], out
    _wait_ended("r3", "c")
    wt = wave.run_dir("r3") / "c"
    # A commit on the member's branch: the resume must find it (its work is
    # not thrown away by starting the branch afresh).
    (wt / "work.txt").write_text("x\n")
    _git(wt, "add", "work.txt")
    _git(wt, "commit", "-qm", "member work")
    shutil.rmtree(wt)                      # the directory is gone; the
                                           # registration and branch stay
    monkey_seed = wave.load_state("r3")
    assert monkey_seed["agents"]["c"]["pid"], "fixture: member recorded"
    # Remove the member's state entry so resume re-launches through _launch.
    res = wave.resume("r3", "c", "continue", wait_for_room=False)
    assert res.get("resumed") is True, res
    _wait_ended("r3", "c")
    listed = _git(waves["repo"], "worktree", "list")
    assert listed.returncode == 0, listed.stderr
    assert str(wt) in listed.stdout and " locked" in listed.stdout, listed.stdout
    head = _git(wt, "rev-parse", "--abbrev-ref", "HEAD")
    assert head.stdout.strip() == "wave/r3/c", head.stderr
    assert "member work" in _git(wt, "log", "--oneline", "-1").stdout