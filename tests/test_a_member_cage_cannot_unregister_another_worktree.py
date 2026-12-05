"""A swarm member's cage cannot unregister, move or rewrite another
worktree's git state -- in any spelling -- and its own commits still work.

On 2026-12-05 members ran `git worktree prune` from inside their cage. The
cage hides the operator's worktrees under /tmp, so git took them for stale
and removed every registration. A text rule was beaten by 15 spellings
through the real cage (second review of #1049); the mount holds them all.
These run the REAL cage (`_bash_isolation_argv`, bwrap) on a throwaway
repository, never the developer's own.
"""
from __future__ import annotations

import os
import shutil
import subprocess
import tempfile
from pathlib import Path

import pytest

from delfin.agent import api_client as A

pytestmark = pytest.mark.skipif(
    shutil.which("bwrap") is None or not A._bwrap_functional(),
    reason="needs a functional bwrap: the claim is about the mount")

BYPASSES = [
    "git worktree prune",
    "git -c alias.p='worktree prune' p",
    "git -c gc.worktreePruneExpire=now gc",
    "env git worktree prune",
    "bash -c 'git worktree prune'",
    "G=git; $G worktree prune",
    "python3 -c \"import subprocess;subprocess.run(['git','worktree','prune'])\"",
    "git worktree unlock OTHER; git worktree prune",
    "git worktree remove -f OTHER",
    "git update-ref -d refs/heads/other-br",
    "git branch -f other-br HEAD~0",
]


def _git_env(home: Path) -> dict:
    return {**os.environ, "HOME": str(home), "GIT_CONFIG_GLOBAL": os.devnull,
            "GIT_CONFIG_SYSTEM": os.devnull, "GIT_AUTHOR_NAME": "t",
            "GIT_AUTHOR_EMAIL": "t@x.invalid", "GIT_COMMITTER_NAME": "t",
            "GIT_COMMITTER_EMAIL": "t@x.invalid"}


@pytest.fixture
def world(tmp_path, monkeypatch):
    env = _git_env(tmp_path / "home")
    (tmp_path / "home").mkdir()

    def g(*a, cwd):
        return subprocess.run(["git", *a], cwd=cwd, env=env, capture_output=True,
                              text=True, check=True).stdout.strip()

    repo = tmp_path / "repo"
    repo.mkdir()
    g("init", "-q", "-b", "main", cwd=repo)
    (repo / "f").write_text("x\n")
    g("add", "f", cwd=repo)
    g("commit", "-qm", "base", cwd=repo)
    own = tmp_path / "own"
    g("worktree", "add", "-q", "-b", "wave/w999/t1", str(own), cwd=repo)
    # The operator's worktree under /tmp: hidden inside the cage, as it was.
    other = Path(tempfile.mkdtemp(prefix="cage-other-", dir="/tmp")) / "wt"
    # Not locked: a lock makes prune skip it anyway, and the test would then
    # pass without the mount (measured: 2 of 11 red on main with a lock).
    g("worktree", "add", "-q", "-b", "other-br", str(other), cwd=repo)
    monkeypatch.setenv("DELFIN_SWARM_RUN", "w999")
    monkeypatch.setenv("HOME", str(tmp_path / "home"))
    A._GIT_ROOTS_CACHE.clear()
    yield {"repo": repo, "own": own, "other": other, "env": env, "g": g}
    shutil.rmtree(other.parent, ignore_errors=True)


def _caged(world, cmd: str):
    perms = A.KitToolPermissions(workspace=str(world["own"]),
                                 mode="bypassPermissions", confirm_callback=None)
    argv = A._bash_isolation_argv(cmd.replace("OTHER", str(world["other"])),
                                  world["own"], perms, mode="bwrap")
    return subprocess.run(argv, cwd=world["own"], env=world["env"],
                          capture_output=True, text=True, timeout=120)


def _state(world):
    repo = world["repo"]
    regs = sorted(p.name for p in (repo / ".git" / "worktrees").iterdir())
    head = world["g"]("rev-parse", "other-br", cwd=repo)
    return regs, head


@pytest.mark.parametrize("cmd", BYPASSES)
def test_no_spelling_reaches_another_worktree(world, cmd):
    before = _state(world)
    _caged(world, cmd)
    A._GIT_ROOTS_CACHE.clear()
    assert _state(world) == before, f"{cmd!r} changed another worktree's git state"


def test_the_member_still_commits_on_its_own_branch(world):
    run = _caged(world, "echo y > g && git add g && git commit -qm mine "
                        "&& git status --short && git log --oneline -1 "
                        "&& git worktree list")
    assert run.returncode == 0, run.stderr
    assert "mine" in world["g"]("log", "--oneline", "-1", "wave/w999/t1",
                                cwd=world["repo"])


def test_a_persons_session_is_not_narrowed(world, monkeypatch):
    """The operator may manage worktrees: no member marker, no narrowing."""
    monkeypatch.delenv("DELFIN_SWARM_RUN")
    roots = A._git_metadata_roots(str(world["own"]))
    assert A._member_git_binds(str(world["own"]), roots) == []


def test_a_copy_of_the_base_still_works_without_writing_git(world):
    """Rule J's way to a base copy: `git archive` reads only. A second
    `git worktree add` is refused by the same mount, and the brief says so."""
    run = _caged(world, "mkdir -p base && git archive main | tar -x -C base "
                        "&& test -f base/f && ! git worktree add ../extra main")
    assert run.returncode == 0, run.stderr
