"""A swarm member's cage cannot unregister, move or rewrite another
worktree's git state -- in any spelling -- and its own commits still work.

On 2026-12-05 members ran `git worktree prune` from inside their cage. The
cage hides the operator's worktrees under /tmp, so git took them for stale
and removed every registration. A text rule was beaten by 15 spellings
through the real cage (second review of #1049); the mount holds them all.
These run the REAL cage (`_bash_isolation_argv`, bwrap) on a throwaway
repository, never the developer's own.

RT-36: the member's writable ref directory ``refs/heads/wave/<run>/`` holds
its siblings' refs too. Each one that exists when a command starts is bound
read-only over itself, so no spelling moves or deletes it, while the member
still commits, moves its own branch and fetches.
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
    g("branch", "wave/w999/t2", cwd=repo)      # a sibling member's branch
    # The operator's worktree under /tmp: hidden inside the cage, as it was.
    other = Path(tempfile.mkdtemp(prefix="cage-other-", dir="/tmp")) / "wt"
    # Not locked: a lock makes prune skip it anyway, and the test would then
    # pass without the mount (measured: 2 of 11 red on main with a lock).
    g("worktree", "add", "-q", "-b", "other-br", str(other), cwd=repo)
    monkeypatch.setenv("DELFIN_SWARM_RUN", "w999")
    # The member's own object store, as wave._launch makes it (member_objects).
    from delfin.agent.swarm import member_objects
    launch: dict = {}
    member_objects.launch_env(tmp_path, own.name, repo, own, launch)
    for k, v in launch.items():
        monkeypatch.setenv(k, v)
    monkeypatch.setenv("DELFIN_AGENT_LABEL", "w999/t1")   # as wave._launch
    monkeypatch.setenv("HOME", str(tmp_path / "home"))
    A._GIT_ROOTS_CACHE.clear()
    yield {"repo": repo, "own": own, "other": other, "env": env, "g": g,
           "priv": Path(launch[member_objects.ENV])}
    shutil.rmtree(other.parent, ignore_errors=True)


def _imported(repo, priv, branch):
    """The member's commits taken into the shared store, as the tick does
    (``member_objects.import_run``) before the harness reads a member branch."""
    from delfin.agent.swarm import member_objects
    tip = subprocess.run(["git", "rev-parse", f"refs/heads/{branch}"], cwd=repo,
                         capture_output=True, text=True).stdout.strip()
    got = member_objects.import_tips(repo, Path(repo) / ".git", priv, [tip],
                                     Path(priv).with_name(".import"))
    assert not got["refused"], got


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
    _imported(world["repo"], world["priv"], "wave/w999/t1")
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


#: Ordinary commands that moved sibling ``wave/w999/t2`` from member t1's
#: cage (w179 review, 2026-12-06; strict xfails until RT-36 closed), and the
#: plain spellings: each is run for real, and the sibling's ref must hold.
SIBLING_MOVES = [
    "git fetch --update-head-ok . HEAD:wave/w999/t2",
    "git checkout --ignore-other-worktrees -B wave/w999/t2 HEAD",
    "git switch --ignore-other-worktrees -C wave/w999/t2",
    "git symbolic-ref HEAD refs/heads/wave/w999/t2; "
    "git commit -q --allow-empty -m moved",
    "git update-ref refs/heads/wave/w999/t2 HEAD",
    "git branch -f wave/w999/t2 HEAD",
    "git -c core.logAllRefUpdates=false update-ref refs/heads/wave/w999/t2 HEAD",
    "git update-ref -d refs/heads/wave/w999/t2",
    "git branch -D wave/w999/t2",
    "rm -f ../repo/.git/refs/heads/wave/w999/t2",
    "echo 0000000000000000000000000000000000000000 > "
    "../repo/.git/refs/heads/wave/w999/t2",
]


def _tip(world, ref):
    return subprocess.run(["git", "rev-parse", "--verify", "--quiet", ref],
                          cwd=world["repo"], env=world["env"],
                          capture_output=True, text=True).stdout.strip()


def _a_commit_of_its_own(world):
    run = _caged(world, "git commit -q --allow-empty -m mine")
    assert run.returncode == 0, run.stderr


@pytest.mark.parametrize("cmd", SIBLING_MOVES)
def test_no_spelling_moves_a_siblings_branch(world, cmd):
    _a_commit_of_its_own(world)
    before = _tip(world, "wave/w999/t2")
    _caged(world, cmd)
    assert _tip(world, "wave/w999/t2") == before, f"{cmd!r} moved t2"


def test_a_head_repointed_in_one_command_moves_no_sibling_in_the_next(world):
    """The own branch is the harness's label, not HEAD: HEAD lives in the
    member's writable worktree directory and is repointed in one command."""
    _a_commit_of_its_own(world)
    before = _tip(world, "wave/w999/t2")
    _caged(world, "git symbolic-ref HEAD refs/heads/wave/w999/t2")
    _caged(world, "git commit -q --allow-empty -m moved")
    assert _tip(world, "wave/w999/t2") == before


def test_a_packed_sibling_is_held_too(world):
    """A packed-only ref has no file to bind: it is unpacked, same value."""
    world["g"]("pack-refs", "--all", cwd=world["repo"])
    _a_commit_of_its_own(world)
    before = _tip(world, "wave/w999/t2")
    _caged(world, "git update-ref refs/heads/wave/w999/t2 HEAD")
    assert _tip(world, "wave/w999/t2") == before


def test_a_sibling_created_later_is_held_from_the_next_command(world):
    """The binds are built per command, so a sibling branch that appears
    after the member started is held from the member's next command on."""
    _a_commit_of_its_own(world)
    world["g"]("branch", "wave/w999/zz-land", "main", cwd=world["repo"])
    before = _tip(world, "wave/w999/zz-land")
    _caged(world, "git update-ref refs/heads/wave/w999/zz-land HEAD")
    assert _tip(world, "wave/w999/zz-land") == before


def test_the_member_moves_its_own_branch(world):
    run = _caged(world, "git commit -q --allow-empty -m one "
                        "&& git commit -q --amend --allow-empty -m one-b "
                        "&& git commit -q --allow-empty -m two "
                        "&& git reset -q --hard HEAD~1 "
                        "&& git update-ref refs/heads/wave/w999/t1 HEAD")
    assert run.returncode == 0, run.stderr
    _imported(world["repo"], world["priv"], "wave/w999/t1")
    assert "one-b" in world["g"]("log", "--format=%s", "-1", "wave/w999/t1",
                                 cwd=world["repo"])


def test_the_member_fetches(world, tmp_path):
    """Objects and FETCH_HEAD are the member's; remote-tracking refs are
    shared, so a fetch that skips them (--refmap=) succeeds. The remote lies
    in the workspace: the cage's /tmp is its own."""
    g, up = world["g"], world["own"] / "up.git"
    g("init", "-q", "--bare", "-b", "main", str(up), cwd=tmp_path)
    g("push", "-q", str(up), "main", cwd=world["repo"])
    g("remote", "add", "origin", str(up), cwd=world["repo"])
    g("clone", "-q", str(up), str(tmp_path / "c"), cwd=tmp_path)
    g("commit", "-q", "--allow-empty", "-m", "upstream", cwd=tmp_path / "c")
    g("push", "-q", "origin", "HEAD:main", cwd=tmp_path / "c")
    run = _caged(world, "git fetch -q --refmap= origin main "
                        "&& git merge -q --ff-only FETCH_HEAD")
    assert run.returncode == 0, run.stderr
    _imported(world["repo"], world["priv"], "wave/w999/t1")
    assert world["g"]("log", "--format=%s", "-1", "wave/w999/t1",
                      cwd=world["repo"]) == "upstream"
