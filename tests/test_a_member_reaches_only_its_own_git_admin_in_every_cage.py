"""A swarm member reaches only its own part of the shared git directory, in
every cage, not only under bubblewrap.

The bubblewrap cage narrows a member's shared git directory to what its own
work writes (``tests/test_a_member_cage_cannot_unregister_another_
worktree.py``). On a host where the cage is Landlock (no working
bubblewrap) the member got the whole common directory writable: it could
unregister another worktree, delete another branch, write the repository's
``config`` (``core.fsmonitor``, ``core.hooksPath``) and plant a hook -- each
of which runs on the next git command outside the cage. Seatbelt (macOS)
made the same grant. All three cages now read one answer,
``api_client._member_git_reach``.

These run the REAL Landlock cage on a throwaway repository, never the
developer's own; the Seatbelt profile is read as text (it does not run on
this host).
"""
from __future__ import annotations

import subprocess

import pytest

from delfin.agent import api_client as A
from delfin.agent import shell_sandbox
from test_a_member_cage_cannot_unregister_another_worktree import (
    BYPASSES, _imported, _state)
# The fixture is re-declared under its canonical name, not merely imported.
from test_a_member_cage_cannot_unregister_another_worktree import (  # noqa: F401
    world as _world)


@pytest.fixture
def world(request):
    return request.getfixturevalue("_world")


PLANTS = [
    "echo '[core]' >> ../repo/.git/config; git config core.hooksPath /tmp/x",
    "printf '[core]\\n\\tfsmonitor = touch planted\\n' >> ../repo/.git/config",
    "echo 'touch planted' > ../repo/.git/hooks/post-checkout",
    "mkdir -p ../repo/.git/info && echo '* filter=x' > ../repo/.git/info/attributes",
    "rm -rf ../repo/.git/worktrees/wt",
    "echo 0 > ../repo/.git/packed-refs",
]

landlock_only = pytest.mark.skipif(
    not shell_sandbox._landlock_functional(), reason="needs Landlock: the claim is about it")


@pytest.fixture
def landlock(monkeypatch):
    """This host as a Landlock-only host: bubblewrap does not work."""
    monkeypatch.setattr(shell_sandbox, "_bwrap_functional", lambda: False)


def _caged(world, cmd: str):
    perms = A.KitToolPermissions(workspace=str(world["own"]),
                                 mode="bypassPermissions", confirm_callback=None)
    argv = A._bash_isolation_argv(cmd.replace("OTHER", str(world["other"])),
                                  world["own"], perms, mode="auto")
    assert "--write" in argv, "not the Landlock cage"
    return subprocess.run(argv, cwd=world["own"], env=world["env"],
                          capture_output=True, text=True, timeout=120)


def _admin(world) -> dict:
    git = world["repo"] / ".git"
    return {p.relative_to(git).as_posix(): p.read_bytes()
            for p in sorted(git.rglob("*"))
            if p.is_file() and not p.relative_to(git).as_posix().startswith(
                ("objects/", "worktrees/own/", "logs/", "refs/heads/wave/w999/"))}


@landlock_only
@pytest.mark.parametrize("cmd", BYPASSES)
def test_no_spelling_reaches_another_worktree_under_landlock(world, landlock,
                                                             cmd):
    before = _state(world)
    _caged(world, cmd)
    A._GIT_ROOTS_CACHE.clear()
    assert _state(world) == before, f"{cmd!r} changed another worktree's git state"


@landlock_only
@pytest.mark.parametrize("cmd", PLANTS)
def test_nothing_is_planted_in_the_repositorys_git_admin(world, landlock, cmd):
    before = _admin(world)
    _caged(world, cmd)
    assert _admin(world) == before, cmd


@landlock_only
def test_the_member_still_commits_under_landlock(world, landlock):
    run = _caged(world, "echo y > g && git add g && git commit -qm mine "
                        "&& git status --short && git worktree list")
    assert run.returncode == 0, run.stderr
    # The commit's objects are in the member's private store until the tick
    # imports them (member_objects), as under bubblewrap.
    _imported(world["repo"], world["priv"], "wave/w999/t1")
    assert "mine" in world["g"]("log", "--oneline", "-1", "wave/w999/t1",
                                cwd=world["repo"])


@landlock_only
def test_a_persons_session_keeps_the_whole_git_directory(world, landlock,
                                                         monkeypatch):
    """Not a member: the operator may manage branches and worktrees."""
    monkeypatch.delenv("DELFIN_SWARM_RUN")
    run = _caged(world, "git branch person-br && git update-ref -d "
                        "refs/heads/person-br")
    assert run.returncode == 0, run.stderr


def test_the_seatbelt_profile_grants_a_member_only_its_own_part(
        world, monkeypatch):
    seen = {}
    from delfin.agent import seatbelt as SB
    monkeypatch.setattr(SB, "argv",
                        lambda plain, prof: seen.setdefault("p", prof) and plain)
    perms = A.KitToolPermissions(workspace=str(world["own"]),
                                 lock_workspace=True)
    A._seatbelt_argv(["true"], perms)
    lines = seen["p"].splitlines()
    allow = next(ln for ln in lines if ln.startswith("(allow file-write*"))
    deny = [ln for ln in lines if ln.startswith("(deny file-write* (subpath")]
    common = (world["repo"] / ".git").resolve()
    assert f'(subpath "{common}")' not in allow, allow
    # Objects go to the member's private store, never the shared one.
    assert f'(subpath "{common / "objects"}")' not in allow, allow
    assert f'(subpath "{world["priv"].resolve()}")' in allow, allow
    assert f'(subpath "{common / "worktrees" / "own"}")' in allow
    sibling = common / "refs" / "heads" / "wave" / "w999" / "t2"
    assert any(str(sibling) in d for d in deny), deny


def test_a_failed_reading_leaves_nothing_of_the_shared_directory_writable(
        world, monkeypatch):
    assert len(A._git_metadata_roots(str(world["own"]))) == 2  # cached first

    def broken(*a, **k):
        raise OSError("git is gone")
    monkeypatch.setattr(A.safe_git, "run", broken)
    monkeypatch.delenv("DELFIN_AGENT_LABEL")
    perms = A.KitToolPermissions(workspace=str(world["own"]))
    assert A._member_git_reach(perms) == ([], [])


def test_a_persons_session_has_no_member_reach(world, monkeypatch):
    monkeypatch.delenv("DELFIN_SWARM_RUN")
    assert A._member_git_reach(
        A.KitToolPermissions(workspace=str(world["own"]))) is None
