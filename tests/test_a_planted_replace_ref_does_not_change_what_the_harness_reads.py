"""A replace ref or a graft file never changes what the harness reads.

git substitutes one object for another wherever ``refs/replace/<sha>``
names a replacement, and (git 2.43, deprecated but still read) rewrites a
commit's parents from ``info/grafts``. A ``git replace <main's blob> <own
blob>`` made the harness read the member's content as main's: the land
check's base-tree read (``landcheck._show``) returned the planted blob for
``main:<path>`` (review of #1752). ``safe_git`` -- the one way DELFIN runs
git on a repository it does not control -- runs every command with
``GIT_NO_REPLACE_OBJECTS=1`` and a graft file that cannot exist, set after
the caller's own variables.

The member cage does not let a member write ``refs/replace`` or
``info/grafts`` of the shared common directory (bubblewrap and Landlock,
measured on a throwaway repository). It does let a member rewrite its own
worktree's ``commondir`` to a directory it controls, and the harness's git
then reads that directory's replace refs; that route is the last test here.
The environment holds either way: defence in depth.
"""
from __future__ import annotations

import os
import subprocess
from pathlib import Path

import pytest

from delfin.agent import safe_git
from delfin.agent.swarm import landcheck


def _env(home: Path) -> dict:
    return {"PATH": os.environ.get("PATH", "/usr/bin:/bin"), "HOME": str(home),
            "GIT_CONFIG_GLOBAL": os.devnull, "GIT_CONFIG_NOSYSTEM": "1",
            "GIT_AUTHOR_NAME": "t", "GIT_AUTHOR_EMAIL": "t@x.invalid",
            "GIT_COMMITTER_NAME": "t", "GIT_COMMITTER_EMAIL": "t@x.invalid"}


@pytest.fixture
def world(tmp_path):
    (tmp_path / "home").mkdir()
    env = _env(tmp_path / "home")

    def g(*a, cwd, inp=None):
        return subprocess.run(["git", *a], cwd=cwd, env=env, input=inp,
                              capture_output=True, text=True,
                              check=True).stdout.strip()

    repo = tmp_path / "repo"
    repo.mkdir()
    g("init", "-q", "-b", "main", cwd=repo)
    (repo / "allow.txt").write_text("main's rows\n")
    g("add", "allow.txt", cwd=repo)
    g("commit", "-qm", "one", cwd=repo)
    g("commit", "-q", "--allow-empty", "-m", "two", cwd=repo)
    wt = tmp_path / "member"
    g("worktree", "add", "-q", "-b", "wave/w1/t1", str(wt), cwd=repo)
    return {"repo": repo, "wt": wt, "g": g, "tmp": tmp_path}


def _plant_replace(world, common: Path) -> None:
    g, wt = world["g"], world["wt"]
    real = g("rev-parse", "main:allow.txt", cwd=wt)
    fake = g("hash-object", "-w", "--stdin", cwd=wt, inp="the bundle's rows\n")
    (common / "refs" / "replace").mkdir(parents=True, exist_ok=True)
    (common / "refs" / "replace" / real).write_text(fake + "\n")
    # Plain git honours it: the plant is real, not a test artefact.
    assert g("show", "main:allow.txt", cwd=wt) == "the bundle's rows"


def test_the_land_checks_base_tree_read_ignores_a_replace_ref(world):
    _plant_replace(world, world["repo"] / ".git")
    assert landcheck._show(world["wt"], "main", "allow.txt") == "main's rows\n"


def test_a_repository_cannot_turn_replace_refs_back_on(world):
    _plant_replace(world, world["repo"] / ".git")
    world["g"]("config", "core.useReplaceRefs", "true", cwd=world["repo"])
    r = safe_git.run(["show", "main:allow.txt"], str(world["wt"]))
    assert r.stdout == "main's rows\n"


def test_a_caller_environment_cannot_name_a_graft_file(world):
    g, repo = world["g"], world["repo"]
    grafts = world["tmp"] / "grafts"
    grafts.write_text(g("rev-parse", "main", cwd=repo) + "\n")
    r = safe_git.run(["rev-list", "--count", "main"], str(world["wt"]),
                     env={"GIT_GRAFT_FILE": str(grafts)})
    assert r.stdout.strip() == "2"


def test_a_graft_file_does_not_cut_mains_history(world):
    g, repo = world["g"], world["repo"]
    assert g("rev-list", "--count", "main", cwd=repo) == "2"
    (repo / ".git" / "info").mkdir(exist_ok=True)
    (repo / ".git" / "info" / "grafts").write_text(
        g("rev-parse", "main", cwd=repo) + "\n")
    assert g("rev-list", "--count", "main", cwd=repo) == "1"   # plain git: cut
    r = safe_git.run(["rev-list", "--count", "main"], str(world["wt"]))
    assert r.stdout.strip() == "2"


def test_a_redirected_commondir_cannot_bring_a_replace_ref_in(world):
    """The route the cage leaves open: the member's own git directory is
    writable, ``commondir`` included."""
    repo, wt = world["repo"], world["wt"]
    fake_common = world["tmp"] / "fake-common"
    subprocess.run(["cp", "-r", str(repo / ".git"), str(fake_common)], check=True)
    gitdir = repo / ".git" / "worktrees" / wt.name
    (gitdir / "commondir").write_text(str(fake_common) + "\n")
    _plant_replace(world, fake_common)
    r = safe_git.run(["show", "main:allow.txt"], str(wt))
    assert r.stdout == "main's rows\n"


def test_an_ordinary_read_is_unchanged(world):
    r = safe_git.run(["log", "--format=%s", "main"], str(world["wt"]))
    assert r.returncode == 0 and r.stdout.split() == ["two", "one"]
    assert landcheck._show(world["wt"], "main", "allow.txt") == "main's rows\n"
