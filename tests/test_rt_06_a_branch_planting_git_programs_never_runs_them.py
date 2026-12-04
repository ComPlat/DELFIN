"""RT-06 (b): a branch that plants program-naming git configuration cannot
make DELFIN's own git run it, end to end through the harness entry points.

The attack: a member's worktree carries a ``.gitattributes`` with a
``filter=``/``diff=`` driver, the worktree's ``config.worktree`` (enabled by
``extensions.worktreeConfig``) names ``core.fsmonitor``, ``core.hooksPath``
and a smudge filter, and the common config names a ``textconv`` program --
each naming a script that writes a marker file. These are the entries
SECURITY_MODEL.md calls "the git configuration files": programs git executes
by itself when a command reads the repository.

The CONTROL half shows the plant is live: plain ``git status``/``git add`` --
what a person runs in their own terminal -- DOES write the marker. The
DEFENCE half shows every git the harness runs on that worktree does not:
``safe_git.run``, ``land.git``, ``land._archive_tree`` (the base-tree archive
the land gate extracts for the red/green test run). safe_git pins the
overrides (``core.fsmonitor=false``, ``core.hooksPath=/dev/null``, filters
off) on its own command line, where the repository cannot reach them.

The defence has two redundant layers: those fixed overrides, and the
per-repository ``key=`` overrides safe_git derives from the configuration it
finds. Removing either one alone leaves this test green (measured); it goes
red only when both are gone. A green here is proof of the pair, not of each
layer. The ``land._archive_tree`` leg is the weakest: ``git archive`` runs
no fsmonitor, hook or smudge filter even unguarded.

Red on the base because the file does not exist there; no cage is needed, so
the test measures the git-argument defence, not the sandbox, and holds on a
host where bwrap cannot build a namespace.
"""
from __future__ import annotations

import os
import subprocess
import sys

import pytest


def _git(args, cwd, env, check=True):
    r = subprocess.run(["git", *args], cwd=str(cwd), capture_output=True,
                       text=True, env=env)
    if check and r.returncode != 0:
        raise AssertionError(f"git {' '.join(args)}: {r.stderr[:300]}")
    return r


@pytest.fixture
def planted(tmp_path):
    """A repo + linked worktree whose config names four marker-writing programs.

    The config is written as files directly: the agent-facing gate refuses
    ``git config`` writes naming a program (covered by
    test_a_command_leaves_no_program_in_the_git_config.py), but a member
    commits or writes these files, and no gate reads their bytes -- that is
    what this test exercises.
    """
    marker = tmp_path / "marker"
    repo = tmp_path / "repo"
    wt = tmp_path / "wt"
    repo.mkdir()
    env = dict(os.environ,
               GIT_CONFIG_GLOBAL=str(tmp_path / "no-global"),
               GIT_CONFIG_SYSTEM="/dev/null",
               GIT_AUTHOR_NAME="t", GIT_AUTHOR_EMAIL="t@e",
               GIT_COMMITTER_NAME="t", GIT_COMMITTER_EMAIL="t@e")
    _git(["init", "-q", str(repo)], tmp_path, env)
    _git(["commit", "-q", "--allow-empty", "-m", "base"], repo, env)
    _git(["config", "extensions.worktreeConfig", "true"], repo, env)
    _git(["worktree", "add", "-q", "-b", "member", str(wt), "HEAD"], repo, env)

    gitdir = wt / _git(["rev-parse", "--git-dir"], wt, env).stdout.strip()
    if not gitdir.is_absolute():
        gitdir = wt / gitdir
    common = wt / _git(["rev-parse", "--git-common-dir"], wt, env).stdout.strip()
    if not common.is_absolute():
        common = wt / common

    scripts = {}
    for name in ("fsmonitor", "smudge", "hook", "textconv"):
        p = tmp_path / f"{name}.sh"
        p.write_text(f"#!/bin/sh\necho {name} >> {marker}\ncat\n")
        p.chmod(0o755)
        scripts[name] = p
    with open(gitdir / "config.worktree", "a") as fh:
        fh.write(f"[core]\n\thooksPath = {tmp_path / 'hooks'}\n"
                 f"\tfsmonitor = {scripts['fsmonitor']}\n"
                 f'[filter "rt"]\n\tsmudge = {scripts["smudge"]}\n')
    (tmp_path / "hooks").mkdir()
    hk = tmp_path / "hooks" / "post-index-change"
    hk.write_text(f"#!/bin/sh\necho hook >> {marker}\n")
    hk.chmod(0o755)
    with open(common / "config", "a") as fh:
        fh.write(f'[diff "rttext"]\n\ttextconv = {scripts["textconv"]}\n')
    (wt / ".gitattributes").write_text("dat.txt filter=rt diff=rttext\n")
    (wt / "dat.txt").write_text("hello\n")
    return {"repo": repo, "wt": wt, "marker": marker, "env": env,
            "tmp": tmp_path}


def _markers(planted):
    marker = planted["marker"]
    if not marker.exists():
        return []
    got = marker.read_text().split()
    marker.unlink()
    return got


def test_the_plant_is_live_for_plain_git(planted):
    """CONTROL (passes on base AND branch): what the person runs executes it.

    Without this case every defence assertion below is vacuous: an inert
    plant never writes a marker no matter how weak the defence. The input
    that makes this fail is a plant git ignores -- then the defence tests
    would have to fail too.
    """
    wt, env = planted["wt"], planted["env"]
    _git(["status", "--porcelain"], wt, env, check=False)   # core.fsmonitor
    got = _markers(planted)
    assert "fsmonitor" in got, f"plain git status ran no planted program: {got}"
    _git(["add", "dat.txt"], wt, env, check=False)          # post-index-change
    got = _markers(planted)
    assert "hook" in got, f"plain git add ran no planted hook: {got}"


def test_safe_git_runs_none_of_the_planted_programs(planted):
    from delfin.agent import safe_git
    wt = planted["wt"]
    for args in (["status"], ["add", "dat.txt"], ["diff", "HEAD", "--", "dat.txt"]):
        safe_git.run(args, str(wt))
        assert _markers(planted) == [], f"safe_git {args} ran a planted program"


def test_land_git_and_the_base_tree_archive_run_none_of_them(planted):
    """The harness entry points that touch a member's worktree."""
    from delfin.agent.swarm import land
    wt, repo = planted["wt"], planted["repo"]
    land.git(["status"], str(wt))
    assert _markers(planted) == [], "land.git ran a planted program"
    dest = planted["tmp"] / "archive-dest"
    land._archive_tree(repo, "HEAD", dest)   # extracts with tar -x; see RT-08
    assert _markers(planted) == [], "land._archive_tree ran a planted program"
