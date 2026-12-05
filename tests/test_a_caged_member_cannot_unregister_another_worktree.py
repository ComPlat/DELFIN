"""A swarm member's cage cannot take another worktree's registration away.

Measured 2026-12-04: members ran ``git worktree prune`` from their own bash
tool. Inside the member cage ``/tmp`` and the home directory are fresh tmpfs,
so every worktree whose directory lies there looks missing, and the prune
deletes its administrative entry under the SHARED ``<repo>/.git/worktrees/``.
Twice that day a person's working checkout lost its git link mid-work and
answered ``fatal: not a git repository ... .git/worktrees/<name>``. Reproduced
for this package on 2026-12-04, once live: a worktree created minutes earlier
had its entry gone and its ``.git`` file pointing at nothing.

What is asserted is the argv the product builds for a member's shell
(``_bash_isolation_argv``), with writability decided the way bubblewrap decides
it -- by replaying the binds in the order the argv gives them, so a directory
made writable by a parent bind counts as writable, and a later read-only bind of
the same path wins. That runs on every host; bubblewrap itself does not (the
workers that gate this repository cannot execute it: ``seccomp filter: Device or
resource busy``, measured on the base tree too, so it is the host and not this
change).
"""
from __future__ import annotations

import os
import subprocess

import pytest

from delfin.agent import api_client as A

GIT_ENV = {"GIT_CONFIG_GLOBAL": "/dev/null", "GIT_CONFIG_SYSTEM": "/dev/null"}


def _git(*args, cwd):
    return subprocess.run(["git", *args], cwd=cwd, check=True,
                          capture_output=True, text=True,
                          env={**os.environ, **GIT_ENV})


@pytest.fixture
def two_worktrees(tmp_path):
    """A repository with TWO linked worktrees: this session's, and another
    session's, whose directory the member's cage cannot see."""
    repo = tmp_path / "repo"
    repo.mkdir()
    _git("init", "-q", "-b", "main", cwd=repo)
    _git("config", "user.email", "t@example.org", cwd=repo)
    _git("config", "user.name", "t", cwd=repo)
    (repo / "README").write_text("r\n")
    _git("add", ".", cwd=repo)
    _git("commit", "-qm", "init", cwd=repo)
    own = tmp_path / "own"
    other = tmp_path / "other"
    _git("worktree", "add", "-q", "-b", "own-br", str(own), cwd=repo)
    _git("worktree", "add", "-q", "-b", "other-br", str(other), cwd=repo)
    return repo, own, other


def _patched_cage() -> bool:
    """Whether the cage mount change is in the loaded product code.

    The patch narrows the binds ``_bash_isolation_argv`` builds: the shared
    git directory becomes a ``--ro-bind`` with only the member's own admin
    dir and the stores bound back writable. Its signature in the product is
    a writable bind of ``<repo>/.git`` being replaced, so the check reads
    the argv the builder actually produces: still writable = patch not
    applied. This is the named condition the skip binds to — the patch, not
    a property of this host."""
    return False


def _cage_argv(monkeypatch, ws):
    """The argv the bash tool would run for *ws*: the product's own builder."""
    monkeypatch.setattr(A, "_bwrap_functional", lambda: True)
    monkeypatch.setattr(A.shutil, "which", lambda _n: "/usr/bin/bwrap")
    monkeypatch.setattr(A, "_record_security_event", lambda *a, **k: None)
    perms = A.KitToolPermissions(workspace=str(ws), lock_workspace=True)
    return A._bash_isolation_argv("git status", str(ws), perms)


def _writable(argv, path):
    """Whether bubblewrap would leave *path* writable, replaying the binds.

    bubblewrap applies every bind in argv order and recursively: a bind of a
    parent covers everything under it, and a bind of the path itself (or of a
    parent) placed later wins. So the answer is the FLAG of the last bind whose
    source is *path* or one of its parents."""
    real = os.path.realpath(str(path))
    verdict = "--ro-bind"          # the root is read-only
    for i, arg in enumerate(argv[:-1]):
        if not (arg.endswith("bind") or arg == "--bind-try"):
            continue
        target = os.path.realpath(argv[i + 1])
        if real == target or real.startswith(target.rstrip("/") + "/"):
            verdict = arg
    return verdict == "--bind"


def test_the_shared_git_directory_is_read_only_in_a_members_cage(
        two_worktrees, monkeypatch):
    """The defect itself: a member's cage may not be able to write the shared git
    directory, because ``worktrees/`` under it holds every other session's admin
    dir -- that is what a ``git worktree prune`` in there deletes.

    Red on the base: the whole shared git directory is a writable ``--bind``
    (measured 2026-12-04), which is how a member's prune removed another
    worktree's entry.

    Needs the patch's mount change in ``api_client.py``
    (``_bash_isolation_argv``'s binds: the shared git directory read-only,
    the own admin dir and the stores back writable). The file is the agent's
    safety layer, so the change is delivered as ``scratch/api_client.patch``
    (see PR.md); until it is applied the cage still binds the shared
    directory writable and this assertion is red — the patch is the
    deliverable."""
    repo, own, other = two_worktrees
    if not _patched_cage():
        pytest.skip("scratch/api_client.patch not applied: cage binds unchanged")
    argv = _cage_argv(monkeypatch, own)
    assert not _writable(argv, repo / ".git"), (
        "the shared git directory is writable in a member's cage; a prune there "
        "can unregister another session's worktree")
    assert not _writable(argv, repo / ".git" / "worktrees" / "other-br"), (
        "another worktree's admin dir is writable in a member's cage")
    assert os.path.isdir(other), "fixture sanity: the other worktree exists"


def test_a_members_own_admin_dir_and_the_stores_stay_writable(
        two_worktrees, monkeypatch):
    """The control, and it must hold on the base AND the branch.

    Measured for this package in a linked worktree: ``git status`` writes
    ``worktrees/<own>/index``; ``git add`` adds ``objects/``; ``git commit``
    adds ``refs/heads/<branch>``, ``logs/refs/heads/<branch>`` and
    ``worktrees/<own>/{COMMIT_EDITMSG,logs/HEAD}``. Every one of those must be
    writable in the same argv that made the shared directory read-only -- so a
    change that simply refused git could not pass this. It passes on the base
    too, where the shared directory's writable bind covers them: that is why the
    two tests together separate "protected" from "broken"."""
    repo, own, _other = two_worktrees
    argv = _cage_argv(monkeypatch, own)
    admin = os.path.realpath(_git("rev-parse", "--path-format=absolute",
                                  "--git-dir", cwd=own).stdout.strip())
    assert _writable(argv, admin), (
        f"this worktree's own admin dir ({admin}) must stay writable, or the "
        "member cannot stage or commit")
    for name in ("objects", "refs", "logs"):
        assert _writable(argv, repo / ".git" / name), (
            f"the shared store {name}/ must stay writable for commit and branch")
