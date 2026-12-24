"""``/branches cleanup ok <n>`` deletes row n of the cleanup listing, and a
branch with commits of its own is never deleted without the second
confirmation.

The number used to be resolved against the ``mine`` view (1 = main), not
against the cleanup listing the user had just been shown: with ``main``
checked out, merged ``alpha`` and unmerged ``wip``, the listing showed
``1. alpha``; ``cleanup ok 1`` named main (refused) and ``cleanup ok 2``
deleted ``wip`` -- never listed, unmerged -- in one step, because
``branch_ops.cleanup_delete`` inverted ``confirm_unmerged``.
"""
from __future__ import annotations

import os
import subprocess
from pathlib import Path

import pytest


def _git(cwd, *args):
    out = subprocess.run(["git", "-c", "user.email=t@t", "-c", "user.name=t", *args],
                         cwd=str(cwd), capture_output=True, text=True,
                         env={**os.environ, "GIT_CONFIG_GLOBAL": os.devnull,
                              "GIT_CONFIG_SYSTEM": os.devnull})
    assert out.returncode == 0, out.stderr
    return out.stdout.strip()


def _commit(cwd, name):
    (cwd / name).write_text(name + "\n")
    _git(cwd, "add", name)
    _git(cwd, "commit", "-q", "-m", name)


@pytest.fixture
def repo(tmp_path, monkeypatch):
    home = tmp_path / "home"
    home.mkdir()
    monkeypatch.setenv("HOME", str(home))
    origin = tmp_path / "origin.git"
    _git(tmp_path, "init", "-q", "--bare", "-b", "main", str(origin))
    co = tmp_path / "checkout"
    _git(tmp_path, "clone", "-q", str(origin), str(co))
    _commit(co, "a.txt")
    _git(co, "push", "-q", "-u", "origin", "main")
    _git(co, "branch", "alpha")                       # merged
    _git(co, "checkout", "-q", "-b", "wip")
    _commit(co, "w.txt")                              # unmerged
    _git(co, "checkout", "-q", "main")
    return co


def _dispatch(repo, line):
    from delfin.agent import repl_commands
    from delfin.agent.repl_commands import ReplContext
    return repl_commands.dispatch(line, ReplContext(workspace=Path(repo))).output


def _has(repo, branch):
    return _git(repo, "branch", "--list", branch) != ""


def test_ok_1_deletes_the_first_row_of_the_cleanup_listing(repo):
    listing = _dispatch(repo, "/branches cleanup")
    assert "1. alpha" in listing and "wip" not in listing
    _dispatch(repo, "/branches cleanup ok 1")
    assert not _has(repo, "alpha")
    assert _has(repo, "wip") and _has(repo, "main")


def test_a_number_past_the_listing_deletes_nothing(repo):
    out = _dispatch(repo, "/branches cleanup ok 2")
    assert _has(repo, "wip") and _has(repo, "alpha")
    assert "cleanup listing" in out


def test_an_unmerged_branch_named_directly_needs_the_second_confirmation(repo):
    out = _dispatch(repo, "/branches cleanup ok wip")
    assert _has(repo, "wip")
    assert "second confirmation" in out


def test_cleanup_delete_honours_confirm_unmerged(repo):
    """``confirm_unmerged=False`` keeps an unmerged branch, True deletes it;
    None leaves it to ``confirm`` (a listing that showed the count)."""
    from delfin.agent import branch_ops
    kept = branch_ops.cleanup_delete(repo, ["wip"], confirm=True,
                                     confirm_unmerged=False)
    assert kept["ok"] is False and _has(repo, "wip")
    gone = branch_ops.cleanup_delete(repo, ["wip"], confirm=True,
                                     confirm_unmerged=True)
    assert gone["ok"] is True and not _has(repo, "wip")
