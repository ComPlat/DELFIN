"""The member cage holds the workspace's ``.git`` FILE read-only whatever it
holds, as it did before the walk learned ``safe_git.is_checkout``.

``api_client._member_git_binds`` walks from the workspace up to the first
directory that carries a ``.git`` and, when that ``.git`` is a file, binds
it read-only over itself: the file names the git directory for git outside
the cage too, so a member must not be able to point it somewhere else.

The walk used to stop at the first ``.git`` that EXISTS. Moving it to
``safe_git.is_checkout`` (no stop at an empty ``.git`` directory) also
stopped it skipping past a ``.git`` file that is not a ``gitdir:`` line:
a junk or empty file was no longer held, so the member could write one
there. Every real member's file is a ``gitdir:`` line, so no run differed,
but the claim was weaker. The walk now stops at any ``.git`` file and at
any checkout:

* a ``.git`` file of any content -- held;
* a ``.git`` directory of a checkout -- nothing held (no file to hold);
* no ``.git`` in the workspace -- the nearest parent's file is held;
* an empty ``.git`` directory in the workspace -- not a checkout, so the
  walk goes on and the parent's file is held (the stricter case the
  ``is_checkout`` walk added and keeps).

These call the bind computation directly on throwaway directories; no
label is set, so the member-ref part is skipped and only the ``.git`` hold
is measured.
"""
from __future__ import annotations

from pathlib import Path

import pytest

from delfin.agent import api_client as A
from delfin.agent.swarm import member_refs

GITDIR_LINE = "gitdir: /nonexistent/repo/.git/worktrees/own\n"


@pytest.fixture
def binds(tmp_path, monkeypatch):
    """``_member_git_binds`` for a workspace under ``tmp_path/outer``, as a
    swarm member without a label; returns the read-only held paths other
    than the member's own ``locked``."""
    monkeypatch.setenv("DELFIN_SWARM_RUN", "w999")
    monkeypatch.delenv("DELFIN_AGENT_LABEL", raising=False)
    monkeypatch.delenv(member_refs.ENV, raising=False)
    git_dir = tmp_path / "gd" / "worktrees" / "own"
    common = tmp_path / "gd"
    git_dir.mkdir(parents=True)
    outer = tmp_path / "outer"
    ws = outer / "ws"
    ws.mkdir(parents=True)
    # The walk always stops at ``outer``: nothing above tmp_path is measured.
    (outer / ".git").write_text(GITDIR_LINE)

    def held(where: Path = ws) -> list[str]:
        args = A._member_git_binds(str(where), [str(git_dir), str(common)])
        assert args[:3] == ["--ro-bind", str(common), str(common)], args
        assert "--bind-try" in args, f"failed closed, not measured: {args}"
        out = [args[i + 1] for i, a in enumerate(args) if a == "--ro-bind-try"]
        return [h for h in out if h != f"{git_dir}/locked"]

    return {"ws": ws, "outer": outer, "held": held}


@pytest.mark.parametrize("content", ["junk\n", "", "\x00\xff not a gitdir line"])
def test_a_dot_git_file_that_is_not_a_gitdir_line_is_held(binds, content):
    (binds["ws"] / ".git").write_text(content)
    assert binds["held"]() == [str(binds["ws"].resolve() / ".git")]


def test_a_worktree_dot_git_file_is_held(binds):
    (binds["ws"] / ".git").write_text(GITDIR_LINE)
    assert binds["held"]() == [str(binds["ws"].resolve() / ".git")]


def test_a_checkout_directory_holds_no_dot_git(binds):
    (binds["ws"] / ".git").mkdir()
    (binds["ws"] / ".git" / "HEAD").write_text("ref: refs/heads/main\n")
    assert binds["held"]() == []


def test_without_a_dot_git_the_nearest_parents_file_is_held(binds):
    assert binds["held"]() == [str(binds["outer"].resolve() / ".git")]


def test_an_empty_dot_git_directory_is_walked_past(binds):
    (binds["ws"] / ".git").mkdir()
    assert binds["held"]() == [str(binds["outer"].resolve() / ".git")]


def test_a_junk_file_in_a_subdirectory_is_held_not_the_parents(binds):
    sub = binds["ws"] / "sub"
    sub.mkdir()
    (sub / ".git").write_text("junk\n")
    assert binds["held"](sub) == [str(sub.resolve() / ".git")]
