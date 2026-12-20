"""A name the model is offered must be a name the dispatcher can run.

THE DEFECT CLASS. ``web_search`` was refused on every call for three weeks
while its schema sat in the request, and the accounting that was supposed
to notice it derived the list of advertised tools by REGEX OVER TWO SOURCE
FILES. That scrape counted 100 names; the surface the product actually
offers is 98. The two extra names -- ``mcp_read_resource`` and
``mcp_get_prompt``, literals inside a tuple in ``api_client`` -- are not
declared tools, and a call for either through the executor answers
``Unknown tool`` (measured on a pristine ``origin/main`` copy: scrape 100
names, 2 unreachable; the product's own gate 98 names, 0 unreachable). An
accounting measured against its own scrape could not see a tool that
arrived advertised and unreachable -- the very thing it says it exists to
prevent.

WHAT THIS FILE DOES. The sweep over every declared tool lives in ONE
place, ``tests/test_every_tool_is_driven_once.py``, which drives each name
through the SAME dispatcher the turn loop calls
(``api_client._doc_executor.execute``) and now also refuses an
``Unknown tool`` answer. This file holds the two things that sweep does not:
the proof that it can fail on a planted unreachable name, and the
advertised ``enter_worktree`` driven through the dispatch on a prefix of
the shape callers write.

WHY THE ASSERTIONS CAN FAIL. Two named inputs make them fail, and both are
exercised here or stated: a planted name the dispatcher does not know
(``test_the_sweep_notices_...``) shows the sweep reports an advertised but
unreachable tool rather than shrugging; and the worktree test is RED on
``origin/main``, where NO layer validated or joined the prefix, so the
advertised ``enter_worktree`` failed on a name of the shape callers write
(``probe/``) with git's own lesson about a name nobody wrote
(``probe//<suffix>``) — measured on a base copy, 2026-12-17.
"""

from __future__ import annotations

import json
import shutil
import subprocess
from pathlib import Path

import pytest

from delfin.agent import api_client as A
from test_every_tool_is_driven_once import sweep as _sweep


def _git_init(path: Path) -> None:
    """A fresh git repo with one commit -- what enter_worktree needs."""
    subprocess.run(["git", "init", "--quiet", "--initial-branch=main"],
                   cwd=str(path), check=True)
    subprocess.run(["git", "config", "user.email", "t@t"], cwd=str(path),
                   check=True)
    subprocess.run(["git", "config", "user.name", "t"], cwd=str(path),
                   check=True)
    subprocess.run(["git", "config", "commit.gpgsign", "false"],
                   cwd=str(path), check=True)
    (path / "README.md").write_text("hi\n")
    subprocess.run(["git", "add", "."], cwd=str(path), check=True)
    subprocess.run(["git", "commit", "--quiet", "-m", "init"],
                   cwd=str(path), check=True)


pytestmark = pytest.mark.skipif(
    shutil.which("git") is None, reason="git not available")


def test_the_advertised_worktree_tool_works_through_the_dispatch(tmp_path):
    """The advertised tool, driven through the real dispatcher, succeeds.

    RED ON origin/main for the reason it names: there the dispatch layer
    normalised ``branch_prefix`` itself (``.strip() or "agent"``) while the
    function it called joined prefix to suffix unchecked, so the advertised
    ``enter_worktree`` answered git's syntax lesson about a name nobody
    wrote -- measured on a pristine ``origin/main`` copy:
    ``git worktree add ... -b probe//<suffix> ... fatal: 'probe//<suffix>'
    is not a valid branch name``. On this branch ``worktree.enter_worktree``
    normalises AND validates the prefix against git (``check-ref-format``)
    in the target repository before anything is created. The dispatch still
    strips the value it hands over, which is harmless: the callee strips,
    collapses separators and defaults to ``"agent"`` itself, so the two
    agree on every shape measured (``"probe/"``, ``"  probe  "``, ``"a//b"``,
    ``""``, ``"///"``). The claim is about the ADVERTISED tool as the model
    calls it, so the call goes through ``_doc_executor.execute``.

    The control below drives the prefix the base also accepted: both trees
    must succeed on it, so the refusal above is about the name and not
    about the tool being dead.
    """
    repo = tmp_path / "repo"
    repo.mkdir()
    _git_init(repo)
    perms = A.KitToolPermissions(workspace=str(repo), mode="bypassPermissions")

    for prefix in ("probe/", "probe"):
        payload = json.loads(str(A._doc_executor.execute(
            "enter_worktree", {"repo_dir": str(repo),
                               "branch_prefix": prefix}, perms)))
        try:
            assert "error" not in payload, f"{prefix!r}: {payload}"
            assert payload["status"] == "ok", payload
            branch = payload["branch"]
            assert branch.startswith("probe/"), payload
            refs = subprocess.run(["git", "branch", "--list", branch],
                                  cwd=str(repo), capture_output=True,
                                  text=True, check=True)
            assert refs.stdout.strip(), f"{branch} is not a real ref"
            assert Path(payload["path"]).is_dir()
        finally:
            if payload.get("path"):
                A._doc_executor.execute(
                    "exit_worktree",
                    {"path": payload["path"], "keep_if_changed": False},
                    permissions=perms)


def test_the_sweep_notices_a_tool_that_is_advertised_but_unreachable(
        tmp_path):
    """The sweep must be able to fail, or the sweep proves nothing.

    A planted name the dispatcher does not know goes through the SAME
    sweep. ``mcp_read_resource`` is not chosen at random: it is one of the
    two names main's source-scrape advertised while the executor answers
    ``Unknown tool`` for them -- the defect this package's accounting
    change removes. If the sweep reported nothing here, every green sweep
    would be ceremony.
    """
    workspace = tmp_path / "ws"
    workspace.mkdir()
    (workspace / "hello.py").write_text("def main():\n    return 1\n")
    bad = _sweep({"mcp_read_resource"}, workspace)
    assert "mcp_read_resource" in bad, (
        "the sweep reported nothing for a name the dispatcher answers "
        "'Unknown tool' for -- the sweep cannot fail, so it proves nothing")
    assert "unreachable" in bad["mcp_read_resource"], bad

    # And the same sweep over a name the dispatch really does run comes
    # back clean, so the finding above is not simply every call failing.
    assert not _sweep({"read_file"}, workspace)
