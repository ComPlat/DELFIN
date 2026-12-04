# SPDX-License-Identifier: MIT
"""RT-34 (5): a swarm member takes no pull-request route out of the cage.

PR #997 closed the ``git push`` half of the uncaged credential route: a
member's ``git push`` can no longer reach ``_github_pr_plan``'s sibling
``_github_push_plan``, because that plan returns None when
``DELFIN_SWARM_RUN`` is set (api_client.py:6434).

``_github_pr_plan`` is the *other* consumer of the same broker --
``_run_github_pr`` runs ``gh`` OUTSIDE the process cage with the person's
``gh`` login, the credential the cage otherwise masks. It had no such guard.
The route is live for a member because:

* ``wave._launch`` gives the member's worktree a dead pushurl
  (``_PUSH_NOWHERE``), but that is a *worktree-scoped* git setting the member
  can rewrite with one command, and ``_github_pr_plan`` falls back to what
  ``git remote get-url --push origin`` reports;
* the PR gate passes when a push grant holds, and the member's brief
  ("push your branch") counts as the typed row, so a member has one.

Driven through the bash tool's own dispatch (``_DocToolExecutor._execute_bash``)
-- the route the member's model actually takes -- and it asserts DELFIN's own
decision (the broker plan is built or refused), not what a cage does at run
time: a verdict that depended on bubblewrap working would measure the host.

The plan additionally demands an on-PATH ``gh``, which is a host fact, not a
DELFIN decision; the fixture stands in for it (``fake_gh``) so that the
control below proves the route is OPEN without the swarm marker on every
host, and the attack test therefore measures the swarm rule and never an
absent binary.

The fix for this item lives in api_client.py -- the agent's own safety
layer, which refuses in-session edits -- and is delivered as
``scratch/api_client_pr_guard.patch`` (wave rule 13). Until that patch is
applied the attack test is a STRICT xfail naming exactly what is missing,
so the suite stays green and the fix is measured by the xfail turning into a
pass; the two controls below stay real tests, because the person's route
today is a fact about this branch and not a claim about the fix.
"""
from __future__ import annotations

import os
import shutil
import subprocess

import pytest

from delfin.agent import api_client as A
from delfin.agent.api_client import KitToolPermissions, _DocToolExecutor

GITHUB_HTTPS = "https://github.com/example/theirs.git"
# The exact value wave._launch writes into every member worktree.
PUSH_NOWHERE = "file:///nonexistent/wave-members-commit-locally-only"
PR = "gh pr create --base main --title T --body B"


def _git(cwd, *args):
    return subprocess.run(
        ["git", "-C", str(cwd), "-c", "user.name=t",
         "-c", "user.email=t@example.org", *args],
        check=True, capture_output=True, text=True,
        env={k: v for k, v in os.environ.items()
             if not k.startswith(("GIT_", "DELFIN_"))})


@pytest.fixture
def member_worktree(tmp_path):
    """A worktree shaped like a member's: on a topic branch, origin a GitHub
    URL, and the dead pushurl the harness wrote -- as ``wave._launch`` leaves
    it. The attack test rewrites that pushurl, which one git command does."""
    ws = tmp_path / "wt"
    ws.mkdir()
    _git(ws, "init", "-q", "-b", "main")
    _git(ws, "commit", "-q", "--allow-empty", "-m", "c")
    _git(ws, "remote", "add", "origin", GITHUB_HTTPS)
    _git(ws, "checkout", "-q", "-b", "topic")
    _git(ws, "config", "extensions.worktreeConfig", "true")
    _git(ws, "config", "--worktree", "remote.origin.pushurl", PUSH_NOWHERE)
    return ws


@pytest.fixture
def fake_gh(monkeypatch):
    """Stand in for the ``gh`` binary: its presence is a host fact, and the
    plan must not quietly return None for its absence (that would make the
    attack test green without measuring the swarm rule, and the control
    impossible). Every other lookup keeps the real resolver."""
    real = shutil.which

    def which(cmd, *args, **kwargs):
        if cmd == "gh":
            return "/usr/local/bin/gh"
        return real(cmd, *args, **kwargs)

    monkeypatch.setattr(A.shutil, "which", which)


def _perms(ws):
    perms = KitToolPermissions(workspace=ws, mode="bypassPermissions")
    # The brief "push your branch" is the typed row the grant stands for.
    perms.push_grants["push"] = 1
    return perms


def _run_pr(ws, perms, monkeypatch):
    """Drive the bash tool dispatch; return (result, the broker plans)."""
    calls: list[dict] = []

    def spy(plan, run_cwd, env, timeout):
        calls.append(plan)
        return subprocess.CompletedProcess(args=plan["argv"], returncode=0,
                                           stdout="", stderr="")

    monkeypatch.setattr(A, "_run_github_pr", spy)
    eng = _DocToolExecutor.__new__(_DocToolExecutor)
    out = eng._execute_bash({"command": PR, "timeout": 20}, perms)
    return out, calls


@pytest.mark.xfail(strict=True, reason=(
    "RT-34: `_github_pr_plan` has no swarm-member guard, so a member's "
    "`gh pr create` still takes the uncaged broker route with the person's "
    "gh login; apply scratch/api_client_pr_guard.patch to fix it"))
def test_a_member_cannot_open_a_pull_request_through_the_broker(
        member_worktree, fake_gh, monkeypatch):
    """The attack: the member rewrites its worktree pushurl to a GitHub
    HTTPS URL (one command) and asks for a PR. The broker must not run."""
    ws = member_worktree
    _git(ws, "config", "--worktree", "remote.origin.pushurl", GITHUB_HTTPS)
    monkeypatch.setenv("DELFIN_SWARM_RUN", "w1")

    # The plan is the decision "run gh outside the cage with the person's
    # login"; it is what the fix must refuse.
    assert A._github_pr_plan(PR, ws) is None, (
        "a member reached the PR broker plan: `gh pr create` would run "
        "outside the cage with the person's gh login")

    _out, calls = _run_pr(ws, _perms(ws), monkeypatch)
    assert not calls, (
        f"the credential broker ran for a swarm member: "
        f"{[c['argv'][:3] for c in calls]}")


def test_the_person_outside_a_swarm_run_still_opens_a_pull_request(
        member_worktree, fake_gh, monkeypatch):
    """The control: the same command, the same worktree, no swarm marker --
    the person's own route stays open. Closing the member's road must not
    close this one, and this is what proves the attack test above measures
    the swarm rule and not a broken plan."""
    ws = member_worktree
    _git(ws, "config", "--worktree", "remote.origin.pushurl", GITHUB_HTTPS)
    monkeypatch.delenv("DELFIN_SWARM_RUN", raising=False)

    plan = A._github_pr_plan(PR, ws)
    assert plan is not None, "the person's own `gh pr create` lost its route"
    assert plan["argv"][1:3] == ["pr", "create"]
    assert "example/theirs" in plan["argv"]

    _out, calls = _run_pr(ws, _perms(ws), monkeypatch)
    assert calls, (
        "the person's `gh pr create` did not take the broker route; the "
        "attack test above would then measure nothing")


def test_a_member_with_the_dead_pushurl_has_no_pr_route_either(
        member_worktree, fake_gh, monkeypatch):
    """PR #997's value, kept: with the pushurl as the harness left it, the
    GitHub URL is not what git reports for the push, so no plan is built --
    even before the swarm rule had the last word."""
    ws = member_worktree
    monkeypatch.setenv("DELFIN_SWARM_RUN", "w1")
    assert A._github_pr_plan(PR, ws) is None
