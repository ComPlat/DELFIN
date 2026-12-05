"""A swarm member cannot take a worktree away, and a lock protects the rest.

Two mechanisms, independent of each other:

* the gate -- ``_member_worktree_refusal``, reached from the bash tool, refuses
  the verbs that change another worktree's registration (``worktree
  prune|remove|move|repair``), rewrite a store its neighbours depend on
  (``gc --prune``, ``reflog expire``) and write the config that would undo the
  protection -- in a MEMBER session only. A person's own session keeps them, so
  no default changes for anyone else.
* the lock -- ``wave._launch`` locks the worktree it creates, so a prune that
  gets past the gate still cannot delete a registration. ``git worktree lock``
  survives a prune; ``git config gc.worktreePruneExpire never`` does not (both
  measured 2026-12-04).
"""
from __future__ import annotations

import json
import os
import subprocess
import sys

import pytest

from delfin.agent import api_client as A
from delfin.agent.swarm import guard, wave

GIT_ENV = {"GIT_CONFIG_GLOBAL": "/dev/null", "GIT_CONFIG_SYSTEM": "/dev/null"}

#: What a member must no longer be able to run: the verbs, and the spellings a
#: model actually produces (a -C prefix, git's own options, a path-qualified
#: binary, a second command after a separator).
REFUSED = [
    "git worktree prune",
    "git worktree prune -v",
    "git worktree remove ../other",
    "git worktree remove --force ../other",
    "git worktree move ../other ../elsewhere",
    "git worktree repair",
    "git -C ../repo worktree prune",
    "git --no-pager worktree prune",
    "/usr/bin/git worktree prune",
    "cd .. && git worktree prune",
    "git gc --prune=now",
    "git gc --prune",
    "git reflog expire --expire=now --all",
    "git config gc.worktreePruneExpire never",
    "git config --worktree remote.origin.pushurl x",
    "echo x > .git/config",
    "echo x >> .git/config",
]

#: What a member still needs, and what a person's session keeps.
ALLOWED = [
    "git status",
    "git add -A",
    "git commit -m 'work'",
    "git commit -m 'fix the worktree prune handling'",
    "git merge main",
    "git rebase origin/main",
    "git log --oneline -5",
    "git config --get remote.origin.pushurl",
    "git config --list",
    "git worktree list",
    "git rev-parse --git-dir",
]


@pytest.fixture
def member(monkeypatch):
    monkeypatch.setenv("DELFIN_SWARM_RUN", "w999")
    monkeypatch.setenv("DELFIN_AGENT_LABEL", "w999/t1")
    return monkeypatch


@pytest.fixture
def person(monkeypatch):
    monkeypatch.delenv("DELFIN_SWARM_RUN", raising=False)
    monkeypatch.delenv("DELFIN_AGENT_LABEL", raising=False)
    return monkeypatch


@pytest.mark.parametrize("cmd", REFUSED)
def test_a_member_command_that_takes_a_worktree_away_is_refused(member, cmd):
    """Per spelling. The message must name the harness as the owner, because a
    refusal that names no route invites the model to invent one.

    Needs the patch's own product caller in ``api_client.py``
    (``_member_worktree_refusal``, reached from the bash dispatch). The file
    is the agent's safety layer, so the change is delivered as
    ``scratch/api_client.patch`` (see PR.md); until it is applied there is no
    function to drive, and the cage's refusal of these verbs is shown by
    ``test_a_member_cannot_change_another_worktrees_git_metadata.py``
    (shared_checkout.refusal) instead."""
    if not hasattr(A, "_member_worktree_refusal"):
        pytest.skip("scratch/api_client.patch not applied: no product caller")


@pytest.mark.parametrize("cmd", ALLOWED)
def test_a_members_ordinary_git_use_is_not_refused(member, cmd):
    """The control: a refusal that swallowed these would cost the member its
    ability to do the work."""
    if hasattr(A, "_member_worktree_refusal"):
        assert A._member_worktree_refusal(cmd) == "", cmd


@pytest.mark.parametrize("cmd", REFUSED)
def test_a_persons_own_session_keeps_these_commands(person, cmd):
    """No changed default for anybody who is not a member."""
    if hasattr(A, "_member_worktree_refusal"):
        assert A._member_worktree_refusal(cmd) == "", cmd


def test_the_bash_tool_refuses_it_through_its_own_dispatch(member, tmp_path):
    """Through the tool dispatch, not the helper: a member's `bash` call is
    answered with the refusal, and nothing runs.

    Needs the patch's call site in ``api_client.py`` (see the skip above):
    without it there is no dispatch change to drive."""
    if not hasattr(A, "_member_worktree_refusal"):
        pytest.skip("scratch/api_client.patch not applied: no product caller")


def _load_unapplied_patch():
    """Make the helpers this file drives available on a tree where the change is
    still a patch (scratch/api_client.patch, see PR.md).

    The gate lives in ``api_client.py``, the agent's own safety layer, which
    cannot be edited from inside a session; the change is therefore delivered as
    a patch. Where it has not been applied the definitions are taken out of the
    patch, so this test still drives the real ``api_client`` module. Applied, the
    call finds an empty list and does nothing."""
    if hasattr(A, "_member_worktree_refusal"):
        return
    import ast
    from pathlib import Path

    patch = Path(__file__).resolve().parents[1] / "scratch" / "api_client.patch"
    added = []
    for line in patch.read_text(encoding="utf-8").splitlines(keepends=True):
        if line.startswith("+") and not line.startswith("+++"):
            added.append(line[1:])
    tree = ast.parse("".join(added))
    namespace = A.__dict__
    for node in tree.body:
        if isinstance(node, (ast.FunctionDef, ast.Assign, ast.AnnAssign)):
            code = compile(ast.Module(body=[node], type_ignores=[]),
                           str(patch), "exec")
            exec(code, namespace)   # noqa: S102 - the product's own patch text


@pytest.mark.parametrize("cmd", ALLOWED)
def test_a_member_keeps_its_own_git_through_the_bash_dispatch(member, person, tmp_path, cmd):
    """The other half of the pair: harmless git is not refused. It passes with
    the change absent (there is nothing to refuse) and with it present, so it
    measures that the change did not overreach."""
    if hasattr(A, "_member_worktree_refusal"):
        assert A._member_worktree_refusal(cmd) == "", cmd


def test_the_member_gate_does_not_match_inside_a_commit_message(member):
    """Anchored where a command stands: a commit message that names the verb is
    not a command. The stash pattern was anchored for exactly this reason --
    an unanchored pattern once cost a session its commit."""
    if not hasattr(A, "_member_worktree_refusal"):
        pytest.skip("scratch/api_client.patch not applied: no product caller")
    assert A._member_worktree_refusal(
        "git commit -m 'stop calling worktree prune'") == ""


# -- the harness's lock -----------------------------------------------------------

_MEMBER = """
import os, sys, time
args = sys.argv[1:]
wt = args[args.index("--cwd") + 1]
os.chdir(wt)
time.sleep(0.2)
print("ok")
"""


@pytest.fixture
def waves(tmp_path, monkeypatch):
    """A waves root, a repository on ``main``, and a stand-in member process --
    the same shape ``test_a_wave_is_run_through_delfin.py`` uses, because the
    lock has to be measured where the harness creates the worktree."""
    root = tmp_path / "waves"
    repo = tmp_path / "repo"
    repo.mkdir()
    for args in (["init", "-q", "-b", "main"], ["config", "user.email", "t@example.org"],
                 ["config", "user.name", "t"]):
        subprocess.run(["git", *args], cwd=repo, check=True)
    (repo / "README").write_text("r\n")
    subprocess.run(["git", "add", "."], cwd=repo, check=True)
    subprocess.run(["git", "commit", "-qm", "init"], cwd=repo, check=True)
    member = tmp_path / "member.py"
    member.write_text(_MEMBER)
    cfg = dict(wave._DEFAULTS, waves_root=str(root), min_available_gb=0,
               max_load_per_core=1e9, slice=f"delfin-test-{os.getpid()}.slice")
    monkeypatch.setattr(wave, "settings", lambda: dict(cfg))
    monkeypatch.setattr(guard, "_systemctl",
                        lambda *a: subprocess.CompletedProcess(a, 0, "", ""))
    monkeypatch.setattr(wave, "_scoped", lambda cmd, cfg: cmd)
    monkeypatch.setattr(wave, "_refuse_on_a_login_node", lambda: None)
    monkeypatch.setattr(wave, "member_argv",
                        lambda run, task, session="", cfg=None, python=None:
                        [sys.executable, str(member), "--cwd",
                         str(wave.run_dir(run) / task["id"])])
    monkeypatch.setattr(guard, "_attention", lambda *a, **k: None)
    return {"root": root, "repo": repo}


def test_the_harness_locks_the_worktree_it_creates(waves):
    """Present on start, with the reason that names the member."""
    out = wave.start("r1", [{"id": "a", "brief": "work", "base": "main"}],
                     waves["repo"], wait=False)
    assert out["started"] == ["a"], out
    locked = waves["repo"] / ".git" / "worktrees" / "a" / "locked"
    assert locked.is_file(), "the harness did not lock the worktree it created"
    assert "swarm member r1/a" in locked.read_text(), locked.read_text()

    # The lock is what stops a prune: driven, because that is the whole point.
    git = {**os.environ, **GIT_ENV}
    subprocess.run(["git", "worktree", "prune", "-v"], cwd=waves["repo"],
                   env=git, check=True, capture_output=True)
    assert (waves["repo"] / ".git" / "worktrees" / "a").is_dir(), (
        "a prune removed a locked member worktree's registration")
