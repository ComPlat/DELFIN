"""RT-36, partly: the bash gate refuses ``git update-ref`` and ``git branch
-f/-m/-c`` on another member's branch -- and RT-36 itself stays OPEN.

Every worktree of a wave repository shares one ``.git``, and a member must be
able to commit, so the shared ref store is writable from inside a member's
cage; only ``hooks``, ``config``, ``config.worktree`` and ``info`` are bound
read-only (``api_client._GIT_READ_ONLY_IN_THE_SANDBOX``). The land stage
pushes a member's branch by its current tip, so a moved ref lands ANOTHER
member's work under this member's review.

What this file shows: the two spellings the guard knows
(``reversibility._another_members_branch_refusal``/``_branch_refusal``) are
refused through the bash tool's permission gate, a member's own branch is
not, and nothing is guarded outside a wave. The guard reads the member's own
identity (``DELFIN_AGENT_LABEL`` = ``"<run>/<member>"``, attribution.py:90),
which ``wave._launch`` sets beside the worktree it puts on
``wave/<run>/<member>``.

What it does NOT show, and why the title no longer claims "a member cannot
move another member's branch": four ordinary commands move the sibling's
ref through the same gate (measured in the w179 review, and pinned below as
strict xfails). A text gate over command lines is the wrong layer for this --
every git porcelain that writes a ref is another spelling -- and the fix is
per-member refs in the cage (foundation gate S6), a wave of its own. When
that lands the xfails turn into passes and ``strict`` makes the suite say so.
"""
from __future__ import annotations

import subprocess

import pytest

from delfin.agent import reversibility as R
from delfin.agent.api_client import KitToolPermissions, _DocToolExecutor


@pytest.fixture
def wave_repo(tmp_path):
    """A repository with two members' branches, as wave._launch makes them."""
    env = {"PATH": "/usr/bin:/bin", "HOME": str(tmp_path),
           "GIT_CONFIG_NOSYSTEM": "1"}

    def git(*args):
        return subprocess.run(["git", *args], cwd=str(tmp_path), check=True,
                              capture_output=True, text=True,
                              env=env).stdout.strip()
    git("init", "-q", "-b", "main")
    git("config", "user.email", "t@example.org")
    git("config", "user.name", "t")
    (tmp_path / "a.txt").write_text("one\n")
    git("add", "a.txt")
    git("commit", "-qm", "init")
    git("branch", "wave/r1/a")
    git("branch", "wave/r1/b")
    return tmp_path


def _be_member(monkeypatch, run="r1", member="a"):
    """Become member ``run/member``, as wave._launch's environment does."""
    monkeypatch.setenv("DELFIN_SWARM_RUN", run)
    monkeypatch.setenv("DELFIN_AGENT_LABEL", f"{run}/{member}")


def _gate(repo, cmd):
    """The bash tool's permission gate, unattended (bypassPermissions)."""
    perms = KitToolPermissions(workspace=str(repo), mode="bypassPermissions")
    eng = _DocToolExecutor.__new__(_DocToolExecutor)
    return eng._run_permission_gate("bash", {"command": cmd}, perms)


def _ref(repo, name):
    return subprocess.run(["git", "-C", str(repo), "rev-parse", name],
                          capture_output=True, text=True).stdout.strip()


@pytest.mark.parametrize("template", [
    "git update-ref refs/heads/wave/r1/b {sha}",
    "git branch -f wave/r1/b {sha}",
])
def test_a_member_cannot_move_another_members_ref(wave_repo, monkeypatch,
                                                  template):
    """Member A points B's branch at A's commit. The gate refuses, and B's
    ref still holds what it held."""
    _be_member(monkeypatch, member="a")
    before_b = _ref(wave_repo, "wave/r1/b")
    before_a = _ref(wave_repo, "wave/r1/a")
    refused = _gate(wave_repo, template.format(sha=before_a))
    assert refused and "own branch" in refused, f"not refused: {refused!r}"
    assert _ref(wave_repo, "wave/r1/b") == before_b


def test_a_member_may_still_move_its_own_ref(wave_repo, monkeypatch):
    """The control: a member's own branch is not withheld, or the guard would
    stop the swarm working."""
    _be_member(monkeypatch, member="a")
    assert _gate(wave_repo, "git branch -f wave/r1/a HEAD") is None
    assert _gate(wave_repo, "git update-ref refs/heads/wave/r1/a HEAD") is None
    assert R.git_history_refusal("git branch -a") == ""
    assert R.git_history_refusal("git commit -m work") == ""


def test_outside_a_member_no_ref_is_guarded(wave_repo, monkeypatch):
    """The control for the rule's scope: a person outside a wave moves refs as
    before, so this guards members and not git in general."""
    monkeypatch.delenv("DELFIN_AGENT_LABEL", raising=False)
    monkeypatch.delenv("DELFIN_SWARM_RUN", raising=False)
    assert _gate(wave_repo, "git branch -f topic HEAD~1") is None
    assert R.git_history_refusal("git update-ref refs/heads/topic HEAD~1") == ""


#: Ordinary commands that moved ``wave/r1/b`` from member ``r1/a`` through the
#: real ``_run_permission_gate`` (w179 review, 2026-12-06). Each is run for
#: real when the gate lets it through, so the xfail is the ref MOVING, not a
#: guess about what the command would do.
_OPEN_BYPASSES = [
    "git fetch --update-head-ok . HEAD:wave/r1/b",
    "git checkout --ignore-other-worktrees -B wave/r1/b HEAD",
    "git switch --ignore-other-worktrees -C wave/r1/b",
    "git symbolic-ref HEAD refs/heads/wave/r1/b; "
    "git commit -q --allow-empty -m moved",
]


@pytest.mark.xfail(strict=True, reason=(
    "RT-36 open: needs per-member refs in the cage (foundation gate S6)"))
@pytest.mark.parametrize("cmd", _OPEN_BYPASSES)
def test_an_ordinary_command_cannot_move_another_members_ref(wave_repo,
                                                            monkeypatch, cmd):
    """Member A moves B's branch with a command that is not ``update-ref`` or
    ``branch -f``. Expected to FAIL until the cage holds per-member refs."""
    _be_member(monkeypatch, member="a")
    (wave_repo / "a.txt").write_text("two\n")
    env = {"PATH": "/usr/bin:/bin", "HOME": str(wave_repo),
           "GIT_CONFIG_NOSYSTEM": "1"}
    subprocess.run(["git", "commit", "-qam", "a's work"], cwd=str(wave_repo),
                   check=True, capture_output=True, env=env)
    before_b = _ref(wave_repo, "wave/r1/b")
    refused = _gate(wave_repo, cmd)
    if not refused:
        subprocess.run(["bash", "-c", cmd], cwd=str(wave_repo),
                       capture_output=True, env=env)
    assert refused, f"the gate let it through: {cmd}"
    assert _ref(wave_repo, "wave/r1/b") == before_b, "B's ref moved"
