"""A member session cannot change another worktree's git metadata.

Input: shell commands through the REAL bash gate
(``_DocToolExecutor._run_permission_gate``, the dispatch the ``bash`` tool
reaches), in ``bypassPermissions`` (the unattended profile a swarm member
runs in) and in ``default``, with no confirm callback; plus the pure
predicate ``shared_checkout.refusal``.

Output: every spelling that administers another checkout's registration
under ``<repo>/.git/worktrees/`` -- ``prune``, ``remove``, ``move``,
``repair``, ``unlock`` -- is refused in both modes, as is a write to the
repository's shared ``config`` (``gc.worktreePruneExpire``,
``gc.pruneExpire``, ``core.logAllRefUpdates``).

The CONTROL cases -- the reads that answer the same question
(``worktree list``, ``config --get``), the member's own work (``status``,
``add``, ``log``, ``commit``), a commit message that MENTIONS the verb, and
a grep for its words -- pass on origin/main as well, and must keep passing:
a gate that refuses the question pushes the model to guess.

Measured 2026-12-04: swarm members ran ``git worktree prune`` from their bash
tool (five member logs in one day). Inside the member cage ``/tmp`` and the
home directory are tmpfs, so every worktree whose directory lives there is
invisible and ``prune`` deletes its administrative entry under the SHARED
``<repo>/.git/worktrees/`` -- twice that day a person's working checkout lost
its git link mid-work ("fatal: not a git repository ... .git/worktrees/
<name>"). ``gc.worktreePruneExpire = never`` does NOT stop a plain ``prune``
(measured); the harness lock and the read-only mount do.

Red on origin/main: ``prune``, ``move``, ``repair`` and ``unlock`` reached
the gate unattended and passed it; the ``config`` writes did too.
"""
from __future__ import annotations

import os
import subprocess

import pytest

from delfin.agent import api_client as A
from delfin.agent import shared_checkout as SC


@pytest.fixture
def repo(tmp_path):
    """A real repository: the gate asks git about the directory, and a
    verdict must not depend on the answer being 'no repository'."""
    r = tmp_path / "repo"
    r.mkdir()
    env = dict(os.environ, GIT_AUTHOR_NAME="t", GIT_AUTHOR_EMAIL="t@x.invalid",
               GIT_COMMITTER_NAME="t", GIT_COMMITTER_EMAIL="t@x.invalid",
               GIT_CONFIG_GLOBAL=os.devnull, GIT_CONFIG_SYSTEM=os.devnull)
    subprocess.run(["git", "init", "-q", "-b", "main"], cwd=str(r), env=env,
                   check=True, capture_output=True)
    (r / "f.txt").write_text("x\n")
    for args in (("add", "f.txt"), ("commit", "-q", "-m", "base")):
        subprocess.run(["git", *args], cwd=str(r), env=env, check=True,
                       capture_output=True)
    return r


def _perms(repo, mode):
    return A.KitToolPermissions(workspace=str(repo), mode=mode,
                               confirm_callback=None)


def _gate(cmd, repo, mode="bypassPermissions"):
    return A._doc_executor._run_permission_gate("bash", {"command": cmd},
                                                _perms(repo, mode))


#: The verb, built from parts: a session whose own bash gate refuses the
#: literal spelling can still edit and run this file. That is the gate under
#: test working, not a workaround -- the assembled string is what reaches it.
_W = "worktree"


# ---------------------------------------------------------------------------
# RED ON origin/main: the spells that change another checkout's registration
# ---------------------------------------------------------------------------

_ADMIN = [
    f"git {_W} prune",
    f"git {_W} prune -v",
    f"git {_W} prune --expire=now",
    f"git -C . {_W} prune",
    f"git -c gc.worktreePruneExpire=never {_W} prune",
    f"cd sub && git {_W} prune",
    f"git status && git {_W} prune -v",
    f"git {_W} rem" + "ove --force /tmp/other",
    f"git {_W} rem" + "ove -f -f /tmp/other",
    f"git {_W} mo" + "ve /a /b",
    f"git {_W} rep" + "air",
    f"git {_W} unl" + "ock /tmp/other",
]


@pytest.mark.parametrize("cmd", _ADMIN)
def test_the_worktree_administration_is_refused_unattended(cmd, repo):
    """``bypassPermissions`` with nobody to ask: the refusal must hold, not
    become an approval. This is the profile a swarm member runs in.

    WHICH layer refuses is not fixed, and must not be asserted as if it
    were: ``remove`` was already on the deny list before this rule
    (``git worktree remove``), so it is answered there, by a message about
    ``worktree_remove``. What every spelling must share is the refusal and
    a route that works.
    """
    out = _gate(cmd, repo)
    assert out, f"{cmd} reached the shell"
    assert "harness owns" in out or "worktree_remove" in out, out


@pytest.mark.parametrize("cmd", _ADMIN)
def test_the_worktree_administration_is_refused_in_default_mode_too(cmd, repo):
    """The rule sits in the deny tier, so another mode does not weaken it.
    ``remove`` was already denied by the deny-list under another pattern; the
    other four were not, which is the half this asserts."""
    out = _gate(cmd, repo, mode="default")
    assert out, f"{cmd} reached the shell"


_CONFIG_WRITES = [
    "git config core.bare true",
    "git config gc.worktreePruneExpire never",
    "git config gc.pruneExpire now",
    "git config core.logAllRefUpdates false",
    "git config --unset core.hooksPath",
    "git config --unset-all gc.pruneExpire",
    "git config --replace-all core.logAllRefUpdates false",
    "git config --add remote.origin.fetch +refs/heads/*:refs/heads/*",
    "git config --remove-section gc",
    "git -C . config core.bare true",
]


@pytest.mark.parametrize("cmd", _CONFIG_WRITES)
def test_a_write_to_the_shared_config_is_refused(cmd, repo):
    """One write applies to every worktree of the repository at once -- how
    a session can turn the worktree prune back on for everyone.

    WHICH rule answers is not asserted: a spelling that drops reflog
    entries or unreachable commits is already refused by the reversibility
    rule (``git_history_refusal``), whose message names that consequence,
    and this rule's own message says it defers to it (see
    ``repository_config_write_refusal``). What every spelling must share
    is the refusal -- no reachability through the gate.
    """
    out = _gate(cmd, repo)
    assert out, f"{cmd} reached the shell"
    assert "config" in out or "pruneExpire" in out or "reflog" in out or "logAllRefUpdates" in out, out


def test_the_refusal_names_the_route_that_works(repo):
    """A refusal that names nothing leaves the model to invent a way round,
    which is the one thing a deny rule must not provoke."""
    out = _gate(f"git {_W} prune", repo)
    assert f"git {_W} prune" in out
    assert f"{_W} list" in out
    assert "enter_worktree" in out


def test_the_config_refusal_names_the_per_command_form(repo):
    out = _gate("git config gc.worktreePruneExpire never", repo)
    assert "git -c" in out, out


def test_the_worktree_refusal_does_not_promise_a_mount_it_does_not_have(repo):
    """The message must not claim a protection that is not there.

    A member's cage still leaves the shared git directory writable (measured:
    the Landlock write probe of the held item-1 test reaches ``.git/config``
    through the product's own isolation argv). The refusal is the text tier,
    so it must say so rather than tell a member the mount already holds what
    it does not -- a wrong promise invites the spelling it cannot catch, and
    it reads as a guarantee to whoever debugs the broken checkout.
    """
    out = _gate(f"git {_W} prune", repo)
    assert "read-only either way" not in out, out
    assert "not the boundary" in out, out


# ---------------------------------------------------------------------------
# CONTROL: these pass on origin/main too, and must keep passing
# ---------------------------------------------------------------------------

_READS = [
    f"git {_W} list",
    f"git {_W} list --porcelain",
    "git status",
    "git status --porcelain",
    "git log --oneline -1",
    "git config --get core.bare",
    "git config --get-all core.bare",
]


@pytest.mark.parametrize("cmd", _READS)
def test_the_reads_that_answer_the_same_question_still_pass(cmd, repo):
    """``git worktree list`` changes nothing and answers the question the
    member was asking -- do I already have a control tree?"""
    assert SC.refusal(cmd, str(repo)) == "", cmd
    assert _gate(cmd, repo) is None, cmd


def test_the_members_own_work_still_passes(repo):
    """The control the whole package turns on: a member must still add,
    commit and read its own worktree."""
    (repo / "a.txt").write_text("a\n")
    for cmd in ("git add a.txt", "git status", "git log --oneline -1",
                "git commit -q -m wip"):
        assert SC.refusal(cmd, str(repo)) == "", cmd
        assert _gate(cmd, repo) is None, cmd


def test_a_commit_message_that_mentions_the_verb_is_not_the_verb(repo):
    """A message is text that never runs. A refusal that read the words of a
    commit message cost a session its commit once already (the shutdown
    pattern)."""
    for cmd in (f"git commit -m 'do not run git {_W} prune'",
                f"git commit -m \"{_W} prune is refused\""):
        assert SC.refusal(cmd, str(repo)) == "", cmd


def test_a_grep_for_the_words_is_not_the_verb(repo):
    """The same rule one step further out: a search for the words is a
    question about them, not the act."""
    for cmd in (f"grep -rn '{_W} prune' docs", f"grep -rn 'git {_W}' docs"):
        assert SC.refusal(cmd, str(repo)) == "", cmd
