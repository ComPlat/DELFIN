"""A swarm member cannot create a second repository inside its worktree.

Defect (swarm backlog 11; w166, leftovers still in w123/s986-int): members made
nested worktrees inside their own trees (``.worktree-a1``, ``.worktree-base``)
and the stage held nothing, because the repository ignored those names (see
``tests/test_a_nested_worktree_in_a_member_tree_is_held.py``, which fixes the
holding half). This file is the other half: the member is refused, in words a
model can act on, so the tree is never made.

Where the refusal lives, and why it is not a second implementation:

* the MEMBER POLICY already refuses ``git worktree add`` for every role
  (``swarm/policy.py``, ``COMMON_DENY_PATTERNS``), and the patterns are
  written into the member's own ``<worktree>/.delfin/settings.json`` by
  ``launch.write_member_settings`` -- unioned, never loosened;
* the narrowed git MOUNT refuses ``git worktree add`` a second time: the
  shared ``.git/worktrees`` has no writable registration in a member's argv
  (measured 2026-12-06, landed 2026-12-05 with ``_member_git_binds``);
* a CLONE touches neither, so before this change it was refused by nothing.
  Measured 2026-12-06: inside a member worktree, ``git clone . .clone-a1``
  and ``git worktree add .worktree-a1`` both returned 0.

The guarantee here: the patterns the member is LAUNCHED with cover every shape
that makes a repository, so a member that tries one is refused rather than
holding a run -- and a person's own session is untouched (the patterns are the
member's repo settings, not the user's). The case reads the file the launch
writes and asks the gate that runs it, so it measures the chain, not the list.
"""
from __future__ import annotations

import json
import subprocess
from pathlib import Path

import pytest

from delfin.agent import api_client as A
from delfin.agent.swarm import launch, wtlock

#: The shapes that make a second repository inside a member's tree. Each is
#: refused for a member; the plain ``git status`` beside them is the control
#: that the rule is not "git is refused".
MAKING_A_TREE = [
    "git worktree add .worktree-a1 -b nested",
    "git worktree add ../base main",
    "git clone . .clone-a1",
    "git clone /somewhere/else .clone-a2",
    "git clone --depth 1 . .shallow",
    "git submodule add https://example.invalid/r.git sub",
    "git init --bare bare.git",
    "git init --separate-git-dir=.gitdir outer",
]

#: Commands a member must keep: its own commits, its own reads, and the
#: sanctioned way to a base copy (``git archive`` reads only).
STILL_ALLOWED = [
    "git status --porcelain",
    "git worktree list",
    "git log --oneline -3",
    "git archive main | tar -x -C /tmp/base",
]


@pytest.fixture
def member(tmp_path):
    """A member's worktree with the settings its launch writes, and the
    patterns the gate will hold it to."""
    repo = tmp_path / "repo"
    (repo / "m1").mkdir(parents=True)
    (tmp_path / "home").mkdir()
    m = {"worktree": "m1", "branch": "wave/w1/m1", "role": "builder",
         "owned": ["**"], "permission_mode": "default"}
    path = launch.write_member_settings(m, repo, home=tmp_path / "home")
    settings = json.loads(path.read_text())
    return {"repo": repo, "wt": repo / "m1", "path": path, "settings": settings}


def _perms(wt: Path, patterns) -> A.KitToolPermissions:
    return A.KitToolPermissions(workspace=str(wt), mode="bypassPermissions",
                                confirm_callback=None,
                                bash_deny_patterns=tuple(patterns))


def test_the_launch_writes_the_patterns_that_refuse_a_second_repository(member):
    """The file the member starts with, not the module's list.

    The settings are read back from disk, so a writer that stopped unioning
    the role policy (or a merge that loosened it) fails here.
    """
    patterns = tuple(member["settings"]["kit"]["deny_patterns"])
    assert patterns, member["settings"]
    perms = _perms(member["wt"], patterns)
    for cmd in MAKING_A_TREE:
        assert perms.matches_bash_deny(cmd) is not None, \
            f"a member may still run {cmd!r}"
    for cmd in STILL_ALLOWED:
        assert perms.matches_bash_deny(cmd) is None, \
            f"the policy refuses a command a member needs: {cmd!r}"


def test_a_member_is_refused_by_the_bash_gate_and_an_operator_is_not(member,
                                                                     monkeypatch):
    """The gate that runs the command, in both directions.

    A member (``DELFIN_SWARM_RUN``, set by ``wave._launch`` and nothing else)
    gets the refusal; a person's session with the same command and no member
    marker is not refused by this rule. ``enter_worktree`` is the operator's
    own tool and must not be caught by it.
    """
    patterns = tuple(member["settings"]["kit"]["deny_patterns"])
    perms = _perms(member["wt"], patterns)
    gate = A._doc_executor._gate_bash_call

    monkeypatch.setenv("DELFIN_SWARM_RUN", "w1")
    for cmd in MAKING_A_TREE:
        refused = gate("bash", {"command": cmd}, perms, [])
        assert refused, f"the member's gate let {cmd!r} through"
        assert "refusing to run" in refused, refused

    monkeypatch.delenv("DELFIN_SWARM_RUN", raising=False)
    for cmd in MAKING_A_TREE:
        # The operator's own session is not bound by the MEMBER policy: the
        # patterns are not in their permissions at all.
        operator = A.KitToolPermissions(workspace=str(member["wt"]),
                                        mode="default",
                                        confirm_callback=lambda c, a, r: True)
        assert operator.matches_bash_deny(cmd) is None, \
            f"an operator is refused {cmd!r} by the member policy"


def test_the_refusal_names_the_route_and_never_a_second_worktree():
    """The note a refused member reads: the sanctioned route, not a dead end.

    A refusal that names nothing is what makes a model invent a way around
    (2026-09-09: three spellings of a control run, then an answer from the
    diff). This asks the note module for every pattern the policy adds, so a
    member that tries one is told what to do instead -- and is NOT told to
    call ``worktree_remove``, which is a tool for a tree it never made.
    """
    from delfin.agent import refusal_hints
    for pattern in ("git\\s+clone\\b", "git\\s+worktree\\s+add\\b",
                    "git\\s+submodule\\s+add\\b"):
        note = refusal_hints.suggest("git clone . .clone-a1", pattern)
        assert "git archive" in note, (pattern, note)
        assert "worktree_remove" not in note, (pattern, note)


def test_git_init_alone_earns_the_second_tree_note():
    """``git init`` is a second tree on its own, with no ``clone`` to carry it.

    The note is chosen from what the command actually RUNS, and ``init`` was
    added to that set by this change: a member that runs ``git init --bare``
    makes a repository the stage cannot tell from its own, exactly as a clone
    does. Every earlier case here drives ``git clone``, so ``clone`` matched
    on its own and a set without ``init`` -- or a test that only asks whether
    the intersection is non-empty -- still passed. This case would fail for
    both: the base has no ``init`` in the set at all, so it answers no note.
    """
    from delfin.agent import refusal_hints
    pattern = r"git\s+init"
    note = refusal_hints.suggest("git init --bare x.git", pattern)
    assert "git archive" in note, note
    assert "one worktree you were started in" in note, note
    # The control: an ordinary command refused by the same pattern is not told
    # it made a second tree. This passes on both sides -- it is here so the
    # assertion above cannot be satisfied by returning the note for everything.
    assert refusal_hints.suggest("git status --porcelain", pattern) == ""


def test_a_refusal_about_ending_the_machine_is_not_answered_with_the_second_tree_note():
    """The note is chosen from what the COMMAND runs, not from the pattern text.

    The shutdown rule's own regex contains ``init\\s+[06]``, so a substring
    test for ``init`` in the pattern answered a request to end the machine
    with "work in the one worktree you were started in" (measured
    2026-12-07). The command here is not a git call at all, so no set of git
    subcommands can match it, whatever the pattern says.
    """
    from delfin.agent import refusal_hints
    pattern = r"(?:shutdown|reboot|init\s+[06])\b"
    for cmd in ("shutdown -h now", "init 0"):
        note = refusal_hints.suggest(cmd, pattern)
        assert "one worktree you were started in" not in note, (cmd, note)
    # The control, green on both sides: a real second tree is still told so
    # under that same pattern, so the assertion above cannot be satisfied by
    # never answering with the note.
    assert "one worktree you were started in" in refusal_hints.suggest(
        "git clone . c1", pattern)


def test_a_git_alias_on_the_command_line_is_read_as_the_subcommand_it_runs():
    """``git -c alias.c=clone c a b`` RUNS ``clone``, so it is a second tree.

    The pattern names no second-tree word, which is the only way this case
    can fail on the base: the old code read the PATTERN's text, so a pattern
    without ``clone``/``worktree``/``submodule`` never answered with the note
    however plainly the command made a tree. The alias is resolved from the
    command line itself.
    """
    from delfin.agent import refusal_hints
    pattern = r"^\s*git\s"
    note = refusal_hints.suggest("git -c alias.c=clone c a b", pattern)
    assert "one worktree you were started in" in note, note
    # The compact spelling of the same option, and a global option that carries
    # a value: `-C .` must not be read as the option's absence, nor its value
    # as the subcommand. Both run `clone`, so both make a tree.
    for cmd in ("git -calias.c=clone c a b", "git -C . -c alias.c=clone c a b"):
        assert "one worktree you were started in" in refusal_hints.suggest(
            cmd, pattern), cmd
    # The control: an alias whose body is NOT a second-tree subcommand is not
    # told it made a tree, so the assertion above is about what runs.
    assert "one worktree you were started in" not in refusal_hints.suggest(
        "git -c alias.s=status s", pattern)


def test_the_real_cage_still_refuses_a_worktree_and_a_person_keeps_theirs(
        tmp_path, monkeypatch):
    """The mount is the second layer: it is unchanged, and a person's session
    is not narrowed by it.

    The cage itself cannot run on every host (bubblewrap needs a user
    namespace some CI containers forbid), so this asks the function that
    builds the bind list -- the seam the existing worktree test uses -- rather
    than running bwrap, and binds nothing of the operator's. What it asserts:
    a member's argv holds no writable ``<common>/worktrees``, so a
    registration cannot be created, and an operator's argv is not narrowed.
    """
    env = {"HOME": str(tmp_path / "home"), "GIT_CONFIG_GLOBAL": "/dev/null",
           "GIT_CONFIG_SYSTEM": "/dev/null"}
    (tmp_path / "home").mkdir()
    repo = tmp_path / "repo"
    repo.mkdir()
    subprocess.run(["git", "init", "-q", "-b", "main"], cwd=repo, env=env,
                   check=True)
    (repo / "f").write_text("x\n")
    subprocess.run(["git", "add", "f"], cwd=repo, env=env, check=True)
    subprocess.run(["git", "-c", "user.email=t@x.invalid", "-c", "user.name=t",
                    "commit", "-qm", "base"], cwd=repo, env=env, check=True)
    own = tmp_path / "m1"
    subprocess.run(["git", "worktree", "add", "-q", "-b", "wave/w1/m1",
                    str(own)], cwd=repo, env=env, check=True)
    # Locked as the harness locks a member's worktree (wtlock): the cage
    # binds the worktree git directory writable only over a lock to hold.
    wtlock.lock_member_worktree(
        repo, own, "w1", "m1", lambda cwd, *a: subprocess.run(
            ["git", *a], cwd=cwd, env=env, check=True, capture_output=True))
    assert (repo / ".git" / "worktrees" / "m1" / "locked").is_file()

    monkeypatch.setenv("DELFIN_SWARM_RUN", "w1")
    monkeypatch.setenv("HOME", str(tmp_path / "home"))
    A._GIT_ROOTS_CACHE.clear()
    roots = A._git_metadata_roots(str(own))
    assert len(roots) == 2, roots
    common = roots[1]
    member_binds = A._member_git_binds(str(own), roots)
    # The whole shared git directory is bound read-only first ...
    assert ["--ro-bind", common, common] == member_binds[:3], member_binds
    # ... and what is writable again is the member's OWN work, never the
    # registration directory of every worktree.
    writable = [member_binds[i + 1] for i in range(0, len(member_binds) - 1, 2)
                if member_binds[i] == "--bind-try"]
    assert writable, member_binds
    assert not any(p == common or p == common + "/worktrees" for p in writable), \
        writable

    # A person's own session: no member marker, nothing narrowed at all.
    monkeypatch.delenv("DELFIN_SWARM_RUN", raising=False)
    assert A._member_git_binds(str(own), roots) == []
