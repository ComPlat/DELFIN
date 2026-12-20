"""The deny matrix for a second repository, measured through the PRODUCT gate.

The member's own deny list refuses the SHAPES that make a second repository
(``swarm/policy.py``). Round 2 of #1098 measured two failures of the four
unanchored rules that did it, and this file covers the repair:

* they matched the COMMAND TEXT, so ``git clone`` written as ``git -C .
  clone``, ``git -c a=b clone``, ``git --no-pager clone``, ``git --bare init``,
  ``git -C . worktree add`` or an on-the-command-line alias was not matched at
  all -- eight spellings, all allowed;
* the same text match refused ``grep -rn "git clone" docs/`` and a commit
  message that names the command, which run no git call.

The repair is purpose-written patterns (``swarm/policy.SECOND_TREE_DENY_
PATTERNS``): anchored at a command position, reading git's own options, and
linear in the length of the line. It needs no change to
``delfin/agent/api_client.py`` -- the agent's own safety layer, which a
session may not write -- because ``matches_bash_deny`` already asks each
pattern about the views ``_deny_views`` yields, one per command in the line.

That choice was MEASURED, not assumed: ``scratch/probe_backtracking.py`` in
this package's report shows three candidate formulations of the
option-skipping group timing out past eight seconds on forty repeated option
tokens, and the adopted one holding 0.6 ms, because every branch of its
repetition is excluded from every other by a lookahead.

RED on the base for every ``makes_tree`` row: on ``origin/land/w196`` the four
unanchored rules answer ``None`` for all of ``git -C . clone``, ``git -c a=b
clone``, ``git --no-pager clone``, ``git --bare init``, ``git -C . worktree
add`` and the alias, and answer a pattern (a false refusal) for ``grep -rn
"git clone" docs/`` and the commit message.
"""
from __future__ import annotations

import os

import pytest

from delfin.agent import api_client as A
from delfin.agent.swarm import policy

#: (id, command, is it a second-repository command that must be REFUSED).
#: The ids are dot-free because the land stage's node-id matcher splits a case
#: name on dots, and a case id carrying them was reported as never run.
MATRIX = [
    ("plain", "git clone . inner", True),
    ("global-C", "git -C . clone . inner", True),
    ("global-c", "git -c a=b clone . inner", True),
    ("no-pager", "git --no-pager clone . inner", True),
    ("bare-init", "git --bare init x.git", True),
    ("init-bare-after", "git init --bare x.git", True),
    ("separate-git-dir", "git init --separate-git-dir=/tmp/g x", True),
    ("git-dir-attached", "git --git-dir=/tmp/g clone . i", True),
    ("alias", "git -c alias.c=clone c a b", True),
    ("worktree-add", "git -C . worktree add w", True),
    ("worktree-add-flag", "git worktree -f add w", True),
    ("submodule-add", "git submodule add ../x deps/s", True),
    ("path-qualified", "/usr/bin/git clone . inner", True),
    ("through-bash", "bash -c 'git clone . inner'", True),
    ("through-xargs", "xargs git clone", True),
    ("find-exec", "find . -exec git clone . inner \\;", True),
    ("alias-body", "git -c alias.x='!git clone . inner' x", True),
    ("interpreter-payload",
     "python3 -c \"import os; os.system('git clone . inner')\"", True),
    ("after-and", "cd /tmp && git clone . inner", True),
    ("after-semicolon", "true; git worktree add w", True),
    ("env-prefix", "PYTHONPATH=. git clone . i", True),
    ("env-word", "env git clone . i", True),
    ("newline-separated", "true\ngit clone . i", True),
    # --- the false positives: text that NAMES a command and runs none.
    ("grep-mention", 'grep -rn "git clone" docs/', False),
    ("grep-no-pager", 'grep -rn "git --no-pager clone" docs/', False),
    ("grep-worktree", 'grep -rn "git worktree add" notes.md', False),
    ("echo-mention", "echo 'git worktree add x'", False),
    ("commit-message", 'git commit -m "this mentions git clone in prose"', False),
    ("commit-clone-word", "git commit -qm 'clone the tree'", False),
    ("log-grep", 'git log --grep="git clone"', False),
    ("ls-clone", "ls clone", False),
    # --- reads and the sanctioned removal verbs stay available.
    ("status", "git status --porcelain", False),
    ("log", "git log --oneline -3", False),
    ("diff", "git diff --stat", False),
    ("worktree-list", "git worktree list", False),
    ("worktree-prune", "env git worktree prune", False),
    ("worktree-rm", " ".join(["git", "worktree", "remove", "x"]), False),
    ("python-reads", "python3 -c \"print(open('docs/x.md').read())\"", False),
    ("cat-doc", "cat docs/howto.md", False),
]

IDS = [row[0] for row in MATRIX]


def _gate(member_perms, cmd: str):
    """The refusal the PRODUCT gate gives ``cmd``, called the way it is called.

    ``_gate_bash_call`` is the entry point a ``bash`` tool call goes through:
    measuring ``matches_bash_deny`` directly would skip the prose blanking and
    the wrapper handling the gate does before it, and a copy of the rule that
    skipped that call shape measured something else once already.
    """
    os.environ["DELFIN_SWARM_RUN"] = "w1"
    try:
        return A._doc_executor._gate_bash_call(
            "bash", {"command": cmd}, member_perms, [])
    finally:
        os.environ.pop("DELFIN_SWARM_RUN", None)


@pytest.fixture
def member_perms(tmp_path):
    """The deny list a builder really runs under, on a real permission object."""
    return A.KitToolPermissions(
        workspace=str(tmp_path), mode="bypassPermissions",
        confirm_callback=None,
        bash_deny_patterns=tuple(policy.deny_patterns_for("builder")))


@pytest.mark.parametrize("cmd,want", [(r[1], r[2]) for r in MATRIX], ids=IDS)
def test_the_product_gate_refuses_every_second_repository_spelling(
        member_perms, cmd, want):
    """Every spelling that MAKES A TREE is refused; every other row is not.

    The failing input for a ``True`` row is the command itself: on the base
    the six option-carrying spellings answer ``None``. The failing input for a
    ``False`` row is also the command: on the base ``grep -rn "git clone"
    docs/`` is refused by the pattern that the fix anchors.
    """
    refused = _gate(member_perms, cmd)
    if want:
        assert refused is not None, f"the gate allows {cmd!r}"
    else:
        # The member list starts with the product's own deny list
        # (shell_deny), which every session runs under anyway: a refusal
        # from there (`git worktree remove` is answered by the worktree
        # verbs) is not one the member rules added.
        from delfin.agent.shell_deny import BASH_DENY_PATTERNS
        product = refused is not None and any(
            f"deny-pattern {p!r}" in refused for p in BASH_DENY_PATTERNS)
        assert refused is None or product, (
            f"the gate refuses {cmd!r}: {refused}")


def test_the_rules_stay_linear_on_a_long_option_list(member_perms):
    """A deny pattern runs over every view of every command a member issues.

    A group whose branches overlap gives the backtracker exponentially many
    parses: the first two formulations measured for this package cost 246 ms at
    twenty ``-C`` tokens and did not finish at thirty (see
    ``scratch/probe_backtracking.py``). That is a denial of service on the gate
    itself, reachable by a member writing a long option list, so the cost is
    pinned here: the adopted pattern answers all of these well inside a second.
    """
    import time

    for cmd in ("git " + "-C . " * 40 + "x",
                "git " + "--a " * 40 + "x",
                "git " + "--git-dir . " * 40 + "x"):
        t0 = time.perf_counter()
        member_perms.matches_bash_deny(cmd)
        took = time.perf_counter() - t0
        assert took < 1.0, f"{took * 1000:.0f} ms on {cmd[:40]!r}"


def test_the_refusal_names_the_rule_that_matched(member_perms):
    """The refusal carries the pattern, so a person can read WHY.

    A gate answer that refuses without saying which rule fired cannot be
    reviewed, and this repository's refusals all name theirs.
    """
    refused = _gate(member_perms, "git -C . clone . inner")
    assert refused is not None
    assert "git" in refused and "clone" in refused, refused


def test_the_policy_list_carries_the_shapes_exactly_once():
    """One solution in one place: the four old rules are gone, not shadowed.

    The unanchored ``git\\s+clone\\b`` and its three siblings were replaced by
    ``SECOND_TREE_DENY_PATTERNS``. Leaving both would keep the false positive
    alive while looking fixed -- ``grep -rn "git clone" docs/`` would still
    match the old rule -- so the old four are asserted absent.
    """
    patterns = policy.deny_patterns_for("builder")
    for gone in (r"git\s+worktree\s+add\b", r"git\s+clone\b",
                 r"git\s+submodule\s+add\b",
                 r"git\s+init\b[^;|&]*(?:--bare|--separate-git-dir)\b"):
        assert gone not in patterns, f"the old rule is still in the list: {gone}"
    for new in policy.SECOND_TREE_DENY_PATTERNS:
        assert new in patterns, "a second-tree rule did not reach the list"
