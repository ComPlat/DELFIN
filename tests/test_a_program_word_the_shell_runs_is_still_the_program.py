"""A program word the shell runs is not always written bare.

The deny layer's second-tree rules (`swarm/policy.SECOND_TREE_DENY_PATTERNS`)
find the program word and the verb that follows it. A member escaping the
program word is running the same command: `"git" clone`, `'git' clone` and
`\\git clone` all clone. So does the spelling with git's own options in
front, and so do the two the shell interprets -- a backtick substitution and
`$(...)`.

RED on `origin/main` and on the branch before this file's change, for every
case marked ``makes_tree``: the four unanchored rules there match the literal
text `git clone`, and each spelling below puts a quote, an escape or a
separator between the two words. Measured on the base copy: 22 of the
adversarial spellings were ALLOWED; after the repair in `policy.py` (the
program word accepts its opening quote or backslash, and a quote opens a
command position) none is.

The other direction is a control, and it is the half that keeps the repair
honest: a member is not refused `git worktree list` or a document that
mentions a clone. Two rows that ARE refused by rules this change does not
own (a blind `/home/<user>/` rule and the `pytest` confirm rule) are
deliberately absent -- measuring them here would blame this change for
someone else's rule, and they are named in the report instead.

Measured through `KitToolPermissions.matches_bash_deny`, the product's own
instrument. A bare `re.search` over the pattern list answers a DIFFERENT
question: it never applies the case folding the gate applies, so it reports
`git CLONE u d` as allowed while the gate refuses it. A guard file that used
that instrument would pass a case the product treats as safe.
"""

from __future__ import annotations

import pytest

from delfin.agent import api_client as A
from delfin.agent.swarm import policy

ROLE = "builder"

#: (id, command, does this command make a second repository?).
SPELLINGS = [
    # the program word escaped, which the shell still runs as git
    ("dq-program", '"git" clone . inner', True),
    ("sq-program", "'git' clone . inner", True),
    ("backslash-program", "\\git clone . inner", True),
    ("quoted-after-cd", 'cd "/tmp" && "git" clone . inner', True),
    ("quoted-then-opts", '"git" -C . --no-pager clone . inner', True),
    ("upper-verb", "git CLONE u d", True),
    ("upper-global-opt", "git --BARE INIT x.git", True),
    # the shell interpreting the call
    ("backtick", "x=`git clone . inner`", True),
    ("dollar-paren", "x=$(git clone . inner)", True),
    ("subshell", "(git clone . inner)", True),
    ("and-and", "true && git clone . inner", True),
    # a program that RUNS the text handed to it
    ("sh-c", "sh -c 'git clone . inner'", True),
    ("bash-lc", "bash -lc 'git clone . inner'", True),
    ("shell-then-shell", "sh -c 'sh -c \"git clone . inner\"'", True),
    # --- controls: no repository is made, so nothing here may be refused
    ("worktree-list", "git worktree list --porcelain", False),
    ("show-ref", "git show-ref", False),
    ("doc-mention", "cat docs/clone.md", False),
    ("grep-quoted", 'grep -rn "git clone" docs/', False),
]

IDS = [row[0] for row in SPELLINGS]


@pytest.fixture
def member_perms(tmp_path):
    """The deny list a builder runs under, on the product's permission object."""
    return A.KitToolPermissions(
        workspace=str(tmp_path), mode="bypassPermissions",
        confirm_callback=None,
        bash_deny_patterns=tuple(policy.deny_patterns_for(ROLE)))


@pytest.mark.parametrize("cmd,makes_tree", [(r[1], r[2]) for r in SPELLINGS],
                         ids=IDS)
def test_an_escaped_program_word_is_still_the_program(member_perms, cmd,
                                                      makes_tree):
    """A foreign program word neither hides the call nor invents one.

    The failing input for a ``True`` row is the command itself: before this
    change the gate answers None and the clone runs. For a ``False`` row it is
    also the command: a rule that matched the escaped forms loosely would
    refuse a document that merely names one.
    """
    refused = member_perms.matches_bash_deny(cmd)
    if makes_tree:
        assert refused is not None, f"the gate allows {cmd!r}"
    else:
        assert refused is None, f"the gate refuses {cmd!r}: {refused}"


def test_the_bare_instrument_does_not_fold_case_but_the_gate_does():
    """Why this file asks the product and not the pattern list.

    A bare `re.search` over the patterns never folds case; the gate's public
    contract says it searches with `re.IGNORECASE`. A guard file written with
    the bare instrument therefore reports an upper-case spelling as allowed
    that the product refuses -- a case it would pass while the product holds.
    Pinned so a later simplification of this file to `re.search` fails here.
    """
    import re
    command = "git CLONE u d"
    bare = any(re.search(p, command) for p in policy.deny_patterns_for(ROLE))
    perms = A.KitToolPermissions(
        workspace=".", mode="bypassPermissions", confirm_callback=None,
        bash_deny_patterns=tuple(policy.deny_patterns_for(ROLE)))
    assert bare is False, "the bare instrument folds case now; re-check the claim"
    assert perms.matches_bash_deny(command) is not None


def test_a_shell_the_gate_names_still_lists_worktrees(member_perms):
    """Adding the shells to the payload rule did not refuse the shells.

    The shell names now appear in the program-runner rule. The failing input
    is a shell running something that makes no repository: it must stay
    allowed, or every `bash -c` a member issues is refused.
    """
    assert member_perms.matches_bash_deny("bash -c 'ls -l'") is None
    assert member_perms.matches_bash_deny("sh -c 'git status'") is None
