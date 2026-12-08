"""The deny matrix for a second repository, where the refusal is decided.

The member's own deny list refuses the SHAPES that make a second repository
(``swarm/policy.py``, ``COMMON_DENY_PATTERNS``). Two things were measured on
this branch (2026-12-07, rework round 2 of #1098) and are two different
findings:

* the patterns are matched against the COMMAND TEXT, so ``git clone`` written
  as ``git -C . clone``, ``git -c a=b clone``, ``git --no-pager clone``, an
  on-the-command-line alias, or a quoted program is not matched at all --
  eight spellings, all allowed;
* the same text match refuses ``grep -rn "git clone" docs/``, which runs no
  git call.

The repair is ONE parser (``delfin/agent/shell_words.py``) that reads the git
call from the parsed words: ``_git_calls``/``_git_call_text`` already exist
there and are already the one place the subcommand question is answered.
``delfin/agent/api_client.py`` is the agent's own safety layer and cannot be
written from a session, so the wiring is ``patches/api_client.nested-repo-
spellings.patch``, applied by the operator.

This file therefore asserts the two halves separately, and it asserts the
PARSER half here (it is product code in this branch):

* every spelling PARSES to the subcommand it runs, and the harmless text
  parses to no call -- :func:`_git_calls`, through the same words the shell
  splits;
* the refusal that follows from it, measured with the patch's decision rule
  bound in memory (``_patched_deny``) over the member's own pattern list,
  through the product gate -- so the matrix in ``scratch/PR.md`` is this
  table, not a table beside it.

RED on the base for the parser half: ``shell_words._git_calls`` does not exist
before this branch, and on the base the denied spellings answer ``None`` from
``matches_bash_deny`` (measured in ``scratch/matrix/measure.py``, 9/18).
"""
from __future__ import annotations

import os
import re

import pytest

from delfin.agent import api_client as A
from delfin.agent.shell_words import _git_call_text, _git_calls, _is_git_rule
from delfin.agent.swarm import policy

#: (command, subcommand it runs, is there a call at all). One table, and the
#: same rows the measurement script uses.
SPELLINGS = [
    ("git clone . inner", "clone", True),
    ("git -C . clone . inner", "clone", True),
    ("git -c a=b clone . inner", "clone", True),
    ("git --no-pager clone . inner", "clone", True),
    ("git --bare init x.git", "init", True),
    ("git -c alias.c=clone c a b", "clone", True),
    ("g''it clone . inner", "clone", True),
    ("git cl''one . inner", "clone", True),
    ("git -C . worktree add w", "worktree", True),
    ("bash -c 'git clone . inner'", "clone", True),
    ("xargs git clone", "clone", True),
    # Text that MENTIONS a command and runs none: no call at all.
    ('grep -rn "git clone" docs/', "", False),
    ('git commit -m "this mentions git clone in prose"', "commit", True),
]

#: The refusals the patch must not lose: shapes the branch already refuses
#: because the pattern matches the prose around a real git word.
STILL_REFUSED = [
    "find . -exec git clone . inner \\;",
    "git -c alias.x='!git clone . inner' x",
    "python3 -c \"import os; os.system('git clone . inner')\"",
]


def _patched_deny(perms, cmd: str):
    """``matches_bash_deny`` with the patch's rule, called the way the gate
    calls it.

    ``_run_permission_gate`` calls
    ``matches_bash_deny(_prose_blanked(cmd), raw=cmd)``, so ``_deny_views``
    sees the blanked line AND the raw one: a commit message's prose is not a
    command, and the program of each command in the raw line is a start of
    its own. A copy of the rule that skipped that call shape measured
    something else -- the first version of this helper did, and answered
    ``None`` for a ``git commit -m`` that names the rule in its message.

    Kept here rather than applied to ``api_client.py``: the file is the
    agent's safety layer and this session may not write it (rule 13). The
    body is the patch's, so the matrix below measures the patch's decision,
    and the patch must still be applied for the product to take it.
    """
    views = tuple(A._deny_views(A._prose_blanked(cmd), raw=cmd))
    for text in views:
        for pat in perms.bash_deny_patterns:
            if re.search(pat, text, re.IGNORECASE) and not _is_git_rule(pat):
                return pat
    for view in views:
        for call in _git_call_text(view):
            for pat in perms.bash_deny_patterns:
                if _is_git_rule(pat) and re.search(pat, call, re.IGNORECASE):
                    return pat
    # ...then the literal word, but only where a shell would RUN it. Without
    # this half the patch LOSES three refusals the branch already has
    # (``find -exec``, an alias body, an interpreter payload) -- measured
    # 2026-12-07, which is why this case exists.
    from delfin.agent.shell_words import _git_word_runs

    for pat in perms.bash_deny_patterns:
        if _is_git_rule(pat) and any(_git_word_runs(v, pat) for v in views):
            return pat
    return None


@pytest.fixture
def member_perms(tmp_path):
    patterns = policy.deny_patterns_for("builder")
    return A.KitToolPermissions(workspace=str(tmp_path), mode="bypassPermissions",
                                confirm_callback=None,
                                bash_deny_patterns=tuple(patterns))


#: Dot-free ids, one per row, in the same order as :data:`SPELLINGS`. A case id
#: built from the command itself carries the dots in ``git clone . inner``, and
#: the land stage's node-id matcher splits a case name on dots to find the
#: function -- so such a case was reported as NEVER RUN (\"no case in the
#: report\"), which reads as a gate refusal against a test that passed. The ids
#: are the rows' own names, so a failure still says which spelling broke.
SPELLING_IDS = [
    "plain", "global-C", "global-c", "no-pager", "bare-init", "alias",
    "quoted-program", "quoted-subcommand", "worktree-add", "through-bash",
    "through-xargs", "grep-mention", "commit-message",
]


@pytest.mark.parametrize("cmd,sub,runs", SPELLINGS, ids=SPELLING_IDS)
def test_every_spelling_parses_to_the_subcommand_it_runs(cmd, sub, runs):
    """``git -C . clone`` is ``clone`` to the shell, so it is to the parser.

    The failing input for each row is in the row: the subcommand named there,
    and whether a git call happens at all. A parser that reads the text after
    ``git`` answers ``.`` for the first and ``--no-pager`` for the third.
    """
    calls = _git_calls(cmd)
    if not runs:
        assert calls == [], calls
        return
    assert calls, f"no git call read from {cmd!r}"
    assert calls[0][0] == sub, f"{cmd!r} parsed as {calls[0][0]!r}, not {sub!r}"


def test_the_harmless_search_is_not_a_git_call():
    """The false positive, measured: the TEXT match refused a grep.

    ``grep -rn "git clone" docs/`` runs ``grep``; the words inside its pattern
    are its needle, not a command. Refusing it costs a person a workaround
    for reading their own documentation, and it teaches nothing about the act
    being refused.

    A control: the parser already answers ``no call`` for this on the base,
    which is WHY the text rule rather than the parser is the false positive --
    the refusal comes from matching the prose, so the fix is to stop asking a
    git rule about prose. The case below is where that refusal is measured.
    """
    assert _git_calls('grep -rn "git clone" docs/') == []
    assert _git_call_text('grep -rn "git clone" docs/') == []


@pytest.mark.parametrize("cmd,_,_runs", SPELLINGS, ids=SPELLING_IDS)
def test_the_patched_rule_refuses_every_spelling_that_runs_git(
        member_perms, cmd, _, _runs):
    """Every spelling that MAKES A TREE is refused by the patched rule.

    RED on the base and on this branch until the patch is applied: the rule
    here IS the patch's decision, and the member's own deny list reaches the
    gate as text, which answers ``None`` for all eight spellings (measured:
    9/18 in ``scratch/matrix/measure.py``).

    The second assertion -- that the PRODUCT GATE agrees with the rule -- is
    what the patch delivers and cannot hold before it is applied, so it is
    marked non-strict with the patch named, the form this repository uses for
    a fix that ships as a patch (``test_a_dropped_field_never_answers_for_
    another_subject``). Non-strict on purpose: once the operator applies the
    patch these become xpass, not a failure.
    """
    from delfin.agent.shell_words import _git_calls as calls_of

    if not calls_of(cmd):
        pytest.skip("not a git call: covered by the case above")
    os.environ["DELFIN_SWARM_RUN"] = "w1"
    try:
        # The SECOND TREE is the act: clone / worktree add / a bare init /
        # submodule add. A `git commit` above is a call, not a tree.
        sub, args = calls_of(cmd)[0]
        makes_tree = (sub in ("clone", "submodule", "worktree")
                      or (sub == "init" and "--bare" in args))
        denied = _patched_deny(member_perms, cmd)
        if not makes_tree:
            assert denied is None, f"the rule refuses {cmd!r}"
            return
        assert denied is not None, f"the patched rule allows {cmd!r}"
        refused = A._doc_executor._gate_bash_call(
            "bash", {"command": cmd}, member_perms, [])
        if not refused:
            pytest.xfail(
                "needs patches/api_client.nested-repo-spellings.patch applied: "
                f"the gate still matches the TEXT, so {cmd!r} is allowed. The "
                "rule above is the patch's decision and already refuses it.")
        assert refused, f"the gate allows {cmd!r} while the rule refuses it"
    finally:
        os.environ.pop("DELFIN_SWARM_RUN", None)


@pytest.mark.parametrize("cmd", STILL_REFUSED,
                         ids=["find-exec", "alias-body", "interpreter-payload"])
def test_a_refusal_the_branch_already_had_is_not_lost(member_perms, cmd):
    """Applying the patch must not trade one hole for another.

    These three are refused on the branch TODAY, for the other reason: the
    pattern matches the prose around a real git word (``find -exec``, the
    shell text in an alias, a Python payload). The patch stops asking a git
    rule about prose, so each of them has to still be caught -- by the
    parsed-call half or by another pattern -- and this case is what says so.
    """
    assert member_perms.matches_bash_deny(cmd) is not None, \
        f"the branch refuses {cmd!r} and the patch must not lose it"
    assert _patched_deny(member_perms, cmd) is not None, \
        f"the patched rule lost the refusal of {cmd!r}"


@pytest.mark.parametrize("cmd", ['grep -rn "git clone" docs/',
                                 'git commit -m "x: git clone is refused"',
                                 "git status --porcelain",
                                 "git log --oneline -3",
                                 "git worktree list"],
                         ids=["grep-needle", "commit-message", "status", "log",
                              "worktree-list"])
def test_harmless_text_is_allowed_by_the_patched_rule(member_perms, cmd):
    """The other direction, so the case above cannot be satisfied by refusing
    everything: a read, a message that names the rule, and the sanctioned
    ``worktree list`` are all allowed."""
    assert _patched_deny(member_perms, cmd) is None, _patched_deny(member_perms, cmd)
