"""The Approve runner's approval binds to the command it approved.

Red on the base commit 6a571ec0b: ``shell_gate`` there has no
``_approval_for`` — the confirm callback is the constant ``_approved``
(shell_gate.py:36-38), which answers yes to every dialog, including the
[NO ISOLATION] consequence question. Importing ``_approval_for`` fails on
the base: that is the stated reason this file is red there.

Each case asserts the exact return value of the callback for one branch
of ``_approval_for`` (shell_gate.py:46-61), so flipping any branch of the
function fails exactly the case guarding it.
"""
from __future__ import annotations

from delfin.agent import irreversible
from delfin.agent.shell_gate import _approval_for, Verdict, decide

CMD = "git push --force origin main"

# A real consequence statement head, built from the module's own constants
# so the fixture is the shape irreversible.split actually parses.
CONSEQUENCE_PREVIEW = irreversible.HEAD_IRREVERSIBLE + "\n" + irreversible.BULLET + " deletes the snapshot"
NO_ISOLATION_PREVIEW = "[NO ISOLATION] no bwrap, firejail or Landlock on this host"
PLAIN_PREVIEW = "$ git push --force origin main\npushed"


def _answer(args, preview):
    return _approval_for(CMD)(None, args, preview)


def test_wrong_command_is_refused():
    """shell_gate.py:47-48 — a different command was never approved."""
    assert _approval_for(CMD)(None, {"command": "ls -la"}, PLAIN_PREVIEW) is False
    assert _approval_for(CMD)(None, {"command": CMD + " --tags"}, PLAIN_PREVIEW) is False
    assert _approval_for(CMD)(None, {}, PLAIN_PREVIEW) is False


def test_empty_preview_is_refused():
    """shell_gate.py:50-51 — no dialog text, no plain approval to match."""
    assert _approval_for(CMD)(None, {"command": CMD}, "") is False
    assert _approval_for(CMD)(None, {"command": CMD}, None) is False


def test_consequence_statement_is_refused():
    """shell_gate.py:56-57 — a consequence dialog is not the command approval."""
    assert _approval_for(CMD)(None, {"command": CMD}, CONSEQUENCE_PREVIEW) is False


def test_no_isolation_marker_is_refused():
    """shell_gate.py:58-59 — the [NO ISOLATION] question is never the approval."""
    assert _approval_for(CMD)(None, {"command": CMD}, NO_ISOLATION_PREVIEW) is False


def test_exact_command_plain_preview_is_approved():
    """shell_gate.py:60 — the approved command itself: yes.

    Control: on the base the constant callback also answers True for the
    plain approval, so this case passes on both; the branch cases above
    are what differ.
    """
    assert _approval_for(CMD)(None, {"command": CMD}, PLAIN_PREVIEW) is True


def test_decide_refuses_the_consequence_command():
    """End-to-end: the gate turns the callback's no into a refusal verdict.

    The consequence preview makes the bound callback answer no, so the
    verdict carries allowed=False with the refusal text. On the base the
    constant-True callback approves the same dialog — red there.
    """
    v = decide(CMD, ".")
    assert isinstance(v, Verdict)
    assert v.allowed is False
    assert v.reason
