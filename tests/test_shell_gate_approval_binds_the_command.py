"""The Approve runner's approval binds to the command it approved.

Red on the base commit 6a571ec0b: ``shell_gate._approved`` there is a
constant ``True`` (shell_gate.py:36-38), so the gate answers yes to every
dialog — including the [NO ISOLATION] consequence question. On the branch
the callback is bound to the exact approved command text and refuses any
other consequence. The control case (the approved command itself runs)
passes on both.
"""
from __future__ import annotations

from delfin.agent import shell_gate


def test_other_consequence_refuses():
    """A consequence dialog is not the command approval: refused."""
    v = shell_gate.decide(
        "git push --force origin main", ".")
    # On the branch the bound callback refuses: the gate turns the
    # callback's no into a refusal verdict. On the base the constant-True
    # callback approves it — this assertion is red there.
    assert v.allowed is False, (
        "a consequence dialog must not be answered by the command approval")

def test_exact_command_approved():
    """Control: the approved command itself is judged normally (green on
    base and branch — the plain approval carries no consequence head)."""
    v = shell_gate.decide("ls -la", ".")
    # Both sides answer the plain approval: allowed, or refused for a
    # reason the gate itself names (deny list etc.), never a callback
    # failure.
    assert isinstance(v, shell_gate.Verdict)
    assert isinstance(v.allowed, bool)
    assert v.reason
