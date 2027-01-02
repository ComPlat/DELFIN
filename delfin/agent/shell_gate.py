"""The agent's shell gate, asked on behalf of an entry point that is not a tool call.

Input: a shell command and the folder it runs in. Output: a
:class:`Verdict` -- allowed, or refused with the gate's own reason.

The dashboard's approval runner (``sandbox.run_agent_command``, reached
when a person presses Approve on a held command) used to judge commands
with a rule set of its own: a substring deny list beside the agent's
regular-expression one. The two drifted; ``git stash``, ``git branch -D``
and a read of ``.env`` were refused to the agent and ran on Approve. Here
the runner asks the gate the agent's own ``bash`` tool goes through
(``api_client._DocToolExecutor._run_permission_gate``), with the
workspace's policy (``api_client._workspace_sandbox``: the built-in lists
plus what the repository's settings narrow) and the person's approval
already given. What no approval admits -- the deny list
(``shell_deny``), the secret paths, the tree-walk and install rules, the
shared-checkout rule -- refuses on both entry points alike.

Fails closed: a gate that cannot be built or raises refuses the command.
"""

from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path

__all__ = ["Verdict", "decide"]


@dataclass(frozen=True)
class Verdict:
    allowed: bool
    reason: str


def _approval_for(cmd: str):
    """The confirm callback bound to one approved command (the digest).

    The person approved THIS command text in the dashboard; the callback
    answers yes only for the plain approval of exactly that command. Any
    other question refuses: a consequence dialog ([NO ISOLATION], a
    widening, an outward send, a write outside the workspace) is not the
    approval the person gave, and a different command was never approved.
    The refusal text reaches the dashboard as the gate's verdict.
    """
    def _answer(_name, args, preview):
        if str((args or {}).get("command") or "") != cmd:
            return False
        text = str(preview or "")
        if not text:
            return False
        # A consequence dialog carries a statement head (irreversible.split
        # reads one back) or the gate's own [NO ISOLATION] marker; the
        # person approved the command, never this consequence.
        from . import irreversible as _irr
        if _irr.split(text)[0] is not None:
            return False
        if "[NO ISOLATION]" in text:
            return False
        return True
    return _answer


def decide(command: str, workspace) -> Verdict:
    """The agent's bash gate on *command*, run in *workspace*, approved.

    The same call the agent's ``bash`` tool makes before it runs a
    command; the confirm callback is bound to the exact approved command,
    because the person approved this one command in the dashboard before
    it reached here, and no other consequence."""
    cmd = str(command or "").strip()
    if not cmd:
        return Verdict(False, "empty command")
    try:
        from . import api_client as _ac
        perms = _ac._workspace_sandbox(
            str(Path(workspace or ".").expanduser()), "default",
            _approval_for(cmd), None, None)
        refusal = _ac._doc_executor._run_permission_gate(
            "bash", {"command": cmd}, perms)
    except Exception as exc:
        return Verdict(False, "the shell gate could not decide "
                       f"({type(exc).__name__}); the command was not run")
    return Verdict(refusal is None, str(refusal or "ok"))
