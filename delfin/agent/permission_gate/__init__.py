"""The permission gate of every tool call, in phases.

``api_client._DocToolExecutor._run_permission_gate`` is the orchestrator;
the phases it runs live here, each a function of one :class:`GateCall`
that returns a verdict or :data:`NEXT`:

* ``entry``        -- tool-call markup, the approval guard, plan mode, a
  tainted turn;
* ``network``      -- network tools in a locked folder, web egress,
  ``run_tests`` in a locked folder;
* ``writes``       -- ``apply_patch`` through the write tiers (the write
  tools themselves go to ``_gate_write_path``);
* ``bash_deny``    -- the deny tier and the refusal ledger;
* ``bash_dialogs`` -- the checks that ask in a dialog of their own;
* ``bash_publish`` -- the GitHub rules and the one-request grant;
* ``bash_admit``   -- bypass, and the admissions without a dialog;
* ``bash_ask``     -- the ordinary dialog and the head-less refusal.

The order is the order the single function had; every helper is still the
one ``api_client`` defines (``call.ac``). Pinned by
``tests/test_the_permission_gate_keeps_its_verdicts.py``.
"""
from __future__ import annotations

from . import (bash_admit, bash_ask, bash_deny, bash_dialogs, bash_publish,
               entry, network, writes)
from .call import NEXT, GateCall

__all__ = ["BASH", "BEFORE_THE_TOOL", "GateCall", "NEXT", "apply_patch",
           "bash", "first"]

#: What every call meets before its tool's own rules, in order.
BEFORE_THE_TOOL = (entry.before_the_tool_rules, network.locked_network_tool,
                   network.web_egress, network.locked_run_tests)

#: The bash phases, in order; the last one always decides.
BASH = (bash_deny.deny_tier, bash_deny.egress_and_ledger,
        bash_dialogs.own_dialogs, bash_publish.github_rules,
        bash_publish.publish_consent, bash_admit.bypass,
        bash_admit.admissions, bash_ask.ask_or_refuse)

apply_patch = writes.apply_patch


def first(call: GateCall, phases) -> object:
    """The first verdict one of ``phases`` gives, or NEXT."""
    for phase in phases:
        verdict = phase(call)
        if verdict is not NEXT:
            return verdict
    return NEXT


def bash(call: GateCall, cmd: str):
    """The verdict on a shell command that is not empty."""
    call.cmd = cmd
    return first(call, BASH)
