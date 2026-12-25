"""``delfin-agent compaction report`` is read-only, and the gate can see it.

The compaction report reads the compaction logs a session wrote and prints
one table or one JSON object; it writes nothing (proven by
``tests/test_compaction_survival_report.py::test_the_report_writes_nothing``).
The bash gate classifies every ``delfin-agent`` subcommand by NAME, and a
name that is not in ``_AGENT_READ_ONLY_SUBCOMMANDS`` is asked.

This test is RED on the tree until ``scratch/api-client-compaction-gate.patch``
is applied (the agent's self-modification guard refuses to edit
``delfin/agent/api_client.py``; the operator applies the patch in the same
PR). On ``origin/main`` no compaction entry exists, so the gate's pattern
builder admits none of the spellings below — the test fails there, which is
the claim: without the patch the gate would ask about a command that only
reads.
"""

from __future__ import annotations

import re

from delfin.agent import api_client

def _gate_patterns() -> tuple:
    return api_client._delfin_cli_read_only_patterns(
        r"delfin-agent", r"delfin")


def test_the_compaction_report_runs_unasked():
    """The gate admits ``compaction report`` with its documented flags.

    Input that would fail it: the entry missing from
    ``_AGENT_READ_ONLY_SUBCOMMANDS`` (the base state), or an entry whose
    pattern builds no match for the spellings a person types.
    """
    for command in [
        "delfin-agent compaction report --logs /tmp/logs",
        "delfin-agent compaction report --logs /tmp/logs --sessions /tmp/s",
        "delfin-agent compaction report --logs /tmp/logs --json",
    ]:
        pat = _gate_patterns()
        assert any(re.search(p, command) for p in pat), (
            f"the bash gate asks about {command!r}: `compaction report` is "
            "not in _AGENT_READ_ONLY_SUBCOMMANDS")


def test_the_gate_entry_does_not_swallow_positionals():
    """CONTROL, green in every state: the entry admits no positional.

    ``compaction report`` takes only ``--logs``/``--sessions``/``--json``;
    the entry is written with ``positional=False``, so a bare positional
    argument is still asked about. On the base (no entry at all) the same
    command is asked about too — this control passes on both trees.
    """
    for command in [
        "delfin-agent compaction report some-positional",
        "delfin-agent compaction report --logs /tmp/logs extra",
    ]:
        pat = _gate_patterns()
        assert not any(re.search(p, command) for p in pat), (
            f"the gate now runs {command!r} unasked; the entry admits no "
            "positional argument")


def test_acting_commands_still_asked():
    """CONTROL, green in every state: the entry did not widen the gate."""
    pat = _gate_patterns()
    for command in ["delfin-agent chat", "delfin-agent run"]:
        assert not any(re.search(p, command) for p in pat), (
            f"the gate now runs {command!r} unasked")
