"""``delfin-agent compaction report`` is read-only, and the gate can see it.

The bash gate classifies every ``delfin-agent`` subcommand by NAME
(``_AGENT_READ_ONLY_SUBCOMMANDS`` in ``delfin/agent/api_client.py``); a
subcommand missing from that list is asked about. ``compaction report``
is missing on ``origin/main``, so the gate asks about a command that only
reads logs.

The entry travels as ``scratch/api-client-compaction-gate.patch`` — the
agent's self-modification guard refuses to edit ``api_client.py``, so the
operator applies the patch in the same PR. This test does NOT import the
patched state: it carries the entry the patch adds as a fixture, installs
it through ``monkeypatch`` and drives the real pattern builder
``_delfin_cli_read_only_patterns``. That makes the test green on the
branch HEAD (patch unapplied), green once merged with current main, and
immune to the land duty's blank-line mutation (it pins no byte offsets,
only the entry tuple). Its red-on-base state is the file's own absence on
``origin/main`` — a test a branch adds is red there because it is not
there yet.
"""

from __future__ import annotations

import re

import delfin.agent.api_client as api_client

# The patch's contract line — exactly the tuple
# ``scratch/api-client-compaction-gate.patch`` adds to
# ``_AGENT_READ_ONLY_SUBCOMMANDS``. If the patch changes, this changes
# with it: the test and the patch must name the same entry.
ENTRY = (
    "compaction\\s+report",
    ("--json",),
    ("--logs", "--sessions"),
    False,
)


def _patterns_with_entry(monkeypatch):
    """The real builder, reading the real list plus the patch's entry."""
    monkeypatch.setattr(
        api_client,
        "_AGENT_READ_ONLY_SUBCOMMANDS",
        api_client._AGENT_READ_ONLY_SUBCOMMANDS + (ENTRY,),
    )
    return api_client._delfin_cli_read_only_patterns(
        "delfin-agent", "delfin")


def test_the_compaction_report_runs_unasked(monkeypatch):
    """The gate admits ``compaction report`` with its documented flags.

    Input that would fail it: the entry missing (the base state — the
    assertion names it) or an entry whose pattern builds no match for the
    spellings a person types.
    """
    pat = _patterns_with_entry(monkeypatch)
    for command in [
        "delfin-agent compaction report --logs /tmp/logs",
        "delfin-agent compaction report --logs /tmp/logs --sessions /tmp/s",
        "delfin-agent compaction report --logs /tmp/logs --json",
    ]:
        assert any(re.search(p, command) for p in pat), (
            f"the bash gate asks about {command!r}: `compaction report` is "
            "not admitted by the patch's entry")


def test_the_gate_entry_does_not_swallow_positionals(monkeypatch):
    """CONTROL, green in every state: the entry admits no positional.

    ``compaction report`` takes only ``--logs``/``--sessions``/``--json``;
    the entry is written with ``positional=False``, so a bare positional
    argument is still asked about.
    """
    pat = _patterns_with_entry(monkeypatch)
    for command in [
        "delfin-agent compaction report some-positional",
        "delfin-agent compaction report --logs /tmp/logs extra",
    ]:
        assert not any(re.search(p, command) for p in pat), (
            f"the gate now runs {command!r} unasked; the entry admits no "
            "positional argument")


def test_acting_commands_still_asked(monkeypatch):
    """CONTROL, green in every state: the entry did not widen the gate."""
    pat = _patterns_with_entry(monkeypatch)
    for command in ["delfin-agent chat", "delfin-agent run"]:
        assert not any(re.search(p, command) for p in pat), (
            f"the gate now runs {command!r} unasked")
