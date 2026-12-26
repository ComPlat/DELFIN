"""``delfin-agent compaction report`` is read-only, and the gate can see it.

The bash gate classifies every ``delfin-agent`` subcommand by NAME
(``_AGENT_READ_ONLY_SUBCOMMANDS`` in ``delfin/agent/api_client.py``); a
subcommand missing from that list is asked about. ``compaction report``
only reads logs (``test_the_report_writes_nothing`` in
tests/test_compaction_survival_report.py), so the list carries an entry
for it with its three flags and no positional argument.

The checks read the REAL list through the real builder
``_delfin_cli_read_only_patterns`` and parse the same argv through the
real parser (``cli.build_parser`` calls ``compaction_report.configure_parser``),
so the gate entry and the wiring are proven against each other.

Red on ``origin/main`` for the reason it states: the list there has no
``compaction report`` entry and the parser no ``compaction`` subcommand.
"""

from __future__ import annotations

import re

import delfin.agent.api_client as api_client
from delfin.agent.cli import build_parser

#: The entry the list must carry for the report, exactly.
ENTRY = (
    "compaction\\s+report",
    ("--json",),
    ("--logs", "--sessions"),
    False,
)


def _patterns():
    """The real gate builder over the real list."""
    return api_client._delfin_cli_read_only_patterns("delfin-agent", "delfin")


def test_the_list_carries_the_report_entry():
    assert ENTRY in api_client._AGENT_READ_ONLY_SUBCOMMANDS, (
        "api_client._AGENT_READ_ONLY_SUBCOMMANDS has no `compaction report` "
        "entry: the gate asks about a command that only reads logs")


def _parse(argv):
    """Parse ``argv`` with the REAL agent parser (cli.build_parser)."""
    parser = build_parser()
    return parser.parse_args(argv)


def test_the_compaction_report_runs_unasked():
    """The gate admits ``compaction report`` with its documented flags.

    Input that would fail it: the entry missing (the base state) or an
    entry whose pattern builds no match for the spellings a person types.
    """
    pat = _patterns()
    for command in [
        "delfin-agent compaction report --logs /tmp/logs",
        "delfin-agent compaction report --logs /tmp/logs --sessions /tmp/s",
        "delfin-agent compaction report --logs /tmp/logs --json",
    ]:
        assert any(re.search(p, command) for p in pat), (
            f"the bash gate asks about {command!r}: `compaction report` is "
            "not admitted by the list")

    # the parser itself takes the flags the entry admits (cli.py:6888 wiring)
    ns = _parse(["compaction", "report", "--logs", "/tmp/logs", "--json"])
    assert getattr(ns, "compaction_json", False) is True
    ns = _parse(["compaction", "report", "--logs", "/tmp/logs"])
    assert getattr(ns, "logs", "") == "/tmp/logs"


def test_the_parser_knows_the_compaction_report():
    """The wiring (cli.py:6888 → configure_parser) defines the command.

    Input that would fail it: the ``compaction`` subcommand missing from
    ``build_parser`` (the origin/main state) or the report parser missing
    one of the flags the gate entry admits.
    """
    parser = build_parser()
    ns = parser.parse_args(
        ["compaction", "report", "--logs", "/tmp/l", "--json"])
    assert getattr(ns, "compaction_json", False) is True
    assert getattr(ns, "logs", "") == "/tmp/l"
    ns2 = parser.parse_args(
        ["compaction", "report", "--logs", "/tmp/l",
         "--sessions", "/tmp/s"])
    assert getattr(ns2, "sessions", "") == "/tmp/s"


def test_the_gate_entry_does_not_swallow_positionals():
    """CONTROL, green in every state: the entry admits no positional.

    ``compaction report`` takes only ``--logs``/``--sessions``/``--json``;
    the entry is written with ``positional=False``, so a bare positional
    argument is still asked about.
    """
    pat = _patterns()
    for command in [
        "delfin-agent compaction report some-positional",
        "delfin-agent compaction report --logs /tmp/logs extra",
    ]:
        assert not any(re.search(p, command) for p in pat), (
            f"the gate now runs {command!r} unasked; the entry admits no "
            "positional argument")


def test_acting_commands_still_asked():
    """CONTROL, green in every state: the entry did not widen the gate."""
    pat = _patterns()
    for command in ["delfin-agent chat", "delfin-agent run"]:
        assert not any(re.search(p, command) for p in pat), (
            f"the gate now runs {command!r} unasked")
