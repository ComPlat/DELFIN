"""``delfin-agent compaction report`` is read-only, and the gate can see it.

The bash gate classifies every ``delfin-agent`` subcommand by NAME
(``_AGENT_READ_ONLY_SUBCOMMANDS`` in ``delfin/agent/api_client.py``); a
subcommand missing from that list is asked about. ``compaction report``
is missing on ``origin/main``, so the gate asks about a command that only
reads logs.

The entry travels as ``scratch/api-client-compaction-gate.patch`` — the
agent's self-modification guard refuses to edit ``api_client.py``, so the
operator applies the patch in the same PR. This test drives the REAL
product wiring from ``delfin/agent/cli.py``: ``build_parser`` calls
``compaction_report.configure_parser`` (cli.py:6888), so the parser knows
the subcommand, its flags and its defaults. Each check compares the
patch's gate entry against what that parser actually accepts, so the test
reaches the changed product modules (cli.py, compaction_report.py) and
the gate entry is proven consistent with the real wiring — not with a
copy of it.

The test is red on ``origin/main`` for the reason it states: the parser
there has no ``compaction`` subcommand, so ``build_parser`` cannot accept
``compaction report`` and the checks fail. It is green on the branch
HEAD, where the wiring exists, and immune to the land duty's blank-line
mutation (it pins no byte offsets — only behaviour).
"""

from __future__ import annotations

import re

import delfin.agent.api_client as api_client
from delfin.agent.cli import build_parser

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
    """The real gate builder, reading the real list plus the patch's entry."""
    monkeypatch.setattr(
        api_client,
        "_AGENT_READ_ONLY_SUBCOMMANDS",
        api_client._AGENT_READ_ONLY_SUBCOMMANDS + (ENTRY,),
    )
    return api_client._delfin_cli_read_only_patterns(
        "delfin-agent", "delfin")


def _parse(argv):
    """Parse ``argv`` with the REAL agent parser (cli.build_parser)."""
    parser = build_parser()
    return parser.parse_args(argv)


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

    # the parser itself takes the flags the entry admits (cli.py:6888 wiring)
    ns = _parse(["compaction", "report", "--logs", "/tmp/logs", "--json"])
    assert getattr(ns, "compaction_json", False) is True
    ns = _parse(["compaction", "report", "--logs", "/tmp/logs"])
    assert getattr(ns, "logs", "") == "/tmp/logs"


def test_the_parser_knows_the_compaction_report():
    """The wiring (cli.py:6888 → configure_parser) defines the command.

    Input that would fail it: the ``compaction`` subcommand missing from
    ``build_parser`` (the origin/main state) or the report parser missing
    one of the flags the patch's gate entry admits.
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
