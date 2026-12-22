"""The `cli` provider: generated entries, known names, drift.

Red-before-green: this test is committed before the provider exists,
so a pass means nothing. Once `delfin.dashboard.lookup.providers`
registers `cli`, every check here runs green without editing the test.

Entries are GENERATED from the code (argparse parsers, `_SLASH_COMMANDS`,
swarm verb parsers), so a new subcommand shows up in the header search
without anyone editing a data file.
"""


from delfin.dashboard.lookup import KNOWN_KINDS, entries_by_kind, search


def test_cli_kind_is_known_and_registered():
    assert "cli" in KNOWN_KINDS, "the cli provider must join KNOWN_KINDS"
    entries = entries_by_kind("cli")
    assert entries, "cli provider returned no entries"


def test_cli_entries_are_valid():
    for e in entries_by_kind("cli"):
        assert e.kind == "cli"
        assert e.name, "cli entry with empty name"
        assert e.summary, f"cli entry {e.name!r}: empty summary"
        assert e.where, f"cli entry {e.name!r}: missing where"


def test_cli_entries_cover_the_three_surfaces():
    entries = entries_by_kind("cli")
    names = {e.name for e in entries}
    # delfin CLI: generated from delfin.cli.main's dispatch chain (ast)
    assert "cleanup" in names, "no delfin dispatch entry"
    # delfin CLI parser options: generated from cli_helpers._build_parser
    assert "--recalc" in names, "no delfin parser option entry"
    # delfin-agent CLI: introspected from delfin.agent.cli.build_parser
    assert "chat" in names, "no delfin-agent subcommand entry"
    # swarm verbs: introspected from cli_swarm.configure_parser
    assert any(n.startswith("swarm ") for n in names), "no swarm verb entry"
    # slash commands: read from tab_agent._SLASH_COMMANDS
    assert any(n.startswith("/") for n in names), "no slash command entry"


def test_every_dispatched_delfin_subcommand_appears():
    """Review blocker 2: the dispatch chain in ``delfin.cli.main`` is the
    source for the ``delfin`` surface. A branch added there must surface
    in the registry without anyone editing this package or a data file —
    generated from the chain, never hand-copied.
    """
    import inspect
    import re

    import delfin.cli as cli_mod

    src = inspect.getsource(cli_mod.main)
    dispatched = set(re.findall(r'arg_list\[0\] == "([a-zA-Z_\-]+)"', src))
    m = re.search(r"arg_list\[0\] in \{([^}]*)\}", src)
    if m:
        dispatched.update(
            s.strip().strip("'\"") for s in m.group(1).split(","))
    assert len(dispatched) >= 20, "dispatch-chain probe found too few branches"
    names = {e.name for e in entries_by_kind("cli")}
    for name in dispatched:
        assert name in names, (
            f"delfin subcommand {name!r} is dispatched in delfin.cli.main "
            "but missing from the cli provider — entries must be generated "
            "from the dispatch chain, not hand-copied")


def test_delfin_parser_options_appear():
    """Review blocker 2: every option string the main parser defines —
    short and long — must surface in the registry. Introspected from
    ``cli_helpers._build_parser``, so a new ``add_argument`` here is
    caught when the lookup misses it.
    """
    import argparse

    from delfin.cli_helpers import _build_parser

    names = {e.name for e in entries_by_kind("cli")}
    for e in entries_by_kind("cli"):
        names.update(e.aliases or ())
    for action in _build_parser()._actions:
        if isinstance(action, argparse._SubParsersAction):
            continue
        for opt in action.option_strings:
            assert opt in names, (
                f"parser option {opt!r} is defined by "
                "cli_helpers._build_parser but missing from the cli provider")


def test_swarm_verb_drift_is_generated():
    """Review minor 4: swarm verbs are generated from
    ``cli_swarm.configure_parser`` — a verb added there must surface."""
    import argparse

    from delfin.agent.cli_swarm import configure_parser

    parser = argparse.ArgumentParser()
    configure_parser(parser)
    verbs = [ca.dest for a in parser._actions
             if isinstance(a, argparse._SubParsersAction)
             for ca in a._choices_actions]
    assert verbs, "probe found no swarm verbs"
    names = {e.name for e in entries_by_kind("cli")}
    for verb in verbs:
        assert f"swarm {verb}" in names, f"swarm verb {verb!r} missing"


def test_slash_command_drift_is_generated():
    """Review minor 4: slash commands are generated from
    ``tab_agent._SLASH_COMMANDS`` — a command added there must surface."""
    from delfin.dashboard.tab_agent import _SLASH_COMMANDS

    names = {e.name for e in entries_by_kind("cli")}
    for _group, cmd, _help, _flag in _SLASH_COMMANDS:
        assert cmd in names, f"slash command {cmd!r} missing"


def test_known_cli_names_are_found_by_search():
    for query in ("recalc", "chat", "/submit"):
        # `search` is lru_cached, so `kinds` must be a tuple (hashable).
        hits = search(query, kinds=("cli",))
        assert hits, f"search('{query}') must find a cli entry"
        assert all(h.kind == "cli" for h in hits)


def test_a_new_item_in_code_shows_up_without_editing_data():
    """Generated-provider drift test: the registry reflects the code's
    own tables, not a frozen copy."""
    import argparse

    import delfin.agent.cli as agent_cli

    parser = agent_cli.build_parser()
    sub_action = next(
        a for a in parser._actions
        if isinstance(a, argparse._SubParsersAction))
    parsers = sub_action.choices
    assert "chat" in parsers  # sanity: the table the provider reads

    # A subcommand the parsers hold must surface as an entry, even one
    # added tomorrow -- no data-file edit can be needed for that.
    entries = entries_by_kind("cli")
    names = {e.name for e in entries}
    for name in parsers:
        assert name in names, (
            f"subcommand {name!r} is in the parser but missing from the "
            "cli provider: entries must be generated, not curated")
