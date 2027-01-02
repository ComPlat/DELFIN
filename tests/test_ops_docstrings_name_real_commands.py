"""Every ``ACTION: /...`` an ops_server docstring names must be real.

``tool_list_ssh_transfer_jobs`` once pointed at ``ACTION: /calc options
ssh-transfer`` — a command no dashboard parser accepts (the same dead
spelling #1632 removed from ``delfin/api.py``). An agent that reads the
docstring and emits the ACTION gets nothing: the dispatcher matches
``/calc ls|cd|select|read|tail|info|tree|search``, never ``options``.

The check reads the command table from the dashboard module itself, so a
command that is removed later fails here instead of rotting in a doc.
"""
import inspect

from delfin.ops_server import server as ops_server


def _docstrings_of_ops_tools():
    """Every public ``tool_*`` docstring in ops_server/server.py."""
    for name, fn in inspect.getmembers(ops_server, inspect.isfunction):
        if name.startswith("tool_") and fn.__module__ == ops_server.__name__:
            yield name, inspect.getdoc(fn) or ""


def _dashboard_accepted_prefixes():
    """The slash commands the dashboard dispatcher really accepts.

    ``_SLASH_COMMANDS`` is the table the dashboard's own help generates
    from; its first column is the command verb (``/calc ls``). Read from
    the module, never copied.
    """
    from delfin.dashboard import tab_agent
    return {cmd[0] for cmd in tab_agent._SLASH_COMMANDS}


def _dashboard_accepted_first_words():
    """Dispatcher verb roots: the first word of every table row."""
    return {row.split()[0] for row in _dashboard_accepted_prefixes()}


def test_every_action_in_ops_docstrings_is_a_known_command():
    """Each ``ACTION: /verb sub`` in an ops docstring reaches the dispatcher.

    An ACTION names a root verb (``/calc``) and often a subcommand
    (``/calc info``); the root must be one the dispatcher accepts and any
    subcommand must appear verbatim in the dashboard's command table.
    """
    known = _dashboard_accepted_prefixes()
    roots = _dashboard_accepted_first_words()
    problems = []
    for tool, doc in _docstrings_of_ops_tools():
        for line in doc.splitlines():
            stripped = line.strip()
            if not stripped.startswith("ACTION:"):
                continue
            cmd = stripped[len("ACTION:"):].strip()
            if not cmd.startswith("/"):
                continue
            root = cmd.split()[0]
            if root not in roots:
                problems.append(f"{tool}: {root} is not a dashboard verb")
            elif cmd not in known and len(cmd.split()) > 1:
                problems.append(
                    f"{tool}: {cmd} is not in the dashboard command table")
    assert not problems, "dead ACTION commands in ops docstrings: " + "; ".join(
        problems)


def test_ssh_transfer_docstring_no_longer_names_calc_options():
    """The dead spelling this package fixed stays out of the docstring.

    ``/calc options`` was never a dispatcher verb — the (Options) menu is
    the calc folder's widget menu, driven by ``run_calc_option``, not a
    slash command. Red on origin/main, which carried the dead line.
    """
    doc = inspect.getdoc(ops_server.tool_list_ssh_transfer_jobs) or ""
    assert "/calc options" not in doc, (
        "tool_list_ssh_transfer_jobs names ACTION: /calc options — "
        "the dashboard parser has no such command")
    # and the sentence still points somewhere real: the two live routes.
    assert "run_calc_option" in doc or "/calc info" in doc


def test_the_named_action_reaches_a_real_dashboard_verb():
    """Whatever the transfer docstring names, the dispatcher accepts."""
    doc = inspect.getdoc(ops_server.tool_list_ssh_transfer_jobs) or ""
    known = _dashboard_accepted_prefixes()
    roots = _dashboard_accepted_first_words()
    for line in doc.splitlines():
        stripped = line.strip()
        if stripped.startswith("ACTION:"):
            cmd = stripped[len("ACTION:"):].strip()
            root = cmd.split()[0]
            assert root in roots, f"{cmd} is not a dashboard verb"
            assert cmd in known or len(cmd.split()) == 1, (
                f"{cmd} is not in the dashboard command table")
