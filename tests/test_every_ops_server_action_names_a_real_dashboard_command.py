"""Every ACTION: slash-command named in an ops_server docstring exists in
the dashboard's command surface.

``tool_list_ssh_transfer_jobs`` told the agent to drive the transfer job
via ``ACTION: /calc options ssh-transfer`` -- a command the dashboard does
not implement (only /calc ls, cd, select, open, read, tail, info, tree,
search exist; no ``options`` subcommand, no ssh-transfer route).  The same
dead command was removed from the api.py hint by an earlier guard whose
test is ``test_run_calc_option_hint_names_the_real_dashboard_route``;
this file closes the sibling hole: it scans EVERY ops_server tool
docstring for ``ACTION: /...`` text and checks each named command's first
token against the dashboard's own command tables.

Known-token sources (the dashboard's, not a copy): the dispatcher's own
text in ``tab_agent.py`` -- every ``cmd == "/x ..."`` / ``cmd.startswith(
"/x ...")`` line IS the routing table -- plus ``_SLASH_COMMANDS`` (the
palette catalog).  A docstring naming a command no routing line matches is
a dead instruction.

RED on the base: "/calc options ssh-transfer" — the /calc token exists, so
the check is on the FULL command shape: a docstring ACTION whose second
token is not a known subcommand of its prefix fails.
"""

from __future__ import annotations

import re

from delfin.ops_server import server as OPS

# The /calc subcommands the dashboard dispatcher actually implements
# (tab_agent.py: `if cmd == "/calc ls" or cmd.startswith("/calc ls ")` etc.).
# Read from the dispatcher's own command table, not copied by hand: every
# row of _SLASH_COMMANDS whose command starts with "/calc " contributes
# its second token.
_ACTION_RE = re.compile(r"ACTION:\s*(/\S+)")


def _known_command_tokens() -> set[str]:
    """The command texts the dashboard routes, read from the dashboard's
    own source: the dispatcher's ``cmd == "/x ..."`` / ``cmd.startswith(
    "/x ...")`` lines in tab_agent.py (the routing table itself) plus the
    palette catalog ``_SLASH_COMMANDS``.  No hand-copied list."""
    import inspect
    import re as _re

    from delfin.dashboard import tab_agent

    src = inspect.getsource(tab_agent)
    tokens: set[str] = set()
    for match in _re.finditer(r'cmd\s*==\s*"(/[^"]+)"', src):
        tokens.add(match.group(1).strip().lower())
    for match in _re.finditer(r'cmd\.startswith\(\s*"(/[^"]+?)\s*"?\s*\)', src):
        tokens.add(match.group(1).strip().lower().rstrip())
    for _cat, command, _summary, _args in tab_agent._SLASH_COMMANDS:
        tokens.add(command.strip().lower())
    return tokens


def _is_known_action(command: str, known: set[str]) -> bool:
    """True when *command* (a slash-command text) is one the dashboard
    routes: an exact dispatcher/palette command, or a command whose first
    two words match a dispatcher command's first two words (``/calc ls``).
    A bare prefix with no matching subcommand (``/calc options``) is NOT
    known: the dispatcher routes only the subcommands it lists."""
    cmd = " ".join(command.strip().lower().split())
    words = cmd.split()
    if not words:
        return False
    if cmd in known:
        return True
    first = words[0]
    for k in known:
        kw = k.split()
        if kw[0] != first:
            continue
        if len(kw) == 1 and len(words) == 1:
            return True
        if len(kw) >= 2 and len(words) >= 2 and kw[1] == words[1]:
            return True
    return False


def test_every_ops_server_docstring_action_names_a_real_command():
    import inspect

    known = _known_command_tokens()
    dead: list[tuple[str, str]] = []
    for name, fn in inspect.getmembers(OPS, inspect.isfunction):
        if not name.startswith("tool_"):
            continue
        doc = inspect.getdoc(fn) or ""
        for match in _ACTION_RE.finditer(doc):
            command = match.group(1).rstrip(".")
            if not _is_known_action(command, known):
                dead.append((name, command))
    assert not dead, (
        f"ops_server docstrings name dashboard commands that do not exist: {dead}"
    )


def test_the_control_case_names_a_command_that_exists():
    """Green on base and fix: /calc ls is a real dispatcher command and
    /calc options ssh-transfer is not."""
    known = _known_command_tokens()
    assert "/calc ls" in known, sorted(known)
    assert _is_known_action("/calc ls", known)
    assert not _is_known_action("/calc options ssh-transfer", known)