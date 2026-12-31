"""``delfin-agent debrief`` -- the surface.

The reading lives in :mod:`delfin.agent.debrief`; this module is the argv a
person types and the lines they read, and nothing else. It follows
``cli_checkpoints.configure_parser``: ``delfin/agent/cli.py`` calls
:func:`configure_parser` on its top-level subparsers, so the verb is parsed
by argparse itself and this file owns every argument and every word of
output.

It is its own module because ``cli.py`` holds no headroom under its size
ceiling (the ratchet in tests/test_no_agent_module_grows_past_its_budget.py
counts body lines and forbids raising a ceiling), so the verb, its parser
and its handler live here and cli.py spends one import line to reach them.
"""

from __future__ import annotations

import argparse
import json
import sys


def cmd_debrief(args: argparse.Namespace) -> int:
    """What a finished session cost the person, as findings.

    The reading lives in ``delfin.agent.debrief``; this verb prints the
    debrief object (``--json``) or one line per finding, keeps
    ``~/.delfin/debriefs/<id>.json`` unless ``--no-write``, and refuses
    with exit 2 when the session's records could not be read or the file
    could not be kept -- never an empty finding list.
    """
    from . import debrief as _deb

    ref = (getattr(args, "session", "") or "latest").strip() or "latest"
    data = _deb.debrief(ref)
    if not data.get("ok"):
        print(f"debrief: {data.get('reason') or 'unreadable'}",
              file=sys.stderr)
        return 2
    written = ""
    if not getattr(args, "no_write", False):
        path = _deb.write_debrief(data)
        if path is None:
            print("debrief: the debrief could not be written to "
                  f"{_deb.debrief_dir()}", file=sys.stderr)
            return 2
        written = str(path)
    # Only the sanitised view is printed: named fields, each one through the
    # debrief's privacy gate (``debrief.printable``), never ``data`` itself.
    view = _deb.printable(data, written=written)
    if getattr(args, "json", False):
        print(json.dumps(view, ensure_ascii=False))
    else:
        print(_deb.render(view))
    return 0


def configure_parser(sub: argparse.ArgumentParser) -> None:
    """Add the ``debrief`` verb to the top-level subparsers."""
    # debrief — what a finished session cost the person, as findings
    deb = sub.add_parser(
        "debrief",
        help="What a finished session cost the person: repeated approval "
             "dialogs, dialogs answered for refused calls, false blocks, "
             "argument-name retries, stale background runs, sleep polling, "
             "invented URLs, loops (default: the most recent session)",
    )
    deb.add_argument("session", nargs="?", default="latest",
                     help="Session id, an id prefix, or 'latest' "
                          "(the default)")
    deb.add_argument("--json", action="store_true",
                     help="Print the debrief object as JSON")
    deb.add_argument("--no-write", action="store_true",
                     help="Do not keep ~/.delfin/debriefs/<id>.json")
    deb.set_defaults(func=cmd_debrief)


def add_prompt_size_parser(sub: argparse._SubParsersAction,
                           handler=None) -> None:
    """Register the ``prompt-size`` verb (the audit_cmd handler pattern).

    Pure move out of cli.py's build_parser: that module holds no headroom
    under its size ceiling, so this pre-existing verb's twelve parser lines
    live here and cli.py spends three to reach them.
    """
    p = sub.add_parser(
        "prompt-size",
        help="Per-section chars/estimated tokens of the composed system "
             "prompt, split into the cacheable stable prefix and the "
             "per-turn volatile tail",
    )
    p.add_argument("--role", default="solo_agent",
                   help="Role id to compose for (default: solo_agent)")
    p.add_argument("--mode", default="solo",
                   help="Mode id to compose for (default: solo)")
    p.set_defaults(func=handler)