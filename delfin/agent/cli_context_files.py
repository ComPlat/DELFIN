"""The ``delfin-agent context-files`` surface, plus ``init`` moved here.

One module for the two commands that own workspace instruction files:
``init`` scaffolds them (its handler stays in cli.py and is passed in --
the scaffolder is the writer's side, unchanged), ``context-files`` is the
person's side of the loader gate (``delfin.agent.context_guard``): what
was refused, what was approved, and approving the exact bytes of a file
after reading it.

Why ``approve`` lives at the CLI and nowhere the model can reach: the
gate's line says which file, which line, and which shape was found; the
decision that these bytes are the project's real rules belongs to the
person, so it is a command a person types (the same boundary as
``approvals approve`` -- a session may list, never grant). The handler
refuses to run inside an agent session (``approval_guard`` marker), so an
injected prompt cannot type the approval for the model that asked for it.

The parser hook is exactly the two lines in cli.py's ``build_parser``
(same pattern as ``cli_swarm`` / ``cli_checkpoints``); everything else is
here and tested here.
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path


def configure_parser(init_p: argparse.ArgumentParser,
                     sub: argparse.Action,
                     cmd_init) -> None:
    """Register ``context-files`` and re-attach the moved ``init`` parser.

    ``init_p`` is the parser cli.py already built (help kept on cli.py's
    side so 'delfin-agent --help' reads the same); this adds its arguments
    and its handler, and adds the new ``context-files`` command to
    ``sub``.
    """
    init_p.add_argument("path", nargs="?", default=".")
    init_p.add_argument("--force", action="store_true",
                        help="Overwrite existing files")
    init_p.set_defaults(func=cmd_init)

    ctx = sub.add_parser(
        "context-files",
        help="Workspace instruction files (AGENTS.md, DELFIN.MD, ...) the "
             "loader gate refused: list them, or approve one's exact bytes")
    ctx_sub = ctx.add_subparsers(dest="context_files_action", required=False)
    ctx_ls = ctx_sub.add_parser("ls", help="What is refused (the default)")
    ctx_ls.add_argument("--root", default="",
                        help="Workspace to list (default: this directory)")
    ctx_ok = ctx_sub.add_parser(
        "approve",
        help="Load one file whose exact bytes you have reviewed; an edit "
             "to it afterwards is a different hash and re-asks")
    ctx_ok.add_argument("path", help="The file (review it first!)")
    ctx_no = ctx_sub.add_parser("revoke",
                                help="Withdraw an approval by content hash")
    ctx_no.add_argument("digest", help="The sha256 from 'ls' or the notice")
    ctx.set_defaults(func=cmd_context_files, context_files_action="ls")


def cmd_context_files(args: argparse.Namespace) -> int:
    from .approval_guard import inside_agent_session
    from . import context_guard

    action = getattr(args, "context_files_action", None) or "ls"
    if action in ("approve", "revoke") and inside_agent_session():
        print("Refused: an agent session cannot approve its own context "
              "file. Ask the person to run this command.", file=sys.stderr)
        return 2
    if action == "ls":
        root = Path(args.root).expanduser().resolve() if args.root else None
        rows = context_guard.pending(root=root)
        if not rows:
            print("No workspace instruction file is currently refused.")
            return 0
        for r in rows:
            lines = ", ".join(f"{k} (line {n})" for k, n
                              in zip(r["kinds"], r["lines"]))
            print(f"{r['path']}\n    sha256 {r['digest']}\n    {lines}")
        print("\nApprove after reading the file: delfin-agent "
              "context-files approve <path>")
        return 0
    if action == "approve":
        p = Path(args.path).expanduser()
        try:
            digest = context_guard.approve(p)
        except OSError as exc:
            print(f"ERROR: cannot read {p}: {exc}", file=sys.stderr)
            return 1
        print(f"Approved these bytes (sha256 {digest}); the file loads "
              "again unchanged. Any later edit re-asks.")
        return 0
    if action == "revoke":
        if context_guard.revoke(args.digest.strip()):
            print("Approval revoked; the file is refused again.")
            return 0
        print("No approval for that hash.", file=sys.stderr)
        return 1
    print(f"Unknown action: {action}", file=sys.stderr)
    return 2
