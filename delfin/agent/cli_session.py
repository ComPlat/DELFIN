"""``delfin-agent session`` and ``delfin-agent messages`` — the parser
blocks, the handlers, and the training-trajectory export.

Moved out of ``cli.py`` intact (2026-12-18, the same one-hunk pattern as
``cli_swarm``): cli.py builds the two subparsers and hands them to
:func:`configure_session_parser` / :func:`configure_messages_parser`, so
the per-action flags are argparse's own, and ``build_parser`` — which sits
at its size budget — does not grow for every flag a session verb adds.

``session train`` is new: it reaches :mod:`delfin.agent.training_export`,
the one place a session becomes a training trajectory (redaction, consent,
measured labels, benchmark exclusion, the data card all live there; this
module only reads the flags and prints the card it gets back).
"""
from __future__ import annotations

import argparse
import sys


def configure_session_parser(parser: argparse.ArgumentParser
                             ) -> argparse.ArgumentParser:
    """Give *parser* the session subcommands; route to :func:`cmd_session`."""
    sub = parser.add_subparsers(dest="session_action", required=True)
    ls = sub.add_parser("ls", help="List recent sessions")
    ls.add_argument("--limit", type=int, default=20)
    srch = sub.add_parser("search", help="Grep across session chats")
    srch.add_argument("query")
    exp = sub.add_parser(
        "export", help="Export a session as a replayable notebook")
    exp.add_argument("session_id",
                     help="Session id, or 'latest' for the most recent")
    exp.add_argument("--notebook", default="",
                     help="Write the notebook here (default: <session_id>.ipynb)")
    train = sub.add_parser(
        "train",
        help="Export this account's sessions as redacted, measured-outcome "
             "training trajectories (JSONL) with a data card")
    train.add_argument("--out", required=True,
                       help="Directory for trajectories.jsonl + data_card.json")
    train.add_argument("--sessions-root", default="",
                       help="Read this session store instead of the default "
                            "(needs a person's per-source allow line)")
    train.add_argument("--allow-file", default="",
                       help="File of per-source allow lines written by a "
                            "person")
    train.add_argument("--max-row-tokens", type=int, default=0,
                       help="Compress each row to at most this many tokens "
                            "(0 = no compression)")
    train.add_argument("--model-licences", default="",
                       help="JSON file mapping model id -> output licence")
    train.add_argument("--names-file", default="",
                       help="File naming additional identifying names to "
                            "redact")
    train.add_argument("--exclude-task-ids", default="",
                       help="Comma-separated benchmark task ids to exclude "
                            "besides the packaged suite")
    train.add_argument("--waves-root", default="",
                       help="Swarm waves root for member landtest labels "
                            "(default: the swarm's own setting)")
    train.add_argument("--json", action="store_true",
                       help="Print the data card as JSON")
    parser.set_defaults(func=cmd_session)
    return parser


def configure_messages_parser(parser: argparse.ArgumentParser
                              ) -> argparse.ArgumentParser:
    """Give *parser* the messages subcommands; route to :func:`cmd_messages`."""
    sub = parser.add_subparsers(dest="messages_action", required=True)
    msgs_ls = sub.add_parser("ls",
                             help="List the mail the sender knows about")
    msgs_ls.add_argument("--from", dest="from_key", default="",
                         help="Sender key; without it nothing is shown")
    msgs_status = sub.add_parser(
        "status", help="Receipt for one message (queued/delivered/read/"
                       "unknown)")
    msgs_status.add_argument(
        "message_id", help="The message id to ask about")
    msgs_status.add_argument("--from", dest="from_key", default="",
                             help="Sender key; without it status is unknown")
    parser.set_defaults(func=cmd_messages)
    return parser


def cmd_messages(args: argparse.Namespace) -> int:
    """Delivery receipts for one sender, from the terminal.

    Both subcommands are scoped to the caller's own ``--from`` key
    (``status(message_id, from_key)`` / ``ls(from_key)``), the security
    boundary the operator set: a caller that names no key, or a key that is
    not the sender, sees nothing -- ``unknown`` covers both 'no such message'
    and 'not yours', so a foreign message's existence is never revealed.
    Rows and receipts carry no message body, so the CLI never prints one.
    """
    from . import session_messages as _msgs
    from_key = getattr(args, "from_key", "") or ""
    if args.messages_action == "ls":
        rows = _msgs.ls(from_key)
        if not rows:
            print("(nothing to see)" if not from_key else "(no messages)")
            return 0
        for r in rows:
            print(f"{r['id'][:12]:<14} "
                  f"{str(r.get('to') or ''):<12} {r['status']}")
        return 0
    if args.messages_action == "status":
        mid = getattr(args, "message_id", "") or ""
        if not mid:
            print("ERROR: message_id is required", file=sys.stderr)
            return 2
        print(_msgs.status(mid, from_key))
        return 0
    print("ERROR: unknown messages action", file=sys.stderr)
    return 2


def cmd_session(args: argparse.Namespace) -> int:
    from . import session_store as _ss
    if args.session_action == "ls":
        rows = _ss.list_sessions(limit=args.limit or 20)
        if not rows:
            print("(no saved sessions)")
            return 0
        import time
        for r in rows:
            when = time.strftime("%Y-%m-%d %H:%M",
                                  time.localtime(r.get("updated_at", 0)))
            print(f"{when}  {r['session_id'][:16]:<18}  "
                  f"{r.get('title','')[:60]}")
        return 0
    if args.session_action == "search":
        if not args.query:
            print("ERROR: query is required", file=sys.stderr)
            return 2
        q = (args.query or "").lower()
        hits = []
        for r in _ss.list_sessions(limit=100):
            data = _ss.load_session(r["session_id"]) or {}
            for i, m in enumerate(data.get("chat_messages") or []):
                if q in str(m.get("content", "")).lower():
                    hits.append((r["session_id"], i, m.get("role", "?"),
                                 str(m.get("content", ""))[:120]))
        for sid, i, role, snippet in hits[:30]:
            print(f"  {sid[:12]}  msg#{i:<3}  {role:<10}  "
                  f"{snippet.replace(chr(10), ' ')}")
        if not hits:
            print(f"(no matches for {args.query!r})")
        return 0
    if args.session_action == "export":
        from . import session_export as _se
        sid = args.session_id
        if sid == "latest":
            row = _ss.latest_session()
            if not row:
                print("ERROR: no saved sessions to export", file=sys.stderr)
                return 1
            sid = row["session_id"]
        data = _ss.load_session(sid)
        if data is None:
            print(f"ERROR: session {sid!r} not found", file=sys.stderr)
            return 1
        out = args.notebook or f"{sid}.ipynb"
        path = _se.export_session_to_file(data, out)
        print(f"exported {sid} -> {path}")
        return 0
    if args.session_action == "train":
        from . import training_export as _te
        argv = ["--out", args.out]
        for flag, value in (
                ("--sessions-root", args.sessions_root),
                ("--allow-file", args.allow_file),
                ("--model-licences", args.model_licences),
                ("--names-file", args.names_file),
                ("--exclude-task-ids", args.exclude_task_ids),
                ("--waves-root", args.waves_root)):
            if value:
                argv += [flag, value]
        if args.max_row_tokens:
            argv += ["--max-row-tokens", str(args.max_row_tokens)]
        if args.json:
            argv.append("--json")
        return _te.main(argv)
    print(f"ERROR: unknown session action {args.session_action!r}",
          file=sys.stderr)
    return 2
