"""``delfin-agent sessions checkpoints`` / ``sessions rewind`` -- the surface.

The work lives in :mod:`delfin.agent.checkpoints`; this module is the argv a
person types and the lines they read, and nothing else. It follows
``cli_swarm.configure_parser``: ``delfin/agent/cli.py`` calls
:func:`configure_parser` on its existing ``sessions`` subparser, so both verbs
are parsed by argparse itself and this file owns every argument and every
word of output.

Why the two verbs live under ``sessions``
-----------------------------------------
A checkpoint belongs to one saved session, and ``sessions`` is already the
verb that answers "what ran here before" (``sessions`` alone lists, and
``--load`` shows what is open). A separate top-level ``checkpoints`` command
would have made a second place to look for the same question.
"""

from __future__ import annotations

import argparse
import json


def configure_parser(sessions_parser: argparse.ArgumentParser
                     ) -> argparse.ArgumentParser:
    """Add ``checkpoints`` and ``rewind`` to the ``sessions`` subparser."""
    sub = None
    # The ``sessions`` parser attaches its OWN subparsers object for
    # ``audit``, on the same dest (``sessions_action``). Re-use that one:
    # calling add_subparsers again here would put a second dispatcher in the
    # chain, and argparse routes a given verb to only one of them.
    for action in sessions_parser._actions:
        if isinstance(action, argparse._SubParsersAction):
            sub = action
            break
    if sub is None:
        sub = sessions_parser.add_subparsers(dest="sessions_action",
                                            required=False)

    listings = sub.add_parser(
        "checkpoints",
        help="Numbered checkpoints of a session (T<turn>.S<step> and "
             "T<turn>.end), and the files each one restores")
    listings.add_argument("session", help="The session id to index")
    listings.add_argument("--json", action="store_true", dest="cp_json",
                          help="Print the index as JSON")
    listings.set_defaults(func=_cmd_checkpoints)

    rewind = sub.add_parser(
        "rewind",
        help="Put a session's files and conversation back to a checkpoint "
             "(T2.S1 or T3.end)")
    rewind.add_argument("session", help="The session id to rewind")
    rewind.add_argument("--to", required=True, dest="target", metavar="ID",
                        help="The checkpoint to go back to (T2.S1, T3.end)")
    rewind.add_argument("--dry-run", action="store_true", dest="dry_run",
                        help="Say what would change and change nothing")
    which = rewind.add_mutually_exclusive_group()
    which.add_argument("--files-only", action="store_true", dest="files_only",
                       help="Restore the files, leave the conversation")
    which.add_argument("--conversation-only", action="store_true",
                       dest="conversation_only",
                       help="Truncate the conversation, leave the files")
    rewind.set_defaults(func=_cmd_rewind)

    branch = sub.add_parser(
        "branch",
        help="Start a NEW session at a checkpoint: the conversation cut "
             "there and a copy of the workspace restored to it "
             "(the original is untouched)")
    branch.add_argument("session", help="The session id to branch from")
    branch.add_argument("--at", required=True, dest="target", metavar="ID",
                        help="The checkpoint to start at (T2.S1, T3.end)")
    branch.add_argument("--workspace", default="", dest="workspace",
                        help="Where the workspace copy goes (default: a "
                             "sibling <name>.branch-<id> beside the original)")
    branch.set_defaults(func=_cmd_branch)
    return sessions_parser


def _cmd_branch(args: argparse.Namespace) -> int:
    """``sessions branch SID --at ID`` -- a new session on a copy."""
    from . import checkpoints as cp

    session_id = str(getattr(args, "session", "") or "")
    target = str(getattr(args, "target", "") or "")
    wanted = str(getattr(args, "workspace", "") or "") or None
    result = cp.branch(session_id, target, workspace=wanted)
    if not result["ok"]:
        print(f"Refused branch at {result.get('checkpoint') or target}; "
              "nothing was changed.")
        if result.get("refused") == "too_large":
            print(f"  {result['message']}")
        else:
            print(f"  {result.get('message') or 'refused'}")
        for row in result.get("conflicts") or []:
            print(f"  CONFLICT: {_short(row.get('path', ''))} -- "
                  f"{row.get('reason', '')}; left exactly as it is")
        return 2 if result.get("refused") == "checkpoint" else 1

    print(f"branched {result['source']} at {result['checkpoint']}")
    print(f"  new session: {result['session_id']}")
    print(f"  workspace:   {result['workspace']}")
    conv = result["conversation"]
    if conv.get("cut"):
        print(f"  conversation: {conv['before']} -> {conv['after']} messages")
    files = result["files"]
    if files.get("restored"):
        print(f"  restored {len(files['restored'])} file(s): "
              f"{', '.join(_short(p) for p in files['restored'])}")
    print("  the original session and workspace were not changed.")
    return 0


def _cmd_checkpoints(args: argparse.Namespace) -> int:
    """``sessions checkpoints SID`` -- the points this session can go back to."""
    from . import checkpoints as cp

    session_id = str(getattr(args, "session", "") or "")
    rows = cp.checkpoints(session_id)
    if getattr(args, "cp_json", False):
        print(json.dumps([
            {"id": c.id, "turn": c.turn, "step": c.step,
             "files": c.paths, "restores_files": c.restores_files}
            for c in rows], indent=2))
        return 0
    if not rows:
        print(f"No checkpoints for session {session_id}: it has no recorded "
              "steps and no saved conversation.")
        return 0
    print(f"{'checkpoint':<12} {'files':<6} what it restores")
    for c in rows:
        count = len(c.seqs)
        what = ", ".join(_short(p) for p in c.paths) or "(conversation only)"
        print(f"{c.id:<12} {count:<6} {what}")
    print()
    print("Rewind with: delfin-agent sessions rewind <session> --to <id> "
          "[--dry-run]")
    return 0


def _cmd_rewind(args: argparse.Namespace) -> int:
    """``sessions rewind SID --to ID`` -- the restore itself."""
    from . import checkpoints as cp

    session_id = str(getattr(args, "session", "") or "")
    target = str(getattr(args, "target", "") or "")
    try:
        result = cp.rewind(
            session_id, target,
            files_only=bool(getattr(args, "files_only", False)),
            conversation_only=bool(getattr(args, "conversation_only", False)),
            dry_run=bool(getattr(args, "dry_run", False)),
        )
    except ValueError as exc:
        # A target that names no checkpoint is the one mistake that must not
        # be answered with a guess: say what the session does have.
        print(f"ERROR: {exc}")
        return 2

    if not result["ok"]:
        # A refused rewind did nothing: say what was refused and why, and
        # do not describe a rewind that did not happen.
        print(f"Refused rewind to {result['checkpoint']}; nothing was changed.")
        for row in result["conflicts"]:
            print(f"  CONFLICT: {_short(row['path'])} -- {row['reason']}; "
                  "left exactly as it is")
        for row in result["uncaptured"]:
            print(f"  not restorable: {_short(row['path'])} ({row['reason']})")
        print("Resolve the conflicts above first, or choose another "
              "checkpoint (delfin-agent sessions checkpoints "
              f"{session_id}).")
        return 1

    label = "would rewind" if result["dry_run"] else "rewound"
    print(f"{label} to {result['checkpoint']}")

    files = result["files"]
    if result["conversation"]["cut"]:
        print(f"  conversation: {result['conversation']['before']} -> "
              f"{result['conversation']['after']} messages")
    if files["restored"]:
        verb = "would restore" if result["dry_run"] else "restored"
        print(f"  {verb} {len(files['restored'])} file(s): "
              f"{', '.join(_short(p) for p in files['restored'])}")
    elif not result["conversation"]["cut"]:
        print("  no file changes to restore")

    for row in result["uncaptured"]:
        print(f"  not restorable: {_short(row['path'])} ({row['reason']})")
    for row in result["conflicts"]:
        print(f"  CONFLICT: {_short(row['path'])} -- {row['reason']}; "
              "left exactly as it is")

    if result["dry_run"]:
        print()
        print("Dry run: nothing was changed. Drop --dry-run to do it.")
    return 0


def _short(path: str) -> str:
    """The last two path components -- enough to recognise, short enough to read."""
    parts = [p for p in str(path).replace("\\", "/").split("/") if p]
    return "/".join(parts[-2:]) if len(parts) > 1 else (parts[-1] if parts else "")


def main(argv: list[str] | None = None) -> int:
    """Standalone entry point (tests and manual use): ``sessions <verb> ...``."""
    parser = argparse.ArgumentParser(prog="delfin-agent sessions")
    configure_parser(parser)
    args = parser.parse_args(argv)
    handler = getattr(args, "func", None)
    if handler is None:
        parser.print_help()
        return 2
    return int(handler(args) or 0)
