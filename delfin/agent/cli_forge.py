"""``delfin-agent forge`` — the watcher's two verbs.

``forge watch`` is the loop (``--once`` for one pass, ``--dry-run`` to see
what it would draft and consume nothing); ``forge drafts`` lists what is
waiting in the queue. Both are read-only towards the forge.

The daemon half follows ``scheduler_daemon``'s pid-file pattern — one
instance per state root, the pid written where the queue lives — so a
second ``forge watch`` says so and exits instead of drafting everything
twice.
"""

from __future__ import annotations

import json
import sys
import time
from pathlib import Path

from . import forge_watch

_PID_NAME = "forge_watch.pid"


def _pid_path() -> Path:
    return forge_watch.state_dir() / _PID_NAME


def _repos(raw: str) -> list[str]:
    return [r.strip() for r in str(raw or "").split(",") if r.strip()]


def _print_event(ev) -> None:
    e = ev if isinstance(ev, dict) else ev.as_dict()
    print(f"  {e.get('kind', ''):<15} {e.get('repo', '')}#{e.get('number', 0)} "
          f"{str(e.get('title') or '')[:70]}")


def _forge_watch_command(args) -> int:
    repos = _repos(args.repos)
    if not repos:
        print("forge watch: --repos is required (e.g. --repos owner/name)",
              file=sys.stderr)
        return 2
    # P7.4's gate, at the start: an unattended watch runs only where the
    # host's confinement is at its strongest, and names the posture row.
    refusal = forge_watch.posture_refusal()
    if refusal:
        print(refusal, file=sys.stderr)
        return 2
    interval = max(int(args.interval or 300), 30)
    if args.dry_run:
        # A dry run neither drafts nor records: it lists what the next real
        # pass would take, so an operator can check the allow-list first.
        # Its failure is reported like the --once branch's below: the dry run
        # is the pre-flight for a real pass, so a missing `gh` must name
        # itself here rather than reach the operator as a traceback.
        try:
            drafts = forge_watch.run_once(repos, dry_run=True)
        except forge_watch.ForgeError as exc:
            print(f"forge watch: {exc}", file=sys.stderr)
            return 2
        if not drafts:
            print("forge watch: no event is due for a draft on "
                  + ", ".join(repos))
            return 0
        print(f"forge watch: {len(drafts)} event(s) would be drafted")
        for d in drafts:
            _print_event(d.event)
        return 0
    if args.once:
        return _locked_pass(repos)
    return _daemon(repos, interval)


def _locked_pass(repos: list[str]) -> int:
    """``--once`` under the daemon's pid lock.

    A pass loads the state, runs turns of up to 30 minutes, then saves the
    whole state: a ``--once`` beside a running daemon drafted the same event
    twice and the later save dropped the other pass's marks (review
    2026-12-06). One lock for both, so at most one pass runs.
    """
    from .scheduler_daemon import acquire_pid_lock, release_pid_lock
    lock = _pid_path()
    if not acquire_pid_lock(lock):
        print(f"forge watch is already running (pid file {lock}).",
              file=sys.stderr)
        return 3
    try:
        return _one_pass(repos)
    finally:
        release_pid_lock(lock)


def _one_pass(repos: list[str]) -> int:
    try:
        drafts = forge_watch.run_once(repos)
    except forge_watch.ForgeError as exc:
        print(f"forge watch: {exc}", file=sys.stderr)
        return 2
    if not drafts:
        print("forge watch: nothing new on " + ", ".join(repos))
        return 0
    for d in drafts:
        ev = d.event
        head = f"{ev.get('kind', ''):<15} {ev.get('repo', '')}#{ev.get('number', 0)}"
        if d.blocked:
            state = "BLOCKED (" + ", ".join(d.blocked.get("kinds") or
                                            [d.blocked.get("reason", "")]) + ")"
        elif d.skipped:
            state = "skipped: " + d.skipped
        elif d.error:
            state = "error: " + d.error
        else:
            state = f"drafted ({len(d.cites)} file(s) cited) — not sent"
        print(f"{head}  {state}")
    print(f"\n{len(drafts)} draft(s) queued under {forge_watch.drafts_dir()}; "
          "nothing was posted.")
    return 0


def _daemon(repos: list[str], interval: int) -> int:
    from .scheduler_daemon import acquire_pid_lock, release_pid_lock
    lock = _pid_path()
    if not acquire_pid_lock(lock):
        print(f"forge watch is already running (pid file {lock}).",
              file=sys.stderr)
        return 3
    try:
        print(f"forge watch: {', '.join(repos)} every {interval}s "
              f"(queue {forge_watch.drafts_dir()}; nothing is posted)")
        while True:
            try:
                _one_pass(repos)
            except forge_watch.ForgeError as exc:
                print(f"forge watch: {exc}", file=sys.stderr)
            time.sleep(interval)
    except KeyboardInterrupt:
        print("\nforge watch: stopped.")
        return 0
    finally:
        release_pid_lock(lock)


def _forge_drafts_command(args) -> int:
    rows, total = forge_watch.listed_drafts(limit=args.limit)
    if args.json:
        print(json.dumps({"total": total, "drafts": rows},
                         ensure_ascii=False, indent=2))
        return 0
    if not rows:
        print(f"No drafts queued ({forge_watch.drafts_dir()}).")
        return 0
    for r in rows:
        state = "BLOCKED" if r["blocked"] else (
            "skipped" if r["skipped"] else ("error" if r["error"] else "ready"))
        print(f"  {r['kind']:<15} {r['repo']}#{r['number']:<6} "
              f"{r['chars']:>6}c  {state:<8} {r['id']}")
    if total > len(rows):
        print(f"\n{len(rows)} of {total} draft(s) — --limit to see more.")
    else:
        print(f"\n{total} draft(s) queued; nothing has been posted.")
    return 0


def main(argv: list[str] | None = None) -> int:
    """Entry point behind ``delfin-agent forge`` (one parser block in cli)."""
    import argparse
    p = argparse.ArgumentParser(
        prog="delfin-agent forge",
        description="Watch allow-listed forge repositories and queue drafted "
                    "answers. It reads and drafts; it never posts.")
    sub = p.add_subparsers(dest="forge_action", required=True)

    w = sub.add_parser(
        "watch",
        help="List new issues, pull requests and review requests and draft an "
             "answer for each into the queue (nothing is posted)")
    w.add_argument("--repos", default="",
                   help="Allow-listed repositories, comma separated "
                        "(owner/name,owner2/name2)")
    w.add_argument("--interval", type=int, default=300,
                   help="Seconds between passes of the daemon (default 300)")
    w.add_argument("--once", action="store_true",
                   help="One pass, then exit")
    w.add_argument("--dry-run", action="store_true",
                   help="Print the events a pass would draft; consumes nothing")
    w.set_defaults(func=_forge_watch_command)

    d = sub.add_parser("drafts", help="List the drafts waiting in the queue")
    d.add_argument("--limit", type=int, default=20,
                   help="Show at most this many (default 20; the total is "
                        "always reported)")
    d.add_argument("--json", action="store_true", help="Print them as JSON")
    d.set_defaults(func=_forge_drafts_command)

    args = p.parse_args(list(sys.argv[1:] if argv is None else argv))
    return int(args.func(args) or 0)


if __name__ == "__main__":
    sys.exit(main())
