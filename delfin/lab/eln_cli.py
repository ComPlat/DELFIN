"""``delfin-agent eln ...``: the person's side of an ELN write.

Reading (allowed everywhere): ``pending``, ``show ID``, ``collections``.

The person's action is ``approve ID``. What guards it, measured on this tree:
the process marker -- ``_person_only`` below and
:func:`delfin.lab.eln_write.grant` both refuse when
``DELFIN_AGENT_SESSION`` is set, and the tool side
(``delfin/lab/eln_tools.py``) files a request and then waits, so no tool
call sends a write. A second layer is in place: the command-text gate in
``delfin/agent/approval_guard.py`` refuses ``eln approve|deny`` and a Python
``eln_write.grant(...)`` call written as a command, as it refuses
``delfin-agent approvals approve``. The durable fix -- a grant no descendant of an agent process can
mint, rather than one that merely kept an environment variable -- belongs
with ``delfin/lab/approvals.py``, which carries the same single-layer shape
for lab actions (identical on ``origin/main``).

Why a command and not a tool. An agent that could approve its own ELN
write has no approval -- the two tools that matter here (``eln_draft``,
``eln_write``) file a request and then wait, so the only route from a
filed request to a sent one is this command, run by a person in their own
terminal. The signature underneath (:func:`delfin.lab.eln_write.grant`)
refuses the agent-session marker as well, so a shell that somehow reached
it still produces no valid grant.

The shape is ``delfin/lab/cli.py``'s, one file over, for the same reasons:
``--help`` lists what exists, every action prints JSON a person can read,
and a refusal exits non-zero with its reason on stderr.
"""

from __future__ import annotations

import argparse
import json
import sys


def _print(obj) -> None:
    print(json.dumps(obj, indent=1, default=str, sort_keys=True))


def _person_only(what: str) -> None:
    from delfin.agent.approval_guard import inside_agent_session
    if inside_agent_session():
        print(f"blocked: `eln {what}` is a person's action; this process was "
              "started by an agent session", file=sys.stderr)
        raise SystemExit(3)


def _confirm(base_url: str) -> bool:
    """Ask the person to type the address of the instance they mean.

    Typing the address is the confirmation, not pressing "y": a probe that
    creates elements must be aimed at a TEST instance, and the one way to be
    sure a person looked at WHICH instance is to make them write it.
    """
    print(f"`eln probe --test-instance` CREATES a collection and elements on "
          f"{base_url} and deletes them again where the API allows.\n"
          "Type that base URL to continue (anything else cancels): ",
          end="", flush=True)
    try:
        typed = input().strip().rstrip("/")
    except EOFError:
        return False
    if typed and typed != base_url.rstrip("/"):
        print(f"not {typed!r}: nothing was created. The probe would have used "
              f"{base_url}; if that is wrong, set DELFIN_ELN_URL or "
              f"lab.eln.base_url.", file=sys.stderr)
    return bool(typed) and typed == base_url.rstrip("/")


def _what(rec: dict) -> str:
    from . import eln_write
    return eln_write.describe(
        rec.get("element", ""),
        {"name": rec.get("name"), "collection_id": rec.get("collection_id"),
         "attachment": rec.get("attachment"), "changes": None})


def _show_first(request_id: str, yes: bool) -> bool:
    """Print what one request writes, then ask. True means approve."""
    from . import eln_write, store
    rec = store.snapshot().get("eln_writes", {}).get(str(request_id))
    if rec is None or rec.get("status") != "pending":
        return True                 # `grant` refuses it and says why
    print(f"{rec['id']}: {_what(rec)} at {rec.get('base_url')}")
    for line in rec.get("changes") or []:
        print(f"  {eln_write.visible(line)}")
    print("Before a change is sent, the present state of the entry is saved "
          f"in {store.lab_dir() / 'eln_history'}")
    if yes:
        return True
    print("Write this once? Type yes: ", end="", flush=True)
    try:
        return input().strip().lower() in ("yes", "y", "ja", "j")
    except EOFError:
        print()
        return False


def build_parser() -> argparse.ArgumentParser:
    p = argparse.ArgumentParser(
        prog="delfin-agent eln",
        description="Chemotion ELN: the person's approvals and readings")
    sub = p.add_subparsers(dest="cmd", required=True)
    sub.add_parser("pending", help="Writes waiting for your approval")
    s = sub.add_parser("show", help="One request in full")
    s.add_argument("request_id")
    a = sub.add_parser("approve", help="Approve one write (person only)")
    a.add_argument("request_id")
    a.add_argument("--yes", action="store_true",
                   help="Do not ask: you have read what it writes")
    sub.add_parser("collections",
                   help="The collections the ELN lets this account read")
    pb = sub.add_parser(
        "probe",
        help="Capture what the instance really answers, so a write shape "
             "counts as verified (reads only unless --test-instance)")
    pb.add_argument("--capture", default="",
                    help="Directory to write the fixtures to (default: the lab "
                         "directory's eln_captures)")
    pb.add_argument("--test-instance", action="store_true",
                    help="Also make the create calls. They run only inside a "
                         "collection this probe creates (delfin-probe-<date>), "
                         "after you type the base URL to confirm")
    pb.add_argument("--status", action="store_true",
                    help="Print which shapes a capture verifies, and stop")
    return p


def main(argv=None) -> int:
    args = build_parser().parse_args(argv)
    if args.cmd == "pending":
        from . import eln_write
        rows = []
        for rec in eln_write.pending():
            rows.append({
                "id": rec.get("id"),
                "what": eln_write.describe(
                    rec.get("element", ""),
                    {"name": rec.get("name"),
                     "collection_id": rec.get("collection_id"),
                     "attachment": rec.get("attachment"),
                     "changes": rec.get("changes")}),
                "server": rec.get("base_url"),
                "expires_in_s": max(0, int(rec.get("expires", 0)
                                           - eln_write._now())),
                "digest": str(rec.get("digest", ""))[:12],
            })
        _print(rows)
        return 0
    if args.cmd == "show":
        from . import store
        rec = store.snapshot().get("eln_writes", {}).get(str(args.request_id))
        if rec is None:
            print(f"no ELN write request {args.request_id!r}", file=sys.stderr)
            return 1
        _print(rec)
        return 0
    if args.cmd == "approve":
        _person_only("approve")
        from . import eln_write
        if not _show_first(args.request_id, args.yes):
            print("not approved; nothing will be sent", file=sys.stderr)
            return 1
        try:
            rec = eln_write.grant(args.request_id)
        except eln_write.WriteRefused as exc:
            print(f"refused: {exc}", file=sys.stderr)
            return 1
        print(f"approved {rec['id']}: {rec['element']} "
              f"{rec.get('name')!r} (single use, digest "
              f"{str(rec.get('digest', ''))[:12]})")
        return 0
    if args.cmd == "collections":
        from . import eln_api, eln_tools
        try:
            client = eln_tools._client()
            _print(client.collections())
        except eln_api.ClientError as exc:
            print(f"refused: {exc}", file=sys.stderr)
            return 1
        return 0
    if args.cmd == "probe":
        return _probe(args)
    return 2


def _probe(args) -> int:
    """``delfin-agent eln probe [--capture DIR] [--test-instance]``.

    A person's command, for the reason ``approve`` is one: it CREATES on the
    instance. The read-only run is a person's too -- it writes the capture
    into installation state -- but it is not refused inside an agent session,
    because a capture is what makes the shape gate answer yes and a session
    that cannot look at one cannot report what is missing.
    """
    from . import eln_api, eln_probe, eln_tools
    from pathlib import Path

    capture_dir = Path(args.capture).expanduser() if args.capture \
        else eln_probe.default_capture_dir()
    if args.status:
        _print({"capture_dirs": [str(p) for p in capture_dirs_for(args)],
                "shapes": eln_probe.status(capture_dirs_for(args))})
        return 0
    if args.test_instance:
        _person_only("probe --test-instance")
    try:
        client = eln_tools._client()
    except eln_api.ClientError as exc:
        print(f"refused: {exc}", file=sys.stderr)
        return 1
    record = eln_probe.run(
        client, capture_dir, allow_writes=bool(args.test_instance),
        confirm=_confirm if args.test_instance else None)
    for line in eln_probe.summary_lines(record):
        print(line)
    # A shape this server version does not serve (``absent``, recorded with
    # its reason) is not a shape that failed: it was measured and the answer
    # was "no such route". Everything else unverified is a failure.
    bad = [s for s, row in (record.get("shapes") or {}).items()
           if not row.get("verified") and not row.get("absent")]
    # A run that established nothing is a failed probe, not a quiet success:
    # the exit code is what a script (and the operator reading the log) sees.
    return 0 if (record.get("shapes") and not bad) else 1


def capture_dirs_for(args) -> list:
    """Where ``--status`` reads captures from: ``--capture`` wins if given."""
    from . import eln_probe
    if getattr(args, "capture", ""):
        from pathlib import Path
        return [Path(args.capture).expanduser()]
    return eln_probe.capture_dirs()
