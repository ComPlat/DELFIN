"""``delfin-agent swarm wave from-findings`` -- parser and handler.

Kept out of cli_swarm.py so that module stays inside its size budget (the
pattern of cli_debrief.py for the top-level ``debrief`` verb).  The verb
turns debrief findings into a queued wave proposal through the same
person-approval gate as every other wave.
"""

from __future__ import annotations

import argparse
import json


def add_parser(wsub: argparse._SubParsersAction) -> None:
    """Register the ``from-findings`` verb on the wave subparsers."""
    w = wsub.add_parser(
        "from-findings",
        help="Turn debriefs into a queued wave of findings, deduplicated",
        description=(
            "delfin/agent/swarm/findings.py: findings are grouped by signature "
            "ACROSS files, and a signature already named in an open pull "
            "request's body, in a queued or started wave spec, or in "
            "ops/queue/findings_seen.json is dropped. One package per group, at "
            "most 4 per wave; the rest wait. Without --queue it prints the spec "
            "and writes nothing. Nothing here starts or merges anything: the "
            "wave it describes lands through the same draft-PR and person's "
            "merge gate as every other wave.\n\n"
            "The debrief files travel by a person's copy -- the Pi makes no "
            "connection to the swarm host:\n\n"
            "  scp pi:~/.delfin/debriefs/*.json ./debriefs/\n"
            "  delfin-agent swarm wave from-findings ./debriefs/*.json\n\n"
            "A debrief carries counts, tool names, refusal codes, the gate that "
            "spoke and short excerpts of DELFIN's own refusals -- never what a "
            "person wrote, file contents, tool output, a query string, a token "
            "or a private host name. A debrief holding a credential-shaped "
            "string is refused, not cleaned."))
    w.add_argument("debriefs", nargs="+", metavar="DEBRIEF",
                   help="One or more debrief JSON files")
    w.add_argument("--queue", action="store_true",
                   help="Append the queue entry and record the signatures "
                        "(default: print the spec, write nothing)")
    w.add_argument("--name", default="",
                   help="The run's name (default: from-findings-<8 hex of the "
                        "signatures>)")
    w.add_argument("--repo", default=".",
                   help="The repository holding ops/queue (default: here)")
    w.add_argument("--base", default="origin/main",
                   help="The wave's base ref (default: origin/main)")


def run(args: argparse.Namespace) -> int:
    """The ``from-findings`` handler: read debriefs, answer the spec."""
    from .swarm import findings as _findings
    try:
        out = _findings.from_findings(
            list(args.debriefs), name=args.name, queue=args.queue,
            repo=args.repo, base=args.base)
    except _findings.DebriefError as exc:
        # A debrief this end will not use is answered, never a traceback:
        # the refusal names the file and what to change.
        print(json.dumps({"error": str(exc)}, indent=1))
        return 1
    if out.get("dry_run"):
        print(json.dumps(out["spec"], indent=1, default=str))
    else:
        out.pop("spec", None)
        print(json.dumps(out, indent=1, default=str))
    return 0