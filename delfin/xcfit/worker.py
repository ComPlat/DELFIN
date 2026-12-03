"""One numerical trial in a bounded child process; called by xc_evaluate."""

from __future__ import annotations

import argparse
from pathlib import Path

from .artifacts import write_report
from .runner import run
from .schema import Candidate, Settings, read_json
from .trials import implementation_digest, validate_request


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("request", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args(argv)
    request = validate_request(read_json(args.request))
    if request["implementation_sha256"] != implementation_digest():
        parser.error(
            "Evaluator changed since request preparation; prepare a new experiment"
        )
    report = run(
        request["dataset"],
        Candidate.parse(request["candidate"]),
        Settings(**request["settings"]),
        request["split"],
    )
    write_report(args.output, report)
    return 0 if report["status"] == "complete" else 1


if __name__ == "__main__":
    raise SystemExit(main())
