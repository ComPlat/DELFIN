"""One numerical trial in a bounded child process; called by xc_evaluate."""

from __future__ import annotations

import argparse
import os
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
    allocated = os.environ.get("DELFIN_XCFIT_CPU_IDS")
    if allocated and hasattr(os, "sched_setaffinity"):
        cpu_ids = {int(i) for i in allocated.split(",")}
        if not cpu_ids <= os.sched_getaffinity(0):
            parser.error("CPU affinity is outside allocation")
        os.sched_setaffinity(0, cpu_ids)
    settings = Settings(**request["settings"])
    if settings.workers == 1 and settings.backend == "cpu":
        from .parallel import initialize_worker

        initialize_worker(settings.threads, 1)
    partials = args.output.parent / "species"
    partials.mkdir()

    def persist(key, result):
        from .schema import digest

        write_report(partials / f"{digest(key)}.json", {"species_id": key, **result})

    report = run(
        request["dataset"],
        Candidate.parse(request["candidate"]),
        settings,
        request["split"],
        progress=persist,
    )
    write_report(args.output, report)
    return 0 if report["status"] == "complete" else 1


if __name__ == "__main__":
    raise SystemExit(main())
