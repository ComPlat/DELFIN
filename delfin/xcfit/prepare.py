"""Prepare one immutable trial request without starting any calculation."""

import argparse
from pathlib import Path

from .artifacts import write_report
from .schema import Candidate, Settings, read_json
from .trials import prepare_request


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--dataset", required=True, type=Path)
    parser.add_argument("--candidate", required=True, type=Path)
    parser.add_argument(
        "--settings",
        type=Path,
        help="Settings JSON; otherwise use documented Settings defaults",
    )
    parser.add_argument("--study", required=True)
    parser.add_argument("--proposal", required=True)
    parser.add_argument("--hypothesis", required=True)
    parser.add_argument("--parent", action="append", default=[])
    parser.add_argument(
        "--split", choices=("train", "validation"), default="validation"
    )
    parser.add_argument("--max-species", type=int, default=100)
    parser.add_argument("--wall-seconds", type=float, default=300)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args(argv)
    try:
        settings = Settings(**read_json(args.settings)) if args.settings else Settings()
        request = prepare_request(
            read_json(args.dataset),
            Candidate.parse(read_json(args.candidate)),
            settings,
            study_id=args.study,
            proposal_id=args.proposal,
            hypothesis=args.hypothesis,
            parents=args.parent,
            split=args.split,
            max_species=args.max_species,
            wall_seconds=args.wall_seconds,
        )
        write_report(args.output, request)
    except (ValueError, TypeError, OSError) as exc:
        parser.error(str(exc))
    print(f"Prepared {args.output}; no calculation or swarm was started.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
