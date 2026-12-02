"""python -m delfin.xcfit --help"""

from __future__ import annotations

import argparse
from pathlib import Path

from .artifacts import write_report
from .runner import run
from .schema import Candidate, Settings, read_json, validate_dataset


def main(argv=None):
    parser = argparse.ArgumentParser(
        description="Experimental compact XC evaluation (CPU)"
    )
    parser.add_argument("--dataset", required=True, type=Path)
    parser.add_argument("--candidate", required=True, type=Path)
    parser.add_argument("--output", type=Path)
    parser.add_argument("--validate-only", action="store_true")
    parser.add_argument(
        "--split", choices=("train", "validation", "test"), default="validation"
    )
    parser.add_argument("--final-test", action="store_true")
    parser.add_argument("--mode", choices=("scf", "frozen"), default="scf")
    parser.add_argument("--basis", default="def2-svp")
    parser.add_argument("--grid-level", type=int, default=3)
    parser.add_argument("--conv-tol", type=float, default=1e-9)
    parser.add_argument("--max-cycle", type=int, default=100)
    parser.add_argument("--threads", type=int, default=1)
    parser.add_argument("--reference-xc", default="PBE")
    args = parser.parse_args(argv)
    try:
        dataset = validate_dataset(read_json(args.dataset))
        candidate = Candidate.parse(read_json(args.candidate))
        settings = Settings(
            basis=args.basis,
            grid_level=args.grid_level,
            conv_tol=args.conv_tol,
            max_cycle=args.max_cycle,
            threads=args.threads,
            mode=args.mode,
            reference_xc=args.reference_xc,
        )
        if args.validate_only:
            print(
                "Valid schema; no quantum calculation or physical validation performed."
            )
            return 0
        if args.output is None:
            parser.error("--output is required for calculations")
        if args.output.exists():
            raise FileExistsError(f"Output already exists: {args.output}")
        result = run(dataset, candidate, settings, args.split, args.final_test)
        write_report(args.output, result)
        print(f"{result['status']}: {args.output}")
        return 0 if result["status"] == "complete" else 1
    except (ValueError, OSError) as exc:
        parser.error(str(exc))


if __name__ == "__main__":
    raise SystemExit(main())
