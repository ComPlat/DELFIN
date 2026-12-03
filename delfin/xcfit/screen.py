"""Bounded candidate screening; exploratory accuracy/time Pareto frontier.

Usage: python -m delfin.xcfit.screen --help
No test-split access or feedback into an LLM is provided by this module.
"""

from __future__ import annotations

import argparse
from pathlib import Path

from .artifacts import write_report
from .runner import run
from .schema import Candidate, Settings, digest, read_json, validate_dataset


def pareto_frontier(reports):
    """Return nondominated successful reports from one comparable protocol.

    Only self-consistent runs qualify. Wall time includes compilation/setup;
    this is a screening observation, not a statistically established speedup.
    """
    good = [r for r in reports if r["status"] == "complete"]
    if not good:
        return []
    comparison = None
    for report in good:
        if report["settings"]["mode"] != "scf":
            raise ValueError(
                "Only self-consistent runs may enter the accuracy/time frontier"
            )
        key = digest(
            {
                k: report[k]
                for k in (
                    "settings",
                    "dataset_sha256",
                    "split",
                    "environment",
                    "implementation_sha256",
                )
            }
        )
        if comparison is not None and key != comparison:
            raise ValueError(
                "Cannot compare different datasets, settings, splits or environments"
            )
        comparison = key

    def objectives(report):
        return report["metrics"]["mae_kcal_mol"], report["cost"]["wall_seconds"]

    return [
        r["protocol_sha256"]
        for r in good
        if not any(
            all(a <= b for a, b in zip(objectives(other), objectives(r), strict=True))
            and any(
                a < b for a, b in zip(objectives(other), objectives(r), strict=True)
            )
            for other in good
        )
    ]


def screen(
    dataset, candidates, settings, output_dir, split="validation", evaluator=None
):
    """Evaluate a finite list, persisting each report before the next candidate."""
    validate_dataset(dataset)
    if split not in ("train", "validation"):
        raise ValueError("Screening cannot access the test split")
    if not candidates or len(candidates) > 100:
        raise ValueError("Supply between 1 and 100 candidates")
    for candidate in candidates:
        Candidate.parse(candidate.record())
    if len({digest(c.record()) for c in candidates}) != len(candidates):
        raise ValueError("Duplicate candidates")
    directory = Path(output_dir)
    directory.mkdir(parents=True, exist_ok=False)
    reports = []
    for index, candidate in enumerate(candidates):
        report = run(dataset, candidate, settings, split, evaluator=evaluator)
        write_report(directory / f"candidate-{index:03d}.json", report)
        reports.append(report)
    summary = {
        "schema_version": 1,
        "status": "complete"
        if all(r["status"] == "complete" for r in reports)
        else "failed",
        "candidates": [
            {
                "file": f"candidate-{i:03d}.json",
                "name": r["candidate"]["name"],
                "status": r["status"],
                "metrics": r["metrics"],
                "cost": r["cost"],
            }
            for i, r in enumerate(reports)
        ],
        "pareto_protocols": pareto_frontier(reports) if settings.mode == "scf" else [],
        "note": "Exploratory timings include setup/JIT. Repeat on controlled hardware before claiming speedups. No new functional accuracy is established by the smoke dataset.",
    }
    write_report(directory / "summary.json", summary)
    return summary


def main(argv=None):
    parser = argparse.ArgumentParser(
        description="Bounded compact-XC candidate screening"
    )
    parser.add_argument("--dataset", required=True, type=Path)
    parser.add_argument("--candidates", nargs="+", required=True, type=Path)
    parser.add_argument("--output-dir", required=True, type=Path)
    parser.add_argument(
        "--split", choices=("train", "validation"), default="validation"
    )
    parser.add_argument("--mode", choices=("scf", "frozen"), default="scf")
    parser.add_argument("--basis", default="def2-svp")
    parser.add_argument("--threads", type=int, default=1)
    args = parser.parse_args(argv)
    try:
        summary = screen(
            read_json(args.dataset),
            [Candidate.parse(read_json(p)) for p in args.candidates],
            Settings(basis=args.basis, threads=args.threads, mode=args.mode),
            args.output_dir,
            args.split,
        )
    except (ValueError, OSError) as exc:
        parser.error(str(exc))
    print(f"{summary['status']}: {args.output_dir / 'summary.json'}")
    return 0 if summary["status"] == "complete" else 1


if __name__ == "__main__":
    raise SystemExit(main())
