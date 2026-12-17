"""``delfin-agent chemdarwin bench``: the GA-vs-random comparison.

The handler lives here (extracted from ``cli.build_parser``, where it
was a nested def), following the same one-verb-per-module pattern as
``cli_swarm`` and ``cli_bench_arms``; cli.py keeps only the parser
registration. The seam it drives (``delfin.agent.chemdarwin.benchmark``)
is unchanged.
"""
from __future__ import annotations

import argparse
import sys


def run_bench(args: argparse.Namespace) -> int:
    """``chemdarwin bench``: one row per (strategy, seed) at equal budget."""
    from delfin.agent.chemdarwin import benchmark as _bench
    action = getattr(args, "chemdarwin_action", "") or ""
    if action != "bench":
        print("usage: delfin-agent chemdarwin bench [options]",
              file=sys.stderr)
        return 2
    # `--seed` is repeatable and defaults to None, so an absent flag means
    # the declared default list rather than an empty sweep that would
    # print a header and no rows.
    seeds = tuple(args.seed) if args.seed else (1, 2, 3, 4, 5, 6,
                                                7, 8, 9, 10, 11, 12)
    report = _bench.run_benchmark(
        budget=args.budget,
        seeds=seeds,
        problem=_bench.Onemax(length=args.length),
    )
    if args.json:
        import json as _json
        print(_json.dumps({
            "problem": report.problem,
            "budget": report.budget,
            "seeds": list(report.seeds),
            "records": [r.as_dict() for r in report.records],
        }, indent=2))
    else:
        print(_bench.format_report(report))
    return 0
