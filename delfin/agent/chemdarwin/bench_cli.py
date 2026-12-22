"""The body of ``delfin-agent chemdarwin bench``, living outside the CLI parser.

Two modes behind one verb:

``--arms pair`` (the default, and the old behaviour byte-for-byte)
    The built-in GA-vs-random comparison on onemax, through
    :func:`delfin.agent.chemdarwin.benchmark.run_benchmark`.

``--arms four``
    The four comparison arms of :mod:`delfin.agent.chemdarwin.arms` --
    archive-driven, matched ablation, random neighbourhood, GB_GA port --
    interleaved on one chemical domain at equal budget, with the paired
    per-seed differences against the ablation in the report.  ``--length``
    (an onemax knob) is ignored in this mode.

WHY THIS FILE IS HERE
---------------------
This body was a nested function inside ``build_parser`` until the four-arms
package needed to grow it.  ``delfin/agent/cli.py`` and its ``build_parser``
are under line budgets (``tests/fixtures/module_size_budget.txt``), and the
budget exists to stop the parser from refilling -- so the growth goes here,
beside the seam it drives, and the parser keeps only the thin dispatch.
Nothing about the behaviour changed in the move: the pair-mode code is the
same code, and ``tests/test_chemdarwin_bench_callable_from_the_cli.py``
drives it through ``cli.main`` either way.
"""

from __future__ import annotations

import sys
from typing import Any

__all__ = ["bench_command"]


def bench_command(args: Any) -> int:
    """Run one bench mode and print it; returns the CLI exit code.

    Prior art: ``delfin/agent/cli.py:6725 build_parser`` is the argument
    parser builder; this function is the verb body the parsed
    ``chemdarwin_action`` dispatches to -- a handler, not a second
    parser.  Different layer, different job: not a duplicate, and it
    reuses ``build_parser``'s product rather than redefining it.
    """
    from . import benchmark as _bench
    action = getattr(args, "chemdarwin_action", "") or ""
    if action != "bench":
        print("usage: delfin-agent chemdarwin bench [options]",
              file=sys.stderr)
        return 2
    # `--seed` is repeatable and defaults to None, so an absent flag means
    # the declared default list rather than an empty sweep that would
    # print a header and no rows.
    seeds = tuple(args.seed) if args.seed else None
    if getattr(args, "arms", "pair") == "four":
        from . import arms as _arms
        report = _arms.run_arms(
            budget=args.budget,
            seeds=seeds if seeds else _arms.SeedList,
        )
        if args.json:
            import json as _json
            print(_json.dumps(report.as_dict(), indent=2))
        else:
            print(_arms.format_arms_report(report))
        return 0
    report = _bench.run_benchmark(
        budget=args.budget,
        seeds=seeds if seeds else (1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12),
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
