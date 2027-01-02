"""The ``delfin-agent metrics`` surface: record, show, compare, report.

Moved verbatim out of ``delfin/agent/cli.py`` (the ``swarm``/``cli_swarm``
pattern): ``cmd_metrics``, ``cmd_quality``, the two helpers they call and
the argparse block that binds ``record``/``show``/``compare``/``report``/
``diff``. cli.py calls :func:`configure_parser` where the block was and
re-imports every name, so the old import paths see the same objects.

Nothing here measures anything: the instrument is
:mod:`delfin.agent.commit_metrics` (one row per commit) and the report is
:mod:`delfin.agent.quality`. This module is the argv and the printed line.
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path


def cmd_metrics(args: argparse.Namespace) -> int:
    """Record, show or compare one commit's row of numbers, per agent.

    Input: the tree to measure (``--tree``, default the current directory),
    ``--history`` for where rows are kept, and ``--bench-history`` for the
    kept benchmark rounds (default: the ``bench history`` store). Output: one line of the kept
    history, or the JSON row on stdout with ``--json``; exit 0.

    Why this command exists: the three numbers it writes -- unreached
    capabilities, the surface each agent is offered, and quality with its
    spread -- were each computable and none of them was written down for a
    commit, so "did the agents get better" had no data. ``compare`` is the
    other half: it calls a difference better or worse ONLY when it is larger
    than the spread of the repeats says it could be by chance.
    """
    from . import commit_metrics as _cm

    tree = Path(getattr(args, "tree", "") or ".")
    action = getattr(args, "metrics_action", "") or ""
    history = getattr(args, "history", "") or ""

    if not action:
        # Bare `metrics`: answer the question that was asked. `metrics record`
        # is the only action that could be meant by default, but running it
        # here would spend a minute measuring a tree for someone who wanted
        # to see the options, so the options are what is printed.
        _print_metrics_usage()
        return 0

    if action == "record":
        row = _cm.build_row(tree, commit=getattr(args, "commit", "") or "")
        if getattr(args, "json", False):
            print(_cm.to_json(row))
        else:
            summary = _metrics_summary_line(row)
            print(summary)
        try:
            path = _cm.record_row(row, Path(history) if history else None)
        except OSError as exc:
            # A round that was measured and not kept is the defect, so this
            # is a failure rather than a warning: exiting 0 would let CI log
            # a successful record that left nothing behind.
            print(f"ERROR: measured but could not keep the row: {exc}",
                  file=sys.stderr)
            return 4
        print(f"kept in {path}", file=sys.stderr)
        return 0

    path = _cm.history_path(Path(history) if history else None)
    bench_root = getattr(args, "bench_history", "") or None

    if action == "show":
        rows = _cm.read_rows(path)
        if not rows:
            print(f"no rows in {path} -- run `delfin-agent metrics record` "
                  f"first", file=sys.stderr)
            return 1
        commit = getattr(args, "commit", "") or ""
        row = _cm.latest_for(rows, commit) if commit else rows[-1]
        if row is None:
            print(f"no kept row for commit {commit!r} in {path}",
                  file=sys.stderr)
            return 1
        row = dict(row, quality=_cm.quality_for(row.get("commit", ""),
                                                bench_root))
        print(_cm.to_json(row) if getattr(args, "json", False)
              else _metrics_summary_line(row))
        return 0

    if action == "compare":
        rows = _cm.read_rows(path)
        if not rows:
            print(f"no rows in {path} -- nothing to compare", file=sys.stderr)
            return 1
        old_commit = getattr(args, "old", "") or ""
        new_commit = getattr(args, "new", "") or ""
        old = _cm.latest_for(rows, old_commit) if old_commit else rows[0]
        new = _cm.latest_for(rows, new_commit) if new_commit else rows[-1]
        missing = [c for c, r in ((old_commit, old), (new_commit, new)) if r is None]
        if missing:
            print(f"no kept row for {', '.join(repr(m) for m in missing)}",
                  file=sys.stderr)
            return 1
        result = _cm.compare_rows(old, new, bench_history_root=bench_root)
        print(_cm.to_json(result) if getattr(args, "json", False)
              else _cm.format_comparison(result))
        return 0

    print(f"ERROR: unknown metrics action {action!r}", file=sys.stderr)
    return 2

def _print_metrics_usage() -> None:
    """What `metrics` can do, printed when it is asked with no action."""
    print(
        "delfin-agent metrics -- one row of numbers per commit, per agent\n"
        "\n"
        "  metrics record   [--tree DIR] [--history DIR] [--commit LABEL] [--json]\n"
        "      Measure a tree and append one row: how many capabilities the\n"
        "      product does not reach, and what the generalist and every agent\n"
        "      is offered. No model call, no key.\n"
        "\n"
        "  metrics show     [--commit PREFIX] [--history DIR] [--json]\n"
        "      Print a kept row (default: the newest), with quality from the\n"
        "      kept `bench nightly` rounds of that commit, per capability tag.\n"
        "\n"
        "  metrics compare  [--old PREFIX] [--new PREFIX] [--history DIR]\n"
        "                   [--json]\n"
        "      Two commits side by side: better / worse / within noise per\n"
        "      number; quality from the kept benchmark rounds of each commit,\n"
        "      within noise when the interval on the difference contains 0.\n"
        "      --bench-history DIR reads another round store (show/compare).\n"
        "\n"
        "  metrics report   [--root DIR] [--coverage FILE] [--bench-history DIR]\n"
        "      One tree, per NAME: which callables the product reaches, which\n"
        "      it does not, which nothing anywhere names, the measured\n"
        "      coverage (the nightly CI's coverage.xml, or a coverage.py JSON\n"
        "      report) and the last graded benchmark round per model.\n"
        "\n"
        "  metrics diff BASE HEAD [--root DIR] [--coverage FILE]\n"
        "      The same report at the merge base of BASE and HEAD and at\n"
        "      HEAD, with what improved, what regressed and which dead names\n"
        "      went away named. Both revisions are resolved to commits first.")

def _metrics_summary_line(row: dict) -> str:
    """One line: what the row is about, before the detail is asked for."""
    reach = row.get("reachability") or {}
    quality = row.get("quality") or {}
    agents = row.get("agents") or {}
    unreached = reach.get("unmounted")
    ceiling = reach.get("ceiling")
    repeats = quality.get("rounds") or 0
    return (
        f"commit {row.get('commit', '?')}: "
        f"{unreached} unreached capabilit"
        f"{'y' if unreached == 1 else 'ies'} (ceiling {ceiling}), "
        f"{len(agents)} agent surface{'s' if len(agents) != 1 else ''}, "
        f"quality {'not measured' if not repeats else f'from {repeats} kept rounds'}"
    )

def cmd_quality(args: argparse.Namespace) -> int:
    """One read-only report: reachable / dead / measured-better.

    ``metrics report`` scans one tree; ``metrics diff BASE HEAD`` extracts
    the merge base of the two revisions and HEAD with ``git archive`` (the
    working tree's uncommitted files must not leak into a BASE side) and
    names what improved and what regressed. The scan itself is
    :mod:`delfin.agent.quality`, which consumes the same
    ``commit_metrics`` instrument the caller ratchet measures with.

    Exit code: 0 only when the scan read a population AND every artifact
    the operator named could be read. A root that is not that population,
    a ``--coverage`` file that does not parse, and a revision that does not
    resolve are all NOT measured -- each says so on stdout/stderr and exits
    non-zero, because a zero for something that was never read reads as a
    clean bill of health.
    """
    from pathlib import Path as _P

    from . import quality as _q

    root = _P(getattr(args, "root", "") or getattr(args, "tree", "") or
              ".").resolve()
    cov = getattr(args, "coverage", "") or None
    bh = getattr(args, "bench_history", "") or None
    action = getattr(args, "quality_action", "report")
    if action == "report":
        snap = _q.snapshot(root, coverage_json=cov, bench_history_root=bh)
        print(_q.render_report(snap))
        # The stricter tier of the same ratchet: named somewhere, called
        # nowhere. Printed here; the gate on it is the ratchet test and the
        # pull-request check, so this command's exit code stays the scan's.
        print("\n## named, never called\n"
              + "\n".join(_q.uncalled_report(root)[1]))
        if not snap.measured:
            print(f"ERROR: {root} was not measured", file=sys.stderr)
            return 2
        if snap.coverage_given and snap.coverage is None:
            print(f"ERROR: {snap.coverage_note}", file=sys.stderr)
            return 2
        return 0
    # diff
    try:
        text, measured = _q.diff_revs_text(
            root, args.base, args.head,
            coverage_json=cov, bench_history_root=bh)
    except ValueError as exc:
        print(f"ERROR: {exc}", file=sys.stderr)
        return 2
    print(text)
    if not measured:
        print("ERROR: a side of this diff was not measured (see above)",
              file=sys.stderr)
        return 2
    return 0


def configure_parser(sub) -> None:
    """Register ``metrics`` and its sub-verbs on cli.py's sub-parsers.

    ``sub`` is cli.py's sub-parsers action; the block is unchanged from
    where it stood inside ``build_parser``.
    """
    # metrics — one row of numbers per commit: reachability, what each agent
    # is offered, and quality with its spread. `compare` is the half that
    # decides better / worse / within noise.
    met = sub.add_parser(
        "metrics",
        help="Record, show or compare a commit's numbers per agent: unreached "
             "capabilities, the tool surface and prompt size of the "
             "generalist and every specialist, and quality with its spread",
    )
    met_sub = met.add_subparsers(dest="metrics_action", required=False)
    met_rec = met_sub.add_parser(
        "record", help="Measure this tree and append one row to the history")
    met_rec.add_argument("--tree", default="",
                         help="Tree to measure (default: the current directory)")
    met_rec.add_argument("--history", default="",
                         help="History directory or .jsonl file (default: "
                              "~/.delfin/metrics_history)")
    met_rec.add_argument("--commit", default="",
                         help="Commit label for the row (default: read from "
                              "the tree, with -dirty when it has changes)")
    met_rec.add_argument("--json", action="store_true",
                         help="Print the row as JSON")
    met_rec.set_defaults(func=cmd_metrics)
    met_show = met_sub.add_parser("show", help="Print a kept row")
    met_show.add_argument("--commit", default="",
                          help="Commit prefix to look up (default: the newest)")
    met_show.add_argument("--history", default="", help="History to read")
    met_show.add_argument("--json", action="store_true",
                          help="Print the row as JSON")
    met_show.add_argument("--bench-history", default="",
                         help="Kept benchmark rounds to read quality from "
                              "(default: the `bench history` store)")
    met_show.set_defaults(func=cmd_metrics)
    met_cmp = met_sub.add_parser(
        "compare",
        help="Two commits side by side: better / worse / within noise, "
             "quality from the kept benchmark rounds")
    met_cmp.add_argument("--old", default="",
                         help="Older commit prefix (default: the oldest row)")
    met_cmp.add_argument("--new", default="",
                         help="Newer commit prefix (default: the newest row)")
    met_cmp.add_argument("--history", default="", help="History to read")
    met_cmp.add_argument("--json", action="store_true",
                         help="Print the comparison as JSON")
    met_cmp.add_argument("--bench-history", default="",
                         help="Kept benchmark rounds to read quality from "
                              "(default: the `bench history` store)")
    met_cmp.set_defaults(func=cmd_metrics)
    # The reachability/dead-name/coverage half LIVES beside record/show/
    # compare rather than in a second command: `metrics` and the quality
    # report ask the same instrument about the same commit, and two verbs
    # for one question is how two answers drift apart. `report` names the
    # rows for one tree, `diff` compares two revisions.
    q_rep = met_sub.add_parser(
        "report",
        help="Per-name reachability, dead-code candidates, measured coverage "
             "and the last benchmark per model for one tree (read only)",
    )
    q_rep.add_argument("--root", default="",
                       help="Tree to scan (default: the current directory)")
    q_rep.add_argument("--tree", default="",
                       help="Same as --root (metrics' own spelling)")
    q_rep.add_argument("--coverage", default="",
                       help="Measured coverage: the nightly CI's "
                            "coverage.xml (Cobertura) or a coverage.py "
                            "JSON report; without it the coverage section "
                            "says 'not measured'")
    q_rep.add_argument("--bench-history", default="",
                       help="Benchmark history root (default: the setting)")
    q_rep.set_defaults(func=cmd_quality, quality_action="report")
    q_diff = met_sub.add_parser(
        "diff", help="Same report for two revisions, with better/worse named")
    q_diff.add_argument("base", help="Base revision (commit, tag, HEAD~3)")
    q_diff.add_argument("head", help="Head revision")
    q_diff.add_argument("--root", default="",
                        help="Repository to read (default: current directory)")
    q_diff.add_argument("--tree", default="",
                        help="Same as --root (metrics' own spelling)")
    q_diff.add_argument("--coverage", default="",
                        help="Measured coverage for the touched files: the "
                             "nightly CI's coverage.xml or a coverage.py "
                             "JSON report")
    q_diff.add_argument("--bench-history", default="",
                        help="Benchmark history root (default: the setting)")
    q_diff.set_defaults(func=cmd_quality, quality_action="diff")
    # A bare `metrics` must print what it can do. Without this the subparser
    # leaves no `func` and main() raises `AttributeError: 'Namespace' object
    # has no attribute 'func'` -- measured 2026-11-25. Defaulting the action
    # to `record` instead would make the bare command spend 60 s measuring a
    # tree for someone who asked what the options were.
    met.set_defaults(func=cmd_metrics, metrics_action="")
