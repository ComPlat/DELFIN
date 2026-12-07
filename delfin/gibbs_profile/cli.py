"""The ``delfin gibbs-profile`` subcommand: propose, draw, check.

Dispatched from ``delfin.cli`` like ``co2`` and ``cleanup``::

    delfin gibbs-profile propose ROOT [-o route.yaml] [--title T]
    delfin gibbs-profile draw ROUTE [-o DIR] [--format ...]
                        [--standard-state 1atm|1M] [--units ...] [--allow-missing]
    delfin gibbs-profile check ROUTE        # validate only; exit 1 on problems

Every warning is printed; exit 2 with the message on a ``GibbsProfileError``,
exit 1 from ``check`` on problems. Nothing here starts a calculation: a
profile is built from outputs that are already finished.
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path
from typing import List

from delfin.gibbs_profile.types import GibbsProfileError


def _build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        prog="delfin gibbs-profile",
        description="Gibbs free-energy profiles from finished calculations.",
    )
    sub = parser.add_subparsers(dest="action", required=True)

    p_propose = sub.add_parser(
        "propose",
        help="Read a folder of finished outputs, classify and propose a route.")
    p_propose.add_argument("root", help="folder of finished calculations")
    p_propose.add_argument("-o", "--out", default="route.yaml",
                           help="route file to write (default route.yaml)")
    p_propose.add_argument("--title", default="",
                           help="title of the profile/route")

    p_draw = sub.add_parser(
        "draw",
        help="Build the profile from a route and export it.")
    p_draw.add_argument("route", help="route.yaml to build the profile from")
    p_draw.add_argument("-o", "--out-dir", default="profile",
                        help="output directory (default profile/)")
    p_draw.add_argument("--format", default="png,svg,csv,json,si.csv",
                        help="comma-separated exports: png,svg,csv,json,"
                             "si.csv,si.docx")
    p_draw.add_argument("--standard-state", dest="standard_state",
                        choices=("1atm", "1M"), default=None,
                        help="standard state override (route value otherwise)")
    p_draw.add_argument("--units", choices=("kcal/mol", "kJ/mol"), default=None,
                        help="energy units override (route value otherwise)")
    p_draw.add_argument("--allow-missing", action="store_true",
                        help="a state whose energy cannot be read is named "
                             "and left out instead of refused")

    p_check = sub.add_parser(
        "check",
        help="Validate a route only; exit 1 on problems.")
    p_check.add_argument("route", help="route.yaml to check")
    return parser


def _load_route(path: Path):
    """Read ``route.yaml`` through the route reader the discovery package
    owns, imported lazily: the other packages build against the documented
    signatures in parallel (docs/GIBBS_PROFILE.md reuse table)."""
    from delfin.gibbs_profile.route_io import load_route
    return load_route(path)


def main(argv: List[str] | None = None) -> int:
    parser = _build_parser()
    args = parser.parse_args(list(argv) if argv is not None else sys.argv[1:])

    try:
        if args.action == "propose":
            return _propose(args)
        if args.action == "draw":
            return _draw(args)
        if args.action == "check":
            return _check(args)
    except GibbsProfileError as exc:
        # Exit 2 with the message: a refusal names the state and the file.
        print(f"error: {exc}", file=sys.stderr)
        return 2
    return 2


def _propose(args) -> int:
    from delfin.gibbs_profile.discover import discover_records
    from delfin.gibbs_profile.route_io import propose_route

    root = Path(args.root)
    records = discover_records(root)
    route = propose_route(records, root=root, title=args.title or root.name)
    warnings = list(getattr(route, "warnings", ()) or ())
    for warning in warnings:
        print(f"warning: {warning}")
    from delfin.gibbs_profile.route_io import dump_route
    out = dump_route(route, Path(args.out))
    print(f"route written: {out}")
    return 0


def _draw(args) -> int:
    from delfin.gibbs_profile.export import write_all

    route = _load_route(Path(args.route))
    if args.standard_state:
        route = _with(route, standard_state=args.standard_state)
    if args.units:
        route = _with(route, units=args.units)

    from delfin.gibbs_profile.discover import discover_records
    from delfin.gibbs_profile.energies import build_profile
    from delfin.gibbs_profile.analysis import analyse

    root = Path(route.root)
    records = discover_records(root)
    profile = build_profile(route, records, allow_missing=args.allow_missing)
    profile = analyse(profile)

    for warning in profile.warnings:
        print(f"warning: {warning}")
    for state in profile.missing:
        print(f"warning: missing state {state}")

    formats = [f.strip() for f in str(args.format).split(",") if f.strip()]
    out_dir = Path(args.out_dir)
    written = write_all(profile, out_dir, formats=formats)
    for path in written:
        print(f"wrote {path}")
    return 0


def _check(args) -> int:
    """Validate only: the route builds against its own records, or the
    refusal comes out. Exit 1 on problems, 0 when the route is sound."""
    from delfin.gibbs_profile.discover import discover_records
    from delfin.gibbs_profile.energies import build_profile

    problems: list[str] = []
    try:
        route = _load_route(Path(args.route))
        records = discover_records(Path(route.root))
        build_profile(route, records, allow_missing=False)
    except GibbsProfileError as exc:
        problems.append(str(exc))
    if problems:
        for problem in problems:
            print(f"problem: {problem}", file=sys.stderr)
        return 1
    print(f"route {args.route} is sound")
    return 0


def _with(route, **changes):
    """A copy of ``route`` with the CLI overrides applied (the route is
    frozen; ``dataclasses.replace`` is the contract's way to override)."""
    import dataclasses
    return dataclasses.replace(route, **changes)


if __name__ == "__main__":
    raise SystemExit(main())
