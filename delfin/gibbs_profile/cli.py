"""The ``delfin gibbs-profile`` subcommand: propose, export, check.

Dispatched from ``delfin.cli`` like ``co2`` and ``cleanup``::

    delfin gibbs-profile propose ROOT [-o route.yaml] [--title T]
    delfin gibbs-profile export ROUTE [-o DIR] [--format json,csv,xlsx,latex]
                         [--units kcal/mol|kJ/mol] [--allow-missing]
    delfin gibbs-profile check ROUTE

Exit codes: 0 done, 1 ``check`` found problems, 2 refused (a
:class:`~.types.GibbsProfileError`: the message names the state or the file).
Every warning is printed. Nothing here starts a calculation or computes a
number: a profile is built from outputs that are already finished, by
``energies.build_profile``, and written by ``export.write_all``.

The three actions are plain functions (:func:`propose`, :func:`export`,
:func:`check`) returning dicts, so other callers can use the same code
the command line does.
"""

from __future__ import annotations

import argparse
import dataclasses
import sys
from pathlib import Path
from typing import Any, Dict, List, Optional, Sequence

from .types import GibbsProfileError

__all__ = ["propose", "load_profile", "export", "check", "main"]

#: What ``--format`` accepts when it is not given: every format export writes.
DEFAULT_FORMATS = ("json", "csv", "xlsx", "latex")


def _split_formats(text: Any) -> List[str]:
    """``"csv, json"`` or ``["csv", "json"]`` -> ``["csv", "json"]``."""
    if text is None or text == "":
        return list(DEFAULT_FORMATS)
    items = text.split(",") if isinstance(text, str) else list(text)
    return [str(item).strip() for item in items if str(item).strip()]


# --------------------------------------------------------------------------
# the three actions, plain functions returning dicts


def propose(root: Any, out: Any, *, title: str = "") -> Dict[str, Any]:
    """Read *root*, propose a route, write it to *out*.

    The route's ``root`` is set to the folder that was read, so the written
    file points at its outputs from wherever it is stored (``dump_route``
    writes it relative to the file's own folder).
    """
    from .discover import discover
    from .route import dump_route, propose_route

    folder = Path(root).resolve()
    records = discover(folder)
    route = propose_route(records, title=title or folder.name)
    route = dataclasses.replace(route, root=str(folder))
    out_path = Path(out)
    dump_route(route, out_path)
    warnings = [f"{r.key}: {w}" for r in records for w in r.warnings]
    return {"route": str(out_path), "root": str(folder),
            "states": [s.name for s in route.states],
            "records": len(records), "warnings": warnings}


def load_profile(route_path: Any, *, units: Optional[str] = None,
                 allow_missing: bool = False):
    """The analysed profile of the route in *route_path*: what ``export``
    writes, and what the dashboard tab draws."""
    from .analysis import analyse
    from .discover import discover
    from .energies import build_profile
    from .route import load_route

    route = load_route(route_path)
    if units:
        route = dataclasses.replace(route, units=units)
    records = discover(route.root, temperature_k=route.temperature_k)
    return analyse(build_profile(route, records, allow_missing=allow_missing))


def export(route_path: Any, out_dir: Any, *,
           formats: Sequence[str] = DEFAULT_FORMATS,
           units: Optional[str] = None,
           allow_missing: bool = False) -> Dict[str, Any]:
    """Build the profile of *route_path* and write it into *out_dir*.

    Returns the written paths, the warnings, the states with no number and
    the state table exactly as ``export.table`` gives it (its ``columns``
    carry the unit, and the quantity -- ``dG`` or ``dE`` -- the route prices).
    """
    from . import export as gp_export

    profile = load_profile(route_path, units=units, allow_missing=allow_missing)
    written = gp_export.write_all(profile, out_dir, formats=list(formats))
    return {"written": {name: str(path) for name, path in written.items()},
            "summary": profile.summary(),
            "table": gp_export.table(profile),
            "units": profile.route.units,
            "missing": list(profile.missing),
            "warnings": list(profile.warnings)}


def check(route_path: Any) -> Dict[str, Any]:
    """What is wrong with the route in *route_path*; ``problems == []`` if
    nothing is. A route file that cannot be read at all is refused with
    :class:`GibbsProfileError` (exit 2), not listed as a problem."""
    from .discover import discover
    from .route import load_route, unused_outputs, validate_route

    route = load_route(route_path)
    records = discover(route.root, temperature_k=route.temperature_k)
    unused = unused_outputs(route, records)
    return {"route": str(route_path),
            "states": [s.name for s in route.states],
            "problems": list(validate_route(route, records)),
            "unused": unused,
            "warnings": ([f"{len(unused)} output(s) in the folder are not "
                          f"used by any state: {', '.join(unused)}"]
                         if unused else [])}


# --------------------------------------------------------------------------
# the command line


def _build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        prog="delfin gibbs-profile",
        description="Gibbs free-energy profiles from finished calculations.")
    sub = parser.add_subparsers(dest="action", required=True)

    p = sub.add_parser("propose", help="read a folder of finished outputs "
                                       "and write a proposed route.yaml")
    p.add_argument("root", help="folder of finished calculations")
    p.add_argument("-o", "--out", default="route.yaml",
                   help="route file to write (default: route.yaml)")
    p.add_argument("--title", default="", help="title of the route")

    p = sub.add_parser("export", help="build the profile of a route and "
                                      "write it as tables")
    p.add_argument("route", help="route.yaml")
    p.add_argument("-o", "--out-dir", default="gibbs_profile",
                   help="folder to write into (default: gibbs_profile/)")
    p.add_argument("--format", default=",".join(DEFAULT_FORMATS),
                   help="comma-separated: json,csv,xlsx,latex,png,svg "
                        "(default: json,csv,xlsx,latex)")
    p.add_argument("--units", choices=("kcal/mol", "kJ/mol"), default=None,
                   help="energy unit (default: the route's)")
    p.add_argument("--allow-missing", action="store_true",
                   help="leave out and name a state whose energy cannot be "
                        "read, instead of refusing the profile")

    p = sub.add_parser("check", help="validate a route; exit 1 on problems")
    p.add_argument("route", help="route.yaml")
    return parser


def _print_warnings(warnings: Sequence[str]) -> None:
    for warning in warnings:
        print(f"warning: {warning}")


def main(argv: Optional[Sequence[str]] = None) -> int:
    args = _build_parser().parse_args(
        list(argv) if argv is not None else sys.argv[1:])
    try:
        if args.action == "propose":
            result = propose(args.root, args.out, title=args.title)
            _print_warnings(result["warnings"])
            print(f"{len(result['states'])} states from "
                  f"{result['records']} outputs")
            print(f"route written: {result['route']} (check it before "
                  f"exporting)")
            return 0
        if args.action == "export":
            result = export(args.route, args.out_dir,
                            formats=_split_formats(args.format),
                            units=args.units,
                            allow_missing=args.allow_missing)
            _print_warnings(result["warnings"])
            for state in result["missing"]:
                print(f"warning: no energy for state {state}; left out")
            print(result["summary"])
            for path in result["written"].values():
                print(f"wrote {path}")
            return 0
        result = check(args.route)
        _print_warnings(result["warnings"])
        for problem in result["problems"]:
            print(f"problem: {problem}", file=sys.stderr)
        if result["problems"]:
            return 1
        if result["unused"]:
            print(f"route {result['route']} has no problems but leaves "
                  f"{len(result['unused'])} output(s) unused -- check that "
                  f"no step is missing ({len(result['states'])} states)")
            return 0
        print(f"route {result['route']} is sound "
              f"({len(result['states'])} states)")
        return 0
    except GibbsProfileError as exc:
        print(f"error: {exc}", file=sys.stderr)
        return 2


if __name__ == "__main__":
    raise SystemExit(main())
