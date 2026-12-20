"""``delfin-dev imports``: the import-time graph, and the ratchet check.

The measurement is :mod:`delfin.agent.import_map`; this module is only the
argument parsing and the three ways of printing the same run.

Exit codes, because CI reads them and not the prose:

* ``0`` -- printed (and, with ``--check``, the ratchet is satisfied);
* ``1`` -- ``--check`` found a cycle the fixture does not allow, or a fixture
  entry that no longer exists, or a walk-back edge from the split;
* ``2`` -- the graph could not be measured at all (an unparsed file, an empty
  scan). A failed measurement is never a pass.
"""
from __future__ import annotations

import argparse
import json
import os
import sys

from delfin.agent import import_map


def _parser() -> argparse.ArgumentParser:
    ap = argparse.ArgumentParser(
        prog="delfin-dev imports",
        description=(
            "Import-time module graph of delfin/: which modules import which "
            "when the module is first imported, the deferred imports listed "
            "separately, the import-time cycles, and fan-in/fan-out per "
            "module. Read-only; it parses with ast and imports nothing it "
            "maps."),
        epilog=(
            "A *deferred* import (inside a function or a TYPE_CHECKING block) "
            "is how a cycle is broken, not evidence of one, so cycles are "
            "computed from import-time edges only and the deferred figure is "
            "reported beside them."))
    ap.add_argument("--repo", default=None, help="repository root (default: derived)")
    ap.add_argument("--json", default=None, metavar="PATH",
                    help="write the full report as JSON ('-' = stdout)")
    ap.add_argument("--top", type=int, default=0, metavar="N",
                    help="print only the N highest fan-in modules "
                         "(default: the whole table)")
    ap.add_argument("--importers", default=None, metavar="MODULE",
                    help="print the modules that import MODULE at import "
                         "time, and those that only import it inside a "
                         "function or a TYPE_CHECKING block")
    ap.add_argument("--check", action="store_true",
                    help="compare against the ratchet fixture and exit 1 on "
                         f"a new cycle or a stale entry ({import_map.FIXTURE_REL})")
    ap.add_argument("--write-fixture", action="store_true",
                    help="rewrite the ratchet fixture from this run "
                         "(only after a cycle was removed on purpose)")
    return ap


def _table(rows: list[dict], top: int) -> str:
    if top:
        rows = sorted(rows, key=lambda r: (-r["fan_in"], r["module"]))[:top]
    width = max([len(r["module"]) for r in rows] + [6])
    head = f"{'module':<{width}}  fan-in  fan-out  deferred  cycles"
    lines = [head, "-" * len(head)]
    for r in rows:
        lines.append(f"{r['module']:<{width}}  {r['fan_in']:>6}  {r['fan_out']:>7}  "
                     f"{r['deferred_out']:>8}  {r['cycles']:>6}")
    return "\n".join(lines)


def _report(graph: import_map.ImportGraph) -> dict:
    cycles = graph.cycles()
    deferred = graph.deferred_edges()
    return {
        "schema": "delfin-import-map/1",
        "package": graph.package,
        "modules": len(graph.module_to_file),
        "edges": {
            "import_time": sum(len(v) for v in graph.edges_import_time.values()),
            "deferred": sum(len(v) for v in deferred.values()),
            "all": sum(len(v) for v in graph.edges_all.values()),
            "raw_import_time": sum(
                len(v) for v in graph.raw_edges_import_time.values()),
        },
        "cycles_import_time": [list(c) for c in cycles],
        "cycles_all_edges": [list(c) for c in graph.cycles(graph.edges_all)],
        "cycles_touching_api_client": [
            list(c) for c in graph.cycles_involving(import_map.API_CLIENT)],
        "rows": graph.rows(),
    }


def main(argv=None) -> int:
    args = _parser().parse_args(argv)
    repo = os.path.abspath(args.repo or import_map.dev_map.repo_root())
    try:
        graph = import_map.ImportGraph(repo)
    except import_map.ImportGraphError as exc:
        print(f"delfin-dev imports: {exc}", file=sys.stderr)
        return 2

    report = _report(graph)

    if args.write_fixture:
        # The ratchet only shrinks: a write that would ADD a cycle is refused
        # (a --write-fixture after planting cycles used to make --check pass).
        try:
            allowed = import_map.read_fixture(repo)
        except OSError:
            allowed = set()
        grown = set(graph.cycles()) - allowed
        if grown:
            print(f"delfin-dev imports: refusing to add {len(grown)} cycle(s) "
                  f"to {import_map.FIXTURE_REL}: {sorted(grown)[:3]}",
                  file=sys.stderr)
            return 1
        target = os.path.join(repo, import_map.FIXTURE_REL)
        os.makedirs(os.path.dirname(target), exist_ok=True)
        with open(target, "w", encoding="utf-8") as fh:
            fh.write(_fixture_text(graph.cycles()))
        print(f"wrote {import_map.FIXTURE_REL} "
              f"({len(graph.cycles())} import-time cycles)")

    if args.json == "-":
        print(json.dumps(report, indent=2, sort_keys=True))
    elif args.json:
        with open(args.json, "w", encoding="utf-8") as fh:
            json.dump(report, fh, indent=2, sort_keys=True)

    if args.json != "-":
        print(_table(report["rows"], args.top))
        print()
        print(f"{report['modules']} modules, "
              f"{report['edges']['import_time']} import-time edges "
              f"({report['edges']['deferred']} deferred), "
              f"{len(report['cycles_import_time'])} import-time cycle(s), "
              f"{len(report['cycles_all_edges'])} if deferred edges are "
              f"counted too.")
        for c in report["cycles_import_time"]:
            print("  CYCLE " + " ".join(c))

    if args.importers:
        _print_importers(graph, args.importers)
        if not args.check:
            return 0

    if args.check:
        return _check(repo, graph)
    return 0


def _fixture_text(cycles) -> str:
    header = (
        "# Import-time cycles of delfin/, one cycle per line.\n"
        "#\n"
        "# This file is a ratchet: the set may only shrink. A cycle listed\n"
        "# here is allowed to exist; a cycle measured and NOT listed fails\n"
        "# tests/test_the_import_time_cycle_set_only_shrinks.py, so a split\n"
        "# step that imports back is caught on the commit that adds it. When\n"
        "# a cycle is removed on purpose, remove its line\n"
        "# (`delfin-dev imports --write-fixture` rewrites this file).\n"
        "#\n"
        "# A line naming one module is not a cycle and is refused: a module\n"
        "# importing itself breaks no import.\n"
    )
    body = "\n".join(import_map.format_cycles(cycles))
    return header + body + "\n"


def _print_importers(graph: import_map.ImportGraph, module: str) -> None:
    """Who imports ``module``, split by import time and deferred.

    The split is the whole point: a module that 55 files import only inside
    a function is not binding them at import time, and that difference is
    what decides whether a move can break an import.
    """
    at_import = graph.importers_of(module)
    deferred = sorted(m for m, ts in graph.deferred_edges().items()
                      if module in ts)
    print(f"{module}: {len(at_import)} import-time importer(s), "
          f"{len(deferred)} deferred, fan-out {graph.fan_out(module)}")
    for m in at_import:
        print(f"  import-time  {m}")
    for m in deferred:
        print(f"  deferred     {m}")


def _check(repo: str, graph: import_map.ImportGraph) -> int:
    try:
        allowed = import_map.read_fixture(repo)
    except FileNotFoundError:
        print(f"delfin-dev imports: {import_map.FIXTURE_REL} is missing; the "
              "ratchet cannot run, which is a failure, not a pass",
              file=sys.stderr)
        return 2
    except ValueError as exc:
        print(f"delfin-dev imports: {exc}", file=sys.stderr)
        return 2

    verdict = import_map.ratchet_report(graph, allowed)
    failed = False
    if verdict["new"]:
        failed = True
        print("NEW import-time cycle(s) the ratchet does not allow:")
        for c in verdict["new"]:
            print("  " + " ".join(c))
        print("  A split step must not import back: the new module imports "
              "nothing from the old one, the old one imports from the new. "
              "If the cycle is intended, it has to be argued for in review "
              "and added to the fixture.")
    if verdict["stale"]:
        failed = True
        print("STALE fixture entr(y/ies) that no longer exist:")
        for c in verdict["stale"]:
            print("  " + " ".join(c))
        print("  The ratchet may only shrink, and the file must say what the "
              "tree is: remove these lines.")
    if not failed:
        print(f"ratchet satisfied: {len(verdict['measured'])} import-time "
              f"cycle(s) measured, {len(allowed)} allowed, 0 new, 0 stale.")
    return 1 if failed else 0


if __name__ == "__main__":  # pragma: no cover
    sys.exit(main())
