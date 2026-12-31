"""Developer CLI (``delfin-dev``): maintenance helpers for DELFIN itself.

Subcommand groups:

- ``fixtures`` -- the private fixture store for real ORCA output,
  delegated to :mod:`delfin.fixtures_store` (LICENSE_GUARD.md, rule
  family 3).
- ``precheck`` -- the project-wide pins a pull request would trip in CI,
  delegated to :mod:`delfin.dev_precheck`.
- ``map`` -- the read-only structural map of the agent core and the
  generated tables of ``docs/ARCHITECTURE_CORE.md``, delegated to
  :mod:`delfin.agent.dev_map`.
- ``imports`` -- the import-time module graph of ``delfin/``, its cycles
  and the cycle ratchet they are pinned against, delegated to
  :mod:`delfin.agent.import_map_cli`.
- ``dup`` -- the duplication census, printed or re-recorded, delegated to
  :mod:`delfin.agent.dup_census`. Deliberately NOT a RATCHET-MAINTENANCE
  shortcut: ``--write`` re-records the fixture, which is how a merge
  legitimately lowers the number, and the same act is what would erase a new
  duplicate from the record; ``--write`` therefore refuses to raise it (see
  ``tests/test_the_dup_command_is_the_door_beside_the_ratchet.py``).
- ``sprawl`` -- the worktrees and branches one checkout leaves behind, and
  a plan of what is safe to remove, delegated to :mod:`delfin.agent.sprawl`.
  Report only unless a person passes ``--apply`` with a plan.
- ``dead-symbols`` -- top-level definitions referenced nowhere outside
  their own file, tests and docs, classified own_use / test_only /
  docs_only / referenced, delegated to :mod:`delfin.dev_dead_symbols`.
"""
from __future__ import annotations

import argparse
import sys


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(
        prog="delfin-dev",
        description="Maintenance helpers for DELFIN developers.",
    )
    sub = parser.add_subparsers(dest="group", required=True)
    sub.add_parser(
        "fixtures",
        help="private fixture store (init/add/verify/where; see "
        "delfin-dev fixtures --help)",
    )
    sub.add_parser(
        "precheck",
        help="run the project-wide pins a PR would trip in CI "
        "(see delfin-dev precheck --help)",
    )
    sub.add_parser(
        "map", add_help=False,     # `delfin-dev map --help` is dev_map's own
        help="read-only structural map of the agent core, and the "
        "generated tables of docs/ARCHITECTURE_CORE.md "
        "(see delfin-dev map --help)",
    )
    sub.add_parser(
        "imports", add_help=False,  # `--help` is import_map_cli's own
        help="import-time module graph of delfin/, its cycles and the "
        "cycle ratchet they are pinned against "
        "(see delfin-dev imports --help)",
    )
    sub.add_parser(
        "dup", add_help=False,     # `delfin-dev dup --help` is dup_census's own
        help="duplication census: clone clusters, same-purpose families "
        "and provider forks (see delfin-dev dup --help)",
    )
    sub.add_parser(
        "sprawl", add_help=False,     # `delfin-dev sprawl --help` is sprawl's own
        help="read-only report of this repository's worktrees and branches, "
        "and a plan of what is safe to remove (see delfin-dev sprawl --help)",
    )
    sub.add_parser(
        "dead-symbols", add_help=False,  # `--help` is dev_dead_symbols's own
        help="top-level definitions with no reference outside their own "
        "file, tests and docs (see delfin-dev dead-symbols --help)",
    )
    args, rest = parser.parse_known_args(argv)
    if args.group == "fixtures":
        from delfin.fixtures_store import main as fixtures_main

        return fixtures_main(rest)
    if args.group == "precheck":
        from delfin.dev_precheck import precheck

        return precheck(rest)
    if args.group == "map":
        from delfin.agent.dev_map import main as map_main

        return map_main(rest)
    if args.group == "imports":
        from delfin.agent.import_map_cli import main as imports_main

        return imports_main(rest)
    if args.group == "dup":
        from delfin.agent.dup_census import main as dup_main

        return dup_main(rest)
    if args.group == "sprawl":
        from delfin.agent import sprawl

        return sprawl.main(rest)
    if args.group == "dead-symbols":
        from delfin.dev_dead_symbols import main as dead_symbols_main

        return dead_symbols_main(rest)
    parser.error(f"unknown group {args.group!r}")
    return 2


if __name__ == "__main__":
    sys.exit(main())
