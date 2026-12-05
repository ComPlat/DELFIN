"""``delfin chemdarwin run`` — the package's CLI entry point.

Reached through ``delfin/cli.py``, which routes ``chemdarwin`` here after
``cli.main`` dispatches on the first argument. (Not ``delfin-agent``: that
console script carries the other two ``chemdarwin`` verbs, ``oracle`` and
``bench``, and one entry point per verb is the rule — see
``docs/design/chemdarwin.md``.) This module owns the argument surface for the
subcommand: ``--oracle`` (a registered oracle name), ``--budget`` (the hard
call budget), ``--seed`` (the run's RNG seed) and ``--out`` (the output
directory; ``run.json`` is written there).

The record written here is the package's ``run.json`` — the same schema
``tests/test_chemdarwin_conformance.py`` checks.
"""

from __future__ import annotations

import argparse
import json
from pathlib import Path

from .run import Run, RunConfig, run_record


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        prog="chemdarwin",
        description="Seeded, deterministic graph GA over registered "
                    "operators and oracles.",
    )
    sub = parser.add_subparsers(dest="subcommand", required=True)
    run = sub.add_parser("run", help="run one GA")
    run.add_argument("--oracle", required=True,
                     help="registered oracle name, e.g. qed")
    run.add_argument("--budget", type=int, required=True,
                     help="hard cap on real oracle evaluations")
    run.add_argument("--seed", type=int, required=True,
                     help="the run's RNG seed")
    run.add_argument("--out", required=True,
                     help="directory the run record is written to")
    return parser


def run_cli(argv: list[str]) -> int:
    """Entry point behind ``delfin chemdarwin ...``."""
    parser = build_parser()
    args = parser.parse_args(argv)
    # Made before the run, not after: an oracle that runs a binary writes the
    # geometry and its output into this directory while it measures, so
    # creating it at the end meant the first measurement had nowhere to go.
    out_dir = Path(args.out)
    out_dir.mkdir(parents=True, exist_ok=True)
    config = RunConfig(seed=args.seed, budget=args.budget,
                       oracle=args.oracle,
                       seeds=["CCO", "c1ccccc1", "CC(=O)O", "CCCO"],
                       # Where an oracle that runs a binary writes. The run
                       # directory is the one the user asked for, so a
                       # measurement never lands in the checkout the command
                       # was typed in.
                       work_root=out_dir)
    try:
        run = Run(config)
    except (KeyError, ValueError) as exc:
        # A name the registry does not hold (KeyError) or a value the config
        # refuses (ValueError: a negative budget) is an argument mistake, and
        # a person typing one gets the command line's answer, not a traceback.
        # ``parser.error`` prints the message and exits 2, which is what argu-
        # ment errors already do here, so a script sees one shape.
        parser.error(exc.args[0] if exc.args else str(exc))
    record = run.execute()
    path = run_record(record, out_dir)
    print(f"chemdarwin run written: {path}")
    return 0
