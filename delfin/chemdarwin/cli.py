"""``delfin chemdarwin {run,space}`` — the package's CLI entry point.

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

The second verb, ``space``, builds the mutation space around one or more seed
MOLECULES instead of searching for a best one: every requested source applied
to every molecule a strategy hands it, written as ``space.json`` with the
rule and the parents behind each molecule (see
``delfin/chemdarwin/space.py``). It scores nothing and builds no oracle, so a
space costs RDKit time and no measurements. Note that its ``--seed`` is the
seed MOLECULE while ``run``'s is the RNG seed; ``space`` spells the latter
``--rng-seed``, and both help texts say so.
"""

from __future__ import annotations

import argparse
import json
import random
import shlex
from pathlib import Path

from .run import Run, RunConfig, run_record
from .space import (
    MAX_MOLECULES_DEFAULT,
    STRATEGIES,
    build_space,
    get_source,
    get_strategy,
    source_names,
    space_record,
)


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
    space = sub.add_parser(
        "space", help="build the mutation space around a seed molecule")
    # This verb's --seed is the MOLECULE, not the RNG seed: a space is
    # defined by what it grows from, and the run verb's --seed has no
    # meaning here. The RNG seed is --rng-seed, and the help says so where
    # a person reading one verb's help would otherwise carry the other's
    # meaning across.
    space.add_argument("--seed", action="append", required=True,
                       metavar="SMILES",
                       help="a seed MOLECULE as SMILES (repeatable); the "
                            "RNG seed of this verb is --rng-seed")
    space.add_argument("--source", action="append", required=True,
                       metavar="NAME",
                       help="a space source (repeatable). Available: "
                            + ", ".join(source_names()))
    space.add_argument("--strategy", default="exhaustive",
                       choices=sorted(STRATEGIES),
                       help="which molecules each round expands "
                            "(default exhaustive)")
    space.add_argument("--depth", type=int, default=1,
                       help="how many rounds to grow; 1 is the seeds' "
                            "immediate neighbourhood (default 1)")
    space.add_argument("--max-molecules", type=int,
                       default=MAX_MOLECULES_DEFAULT,
                       help=f"hard cap on molecules; reaching it stops the "
                            f"build and is recorded as the reason "
                            f"(default {MAX_MOLECULES_DEFAULT})")
    space.add_argument("--rng-seed", type=int, default=1,
                       help="the RNG seed handed to every source "
                            "(default 1)")
    space.add_argument("--out", required=True,
                       help="directory space.json is written to")
    return parser


def _space_cli(args, parser: argparse.ArgumentParser) -> int:
    """``delfin chemdarwin space``: build the space, write space.json.

    Nothing is scored here and no oracle is built: a space costs RDKit time,
    not evaluations, and keeping the two apart is what lets a person look at
    what is reachable before deciding what is worth measuring.
    """
    try:
        # Sorted and de-duplicated: a source named twice would be counted
        # twice in the record, and the record is what the comparison between
        # methods is read from.
        sources = [get_source(name) for name in sorted(set(args.source))]
        strategy = get_strategy(args.strategy)
        space = build_space(args.seed, sources, strategy, depth=args.depth,
                            max_molecules=args.max_molecules,
                            rng=random.Random(args.rng_seed))
    except (KeyError, ValueError) as exc:
        # An unknown source or strategy, an unreadable seed, or a source
        # that needs data it was not given: all argument mistakes, answered
        # by the command line (exit 2) rather than by a traceback.
        parser.error(exc.args[0] if exc.args else str(exc))
    out_dir = Path(args.out)
    out_dir.mkdir(parents=True, exist_ok=True)
    record = space_record(space, {
        "seeds": list(space.seeds),
        "sources": [s.name for s in sources],
        "strategy": strategy.name,
        "depth": args.depth,
        "max_molecules": args.max_molecules,
        "rng_seed": args.rng_seed,
    })
    path = out_dir / "space.json"
    # Sorted keys and no timestamp, like the run record: the same definition
    # twice is the same bytes.
    path.write_text(json.dumps(record, indent=2, sort_keys=True) + "\n",
                    encoding="utf-8")
    print(f"chemdarwin space written: {path} "
          f"({record['counts']['molecules']} molecules, "
          f"stopped: {record['stopped']})")
    return 0


def run_cli(argv: list[str]) -> int:
    """Entry point behind ``delfin chemdarwin ...``."""
    parser = build_parser()
    args = parser.parse_args(argv)
    if args.subcommand == "space":
        return _space_cli(args, parser)
    # Made before the run, not after: an oracle that runs a binary writes the
    # geometry and its output into this directory while it measures, so
    # creating it at the end meant the first measurement had nowhere to go.
    out_dir = Path(args.out)
    config = RunConfig(seed=args.seed, budget=args.budget,
                       oracle=args.oracle,
                       seeds=["CCO", "c1ccccc1", "CC(=O)O", "CCCO"],
                       # Where an oracle that runs a binary writes. The run
                       # directory is the one the user asked for, so a
                       # measurement never lands in the checkout the command
                       # was typed in.
                       work_root=out_dir,
                       # Only an oracle built with a destination (one that
                       # runs a binary) receives these: every launch is judged
                       # by the calculation policy and killed at the bound.
                       oracle_options={"gate": _policy_gate,
                                       "timeout_s": _wall_limit()})
    try:
        run = Run(config)
    except (KeyError, ValueError) as exc:
        # A name the registry does not hold (KeyError) or a value the config
        # refuses (ValueError: a negative budget) is an argument mistake, and
        # a person typing one gets the command line's answer, not a traceback.
        # ``parser.error`` prints the message and exits 2, which is what argu-
        # ment errors already do here, so a script sees one shape.
        parser.error(exc.args[0] if exc.args else str(exc))
    # Created only once the arguments were accepted: a refused command line
    # leaves no empty directory behind.
    out_dir.mkdir(parents=True, exist_ok=True)
    record = run.execute()
    path = run_record(record, out_dir)
    print(f"chemdarwin run written: {path}")
    if record.get("stopped") == "oracle_unavailable":
        # Not "the operators ran dry": this machine, or the policy, could not
        # measure. Exit 3, the code the `oracle` verb uses for the same case.
        reason = next((f["reason"] for f in record.get("failures") or []
                       if f.get("stage") == "oracle"), "no measurement")
        print(f"SKIPPED: {reason}", file=__import__("sys").stderr)
        return 3
    return 0


def _wall_limit() -> int:
    from delfin.agent.chemdarwin.oracle import XTB_WALL_LIMIT_S
    return XTB_WALL_LIMIT_S


def _policy_gate(geometry: Path, work_dir: Path) -> str:
    """Ask the calculation policy about the xTB run about to start.

    "" admits; anything else is the refusal. Fail closed: the run is admitted
    only when the policy recognised it as a calculation AND admitted it, and
    an error while asking is a refusal. Before this, ``delfin chemdarwin run
    --oracle xtb_gap --budget N`` started up to N real xTB runs that no
    policy check saw (``judge_command`` answers calculation=False for the
    ``delfin chemdarwin run`` line itself).
    """
    try:
        from delfin.agent import calc_policy
        segment = (f"timeout {_wall_limit()} xtb "
                   f"{shlex.quote(str(Path(geometry).resolve()))} --gfn 2 "
                   f"--chrg 0 --uhf 0 --namespace "
                   f"{shlex.quote(str(Path(work_dir).resolve()))}")
        verdict = calc_policy.judge_command(
            [segment], Path(work_dir).resolve(), lambda _seg: True)
    except Exception as exc:  # noqa: BLE001 -- an unanswered question refuses
        return f"the calculation policy could not be asked: {exc}"
    if verdict.calculation and verdict.admit:
        return ""
    return verdict.reason or "not admitted by the calculation policy"
