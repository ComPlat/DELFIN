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
import shlex
from pathlib import Path

from .descriptors import DEFAULT_SEED, backbone_twist, conjugated_span
from .run import ARCHIVE_BINS_DEFAULT, Run, RunConfig, run_record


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
    run.add_argument("--operators", nargs="+", default=None, metavar="NAME",
                     help="operators this run may draw from (default: every "
                          "registered one that fits the parent budget). "
                          "Names an arity-3 operator such as "
                          "morphing:ruleset, which the default set skips.")
    run.add_argument("--rules", default=None,
                     help="reaction-SMARTS rule file (SMARTS  # name per "
                          "line) registered as operators for this run")
    run.add_argument("--mode", choices=("ga", "archive"), default="ga",
                     help="'ga' (the shipped tournament loop) or "
                          "'archive' (parents are drawn from the niche "
                          "map's cell elites; the record gains the map)")
    run.add_argument("--archive-axis", action="append", default=None,
                     metavar="NAME",
                     help="descriptor axis the map is gridded on "
                          "(repeatable; default heavy_atoms). Names: "
                          "heavy_atoms, mol_wt, logp, tpsa, "
                          "molar_refractivity, num_rings, frac_csp3")
    run.add_argument("--archive-bins", type=int, default=None,
                     help=f"bin count per archive axis (default "
                          f"{ARCHIVE_BINS_DEFAULT})")
    describe = sub.add_parser(
        "describe",
        help="conjugated span and backbone twist of SMILES strings",
    )
    describe.add_argument("--smiles", action="append", required=True,
                          help="a molecule to describe; repeatable")
    describe.add_argument("--seed", type=int, default=DEFAULT_SEED,
                          help="RDKit embedding seed for the twist")
    return parser


def run_cli(argv: list[str]) -> int:
    """Entry point behind ``delfin chemdarwin ...``."""
    parser = build_parser()
    args = parser.parse_args(argv)
    if args.subcommand == "describe":
        return _describe_cli(args)
    # Made before the run, not after: an oracle that runs a binary writes the
    # geometry and its output into this directory while it measures, so
    # creating it at the end meant the first measurement had nowhere to go.
    out_dir = Path(args.out)
    config = RunConfig(seed=args.seed, budget=args.budget,
                       oracle=args.oracle,
                       seeds=["CCO", "c1ccccc1", "CC(=O)O", "CCCO"],
                       mode=args.mode,
                       archive_axes=args.archive_axis,
                       archive_bins=args.archive_bins,
                       operators=args.operators,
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
    registered: list[str] = []
    try:
        try:
            # Registered inside the try so a rule file's refusals — a path
            # that does not exist, a malformed line, a duplicate operator
            # name — reach the command line's answer like every other
            # argument mistake.
            if args.rules:
                from .rules import register_rule_file
                registered = register_rule_file(args.rules)
            run = Run(config)
        except (KeyError, ValueError) as exc:
            # A name the registry does not hold (KeyError) or a value the
            # config refuses (ValueError: a negative budget) is an argument
            # mistake, and a person typing one gets the command line's
            # answer, not a traceback. ``parser.error`` prints the message
            # and exits 2, which is what argument errors already do here,
            # so a script sees one shape.
            parser.error(exc.args[0] if exc.args else str(exc))
        # Created only once the arguments were accepted: a refused command
        # line leaves no empty directory behind.
        out_dir.mkdir(parents=True, exist_ok=True)
        record = run.execute()
    finally:
        # Registered FOR THIS RUN, as the flag says. The registry is
        # process-global, so without this a second run in the same process
        # -- a test, a notebook, a dashboard session -- silently kept the
        # first run's rule operators even with no --rules at all. The
        # cleanup covers the refusals too: parser.error raises SystemExit
        # after the file was registered, and an unknown oracle left all 18
        # of its operators in the registry for whatever ran next.
        if registered:
            from .registry import unregister_operator
            for name in registered:
                unregister_operator(name)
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


def _describe_cli(args: argparse.Namespace) -> int:
    """``delfin chemdarwin describe``: the two descriptors as JSON.

    Each ``--smiles`` gets one record with both descriptors, their value and
    the reason when there is none. A molecule with no computable descriptor
    is reported with its reason and does not exit non-zero -- the descriptor
    refusing is the answer, and a caller reading the JSON tells a measured
    value from an unmeasured one by the ``reason`` field.
    """
    records = []
    for smiles in args.smiles:
        span = conjugated_span(smiles)
        twist = backbone_twist(smiles, seed=args.seed)
        records.append({"smiles": smiles,
                        "conjugated_span": span.as_dict(),
                        "backbone_twist": twist.as_dict()})
    print(json.dumps(records, indent=2, sort_keys=True))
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
