"""``delfin chemdarwin run`` / ``score`` — the package's CLI entry point.

Reached through ``delfin/cli.py``, which routes ``chemdarwin`` here after
``cli.main`` dispatches on the first argument. (Not ``delfin-agent``: that
console script carries the other two ``chemdarwin`` verbs, ``oracle`` and
``bench``, and one entry point per verb is the rule — see
``docs/design/chemdarwin.md``.) This module owns the argument surface for the
subcommands: ``run`` takes ``--oracle`` (a registered oracle name),
``--budget`` (the hard call budget), ``--seed`` (the run's RNG seed) and
``--out`` (the output directory; ``run.json`` is written there). ``score``
takes a reporting-archive directory and optional ``--lo``/``--hi``
normalisation claim, and prints ``delfin/chemdarwin/qdscore.py``'s scorecard
(AUC first); a refusal exits 4.

The record written here is the package's ``run.json`` — the same schema
``tests/test_chemdarwin_conformance.py`` checks.
"""

from __future__ import annotations

import argparse
import json
import shlex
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
    score = sub.add_parser(
        "score",
        help="grade a reporting archive: AUC (primary), QD-score, coverage")
    score.add_argument("archive",
                       help="directory holding archive.jsonl and "
                            "archive_manifest.json")
    score.add_argument("--lo", type=float, default=None,
                       help="claim the normalisation window starts here; "
                            "must equal the manifest's, or the grader "
                            "refuses")
    score.add_argument("--hi", type=float, default=None,
                       help="claim the normalisation window ends here; "
                            "must equal the manifest's, or the grader "
                            "refuses")
    score.add_argument("--out", default=None,
                       help="optional path the scorecard JSON is written to")
    return parser


def run_cli(argv: list[str]) -> int:
    """Entry point behind ``delfin chemdarwin ...``."""
    parser = build_parser()
    args = parser.parse_args(argv)
    if args.subcommand == "score":
        return _score_cli(parser, args)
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


def _score_cli(parser, args) -> int:
    """``delfin chemdarwin score <archive_dir>`` — print the scorecard.

    The primary number printed is the AUC (area under the QD-score-versus-
    budget curve); the terminal QD-score, coverage and best objective ride
    along. A malformed archive or a normalisation that differs from the
    recorded one is a REFUSAL: the reason goes to stderr and the exit code
    is 4 — never an empty scorecard, never a silently rescaled one.
    """
    from .qdscore import ArchiveFormatError, Normalisation, grade

    if (args.lo is None) != (args.hi is None):
        parser.error("--lo and --hi are given together or not at all: a "
                     "half-declared window is not a normalisation claim")
    claimed = (None if args.lo is None
               else Normalisation(lo=args.lo, hi=args.hi))
    try:
        card = grade(args.archive, normalisation=claimed)
    except ArchiveFormatError as exc:
        print(f"REFUSED: {exc}", file=__import__("sys").stderr)
        return 4
    text = json.dumps(card, indent=2, sort_keys=True)
    print(text)
    if args.out:
        out_path = Path(args.out)
        out_path.parent.mkdir(parents=True, exist_ok=True)
        out_path.write_text(text + "\n", encoding="utf-8")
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
