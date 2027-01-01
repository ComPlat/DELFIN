"""``delfin chemdarwin {run,space,describe,score}`` — the package's CLI entry point.

Reached through ``delfin/cli.py``, which routes ``chemdarwin`` here after
``cli.main`` dispatches on the first argument. (Not ``delfin-agent``: that
console script carries the other two ``chemdarwin`` verbs, ``oracle`` and
``bench``, and one entry point per verb is the rule — see
``docs/design/chemdarwin.md``.) This module owns the argument surface for the
subcommands: ``run`` takes ``--oracle`` (a registered oracle name),
``--budget`` (the hard call budget), ``--seed`` (the run's RNG seed),
``--out`` (the output directory; ``run.json`` is written there) and
``--manifest`` (the campaign manifest of ``campaign.py``: validated without
defaults, frozen as ``campaign_freeze.json`` BEFORE the first measurement,
its hash recorded in ``run.json``; an incomplete manifest or one edited
after the record was written refuses the run with exit code 4 and names
the fields). ``score`` takes a reporting-archive directory and optional
``--lo``/``--hi`` normalisation claim, and prints
``delfin/chemdarwin/qdscore.py``'s scorecard (AUC first); a refusal exits 4.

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
import sys
from pathlib import Path

from .campaign import (
    FREEZE_NAME,
    ManifestError,
    check_existing_record,
    declared_run,
    freeze_manifest,
    manifest_from_file,
    manifest_hash,
    run_mismatches,
    validate_manifest,
)
from .descriptors import DEFAULT_SEED, backbone_twist, conjugated_span
from .rules import load_pattern_file
from .run import ARCHIVE_BINS_DEFAULT, Run, RunConfig, run_record
from .space import (
    MAX_MOLECULES_DEFAULT,
    MODEL_PREFIX,
    MODEL_WEIGHTS_KEY,
    RANDOM_SAMPLE_NAME,
    STRATEGIES,
    Gate,
    RuleSetSource,
    build_space,
    get_source,
    get_strategy,
    ruleset_path,
    source_names,
    space_record,
)

#: The molecules the run route starts from when no manifest declares its
#: own. With --manifest, comparison.initial_candidates replaces these: the
#: declaration drives the run rather than standing beside it.
DEFAULT_RUN_SEEDS: tuple[str, ...] = ("CCO", "c1ccccc1", "CC(=O)O", "CCCO")

#: The molecules the run route starts from when no manifest declares its
#: own. With --manifest, comparison.initial_candidates replaces these: the
#: declaration drives the run rather than standing beside it.
DEFAULT_RUN_SEEDS: tuple[str, ...] = ("CCO", "c1ccccc1", "CC(=O)O", "CCCO")


def _seed_value(text: str) -> int:
    """A seed for the RNG or for RDKit embedding: a non-negative integer.

    RDKit reads a NEGATIVE embedding seed as "embed at random", so --seed -1
    was accepted and then answered differently every time: measured on one
    push-pull biaryl, the same command returned 53.414383 and 53.415906
    degrees with different evidence, against the same-input-same-seed
    guarantee these verbs make.
    """
    value = int(text)
    if value < 0:
        raise argparse.ArgumentTypeError(
            f"a seed must not be negative (got {value}): a negative seed "
            f"makes RDKit embed at random and the answer stops being "
            f"reproducible")
    return value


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
    run.add_argument("--gap-floor", type=float, default=None,
                     metavar="EV",
                     help="refuse a candidate whose frontier gap is under "
                          "this many eV before the property is measured: "
                          "the response chain diverges as the gap closes, "
                          "so the largest number can be the molecule where "
                          "the method stopped applying (measured on DANS: "
                          "an artefact at 0.151 eV, the seed at 0.983 eV). "
                          "Refused candidates are recorded as unmeasured, "
                          "never as bad. No default: the floor is a "
                          "judgement the run has to state")
    run.add_argument("--conformers", type=int, default=1, metavar="N",
                     help="measure N conformers per molecule and combine "
                          "them (default 1: one embedded conformer, the "
                          "measurement every number in the docs was made "
                          "with). Conformers closer than --conformer-rms "
                          "are the same geometry and are not measured "
                          "twice, so a rigid molecule costs one run however "
                          "many are asked for (measured: DANS keeps 1 of 12 "
                          "at any threshold, a dibutylamino donor keeps 10)")
    run.add_argument("--conformer-combine", default="max",
                     choices=("max", "mean", "median", "min"),
                     help="how the ensemble becomes one number: max (the "
                          "best accessible conformer, what a selector that "
                          "keeps the highest is really selecting on), mean, "
                          "median, or min. Not a thermal average: that "
                          "needs each conformer's energy from the method "
                          "that measures the property, which the seam does "
                          "not return")
    run.add_argument("--conformer-rms", type=float, default=0.5,
                     metavar="ANGSTROM",
                     help="heavy-atom RMSD under which two conformers count "
                          "as the same geometry (default 0.5). It decides "
                          "how many conformers exist: measured on a "
                          "thiobarbituric acceptor, 2 at 0.5 and 5 at 0.1")
    run.add_argument("--seed", type=_seed_value, required=True,
                     help="the run's RNG seed")
    run.add_argument("--out", required=True,
                     help="directory the run record is written to")
    run.add_argument("--manifest", default=None,
                     help="campaign manifest JSON file: validated field "
                          "by field, frozen as campaign_freeze.json before "
                          "the first measurement, and its hash recorded in "
                          "run.json; a manifest that does not match the "
                          "hash already recorded in --out refuses the run")
    run.add_argument("--operators", nargs="+", default=None, metavar="NAME",
                     help="operators this run may draw from (default: every "
                          "registered one that fits the parent budget). "
                          "Names an arity-3 operator such as "
                          "morphing:ruleset, which the default set skips. "
                          "A SPACE SOURCE may be named here too -- "
                          "ruleset:<path>, fragment:<path>, mmp:<path>, "
                          "selfies:mutate, "
                          "crem:mutate|grow|link, model:command, "
                          "operator:<name> -- and then breeds inside the "
                          "scoring loop under this run's budget, cache, "
                          "niche map and evidence record. The data such a "
                          "source needs goes in --source-data, and a "
                          "source given none is refused by name before "
                          "anything is measured.")
    # The same flag, the same spelling and the same refusals as the space
    # verb's: one definition of a library or a database serves both verbs,
    # and a person who built a space can breed with it by changing the verb.
    run.add_argument("--source-data", action="append", default=[],
                     metavar="NAME=PATH", dest="source_data",
                     help="data one named space source needs, as NAME=VALUE "
                          "(repeatable), e.g. --source-data "
                          "crem:mutate=fragments.db; a path for the sources "
                          "that read a file, the attachment context as a "
                          "SMARTS for crossover:graph")
    run.add_argument("--forbidden-file", default=None, metavar="PATH",
                     help="pattern file applied to every product of every "
                          "named space source: a newly formed match blocks "
                          "the candidate before it costs an oracle call")
    run.add_argument("--protected-file", default=None, metavar="PATH",
                     help="pattern file applied to every product of every "
                          "named space source: a match of the parent's "
                          "that must survive")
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
                          "molar_refractivity, num_rings, frac_csp3, "
                          "conjugated_span, backbone_twist. The last two "
                          "read the conjugated core rather than the whole "
                          "molecule, and refuse a candidate with no "
                          "donor-acceptor backbone (counted as "
                          "undescribable); backbone_twist embeds 64 "
                          "conformers per molecule, measured at 1.4-1.7 s "
                          "for a chromophore")
    run.add_argument("--archive-bins", type=int, default=None,
                     help=f"bin count per archive axis (default "
                          f"{ARCHIVE_BINS_DEFAULT})")
    run.add_argument("--selector", default="tournament",
                     choices=("tournament", "novelty", "quality+novelty",
                              "maxmin"),
                     help="which scored candidates become the next "
                          "parents: 'tournament' (the best of k drawn at "
                          "random, the default), 'novelty' (the most "
                          "novel, the property left out), "
                          "'quality+novelty' (a weighted sum) or "
                          "'maxmin' (the best, then the picks furthest "
                          "from those already made)")
    run.add_argument("--novelty-weight", type=float, default=None,
                     metavar="W",
                     help="how much novelty counts against the property in "
                          "the 'quality+novelty' selector, 0..1 "
                          "(default 0.3); ignored by the others")
    run.add_argument("--novelty-neighbours", type=int, default=None,
                     metavar="K",
                     help="how many nearest neighbours the novelty metric "
                          "averages over (default 5); ignored by the "
                          "tournament and maxmin selectors")
    describe = sub.add_parser(
        "describe",
        help="conjugated span and backbone twist of SMILES strings",
    )
    describe.add_argument("--smiles", action="append", required=True,
                          help="a molecule to describe; repeatable")
    describe.add_argument("--seed", type=_seed_value, default=DEFAULT_SEED,
                          help="RDKit embedding seed for the twist")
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
    # Sources that work FROM DATA the caller owns (a CReM fragment
    # database, a reaction collection) get it here, never through an
    # implicit download: DELFIN neither ships nor fetches those files.
    # NAME is the source name, PATH a file; its sha256 goes into the
    # record's definition, so the space names the exact data it grew from.
    space.add_argument("--source-data", action="append", default=[],
                       metavar="NAME=PATH", dest="source_data",
                       help="data one source needs, as NAME=VALUE "
                            "(repeatable), e.g. --source-data "
                            "crem:mutate=fragments.db; a path for the "
                            "sources that read a file, the attachment "
                            "context as a SMARTS for crossover:graph")
    # The rule-set source's chemist's constraints, read by the SAME loader
    # as the rule file itself (load_pattern_file: refused with the line
    # number, never silently dropped). The dashboard's tab starts with the
    # shipped forbidden patterns in its box; reproducing the tab's run
    # through the command line needs the same constraints, so they are
    # files, not free text on the command line -- text typed here could
    # never be identified in the record afterwards.
    space.add_argument("--forbidden-file", default=None, metavar="PATH",
                       help="pattern file applied to EVERY source: a newly "
                            "formed match blocks a candidate")
    space.add_argument("--protected-file", default=None, metavar="PATH",
                       help="pattern file applied to EVERY source: a match "
                            "of the parent's that must survive")
    space.add_argument("--strategy", default=None,
                        choices=sorted(STRATEGIES),
                        help="which molecules each round expands "
                             "(default exhaustive)")
    space.add_argument("--sample", type=int, default=None, metavar="N",
                       help="draw at most N molecules of each round's shell "
                            "from the RNG seed instead of expanding the "
                            "whole shell; selects the random strategy and "
                            "marks the space 'sampled'")
    space.add_argument("--depth", type=int, default=1,
                       help="how many rounds to grow; 1 is the seeds' "
                            "immediate neighbourhood (default 1)")
    space.add_argument("--max-molecules", type=int,
                       default=MAX_MOLECULES_DEFAULT,
                       help=f"hard cap on molecules; reaching it stops the "
                            f"build and is recorded as the reason "
                            f"(default {MAX_MOLECULES_DEFAULT})")
    space.add_argument("--rng-seed", type=_seed_value, default=1,
                       help="the RNG seed handed to every source "
                            "(default 1)")
    space.add_argument("--out", required=True,
                       help="directory space.json is written to")
    return parser


def _source_data_map(pairs: list[str], wanted: list[str],
                     ) -> dict[str, str]:
    """``--source-data NAME=PATH`` repeated, as ``{NAME: PATH}``.

    Refused, by name: a pair without ``=``, a NAME no requested source
    has (a typo would silently withhold the data from the source that
    needed it), and the same NAME twice. The paths themselves are checked
    by ``get_source`` -- it is what answers exit 2 with the name.
    """
    data: dict[str, str] = {}
    for pair in pairs:
        name, sep, path = pair.partition("=")
        if not sep or not name or not path:
            raise ValueError(f"--source-data needs NAME=PATH, got {pair!r}")
        if name in data:
            raise ValueError(f"--source-data names {name!r} more than once")
        if name not in wanted:
            raise ValueError(
                f"--source-data names {name!r}, which no --source of this "
                f"run asks for; the sources given are {sorted(set(wanted))}")
        data[name] = path
    return data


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
        wanted = sorted(set(args.source))
        # The model family needs TWO paths: the program and, optionally,
        # the weights it should load. The weights key is not a source name,
        # so it is admitted explicitly and only when a model source was
        # named -- a --source-data model:weights= without a model source
        # would otherwise be read and dropped.
        # The weights key is admitted as DATA and never constructed as a
        # source: adding it to the names the loop below builds from refused
        # every model run with "no ChemDarwin space source 'model:weights'".
        admitted = wanted
        if any(name.startswith(MODEL_PREFIX) for name in wanted):
            admitted = sorted(set(wanted) | {MODEL_WEIGHTS_KEY})
        data = _source_data_map(args.source_data, admitted)
        sources = []
        for name in wanted:
            if ruleset_path(name):
                # The pattern files belong to the rule-set sources; an
                # operator source has no constraint boxes to fill, and
                # naming them alongside one would silently do nothing.
                sources.append(RuleSetSource(
                    ruleset_path(name),
                    forbidden_file=args.forbidden_file,
                    protected_file=args.protected_file))
            else:
                sources.append(get_source(name, data))
        # The constraints apply to EVERY source's products, not only to the
        # rule set's: a string edit, a fragment graft and a database
        # mutation can each break the chromophore the caller named. The
        # rule-set source keeps its own copy as well -- its engine filters
        # before it ever returns a candidate -- so a rule set is guarded
        # once inside and once here, and neither is double-counted (what
        # the engine stopped never reaches the gate).
        gate = None
        if args.forbidden_file or args.protected_file:
            gate = Gate(
                forbidden=(load_pattern_file(args.forbidden_file)
                           if args.forbidden_file else ()),
                protected=(load_pattern_file(args.protected_file)
                           if args.protected_file else ()))
        if args.sample is not None:
            # --sample IS the random strategy with a named size; pairing it
            # with a strategy that expands everything would silently ignore
            # one of the two flags, so the refusal names the contradiction.
            if args.strategy not in (None, RANDOM_SAMPLE_NAME):
                parser.error(
                                 f"--sample N cannot be combined with --strategy "
f"{args.strategy!r}: {args.strategy} expands every "
f"molecule of the shell, --sample draws at most N of "
f"them. Use --strategy {RANDOM_SAMPLE_NAME} or drop "
f"--sample.")
            strategy = STRATEGIES[RANDOM_SAMPLE_NAME](args.sample)
        else:
            strategy = get_strategy(args.strategy or "exhaustive")
        space = build_space(args.seed, sources, strategy, depth=args.depth,
                            max_molecules=args.max_molecules,
                            rng=random.Random(args.rng_seed), gate=gate)
    except (KeyError, ValueError) as exc:
        # An unknown source or strategy, an unreadable seed, a source
        # that needs data it was not given, or a --source-data path that
        # is not a file: all argument mistakes, answered by the command
        # line (exit 2) rather than by a traceback.
        message = exc.args[0] if exc.args else str(exc)
        # Refusal text interpolates caller-supplied paths, and a path is
        # data, not terminal code: a control character inside it (ESC
        # opening a terminal escape, the OSC terminators a forged line
        # needs) would reach the terminal unstripped. The SAME guard
        # load_pattern_file applies to pattern lines (rules.py), applied
        # at the sink every refusal passes through, so no spelling of a
        # path can smuggle one past a per-loader check.
        stripped = "".join(
            c if not (ord(c) < 32 or 127 <= ord(c) < 160) else "�"
            for c in message)
        parser.error(stripped)
    out_dir = Path(args.out)
    out_dir.mkdir(parents=True, exist_ok=True)
    # What data each source was built from, path and sha256 together: a
    # path says where the database lived, the digest says WHICH database
    # it was. Computed AFTER the build so a refused build leaves no record
    # that quotes a file it never read; only sources that ran get a line.
    source_data = {}
    for source in sources:
        database = getattr(source, "database", None)
        if database is None:
            continue
        # "Only sources that ran get a line" -- the comment above says so,
        # and this loop is what makes it true: a source that was refused
        # (the crem package absent, the database unreadable) proposed
        # nothing, and a digest beside its name would tell the reader the
        # space grew from a database it never read. The per-source
        # counter is the build's own witness: no proposals, no line.
        if space.per_source.get(source.name, {}).get("proposed", 0) == 0:
            continue
        source_data[source.name] = {
            "path": database,
            "sha256": source.digest(),
        }
    record = space_record(space, {
        "seeds": list(space.seeds),
        "sources": [s.name for s in sources],
        "strategy": strategy.name,
        # The size the random strategy really drew with: --sample when it
        # was given, the strategy's own default when --strategy random was,
        # null for a strategy that draws nothing. What the build DID, not
        # what the caller typed.
        "sample": getattr(strategy, "n", None),
        "depth": args.depth,
        "max_molecules": args.max_molecules,
        "rng_seed": args.rng_seed,
        "source_data": source_data,
        # The constraints the space was built under, patterns and all: a
        # space built with a protected chromophore and one built without
        # are different spaces, and the file name alone would not say
        # which patterns were in it.
        "constraints": {
            "forbidden_file": args.forbidden_file,
            "forbidden": list(gate.forbidden) if gate else [],
            "protected_file": args.protected_file,
            "protected": list(gate.protected) if gate else [],
        },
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
    if args.subcommand == "score":
        return _score_cli(parser, args)
    if args.subcommand == "describe":
        return _describe_cli(args)
    if args.subcommand == "space":
        return _space_cli(args, parser)
    # The manifest is loaded and validated BEFORE anything is created or
    # built: an incomplete or corrupt manifest refuses with exit 4 and
    # names every missing field, and the refusal leaves no directory and no
    # freeze behind -- a campaign that was never declared measured nothing.
    campaign = None
    campaign_digest = ""
    if getattr(args, "manifest", None) is not None:
        try:
            campaign = validate_manifest(manifest_from_file(args.manifest))
            campaign_digest = manifest_hash(campaign)
        except ManifestError as exc:
            print(f"REFUSED: {exc}", file=sys.stderr)
            return 4
        # The manifest must describe the run that is about to happen, not
        # one beside it: measured before this check, a manifest declaring
        # xTB measurements and two operators accompanied an --oracle qed run
        # from four hard-coded seeds, and the record attested to it anyway.
        contradictions = run_mismatches(campaign, rng_seed=args.seed,
                                        oracle=args.oracle,
                                        operators=args.operators)
        if contradictions:
            print("REFUSED: the manifest declares a campaign this command "
                  "line does not run:", file=sys.stderr)
            for problem in contradictions:
                print(f"  - {problem}", file=sys.stderr)
            return 4
    # Made before the run, not after: an oracle that runs a binary writes the
    # geometry and its output into this directory while it measures, so
    # creating it at the end meant the first measurement had nowhere to go.
    out_dir = Path(args.out)
    # The declaration drives the run: with a manifest, the molecules the
    # search starts from and the operators it may use come from
    # comparison.initial_candidates and comparison.operators. Without one,
    # the route's own four seeds.
    declared = (declared_run(campaign) if campaign is not None
                else {"seeds": [], "operators": []})
    registered: list[str] = []
    try:
        try:
            # A named space source gets its data and its constraints here,
            # keyed exactly as the space verb keys them. A NAME no operator
            # of this run asks for is refused rather than silently dropped,
            # and a pattern file RDKit cannot read is refused with its line
            # number -- both before the first measurement.
            asked = sorted(set(args.operators or declared["operators"] or []))
            if any(name.startswith(MODEL_PREFIX) for name in asked):
                asked = sorted(set(asked) | {MODEL_WEIGHTS_KEY})
            source_data = _source_data_map(args.source_data, asked)
            config = RunConfig(seed=args.seed, budget=args.budget,
                               oracle=args.oracle,
                               seeds=(declared["seeds"]
                                      or list(DEFAULT_RUN_SEEDS)),
                               mode=args.mode,
                               archive_axes=args.archive_axis,
                               archive_bins=args.archive_bins,
                               selector=args.selector,
                               novelty_weight=args.novelty_weight,
                               novelty_neighbours=args.novelty_neighbours,
                               operators=(args.operators
                                          or declared["operators"] or None),
                               source_data=source_data,
                               forbidden=(load_pattern_file(
                                   args.forbidden_file)
                                   if args.forbidden_file else ()),
                               protected=(load_pattern_file(
                                   args.protected_file)
                                   if args.protected_file else ()),
                               # The frontier-gap floor, when asked for: the
                               # run builds the guard around the measuring
                               # oracle (see run._guarded).
                               gap_floor_ev=args.gap_floor,
                               # Where an oracle that runs a binary writes.
                               # The run directory is the one the user asked
                               # for, so a measurement never lands in the
                               # checkout the command was typed in.
                               work_root=out_dir,
                               # Only an oracle built with a destination (one
                               # that runs a binary) receives these: every
                               # launch is judged by the calculation policy
                               # and killed at the bound.
                               oracle_options={
                                   "gate": _policy_gate,
                                   "timeout_s": _wall_limit(),
                                   # The ensemble, for an oracle that
                                   # measures on a geometry. One conformer
                                   # is the default and takes exactly the
                                   # path it took before this existed.
                                   "conformers": args.conformers,
                                   "conformer_combine":
                                       args.conformer_combine,
                                   "conformer_prune_rms":
                                       args.conformer_rms})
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
        # A declared campaign's record is not overwritten by an undeclared
        # run: measured before this check, omitting --manifest on the same
        # --out rewrote run.json and the evidence and left the old freeze
        # file beside them, so the directory claimed a campaign discipline
        # its record no longer followed.
        freeze_path = out_dir / FREEZE_NAME
        if campaign is None and freeze_path.is_file():
            print(f"REFUSED: {freeze_path} holds a frozen campaign "
                  f"declaration and this run was started without "
                  f"--manifest; a run that is not declared must not "
                  f"overwrite the record of one that is", file=sys.stderr)
            return 4
        # The campaign discipline, executed BEFORE the first measurement and
        # in this order: an existing run record is vouched for first (a
        # record written without the manifest cannot be overwritten), then
        # the freeze file is written or verified. Both refusals exit 4 --
        # arguments that parse but describe a campaign that no longer
        # matches its own record are not a usage mistake -- and both name
        # the offending fields.
        if campaign is not None:
            try:
                check_existing_record(out_dir, campaign, campaign_digest)
                freeze_manifest(out_dir, campaign, campaign_digest)
            except ManifestError as exc:
                print(f"REFUSED: {exc}", file=sys.stderr)
                return 4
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
    if campaign is not None:
        # The record testifies to the manifest it ran under: the digest for
        # byte comparison, the full manifest so a later refusal can NAME the
        # field that moved. run_record sorts keys, so this stays deterministic.
        record["campaign_manifest_hash"] = campaign_digest
        record["campaign_manifest"] = campaign
    path = run_record(record, out_dir)
    # The evidence record behind each occupied cell: written by the run,
    # readable without it. A reader (or a later operator) takes the
    # displayed candidate and reproduces its lineage and measurement from
    # these files; a run that cannot be reconstructed is not evidence.
    from .evidence import write_evidence
    evidence_path = write_evidence(record, out_dir)
    print(f"chemdarwin run written: {path}")
    print(f"evidence written: {evidence_path}")
    if record.get("stopped") == "oracle_unavailable":
        # Not "the operators ran dry": this machine, or the policy, could not
        # measure. Exit 3, the code the `oracle` verb uses for the same case.
        reason = next((f["reason"] for f in record.get("failures") or []
                       if f.get("stage") == "oracle"), "no measurement")
        print(f"SKIPPED: {reason}", file=sys.stderr)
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

    One line, one gate: :func:`delfin.agent.xtb_launch_gate.judge_xtb_launch`
    is the only place this question is asked (project rule 2026-12-05).
    What this adds is the wall limit the oracle honours, so the judged
    line is the line that runs. Before the gate existed, ``delfin
    chemdarwin run --oracle xtb_gap --budget N`` started up to N real
    xTB runs that no policy check saw.
    """
    from delfin.agent.xtb_launch_gate import judge_xtb_launch
    return judge_xtb_launch(geometry, work_dir, timeout_s=_wall_limit())
