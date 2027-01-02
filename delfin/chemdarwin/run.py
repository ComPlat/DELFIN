"""One seeded, deterministic GA run that writes a record of everything it did.

The run is the only place that decides anything about the loop, so the
guarantees the package promises are guaranteed here and not by every
operator or oracle separately:

* **One RNG.** Every random choice -- which operator, which parents, which
  tournament -- is drawn from one ``random.Random(seed)``. Operators receive
  it rather than making one, so a contributed operator cannot introduce a
  second source of entropy.
* **Sorted iteration.** Registry names are iterated sorted, and the
  population is a list. Nothing depends on dict insertion order or on set
  hash order, so ``--seed S`` twice gives the same run.
* **A hard budget.** Every score goes through
  :class:`~delfin.chemdarwin.oracles.BudgetedOracle`. The run checks
  ``remaining`` before proposing work and stops when it reaches zero, so the
  budget is a ceiling and not a hope.
* **Failures stay failures.** A candidate whose oracle raised is recorded
  with its reason and left OUT of the population; it never appears as a
  score of 0.0, because "unmeasured" and "bad" are different facts and a GA
  that confuses them climbs the wrong hill.
* **A complete record.** ``run.json`` holds the seed, the budget, the
  operators and oracle used, every generation with every scored candidate
  and its provenance, every oracle call (with cache-hit flags and failure
  reasons), the totals, and the best candidate found.

``run_record`` is written with ``sort_keys=True`` and no timestamps: two runs
with the same seed produce the same bytes, which is what the determinism
test compares. The wall clock is deliberately absent -- a run record that
differs between identical runs cannot witness determinism.
"""

from __future__ import annotations

import json
import inspect
import random
from pathlib import Path

from . import operators as _operators  # registers the shipped operators
from . import selectors as _selectors  # registers the shipped selector
from .archive import SUPPORTED_AXES, NicheMap, descriptor_axes
from .molecule import canonical
from .oracles import BudgetedOracle, DomainGuardedOracle
from .novelty import spread
from .registry import (
    ORACLES,
    SELECTORS,
    check_registrations,
    get_operator,
    get_oracle,
    get_selector,
)
from .types import (
    BudgetExhausted,
    Candidate,
    OracleFailure,
    OracleUnavailable,
    Scored,
)

__all__ = ["Run", "RunConfig", "run_record"]

SCHEMA_VERSION = 1

#: The registered oracle the frontier-gap guard measures with. Named once:
#: the run builds it, the record prints it, and a build without it refuses
#: --gap-floor rather than running unguarded.
GAP_ORACLE_NAME = "xtb_gap"

#: The property that oracle must be answering for its number to BE a gap.
GAP_PROPERTY_NAME = "homo_lumo_gap_eV"

#: The oracle options the guard may be built with: the infrastructure of a
#: measurement (where it may run, how long, on how many cores, at which
#: charge), never the objective's choice of property. Forwarding
#: ``property_name`` to the guard made it compare a total energy in hartrees
#: against a floor in eV and call the result a HOMO-LUMO gap (measured on
#: CCO: refused at "-11.384 eV" where the gap is 12.310 eV), and a beta-only
#: property name made the guard unconstructible.
GUARD_OPTION_NAMES = ("gate", "timeout_s", "cores", "charge", "mult")


def _build_oracle(config: "RunConfig"):
    """The oracle ``config`` names, built the way its own class asks to be.

    :func:`get_oracle` constructs a registered class with no arguments, which
    is right for an oracle that needs nothing and impossible for one that must
    be told where to write. Measured on the bundle before this existed: a
    registered ``xtb_gap`` -- an oracle the CLI accepts by name -- died in
    ``get_oracle`` with ``TypeError: XtbGapOracle.__init__() missing 1
    required keyword-only argument: 'work_root'``, an uncaught traceback out
    of ``delfin chemdarwin run``. An oracle registered but unconstructible is
    a name the product offers and cannot honour.

    Only a class that can take ``work_root`` is given one, so the cheap
    oracles keep the exact construction they had. "Can take" is asked of the
    whole class, because a subclass may forward ``**kwargs`` to a parent that
    requires it -- reading only the registered class's own signature said no
    to a class that needed it. An oracle that requires it and is given none
    keeps refusing in its own words -- the caller, not this helper, decides
    whether a destination exists.
    """
    cls = ORACLES.get(config.oracle)
    if isinstance(cls, type) and _accepts_keyword(cls, "work_root"):
        options = {name: value
                   for name, value in config.oracle_options.items()
                   if _accepts_keyword(cls, name)}
        return _guarded(cls(work_root=config.work_root, **options), config)
    return _guarded(get_oracle(config.oracle), config)


def _build_selector(config: "RunConfig"):
    """The selector named by the run, with the options it accepts.

    Built like the oracle: by name from the registry, handed only the
    keywords its own constructor takes. A selector that knows nothing of a
    novelty weight is therefore not broken by a run that sets one -- and a
    caller who sets a weight on the tournament selector is told by the
    record, which names the selector and the options that reached it.
    """
    cls = SELECTORS[config.selector]
    if not isinstance(cls, type):
        # A registry entry that is already an instance is shared by every
        # run that names it. It is handed back as it is -- nothing here can
        # copy a contributed object safely -- but its per-run account is
        # cleared, because a run that published the PREVIOUS run's parents
        # as its own is worse than one that publishes none.
        reset = getattr(cls, "reset", None)
        if callable(reset):
            reset()
        return cls
    options = {name: value for name, value in config.selector_options.items()
               if _accepts_keyword(cls, name)}
    return cls(**options)


def _guarded(oracle, config: "RunConfig"):
    """*oracle*, behind the frontier-gap guard when the run asked for one.

    The guard is built from the registry like any other oracle, with the
    same destination and the same options, because it runs the same binary:
    a guard constructed differently from the measurement it protects would
    be judging a different calculation. A run that named no floor is handed
    its oracle unwrapped, so nothing changes for it.

    A floor with no registered gap oracle to measure it is refused by name:
    the alternative is a run that reports a guard nobody could apply.
    """
    if config.gap_floor_ev is None:
        return oracle
    if (int(config.oracle_options.get("conformers", 1) or 1) > 1
            or int(getattr(oracle, "conformers", 1) or 1) > 1):
        # Asked of the CONSTRUCTED oracle as well as of the options: a
        # registered instance built with conformers of its own (which
        # _build_oracle supports, and the tests use) carried an ensemble
        # past an options-only check and was guarded anyway.
        # Refused, not quietly mismatched. The guard judges a molecule by
        # one geometry while the ensemble measures several, so a molecule
        # whose best conformer is the artefact and whose others are sound
        # would be judged on a geometry that produced none of its score.
        # Pairing them means guarding each conformer and dropping the ones
        # the guard refuses, which is the next step and is not built.
        raise ValueError(
            "--gap-floor and --conformers cannot be combined yet: the guard "
            "measures one geometry per molecule and the ensemble measures "
            "several, so the guard would judge a conformer the score was "
            "not taken from. Run with one or the other")
    if (config.oracle == GAP_ORACLE_NAME
            and getattr(oracle, "property_name", None) == GAP_PROPERTY_NAME):
        # The objective already IS the gap: the guard is that same
        # measurement, asked once (see DomainGuardedOracle.score).
        return DomainGuardedOracle(oracle, guard=oracle,
                                   floor=config.gap_floor_ev)
    guard_cls = ORACLES.get(GAP_ORACLE_NAME)
    if not isinstance(guard_cls, type):
        raise ValueError(
            f"--gap-floor needs the {GAP_ORACLE_NAME!r} oracle to measure "
            f"the gap, and this build has no such registered oracle")
    options = {name: value
               for name, value in config.oracle_options.items()
               if name in GUARD_OPTION_NAMES
               and _accepts_keyword(guard_cls, name)}
    guard = guard_cls(work_root=config.work_root, **options)
    return DomainGuardedOracle(oracle, guard=guard,
                               floor=config.gap_floor_ev)


def _ensemble_record(oracle, measured_here=None) -> dict:
    """What the run measured per molecule when it measured conformers.

    The combination turns several numbers into one, and a record that kept
    only the one would hide the fact a reader needs most: how far apart the
    conformers of that molecule were. A spread of a few per cent says the
    number is a property of the molecule; a spread of a factor says it is a
    property of the geometry, and the comparison with another molecule
    measured on one conformer means less than it looks.

    Scoped to *measured_here*, the canonical SMILES THIS run measured: an
    oracle instance reused by a second run still holds the first run's
    conformer values, and a record that copied its whole state claimed
    molecules the run never saw (measured: a run over ethanol alone reported
    the ensemble of the flexible molecule a previous run had measured).

    Empty for a single-conformer run, so the key stays out of its record.
    """
    count = int(getattr(oracle, "conformers", 1) or 1)
    if count <= 1:
        return {}
    measured = {}
    values = getattr(oracle, "conformer_values", {}) or {}
    for smiles, numbers in sorted(values.items()):
        if not numbers:
            continue
        if measured_here is not None and smiles not in measured_here:
            continue
        low = min(numbers)
        high = max(numbers)
        reference = max(abs(low), abs(high))
        measured[smiles] = {
            "conformers": len(numbers),
            # Every value, in the order the conformers were measured, so a
            # reader can check the combination instead of trusting it: a
            # record that kept only the extremes could not be audited
            # against the mean or the median it reported.
            "values": [float(number) for number in numbers],
            "lowest": low,
            "highest": high,
            "spread_percent": (100.0 * (high - low) / reference
                               if reference else 0.0),
        }
    failed = {smiles: list(reasons) for smiles, reasons
              in sorted((getattr(oracle, "conformer_failures", {})
                         or {}).items())
              if measured_here is None or smiles in measured_here}
    return {
        "conformers": count,
        "combine": getattr(oracle, "conformer_combine", None),
        "prune_rms_angstrom": getattr(oracle, "conformer_prune_rms", None),
        "measured": measured,
        **({"failed": failed} if failed else {}),
    }

def _accepts_keyword(cls: type, name: str) -> bool:
    """Whether ``cls`` can be constructed with ``name=``.

    MRO-wide: a subclass that declares ``**kwargs`` and forwards them needs
    the argument as much as its parent does.

    Asked of every option the command line offers, not of ``work_root``
    alone. The options are not all meaningful for every oracle that writes
    files: the wall limit is honoured by an oracle whose measurement takes a
    timeout, and the hyperpolarisability chain
    (:func:``delfin.hyperpol.run_single_hyperpol_workflow``) takes none, so
    it does not declare the argument. Measured before this: ``delfin
    chemdarwin run --oracle beta_hrs`` died with ``TypeError:
    BetaHrsOracle.__init__() got an unexpected keyword argument
    'timeout_s'`` -- a registered oracle the product offered by name and
    could not construct, the same defect this helper was written for.
    """
    for klass in getattr(cls, "__mro__", (cls,)):
        try:
            params = inspect.signature(klass.__init__).parameters
        except (TypeError, ValueError):
            continue
        if name in params:
            return True
    return False


def _accepts_work_root(cls: type) -> bool:
    """Whether ``cls`` can be constructed with ``work_root=``."""
    return _accepts_keyword(cls, "work_root")

# Every registering module above has now been imported, so this is the first
# point where the check sees the finished stores. A guard that nothing runs is
# what the base had; this one refuses a mis-named registration at import.
check_registrations()


#: The bin count per archive axis when the caller names none. Defined here,
#: where the run reads it, and quoted by the command line's help text: the
#: two said different numbers (the help promised 24, the run used 32), and a
#: person reading --help got a grid they did not ask for.
ARCHIVE_BINS_DEFAULT = 32

def _resolve_operator(name: str, config: "RunConfig"):
    """A registered operator by name, or a space source wrapped as one.

    The registry is asked first, so every existing operator name keeps its
    exact meaning. A name the registry does not hold is offered to
    :func:`delfin.chemdarwin.space.get_source` -- that is what makes
    `--operators fragment:libraries/nlo_acceptors.txt`,
    `--operators selfies:mutate`, `--operators crem:grow` and
    `--operators model:command` breed inside the scoring loop, with the
    run's budget, cache, niche map and evidence record unchanged.

    A source that needs data it was not given is refused HERE, by name,
    before the run is constructed: a fragment library whose path is
    missing used to be a source that proposed nothing, and a GA whose only
    operator proposes nothing spends its seeds and stops with "no valid
    offspring" -- a verdict about the chemistry for what was a missing
    argument.
    """
    from .registry import OPERATORS
    if name in OPERATORS:
        return get_operator(name)
    from .space import Gate, SourceOperator, get_source, source_names
    try:
        source = get_source(name, dict(config.source_data))
    except KeyError as exc:
        raise KeyError(
            f"no ChemDarwin operator or space source {name!r}; registered "
            f"operators: {sorted(OPERATORS)}; space sources: "
            f"{source_names()}") from exc
    needs = getattr(source, "needs_data", None)
    if needs:
        raise ValueError(
            f"the space source {name!r} needs {needs}; supply it with "
            f"--source-data {name}=<path>")
    gate = Gate(forbidden=config.forbidden, protected=config.protected)
    return SourceOperator(source, None if gate.empty else gate)


class RunConfig:
    """What one run is asked to do. Plain data, no behaviour."""

    __slots__ = ("seed", "budget", "oracle", "selectors_population",
                 "parents_per_generation", "breed_retries", "seeds",
                 "work_root", "oracle_options", "mode", "archive_axes",
                 "archive_bins", "operators", "source_data",
                 "forbidden", "protected", "gap_floor_ev",
                 "selector", "selector_options")

    def __init__(self, *, seed: int, budget: int, oracle: str,
                 seeds: list[str], population: int = 8,
                 parents_per_generation: int | None = None,
                 breed_retries: int = 3,
                 work_root: str | Path | None = None,
                 oracle_options: dict | None = None,
                 mode: str = "ga",
                 archive_axes: list[str] | None = None,
                 archive_bins: int | list[int] | None = None,
                 operators: list[str] | None = None,
                 source_data: dict[str, str] | None = None,
                 forbidden: list[str] | None = None,
                 protected: list[str] | None = None,
                 gap_floor_ev: float | None = None,
                 selector: str = "tournament",
                 novelty_weight: float | None = None,
                 novelty_neighbours: int | None = None) -> None:
        self.seed = int(seed)
        if self.seed < 0:
            # RDKit reads a negative embedding seed as "use randomness",
            # so a run with --seed -1 was accepted and then produced a
            # different number and different evidence on every call --
            # against the same-input-same-seed guarantee this run makes.
            raise ValueError(
                f"the run seed must not be negative (got {self.seed}): a "
                f"negative seed makes RDKit embed at random and the run "
                f"stops being reproducible")
        # Which selector decides the parents. Validated here, against the
        # registry, so an unknown name is refused BEFORE the seeds are
        # measured -- the same reason the operator names are checked here.
        if selector not in SELECTORS:
            raise ValueError(
                f"no ChemDarwin selector {selector!r}; registered: "
                f"{sorted(SELECTORS)}")
        self.selector = selector
        # Only what the caller actually set: a selector is constructed with
        # the options it accepts, and a None would otherwise overwrite the
        # class default with "no answer".
        self.selector_options = {
            name: value for name, value in
            (("weight", novelty_weight), ("neighbours", novelty_neighbours))
            if value is not None}
        self.budget = int(budget)
        self.oracle = oracle
        self.seeds = list(seeds)
        # "ga" (the shipped loop, unchanged) or "archive": same RNG, same
        # budget meter, same oracle wrapper, same record -- what differs is
        # WHERE parents are drawn from (the niche map's elites, so an
        # under-filled region's neighbours keep parenting) and WHAT the
        # record gains (the map). See delfin/chemdarwin/archive.py.
        if mode not in ("ga", "archive"):
            raise ValueError(
                f"unknown run mode {mode!r}; the shipped modes are "
                f"'ga' and 'archive'")
        self.mode = mode
        # Descriptor axes and bin counts for archive mode. Defaults chosen
        # for the shipped operator set (heavy-atom count separates the
        # reachable molecules; the paper's own descriptors are masses and
        # logP-like axes -- any named axis of `descriptor_axes` works).
        # 32 cells of one heavy atom each. It does NOT span everything the
        # shipped operators can build: measured at budget 48, repeated
        # biaryl couplings reach 42, 36 and 48 heavy atoms and 8, 2 and 9
        # measurements land outside the grid at seeds 1, 2 and 3 (counted
        # as off_grid, never as a cell). The grid is this package's stated
        # choice of WHERE it maps, not a claim to cover the reachable set;
        # the paper grids masses, not atom counts.
        self.archive_axes = (tuple(archive_axes) if archive_axes else
                             ("heavy_atoms",))
        unknown_axes = [name for name in self.archive_axes
                        if name not in SUPPORTED_AXES]
        if unknown_axes:
            # An unknown axis used to RUN: descriptor_axes returned None
            # for every molecule, so the budget was spent and the report
            # called a 0/32 map "not found under these rules and this
            # budget" instead of naming the typo.
            raise ValueError(
                f"unknown archive axis {unknown_axes[0]!r}; the axes this "
                f"grid can be built on are "
                f"{', '.join(SUPPORTED_AXES)}")
        self.archive_bins = (ARCHIVE_BINS_DEFAULT if archive_bins is None
                             else archive_bins)
        # Which operators a run may draw from. ``None`` — the default every
        # existing caller passes — keeps the old meaning: every registered
        # operator that fits the parent budget. A list names them, which is
        # how the engine operator (``morphing:ruleset``, arity 3 so it stays
        # out of the default set) is reached without silently widening
        # every run: ``delfin chemdarwin run --operators morphing:ruleset``.
        # An unknown name fails at once, in ``Run.__init__``.
        self.operators = list(operators) if operators is not None else None
        # What a NAMED SPACE SOURCE needs before it can breed: the path to
        # a fragment library, a CReM database, a model program. Keyed by
        # the source name exactly as the space verb keys it, so one
        # definition serves both verbs. Empty for a run that draws only
        # from registered operators, which is every existing caller.
        self.source_data = dict(source_data or {})
        # The caller's constraints, applied to every product of every
        # source-backed operator (see delfin/chemdarwin/space.py, Gate).
        # They are patterns, not files, because the run record must be
        # able to name what refused a molecule.
        self.forbidden = tuple(forbidden or ())
        self.protected = tuple(protected or ())
        # The frontier-gap floor under which a measuring oracle's answer is
        # refused as outside the method's range (see
        # oracles.DomainGuardedOracle). None means no guard: every run that
        # existed before this option keeps measuring exactly what it did,
        # and a record without the guard section is a run where nobody
        # asked -- never a guard that found nothing.
        if gap_floor_ev is not None:
            gap_floor_ev = float(gap_floor_ev)
            if not (gap_floor_ev > 0.0) or gap_floor_ev != gap_floor_ev:
                raise ValueError(
                    f"the frontier-gap floor must be a positive number of eV "
                    f"(got {gap_floor_ev}): a floor of zero or less refuses "
                    f"nothing, which is not a guard")
        self.gap_floor_ev = gap_floor_ev
        # Where an oracle that runs a binary writes its geometry and output.
        # The registry constructs a class with no arguments, so a registered
        # oracle that REQUIRES a destination cannot be built that way; the run
        # passes this one when the oracle asks for it (see ``Run.__init__``).
        # ``None`` keeps every oracle that needs no destination exactly as it
        # was, and lets an oracle that does need one refuse in its own words.
        self.work_root = Path(work_root) if work_root is not None else None
        # Keyword arguments for an oracle built with a destination (the
        # binary-running ones): the CLI passes the policy gate and the wall
        # bound here. Never given to the cheap oracles.
        self.oracle_options = dict(oracle_options or {})
        self.selectors_population = int(population)
        # ``None`` means "as many as the population", which is what the base
        # did -- the field was written and never read, so every run selected
        # ``selectors_population`` parents. Defaulting it to a smaller number
        # here would silently narrow the search of every existing caller
        # (measured: 9 oracle calls became 5), so the old behaviour is the
        # default and the field is only live when somebody sets it.
        self.parents_per_generation = (
            self.selectors_population if parents_per_generation is None
            else int(parents_per_generation)
        )
        # How many times a generation may be re-drawn before the run reports
        # itself stuck. Three, not one: the first draw of a small population
        # repeats often (measured on the base: the first breeding generation
        # exhausted the operators' novel children), and a retry costs no
        # oracle calls -- the budget is spent only on scored candidates.
        self.breed_retries = int(breed_retries)


#: Every bucket the archive-mode proposal/rejection counts can hold, with
#: what it means. The record's ``rejection_counts`` keys are always a
#: subset of this, so a reader of run.json can look each one up; a class
#: nothing produces stays absent from the record rather than padding it
#: with zeroes.
_REJECTION_CLASS_DOC = {
    "operator_empty": "the operator's template matched nothing at all",
    "invalid_product": "raw products were returned, none a valid new "
                       "molecule",
    "duplicate": "the proposal is a molecule this run already scored",
    "children": "a valid new child kept for scoring",
    "describable_unselected": "a valid sibling the draw did not pick",
    "scored": "an oracle-measured candidate",
    "seed_scored": "a scored candidate that came from the seed list",
    "off_grid": "scored, but its coordinates lie outside the map's grid",
    "undescribable": "scored, but no descriptor axis could read it",
    "oracle_failed": "the oracle refused a number (failure, never a score)",
}


class Run:
    """A graph GA over the registered operators and one oracle.

    Constructed with a :class:`RunConfig`; :meth:`execute` runs it and
    returns the record. Every step is recorded, including the ones that
    produced nothing (with the operator's own reason), so a run that
    wandered can be read afterwards without re-running it.
    """

    def __init__(self, config: RunConfig) -> None:
        self.config = config
        self.rng = random.Random(config.seed)
        self.oracle = BudgetedOracle(_build_oracle(config),
                                     config.budget)
        # One per run: the novelty selectors carry the archive of what they
        # have been shown, and a selector shared between two runs would
        # report the first run's molecules in the second run's record.
        self.selector = _build_selector(config)
        # Sorted, so the operator that runs is a function of the seed and
        # the names, never of import order. An explicit config list names
        # the set (and is validated against the registry at once); it is
        # not filtered by _fits — naming an arity-3 operator is exactly how
        # it is reached. Without a list: every registered operator that
        # fits the parent budget, unchanged for every existing caller.
        if config.operators is not None:
            self.operator_names = sorted(set(config.operators))
        else:
            self.operator_names = sorted(
                name for name in _operator_names() if _fits(name)
            )
        if not self.operator_names:
            # An empty set means there is nothing to breed WITH, and the
            # run used to discover that only in _breed(), after the seeds
            # had been measured: with a binary oracle those evaluations are
            # real time and real money, spent on a run that then died with
            # "empty range for randrange()" and no finished record.
            raise ValueError(
                "a run needs at least one operator to breed with; "
                + ("the operator list is empty"
                   if config.operators is not None else
                   "no registered operator fits this run's parent budget"))
        # Built ONCE per name, here, and not per draw: an unknown name, a
        # space source whose data was not supplied and a library file that
        # cannot be read all refuse BEFORE the first oracle call is paid
        # for, and a source that reads a library off disk reads it once for
        # the whole run instead of once per proposal.
        self.operators = {name: _resolve_operator(name, config)
                          for name in self.operator_names}
        self.population: list[Scored] = []
        self.generations: list[dict] = []
        self.failures: list[dict] = []
        self.rejected_children = 0
        #: What a source said about EACH child it bred: the SMARTS line
        #: that fired, the fragment that was grafted, the model's own
        #: label. The child's provenance names the operator; this names the
        #: transformation inside it, which is what makes a scored molecule
        #: reproducible from the record. Per run, never module-wide.
        self._bred_by: dict[str, str] = {}
        # The niche map, archive mode only: None in "ga" mode keeps every
        # existing code path (and every existing record byte) untouched.
        # One map, built once; the run's single RNG, single BudgetedOracle
        # and single population are unchanged -- the archive only decides
        # where a SCORED candidate belongs and whether it wins its cell.
        self.archive: NicheMap | None = None
        # Proposal/rejection counts, run-wide, archive mode only. Every
        # proposed candidate ends in exactly one bucket, so the map's
        # emptiness can be read against what the operators actually
        # produced (see the record's proposal_counts / rejection_counts).
        self.rejection_counts: dict[str, int] = {}
        # One counter for the identity the record reports: the number of
        # breeding draws attempted (see bookkeeping.draws_balanced).
        self._draw_count = 0
        if config.mode == "archive":
            self.archive = NicheMap(config.archive_axes, config.archive_bins)
            self.archive.set_bin_widths(
                NicheMap.default_widths(config.archive_axes))
        # Why the loop ended. Set by execute(), so a caller that read only the
        # record does not have to know that a 'stopped' key in the last
        # generation was the run's verdict.
        self.stopped = ""

    # -- the loop ------------------------------------------------------
    def execute(self) -> dict:
        """Run until the budget is spent or nothing new can be proposed.

        An empty generation is not the end: a small population draws the same
        parents often enough that one draw can repeat itself, so the proposal
        is retried up to :attr:`RunConfig.breed_retries` times -- with parents
        re-selected each round, which is what makes the retry a different draw
        and not the same one again -- before the run says it is stuck. The
        base broke out for good on the first empty generation, which is why a
        budget of 100000 stopped after five oracle calls.
        """
        try:
            self._seed_population()
        except OracleUnavailable as exc:
            self.failures.append({"smiles": "", "stage": "oracle",
                                  "reason": str(exc)})
            self.stopped = "oracle_unavailable"
            return self.record()
        index = 0
        while not self.oracle.exhausted:
            (children, proposed, attempts, parents,
             bred_from) = self._breed_with_retries()
            if not children:
                # Every retry was empty. Recording why is the point: a run
                # that stops early must say so, and say how hard it tried.
                self.generations.append({
                    "index": index,
                    "children_proposed": proposed,
                                 "children_valid": 0,
                    "oracle_calls_in_generation": 0,
                    "scored": [],
                                 "best_smiles": self.population[0][0].smiles
                                 if self.population else "",
                    "best_score": self.population[0][1]
                    if self.population else None,
                    "retries_used": attempts - 1,
                                 "stopped": "no valid offspring",
                })
                self.stopped = "no_valid_offspring"
                break
            try:
                record = self._score_generation(index, children, proposed,
                                                parents, bred_from)
            except OracleUnavailable as exc:
                # This machine (or the policy) cannot measure anything: not a
                # verdict on the operators, so it is not "no valid offspring".
                partial = getattr(exc, "partial_generation", None)
                if partial is not None:
                    # Children measured before the oracle went away stay in
                    # the population, so their lineage is kept too.
                    partial["retries_used"] = attempts - 1
                    self.generations.append(partial)
                self.failures.append({"smiles": "", "stage": "oracle",
                                      "reason": str(exc)})
                self.stopped = "oracle_unavailable"
                break
            record["retries_used"] = attempts - 1
            self.generations.append(record)
            index += 1
        else:
            # The while condition ended it: the budget, not the operators.
            self.stopped = "budget_exhausted"
        return self.record()

    def _breed_with_retries(self) -> tuple[list[Candidate], int, int,
                                           list[str],
                                           dict[str, list[str]]]:
        """Breed, re-drawing parents while the proposal comes back empty.

        Returns the valid children, the raw product count, how many
        attempts it took (1 when the first draw bred something), the
        parents the selector drew across those attempts, and the molecules
        each child was bred FROM by child -- the lineage the evidence
        records per candidate, which provenance (operator labels) cannot
        supply. Nothing is appended to the population here, so a failed
        attempt costs no budget.
        """
        proposed = 0
        attempts = 0
        limit = max(1, self.config.breed_retries)
        parents_total: list[str] = []
        bred_from: dict[str, list[str]] = {}
        while attempts < limit:
            attempts += 1
            children, proposed_round, parents, bred = self._breed()
            proposed += proposed_round
            parents_total.extend(parents)
            bred_from.update(bred)
            if children:
                return (children, proposed, attempts, parents_total,
                        bred_from)
        return [], proposed, attempts, parents_total, bred_from

    def _seed_population(self) -> None:
        for smiles in self.config.seeds:
            canon = canonical(smiles)
            if canon is None:
                self.failures.append({
                    "smiles": smiles, "stage": "seed",
                    "reason": "not a molecule"})
                continue
            self._evaluate(Candidate(canon, ("seed",)))

    def _breed(self) -> tuple[list[Candidate], int, list[str],
                              dict[str, list[str]]]:
        """Propose offspring from the current population.

        Returns the valid children, how many raw products the operators
        produced, and the parents selected -- the lineage half of the
        evidence record, which reads the parents back per generation.
        Children are de-duplicated against each other and against
        every candidate already scored, so the population cannot fill with
        copies of one molecule.
        """
        if not self.population:
            # Four values, like every other return here: unpacking three
            # into four raised ValueError out of execute() for a run whose
            # seeds all failed to measure -- the one case this branch
            # exists for, and the record it should have written says
            # no_valid_offspring.
            return [], 0, [], {}
        # Two different numbers, which the base conflated: how many parents a
        # generation selects, and how many proposals it attempts.
        # ``parents_per_generation`` had no reader before this.
        wanted_parents = max(2, self.config.parents_per_generation)
        # Archive mode draws parents from the MAP (one elite per cell, so
        # a mediocre molecule that owns its region keeps parenting, instead
        # of the population's best-out-of-k dominating every draw). GA mode
        # keeps the population pool and its record bytes untouched.
        pool = self.population
        if self.archive is not None:
            elites = self.archive.elite_pairs()
            if elites:
                # Draw parents from the MAP (one elite per cell, so a
                # mediocre molecule that owns its region keeps parenting
                # instead of the best-out-of-k dominating every draw). An
                # empty map -- every seed failed or fell off the grid --
                # leaves the population pool: the map redirects parents, it
                # never disables breeding.
                pool = elites
        parents = self.selector.select(
            pool, wanted_parents, self.rng)
        known = {candidate.smiles for candidate, _ in self.population}
        children: list[Candidate] = []
        proposed = 0
        # The molecules each child was actually bred FROM, by child. The
        # record carried only the generation's parent pool and the child's
        # provenance (operator labels), so the evidence record read
        # ("seed", "seed", "crossover:biaryl")[:-1] as the parents and
        # published ["seed", "seed"] as a lineage.
        bred_from: dict[str, list[str]] = {}
        for _ in range(self.config.selectors_population):
            if self.archive is not None:
                self._draw_count += 1
            name = self.operator_names[self.rng.randrange(
                len(self.operator_names))]
            # The resolved instance when this run built one (the normal
            # path, one construction per name); otherwise the registry, by
            # name, at the draw -- which is the seam a caller who sets
            # operator_names by hand after construction relies on, and the
            # one the archive-evidence tests drive.
            operator = self.operators.get(name) or get_operator(name)
            choice = [parents[self.rng.randrange(len(parents))]
                      for _ in range(getattr(operator, "arity", 1))]
            outcome = operator.apply(choice, self.rng)
            proposed += outcome.raw or 0
            if not outcome.candidates:
                self.rejected_children += 1
                if self.archive is not None:
                    # Two different facts: the template matched nothing at
                    # all (raw == 0), or it produced raw products and none
                    # survived validity/novelty. The operator set's reach is
                    # what the empty-cell story is about, so they count apart.
                    self._count("operator_empty" if not outcome.raw
                                else "invalid_product")
                if outcome.reason:
                    self.failures.append({
                        "operator": name, "stage": "operator",
                        "reason": outcome.reason})
                continue
            pick = outcome.candidates[self.rng.randrange(
                len(outcome.candidates))]
            if pick.smiles in known:
                if self.archive is not None:
                    self._count("duplicate")
                    coords = descriptor_axes(pick.smiles, self.archive.axes)
                    if coords is not None and \
                            self.archive.cell_of(coords) >= 0:
                        # The region was PROPOSED again and lost to what
                        # already lives there -- per-cell evidence.
                        self.archive.note_binned(coords, "duplicate")
                    # The siblings the draw passed over are evidence
                    # about THEIR cells whether or not the pick itself
                    # was new: this branch returned before counting them,
                    # so one known pick beside a novel sibling left that
                    # sibling's cell with no record of being reached.
                    self._note_unselected(outcome.candidates, pick)
                continue
            known.add(pick.smiles)
            if self.archive is not None:
                self._count("children")
                self._note_unselected(outcome.candidates, pick)
            bred_from.setdefault(pick.smiles,
                                 [parent.smiles for parent in choice])
            # What this operator says it did to make this child. A source
            # returns the rule, the graft or the model label per product;
            # the operator name is already in the provenance, so only a
            # text that says more than the name is kept.
            for smiles, text, _took_part in (
                    getattr(outcome, "origins", None) or ()):
                if smiles == pick.smiles and text and text != name:
                    self._bred_by.setdefault(pick.smiles, text)
                    break
            children.append(pick)
        return (children, proposed, [p.smiles for p in parents], bred_from)

    def _note_unselected(self, candidates: list[Candidate],
                         pick: Candidate) -> None:
        """Per-cell evidence for the valid siblings the draw did not take.

        They were proposed INTO their cells and discarded, which the
        run-wide counts cannot show. One call site for both outcomes of
        the draw, so a duplicate pick cannot swallow the siblings' record.
        """
        if self.archive is None:
            return
        for sibling in candidates:
            if sibling.smiles == pick.smiles:
                continue
            s_coords = descriptor_axes(sibling.smiles, self.archive.axes)
            if s_coords is not None and \
                    self.archive.cell_of(s_coords) >= 0:
                self.archive.note_binned(s_coords, "describable_unselected")

    def _score_generation(self, index: int, children: list[Candidate],
                          proposed: int, parents: list[str],
                          bred_from: dict[str, list[str]]) -> dict:
        scored: list[dict] = []
        calls_before = self.oracle.used
        # An oracle that becomes unavailable part-way through the
        # generation does not undo the children already measured: they are
        # in the population and one of them can win the run. Dropping the
        # generation record dropped their LINEAGE with it, and the evidence
        # then reported the winner with no parents and guessed a seed. The
        # partial record travels on the exception, and execute() keeps it.
        unavailable: OracleUnavailable | None = None
        for child in children:
            if self.oracle.exhausted:
                break
            try:
                measured = self._evaluate(child)
            except OracleUnavailable as exc:
                unavailable = exc
                break
            if measured:
                scored.append({
                    "smiles": child.smiles,
                    "provenance": list(child.provenance),
                    # The molecules this child was bred from, by identity.
                    # provenance names the RULES; a lineage needs both.
                    "parents": list(bred_from.get(child.smiles) or []),
                    # The transformation inside the operator, when the
                    # source named one (see Run._bred_by). Absent where the
                    # operator name is the whole story, so the records of
                    # the shipped operators are unchanged.
                    **({"rule": self._bred_by[child.smiles]}
                       if child.smiles in self._bred_by else {}),
                    "score": self._score_of(child.smiles),
                })
        self.population.sort(key=lambda pair: (-pair[1], pair[0].smiles))
        best = self.population[0] if self.population else None
        record = {
            "index": index,
            "children_proposed": proposed,
            "children_valid": len(children),
            "oracle_calls_in_generation": self.oracle.used - calls_before,
            "scored": scored,
            "best_smiles": best[0].smiles if best else "",
            "best_score": best[1] if best else None,
            # The parents the selector drew this generation: the lineage the
            # evidence reads back. Empty for the seed population alone.
            "parents": parents,
        }
        if unavailable is not None:
            record["stopped"] = "oracle unavailable part-way"
            unavailable.partial_generation = record
            raise unavailable
        return record

    def _evaluate(self, candidate: Candidate) -> bool:
        """Score *candidate* into the population. False when it failed."""
        if self.oracle.exhausted:
            return False
        try:
            value = self.oracle.score(candidate)
        except OracleUnavailable:
            raise
        except OracleFailure as exc:
            self.failures.append({
                "smiles": candidate.smiles, "stage": "oracle",
                "reason": str(exc)})
            if self.archive is not None:
                # A failed measurement is a rejection class, not a score:
                # it is counted, never placed. (The never-a-number rule at
                # the archive boundary.)
                self._count("oracle_failed")
            return False
        except BudgetExhausted:
            return False
        self.population.append((candidate, value))
        self.population.sort(key=lambda pair: (-pair[1], pair[0].smiles))
        if self.archive is not None:
            # ONLY a successfully scored candidate reaches this line -- the
            # failure paths above returned already. This is the archive
            # boundary the acceptance criterion names: a candidate whose
            # oracle call failed or was unavailable has no score to place
            # and cannot get here.
            coords = descriptor_axes(candidate.smiles, self.archive.axes)
            if candidate.provenance == ("seed",):
                # Every successfully MEASURED seed, which is what the
                # field claims to count: counting it inside the placement
                # branch reported seeds_scored=0 for a run whose seed
                # measured fine but fell outside the grid.
                self._count("seed_scored")
            if coords is None:
                self._count("undescribable")
            elif self.archive.cell_of(coords) < 0:
                # Scored, but outside the map's grid: real, and not a cell's
                # -- counted run-wide so an empty cell's story stays honest.
                self._count("off_grid")
            else:
                self._count("scored")
                self.archive.add(candidate, coords, value)
        return True

    def _count(self, bucket: str, amount: int = 1) -> None:
        """One more proposal/rejection of class ``bucket`` (archive mode)."""
        self.rejection_counts[bucket] = (self.rejection_counts.get(bucket, 0)
                                         + amount)

    def _score_of(self, smiles: str) -> float | None:
        for candidate, value in self.population:
            if candidate.smiles == smiles:
                return value
        return None

    # -- the record ----------------------------------------------------
    def record(self) -> dict:
        best = self.population[0] if self.population else None
        # The parents the selector drew LAST, by its own account: which
        # molecules, what they scored, and the number it ranked them by.
        # Absent for a selector that keeps no such account (the tournament
        # selector reports its draws in the generations instead).
        parents = list(getattr(self.selector, "last_decision", []) or [])
        # What the calculation policy answered per molecule, read off the
        # wrapped oracle like property_name. An oracle with no policy keeps
        # this empty and the key stays out of the record: silence must not
        # read as admission.
        decisions = dict(getattr(self.oracle.oracle, "policy_decisions", {})
                         or {})
        source_provenance = {
            name: dict(provenance)
            for name, operator in self.operators.items()
            if (provenance := getattr(operator, "record_provenance", None))
        }
        # The guard, when the run was given a floor: read off the oracle the
        # wrapper holds, so the record cannot claim a guard the run did not
        # build.
        guard = (self.oracle.oracle
                 if isinstance(self.oracle.oracle, DomainGuardedOracle)
                 else None)
        # Only what THIS run measured: the oracle may be an instance a
        # previous run used (the registry holds instances too).
        measured_here = {key for call in self.oracle.calls
                         if (key := canonical(call.smiles)) is not None}
        ensemble = _ensemble_record(self.oracle.oracle, measured_here)
        out = {
            "schema_version": SCHEMA_VERSION,
            "seed": self.config.seed,
            "budget": self.config.budget,
            "budget_used": self.oracle.used,
            "budget_remaining": self.oracle.remaining,
            "stopped": self.stopped,
            "cache_hits": self.oracle.hits,
            "oracle": self.oracle.name,
            # Which property the score is a measurement OF, read off the
            # wrapped oracle. The evidence record derives the score from
            # this: a number alone does not say what was measured.
            "property_name": getattr(self.oracle.oracle, "property_name",
                                    None),
            # The domain guard: which quantity it measured, the floor the
            # caller set, and the value every ACCEPTED candidate passed at,
            # so a reported champion can state the gap it was accepted with.
            # The refusals are in "failures" with their numbers. Absent when
            # no floor was given -- never to be read as a guard that refused
            # nothing.
            **({"domain_guard": {"quantity": guard.quantity,
                                 "unit": guard.unit,
                                 "floor": guard.floor,
                                 "measured_with": GAP_ORACLE_NAME,
                                 "passed_at": dict(sorted(
                                     guard.passed.items()))}}
               if guard is not None else {}),
            # The conformer ensemble, when the run measured more than one
            # geometry per molecule: the settings, and per molecule how far
            # apart its conformers were. Absent for a single-conformer run,
            # whose records are unchanged.
            **({"conformer_ensemble": ensemble} if ensemble else {}),
            "selector": self.selector.name,
            "operators": self.operator_names,
            # WHICH data each source-backed operator drew from: the path,
            # the sha256 of the bytes it read at construction, and its own
            # filter settings. A record that names only "fragment:<path>"
            # cannot say which library a measured child came from once the
            # file has moved on. Absent for a run that drew only from
            # registered operators, so every existing record is unchanged.
            **({"sources": source_provenance} if source_provenance else {}),
            # The constraints every source-backed product passed. They are
            # patterns, not a file name, because the record must be able to
            # say what refused a molecule.
            **({"constraints": {"forbidden": list(self.config.forbidden),
                                "protected": list(self.config.protected)}}
               if (self.config.forbidden or self.config.protected) else {}),
            # What the calculation policy answered per molecule, when a
            # policy was given at all. Absent means nobody was asked, which
            # the evidence record must not read as admission.
            **({"policy_decisions": decisions} if decisions else {}),
            # The molecules the run started from, by identity: the evidence
            # record walks a candidate back to one of these instead of
            # reading the first "seed"-prefixed provenance it meets (a
            # descendant inherits that prefix, so the record named a child
            # as the run's seed).
            "seeds": list(self.config.seeds),
            "population_size": len(self.population),
            # How wide what the run produced actually is: the spread of the
            # surviving population, the spread of everything that was
            # scored, and the decision the selector made last. A record that
            # names only the best score cannot distinguish a search that
            # found one good family from one that found three.
            "diversity": {
                # Everything the oracle was asked about, and the best
                # population_size of them -- the window a campaign reports
                # from. The two differ: a run can score sixty molecules
                # across four scaffolds and have all eight of its best on
                # one of them, and the best score alone says neither.
                "scored": spread(sorted({call.smiles
                                         for call in self.oracle.calls})),
                "top": spread([candidate.smiles for candidate, _score
                               in self.population[
                                   :self.config.selectors_population]]),
                **({"parents": parents} if parents else {}),
            },
            "rejected_children": self.rejected_children,
            "generations": self.generations,
            "failures": self.failures,
            "oracle_calls": [call.as_dict() for call in self.oracle.calls],
            "best": ({"smiles": best[0].smiles, "score": best[1],
                      "provenance": list(best[0].provenance)}
                     if best else None),
        }
        if self.archive is None:
            # "ga" mode: the shipped record, byte for byte as before. The
            # archive section exists only where a map exists, so the
            # determinism of every existing run's bytes is untouched.
            return out
        rc = dict(self.rejection_counts)
        draws = sum(rc.get(k, 0) for k in
                    ("children", "duplicate", "operator_empty",
                     "invalid_product"))
        out.update({
            "mode": "archive",
            "proposal_counts": {"seeds_attempted": len(self.config.seeds),
                                "breeding_draws": draws},
            "rejection_counts": {k: rc[k] for k in sorted(rc)},
            "rejection_class_doc": {k: _REJECTION_CLASS_DOC[k]
                                    for k in sorted(rc)},
            "bookkeeping": {
                # Every breeding draw lands in exactly one bucket: children
                # (kept), duplicate, operator_empty, invalid_product. A
                # mismatch here would mean the counts a reader trusts for
                # "what was tried and rejected per cell" silently dropped
                # proposals, so the run states the identity as data.
                "draws_balanced": draws == self._draw_count,
                # Seeds that measured successfully, counted at placement by
                # provenance ("seed",) -- see _evaluate.
                "seeds_scored": rc.get("seed_scored", 0),
            },
            "occupancy": f"{self.archive.occupancy()[0]} / "
                         f"{self.archive.occupancy()[1]}",
            "top10_mean": (sum(self.archive.top_scores(10))
                           / min(10, len(self.archive.top_scores(10)))
                           if self.archive.top_scores(10) else None),
            "archive": self.archive.record(),
        })
        return out


def _operator_names() -> list[str]:
    from .registry import OPERATORS
    return list(OPERATORS)


def _fits(name: str) -> bool:
    """A crossover needs two parents; the run supplies exactly that many.

    Both shipped arities (1 and 2) fit; an operator wanting three is
    skipped rather than fed a short parent list, and the skip shows in the
    record's ``operators`` list.
    """
    from .registry import OPERATORS
    return getattr(OPERATORS[name], "arity", 1) <= 2


def run_record(record: dict, out_dir: Path) -> Path:
    """Write *record* as ``run.json`` under *out_dir*; return its path.

    Sorted keys and no timestamp: the same run twice is the same bytes.
    """
    out_dir.mkdir(parents=True, exist_ok=True)
    path = out_dir / "run.json"
    path.write_text(json.dumps(record, indent=2, sort_keys=True) + "\n",
                    encoding="utf-8")
    return path
