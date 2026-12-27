"""ChemDarwin's benchmark seam: compare two search strategies at equal budget.

The question this answers is the only honest one you can ask before claiming a
search works: *at the same number of expensive evaluations, does strategy A
find better candidates than strategy B, on the same seeds?*  It is a SEAM --
the built-in strategy pair is deliberately trivial -- so another team can drop
its own strategy in and get a comparable record out.

WHAT IS FIXED AND WHAT IS EXTENSIBLE
------------------------------------
Fixed, because a record that varies these cannot be compared to another:
the budget is spent by the DRIVER (:func:`run_arm`), never by the strategy;
the seeds are a declared list; the metric definitions live here and nowhere
else.

Extensible, because the colleague's swarm brings these:
the strategy (:class:`Strategy` -- ``initial()`` and ``mutate()``), and the
benchmark problem (:class:`Problem` -- ``evaluate()`` and a name).  Subclass or
pass instances; no registration step, no import of this module into the
strategy.

THE TWO METRICS, AS PMO REPORTS THEM
------------------------------------
``best_of_run``  the best value the arm saw in its whole budget.
``top10_mean``   the mean of the arm's ten best distinct candidates, each at its best value.

Both are needed because they answer different questions: best-of-run says what
the arm could reach at all, and top-10 mean says whether it got there once by
luck or kept finding good candidates.  An arm that reports only the first looks
identical to one that spent its budget on a single lucky draw.

``top10_mean`` is ``None`` -- never 0.0, never a silently smaller mean -- when
the arm saw fewer than ten distinct values in its budget.  A mean of three
values is not a top-10 mean, and reporting it as one is how a 30-evaluation run
gets compared against a 5000-evaluation one.

DETERMINISM
-----------
Every random draw comes from a ``random.Random`` built from the (problem, seed)
pair and threaded through the existing records, never from the module-level
``random``.  Two arms of a comparison therefore share their seed value but not
their draws, and a re-run reproduces a row exactly.  A benchmark whose result
cannot be reproduced measures the machine it ran on.
"""

from __future__ import annotations

import random
from dataclasses import dataclass, field
from typing import Any, Optional, Protocol, Sequence

__all__ = [
    "BenchmarkRecord",
    "BenchmarkReport",
    "EvaluationFailed",
    "GaStrategy",
    "Onemax",
    "Problem",
    "RandomMutationStrategy",
    "Strategy",
    "format_report",
    "run_arm",
    "run_benchmark",
]


class EvaluationFailed(RuntimeError):
    """A measurement that was attempted and produced no number.

    ``Problem.evaluate`` is the unit of budget, so an evaluation that fails
    has ALREADY consumed its charge: the meter counts the call before the
    problem sees it, and a failed launch must not be free.  A strategy that
    raises this instead of returning a float says "this candidate was not
    measured" -- the driver then counts it (``n_failed_evaluations``) and
    never lets a missing number into the arm's ranking.  That mirrors the
    rule the search package already holds in
    :class:`delfin.chemdarwin.types.OracleFailure`: a candidate that was
    not measured must never be scored, and a bad measurement is not the
    same as a bad candidate.
    """

#: How many of an arm's best values ``top10_mean`` averages.  Named rather than
#: written as a literal so a reader of a record can state the window.
TOP_N = 10


# ---------------------------------------------------------------------------
# the extensible halves
# ---------------------------------------------------------------------------

class Problem(Protocol):
    """A candidate space with a scalar fitness (higher is better).

    ``evaluate`` is the expensive call and the unit of budget: the driver
    counts one evaluation per call, so a strategy cannot buy more search by
    evaluating more candidates inside its own steps.
    """

    name: str

    def initial(self, rng: random.Random) -> Any:
        """One starting candidate.  Called once per arm."""
        ...

    def evaluate(self, candidate: Any) -> float:
        """Fitness of one candidate.  Higher is better."""
        ...


class Strategy(Protocol):
    """A search step: propose one new candidate next to the current one.

    The contract is deliberately narrow -- one parent in, one child out -- so
    the driver owns the budget, the record and the comparison, and a strategy
    cannot change them.
    """

    name: str

    def mutate(self, parent: Any, *, rng: random.Random,
               problem: Problem) -> Any:
        """Propose a candidate derived from *parent*."""
        ...

    # OPTIONAL: ``begin_arm(self) -> None``.  The driver calls it once before
    # each (strategy, seed) arm if the strategy defines it, and a strategy that
    # carries state across mutate() calls MUST define it to clear that state.
    # Without it, seed 5's row would depend on whether seeds 1-4 ran first in
    # the same process, and a single-seed re-run would not reproduce the row a
    # full sweep recorded.  A stateless strategy omits it.

    # OPTIONAL: ``observe(self, candidate, fitness) -> None``.  The driver calls
    # it with every candidate it has just PAID to measure, so a strategy that
    # needs fitness values (selection, elitism) reads them from here instead of
    # calling ``problem.evaluate`` itself.  That distinction is what keeps the
    # budget honest: a call inside a strategy is charged to the same meter as
    # the driver's own, so a strategy that re-measures its own population is
    # spending the budget it was given on bookkeeping rather than on search.


# ---------------------------------------------------------------------------
# the built-in problem: OneMax
# ---------------------------------------------------------------------------

class Onemax:
    """The textbook GA benchmark: maximise the number of 1 bits.

    Chosen because its optimum is KNOWN (all ones) and it has no chemistry
    in it at all.  The benchmark seam exists to compare SEARCH STRATEGIES, and
    a problem whose answer is analytic keeps the comparison from depending on
    a method, a basis set or a host's installed binaries.
    """

    name = "onemax"

    def __init__(self, length: int = 20) -> None:
        if length < 1:
            raise ValueError("length must be at least 1")
        self.length = int(length)

    def initial(self, rng: random.Random) -> tuple[int, ...]:
        return tuple(rng.randint(0, 1) for _ in range(self.length))

    def evaluate(self, candidate: Sequence[int]) -> float:
        return float(sum(1 for bit in candidate if bit))


# ---------------------------------------------------------------------------
# the two built-in strategies
# ---------------------------------------------------------------------------

class RandomMutationStrategy:
    """The baseline: flip one random bit of the current best.

    This is the control arm of the comparison, not a straw man.  A hill-climb
    with a single-bit neighbourhood is what a chemist does by hand on a
    substituent list, and it is what GA has to beat before claiming anything.
    """

    name = "random_mutation"

    def mutate(self, parent: Sequence[int], *, rng: random.Random,
               problem: Problem) -> tuple[int, ...]:
        child = list(parent)
        i = rng.randrange(len(child))
        child[i] = 1 - child[i]
        return tuple(child)


class GaStrategy:
    """A small population GA: tournament selection, uniform crossover, mutation.

    Implemented from the published description of a steady-state generational
    GA (Jensen, *Chem. Sci.* 2019, **10**, 3567, which is ChemDarwin's own
    reference for driving structure enumeration this way) rather than from the
    reference implementation.  The licence of ``jensengroup/GB_GA`` was read
    on 2026-12-21 and is MIT (docs/design/chemdarwin-licence-audit.md), so
    using it was permitted; this implementation stays because it is the one
    that was measured, not because the licence forbids the other.

    The population lives on the driver's single ``current`` candidate: this
    strategy keeps a small pool internally and hands back the best child it
    produced.  That keeps the :class:`Strategy` contract at one-parent-in,
    one-child-out while still doing real crossover.

    The pool carries NO measurements of its own.  It records fitness through
    :meth:`observe`, which the driver calls with what it has already paid for;
    sorting the population therefore costs nothing.  Calling ``problem.evaluate``
    to rank the pool would charge the search budget for bookkeeping -- measured,
    that is what made the arm spend its budget on sorting and stop improving.
    """

    name = "ga"

    def __init__(self, population: int = 8, tournament: int = 3,
                 crossover_rate: float = 0.6, mutation_rate: float = 0.05) -> None:
        if population < 2:
            raise ValueError("population must be at least 2")
        self.population = int(population)
        self.tournament = int(tournament)
        self.crossover_rate = float(crossover_rate)
        self.mutation_rate = float(mutation_rate)
        self._pool: list[tuple[int, ...]] = []
        self._fitness: dict[tuple[int, ...], float] = {}

    def begin_arm(self) -> None:
        """Drop the population between arms.

        The pool is per-arm state.  Carrying it into the next seed would make
        that seed's row depend on the previous seed having run, and the record
        says one row per (strategy, seed) that a re-run reproduces.
        """
        self._pool = []
        self._fitness = {}

    def observe(self, candidate: Sequence[int], fitness: float) -> None:
        """Record a fitness the driver measured, and keep the elite in the pool.

        The parent the driver hands to :meth:`mutate` is the best candidate it
        has seen, so admitting it on every call keeps the search elitist -- a GA
        whose population drifted away from the driver's best would be competing
        under a handicap no published GA has.
        """
        key = tuple(candidate)
        self._fitness[key] = float(fitness)
        if key not in self._pool:
            self._pool.append(key)
        self._trim()

    def _trim(self) -> None:
        """Keep the best ``population`` members, by fitness already paid for."""
        if len(self._pool) <= self.population:
            return
        self._pool.sort(key=lambda c: self._fitness.get(c, float("-inf")),
                        reverse=True)
        del self._pool[self.population:]

    def mutate(self, parent: Sequence[int], *, rng: random.Random,
               problem: Problem) -> tuple[int, ...]:
        """One offspring, chosen by tournament selection over the population.

        The population holds only candidates whose fitness the driver has
        PAID for (see :meth:`observe`), so a tournament compares numbers and
        not placeholders.  Measured: it used to be filled up to
        ``population`` with copies of the parent carrying an unknown
        fitness, and because every unknown ranked ``-inf``, ``max`` over a
        tournament of unknowns returned the FIRST draw -- selection by draw
        order rather than by fitness, for as long as the unpriced copies
        outnumbered the measured candidates.  A candidate the arm has not
        bought is a proposal, and a proposal is not a parent.
        """

        def score(candidate: tuple[int, ...]) -> float:
            return self._fitness[candidate]

        def tournament() -> tuple[int, ...]:
            if not self._pool:
                return tuple(parent)
            picks = [rng.choice(self._pool) for _ in range(self.tournament)]
            return max(picks, key=score)

        a, b = tournament(), tournament()
        if rng.random() < self.crossover_rate:
            child = [a[i] if rng.random() < 0.5 else b[i] for i in range(len(a))]
        else:
            child = list(a)
        for i in range(len(child)):
            if rng.random() < self.mutation_rate:
                child[i] = 1 - child[i]

        child_t = tuple(child)
        # Steady state: the child enters the pool; only a measured fitness can
        # push a member out, so an unpriced child never evicts the elite.
        self._pool.append(child_t)
        self._trim()
        return child_t


# ---------------------------------------------------------------------------
# the record
# ---------------------------------------------------------------------------

@dataclass
class BenchmarkRecord:
    """One arm's result on one seed.  Every field is what a reader needs to
    decide whether two records may be compared at all."""

    problem: str
    strategy: str
    seed: int
    budget: int
    best_of_run: float
    top10_mean: Optional[float]
    n_distinct: int
    #: Evaluations a strategy ATTEMPTED after the budget ran out.  Zero for an
    #: arm that respected it; non-zero means the comparison includes an arm that
    #: tried to buy more search than it was given, and the reader can see it.
    over_budget_calls: int = 0
    #: Evaluations that were attempted, PAID for, and produced no number
    #: (:class:`EvaluationFailed`).  A failed launch consumes budget; this is
    #: the count that proves it did.
    n_failed_evaluations: int = 0
    #: Physical measurements the problem actually performed, when the problem
    #: can say (a problem with an internal cache can).  ``budget``/``uses``
    #: count LOGICAL evaluations -- a cache hit is charged the same logical
    #: evaluation in every arm -- so two arms with equal logical spend may
    #: still differ in physical work, and this field reports that separately
    #: instead of hiding it in the equal-budget proof.  ``None`` when the
    #: problem has no such count.
    physical_evaluations: Optional[int] = None
    #: Descriptor computations charged to the problem (the QED runs its
    #: measurements caused), when the problem can say.  Neither this nor
    #: ``physical_evaluations`` bounds the other -- an unparseable SMILES
    #: measures without computing, the archive computes without a
    #: measurement of its own -- so both are reported and neither stands
    #: in for the other.  ``None`` when the problem has no such count.
    descriptor_computations: Optional[int] = None

    def as_dict(self) -> dict[str, Any]:
        return {
            "problem": self.problem,
            "strategy": self.strategy,
            "seed": self.seed,
            "budget": self.budget,
            "best_of_run": self.best_of_run,
            "top10_mean": self.top10_mean,
            "n_distinct": self.n_distinct,
            "over_budget_calls": self.over_budget_calls,
            "n_failed_evaluations": self.n_failed_evaluations,
            "physical_evaluations": self.physical_evaluations,
            "descriptor_computations": self.descriptor_computations,
        }


@dataclass
class BenchmarkReport:
    """Every record of one comparison, plus the arm order actually run."""

    problem: str
    budget: int
    seeds: Sequence[int]
    records: list[BenchmarkRecord] = field(default_factory=list)

    def rows_for(self, strategy: str) -> list[BenchmarkRecord]:
        return [r for r in self.records if r.strategy == strategy]

    def best_of_run_mean(self, strategy: str) -> Optional[float]:
        rows = self.rows_for(strategy)
        if not rows:
            return None
        return sum(r.best_of_run for r in rows) / len(rows)

    def top10_mean(self, strategy: str) -> Optional[float]:
        """Mean of the per-seed top-10 means that exist.

        ``None`` when no row had ten distinct values, rather than a mean over a
        subset printed as if it covered the run.
        """
        values = [r.top10_mean for r in self.rows_for(strategy) if r.top10_mean is not None]
        if not values:
            return None
        return sum(values) / len(values)


# ---------------------------------------------------------------------------
# the budget: one meter, shared by the driver and whatever the strategy evaluates
# ---------------------------------------------------------------------------

class BudgetExhausted(Exception):
    """Raised by :class:`MeteredProblem` when a strategy evaluates past the budget.

    Not an error in the benchmark: the arm overspent its budget, which is a
    property of the strategy and is recorded (``over_budget_calls``) rather than
    silently tolerated or turned into a crash of the whole sweep.
    """


class MeteredProblem:
    """A problem whose ``evaluate`` spends from a shared budget.

    WHY THIS EXISTS
    ---------------
    The ``Problem`` contract says one ``evaluate`` call is the unit of budget,
    so a strategy "cannot buy more search by evaluating more candidates inside
    its own steps".  That was FALSE until this class existed: the driver counted
    its own loop iterations and nothing counted what a strategy called
    internally.  MEASURED, before the fix, by running each arm with its
    ``evaluate`` wrapped in a counter: the random arm called ``evaluate`` 200
    times for a declared budget of 200, and the GA arm called it **3185**
    times -- 16x the budget it was credited with.  The comparison was not at
    equal budget at all.

    So the budget is not a counter in the driver any more; it is a meter every
    evaluation passes through, whichever code asks for it.  ``uses`` is charged
    per call and stops spending once ``budget`` is reached, so a strategy that
    evaluates internally pays for it from the same 200 as one that does not.

    Every call is charged, repeated candidates included.  A cache hit being free
    would let an arm that keeps re-proposing the same candidate never spend its
    budget, and the driver's loop would then have no reason to end -- it hung
    when this class first let hits through unmetered.  A strategy that wants to
    avoid re-measuring keeps its own cache (the built-in GA does), which is the
    cheaper place for it.  ``over_budget_calls`` counts the calls refused after
    the budget ran out, so an arm that tries to overspend is visible in its
    record instead of quietly favoured.
    """

    def __init__(self, inner: Problem, budget: int) -> None:
        self._inner = inner
        self.budget = int(budget)
        self.uses = 0
        self.over_budget_calls = 0
        #: name is forwarded so a record built from a meter names the right problem
        self.name = inner.name

    def initial(self, rng: random.Random) -> Any:
        return self._inner.initial(rng)

    def evaluate(self, candidate: Any) -> float:
        if self.uses >= self.budget:
            self.over_budget_calls += 1
            raise BudgetExhausted(
                f"budget of {self.budget} evaluations exhausted; "
                f"this is call {self.over_budget_calls} past it"
            )
        self.uses += 1
        return float(self._inner.evaluate(candidate))


def _candidate_key(candidate: Any) -> Any:
    """A hashable identity for a candidate, for the driver's ``seen`` set."""
    try:
        hash(candidate)
    except TypeError:
        try:
            return tuple(candidate)
        except TypeError:
            return repr(candidate)
    return candidate


# ---------------------------------------------------------------------------
# the driver: it owns the budget
# ---------------------------------------------------------------------------

def run_arm(problem: Problem, strategy: Strategy, *, budget: int,
            seed: int) -> BenchmarkRecord:
    """Spend at most *budget* evaluations on one arm and record what it found.

    The budget is enforced by a :class:`MeteredProblem` wrapped around *problem*
    and handed to the strategy, so an evaluation the strategy performs itself is
    paid for from the same budget as the driver's own.  An arm that evaluates
    past it is stopped and the refusal is recorded, never silently allowed.
    """
    if budget < 1:
        raise ValueError("budget must be at least 1")

    rng = random.Random(seed)
    # A strategy that keeps state between mutate() calls gets told the arm is
    # starting, so its state is per-arm and not per-process (see Strategy).
    begin = getattr(strategy, "begin_arm", None)
    if callable(begin):
        begin()

    meter = MeteredProblem(problem, budget)
    # A strategy that ranks its own population reads the fitness from here
    # instead of paying to measure it again (see Strategy.observe).
    observe = getattr(strategy, "observe", None)

    current = meter.initial(rng)
    # The starting candidate is measured through the same meter.  If THAT
    # raises EvaluationFailed the arm has no starting point at all, which is
    # a broken apparatus, not an arm result: the exception propagates rather
    # than a record that would report a best value it never saw.
    current_fit = meter.evaluate(current)
    if callable(observe):
        observe(current, current_fit)

    seen: set[Any] = {_candidate_key(current)}
    values: list[float] = [current_fit]
    # The best value each DISTINCT candidate reached (fitness can be noisy).
    best_by_candidate: dict[Any, float] = {_candidate_key(current): current_fit}
    n_failed = 0

    exhausted = False
    while meter.uses < meter.budget and not exhausted:
        # What the meter had already charged before this proposal: a
        # strategy that measures THROUGH the meter while proposing has paid
        # for its failed attempt already, and charging it again spent one
        # call more than the budget allows (measured: over_budget_calls=1
        # for a strategy that never exceeded it).
        uses_before = meter.uses
        try:
            candidate = strategy.mutate(current, rng=rng, problem=meter)
        except BudgetExhausted:
            # The strategy asked for more than the arm may spend while building
            # its proposal; the arm ends here with what it already found.
            exhausted = True
            break
        except EvaluationFailed:
            # The strategy could not PROPOSE a candidate (its own operator
            # produced nothing measurable).  The attempt still has to cost
            # the arm something: without a charge an arm that can never
            # propose would spin this loop forever AND underspend its
            # budget, breaking the equal-spend proof.  So it re-measures
            # its incumbent -- a real meter charge; the value belongs to a
            # candidate already in the bookkeeping, so best_of_run and the
            # top-10 cannot move, only the spend, which is exactly what the
            # equal-spend rule reads.  (The evaluate() failure path below
            # needs no such charge: the meter counted that call already.)
            n_failed += 1
            if meter.uses == uses_before:
                # Nothing was charged while proposing, so the attempt is
                # still unpaid: re-measure the incumbent.
                try:
                    meter.evaluate(current)
                except BudgetExhausted:
                    exhausted = True
                    break
            continue
        try:
            fitness = meter.evaluate(candidate)
        except BudgetExhausted:
            exhausted = True
            break
        except EvaluationFailed:
            # The launch was attempted and PAID for; it answered with no
            # number.  The charge stays spent (that is the point: a failed
            # launch consumes budget), the candidate is never ranked, and the
            # failure is counted so a reader can tell an arm that searched a
            # hard region from one that merely scored badly.
            n_failed += 1
            continue
        if callable(observe):
            observe(candidate, fitness)
        values.append(fitness)
        ckey = _candidate_key(candidate)
        seen.add(ckey)
        if fitness > best_by_candidate.get(ckey, float("-inf")):
            best_by_candidate[ckey] = fitness
        # elitist: the arm keeps the best it has seen, which both built-in
        # strategies then work from
        if fitness > current_fit:
            current, current_fit = candidate, fitness

    best = max(values)
    distinct = len(seen)
    # Distinct CANDIDATES, each at its best value -- the PMO top-10 metric.
    # Not evaluations: re-evaluating one candidate ten times found one good
    # candidate. And not distinct VALUES: on an integer objective many
    # candidates share a value, and averaging the ten best distinct values
    # collapsed every arm that reached the optimum of onemax L=20 to
    # mean(20..11) = 15.5, whatever it had found. Whether ten distinct
    # candidates exist decides if the mean exists at all.
    distinct_values = sorted(best_by_candidate.values(), reverse=True)
    if len(distinct_values) >= TOP_N:
        top10 = sum(distinct_values[:TOP_N]) / TOP_N
    else:
        top10 = None

    # Physical work: the meter cannot know it, but a problem with an
    # internal cache can count its real measurements.  Read defensively:
    # an attribute that is not a plain int (a property that raised, a
    # float) is reported as "unknown" rather than trusted into a record.
    physical_raw = getattr(problem, "physical_evaluations", None)
    physical = int(physical_raw) if isinstance(physical_raw, int) else None
    descriptors_raw = getattr(problem, "descriptor_computations", None)
    descriptors = (int(descriptors_raw)
                   if isinstance(descriptors_raw, int) else None)

    return BenchmarkRecord(
        problem=problem.name,
        strategy=strategy.name,
        seed=seed,
        # Evaluations actually MEASURED, from the one meter that charges them.
        # This used to be the driver's own iteration count, which understated
        # the GA's real spend by 16x (3185 against a declared 200).
        budget=int(meter.uses),
        best_of_run=best,
        top10_mean=top10,
        n_distinct=distinct,
        over_budget_calls=int(meter.over_budget_calls),
        n_failed_evaluations=int(n_failed),
        physical_evaluations=physical,
        descriptor_computations=descriptors,
    )


def run_benchmark(
    *,
    budget: int = 200,
    seeds: Sequence[int] = (1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12),
    problem: Optional[Problem] = None,
    strategies: Optional[Sequence[Strategy]] = None,
) -> BenchmarkReport:
    """Run every strategy on every seed at the same budget.

    Args:
        budget: evaluations per (arm, seed).  Identical for every arm.
        seeds: the declared seed list.  Recorded in the report so two records
            can be checked for comparability before their numbers are compared.
        problem: defaults to the built-in :class:`Onemax`.
        strategies: defaults to the built-in GA-vs-random pair.

    Returns:
        A :class:`BenchmarkReport` holding one record per (strategy, seed).
    """
    problem = problem or Onemax()
    if strategies is None:
        strategies = (RandomMutationStrategy(), GaStrategy())
    seeds = tuple(int(s) for s in seeds)

    report = BenchmarkReport(problem=problem.name, budget=int(budget), seeds=seeds)
    for strategy in strategies:
        for seed in seeds:
            report.records.append(
                run_arm(problem, strategy, budget=budget, seed=seed))
    return report


# ---------------------------------------------------------------------------
# rendering
# ---------------------------------------------------------------------------

def _fmt(value: Optional[float]) -> str:
    return "n/a" if value is None else f"{value:.3f}"


def format_report(report: BenchmarkReport) -> str:
    """One line per (strategy, seed), then a summary per strategy.

    Every seed is printed.  A "top 5 of 12" display would let a run that
    dropped seven seeds read as the whole comparison.
    """
    lines: list[str] = [
        f"ChemDarwin benchmark: {report.problem}",
        f"budget {report.budget} evaluations per arm per seed; "
        f"seeds {list(report.seeds)}",
        "",
        f"{'strategy':<18}{'seed':>6}{'budget':>8}{'best_of_run':>14}"
        f"{'top10_mean':>13}{'n_distinct':>12}",
    ]
    strategies: list[str] = []
    for record in report.records:
        if record.strategy not in strategies:
            strategies.append(record.strategy)
        lines.append(
            f"{record.strategy:<18}{record.seed:>6}{record.budget:>8}"
            f"{record.best_of_run:>14.3f}{_fmt(record.top10_mean):>13}"
            f"{record.n_distinct:>12}"
        )

    lines.append("")
    lines.append(f"{'summary':<18}{'n_rows':>8}{'best_of_run_mean':>18}"
                 f"{'top10_mean':>13}")
    for name in strategies:
        rows = report.rows_for(name)
        lines.append(
            f"{name:<18}{len(rows):>8}"
            f"{_fmt(report.best_of_run_mean(name)):>18}"
            f"{_fmt(report.top10_mean(name)):>13}"
        )
    return "\n".join(lines)
