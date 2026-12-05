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
import random
from pathlib import Path

from . import operators as _operators  # registers the shipped operators
from . import selectors as _selectors  # registers the shipped selector
from .molecule import canonical
from .oracles import BudgetedOracle
from .registry import check_registrations, get_operator, get_oracle, get_selector
from .types import (
    BudgetExhausted,
    Candidate,
    OracleFailure,
    Scored,
)

__all__ = ["Run", "RunConfig", "run_record"]

SCHEMA_VERSION = 1

# Every registering module above has now been imported, so this is the first
# point where the check sees the finished stores. A guard that nothing runs is
# what the base had; this one refuses a mis-named registration at import.
check_registrations()


class RunConfig:
    """What one run is asked to do. Plain data, no behaviour."""

    __slots__ = ("seed", "budget", "oracle", "selectors_population",
                 "parents_per_generation", "breed_retries", "seeds")

    def __init__(self, *, seed: int, budget: int, oracle: str,
                 seeds: list[str], population: int = 8,
                 parents_per_generation: int | None = None,
                 breed_retries: int = 3) -> None:
        self.seed = int(seed)
        self.budget = int(budget)
        self.oracle = oracle
        self.seeds = list(seeds)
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
        self.oracle = BudgetedOracle(get_oracle(config.oracle),
                                     config.budget)
        self.selector = get_selector("tournament")
        # Sorted, so the operator that runs is a function of the seed and
        # the names, never of import order.
        self.operator_names = sorted(
            name for name in _operator_names() if _fits(name)
        )
        self.population: list[Scored] = []
        self.generations: list[dict] = []
        self.failures: list[dict] = []
        self.rejected_children = 0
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
        self._seed_population()
        index = 0
        while not self.oracle.exhausted:
            children, proposed, attempts = self._breed_with_retries()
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
            record = self._score_generation(index, children, proposed)
            record["retries_used"] = attempts - 1
            self.generations.append(record)
            index += 1
        else:
            # The while condition ended it: the budget, not the operators.
            self.stopped = "budget_exhausted"
        return self.record()

    def _breed_with_retries(self) -> tuple[list[Candidate], int, int]:
        """Breed, re-drawing parents while the proposal comes back empty.

        Returns the valid children, the raw product count, and how many
        attempts it took (1 when the first draw bred something). Nothing is
        appended to the population here, so a failed attempt costs no budget.
        """
        proposed = 0
        attempts = 0
        limit = max(1, self.config.breed_retries)
        while attempts < limit:
            attempts += 1
            children, this_round = self._breed()
            proposed += this_round
            if children:
                return children, proposed, attempts
        return [], proposed, attempts

    def _seed_population(self) -> None:
        for smiles in self.config.seeds:
            canon = canonical(smiles)
            if canon is None:
                self.failures.append({
                    "smiles": smiles, "stage": "seed",
                    "reason": "not a molecule"})
                continue
            self._evaluate(Candidate(canon, ("seed",)))

    def _breed(self) -> tuple[list[Candidate], int]:
        """Propose offspring from the current population.

        Returns the valid children and how many raw products the operators
        produced. Children are de-duplicated against each other and against
        every candidate already scored, so the population cannot fill with
        copies of one molecule.
        """
        if not self.population:
            return [], 0
        # Two different numbers, which the base conflated: how many parents a
        # generation selects, and how many proposals it attempts.
        # ``parents_per_generation`` had no reader before this.
        wanted_parents = max(2, self.config.parents_per_generation)
        parents = self.selector.select(
            self.population, wanted_parents, self.rng)
        known = {candidate.smiles for candidate, _ in self.population}
        children: list[Candidate] = []
        proposed = 0
        for _ in range(self.config.selectors_population):
            name = self.operator_names[self.rng.randrange(
                len(self.operator_names))]
            operator = get_operator(name)
            choice = [parents[self.rng.randrange(len(parents))]
                      for _ in range(getattr(operator, "arity", 1))]
            outcome = operator.apply(choice, self.rng)
            proposed += outcome.raw or 0
            if not outcome.candidates:
                self.rejected_children += 1
                if outcome.reason:
                    self.failures.append({
                        "operator": name, "stage": "operator",
                        "reason": outcome.reason})
                continue
            pick = outcome.candidates[self.rng.randrange(
                len(outcome.candidates))]
            if pick.smiles in known:
                continue
            known.add(pick.smiles)
            children.append(pick)
        return children, proposed

    def _score_generation(self, index: int, children: list[Candidate],
                          proposed: int) -> dict:
        scored: list[dict] = []
        calls_before = self.oracle.used
        for child in children:
            if self.oracle.exhausted:
                break
            if self._evaluate(child):
                scored.append({
                    "smiles": child.smiles,
                    "provenance": list(child.provenance),
                    "score": self._score_of(child.smiles),
                })
        self.population.sort(key=lambda pair: (-pair[1], pair[0].smiles))
        best = self.population[0] if self.population else None
        return {
            "index": index,
            "children_proposed": proposed,
            "children_valid": len(children),
            "oracle_calls_in_generation": self.oracle.used - calls_before,
            "scored": scored,
            "best_smiles": best[0].smiles if best else "",
            "best_score": best[1] if best else None,
        }

    def _evaluate(self, candidate: Candidate) -> bool:
        """Score *candidate* into the population. False when it failed."""
        if self.oracle.exhausted:
            return False
        try:
            value = self.oracle.score(candidate)
        except OracleFailure as exc:
            self.failures.append({
                "smiles": candidate.smiles, "stage": "oracle",
                "reason": str(exc)})
            return False
        except BudgetExhausted:
            return False
        self.population.append((candidate, value))
        self.population.sort(key=lambda pair: (-pair[1], pair[0].smiles))
        return True

    def _score_of(self, smiles: str) -> float | None:
        for candidate, value in self.population:
            if candidate.smiles == smiles:
                return value
        return None

    # -- the record ----------------------------------------------------
    def record(self) -> dict:
        best = self.population[0] if self.population else None
        return {
            "schema_version": SCHEMA_VERSION,
            "seed": self.config.seed,
            "budget": self.config.budget,
            "budget_used": self.oracle.used,
            "budget_remaining": self.oracle.remaining,
            "stopped": self.stopped,
            "cache_hits": self.oracle.hits,
            "oracle": self.oracle.name,
            "selector": self.selector.name,
            "operators": self.operator_names,
            "population_size": len(self.population),
            "rejected_children": self.rejected_children,
            "generations": self.generations,
            "failures": self.failures,
            "oracle_calls": [call.as_dict() for call in self.oracle.calls],
            "best": ({"smiles": best[0].smiles, "score": best[1],
                      "provenance": list(best[0].provenance)}
                     if best else None),
        }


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
