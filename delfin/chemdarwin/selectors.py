"""Selectors: which scored candidates become the next parents.

Four, and the difference between them is what a run is allowed to forget:

``tournament``
    the best of k drawn at random. Selection pressure is explicit and reads
    in a run record: a reviewer can see which candidate won which
    tournament. The default, and the one every existing run used.
``novelty``
    the most novel candidates, measured against every molecule the selector
    has been shown -- novelty search (Lehman and Stanley 2011) with the
    property left out of the decision entirely. It is the control arm: a run
    that ignores its objective says how much of the search the objective was
    really doing.
``quality+novelty``
    a weighted sum of the two, each normalised within the generation. The
    usual compromise in molecular design, and the one a campaign uses: the
    property still decides, but a candidate that is merely the nth variation
    on the incumbent no longer outranks a different answer of similar worth.
``maxmin``
    the best candidate, then the picks furthest from what is already picked
    (Ashton et al. 2002). Quality enters once, as the starting point; the
    rest of the parent set is chosen for spread.

Elitism is a property of the run (the best candidate is always carried over),
not of a selector, so a contributed selector cannot accidentally drop the
incumbent -- including the three here, which may hand back parents that are
all worse than the incumbent and still not lose it.

Every selector here keeps its last decision in ``last_decision``: per parent,
the molecule, its score and the number the selector ranked it by. The run
record carries that list, so "why these parents" is answerable from the
record instead of from a rerun.
"""

from __future__ import annotations

import math
import random
from typing import Sequence

from .novelty import DEFAULT_NEIGHBOURS, maxmin_order, novelty
from .registry import register_selector
from .types import Candidate, Scored

__all__ = [
    "MaxMinSelector",
    "NoveltySelector",
    "QualityNoveltySelector",
    "TournamentSelector",
]


def _normalised(values: Sequence[float]) -> list[float]:
    """Each value on 0..1 within the set; all equal answers all 1.0.

    Within the GENERATION, not against a fixed range: the oracles report in
    their own units (beta in 1e-30 esu, QED on 0..1), and a weighted sum of
    a raw beta and a distance on 0..1 would be a sum of beta alone.

    Both axes go through here, quality and novelty. Novelty already lives
    on 0..1, but its SPREAD within a generation is narrow -- measured on a
    three-molecule population, 0.72 to 1.0 -- so leaving it raw silently
    shrank the weight it was given: at 0.7 the answer was still the best
    scorer where a normalised pair of axes answers the novel one.

    An unrepresentable span falls back to the RANK. Three finite scores
    (-1e308, 0, 1e308) all pass an oracle's finite check and their
    difference does not: the subtraction overflowed to infinity, the
    division answered NaN, and a NaN in the sort key made the ORDER of the
    population decide the winner.
    """
    numbers = [float(value) for value in values]
    if not numbers:
        return []
    low, high = min(numbers), max(numbers)
    span = high - low
    if not math.isfinite(span) or span <= 0.0:
        if not math.isfinite(span):
            order = sorted(set(numbers))
            if len(order) > 1:
                last = len(order) - 1
                return [order.index(value) / last for value in numbers]
        return [1.0 for _ in numbers]
    return [(value - low) / span for value in numbers]


@register_selector
class TournamentSelector:
    """Pick each parent as the best of ``k`` candidates drawn at random.

    Input: the scored population, how many parents are wanted, the RNG.
    Output: at most that many candidates, in draw order. Every draw comes
    from the RNG handed in, so a seeded run reproduces the selection
    exactly; the population is walked in its given order, never through a
    set, so nothing depends on hash order.
    """

    name = "tournament"
    k = 3

    def __init__(self, k: int | None = None) -> None:
        if k is not None:
            self.k = int(k)

    def select(self, scored: Sequence[Scored], n: int,
               rng: random.Random) -> list[Candidate]:
        if not scored or n <= 0:
            return []
        picks: list[Candidate] = []
        for _ in range(n):
            contenders = [scored[rng.randrange(len(scored))]
                          for _ in range(max(1, self.k))]
            best = max(contenders, key=lambda pair: pair[1])
            picks.append(best[0])
        return picks


class _Remembering:
    """Shared: the molecules this selector has been shown, in first order.

    The archive of novelty search. It is the SELECTOR's memory, not the
    run's: a run that swaps selectors mid-flight gets the new one's own
    view, and a selector reused across two runs reports what it saw in both
    -- which is why the run builds one per run.
    """

    def __init__(self, neighbours: int | None = None) -> None:
        # "is None", not truthiness: zero neighbours is a mistake worth a
        # refusal, and ``if neighbours`` turned it into the default of five
        # without a word.
        self.neighbours = (DEFAULT_NEIGHBOURS if neighbours is None
                           else int(neighbours))
        if self.neighbours < 1:
            raise ValueError(
                f"the neighbour count must be at least 1 "
                f"(got {self.neighbours})")
        self.seen: list[str] = []
        self.last_decision: list[dict] = []

    def reset(self) -> None:
        """Forget the archive and the last decision. Called once per run.

        A registry that holds an INSTANCE hands the same object to every
        run, and the run used it as it was: a second run whose budget was
        spent before it selected anything published the first run's parents
        as its own -- benzene named as a selected parent in a record whose
        only oracle call was ethanol -- and ranked its first generation
        against a history it never had.
        """
        self.seen = []
        self.last_decision = []

    def _remember(self, scored: Sequence[Scored]) -> None:
        known = set(self.seen)
        for candidate, _score in scored:
            if candidate.smiles not in known:
                known.add(candidate.smiles)
                self.seen.append(candidate.smiles)

    def _novelties(self, scored: Sequence[Scored]) -> list[float]:
        return [novelty(candidate.smiles, self.seen, self.neighbours)
                for candidate, _score in scored]


@register_selector
class NoveltySelector(_Remembering):
    """Pick the most novel candidates; the score decides ties only.

    Input: the scored population, how many parents are wanted, the RNG (not
    drawn from -- this selector is deterministic, and saying so is better
    than taking a draw nobody reads). Output: at most that many candidates,
    most novel first.

    Ties are broken by the molecule itself and by nothing else: with the
    score in the tie-break, this arm answered differently under two
    objectives, which is exactly what it exists not to do.
    """

    name = "novelty"

    def select(self, scored: Sequence[Scored], n: int,
               rng: random.Random) -> list[Candidate]:
        if not scored or n <= 0:
            self.last_decision = []
            return []
        self._remember(scored)
        novelties = self._novelties(scored)
        # The score is NOT in the key, not even as a tie-break: it was, and
        # that made the control arm answer differently under two objectives
        # whenever two candidates tied on novelty -- which two candidates
        # always do. The molecule breaks the tie instead, so "this arm
        # ignores the property" is a property of the code and not a
        # coincidence of the measurement.
        ranked = sorted(
            range(len(scored)),
            key=lambda i: (-novelties[i], scored[i][0].smiles))
        picks = ranked[:int(n)]
        self.last_decision = [
            {"smiles": scored[i][0].smiles, "score": float(scored[i][1]),
             "novelty": round(novelties[i], 6)} for i in picks]
        return [scored[i][0] for i in picks]


@register_selector
class QualityNoveltySelector(_Remembering):
    """Rank by ``(1 - w) * score + w * novelty``, both normalised here.

    *weight* is w: 0.0 is truncation selection on the property alone, 1.0 is
    the novelty selector. The default 0.3 keeps the property in charge while
    letting a different answer of similar worth outrank the fourth variation
    on the incumbent.

    Deterministic, like the novelty selector, and for the same reason: the
    ranking IS the decision, and a record that names the key each parent was
    ranked by can be checked without the RNG.
    """

    name = "quality+novelty"
    weight = 0.3

    def __init__(self, weight: float | None = None,
                 neighbours: int | None = None) -> None:
        super().__init__(neighbours)
        if weight is not None:
            self.weight = float(weight)
        if not 0.0 <= self.weight <= 1.0:
            raise ValueError(
                f"the novelty weight must lie between 0 and 1 "
                f"(got {self.weight})")

    def select(self, scored: Sequence[Scored], n: int,
               rng: random.Random) -> list[Candidate]:
        if not scored or n <= 0:
            self.last_decision = []
            return []
        self._remember(scored)
        novelties = self._novelties(scored)
        quality = _normalised([float(score) for _candidate, score in scored])
        spread = _normalised(novelties)
        keys = [(1.0 - self.weight) * quality[i] + self.weight * spread[i]
                for i in range(len(scored))]
        # Ties exactly as the novelty selector breaks them, so that a
        # weight of 1 IS that selector: it broke them by score first and
        # this one by the molecule, and with two candidates the novelties
        # necessarily tie, so the two "same" selectors disagreed on every
        # two-molecule population.
        ranked = sorted(range(len(scored)),
                        key=lambda i: (-keys[i], scored[i][0].smiles))
        picks = ranked[:int(n)]
        self.last_decision = [
            {"smiles": scored[i][0].smiles, "score": float(scored[i][1]),
             "novelty": round(novelties[i], 6),
             "key": round(keys[i], 6)} for i in picks]
        return [scored[i][0] for i in picks]


@register_selector
class MaxMinSelector:
    """The best candidate, then the picks furthest from those already made.

    The MaxMin picker of Ashton et al. (2002), run inside a window of the
    best-scoring candidates rather than over the whole population: the pick
    is "diverse among the good ones", which is how diversity selection is
    used in practice. Over everything a run has scored it is something else
    -- the eight most unusual molecules in the archive, most of them the
    rejects a GA produces on the way -- and measured on a 60-call QED run
    that arm spent more than four minutes against a hundred seconds for
    every other selector, because parents nothing could breed from sent the
    loop through its retries.

    *window* is how many of the best take part, as a multiple of the parents
    wanted (at least eight, never more than the population). The picker is
    given a seed drawn from the run's RNG, so the answer is reproducible
    and still differs between two runs that differ only in their seed.
    """

    name = "maxmin"
    window = 3

    def reset(self) -> None:
        """Forget the last decision; see ``_Remembering.reset``."""
        self.last_decision = []

    def __init__(self, window: int | None = None) -> None:
        if window is not None:
            self.window = int(window)
        if self.window < 1:
            raise ValueError(
                f"the quality window must be at least 1 parent wide "
                f"(got {self.window})")
        self.last_decision: list[dict] = []

    def select(self, scored: Sequence[Scored], n: int,
               rng: random.Random) -> list[Candidate]:
        if not scored or n <= 0:
            self.last_decision = []
            return []
        # The window: the best by score, ties broken by the molecule so the
        # window is a function of the population and not of its order.
        ranked = sorted(range(len(scored)),
                        key=lambda i: (-float(scored[i][1]),
                                       scored[i][0].smiles))
        width = min(len(ranked), max(8, int(n) * self.window))
        window = ranked[:width]
        molecules = [scored[i][0].smiles for i in window]
        inside = maxmin_order(molecules, int(n), first=0,
                              seed=rng.randrange(1 << 30))
        order = [window[position] for position in inside]
        if not order:
            # Nothing in the population parsed: the tournament answer is
            # wrong here too, so the run is told by an empty parent set
            # rather than by a pick that pretends to be diverse.
            self.last_decision = []
            return []
        self.last_decision = [
            {"smiles": scored[i][0].smiles, "score": float(scored[i][1]),
             "picked": position + 1, "window": width}
            for position, i in enumerate(order)]
        return [scored[i][0] for i in order]
