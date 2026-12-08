"""Selectors: which scored candidates become the next parents.

One shipped selector, tournament selection, because it is the one that keeps
selection pressure explicit and reads in a run record: a reviewer can see
which candidate won which tournament. Elitism is a property of the run (the
best candidate is always carried over), not of a selector, so a contributed
selector cannot accidentally drop the incumbent.
"""

from __future__ import annotations

import random
from typing import Sequence

from .registry import register_selector
from .types import Candidate, Scored

__all__ = ["TournamentSelector"]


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
