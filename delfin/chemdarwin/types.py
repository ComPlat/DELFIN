"""The seams of ChemDarwin: Candidate, Operator, Oracle, Selector, Run.

Everything a contributor extends is one of the protocols below, and nothing
here imports RDKit. A :class:`Candidate` carries a SMILES string and its
provenance -- which operator produced it, from which parents -- so a run
record can be read back without re-running anything.

Contracts, in the terms the conformance tests check them:

``Operator.apply``
    Input: a sequence of parents (one for a mutation, at least two for a
    crossover) and the run's ``random.Random``. Output: an
    :class:`OperatorOutcome`. The outcome carries only *valid* candidates
    in ``candidates``; when it can produce none it says why in ``reason``
    and returns an empty tuple. An operator never raises for a molecule it
    cannot transform -- that is a reason, not a crash -- and never returns
    the parent unchanged as if it were an offspring.

``Oracle.score``
    Input: one candidate. Output: a float, or raise :class:`OracleFailure`
    with a reason. A failed evaluation is never a number: the run records
    it as a failure and does not enter it into the population. The budget
    and the cache are not the oracle's business -- the run wraps every
    oracle in :class:`~delfin.chemdarwin.oracles.BudgetedOracle`, so a new
    cheap oracle, an xTB oracle or a DFT oracle all inherit the same
    guarantees without implementing them.

``Selector.select``
    Input: the scored population as ``(candidate, score)`` pairs, a count
    and the run's RNG. Output: at most that many parents, drawn
    deterministically from the RNG.

``Run``
    Owns the RNG, the oracle wrapper, the budget and the record. It is the
    only place that decides when a generation ends, so a contributed
    operator cannot overrun the budget.
"""

from __future__ import annotations

import random
from dataclasses import dataclass
from typing import Protocol, Sequence, runtime_checkable

__all__ = [
    "BudgetExhausted",
    "Candidate",
    "Oracle",
    "OracleFailure",
    "Operator",
    "OperatorOutcome",
    "Scored",
    "Selector",
]


@dataclass(frozen=True)
class Candidate:
    """One molecule and how it got here.

    ``smiles`` is the canonical SMILES (see
    :func:`delfin.chemdarwin.molecule.canonical`) -- the run's identity for
    the molecule and the cache key, so two spellings of the same molecule
    are one candidate. ``provenance`` is a tuple of short strings, oldest
    first: ``("seed",)`` for a starting molecule, ``("crossover:biaryl",
    "mutation:oh_to_nh2")`` for a child of two operations.
    """

    smiles: str
    provenance: tuple[str, ...] = ("seed",)


@dataclass(frozen=True)
class OperatorOutcome:
    """What an operator produced, and why when it produced nothing."""

    candidates: tuple[Candidate, ...] = ()
    reason: str = ""
    #: How many raw products the reaction SMARTS returned before validity
    #: filtering. Kept for the conformance test, which reports the gap.
    raw: int = 0
    #: Per candidate, what made it: ``(smiles, rule, parents)``, where
    #: ``rule`` is the concrete reaction text and ``parents`` the SMILES
    #: that took part in it. An operator that drives MANY rules has to
    #: say which one fired, or a record of its product names the operator
    #: and not the reaction -- too little to reproduce the molecule. Empty
    #: for an operator whose single rule and whole parent list are already
    #: the answer.
    origins: tuple[tuple[str, str, tuple[str, ...]], ...] = ()


class OracleFailure(RuntimeError):
    """An evaluation that produced no number, with the reason it did not."""


class OracleUnavailable(OracleFailure):
    """The oracle cannot measure ANY candidate here: no binary, no building
    block, or the calculation policy refused. Not a property of the
    candidate, so the run stops instead of counting it against the
    operators (``stopped: "oracle_unavailable"``)."""


class BudgetExhausted(RuntimeError):
    """The run asked for one evaluation more than its budget allows."""


Scored = tuple[Candidate, float]


@runtime_checkable
class Operator(Protocol):
    """A mutation or a crossover, as one registered class."""

    name: str

    def apply(self, parents: Sequence[Candidate],
              rng: random.Random) -> OperatorOutcome:
        ...


@runtime_checkable
class Oracle(Protocol):
    """A scoring function: one candidate in, one number or one failure out."""

    name: str

    def score(self, candidate: Candidate) -> float:
        ...


@runtime_checkable
class Selector(Protocol):
    """Which of the scored population becomes parents of the next generation."""

    name: str

    def select(self, scored: Sequence[Scored], n: int,
               rng: random.Random) -> list[Candidate]:
        ...
