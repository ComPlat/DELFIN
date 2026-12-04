"""Oracles: a cheap RDKit score, and the wrapper that enforces the budget.

Two shipped oracles, both RDKit descriptors and both cheap, so the minimal
path needs no compute:

``qed``
    RDKit's quantitative estimate of drug-likeness, 0..1, higher is better.
``penalised_logp``
    ``-|logP - 2.0|``: a Lipinski-shaped target, higher (closer to zero) is
    better. Registered because a second oracle is what shows the registry
    is a registry and not a switch statement.

The budget, the cache and the failure rule are NOT implemented by either.
They are implemented once, in :class:`BudgetedOracle`, which the run wraps
around whatever oracle it was given. That is the seam an xTB or DFT oracle
uses later: register the scoring function, inherit the guarantees.

What the wrapper guarantees, in the terms the conformance tests check:

* ``score`` never makes more than ``budget`` real oracle calls; the
  (``budget + 1``)-th raises :class:`~delfin.chemdarwin.types.BudgetExhausted`
  instead of evaluating.
* A canonical SMILES that was already evaluated is answered from the cache:
  ``calls`` does not move, ``hits`` does.
* An oracle that raises, or returns something that is not a finite float,
  is recorded as a FAILURE: ``score`` raises
  :class:`~delfin.chemdarwin.types.OracleFailure` and the failure is
  neither cached as a number nor counted as a score. A failed evaluation is
  never a number, which is the difference between a GA that reports a
  molecule as bad and one that reports it as unmeasured.
* The calls are recorded with provenance -- the canonical SMILES, the
  oracle name, whether it was a cache hit, and (on failure) the reason -- so
  a run record says what was actually computed.
"""

from __future__ import annotations

import math

from rdkit.Chem import Crippen, QED

from .molecule import canonical, mol_from_smiles
from .registry import register_oracle
from .types import BudgetExhausted, Candidate, OracleFailure

__all__ = ["BudgetedOracle", "OracleCall", "PenalisedLogP", "QEDOracle"]


class OracleCall:
    """One recorded call of the wrapper, for the run record."""

    __slots__ = ("smiles", "oracle", "cached", "value", "reason")

    def __init__(self, smiles: str, oracle: str, *, cached: bool,
                 value: float | None = None, reason: str = "") -> None:
        self.smiles = smiles
        self.oracle = oracle
        self.cached = cached
        self.value = value
        self.reason = reason

    def as_dict(self) -> dict:
        out = {"smiles": self.smiles, "oracle": self.oracle,
               "cached": self.cached}
        if self.reason:
            out["reason"] = self.reason
        else:
            out["value"] = self.value
        return out


@register_oracle
class QEDOracle:
    """RDKit QED, higher is better. Cheap: no quantum chemistry at all."""

    name = "qed"

    def score(self, candidate: Candidate) -> float:
        mol = mol_from_smiles(candidate.smiles)
        if mol is None:
            raise OracleFailure(f"{candidate.smiles!r} is not a molecule")
        return float(QED.qed(mol))


@register_oracle
class PenalisedLogP:
    """``-|crippen logP - 2.0|``: zero at the Lipinski optimum, negative away.

    The second oracle exists so the registry is exercised with two entries of
    genuinely different shape (absolute vs. distance to a target); a
    contributor adding an xTB energy lands in the same slot.
    """

    name = "penalised_logp"
    target = 2.0

    def score(self, candidate: Candidate) -> float:
        mol = mol_from_smiles(candidate.smiles)
        if mol is None:
            raise OracleFailure(f"{candidate.smiles!r} is not a molecule")
        return -abs(float(Crippen.MolLogP(mol)) - self.target)


class BudgetedOracle:
    """The run's view of an oracle: budget, cache, failure discipline.

    Constructed by :class:`delfin.chemdarwin.run.Run` around the registered
    oracle, so an oracle author writes only ``score``.
    """

    def __init__(self, oracle, budget: int) -> None:
        if budget < 0:
            raise ValueError("an oracle budget cannot be negative")
        self.oracle = oracle
        self.name = getattr(oracle, "name", type(oracle).__name__)
        self.budget = int(budget)
        self.calls: list[OracleCall] = []
        self._cache: dict[str, float] = {}
        self._failures: dict[str, str] = {}

    # -- what the run and the tests read -------------------------------
    @property
    def used(self) -> int:
        """Real (uncached) evaluations made so far."""
        return sum(1 for call in self.calls if not call.cached)

    @property
    def hits(self) -> int:
        """Answers served from the cache."""
        return sum(1 for call in self.calls if call.cached)

    @property
    def remaining(self) -> int:
        return max(0, self.budget - self.used)

    @property
    def exhausted(self) -> bool:
        return self.used >= self.budget

    def score(self, candidate: Candidate) -> float:
        """The score for *candidate*, from the cache when it was seen.

        Raises :class:`OracleFailure` when the evaluation produced no number
        (including on a repeat of a candidate that failed before -- the
        failure is remembered, not retried, so a broken input cannot eat the
        budget), and :class:`BudgetExhausted` when there is no budget left.
        """
        key = canonical(candidate.smiles) or candidate.smiles
        if key in self._cache:
            value = self._cache[key]
            self.calls.append(OracleCall(key, self.name, cached=True,
                                         value=value))
            return value
        if key in self._failures:
            reason = self._failures[key]
            self.calls.append(OracleCall(key, self.name, cached=True,
                                         reason=reason))
            raise OracleFailure(reason)
        if self.used >= self.budget:
            raise BudgetExhausted(
                f"the {self.name} oracle had a budget of {self.budget} "
                f"evaluations and all of them are spent"
            )
        try:
            value = self.oracle.score(candidate)
        except OracleFailure as exc:
            return self._failed(key, str(exc))
        except Exception as exc:
            return self._failed(key, f"{type(exc).__name__}: {exc}")
        if not isinstance(value, (int, float)) or isinstance(value, bool):
            return self._failed(
                key, f"the oracle returned {value!r}, which is not a number")
        as_float = float(value)
        if not math.isfinite(as_float):
            return self._failed(
                key, f"the oracle returned {as_float!r}, which is not finite")
        self._cache[key] = as_float
        self.calls.append(OracleCall(key, self.name, cached=False,
                                     value=as_float))
        return as_float

    def _failed(self, key: str, reason: str) -> float:
        self._failures[key] = reason
        self.calls.append(OracleCall(key, self.name, cached=False,
                                     reason=reason))
        raise OracleFailure(reason)
