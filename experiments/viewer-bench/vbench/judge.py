"""Verdicts of protocol v1, sections 3 and 4.

Everything here is a pure function of numbers a runner recorded.  Nothing
calls the code under test.
"""
from __future__ import annotations

from typing import Dict, Iterable, List, Optional, Sequence

import numpy as np

#: Eh/bohr; (max |g|, RMS |g|) per level.
LEVELS = {'loose': (1.5e-3, 1.0e-3), 'normal': (4.5e-4, 3.0e-4),
          'tight': (1.5e-5, 1.0e-5)}
#: kcal/mol/A per Eh/bohr.
EH_BOHR_IN_KCAL_A = 627.5094740631 / 0.529177210903
SAME_DE = 0.1          # kcal/mol
SAME_RMSD = 0.1        # A
MINIMUM_FLOOR = -20.0  # cm-1
SADDLE_BELOW = -50.0   # cm-1


def converged(gradient, level: str = 'normal', unit: str = 'Eh/bohr',
              free: Optional[Sequence[bool]] = None) -> bool:
    """Post-hoc convergence on the gradient at the final geometry.

    *free* masks atoms held fixed (their gradient is the restraint's, not a
    failure to converge).  *unit* 'kcal/mol/A' converts force-field gradients.
    """
    g = np.asarray(gradient, float).reshape(-1, 3)
    if free is not None:
        g = g[np.asarray(free, bool)]
    if unit == 'kcal/mol/A':
        g = g / EH_BOHR_IN_KCAL_A
    elif unit != 'Eh/bohr':
        raise ValueError(unit)
    gmax, grms = LEVELS[level]
    flat = np.abs(g).ravel()
    return bool(flat.max() <= gmax and np.sqrt((flat ** 2).mean()) <= grms)


def gradient_norms(gradient, unit: str = 'Eh/bohr') -> Dict[str, float]:
    g = np.asarray(gradient, float).ravel()
    if unit == 'kcal/mol/A':
        g = g / EH_BOHR_IN_KCAL_A
    return {'gmax': float(np.abs(g).max()), 'grms': float(np.sqrt((g ** 2).mean()))}


def is_minimum(frequencies_cm: Iterable[float]) -> bool:
    return all(f >= MINIMUM_FLOOR for f in frequencies_cm)


def outcome(start_graph: frozenset, end_graph: frozenset, energy_kcal: float,
            best_kcal: float, rmsd_to_best: float) -> str:
    """SAME / LOWER / HIGHER / TORN against the best-known minimum of the
    same method among runs that kept the start's bond graph."""
    if end_graph != start_graph:
        return 'TORN'
    de = energy_kcal - best_kcal
    if abs(de) < SAME_DE and rmsd_to_best < SAME_RMSD:
        return 'SAME'
    if de <= -SAME_DE:
        return 'LOWER'
    if de >= SAME_DE:
        return 'HIGHER'
    # Same energy, different place: a degenerate conformer, counted as same
    # energy level but not the same structure.
    return 'SAME-ENERGY-OTHER-PLACE'


def torn_kind(start_graph: frozenset, end_graph: frozenset,
              reference_graph: Optional[frozenset]) -> str:
    """Protocol v1.1: a changed graph is judged against the reference, not the start.

    KEPT (no change), HEALED (end equals the reference and the start did not:
    a poor start repaired), BROKEN (start equalled the reference and the end
    does not), OTHER (neither equals the reference), UNKNOWN (no reference).
    """
    if end_graph == start_graph:
        return 'KEPT'
    if reference_graph is None:
        return 'UNKNOWN'
    if end_graph == reference_graph:
        return 'HEALED'
    if start_graph == reference_graph:
        return 'BROKEN'
    return 'OTHER'


def saddle(frequencies_cm: Optional[Sequence[float]], ends: Optional[Sequence[frozenset]],
           reactant: frozenset, product: frozenset,
           rmsd_to_reference: Optional[float] = None,
           same_place: float = 0.25) -> str:
    """CORRECT / OTHER-SADDLE-SAME-ENDS / WRONG-REACTION / NOT-A-SADDLE / FAILED."""
    if frequencies_cm is None:
        return 'FAILED'
    imag = [f for f in frequencies_cm if f < SADDLE_BELOW]
    if len(imag) != 1 or any(MINIMUM_FLOOR > f >= SADDLE_BELOW for f in frequencies_cm):
        return 'NOT-A-SADDLE'
    if not ends or len(ends) != 2:
        return 'FAILED'
    joins = {ends[0], ends[1]} == {reactant, product}
    if not joins:
        return 'WRONG-REACTION'
    if rmsd_to_reference is not None and rmsd_to_reference > same_place:
        return 'OTHER-SADDLE-SAME-ENDS'
    return 'CORRECT'


def classes(rows: List[str]) -> Dict[str, int]:
    out: Dict[str, int] = {}
    for r in rows:
        out[r] = out.get(r, 0) + 1
    return out
