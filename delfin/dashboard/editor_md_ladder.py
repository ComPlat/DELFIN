"""The SCF retry ladder for the MD engine.

A step whose SCF does not converge is tried again before MD calls it a
failure: once on a fresh calculator (no guess carried from the last step),
then with up to 1000 SCF iterations, then with up to 2000 and a damped
mixer.  Each retry is a throwaway engine for that one call; the engine the
run started on carries on.  Only when every rung fails does the call raise
:class:`editor_md.EngineFailed` (the honest-failure path: the last converged
frame is kept and said).

A step that converges on the first try goes through untouched: the same
call on the same engine, its answer handed on as it came, so a run without
an SCF failure is the same to the bit with or without the ladder.
"""
from __future__ import annotations

from typing import Any, Callable, List, Optional, Tuple

import numpy as np

#: The retries, in order: (SCF iterations at most, mixer damping); None leaves
#: the engine's own value.  tblite's mixer damping is 0.4 by default; the last
#: rung halves it.
LADDER: Tuple[Tuple[Optional[int], Optional[float]], ...] = (
    (None, None), (1000, None), (2000, 0.2))


def scf_failed(oops: BaseException) -> bool:
    """Whether an engine error is an SCF (SCC) that did not converge."""
    said = str(oops).lower()
    return 'converge' in said and ('scf' in said or 'scc' in said)


def tune(engine: Any, max_iter: Optional[int], damping: Optional[float]) -> None:
    """Set the SCF iterations and mixer damping on *engine*'s calculator,
    where it has one that takes them (tblite: ``set``; xtb: iterations
    only)."""
    calc = getattr(engine, 'calc', None)
    if calc is None:
        return
    if hasattr(calc, 'set_max_iterations'):
        if max_iter is not None:
            calc.set_max_iterations(int(max_iter))
        return
    if max_iter is not None:
        calc.set('max-iter', int(max_iter))
    if damping is not None:
        calc.set('mixer-damping', float(damping))


class Ladder:
    """*engine*, with the SCF retries of :data:`LADDER` behind it.

    *fresh*(bohr) makes a new engine at that geometry (the same method,
    charge, spin, solvent, threads and accuracy); *failed*(message) is the
    error raised when every rung has failed.  *rescues* lists, per rescued
    call, the rung (1-based) that answered."""

    def __init__(self, engine: Callable[[np.ndarray], Any],
                 fresh: Callable[[np.ndarray], Any],
                 failed: Callable[[str], BaseException] = RuntimeError):
        self.engine, self.fresh, self.failed = engine, fresh, failed
        self.rescues: List[int] = []

    def __call__(self, bohr: np.ndarray) -> Any:
        try:
            return self.engine(bohr)
        except Exception as oops:                       # noqa: BLE001
            if not scf_failed(oops):
                raise
            last = oops
        for rung, (max_iter, damping) in enumerate(LADDER, start=1):
            try:
                one = self.fresh(bohr)
                tune(one, max_iter, damping)
                got = one(bohr)
            except Exception as oops:                   # noqa: BLE001
                if not scf_failed(oops):
                    raise
                last = oops
                continue
            self.rescues.append(rung)
            return got
        raise self.failed(f'SCF did not converge after {len(LADDER)} '
                          f'retries: {last}')
