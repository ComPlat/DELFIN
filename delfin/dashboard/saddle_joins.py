"""Whether a saddle belongs to the reaction between two marked structures.

A first-order saddle is only half an answer to "where is the transition state
between these two".  Measured on the Baker-Chan set under GFN2 (22 reactions,
GFN2 references from an exact-Hessian OptTS and an IRC): the path finder into
OptTS ended on one imaginary mode 15 times, and only 5 of those saddles led
down to the two marked structures -- the other 10 belonged to some other
motion, and nothing in the run said so.

The test is the one an IRC answers, done cheaply: step a quarter of an
Angstrom both ways along the imaginary mode, minimise each side, and compare
the two minima with the marks by their bond graphs (as a set, so the
direction does not matter).  A rotation changes no bond, and then the
aligned RMSD decides instead.
"""

from __future__ import annotations

import time
from typing import Any, Callable, Dict, Optional

import numpy as np

from . import gfn_optimize as _gfn

#: Angstrom the atom moving most is displaced by, each way along the mode.
AMPLITUDE = 0.25
#: Aligned RMSD (A) under which a minimum counts as a mark, for reactions
#: that change no bond.
SAME_SHAPE = 0.3


def connects(saddle_xyz: str, reactant: str, product: str,
             method: str = 'gfn2', *, charge: int = 0, uhf: int = 0,
             solvent: Optional[str] = None,
             modes_of: Optional[Callable[..., Any]] = None,
             relax: Optional[Callable[..., Any]] = None) -> Dict[str, Any]:
    """``{'ok', 'joins', 'ends', 'seconds'}`` for a saddle and two marks.

    *joins* is ``'both'`` when the two minima are the two marks, ``'one'``
    when one of them is, ``'neither'``, or ``'unknown'`` when no mode or no
    minimum could be had -- never ``'both'`` on a failure.  *modes_of* and
    *relax* default to :func:`climb.modes_of` and
    :func:`gfn_optimize.optimize_with_gfn`.
    """
    from . import climb as _climb
    started = time.perf_counter()
    shapes = modes_of or _climb.modes_of
    relax = relax or _gfn.optimize_with_gfn

    def _out(joins, ends=()):
        return {'ok': joins != 'unknown', 'joins': joins, 'ends': list(ends),
                'seconds': time.perf_counter() - started}

    try:
        got = shapes(saddle_xyz, method, charge=charge, uhf=uhf,
                     solvent=solvent)
    except Exception:
        got = None
    if not got or float(np.asarray(got['cm'])[0]) >= 0:
        return _out('unknown')
    # One column per mode, softest first: the first is the imaginary one.
    way = np.asarray(got['ways'], dtype=float)[:, 0]
    ends = []
    for sign in (1.0, -1.0):
        moved = _climb.xyz_document(got['symbols'], _climb.displaced_along(
            got['angstrom'], way, sign * AMPLITUDE))
        try:
            ran = relax(moved, method, charge=charge, uhf=uhf,
                        solvent=solvent, level=_gfn.OPTIMISE_LEVEL)
        except Exception:
            ran = None
        if not ran or not ran.get('ok') or not ran.get('xyz'):
            return _out('unknown', [e for e in ends])
        ends.append(ran['xyz'])
    return _out(judged(ends, reactant, product), ends)


def judged(ends, reactant: str, product: str) -> str:
    """'both', 'one' or 'neither' for two minima against two marks."""
    marks = [_gfn.bond_graph(reactant), _gfn.bond_graph(product)]
    if marks[0] == marks[1]:
        # Nothing bonds or breaks: a rotation, an inversion.  Shape decides.
        from . import climb as _climb

        def same(a, b):
            here = np.asarray(_gfn.coordinates_of(a), float).reshape(-1, 3)
            there = np.asarray(_gfn.coordinates_of(b), float).reshape(-1, 3)
            return _climb.turned_onto(here, there) <= SAME_SHAPE
        if any(_gfn.bond_graph(e) != marks[0] for e in ends):
            hit = [any(same(e, m) for m in (reactant, product)) and
                   _gfn.bond_graph(e) == marks[0] for e in ends]
        else:
            if ((same(ends[0], reactant) and same(ends[1], product))
                    or (same(ends[0], product) and same(ends[1], reactant))):
                return 'both'
            hit = [any(same(e, m) for m in (reactant, product)) for e in ends]
        return 'one' if any(hit) else 'neither'
    got = [_gfn.bond_graph(e) for e in ends]
    if sorted(map(sorted, got)) == sorted(map(sorted, marks)):
        return 'both'
    return 'one' if any(g in marks for g in got) else 'neither'


def checked(found: Dict[str, Any], ends, method: str, **ask) -> Any:
    """:func:`connects` on what a saddle press *found* between the two
    marks *ends*, or None when it handed back no structure.  Asked off the
    page's thread: one imaginary mode alone does not say it is the saddle
    between the marks."""
    if not found.get('ok') or not found.get('xyz'):
        return None
    return connects(found['xyz'], ends[0], ends[1], method, **ask)


def lines_for(joins: Any, first_order: bool) -> list:
    """The status line for *joins*, only for a first-order saddle."""
    return [sentence(joins)] if joins is not None and first_order else []


def sentence(found: Dict[str, Any]) -> str:
    """What the status line says about *found*."""
    joins = found.get('joins')
    took = f' (checked in {found.get("seconds", 0.0):.1f} s)'
    if joins == 'both':
        return ('Stepping down both sides of its imaginary mode reaches the '
                'two marked structures: it is the transition state between '
                'them' + took + '.')
    if joins == 'one':
        return ('Only one side of its imaginary mode leads to a marked '
                'structure: this is a saddle of another step, not the '
                'transition state between the marks' + took + '.')
    if joins == 'neither':
        return ('Neither side of its imaginary mode leads to a marked '
                'structure: this is a saddle of another motion, not the '
                'transition state between the marks' + took + '.')
    return ('Whether it joins the marked structures could not be '
            'checked' + took + '.')
