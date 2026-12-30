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
             relax: Optional[Callable[..., Any]] = None,
             **ask: Any) -> Dict[str, Any]:
    """``{'ok', 'joins', 'ends', 'seconds'}`` for a saddle and two marks.

    *joins* is ``'both'`` when the two minima are the two marks, ``'one'``
    when one of them is, ``'neither'``, or ``'unknown'`` when no mode or no
    minimum could be had -- never ``'both'`` on a failure.  *modes_of* and
    *relax* default to :func:`climb.modes_of` and
    :func:`gfn_optimize.optimize_with_gfn`.
    """
    got = ends_of(saddle_xyz, method, charge=charge, uhf=uhf,
                  solvent=solvent, modes_of=modes_of, relax=relax, **ask)
    joins = judged(got['ends'], reactant, product) if got['ok'] else 'unknown'
    return {'ok': got['ok'], 'joins': joins, 'ends': got['ends'],
            'seconds': got['seconds']}


def ends_of(saddle_xyz: str, method: str = 'gfn2', *, charge: int = 0,
            uhf: int = 0, solvent: Optional[str] = None,
            modes_of: Optional[Callable[..., Any]] = None,
            relax: Optional[Callable[..., Any]] = None,
            should_stop: Optional[Callable[[], bool]] = None,
            solvation_model: Optional[str] = None) -> Dict[str, Any]:
    """The two minima either side of a saddle's imaginary mode.

    ``{'ok', 'ends', 'graphs', 'seconds'}``: *ends* the relaxed xyz texts,
    the +AMPLITUDE side first, and *graphs* their
    :func:`gfn_optimize.bond_graph`.  Not *ok* (and *ends* holding what was
    had) when there is no imaginary mode or a side does not minimise.  The
    one stepping-down that :func:`connects` and the editor's naming of a
    saddle's ends share.  *should_stop* goes to every minimisation and is
    asked before the Hessian and between the two sides, so Stop and Undo
    end the check (not *ok*); both it and *solvation_model* go to the
    mode's own Hessian (:func:`climb.modes_of`) and to the minimisations.
    """
    from . import climb as _climb
    started = time.perf_counter()
    shapes = modes_of or _climb.modes_of
    relax = relax or _gfn.optimize_with_gfn

    def _out(ok, ends):
        return {'ok': ok, 'ends': list(ends),
                'graphs': [_gfn.bond_graph(one) for one in ends] if ok else [],
                'seconds': time.perf_counter() - started}

    extra = {key: value for key, value in (('should_stop', should_stop), (
        'solvation_model', solvation_model)) if value}
    if should_stop is not None and should_stop():
        return _out(False, ())
    try:
        got = shapes(saddle_xyz, method, charge=charge, uhf=uhf,
                     solvent=solvent, **extra)
    except Exception:
        got = None
    if not got or float(np.asarray(got['cm'])[0]) >= 0:
        return _out(False, ())
    # One column per mode, softest first: the first is the imaginary one.
    way = np.asarray(got['ways'], dtype=float)[:, 0]
    ends = []
    for sign in (1.0, -1.0):
        if should_stop is not None and should_stop():
            return _out(False, ends)
        moved = _climb.xyz_document(got['symbols'], _climb.displaced_along(
            got['angstrom'], way, sign * AMPLITUDE))
        try:
            ran = relax(moved, method, charge=charge, uhf=uhf,
                        solvent=solvent, level=_gfn.OPTIMISE_LEVEL, **extra)
        except Exception:
            ran = None
        if not ran or not ran.get('ok') or not ran.get('xyz'):
            return _out(False, ends)
        ends.append(ran['xyz'])
    return _out(True, ends)


def _rows(xyz: str) -> np.ndarray:
    return np.asarray(_gfn.coordinates_of(xyz), float).reshape(-1, 3)


def stereo(xyz: str) -> Dict[Any, int]:
    """The handedness a bond graph cannot see: endo/exo, E/Z, inversion.

    For every atom with four bonded neighbours, the sign of the volume they
    span (neighbours in index order); for every bond between two atoms with
    three neighbours each, cis or trans of the lowest-numbered substituents.
    Only clear cases are kept -- a volume under 0.3 A^3 or a dihedral more
    than 35 degrees from 0 or 180 is no statement -- so a nearly planar
    centre cannot flip the verdict.
    """
    graph = _gfn.bond_graph(xyz)
    rows = _rows(xyz)
    near: Dict[int, list] = {}
    for i, j in graph:
        near.setdefault(i, []).append(j)
        near.setdefault(j, []).append(i)
    out: Dict[Any, int] = {}
    for c, around in near.items():
        if len(around) == 4:
            a, b, d = (rows[k] - rows[c] for k in sorted(around)[:3])
            volume = float(np.dot(a, np.cross(b, d)))
            if abs(volume) > 0.3:
                out[('centre', c)] = 1 if volume > 0 else -1
    for i, j in graph:
        if len(near.get(i, ())) == 3 and len(near.get(j, ())) == 3:
            a = min(k for k in near[i] if k != j)
            b = min(k for k in near[j] if k != i)
            b0, b1, b2 = rows[i] - rows[a], rows[j] - rows[i], rows[b] - rows[j]
            n1, n2 = np.cross(b0, b1), np.cross(b1, b2)
            norm = np.linalg.norm(n1) * np.linalg.norm(n2)
            if norm < 1e-9:
                continue
            cosine = float(np.dot(n1, n2) / norm)
            if abs(cosine) > np.cos(np.radians(35.0)):
                out[('bond', i, j)] = 1 if cosine > 0 else -1
    return out


def _same_stereo(one: str, other: str) -> bool:
    """No centre or double bond that both state clearly disagrees."""
    a, b = stereo(one), stereo(other)
    return all(a[key] == b[key] for key in a.keys() & b.keys())


def _shape_rmsd(one: str, other: str) -> float:
    """Aligned RMSD on the heavy atoms when there are two or more -- a
    methyl turned by a third of a circle is the same minimum with its
    hydrogens renumbered, which an indexed RMSD over them would deny."""
    from . import climb as _climb
    a, b = _rows(one), _rows(other)
    heavy = [n for n, line in enumerate(_gfn.atom_lines(one))
             if line.split()[0].upper() not in ('H', 'D')]
    if len(heavy) >= 2:
        a, b = a[heavy], b[heavy]
    return _climb.turned_onto(a, b)


def judged(ends, reactant: str, product: str) -> str:
    """'both', 'one' or 'neither' for two minima against two marks.

    A minimum is a mark when it has the mark's bond graph and none of its
    clear stereocentres or double bonds disagrees; when the two marks share
    one graph (a rotation, an inversion), when the aligned shape is within
    :data:`SAME_SHAPE` instead.
    """
    marks = (reactant, product)
    graphs = [_gfn.bond_graph(m) for m in marks]
    if graphs[0] == graphs[1]:
        def matches(end, mark):
            return (_gfn.bond_graph(end) == graphs[0]
                    and _shape_rmsd(end, mark) <= SAME_SHAPE)
    else:
        def matches(end, mark):
            return (_gfn.bond_graph(end) == _gfn.bond_graph(mark)
                    and _same_stereo(end, mark))
    if ((matches(ends[0], reactant) and matches(ends[1], product))
            or (matches(ends[0], product) and matches(ends[1], reactant))):
        return 'both'
    if any(matches(e, m) for e in ends for m in marks):
        return 'one'
    return 'neither'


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
        return ('Stepping down both sides of its imaginary mode relaxes to '
                'the two marked structures (their bonds and stereochemistry), '
                'so it is taken as the transition state between them -- a '
                'relaxation, not an IRC' + took + '.')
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
