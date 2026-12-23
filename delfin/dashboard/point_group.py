"""The point group and rotational symmetry number of a geometry.

The free energy of a molecule carries ``-RT ln(sigma)`` from the rotational
partition function: at 298.15 K sigma 2 against sigma 1 is 0.41 kcal/mol,
sigma 12 against 1 is 1.47.  xtb picks sigma itself and prints it only in the
SETUP table of its thermo block, so the free-energy line could not say which
number went into G.  :func:`point_group` gives an independent answer from the
coordinates alone, so the two can be compared.

Method: every rotation axis and mirror normal of a structure is an
eigenvector of its (geometric) covariance tensor, or, when that tensor is
degenerate, lies along an atom vector, the sum or difference of two
symmetry-equivalent atom vectors (same element, same distance from the
centroid), their cross product, or the normal of the plane through three
equivalent atoms.  Each candidate direction is tested as C2..C8, S4/S6/S8
and mirror normal by moving the atoms and asking whether every moved atom
lands within *tol* of an atom of the same element.  Nothing assumes an axis
lies along x, y or z.

The elements found are then named, and the name is checked against the
element count the group must have (C2v: one C2 and two mirrors, no
inversion; D6h: one C6, six perpendicular C2, seven mirrors, inversion;
...).  When the count does not fit the name, the answer is C1 with sigma 1
and ``'uncertain': True`` -- a missed or spurious element never becomes a
confident wrong label.  numpy only.
"""
from __future__ import annotations

import itertools
import math
import re
from typing import Any, Dict, List, Optional, Tuple

import numpy as np

from .molecule_forcefield import parse_xyz

#: Above this many atoms the answer is C1, uncertain: the candidate search
#: grows with the square of the atom count and is not worth a wait on a large
#: structure whose sigma is 1 in practice.
MAX_ATOMS = 120

#: The tolerance the free-energy line checks xtb's sigma with.  Measured on
#: the 71 Baker-Chan saddles and IRC ends (xtb 6.7.1, GFN2): every tolerance
#: from 0.03 to 0.07 A gives xtb's own group on all 71; 0.1 reads one
#: Jahn-Teller-distorted CH3O end (xtb: Cs) as C3v, and 0.02 or less reads
#: two relaxed ends one group lower than xtb does.
CHECK_TOL = 0.05

#: Stop testing and answer uncertain beyond this many candidate directions.
_MAX_DIRECTIONS = 3000

#: Equivalence classes larger than this skip the three-atom plane normals
#: (the triples grow with the cube of the class size).
_MAX_TRIPLE_CLASS = 12

#: Two found elements whose directions agree to |cos| above this are one
#: element (about 8 degrees; the closest distinct axes named here, the C2'
#: and C2'' of D6h, are 30 degrees apart).
_SAME_DIRECTION = 0.99

#: Rotation orders tried on each candidate axis.
_ORDERS = (2, 3, 4, 5, 6, 8)

#: Rotational symmetry number of each name :func:`point_group` can return.
SIGMA: Dict[str, int] = {
    'C1': 1, 'Cs': 1, 'Ci': 1,
    'C2': 2, 'C3': 3, 'C4': 4, 'C5': 5, 'C6': 6,
    'C2v': 2, 'C3v': 3, 'C4v': 4, 'C5v': 5, 'C6v': 6,
    'C2h': 2, 'C3h': 3, 'C4h': 4, 'C6h': 6,
    'D2': 4, 'D3': 6, 'D4': 8, 'D5': 10, 'D6': 12,
    'D2h': 4, 'D3h': 6, 'D4h': 8, 'D5h': 10, 'D6h': 12,
    'D2d': 4, 'D3d': 6, 'D4d': 8, 'D5d': 10, 'D6d': 12,
    'S4': 2, 'S6': 3, 'S8': 4,
    'T': 12, 'Td': 12, 'Th': 12, 'O': 24, 'Oh': 24,
    'C-inf-v': 1, 'D-inf-h': 2,
}


def _answer(group: str, *, linear: bool = False,
            uncertain: bool = False) -> Dict[str, Any]:
    return {'group': group, 'sigma': SIGMA.get(group, 1), 'linear': linear,
            'uncertain': uncertain}


def _unsure() -> Dict[str, Any]:
    return _answer('C1', uncertain=True)


def _rotation(axis: np.ndarray, angle: float) -> np.ndarray:
    """Rotation by *angle* radians about the unit *axis* (Rodrigues)."""
    kx, ky, kz = axis
    k = np.array([[0.0, -kz, ky], [kz, 0.0, -kx], [-ky, kx, 0.0]])
    return np.eye(3) + math.sin(angle) * k + (1.0 - math.cos(angle)) * (k @ k)


def _reflection(normal: np.ndarray) -> np.ndarray:
    return np.eye(3) - 2.0 * np.outer(normal, normal)


def _improper(axis: np.ndarray, angle: float) -> np.ndarray:
    return _reflection(axis) @ _rotation(axis, angle)


def _unit(v: np.ndarray) -> Optional[np.ndarray]:
    n = float(np.linalg.norm(v))
    return None if n < 1e-6 else v / n


def _maps_onto(matrix: np.ndarray, pts: np.ndarray, kinds: np.ndarray,
               tol: float) -> bool:
    """Whether *matrix* lands every atom within *tol* of a same-element atom
    and every atom is reached (both directions, so it is a permutation).

    The atoms of the rarest element are tried first, alone: most candidate
    operations fail there, at a cost linear in the atom count.
    """
    moved = pts @ matrix.T
    values, counts = np.unique(kinds, return_counts=True)
    rare = np.flatnonzero(kinds == values[int(np.argmin(counts))])
    for i in rare[:3]:
        gap = np.linalg.norm(pts - moved[i], axis=1)
        if not np.any((gap <= tol) & (kinds == kinds[i])):
            return False
    dist = np.linalg.norm(moved[:, None, :] - pts[None, :, :], axis=2)
    near = (dist <= tol) & (kinds[:, None] == kinds[None, :])
    return bool(near.any(axis=1).all() and near.any(axis=0).all())


def _element(symbol: str) -> str:
    letters = re.sub(r'[^A-Za-z]', '', str(symbol))
    return letters[:1].upper() + letters[1:2].lower() if letters else '?'


def _candidates(pts: np.ndarray, kinds: np.ndarray, tol: float
                ) -> Optional[List[np.ndarray]]:
    """Directions a symmetry element could point in; None past the cap."""
    radii = np.linalg.norm(pts, axis=1)
    raw: List[Optional[np.ndarray]] = []
    _, vecs = np.linalg.eigh(pts.T @ pts)
    raw.extend(vecs.T)
    off = [i for i in range(len(pts)) if radii[i] > tol]
    raw.extend(_unit(pts[i]) for i in off)
    classes: Dict[Tuple[str, int], List[int]] = {}
    for i in off:
        # Bucketed by radius; a neighbour bucket is merged below so two
        # equivalent atoms straddling a bucket edge are still paired.
        classes.setdefault((str(kinds[i]), int(radii[i] // tol)), []).append(i)
    groups: List[List[int]] = []
    for (kind, bucket), members in classes.items():
        nxt = classes.get((kind, bucket + 1), [])
        groups.append(members + [j for j in nxt
                                 if abs(radii[j] - radii[members[0]]) <= tol])
    for members in groups:
        units = [pts[i] / radii[i] for i in members]
        for a, b in itertools.combinations(units, 2):
            raw.extend((_unit(a + b), _unit(a - b), _unit(np.cross(a, b))))
        if len(members) <= _MAX_TRIPLE_CLASS:
            for i, j, k in itertools.combinations(members, 3):
                raw.append(_unit(np.cross(pts[j] - pts[i], pts[k] - pts[i])))
    kept: List[np.ndarray] = []
    for d in raw:
        if d is None:
            continue
        if any(abs(float(d @ e)) > 1.0 - 1e-9 for e in kept):
            continue
        kept.append(d)
        if len(kept) > _MAX_DIRECTIONS:
            return None
    return kept


def _distinct(dirs: List[np.ndarray]) -> List[np.ndarray]:
    out: List[np.ndarray] = []
    for d in dirs:
        if not any(abs(float(d @ e)) > _SAME_DIRECTION for e in out):
            out.append(d)
    return out


def _is_linear(pts: np.ndarray, tol: float) -> bool:
    _, _, vt = np.linalg.svd(pts, full_matrices=False)
    axis = vt[0]
    off = pts - np.outer(pts @ axis, axis)
    return bool(np.all(np.linalg.norm(off, axis=1) <= tol))


def _signature(name: str) -> Optional[Tuple[Dict[int, int], int, bool]]:
    """``({order: axes}, mirrors, inversion)`` group *name* must show, or None.

    Axes are counted by their HIGHEST proper order (the C2 inside a C4 or C6
    is not a separate axis).  S2n axes are not counted: they follow from the
    rest and their order on a slightly noisy structure is the least robust
    number of all.
    """
    fixed = {
        'C1': ({}, 0, False), 'Cs': ({}, 1, False), 'Ci': ({}, 0, True),
        'T': ({3: 4, 2: 3}, 0, False), 'Td': ({3: 4, 2: 3}, 6, False),
        'Th': ({3: 4, 2: 3}, 3, True), 'O': ({4: 3, 3: 4, 2: 6}, 0, False),
        'Oh': ({4: 3, 3: 4, 2: 6}, 9, True),
        'S4': ({2: 1}, 0, False), 'S6': ({3: 1}, 0, True),
        'S8': ({4: 1}, 0, False),
    }
    if name in fixed:
        return fixed[name]
    m = re.fullmatch(r'([CD])(\d)([vhd]?)', name)
    if not m:
        return None
    family, n, tail = m.group(1), int(m.group(2)), m.group(3)
    axes: Dict[int, int] = {n: 1}
    if family == 'D':
        axes = {2: 3} if n == 2 else {n: 1, 2: n}
    even = n % 2 == 0
    if family == 'C':
        mirrors = {'': 0, 'v': n, 'h': 1}[tail]
        inversion = tail == 'h' and even
    else:
        mirrors = {'': 0, 'h': n + 1, 'd': n}[tail]
        inversion = (tail == 'h' and even) or (tail == 'd' and not even)
    return axes, mirrors, inversion


def _name(proper: List[Tuple[np.ndarray, int]], mirrors: List[np.ndarray],
          s2n: List[Tuple[np.ndarray, int]], has_i: bool) -> Optional[str]:
    """The Schoenflies name the found elements point to, before checking."""
    if not proper:
        if mirrors:
            return 'Cs'
        return 'Ci' if has_i else 'C1'
    n_c3 = len(_distinct([d for d, k in proper if k == 3]))
    if n_c3 >= 2:
        if any(k == 4 for _, k in proper):
            return 'Oh' if has_i else 'O'
        if has_i:
            return 'Th'
        return 'Td' if mirrors else 'T'
    top = max(k for _, k in proper)
    tops = _distinct([d for d, k in proper if k == top])
    if top == 2 and len(tops) == 3:
        principal = tops[0]
        perpendicular = 2
    else:
        if len(tops) != 1:
            return None
        principal = tops[0]
        perpendicular = len(_distinct([d for d, k in proper if k == 2 and
                                       abs(float(d @ principal)) < 0.1]))
    horizontal = any(abs(float(m @ principal)) > _SAME_DIRECTION
                     for m in mirrors)
    vertical = any(abs(float(m @ principal)) < 0.1 for m in mirrors)
    if perpendicular >= top:
        if horizontal:
            return f'D{top}h'
        return f'D{top}d' if vertical else f'D{top}'
    if vertical:
        return f'C{top}v'
    if horizontal:
        return f'C{top}h'
    double = any(abs(float(d @ principal)) > _SAME_DIRECTION
                 and k == 2 * top for d, k in s2n)
    return f'S{2 * top}' if double else f'C{top}'


def point_group(xyz_text: str, tol: float = 0.1) -> Dict[str, Any]:
    """``{'group', 'sigma', 'linear', 'uncertain'}`` of the structure.

    *tol* is how far in Angstrom a moved atom may land from its partner and
    still count: 0.1 is xtb's own default (its thermo prints "desy
    threshold: 0.10"), and a water distorted by 0.02 A is C2v at 0.1 and C1
    at 0.001.  The linear test uses the same distance off the line.  An
    unreadable text, more than :data:`MAX_ATOMS` atoms, or elements that do
    not count up to the group they point to give C1, sigma 1, uncertain.
    """
    parsed = parse_xyz(xyz_text)
    if parsed is None or not parsed[0]:
        return _unsure()
    symbols, coords, _ = parsed
    count = len(symbols)
    if count == 1 or count > MAX_ATOMS:
        return _unsure()
    tolerance = float(tol)
    kinds = np.asarray([_element(s) for s in symbols])
    pts = np.asarray(coords, dtype=float)
    pts = pts - pts.mean(axis=0)
    if _is_linear(pts, tolerance):
        if _maps_onto(-np.eye(3), pts, kinds, tolerance):
            return _answer('D-inf-h', linear=True)
        return _answer('C-inf-v', linear=True)
    directions = _candidates(pts, kinds, tolerance)
    if directions is None:
        return _unsure()
    proper: List[Tuple[np.ndarray, int]] = []
    s2n: List[Tuple[np.ndarray, int]] = []
    mirrors: List[np.ndarray] = []
    for d in directions:
        best = max((k for k in _ORDERS if _maps_onto(
            _rotation(d, 2.0 * math.pi / k), pts, kinds, tolerance)),
            default=0)
        if best:
            proper.append((d, best))
        for k in (8, 6, 4):
            if _maps_onto(_improper(d, 2.0 * math.pi / k), pts, kinds,
                          tolerance):
                s2n.append((d, k))
                break
        if _maps_onto(_reflection(d), pts, kinds, tolerance):
            mirrors.append(d)
    has_i = _maps_onto(-np.eye(3), pts, kinds, tolerance)
    # One axis found from several candidates a float apart keeps its
    # highest order, so the C2 inside a C4 is not counted again.
    axes: List[Tuple[np.ndarray, int]] = []
    for d, k in sorted(proper, key=lambda one: -one[1]):
        if not any(abs(float(d @ e)) > _SAME_DIRECTION for e, _ in axes):
            axes.append((d, k))
    planes = _distinct(mirrors)
    name = _name(axes, planes, s2n, has_i)
    want = _signature(name) if name else None
    if want is None or name not in SIGMA:
        return _unsure()
    found: Dict[int, int] = {}
    for _, k in axes:
        found[k] = found.get(k, 0) + 1
    if (found, len(planes), has_i) != want:
        return _unsure()
    return _answer(name)


def checked_against_xtb(xyz_text: str, thermo: Any,
                        tol: float = CHECK_TOL) -> Dict[str, Any]:
    """:func:`point_group` of *xyz_text* with what xtb's own thermo said.

    *thermo* is the dict :func:`gfn_thermo.read_thermo` builds; its
    ``xtb_group`` and ``xtb_sigma`` (None when the run did not print
    them) are carried over so the sentence can compare the two.
    """
    got = point_group(xyz_text, tol)
    told = thermo if isinstance(thermo, dict) else {}
    got['xtb_group'] = told.get('xtb_group')
    got['xtb_sigma'] = told.get('xtb_sigma')
    return got
