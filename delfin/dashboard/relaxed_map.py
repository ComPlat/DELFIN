"""A relaxed energy map over two internal coordinates.

Two coordinates the user picked -- distances, angles or dihedrals, in any mix
-- are held on every point of a grid, everything else is relaxed, and what
comes back is the energy of each cell above the lowest one, the geometry each
cell relaxed to, and which cells did not give an answer.  It is the 2D form of
the relaxed scan the editor already runs along one coordinate.

Each cell is one constrained optimisation through
:func:`gfn_optimize.optimize_with_gfn`, with both values held ``fix``.  The
two share one force constant, which is what xtb allows: one per
``$constrain`` block (see :func:`gfn_optimize.constraint_input`), and both
held exactly is the only setting under which one constant suits both.  The
restraint's own residue is taken off the reported total with
:func:`gfn_optimize.restraint_energy`, the same arithmetic the editor prices a
held value with, so a cell's energy is the structure's and not the hand's.

The cells are walked in a serpentine -- along the first row, back along the
second -- so every cell starts from the geometry of a neighbour a single grid
step away.  A relaxed scan has more than one answer wherever a side chain or a
ring can sit two ways at the same held values, and a walk that only ever goes
one way agrees with itself by construction.  So the grid is walked a second
time in the opposite order and the two answers are compared cell by cell
(``hysteresis``); the map keeps the lower of the two, since both are relaxed
structures at the same held values and the lower one is the better minimum.

Measured against ORCA 6's own relaxed 2D scan on the same GFN2 Hamiltonian
(``! XTB2 TightOpt``, exact constraints in ORCA's optimiser), from the same
starting geometry, one core each, energies in kcal/mol above each grid's
lowest cell (RMS / max of the difference over every cell):

    grid                          cells  RMS    max    lowest  top of the    walks
                                                       cell    lowest path   differ
    butane C-C-C-C x C-C-C        7x5    0.022  0.073  same    same 2.57     0.000
    malonaldehyde O-H x H...O     9x9    0.131  0.882  tie     same 3.57     0.018
    alanine dipeptide phi x psi   7x7    0.285  1.332  same    5.04 / 5.03   1.333

Malonaldehyde's worst cell is the corner with both distances at 1.0 A
(39.4 against 40.3, strained by 40 kcal/mol); over the cells within 30 of the
lowest it is 0.090 / 0.391.  Its two minima are mirror images and tie in both
programs, to 2e-6 kcal/mol here.  The alanine dipeptide's worst cell is one
where the walk back found a lower structure than the walk out, 6.91 against
8.24, and ORCA's scan reported 8.24 there; ORCA relaxing the 6.91 structure
under the same two constraints gives 6.92.  So that cell is ORCA's own scan
sitting in the higher of two minima, which is what the second walk is for;
the walk out alone agrees with ORCA to 0.094 / 0.654.  Time: 7.5 s against
118 s, 31 s against 292 s, and 49 s against 545 s for ORCA's seven rows.
"""
from __future__ import annotations

import heapq
import math
import tempfile
from typing import Any, Callable, Dict, List, Optional, Sequence, Tuple

import numpy as np

from delfin.common.units import HARTREE_TO_KCAL_MOL

from delfin.tools import geometry_edit as _ge

from . import gfn_optimize as _gfn
from .axis_turn import _GENERIC_TURN, _lies_along_an_axis
from .push_ts import _value_in

#: How far a cell may sit from the values it was asked to hold and still be a
#: cell of the map, in Angstrom for a distance and degrees for an angle or a
#: dihedral.  A cell held at a force constant of 20 Eh/bohr^2 meets its values
#: to a few thousandths; one that does not has been pulled somewhere else by
#: the surface and is reported as failed rather than drawn at the wrong place.
MISS_TOLERANCE = {'distance': 0.01, 'angle': 1.0, 'dihedral': 1.0}

#: Above this, in kcal/mol, the two walks are said to disagree on a cell.
HYSTERESIS_NOTICED = 0.1


def serpentine(rows: int, columns: int) -> List[Tuple[int, int]]:
    """The cells of a rows x columns grid, each one a step from the last.

    Row 0 left to right, row 1 right to left, and so on: the order a warm
    start needs, since every cell then begins from its neighbour.
    """
    order: List[Tuple[int, int]] = []
    for i in range(int(rows)):
        along = range(int(columns))
        if i % 2:
            along = reversed(range(int(columns)))
        order.extend((i, j) for j in along)
    return order


def _coordinate(coord: Any) -> Dict[str, Any]:
    """``{'kind', 'atoms'}`` from a dict or a ``(kind, atoms)`` pair."""
    if isinstance(coord, dict):
        kind, atoms = coord.get('kind'), coord.get('atoms')
    else:
        kind, atoms = coord
    kind = str(kind or '').strip().lower()
    atoms = [int(a) for a in (atoms or ())]
    if _gfn.CONSTRAINT_ATOMS.get(kind) != len(atoms):
        raise ValueError(f'{kind!r} over atoms {atoms} is not a coordinate '
                         'xtb can hold (distance 2, angle 3, dihedral 4 atoms).')
    return {'kind': kind, 'atoms': atoms}


def _held(coord: Dict[str, Any], value: float) -> Dict[str, Any]:
    return {'kind': coord['kind'], 'atoms': list(coord['atoms']),
            'value': float(value), 'mode': 'fix'}


def _miss(xyz: str, entry: Dict[str, Any]) -> Optional[float]:
    """How far *xyz* is from the value *entry* holds; a dihedral the short way."""
    got = _value_in(xyz, entry)
    if got is None:
        return None
    gap = float(got) - float(entry['value'])
    if entry['kind'] == 'dihedral':
        gap = (gap + 180.0) % 360.0 - 180.0
    return abs(gap)


def _turned(xyz: str, matrix: np.ndarray) -> str:
    """*xyz* with every position multiplied by *matrix* (a pure rotation)."""
    rows = [line.split() for line in _gfn.atom_lines(xyz)]
    head = str(xyz or '').splitlines()
    comment = head[1] if len(head) > 1 else ''
    body = []
    for row in rows:
        p = matrix @ np.array([float(row[1]), float(row[2]), float(row[3])])
        body.append(f'{row[0]:<3}{p[0]:>18.10f}{p[1]:>18.10f}{p[2]:>18.10f}')
    return f'{len(rows)}\n{comment}\n' + '\n'.join(body) + '\n'


#: How much a rigid placement may change any bond it did not set, in Angstrom.
#: Turning a fragment about a bond keeps every other bond to rounding; a
#: placement that changes more has moved atoms it should not have (a distance
#: between two atoms that are not bonded, a fragment that is part of a ring)
#: and is not used.
PLACEMENT_KEEPS_BONDS = 0.02

_SETTERS = {'distance': _ge.set_bond, 'angle': _ge.set_angle,
            'dihedral': _ge.set_dihedral}


def _bond_lengths(xyz: str, pairs) -> Dict[Tuple[int, int], float]:
    where = _gfn.coordinates_of(xyz)
    return {(i, j): math.dist(where[3 * i:3 * i + 3], where[3 * j:3 * j + 3])
            for i, j in pairs}


def placed(xyz: str, held: List[Dict[str, Any]]) -> str:
    """*xyz* with the held values already met, by turning rigid fragments.

    A constrained optimisation started a whole grid step away from its values
    has to drag the structure there through the restraint, and a stiff
    restraint pulling a torsion 60 degrees does not turn one end of the
    molecule -- it twists whatever is softest on the way.  Measured on an
    alanine dipeptide's phi/psi map at 60 degree steps without this: cells up
    to 140 kcal/mol above the lowest, 11 cells where xtb gave up, and the two
    walks differing by up to 108 kcal/mol.  So each value is first set by
    moving the smaller fragment (:mod:`delfin.tools.geometry_edit`), and the
    optimisation only has to relax what the turn left.

    A placement is kept only where it is clean: the value it set is met, the
    values set before it still are, no other bond changed by more than
    :data:`PLACEMENT_KEEPS_BONDS`, and no two atoms came closer than the
    editor's own net allows (``gfn_optimize._TOO_CLOSE``).  Otherwise that
    value is left to the restraint, as before.
    """
    head = str(xyz or '').splitlines()
    comment = head[1] if len(head) > 1 else ''
    try:
        here = _ge.parse_xyz(xyz)
    except Exception:
        return xyz
    now = _ge.to_xyz(here, comment=comment)
    bonds = _gfn.bond_graph(now)
    done: List[Dict[str, Any]] = []
    for entry in held:
        kind = entry['kind']
        miss = _miss(now, entry)
        if miss is not None and miss <= MISS_TOLERANCE[kind]:
            done.append(entry)
            continue
        value = entry['value']
        if kind == 'dihedral':
            # geometry_edit measures a torsion with the opposite sign to
            # gfn_optimize._dihedral (and to RDKit, xtb and ORCA): asked for
            # -60 on an alanine dipeptide's phi it turns to what is read here
            # as +60.  So the value is handed over in its convention.
            theirs = _ge.measured_dihedral(here, *entry['atoms'])
            ours = _value_in(now, entry)
            if ours is not None and abs(theirs + ours) < abs(theirs - ours):
                value = -value
        try:
            moved, _change = _SETTERS[kind](here, *entry['atoms'], value)
        except Exception:
            continue
        trial = _ge.to_xyz(moved, comment=comment)
        own = tuple(sorted(entry['atoms'])) if kind == 'distance' else None
        others = [p for p in bonds if p != own]
        was, is_now = _bond_lengths(now, others), _bond_lengths(trial, others)
        closest = _gfn.closest_contact(trial)[0]
        clean = (
            all(abs(was[p] - is_now[p]) <= PLACEMENT_KEEPS_BONDS for p in others)
            and closest is not None and closest >= _gfn._TOO_CLOSE
            and all((_miss(trial, e) or 0.0) <= MISS_TOLERANCE[e['kind']]
                    for e in done + [entry]))
        if clean:
            here, now = moved, trial
            done.append(entry)
    return now


def _one_cell(start: str, held: List[Dict[str, Any]], method: str, *,
              charge: int, uhf: int, solvent: Optional[str], level: str,
              topology: Optional[str],
              solvation_model: Optional[str] = None) -> Dict[str, Any]:
    """One constrained optimisation, priced without its restraint."""
    got = _gfn.optimize_with_gfn(
        placed(start, held), method, charge=charge, uhf=uhf, solvent=solvent,
        constraints=held, level=level, topology=topology,
        **({'solvation_model': solvation_model} if solvation_model else {}))
    status = str(got.get('status') or '')
    if not got.get('ok') or got.get('energy') is None:
        return {'ok': False, 'xyz': None, 'energy': None,
                'status': status or 'the optimisation gave no energy'}
    xyz = got['xyz']
    misses = [_miss(xyz, entry) for entry in held]
    for entry, miss in zip(held, misses):
        if miss is None or miss > MISS_TOLERANCE[entry['kind']]:
            return {'ok': False, 'xyz': xyz, 'energy': None,
                    'status': (f"the {entry['kind']} held at "
                               f"{entry['value']:g} was missed by {miss}")}
    bias = _gfn.restraint_energy(xyz, held, _value_in)
    if bias is None:
        return {'ok': False, 'xyz': xyz, 'energy': None,
                'status': 'the restraint residue could not be worked out'}
    return {'ok': True, 'xyz': xyz, 'energy': float(got['energy']) - bias,
            'status': status, 'miss': max(misses) if misses else 0.0}


def _walk(order, start, coords, values, run, passing, should_stop, on_cell,
          done, total):
    """Relax the cells in *order*, each from the last good geometry.

    Returns ``(energies, geometries, failed, cancelled)`` keyed by cell.
    """
    energies: Dict[Tuple[int, int], float] = {}
    geometries: Dict[Tuple[int, int], str] = {}
    failed: List[Dict[str, Any]] = []
    misses: Dict[Tuple[int, int], float] = {}
    warm = start
    for cell in order:
        if should_stop is not None and should_stop():
            return energies, geometries, failed, misses, True
        i, j = cell
        held = [_held(coords[0], values[0][i]), _held(coords[1], values[1][j])]
        got = run(warm, held)
        done[0] += 1
        if got['ok']:
            energies[cell] = got['energy']
            geometries[cell] = got['xyz']
            misses[cell] = got.get('miss', 0.0)
            warm = got['xyz']
        else:
            # The next cell starts from the last geometry that was a cell,
            # not from whatever the failure left behind.
            failed.append({'cell': cell, 'pass': passing,
                           'status': got['status']})
        if on_cell is not None:
            try:
                on_cell({'cell': cell, 'pass': passing, 'ok': got['ok'],
                         'energy': got['energy'], 'xyz': got['xyz'],
                         'status': got['status'], 'done': done[0],
                         'total': total})
            except Exception:
                pass
    return energies, geometries, failed, misses, False


def relaxed_map(xyz: str, coord_a: Any, coord_b: Any,
                values_a: Sequence[float], values_b: Sequence[float],
                method: str = 'gfn2', charge: int = 0, uhf: int = 0,
                solvent: Optional[str] = None,
                should_stop: Optional[Callable[[], bool]] = None,
                on_cell: Optional[Callable[[Dict[str, Any]], None]] = None,
                *, hysteresis: bool = True,
                level: Optional[str] = None,
                solvation_model: Optional[str] = None) -> Dict[str, Any]:
    """The relaxed energy map of *xyz* over two held coordinates.

    *coord_a* and *coord_b* are ``{'kind', 'atoms'}`` (or ``(kind, atoms)``),
    atoms counted from zero, angles and dihedrals in degrees.  Cell ``[i][j]``
    holds *coord_a* at ``values_a[i]`` and *coord_b* at ``values_b[j]``.

    Returns a dict with:

    * ``energies`` -- ``[i][j]`` in kcal/mol above the lowest cell, None where
      no walk gave an answer; with *hysteresis* the lower of the two walks;
    * ``geometries`` -- ``[i][j]`` the xyz that energy belongs to;
    * ``failed`` -- every cell a walk could not relax, with the walk and why;
    * ``not_run`` -- cells no walk reached because the map was cancelled;
    * ``hysteresis`` -- None, or ``{'cells', 'rms', 'max', 'disagree'}``:
      backward minus forward per cell in kcal/mol;
    * ``forward`` / ``backward`` -- each walk's own relative energies;
    * ``lowest``, ``order``, ``cancelled``, ``worst_miss``, ``status``.

    *should_stop* is asked before every cell, so a cancel ends the map after
    the cell that is running.  *on_cell* is handed every finished cell as it
    lands (``energy`` in Hartree, restraint taken off), for a picture that
    fills in while the map is computed.  *solvation_model* is the continuum
    every cell runs in with *solvent* (xtb's default, ALPB, when None).
    """
    coords = (_coordinate(coord_a), _coordinate(coord_b))
    values = ([float(v) for v in values_a], [float(v) for v in values_b])
    rows, columns = len(values[0]), len(values[1])
    order = serpentine(rows, columns)
    level = level or _gfn.OPTIMISE_LEVEL

    # xtb 6.7.1's command line answers a wrong gradient for two atoms on a
    # line parallel to an axis (see axis_turn); a drawn structure is exactly
    # where that happens, so such a structure is turned once on the way in
    # and every geometry turned back on the way out.  Energies do not move.
    here = np.array(_gfn.coordinates_of(xyz), dtype=float).reshape(-1, 3)
    turn = _GENERIC_TURN if (len(here) and _lies_along_an_axis(
        here / _gfn.BOHR_IN_ANGSTROM)) else None
    start = _turned(xyz, turn) if turn is not None else xyz

    walks = 2 if hysteresis else 1
    done = [0]
    total = walks * len(order)
    with tempfile.TemporaryDirectory(prefix='delfin-map-') as scratch:
        def run(warm, held):
            return _one_cell(warm, held, method, charge=charge, uhf=uhf,
                             solvent=solvent, level=level, topology=scratch,
                             solvation_model=solvation_model)

        fwd = _walk(order, start, coords, values, run, 'forward',
                    should_stop, on_cell, done, total)
        bwd = None
        if hysteresis and not fwd[4]:
            # The way back starts where the way out ended: its first cell is
            # the forward walk's last, so it begins one relaxation away.
            last = fwd[1].get(order[-1]) or start
            bwd = _walk(list(reversed(order)), last, coords, values, run,
                        'backward', should_stop, on_cell, done, total)

    energies_h: Dict[Tuple[int, int], float] = dict(fwd[0])
    geometries: Dict[Tuple[int, int], str] = dict(fwd[1])
    misses = dict(fwd[3])
    if bwd is not None:
        for cell, energy in bwd[0].items():
            if cell not in energies_h or energy < energies_h[cell]:
                energies_h[cell] = energy
                geometries[cell] = bwd[1][cell]
                misses[cell] = bwd[3].get(cell, 0.0)
    failed = list(fwd[2]) + (list(bwd[2]) if bwd is not None else [])
    cancelled = bool(fwd[4] or (bwd is not None and bwd[4]))
    tried = {f['cell'] for f in failed} | set(fwd[0]) | (
        set(bwd[0]) if bwd is not None else set())
    not_run = [cell for cell in order if cell not in tried]

    floor = min(energies_h.values()) if energies_h else None

    def grid(of: Dict[Tuple[int, int], float], base) -> List[List[Optional[float]]]:
        return [[None if (i, j) not in of or base is None
                 else (of[(i, j)] - base) * HARTREE_TO_KCAL_MOL
                 for j in range(columns)] for i in range(rows)]

    turn_back = turn.T if turn is not None else None
    shown = [[None if (i, j) not in geometries
              else (_turned(geometries[(i, j)], turn_back)
                    if turn_back is not None else geometries[(i, j)])
              for j in range(columns)] for i in range(rows)]

    loop = None
    if bwd is not None and not cancelled:
        both = [c for c in order if c in fwd[0] and c in bwd[0]]
        diff = [[None] * columns for _ in range(rows)]
        for (i, j) in both:
            diff[i][j] = (bwd[0][(i, j)] - fwd[0][(i, j)]) * HARTREE_TO_KCAL_MOL
        spread = [diff[i][j] for (i, j) in both]
        loop = {
            'cells': diff,
            'rms': (math.sqrt(sum(d * d for d in spread) / len(spread))
                    if spread else None),
            'max': max((abs(d) for d in spread), default=None),
            'disagree': sum(1 for d in spread if abs(d) > HYSTERESIS_NOTICED),
        }

    lowest = (min(energies_h, key=energies_h.get) if energies_h else None)
    worked = len(energies_h)
    status = (f'{worked} of {len(order)} cells relaxed'
              + (f', {len(failed)} failed relaxation(s)' if failed else '')
              + (', cancelled' if cancelled else '')
              + (f'; the two walks differ by up to {loop["max"]:.2f} kcal/mol'
                 if loop and loop['max'] is not None else '') + '.')
    return {
        'ok': worked > 0,
        'coords': list(coords), 'values_a': values[0], 'values_b': values[1],
        'energies': grid(energies_h, floor),
        'geometries': shown,
        'failed': failed, 'not_run': not_run, 'cancelled': cancelled,
        'hysteresis': loop,
        'forward': grid(fwd[0], floor),
        'backward': grid(bwd[0], floor) if bwd is not None else None,
        'lowest': lowest, 'order': order,
        'worst_miss': max(misses.values()) if misses else None,
        'status': status,
    }


def lowest_pass(energies: Sequence[Sequence[Optional[float]]]) -> Dict[str, Any]:
    """The highest cell on the lowest path between the two deepest minima.

    Local minima are cells strictly lower than every existing neighbour
    (eight-connected, the grid not wrapped).  The path runs from the global
    minimum to the second-lowest local minimum and is the one whose highest
    cell is lowest -- a minimax path, found by a Dijkstra on the running
    maximum.  Cells without an energy are walls.  ``top`` is None when the
    grid has fewer than two minima or the two are not connected.
    """
    rows = len(energies)
    columns = len(energies[0]) if rows else 0

    def near(i, j):
        for di in (-1, 0, 1):
            for dj in (-1, 0, 1):
                a, b = i + di, j + dj
                if (di or dj) and 0 <= a < rows and 0 <= b < columns \
                        and energies[a][b] is not None:
                    yield a, b

    minima = sorted(
        ((energies[i][j], (i, j)) for i in range(rows) for j in range(columns)
         if energies[i][j] is not None
         and all(energies[i][j] < energies[a][b] for a, b in near(i, j))),
        key=lambda item: item[0])
    out: Dict[str, Any] = {'minima': [cell for _e, cell in minima],
                           'top': None, 'top_energy': None, 'path': []}
    if len(minima) < 2:
        return out
    source, target = minima[0][1], minima[1][1]
    best = {source: energies[source[0]][source[1]]}
    came: Dict[Tuple[int, int], Tuple[int, int]] = {}
    queue = [(best[source], source)]
    while queue:
        height, cell = heapq.heappop(queue)
        if cell == target:
            break
        if height > best.get(cell, math.inf):
            continue
        for other in near(*cell):
            up = max(height, energies[other[0]][other[1]])
            if up < best.get(other, math.inf):
                best[other] = up
                came[other] = cell
                heapq.heappush(queue, (up, other))
    if target not in best:
        return out
    path = [target]
    while path[-1] != source:
        path.append(came[path[-1]])
    path.reverse()
    top = max(path, key=lambda c: energies[c[0]][c[1]])
    out.update(top=top, top_energy=energies[top[0]][top[1]], path=path,
               source=source, target=target)
    return out
