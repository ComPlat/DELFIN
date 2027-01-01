"""A push (AFIR) from one structure, ended in a checked transition state.

The editor's scan mode ``push`` is Maeda and Morokuma's AFIR: a force ramps
from :data:`gfn_optimize.PUSH_FORCE_FROM` to :data:`PUSH_FORCE_TO` while every
pair the user named is held *a reach ahead of where it stands*, so what the
molecule feels is a force of a known size and not a coordinate dictated to it.
The ramp is geometric -- equal ratios, not equal steps -- because a reaction
gives way when the force exceeds what a bond holds, and bonds hold a force,
not a displacement (see the comment on :data:`PUSH_FORCE_FROM`).

This module lifts that loop out of the editor's closure so it can run
headless -- from a runner, a test, or a future press of the editor's own
button, which is what the reviewing session will wire.  The arithmetic is the
editor's, point for point:

* the ramp and its growth factor -- structure_editor.py:13746-13748;
* one push point, ``_push_once`` -- structure_editor.py:13750-13762, with
  :func:`gfn_optimize.push_constant` as its force constant and the target
  moved up with the structure each step, ``_push_target`` --
  structure_editor.py:13631-13663;
* the bisection that refines a step which fell through the crossing in one
  jump -- structure_editor.py:14050-14069 with ``_PUSH_JUMP`` /
  ``_PUSH_REFINE`` at 12986-12987;
* pricing each point against the restraint's own spring -- ``_priced`` --
  structure_editor.py:14005-14012 on :func:`gfn_optimize.restraint_energy`,
  whose residue agrees with an unconstrained single point to 0.0000 kcal/mol
  over a distance, an angle and a torsion (measured, as its docstring says);
  here the spring is reported as its own number beside the biased total, so
  the unbiased energy a caller wants is ``energy - restraint_energy``;
* a periodic coordinate kept on the branch its predecessor is on --
  :func:`editor_readings._on_the_same_turn`.

Differences from the editor loop, each of them deliberate:

1. ``topology`` is always ``None``.  The editor's ``_gfn_topology_dir``
   (structure_editor.py:8942) is a UI closure reading the charge and spin
   widgets; there is no callable equivalent to reuse, and passing a stale
   directory would optimise a molecule under another one's bonding -- the
   failure written on that function.  A headless caller who wants a frozen
   GFN-FF topology can extend the signature later.
2. no electronic-temperature ladder.  In the editor that ladder sits in the
   *walk* branch only (structure_editor.py:14115 is inside the ``else:`` of
   ``if pushing:``); a push never warms a point, so neither does this.
3. no thermal-budget ceiling and no crowded-geometry stop
   (structure_editor.py:14235-14245): both answer "what may be handed back
   into the editor's box at this temperature", which a headless path has no
   box for.  Every computed point is reported as computed.
4. the editor re-prices a one-step fall with ``_across``
   (structure_editor.py:13764) -- interpolated *held* points between the two
   geometries the fall bracketed -- because the picture wants points on the
   way over.  This module does not: the bisection above already narrows the
   *force*, and ``push_to_saddle`` hands the top to a real saddle optimiser,
   which is the finer instrument for the same segment.
5. when :func:`gfn_optimize.restraint_energy` cannot price the spring (it
   returns ``None`` -- a coordinate whose atoms left the structure), the
   editor falls back to an unbiased single point and remembers no bias
   (structure_editor.py:14005-14012).  This module takes the same single
   point and records the spring as 0.0, so that ``energy -
   restraint_energy`` is the unbiased energy at every point a caller reads.

Everything expensive is injectable: *optimize* stands for
:func:`gfn_optimize.optimize_with_gfn`, *to_saddle* for
:func:`saddle.neb_to_saddle`, *joins_of* for
:func:`saddle_joins.connects` -- which is what lets the tests pin the
ramp's numbers without xtb, and what will let the editor drive the same
loop.
"""

from __future__ import annotations

import math
from typing import Any, Callable, Dict, List, Optional

from delfin.common.units import HARTREE_TO_KCAL_MOL as _HARTREE_TO_KCAL

from . import editor_readings as _readings
from . import gfn_optimize as _gfn
from . import saddle as _saddle
from . import saddle_joins as _joins

#: What one push point costs: the editor's ``_SCAN_CYCLES``
#: (structure_editor.py:12623) -- enough cycles for one pushed step, which is
#: a short relaxation from a neighbouring geometry, not a from-scratch optimise.
SCAN_CYCLES = 60

#: A coordinate moving further than this in one pushed step means the
#: structure fell through the crossing between the two geometries rather than
#: over it in steps; the editor bisects the *force* to place the fall
#: (structure_editor.py:12986).
PUSH_JUMP = 0.35

#: How many bisections the editor is willing to spend placing one fall
#: (structure_editor.py:12987).
PUSH_REFINE = 3


def _value_in(xyz: str, entry: Dict[str, Any]) -> Optional[float]:
    """What a held coordinate measures on *xyz*, or None.

    The editor's ``_value_in`` (structure_editor.py:12702-12725) on the same
    arithmetic and the same shapes: atoms counted from zero, an angle in
    degrees, a dihedral from :func:`gfn_optimize._dihedral`.  It lives in the
    editor's closure and there is no importable copy, so it is reproduced
    here on the same primitives -- and pinned against them by a test that
    reads a known geometry.
    """
    here = _gfn.coordinates_of(xyz or '')
    atoms = [int(i) for i in (entry.get('atoms') or ())]
    if not atoms or any(i < 0 or 3 * i + 2 >= len(here) for i in atoms):
        return None
    at = [(here[3 * i], here[3 * i + 1], here[3 * i + 2]) for i in atoms]
    kind = entry.get('kind')
    if kind == 'distance' and len(at) == 2:
        return math.dist(at[0], at[1])
    if kind == 'angle' and len(at) == 3:
        first = [a - b for a, b in zip(at[0], at[1])]
        second = [a - b for a, b in zip(at[2], at[1])]
        one = math.sqrt(sum(v * v for v in first)) or 1.0
        two = math.sqrt(sum(v * v for v in second)) or 1.0
        cosine = sum(a * b for a, b in zip(first, second)) / (one * two)
        return math.degrees(math.acos(max(-1.0, min(1.0, cosine))))
    if kind == 'dihedral' and len(at) == 4:
        return _gfn._dihedral(at, 0, 1, 2, 3)
    return None


def _push_target(here: str, leg: Dict[str, Any]) -> Optional[float]:
    """Where a push holds its target: one reach ahead of where it stands.

    The editor's ``_push_target`` (structure_editor.py:13631-13663) exactly:
    the reach is :data:`gfn_optimize.PUSH_REACH` in Angstrom for a distance
    and :data:`gfn_optimize.PUSH_REACH_DEGREES` for an angle or torsion --
    the coordinate's own units, the bug that comment records -- and the floor
    of 0.2 belongs to a distance alone.  Because the target moves up with the
    structure at every step, the force the molecule feels is
    ``k * reach``-bounded at every point, which is what makes the ramp a ramp
    of *forces*.
    """
    now = _value_in(here, leg)
    if now is None:
        return None
    kind = str(leg.get('kind') or 'distance')
    way = -1.0 if float(leg['to']) < float(leg['from']) else 1.0
    reach = (_gfn.PUSH_REACH if kind == 'distance'
             else _gfn.PUSH_REACH_DEGREES)
    target = now + way * reach
    return max(0.2, target) if kind == 'distance' else target


def legs_for(pairs: Any, xyz: str) -> List[Dict[str, Any]]:
    """The pairs a caller names, as the editor's scan legs.

    Each pair is ``(atoms, mode)`` with atoms counted from zero and *mode*
    ``'together'`` or ``'apart'`` for a distance, ``'apart'`` meaning the
    coordinate is pushed upwards, ``'together'`` downwards -- the direction
    rule ``_push_target`` reads off ``from``/``to``.  The from/to pair carries
    the value the coordinate has now; a push dictates no end value, that is
    what sets it apart from a scan, so the two only say which way to lean.
    """
    legs = []
    for one in (pairs or ()):
        atoms = [int(i) for i in one[0]]
        kind = str(one[2]) if len(one) > 2 else 'distance'
        mode = str(one[1] if len(one) > 1 else 'apart').lower()
        entry = {'kind': kind, 'atoms': atoms}
        now = _value_in(xyz, entry)
        if now is None:
            raise ValueError(
                f'The push names atoms {atoms} as a {kind}, and this '
                'structure does not have them in that shape.')
        span = (_gfn.PUSH_REACH if kind == 'distance'
                else _gfn.PUSH_REACH_DEGREES)
        up = mode not in ('together', 'down', '-')
        if mode not in ('together', 'apart', 'down', '-', 'up', '+'):
            raise ValueError(f'Unknown push mode {one[1]!r}; a pair is '
                             "pushed 'together' or 'apart'.")
        entry['from'] = now
        entry['to'] = now + span if up else now - span
        legs.append(entry)
    return legs


def push_path(xyz: str, atoms_pairs: Any, *,
              method: str = 'gfn2', charge: int = 0, uhf: int = 0,
              solvent: Optional[str] = None, solvation_model: str = 'alpb',
              steps: int = 10,
              optimize: Optional[Callable[..., Dict[str, Any]]] = None,
              ) -> List[Dict[str, Any]]:
    """AFIR: ramp a force on *atoms_pairs* and hand back the path.

    Returns one dict per point -- the first being the structure as handed in,
    priced with no force on it -- each with:

    ``xyz``
        the geometry the force left there;
    ``energy``
        the total xtb reported there, in Hartree -- the molecule *plus*
        the restraint's spring, as xtb prices it;
    ``restraint_energy``
        that spring in Hartree, as :func:`gfn_optimize.restraint_energy`
        computes it for the very constraints that point was pushed with
        (``energy - restraint_energy`` is then the unbiased energy, the
        editor's ``_priced`` arithmetic, whose residue agrees with an
        unconstrained single point to 0.0000 kcal/mol);
    ``force``
        the model force the point was pushed at, in kcal/mol/A;
    ``value``
        the driven coordinate (the first pair) read back off the geometry,
        on the branch the previous point is on for a periodic coordinate.

    The ramp runs ``steps`` points from :data:`gfn_optimize.PUSH_FORCE_FROM`
    to :data:`gfn_optimize.PUSH_FORCE_TO` geometrically, and a step whose
    coordinate jumped further than :data:`PUSH_JUMP` is bisected in the force
    -- the same force, recomputed from where the step started -- up to
    :data:`PUSH_REFINE` times, so what is refined is the force and not the
    path.  A point xtb refuses ends the path there: what was computed stands,
    and :func:`push_to_saddle` reads the refusal off the returned points.
    """
    optimize = optimize or _gfn.optimize_with_gfn
    legs = legs_for(atoms_pairs, xyz)
    growth = (_gfn.PUSH_FORCE_TO / _gfn.PUSH_FORCE_FROM) ** (
        1.0 / max(1, int(steps) - 1))

    def push_once(here, hard):
        """One point of a push: the force applied, and what it did.

        The editor's ``_push_once`` (structure_editor.py:13750-13762): every
        leg held as a push with the constant ``push_constant(hard)`` and its
        target moved up with *here*.
        """
        asked = [
            {'kind': one['kind'], 'atoms': list(one['atoms']),
             'mode': 'push', 'force': _gfn.push_constant(hard),
             'value': _push_target(here, one)}
            for one in legs
        ]
        return asked, optimize(
            here, method, charge=charge, uhf=uhf,
            max_steps=SCAN_CYCLES, timeout=None,
            constraints=asked, solvent=solvent, solvation_model=solvation_model)

    def unbiased(here):
        """The energy of this geometry with no force on it (``_unbiased``,
        structure_editor.py:13983) -- a single point, same level."""
        got = optimize(here, method, charge=charge, uhf=uhf, timeout=None,
                       solvent=solvent, solvation_model=solvation_model,
                       optimise=False)
        return got.get('energy')

    def priced(got, applied):
        """(biased total, spring) for the point xtb just handed back.

        The spring is the editor's ``_priced`` arithmetic
        (structure_editor.py:14005-14012) kept as its own number rather than
        subtracted at once, so a caller can ask either question -- what the
        pushed molecule costs, or what the molecule costs.  Unpriceable
        spring (difference 5 in the module docstring): the unbiased single
        point stands as the energy and the spring records 0.0.
        """
        if got.get('energy') is None:
            return None, 0.0
        bias = _gfn.restraint_energy(got['xyz'], applied, _value_in)
        if bias is None:
            bare = unbiased(got['xyz'])
            return (None if bare is None else float(bare)), 0.0
        return float(got['energy']), float(bias)

    points: List[Dict[str, Any]] = []
    walked = xyz
    # The zero is the structure as it stands (structure_editor.py:14014-14031):
    # the first force is applied to *it*, so the first pushed point already
    # has a rise to show.  Read from the first point instead, a path that
    # crossed on its first step would show no crossing.
    base = unbiased(walked)
    if base is None:
        return points
    first_value = _value_in(walked, legs[0])
    points.append({'xyz': walked, 'energy': float(base),
                   'restraint_energy': 0.0,
                   'force': 0.0, 'value': first_value})
    force = _gfn.PUSH_FORCE_FROM
    for n in range(1, int(steps) + 1):
        was_at = _value_in(walked, legs[0])
        stood = force
        force = force * growth if n > 1 else force
        held, outcome = push_once(walked, force)
        tries = 0
        while (tries < PUSH_REFINE and outcome.get('ok')
               and force - stood > 0.1):
            # It fell through the crossing in one step.  Bisect from where
            # the step *started* (structure_editor.py:14061-14069).
            went = _value_in(outcome['xyz'], legs[0])
            if went is None or abs(went - was_at) <= PUSH_JUMP:
                break
            force = (stood + force) / 2.0
            held, outcome = push_once(walked, force)
            tries += 1
        if not outcome.get('ok') or outcome.get('energy') is None:
            break
        walked = outcome['xyz']
        energy, bias = priced(outcome, held)
        if energy is None:
            break
        reached = _value_in(walked, legs[0])
        # _on_the_same_turn reads a path of (value, ...) tuples, the editor's
        # shape; hand it exactly that.
        reached = _readings._on_the_same_turn(
            reached, [(p['value'],) for p in points], legs[0])
        points.append({'xyz': walked, 'energy': float(energy),
                       'restraint_energy': float(bias),
                       'force': float(force), 'value': reached})
    return points


def push_to_saddle(xyz: str, atoms_pairs: Any, *,
                   method: str = 'gfn2', charge: int = 0, uhf: int = 0,
                   solvent: Optional[str] = None,
                   solvation_model: str = 'alpb', steps: int = 10,
                   optimize: Optional[Callable[..., Dict[str, Any]]] = None,
                   to_saddle: Optional[Callable[..., Dict[str, Any]]] = None,
                   joins_of: Optional[Callable[..., Dict[str, Any]]] = None,
                   ) -> Dict[str, Any]:
    """Push from *xyz* until something gives, then check the saddle it gives.

    The AFIR idea in one call: the push finds where the reaction goes, the
    highest point of the path is the estimate of the top, an optimiser
    sharpens the estimate into a stationary point, and
    :func:`saddle_joins.connects` answers whether that stationary point is
    the transition state between where the push started and where it ended
    -- never called a transition state on an unchecked estimate.

    Returns :func:`saddle.neb_to_saddle`'s dict with the push's numbers
    beside it -- ``'push'`` (the path), ``'estimate'`` (the top's geometry),
    ``'barrier'`` (its unbiased rise over the start in kcal/mol),
    ``'stage'`` (``'push'``, ``'saddle'`` or ``'joins'``, how far it got) --
    plus ``'joins'`` from the check, in the shape
    :func:`saddle.path_to_saddle` documents.  ``ok`` is False with a
    ``status`` sentence when the push never crossed, when the top could not
    be climbed, or when the check says the saddle leads elsewhere; the
    numbers computed up to that point are in the answer either way.
    """
    to_saddle = to_saddle or _saddle.neb_to_saddle
    joins_of = joins_of or _joins.connects
    path = push_path(xyz, atoms_pairs, method=method, charge=charge,
                     uhf=uhf, solvent=solvent,
                     solvation_model=solvation_model, steps=steps,
                     optimize=optimize)
    if not path:
        return {'ok': False, 'stage': 'push', 'push': [],
                'status': ('It never started: the push has no starting '
                           'energy to measure from.')}
    # The top on the molecule, not on the pushed molecule: the estimate is
    # the point of highest energy *without the restraint* --
    # ``energy - restraint_energy``, which is what ``energy`` already is by
    # ``priced`` above (the editor's reason on ``_unbiased``: priced as it
    # stands, a path carries its own push in the barrier).  Taking the raw
    # biased maximum instead would aim the climb at wherever the spring was
    # stiffest.
    top = max(path, key=lambda p: p['energy'] - p['restraint_energy'])
    start = path[0]['xyz']
    last = path[-1]['xyz']
    numbers = {'stage': 'push', 'push': path, 'estimate': top['xyz'],
               'barrier': ((top['energy'] - top['restraint_energy'])
                           - path[0]['energy']) * _HARTREE_TO_KCAL,
               'force': top['force']}
    # A push that never crossed has nothing to climb: no bonding changed
    # along the way, so the top is the top of a deformation, not of a
    # reaction, and a saddle search from it would answer a question nobody
    # asked.  Said, not climbed.  A path that died at its first point is
    # this case too -- with one point, start and last are the same structure
    # and no crossing has happened.
    said = _gfn.graph_changed(_gfn.bond_graph(start), _gfn.bond_graph(last),
                              [line.split()[0]
                               for line in _gfn.atom_lines(last)])
    if not said:
        return dict(numbers, ok=False, joins='unknown', status=(
            'The push never crossed: the energy rose and fell without any '
            'bond forming or breaking along the path, so its highest point '
            'is a deformation, not a reaction. Raise the force (more steps) '
            'or push a different pair.'))
    return dict(numbers, **band_from_push(
        start, last, method, charge=charge, uhf=uhf, solvent=solvent,
        relax=optimize, to_saddle=to_saddle, joins_of=joins_of))


def band_from_push(start: str, landing: str, method: str = 'gfn2', *,
                   charge: int = 0, uhf: int = 0,
                   solvent: Optional[str] = None,
                   relax: Optional[Callable[..., Dict[str, Any]]] = None,
                   to_saddle: Optional[Callable[..., Dict[str, Any]]] = None,
                   joins_of: Optional[Callable[..., Dict[str, Any]]] = None,
                   same: Optional[Callable[[str, str], bool]] = None,
                   ) -> Dict[str, Any]:
    """The half of :func:`push_to_saddle` after the push, on given structures.

    Where the push landed, minimised, is the product; the band between
    the start and it finds the saddle.  Climbing from the push's highest
    point instead (OptTS on the lowest mode) was measured on the
    Baker-Chan set under GFN2, reactant only: 5 of 22 judged valid, against
    15 of 20 for the band (2026-12-22, bench push_bench / push_neb_bench).

    This stands apart so a caller that already walked a push can run it on
    the pair the push produced without pushing again: the editor's scan mode
    ``push`` has already paid for every gradient of the ramp, and the band
    from the same two structures -- its start and its landing -- is the same
    question the second half of this answers, measured the same way, the
    landing minimised here as :func:`push_to_saddle` has always minimised
    it.  What this must not do is push again.

    The returned dict holds ``'product'`` and ``'stage'`` beside whatever the
    saddle search and the joins check handed back -- the keys
    :func:`push_to_saddle` merges its push numbers into.

    *same* says whether the minimised landing is the start again (no band
    is run onto it); by default, the same bond graph.
    """
    relax = relax or _gfn.optimize_with_gfn
    same = same or (lambda one, other:
                    _gfn.bond_graph(one) == _gfn.bond_graph(other))
    to_saddle = to_saddle or _saddle.neb_to_saddle
    joins_of = joins_of or _joins.connects
    numbers: Dict[str, Any] = {'stage': 'saddle'}
    landed = relax(landing, method, charge=charge, uhf=uhf,
                   solvent=solvent, level=_gfn.OPTIMISE_LEVEL)
    if not landed.get('ok') or not landed.get('xyz'):
        return dict(numbers, ok=False, joins='unknown', status=(
            'Where the push landed could not be minimised, so there is no '
            'product to run a band to.'))
    last = landed['xyz']
    numbers['product'] = last
    if same(last, start):
        # Minimised, the landing fell back to the start.  A band between a
        # structure and itself is what made ORCA abort with "orca_main/
        # run.cpp, line 1557" on 7 of 20 single-bond pushes (Baker-Chan).
        return dict(numbers, ok=False, joins='unknown', status=(
            'Minimised, where the push landed falls back to the starting '
            'structure: no bond stays made or broken, so there is no '
            'reaction to run a band along. Push harder (more steps) or '
            'push another pair.'))
    climbed = to_saddle(start, last, method, charge=charge, uhf=uhf,
                        solvent=solvent)
    if not climbed.get('ok') or not climbed.get('xyz'):
        return dict(numbers, ok=False, joins='unknown',
                    status=(climbed.get('status')
                            or 'The saddle search did not run.'))
    count = (climbed.get('imaginary') or {}).get('count')
    if count is not None and count != 1:
        # Converged is not first-order: on Baker-Chan 24 the band ended at
        # -2194 and -102 cm-1 and still said ok.
        return dict(climbed, **numbers, ok=False, joins='unknown', status=(
            f'The band converged on a point with {count} modes going the '
            'wrong way, which is not a transition state.'))
    numbers['stage'] = 'joins'
    found = joins_of(climbed['xyz'], start, last, method, charge=charge,
                     uhf=uhf, solvent=solvent)
    joins = found.get('joins', 'unknown')
    return dict(climbed, **numbers, joins=joins, ok=joins == 'both',
                status=(None if joins == 'both' else _joins.sentence(found)))
