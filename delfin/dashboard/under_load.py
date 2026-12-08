"""Deforming a structure by pulling on it, and letting it choose how to give.

A relaxed scan drives a coordinate somebody chose.  Its weakness is not that
it is slow or coarse, it is that the choice is a guess: measured on the
sixteen-atom Diels-Alder in :func:`delfin.dashboard.gfn_optimize.paths_disagree`,
the walk's summit and the bond that actually forms are 1.2 A apart in a
coordinate nobody was driving.  You cannot drive the coordinate that matters
until you know which one it is, and knowing that is most of the question.

So: do not drive one.  Hang a force on an atom, ramp it up, and relax at every
step.  What gives way is the structure's answer rather than the user's guess --
the path of least resistance under that load.  This is the general case of the
push the scan already has, which is the same thing along the axis of one pair.

The construction is the published one for mechanochemistry, *external force
explicitly included*: a constant force **F** on atom *i* deforms the surface to

    E'(x) = E(x) - sum_i F_i . x_i

and the geometry that minimises E' is the one where the internal gradient
carries the load.  What is *reported* is E at that geometry, never E' -- the
bias is how the structure was got to, not part of what it costs, the same
distinction the restraint-free energies in ``gfn_optimize`` are careful about.

Two things have to be true or nothing converges, and both are about the fact
that a molecule in free space has six directions in which it costs nothing to
move:

* A load with a net force accelerates the molecule.  E' is then unbounded
  below -- travelling in the direction of the net force lowers it for ever --
  and a minimiser walks the structure off to infinity without deforming it at
  all.
* A load with a net torque spins it, for the same reason.

Both are removed by projecting the load onto the space orthogonal to rigid
motion at the geometry it is applied to.  What is left deforms and nothing
else, and E' is then invariant under rigid motion, bounded, and minimisable.
The part that was removed is reported rather than silently dropped: it is
usually the user meaning "pull these apart" with one arrow, and a pair is what
they wanted.
"""

from __future__ import annotations

from typing import Any, Callable, Dict, List, Optional, Sequence, Tuple

import numpy as np

from . import climb as _climb
from . import gfn_optimize as _gfn


#: One Hartree per Bohr, in the kcal/mol/A the editor's forces are drawn in.
#:
#: The editor speaks in kcal/mol/A everywhere a force is shown -- the push
#: ramps from :data:`gfn_optimize.PUSH_FORCE_FROM` to ``PUSH_FORCE_TO`` in
#: them, and :data:`gfn_optimize.A_BOND_HOLDS` is what a bond withstands in
#: them -- so a load drawn by hand is in them too, and this is the only place
#: it becomes atomic units.
FORCE_IN_KCAL_PER_ANGSTROM = _climb.HARTREE_IN_KCAL / _climb.BOHR

#: How much of a load may be net force or torque before it is worth saying so.
#:
#: A share of the load's own size rather than an absolute: a gentle pull that
#: is 90 per cent net translation is doing nothing, and a hard one that is 2
#: per cent is doing what was asked.
RIGID_SHARE_WORTH_SAYING = 0.05

#: How far any one atom may travel while one level of the load settles, in A.
#:
#: A trust region, and it is about the method rather than about the chemistry:
#: L-BFGS's first step on a soft direction under a hard load can be enormous,
#: and a geometry a long way from anything chemical is where a semiempirical
#: method stops converging at all.  One level is a small step from the one
#: before it by construction, so this never binds on a walk that is going well.
MOST_A_LEVEL_MOVES = 0.8

#: And how far it may travel while the load comes off, in A.
#:
#: Wider, because this is the one step that is allowed to be large: a bond
#: that has just given lets two pieces fall away from each other, and the
#: trust region that keeps a *level* honest would stop that halfway and call
#: the result a minimum.
SETTLE_REACH = 3.0

#: How far the energy must have fallen from a peak it climbed first, into the
#: basin, before the ramp is allowed to say it has left a product behind, in
#: kcal/mol.  It separates a basin the walk crossed into from a dip in a
#: structure that is only being bent: the cyclohexane over-strained from its
#: chair in test_past_the_minimum_tells_a_product_from_a_deformation dips
#: 0.02 kcal/mol at its first level and 0.30 at its fifth, and is not a
#: product.  A butane pushed gauche to anti is: over 200 walks of
#: test_a_push_stops_at_a_conformational_product_not_past_it on 4 CPUs
#: (2026-10-16, conda-forge xtb 6.7.1, four threads, idle and under load) the
#: anti level sat 0.526 to 2.71 kcal/mol below the highest level before it.
#: The eight-level ramp samples the barrier wherever its levels land, so that
#: drop is the barrier as sampled, not the barrier, and 0.8 -- set from one
#: walk at 1.1 -- missed 4 of the 200.  A monotonic climb never arms this at
#: all: it has no level below one before it.
PAST_A_BARRIER = 0.4

#: And how far back up out of that basin, in kcal/mol, before the ramp is over
#: the product and only over-straining what is left.  Small, because past the
#: minimum every further level of force only bends a settled structure, and
#: the point of stopping is not to spend the walk finding out how far.
OUT_OF_THE_BASIN = 1.0


def past_the_minimum(energies: Sequence[float], *, fell: float,
                     rose: float) -> Optional[int]:
    """The index of a product minimum the ramp has climbed back out of, or None.

    A push ramps a force until a reaction happens, and past the product it
    only over-strains the structure -- so the walk should stop where the
    energy bottomed out.  A bond breaking is one such bottom and is caught on
    the bond graph; a reaction that leaves the bonding alone -- a ring
    flipping, a torsion turning over -- is caught here, on the energy, which is
    what "goes beyond the minimum" was about: a cyclohexane pushed to a
    lower conformer and then, level after level, over 190 kcal past it.

    *energies* are the levels in order.  The product is a level that is the
    lowest of everything from it on (the walk has found nothing lower since),
    with a level before it at least *fell* higher (a barrier crossed into its
    basin), and the latest level at least *rose* above it (the ramp is out of
    the basin and only straining what is left).  The first of these is
    returned.

    The floor is the lowest point after a barrier, not the lowest of the
    walk.  Taken as the lowest of the walk, a product above the reactant --
    a gauche-to-anti level settling 0.4 kcal/mol higher than the first level
    -- was never found, because the floor was the reactant the walk had
    already left (test_a_product_above_the_reactant_is_still_a_product).
    The structure as handed over is not a level and is not passed in: it is
    unrelaxed, and counted as a peak it made a walk that only relaxed and
    then climbed look like one that had crossed something
    (test_an_unrelaxed_start_is_not_a_barrier_the_walk_came_down).
    """
    values = [float(one) for one in energies]
    for index in range(1, len(values) - 1):
        floor = values[index]
        if floor > min(values[index:]):
            continue                    # something later went lower
        if max(values[:index]) - floor < fell:
            continue                    # no barrier crossed into it
        if values[-1] - floor < rose:
            return None                 # not yet clear of the product
        return index
    return None


def rigid_directions(coords: Any) -> np.ndarray:
    """The six ways a molecule can move without changing shape, orthonormal.

    Three translations and three rotations about the centre, as vectors in the
    3N space the forces live in.  A linear molecule has only two rotations and
    a single atom none at all; the ones that vanish come out as null vectors
    and are dropped, so the answer is however many there really are.

    Not mass weighted.  These are used to take the rigid part out of a *force*,
    and a force pattern that translates the molecule is one that is the same on
    every atom -- which is the unweighted vector.  Mass weighting belongs to
    normal modes, where the question is what the motion costs rather than what
    the load is.
    """
    xyz = np.asarray(coords, dtype=float).reshape(-1, 3)
    n = len(xyz)
    if n == 0:
        return np.zeros((0, 0))
    middle = xyz - xyz.mean(axis=0)
    basis = []
    for axis in range(3):
        one = np.zeros((n, 3))
        one[:, axis] = 1.0
        basis.append(one.ravel())
    for axis in range(3):
        turn = np.zeros(3)
        turn[axis] = 1.0
        basis.append(np.cross(turn, middle).ravel())
    kept: List[np.ndarray] = []
    for one in basis:
        for already in kept:
            one = one - float(one @ already) * already
        size = float(np.linalg.norm(one))
        # A rotation of a single atom about the axis it sits on, or of a linear
        # molecule about its own axis, is not a direction: it is zero, and
        # normalising it would be a division by nothing.
        if size > 1e-8:
            kept.append(one / size)
    return np.array(kept) if kept else np.zeros((0, 3 * n))


def deforming_part(forces: Any, coords: Any) -> Tuple[np.ndarray, float]:
    """The part of a load that deforms, and what share of it did not.

    Returns the projected forces and the share of the original that was rigid
    -- net push and net spin together -- as a number between 0 and 1.

    A load that is entirely rigid comes back as zeros and a share of 1: one
    arrow on one atom is exactly that, and it is worth knowing that it moves
    the molecule and bends nothing.
    """
    load = np.asarray(forces, dtype=float).ravel()
    size = float(np.linalg.norm(load))
    if size < 1e-12:
        return load.reshape(-1, 3), 0.0
    rigid = rigid_directions(coords)
    left = load.copy()
    for one in rigid:
        left = left - float(left @ one) * one
    return left.reshape(-1, 3), max(0.0, 1.0 - float(np.linalg.norm(left)) / size)


def _turned_onto(moved: Any, reference: Any) -> np.ndarray:
    """*moved* rotated and shifted to lie over *reference*, shape unchanged.

    Kabsch.  The load is made to deform and not to move, but a minimiser takes
    finite steps on a surface whose rigid invariance is exact only at the
    geometry the load was projected at -- so a long relaxation can still drift
    a little.  Putting the answer back where it started costs nothing and means
    the frames of a walk sit still on screen instead of swimming.
    """
    a = np.asarray(moved, dtype=float).reshape(-1, 3)
    b = np.asarray(reference, dtype=float).reshape(-1, 3)
    if len(a) != len(b) or len(a) < 2:
        return a
    here, there = a - a.mean(axis=0), b - b.mean(axis=0)
    u, _s, vt = np.linalg.svd(here.T @ there)
    turn = u @ vt
    if np.linalg.det(turn) < 0:
        u[:, -1] *= -1.0
        turn = u @ vt
    return here @ turn + b.mean(axis=0)


class _Loaded:
    """One structure, one engine, and a load that can be scaled."""

    def __init__(self, symbols, numbers, angstrom, method,
                 charge, uhf, solvent, cores):
        self.symbols = list(symbols)
        self.numbers = numbers
        self.bohr = np.asarray(angstrom, dtype=float) / _climb.BOHR
        # GFN-FF goes out through the command line even where the library is
        # there, for the reason Climb gives: in process it drops its topology
        # file into whatever directory the dashboard was launched from.
        fast = _climb.have_fast_gradients() and method != 'gfnff'
        maker = _climb._InProcess if fast else _climb._CommandLine
        self.engine = maker(self.numbers, self.bohr, method,
                            charge, uhf, solvent, cores)
        self.fast = bool(fast)

    def close(self) -> None:
        closer = getattr(self.engine, 'close', None)
        if callable(closer):
            try:
                closer()
            except Exception:
                pass


def _one_blas_thread():
    """This process's BLAS pools at one thread for the duration, if possible.

    threadpoolctl (a scikit-learn requirement) limits numpy's and scipy's
    OpenBLAS at run time; without it nothing changes. Measured 2026-10-16 on
    4 CPUs, a push walk of 1292 xtb gradients: 141 s with the pools at their
    default of one thread per CPU, 21 s at one; with CPUs to spare 23 s either
    way (tests/test_xtb_runs_without_competing_blas_threads.py).
    """
    try:
        from threadpoolctl import threadpool_limits
    except ImportError:
        import contextlib

        return contextlib.nullcontext()
    return threadpool_limits(limits=1, user_api='blas')


def relax_under_load(loaded: _Loaded, bohr: Any, forces: Any, *,
                     steps: int = 200, reach: Optional[float] = None,
                     should_stop: Optional[Callable[[], bool]] = None,
                     ) -> Dict[str, Any]:
    """Let the structure settle under a load it cannot move away from.

    *forces* are already the deforming part, in Hartree per Bohr, one row an
    atom.  Returns ``{'ok', 'bohr', 'energy', 'gradients', 'status'}`` where
    *energy* is the plain energy of the geometry it settled at -- not the
    biased one it was found by.

    L-BFGS with the analytic gradient, which is what makes this affordable: the
    engine answers energy and gradient together in one call, and a load level
    is a small displacement from the one before it, so a few dozen calls settle
    it.  Measured in :class:`delfin.dashboard.climb.Climb`, a gradient is about
    6 ms for sixteen atoms in process.
    """
    from scipy.optimize import minimize

    load = np.asarray(forces, dtype=float).ravel()
    start = np.asarray(bohr, dtype=float).ravel()
    spent = {'calls': 0, 'stopped': False, 'refused': 0}
    #: The last point the method could answer about, and its biased value.
    good: Dict[str, Any] = {'x': start.copy(), 'value': None}

    def biased(flat):
        if should_stop is not None and should_stop():
            spent['stopped'] = True
            # Nothing raises: a stop is not an error, and the geometry reached
            # so far is the answer.  Handing back a zero gradient is how a
            # minimiser is told it has arrived.
            return 0.0, np.zeros_like(flat)
        try:
            energy, gradient = loaded.engine(flat.reshape(-1, 3))
        except Exception:
            # A self-consistent field that did not converge is not a value,
            # and it is not always a mistake either: pull hard enough and the
            # bond goes, and two radicals are exactly where a closed-shell
            # method stops having an answer.  Refused as a wall rather than
            # raised -- uphill, with a gradient pointing back at the last
            # point that worked -- so the line search backs off instead of the
            # whole level ending on an exception.
            spent['refused'] += 1
            away = flat - good['x']
            floor = good['value'] if good['value'] is not None else 0.0
            return floor + 1.0 + float(away @ away), 2.0 * away
        spent['calls'] += 1
        flat_gradient = np.asarray(gradient, dtype=float).ravel()
        # E' = E - F.x, so dE'/dx = dE/dx - F.
        value = float(energy) - float(load @ flat)
        good['x'] = flat.copy()
        good['value'] = value
        return value, (flat_gradient - load)

    # A trust region, as bounds.  L-BFGS's first step on a soft direction under
    # a hard load can be enormous, and a geometry a long way from anything
    # chemical is where the method stops converging -- so the refusal above
    # would be doing all the work.  One level is a small step from the one
    # before it by construction, so a bound this wide never binds on a walk
    # that is going well and catches only the ones that are not.
    far = (MOST_A_LEVEL_MOVES if reach is None else float(reach)) / _climb.BOHR
    edges = [(float(v) - far, float(v) + far) for v in start]
    # One BLAS thread for this process while it drives xtb: the vectors here
    # are 3N long, and OpenBLAS's idle threads spin on the CPUs the next xtb
    # needs (_one_blas_thread).
    with _one_blas_thread():
        answer = minimize(biased, start, jac=True, method='L-BFGS-B',
                          bounds=edges,
                          options={'maxiter': int(steps), 'gtol': 1e-5,
                                   'ftol': 1e-12})
        settled = np.asarray(answer.x, dtype=float).reshape(-1, 3)
        try:
            # The plain energy of what it settled at, which is what is
            # reported. Asked again rather than taken from the last biased
            # call: the minimiser's last evaluation is not always the point
            # it returns.
            energy, _gradient = loaded.engine(settled)
            spent['calls'] += 1
            answered = True
        except Exception:
            answered = False
    if not answered:
        return {'ok': False, 'bohr': settled, 'energy': None,
                'gradients': spent['calls'], 'stopped': spent['stopped'],
                'refused': spent['refused'], 'converged': False,
                'status': 'the method had no answer for this geometry'}
    # Whether it ARRIVED is a separate answer from whether the method had an
    # energy for where it stopped.  L-BFGS-B stops at its iteration limit and
    # still has an energy there ("STOP: TOTAL NO. of ITERATIONS REACHED
    # LIMIT"), and a released ethane measured that way was published at
    # 4.87-4.90 A and +130 kcal/mol, on its way back rather than back.  A stop
    # is not an arrival either: ``biased`` hands the minimiser a zero gradient
    # when ``should_stop`` fires, so it reports success.
    converged = bool(getattr(answer, 'success', False)) and not spent['stopped']
    return {'ok': True, 'bohr': settled, 'energy': float(energy),
            'gradients': spent['calls'], 'stopped': spent['stopped'],
            'refused': spent['refused'], 'converged': converged,
            'status': str(getattr(answer, 'message', '') or '')}


def _rise_in_kcal(energy: Any, first: Any) -> float:
    """*energy* against the unloaded structure, in kcal/mol.

    The zero is the structure as it was handed over (:func:`walk_under_load`
    says why).  When the method had no answer for that structure there is
    nothing to be relative to, and every number of the walk reports 0.0
    alike -- the levels always did, and the settle raised ``TypeError`` on
    the subtraction instead.
    """
    if first is None:
        return 0.0
    return (float(energy) - float(first)) * _climb.HARTREE_IN_KCAL


def settled_pieces(loaded: _Loaded, bohr: Any) -> int:
    """How many separate structures *bohr* is, or 0 when it cannot be said.

    The shelf test, and it is :func:`climb.pieces_in` doing the work: the same
    covalent-radius bonding (:data:`gfn_optimize.BOND_STARTS_AT`) every other
    bonding question in this module is asked with.  More than one piece means
    there is no bond across the gap the load opened -- two radicals sitting
    apart, which is the shelf and not a product.

    Zero, never one, when the atom list is not at hand: a caller that cannot
    answer the question must not be told the answer.
    """
    symbols = getattr(loaded, 'symbols', None)
    if not symbols:
        return 0
    try:
        return int(_climb.pieces_in(_climb.xyz_document(
            list(symbols), np.asarray(bohr, dtype=float) * _climb.BOHR)))
    except Exception:
        return 0


def settle_the_load_off(loaded: _Loaded, settled_from: Any,
                        also_from: Optional[Dict[str, Any]] = None, *,
                        should_stop: Optional[Callable[[], bool]] = None,
                        ) -> Dict[str, Any]:
    """Let the structure settle with the load off, and keep the real product.

    A minimiser from one start finds the minimum of the basin that start
    belongs to, and a pulled-and-broken structure can have two of them: the
    recombined one and the shelf where two radicals sit apart.  Measured on an
    ethane pulled along its C-C under GFN2 with a ramp to 240 kcal/mol/A,
    released from the level it stopped at: 6.689 A apart and +130.2 kcal/mol,
    where a ramp to 200 or to 300 settles at 1.521 A and -0.2.  Same molecule,
    same arrows, opposite answer -- so the reported structure depended on where
    the ramp's ceiling was set rather than on the molecule.

    So a start on the near side of the break is offered as well -- *also_from*,
    the last level at which the structure was still bonded.  Measured, it finds
    the recombined minimum every time: 1.521 A from every start from 4.95 to
    5.60 A, where the loaded end alone settled anywhere from 4.5 to 6.2 A.

    WHO WINS.  Not the lower energy.  Choosing between the two starts on the
    plain energy keeps whichever landed lower, and a real product minimum --
    a ring opened to a diradical that stays bonded, an electrocyclic product
    sitting above the reactant it was pushed from -- is HIGHER than the relaxed
    reactant the pre-break start falls back into.  Measured on the walk this
    was reported against, that discarded the product and reported the reactant
    under the product's name.  So the pre-break start is used in one case only:
    when the loaded end settled on the shelf, i.e. as more than one piece by
    :func:`settled_pieces` -- no bond between the pulled fragments inside the
    covalent criterion the rest of the module uses.  Anything the loaded end
    settles that still holds together is the product, higher or lower.

    And when nothing broke there is nothing to ask twice: the second start is
    skipped entirely, which is both the honest answer (the loaded end *is* the
    structure, a ring flip or a torsion turned over has no pre-break level)
    and one relaxation instead of two.

    Only a settle that ARRIVED (``converged``) is an answer from its start:
    one that ran out of iterations is a geometry on its way down, so its
    pieces are not counted and it never wins over a start that arrived.
    When neither arrived the result says ``converged: False`` and the walk
    publishes nothing.

    Returns what :func:`relax_under_load` returns, plus ``settled_from``, which
    names the start the answer came from.
    """
    def _release(start: Any) -> Dict[str, Any]:
        start = np.asarray(start, dtype=float)
        return relax_under_load(loaded, start, np.zeros_like(start),
                                reach=SETTLE_REACH, should_stop=should_stop)

    def _arrived(answer: Dict[str, Any]) -> bool:
        return bool(answer.get('ok') and answer.get('energy') is not None
                    and answer.get('converged'))

    load_end = _release(settled_from)
    holds = _arrived(load_end)
    if also_from is None:
        # Nothing broke: the loaded end *is* the structure, and a second start
        # would be a relaxation of the same walk it already made.
        return _said(load_end, 'the load')
    pieces = settled_pieces(loaded, load_end['bohr']) if holds else 0
    if pieces == 1:
        # It broke, and what came back holds together: that is the product,
        # higher in energy than the reactant or not.  Not asked twice.
        return _said(load_end, 'the load')
    if should_stop is not None and should_stop():
        return _said(load_end, 'the load')

    near = _release(_turned_onto(
        np.asarray(_gfn.coordinates_of(also_from['xyz']),
                   float).reshape(-1, 3) / _climb.BOHR, loaded.bohr))
    near_holds = _arrived(near)
    if near_holds and settled_pieces(loaded, near['bohr']) == 1:
        # The near side found one piece where the shelf had more: recombined.
        return _said(near, 'before the bond gave')
    if holds and pieces != 0:
        # It settled as more than one piece and the near start did not put it
        # back together: the shelf stands.
        return _said(load_end, 'the load')
    # The shelf could not be read at all, which is not a reason to prefer
    # either start: the loaded end, which arrived.  Otherwise the loaded end
    # did not arrive, and the near side's answer is the one left -- arrived,
    # or carrying its own ``converged: False`` / ``ok: False`` so the walk
    # publishes nothing.
    if holds:
        return _said(load_end, 'the load')
    return _said(near, 'before the bond gave')


def _said(answer: Dict[str, Any], where: str) -> Dict[str, Any]:
    """*answer* with the start it came from named beside it."""
    out = dict(answer)
    out['settled_from'] = where
    return out


def walk_under_load(xyz_text: str, loads: Sequence[Dict[str, Any]],
                    method: str = 'gfn2', *,
                    charge: int = 0, uhf: int = 0,
                    solvent: Optional[str] = None, cores: int = 4,
                    steps: int = 20,
                    whole: bool = False,
                    force_from: Optional[float] = None,
                    force_to: Optional[float] = None,
                    on_point: Optional[Callable[[Dict[str, Any]], None]] = None,
                    should_stop: Optional[Callable[[], bool]] = None,
                    ) -> Dict[str, Any]:
    """Ramp a load from gentle to hard, and say what the structure did.

    *loads* is what the user drew: ``[{'atom': i, 'vector': (x, y, z)}]`` with
    the vector in kcal/mol/A.  The drawing sets the directions and how hard the
    arrows pull *relative to each other*; the ramp sets how hard the whole set
    pulls, from *force_from* to *force_to* geometrically -- the same shape of
    ramp, and the same two ends, as the push the scan already has.

    Returns ``{'ok', 'points', 'rigid', 'status'}``.  Each point is
    ``{'force', 'energy', 'xyz', 'gradients'}``: the strength of the largest
    arrow at that level in kcal/mol/A, the plain energy in kcal/mol against the
    first point, and the geometry.

    The load is projected once at each level, at the geometry it is applied to,
    so what is applied deforms and nothing else -- see :func:`deforming_part`.
    Every level starts from the geometry the level before it settled at, which
    is what makes each one cheap and what makes the sequence a path rather than
    a set of unrelated answers.
    """
    found = _climb._elements(xyz_text)
    if found is None:
        return {'ok': False, 'points': [], 'rigid': 0.0,
                'status': 'There is no structure to pull on.'}
    symbols = found['symbols']
    angstrom = np.asarray(found['angstrom'], dtype=float)
    n = len(symbols)
    if n == 0:
        return {'ok': False, 'points': [], 'rigid': 0.0,
                'status': 'There is no structure to pull on.'}

    drawn = np.zeros((n, 3))
    for one in loads or ():
        index = int(one.get('atom', -1))
        if 0 <= index < n:
            drawn[index] += np.asarray(one.get('vector') or (0.0, 0.0, 0.0),
                                       dtype=float)
    biggest = float(np.max(np.linalg.norm(drawn, axis=1))) if n else 0.0
    if biggest < 1e-9:
        return {'ok': False, 'points': [], 'rigid': 0.0,
                'status': 'No arrow has been drawn, so there is nothing to '
                          'pull with.'}
    shape = drawn / biggest          # directions and relative strengths

    low = float(force_from if force_from is not None else _gfn.PUSH_FORCE_FROM)
    high = float(force_to if force_to is not None else _gfn.PUSH_FORCE_TO)
    many = max(2, int(steps))
    growth = (high / low) ** (1.0 / (many - 1))

    loaded = _Loaded(symbols, found['numbers'], angstrom, method,
                     charge, uhf, solvent, cores)
    points: List[Dict[str, Any]] = []
    rigid_share = 0.0
    was_bonded: Any = None
    gave: Optional[Dict[str, Any]] = None
    settled: Optional[Dict[str, Any]] = None
    reached: Optional[Dict[str, Any]] = None
    #: The last level at which the starting bond graph was still intact.
    intact: Optional[Dict[str, Any]] = None
    try:
        here = loaded.bohr.copy()
        # The zero is the structure as it was handed over, unloaded.
        #
        # It used to be the first *level* -- already under the gentlest load --
        # so every energy in the walk was quoted against a structure that was
        # itself slightly bent, and the whole ramp was measured from somewhere
        # nobody had been.  Measured: an ethane pulled and released came back
        # at -0.05 kcal/mol against its own starting point, and the twentieth
        # was the reference relaxing, not the molecule.
        #
        # A single point and no relaxation: the structure the user handed over
        # is the structure they meant, and moving it to make a nicer zero is
        # answering about a molecule they did not ask about.
        try:
            first = float(loaded.engine(here)[0])
        except Exception:
            first = None
        for level in range(many):
            if should_stop is not None and should_stop():
                break
            strength = low * (growth ** level)
            # Projected at the geometry it is applied to: the rigid directions
            # turn with the molecule, so a load balanced at the start is not
            # balanced after it has bent.
            wanted = shape * strength / FORCE_IN_KCAL_PER_ANGSTROM
            forces, share = deforming_part(wanted, here)
            rigid_share = max(rigid_share, share)
            got = relax_under_load(loaded, here, forces,
                                   should_stop=should_stop)
            if not got.get('ok'):
                break
            # Back where it started, so a walk of these frames sits still on
            # screen rather than swimming: see :func:`_turned_onto`.
            here = _turned_onto(got['bohr'], loaded.bohr)
            point = {
                'force': strength,
                'energy': _rise_in_kcal(got['energy'], first),
                'xyz': _climb.xyz_document(
                    symbols, here * _climb.BOHR,
                    f'pulled at {strength:.0f} kcal/mol/A'),
                'gradients': int(got.get('gradients') or 0),
            }
            points.append(point)
            if on_point is not None:
                try:
                    on_point(point)
                except Exception:
                    pass
            if got.get('stopped'):
                break
            # What gave, and at what load.
            #
            # This is the answer, not a diagnostic.  A ramp is asked "which
            # bond goes first and how hard do I have to pull" -- the whole
            # reason for not driving a coordinate is that the first half of
            # that is not known in advance.  Measured on an ethane pulled
            # along its C-C under GFN2: it holds at 77 kcal/mol/A and is
            # broken by 113, which is where A_BOND_HOLDS says a bond gives.
            graph = _gfn.bond_graph(point['xyz'])
            if was_bonded is None:
                was_bonded = graph
                intact = point
            elif graph == was_bonded:
                intact = point
            elif gave is None:
                gave = {
                    'said': _gfn.graph_changed(was_bonded, graph, symbols),
                    'held': points[-2]['force'] if len(points) > 1 else None,
                    'broke': point['force'],
                }
            elif gave is not None and not whole:
                # One more level, and then stop.  A ramp goes from one settled
                # structure to the next: the bond gave, the pieces relaxed,
                # and that is a minimum.  Pressing again carries on from the
                # load it stopped at, which is the next one.
                #
                # Past the break the load is otherwise only drawing two pieces
                # apart -- every further level by the trust region -- and says
                # nothing new.  "Whole profile" is asking for exactly that:
                # the whole ramp, whatever gives on the way.
                break
            # And the same, on the energy, for a reaction that leaves the
            # bonding alone: a ring flip, a torsion turned over.  Past the
            # product minimum the load only over-strains it -- the cyclohexane
            # that ran 190 kcal past its own lower conformer -- so the walk
            # stops at the floor, and settles from there rather than from the
            # wreck at the far end of the ramp.
            if reached is None and gave is None and not whole:
                index = past_the_minimum(
                    [one['energy'] for one in points],
                    fell=PAST_A_BARRIER, rose=OUT_OF_THE_BASIN)
                if index is not None:
                    reached = points[index]
                    break
        # And then the load comes off.
        #
        # Every level is a minimum of the *loaded* surface, which is a real
        # thing and not the thing anybody wants to keep: it is a structure
        # held out of shape by a force that is about to stop existing.  Handed
        # back, it goes to Optimise and to the queue strained, and the energy
        # quoted for it is the energy of the strain as much as of the
        # chemistry.
        #
        # So the arrows are taken off and it settles once more.  That is the
        # far end of "from one minimum to the next", and it is what the walk
        # was for: the load is how the structure was got over the hill, not
        # part of where it landed.
        if points and not (should_stop is not None and should_stop()):
            # From the product, not from the overshoot.  Where the ramp
            # stopped at a minimum on the energy, *here* is a level or two
            # past it -- so the settle starts from the floor the walk found,
            # not from the strained geometry that told it the floor was
            # behind.  Released from the wreck at the far end instead, a
            # cyclohexane came back with three bonds rearranged; released from
            # the product it comes back to the product.
            settle_from = here
            if reached is not None:
                settle_from = _turned_onto(
                    np.asarray(_gfn.coordinates_of(reached['xyz']), float)
                    .reshape(-1, 3) / _climb.BOHR, loaded.bohr)
            free = settle_the_load_off(loaded, settle_from,
                                        intact if gave is not None else None,
                                        should_stop=should_stop)
            # Only a settle that arrived is published.  One still on its way
            # back is the load coming off but not yet gone; handed back as
            # None the caller keeps the loaded points and says so, a smaller
            # claim than a broken bond that was only mid-journey.
            if (free.get('ok') and free.get('energy') is not None
                    and free.get('converged')):
                rested = _turned_onto(free['bohr'], loaded.bohr)
                text = _climb.xyz_document(
                    symbols, rested * _climb.BOHR,
                    'pulled, and settled with the load off')
                # And whether anything survived the load coming off.
                #
                # This is the question, not a detail.  Measured on an ethane
                # pulled along its C-C under GFN2: at 164 kcal/mol/A the bond
                # is 4.899 A apart and the structure is 130 kcal/mol up, which
                # reads as a broken bond and a barrier.  Released, it comes
                # back to 1.521 A and -0.1 kcal/mol -- two radicals held apart
                # by a force recombine the moment the force stops, and all but
                # a tenth of a kcal/mol of that 130 was the strain of holding
                # them.  Reported without this, a pull says a bond broke every
                # time it is pulled hard enough, which is a claim about the
                # load and not about the molecule.
                settled = {
                    'xyz': text,
                    'energy': _rise_in_kcal(free['energy'], first),
                    'gradients': int(free.get('gradients') or 0),
                    'said': _gfn.graph_changed(
                        _gfn.bond_graph(points[0]['xyz']),
                        _gfn.bond_graph(text), symbols),
                }
    finally:
        loaded.close()

    if not points:
        return {'ok': False, 'points': [], 'rigid': rigid_share, 'gave': None,
                'settled': None,
                'status': 'The load could not be applied.'}
    return {'ok': True, 'points': points, 'rigid': rigid_share, 'gave': gave,
            'reached': reached, 'settled': settled, 'status': ''}
