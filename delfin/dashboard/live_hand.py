"""What the live hand's follower walks on between the answers of a drag.

Extracted from :mod:`climb` whole, with the sentences that explain the
numbers moved along with them.  These are the pieces of the live hand that
touch no gradient engine and no widget: the curvature memory one drag keeps
(:class:`SteerMemory` and :func:`_lbfgs_step`), the projection that takes the
molecule's rigid motion out of a force (:func:`_without_rigid_motion`), and
the pure geometry of a chosen coordinate -- its value and its gradient
(:func:`_coordinate_value`, :func:`_coordinate_gradient`) with the restraint
stiffness that drives it (:data:`STEER_COORD_K`).

:mod:`climb` re-exports every name here, so ``climb.SteerMemory`` and the
rest keep working exactly as their callers and tests already use them.
"""
from __future__ import annotations

import math

import numpy as np

#: The first guess at the curvature, Hartree/Bohr^2 (70 eV/A^2, the usual
#: starting value of a Cartesian L-BFGS).
STEER_ALPHA = 0.72


def _without_rigid_motion(force, bohr):
    """*force* with the whole molecule's translation and rotation taken out.

    A force on one atom of a free molecule moves the molecule: pulled with a
    constant force it simply follows the cursor bodily, and there is no
    equilibrium at all.  What a hand on an atom is asking about is how the
    molecule gives -- a torsion, a bond, an angle -- so the six rigid motions
    are removed and only the internal response is walked.  Turning or moving
    the whole structure is what the viewer's own rotate and move are for.
    """
    centred = bohr - bohr.mean(axis=0)
    basis = []
    for axis in range(3):
        one = np.zeros_like(bohr)
        one[:, axis] = 1.0
        basis.append(one)
    for axis in range(3):
        unit = np.zeros(3)
        unit[axis] = 1.0
        basis.append(np.cross(unit, centred))
    kept = []
    for vector in basis:
        vector = vector.copy()
        for done in kept:
            vector -= float((vector * done).sum()) * done
        size = float(np.sqrt((vector * vector).sum()))
        if size > 1e-8:                 # a linear molecule has one rotation fewer
            kept.append(vector / size)
    for done in kept:
        force = force - float((force * done).sum()) * done
    return force


class SteerMemory:
    """What the live hand's follower knows between the answers of one drag.

    The curvature it has learnt (L-BFGS pairs) and where it last stood.  It is
    only valid for the walk it was learnt on: an answer that starts anywhere
    else -- a new drag, a structure edited on the page, another atom held --
    starts afresh, so a caller can keep one for as long as it likes.
    """

    def __init__(self):
        self.reset()

    def reset(self):
        self.pairs = []
        self.where = None
        self.force = None
        self.held = None

    def follows(self, bohr, held):
        return (self.where is not None and self.held == tuple(held)
                and self.where.shape == bohr.shape
                and float(np.abs(self.where - bohr).max()) < 1e-4)


def _lbfgs_step(force, pairs, alpha=STEER_ALPHA):
    """The L-BFGS move for *force* (flattened), from the pairs (s, y, rho)."""
    q = -force.copy()
    coefficients = []
    for s, y, rho in reversed(pairs):
        a = rho * float(s @ q)
        coefficients.append(a)
        q -= a * y
    z = q / alpha
    for (s, y, rho), a in zip(pairs, reversed(coefficients)):
        b = rho * float(y @ z)
        z += s * (a - b)
    return -z


#: How stiff the restraint is that drives a chosen coordinate, per unit of it
#: -- see :func:`steer_coordinate`.  A distance is in Hartree/Bohr^2, an angle
#: and a torsion in Hartree/radian^2.  Stiff enough to hold the coordinate
#: near its target even where the surface pushes back hardest -- a C=C torsion's
#: own curvature at the twisted top is about 0.04 Hartree/rad^2, so this clears
#: it -- and the ceiling on the force it may apply is what keeps it a hand
#: rather than a clamp.
STEER_COORD_K = {'distance': 0.6, 'angle': 0.5, 'dihedral': 0.5}


def _coordinate_value(bohr, kind, atoms):
    """A distance (Bohr), angle or dihedral (radians) off the coordinates."""
    p = [np.asarray(bohr[int(a)], dtype=float) for a in atoms]
    if kind == 'distance':
        return float(np.linalg.norm(p[0] - p[1]))
    if kind == 'angle':
        u = p[0] - p[1]
        v = p[2] - p[1]
        cos = float(np.dot(u, v) / (np.linalg.norm(u) * np.linalg.norm(v)
                                    + 1e-12))
        return math.acos(max(-1.0, min(1.0, cos)))
    # dihedral, the same atan2 the rest of the editor measures it with
    b0 = p[0] - p[1]
    b1 = p[2] - p[1]
    b2 = p[3] - p[2]
    b1 = b1 / (np.linalg.norm(b1) + 1e-12)
    v = b0 - np.dot(b0, b1) * b1
    w = b2 - np.dot(b2, b1) * b1
    return math.atan2(float(np.dot(np.cross(b1, v), w)), float(np.dot(v, w)))


def _coordinate_gradient(bohr, kind, atoms):
    """d(coordinate)/d(positions), by finite difference over its own atoms.

    Only the two-to-four atoms the coordinate names move, so this is a handful
    of pure-geometry evaluations -- microseconds, no xtb -- and it is robust
    where an analytic dihedral gradient is fiddly at the degeneracies.  A
    dihedral wraps, so the difference is taken the short way round.
    """
    grad = np.zeros_like(np.asarray(bohr, dtype=float))
    step = 1e-5
    for a in atoms:
        a = int(a)
        for k in range(3):
            up = np.array(bohr, dtype=float)
            up[a, k] += step
            down = np.array(bohr, dtype=float)
            down[a, k] -= step
            hi = _coordinate_value(up, kind, atoms)
            lo = _coordinate_value(down, kind, atoms)
            diff = hi - lo
            if kind in ('angle', 'dihedral'):
                diff = (diff + math.pi) % (2 * math.pi) - math.pi
            grad[a, k] = diff / (2 * step)
    return grad
