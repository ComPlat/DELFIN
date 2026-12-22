"""The turn that keeps xtb 6.7.1's axis bug out of a gradient.

Extracted from :mod:`climb` whole, with the measurements that justify it
moved along with the code.  :func:`_lies_along_an_axis` notices the
structures the bug reaches, and :data:`_GENERIC_TURN` is the fixed rotation
the command-line engine turns them through on the way out -- and turns the
gradient back on the way in -- so the same numbers come back on every xtb.

:mod:`climb` re-exports every name here, so ``climb._GENERIC_TURN`` and the
rest keep working exactly as their callers and tests already use them.
"""
from __future__ import annotations

import numpy as np


def _lies_along_an_axis(bohr, within: float = 1e-5) -> bool:
    """Whether two atoms differ in only one Cartesian coordinate.

    Measured on the water of _GENERIC_TURN, the wrong gradient is there at a
    1e-8 Bohr offset and gone at 1e-6; the margin is a factor of ten more.
    """
    x = np.asarray(bohr, dtype=float)
    apart = np.abs(x[:, None, :] - x[None, :, :]) < within
    same = apart.sum(axis=-1) >= 2
    np.fill_diagonal(same, False)
    return bool(same.any())


def _generic_turn() -> np.ndarray:
    """A fixed rotation that lines no simple direction up with an axis."""
    axis = np.array([0.37, -0.61, 0.70])
    axis /= np.linalg.norm(axis)
    angle = 0.7853
    k = np.array([[0.0, -axis[2], axis[1]],
                  [axis[2], 0.0, -axis[0]],
                  [-axis[1], axis[0], 0.0]])
    return np.eye(3) + np.sin(angle) * k + (1.0 - np.cos(angle)) * (k @ k)


#: xtb 6.7.1 --grad answers a wrong gradient wherever two atoms (a heavy atom
#: among them) lie on a line parallel to a Cartesian axis -- measured: a water
#: with one O-H along x is 1.1e-2 Hartree/Bohr off the derivative of xtb's own
#: energy, with a net torque on a free molecule; the same water turned in the
#: plane is right to 3e-7, and a y offset of 1e-6 Bohr already clears it.
#: The energy is right, xtb 6.8.0 and tblite are right, and ideal polyhedra,
#: linear molecules and drawn structures are exactly the inputs that line up.
#: Energy and gradient are invariant under a rotation, so the command line is
#: handed the structure turned once by this fixed rotation and the gradient is
#: turned back: the same numbers on every xtb, the wrong one never reached.
#: Only such structures are turned: a climb is sensitive to the last digits of
#: its gradient (a 1e-7 change, at the level of xtb's own convergence, moves
#: where some of them end), so a structure that never met the error is handed
#: over exactly as before.
_GENERIC_TURN = _generic_turn()
