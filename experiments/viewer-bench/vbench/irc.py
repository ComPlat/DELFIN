"""The harness's own mode follower: damped, mass-weighted steepest descent.

Independent of delfin's follow_the_mode_down on purpose: it is the judge's
way of asking where a saddle leads.
"""
from __future__ import annotations

from typing import Callable, Tuple

import numpy as np


def follow(x0, mode, gradient: Callable, masses, *, push: float = 0.05,
           step: float = 0.02, gtol: float = 4.5e-4, most: int = 2000):
    """Both ends from saddle *x0* (n,3) along +/- *mode*.

    *gradient(x)* returns (energy, gradient (n,3)) in any consistent units;
    *step* is the largest mass-weighted displacement per step.
    """
    x0 = np.asarray(x0, float)
    m = np.repeat(np.asarray(masses, float), 3).reshape(-1, 3)
    w = np.asarray(mode, float).reshape(-1, 3)
    w = w / np.linalg.norm(w)
    ends = []
    for sign in (1.0, -1.0):
        x = x0 + sign * push * w / np.sqrt(m / m.mean())
        e_old, g = gradient(x)
        lr = step
        for _ in range(most):
            if np.abs(g).max() < gtol:
                break
            d = -g / m
            d = d * (lr / max(np.linalg.norm(d), 1e-12))
            xn = x + d
            en, gn = gradient(xn)
            if en > e_old:
                lr *= 0.5
                if lr < 1e-6:
                    break
                continue
            x, e_old, g = xn, en, gn
            lr = min(lr * 1.2, step)
        ends.append(x)
    return ends[0], ends[1]
