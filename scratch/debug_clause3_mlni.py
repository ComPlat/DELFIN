#!/usr/bin/env python
"""Ni-N sphere detail: detector report at normal and shortened distances, plus the
shipped Ni|N|sigma band, so the clause-3 M-L case is grounded in the numbers."""
import os, sys
import numpy as np
sys.path.insert(0, sys.argv[1])
import delfin as _d
assert _d.__file__.startswith(os.path.realpath(sys.argv[1])), _d.__file__
from delfin.weddell.detectors import too_short_bond_w1 as W1

mu = W1.ml_median("Ni", "N", "sigma")
lo = W1.ml_floor("Ni", "N", "sigma")
print(f"Ni|N|sigma band: mu={mu:.3f} lo={lo:.3f}")

def ml4(dist):
    dirs = np.array([[1,1,1],[1,-1,-1],[-1,1,-1],[-1,-1,1]], float)
    dirs /= np.linalg.norm(dirs, axis=1, keepdims=True)
    syms = ["Ni"] + ["N"]*4
    P = np.zeros((5,3))
    for k in range(4):
        P[1+k] = dirs[k]*dist
    return syms, P

for shift in (0.35, 0.45, mu-lo):
    syms, P = ml4(mu - shift)
    r = W1.analyze_too_short_bond_w1(syms, P, "[Ni](N)(N)(N)(N)")
    print(f"\nshorten {shift:.3f} -> M-N {mu-shift:.3f} A (floor {lo:.3f}):")
    print("  too_short:", [(b["ea"], b["eb"], b["d"], b["floor"]) for b in r["too_short"]][:2],
          f"({len(r['too_short'])} bonds)")
    print("  ml_systematic:", [(c.get("metal"), c.get("direction"), c.get("n")) for c in r["ml_systematic"]])
print("delfin measured:", _d.__file__)
