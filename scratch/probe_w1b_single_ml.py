#!/usr/bin/env python3
"""W1b probe 5: reproduce the single-too-short M-L test case directly and print the detector's
full result, to see why no finding comes out.  Read-only (no crystal data)."""
import numpy as np

from delfin.weddell.detectors import too_short_bond_w1 as W1

fl = W1.ml_floor("Ni", "N", "sigma")
mu = W1.ml_median("Ni", "N", "sigma")
print(f"floor={fl}  median={mu}  pad={W1.FLOOR_PAD}")

# _ml4(mu) then shorten bond 0-1 by (mu - (fl - 0.15))
dirs = np.array([[1, 1, 1], [1, -1, -1], [-1, 1, -1], [-1, -1, 1]], float)
dirs /= np.linalg.norm(dirs, axis=1, keepdims=True)
syms = ["Ni"] + ["N"] * 4
P = np.zeros((5, 3))
for k in range(4):
    P[1 + k] = dirs[k] * mu
d01 = float(np.linalg.norm(P[0] - P[1]))
u = (P[1] - P[0]) / d01
shift = mu - (fl - 0.15)
P[1] = P[0] + u * (d01 - shift)
print(f"d01 now = {float(np.linalg.norm(P[0]-P[1])):.4f}  (target {fl-0.15:.4f})")

r = W1.analyze_too_short_bond_w1(syms, P, "[Ni](N)(N)(N)(N)")
import json
print(json.dumps(r, indent=1, default=str))

# --- now through the verdict layer ---
import importlib
os = __import__("os")
os.environ["WEDDELL2_SHORT_BOND"] = "1"
import delfin.weddell.detectors.full_verdict as FV
importlib.reload(FV)
v = FV.run_full(syms, P, "[Ni](N)(N)(N)(N)")
print("per_detector:", {k: n for k, n in v["per_detector"].items() if n})
for f in v["findings"]:
    print("  merged:", f["type"], "| sources:", f.get("sources"), "| atoms:", f.get("atoms"))
os.environ.pop("WEDDELL2_SHORT_BOND", None)
importlib.reload(FV)
