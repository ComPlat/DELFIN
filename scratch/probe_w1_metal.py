#!/usr/bin/env python
"""W1 metal-path probe: a hand-built M(N-donor)4 complex whose M-L distances I control.
Run from the worktree root (PYTHONPATH set).  Uses the module's OWN median/floor for the
detected bond kind, so the test is self-consistent regardless of how RDKit resolves the
donor kind (sigma vs me):
  clean          : every M-L at the shipped median  -> nothing fires
  too-short       : every M-L at median - 0.45      -> part (a) per-bond AND (b) fire
  systematic-only : every M-L at median - 0.295     -> (b) fires, (a) per-bond does NOT
                    (0.295 > margin 0.25 but still above the band low edge)
  single-tooshort : ONE M-L at median - 0.45        -> neither (a) nor (b) [not systematic]
"""
from __future__ import annotations

import os
import sys

import numpy as np

sys.path.insert(0, os.path.abspath(os.path.join(os.path.dirname(__file__), "..")))

from delfin.weddell.detectors import too_short_bond_w1 as W1  # noqa: E402

SMI = "[Ni](N)(N)(N)(N)"     # Ni + 4 N donors (neutral N -> sigma donors, 2 implicit H each)


def build(scaled):
    """Ni at the origin, 4 N tetrahedrally at distance `scaled`, heavy order Ni,N,N,N,N
    (the RDKit heavy order -> the identity map).  H are implicit in the SMILES only."""
    dirs = np.array([[1, 1, 1], [1, -1, -1], [-1, 1, -1], [-1, -1, 1]], float)
    dirs /= np.linalg.norm(dirs, axis=1, keepdims=True)
    syms = ["Ni"] + ["N"] * 4
    P = np.zeros((5, 3))
    for k in range(4):
        P[1 + k] = dirs[k] * scaled
    return syms, P


def main():
    bonds = W1.ml_bonds_from_smiles(SMI)
    kinds = {b["kind"] for b in bonds}
    print("M-L bonds:", len(bonds), "kinds:", kinds)
    kind = bonds[0]["kind"]
    mu = W1.ml_median("Ni", "N", kind)
    lo = W1.ml_floor("Ni", "N", kind)
    print(f"kind={kind}  mu={mu:.4f}  floor(lo)={lo:.4f}")
    assert len(bonds) == 4

    # clean
    syms, P = build(mu)
    r = W1.analyze_too_short_bond_w1(syms, P, SMI)
    print(f"clean (d=mu={mu:.3f}): mapped={r['mapped']} too_short={len(r['too_short'])} sys={len(r['ml_systematic'])}")
    assert r["mapped"] and not r["too_short"] and not r["ml_systematic"], r

    # too short: median - 0.45  -> below the floor (a) and systematic (b)
    d_ts = mu - 0.45
    syms, P = build(d_ts)
    r = W1.analyze_too_short_bond_w1(syms, P, SMI)
    print(f"too-short (d={d_ts:.3f} < lo={lo:.3f}): too_short={len(r['too_short'])} sys={len(r['ml_systematic'])}")
    assert r["too_short"], "part (a) must flag a below-floor M-L bond"
    assert all(b["source"] == "ml" for b in r["too_short"])
    assert len(r["ml_systematic"]) == 1 and r["ml_systematic"][0]["direction"] == "short", r["ml_systematic"]

    # systematic-only: median - 0.295  -> above the floor (a) silent, (b) fires
    d_sys = mu - 0.295
    syms, P = build(d_sys)
    r = W1.analyze_too_short_bond_w1(syms, P, SMI)
    print(f"systematic-only (d={d_sys:.3f} > lo={lo:.3f}, dev -0.295): too_short={len(r['too_short'])} sys={len(r['ml_systematic'])}")
    assert not r["too_short"], "part (a) must be SILENT above the floor"
    assert len(r["ml_systematic"]) == 1 and r["ml_systematic"][0]["direction"] == "short", r["ml_systematic"]

    # single too short: ONE bond at median - 0.45, the rest at median -> (a) flags that one,
    # (b) is SILENT (not all in the same direction)
    syms, P = build(mu)
    P[1] = P[0] + (P[1] - P[0]) * ((mu - 0.45) / mu)
    r = W1.analyze_too_short_bond_w1(syms, P, SMI)
    print(f"single-tooshort (bond1 d={mu-0.45:.3f}): too_short={len(r['too_short'])} sys={len(r['ml_systematic'])}")
    assert len(r["too_short"]) == 1 and r["too_short"][0]["a"] in (0, 1), r["too_short"]
    assert not r["ml_systematic"], "one off bond must NOT be systematic"

    # too LONG (mirror): all at mu + 0.45 -> (b) fires long, (a) silent (longer than floor)
    d_long = mu + 0.45
    syms, P = build(d_long)
    r = W1.analyze_too_short_bond_w1(syms, P, SMI)
    print(f"systematic-long (d={d_long:.3f}): too_short={len(r['too_short'])} sys={len(r['ml_systematic'])} dir={r['ml_systematic'][0]['direction'] if r['ml_systematic'] else None}")
    assert not r["too_short"]
    assert len(r["ml_systematic"]) == 1 and r["ml_systematic"][0]["direction"] == "long"

    print("METAL PROBE OK")


if __name__ == "__main__":
    main()
