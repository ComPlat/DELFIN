#!/usr/bin/env python3
"""metric_fragment_fit.py — query a structure's BONDS / ANGLES / TORSIONS against the
active geometry reference (geometry_reference.get_reference(): the COD fragment library;
CCDC/CSD Mogul only on explicit opt-in, DELFIN_GEOM_REF=ccdc — SAME interface).

Mogul logic: flag a feature only when its value falls in a region real crystals
essentially never occupy for that local environment (smoothed density < DENSITY_MIN).
Multimodal-correct (a value between two populated modes is flagged).  Unique value vs
the rule-based metrics: TORSION realism (nothing else checks torsions vs real crystals)
+ environment-specific bond/angle misfits.  Localizes to atoms.  FP-safe.
"""
from typing import List, Dict, Sequence
import math
import os
import sys

import numpy as np

import delfin.manta._bond_decollapse as bd  # noqa: E402
from delfin.weddell.detectors.geometry_reference import get_reference  # noqa: E402

DENSITY_MIN = 0.0010       # flag if smoothed local density < 0.1% (FP-safe)


def _dihedral(p0, p1, p2, p3):
    b0 = p0 - p1; b1 = p2 - p1; b2 = p3 - p2
    b1n = b1 / (np.linalg.norm(b1) + 1e-12)
    v = b0 - np.dot(b0, b1n) * b1n
    w = b2 - np.dot(b2, b1n) * b1n
    return abs(math.degrees(math.atan2(np.dot(np.cross(b1n, v), w), np.dot(v, w))))


def fragment_fit_violations(syms: Sequence[str], P) -> List[Dict]:
    ref = get_reference()
    if not ref.available():
        return []
    P = np.asarray(P, dtype=float)
    n = len(syms)
    nheavy = sum(1 for s in syms if s != "H" and not bd._is_metal(s))
    if nheavy > 250:                 # large clusters/oligomers: skip (rare, fragment
        return []                    # stats not meaningful + avoids O(n) blow-up)
    adj = {i: [] for i in range(n)}
    recs: List[Dict] = []

    def lowdens(kind, key, value):
        d = ref.feature_density(kind, key, value)
        return d is not None and d < DENSITY_MIN

    for i, j in bd._geometric_bonds_frame(syms, P):
        if syms[i] == "H" or syms[j] == "H" or bd._is_metal(syms[i]) or bd._is_metal(syms[j]):
            continue
        adj[i].append(j); adj[j].append(i)
        key = "-".join(sorted((syms[i], syms[j])))
        if lowdens("bond", key, float(np.linalg.norm(P[i] - P[j]))):
            recs.append({"i": i, "j": j, "feat": "bond", "key": key, "verdict": "FLAG"})
    for b in range(n):
        nb = adj[b]
        for x in range(len(nb)):
            for y in range(x + 1, len(nb)):
                a, c = nb[x], nb[y]
                va = P[a] - P[b]; vc = P[c] - P[b]
                na = np.linalg.norm(va); nc = np.linalg.norm(vc)
                if na < 1e-6 or nc < 1e-6:
                    continue
                ang = math.degrees(math.acos(max(-1.0, min(1.0, float(np.dot(va, vc) / (na * nc))))))
                key = f"{syms[b]}|{len(nb)}|{'-'.join(sorted((syms[a], syms[c])))}"
                if lowdens("angle", key, ang):
                    recs.append({"center": b, "i": a, "j": c, "feat": "angle",
                                 "value": round(ang, 1), "verdict": "FLAG"})
    # torsions are O(n·deg³) — gate to moderate sizes (bonds/angles already done above)
    for b in (range(n) if nheavy <= 140 else range(0)):
        for c in adj[b]:
            if c <= b:
                continue
            for a in adj[b]:
                if a == c:
                    continue
                for d in adj[c]:
                    if d == b or d == a:
                        continue
                    eb, ec = syms[b], syms[c]
                    key = (f"{eb}|{ec}|{'-'.join(sorted((syms[a], syms[d])))}" if eb <= ec
                           else f"{ec}|{eb}|{'-'.join(sorted((syms[a], syms[d])))}")
                    if lowdens("torsion", key, _dihedral(P[a], P[b], P[c], P[d])):
                        recs.append({"i": a, "j": b, "k": c, "l": d, "feat": "torsion",
                                     "verdict": "FLAG"})
    return recs


if __name__ == "__main__":
    r = get_reference()
    print(f"fragment_fit using '{r.name}' reference (available={r.available()})")
