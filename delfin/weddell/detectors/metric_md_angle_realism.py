#!/usr/bin/env python3
"""metric_md_angle_realism.py — flag D-M-D' coordination angles that lie far from
ANY realistic coordination-polyhedron angle, geometry-agnostic (User 2026-05-28
eye-validation: a Mo CN5 piano-stool crystal with an unrealistic P-Mo-C angle; not caught by coordgeom
because CN5 piano-stool isn't in the reference set, and not caught by `angles`
because that detector measures ligand-internal angles, not metal-centred ones).

Universal rule (geometry-only, model-free): for every pair of donors of every
metal, compute the D-M-D' angle and find the minimum deviation from the set of
CHEMICALLY REALISTIC coordination angles {72, 90, 109.47, 120, 144, 180} deg (these
cover TBP/SPY/OC/TPR/SAP/PBP/Td/SP all at once).  Anything farther than DEV_FLOOR
from ALL of these is unphysical (no real coordination geometry produces it).

Hapto exclusion: donors that are mutually pi-bonded (Cp/arene/eta2-alkene neighbours)
sit at small intra-hapto angles by construction; excluded via short donor-donor
distance.

FP-safe: validated FP->0 on clean COD, re-confirmed silent 0/33 on clean-CCDC TM
crystals (weddell calibration 2026-07-03).  Deterministic.  Localises to (M, D, D').

WEDDELL note: moved into the package (2026-07-03) and made IMPORT-PATH-FREE —
the module relies on `delfin` being importable, mirroring eye.py's own
`import delfin.manta._bond_decollapse as bd`.  No hard-coded machine path.
"""
from typing import List, Dict, Sequence
import numpy as np

import delfin.manta._bond_decollapse as bd  # noqa: E402  (path-free; provided by caller's sys.path)

# union of ideal D-M-D angles across all coordination polyhedra used in the project:
#   72  -> PBP equatorial (5-fold)
#   90  -> OC / SPY / TBP-eq-ax / TPR / SP-4
#   109.47 -> Td
#   120 -> TBP-equatorial / TPR / trigonal-planar
#   144 -> PBP equatorial-next-but-one
#   180 -> linear / OC-trans / TBP-axial / SP-4-trans
_IDEAL_ANGLES = np.array([72.0, 90.0, 109.4712, 120.0, 144.0, 180.0])
DEV_FLOOR_DEG = 25.0      # min deviation from any ideal that is still acceptable
HAPTO_DD_MAX = 1.70       # adjacent pi-donors (Cp/arene): closer than this counts as hapto
from delfin.manta import _elements as _EL  # noqa: E402  ONE M-D criterion (16.08.2026)
# 1.45 was a COMPENSATION for the missing metal radius in bd._COV.  Sixth and last
# module of the unification.  Default OFF -> unchanged 1.45.
MD_BOND_FACTOR = _EL.md_factor(1.45, "md_angle_realism")
_DONORS = {"N", "O", "S", "P", "C", "F", "Cl", "Br", "I", "Se", "As", "Te", "B", "Si"}


def md_angle_realism_violations(syms: Sequence[str], P) -> List[Dict]:
    P = np.asarray(P, dtype=float)
    n = len(syms)
    metals = [i for i in range(n) if bd._is_metal(syms[i])]
    if not metals:
        return []
    recs: List[Dict] = []
    for mi in metals:
        donors = []
        for di in range(n):
            if di == mi or syms[di] not in _DONORS or bd._is_metal(syms[di]):
                continue
            ideal = bd._ideal_bond(syms[mi], syms[di])
            d = float(np.linalg.norm(P[di] - P[mi]))
            if d < MD_BOND_FACTOR * ideal and d > 0.5:    # skip overlap (separate metric)
                donors.append(di)
        for a in range(len(donors)):
            for b in range(a + 1, len(donors)):
                i, j = donors[a], donors[b]
                # exclude hapto-adjacent (same pi-unit) -- they sit naturally at small angles
                d_ij = float(np.linalg.norm(P[i] - P[j]))
                if d_ij < HAPTO_DD_MAX:
                    continue
                vi = P[i] - P[mi]; vj = P[j] - P[mi]
                ni = np.linalg.norm(vi); nj = np.linalg.norm(vj)
                if ni < 1e-6 or nj < 1e-6:
                    continue
                ang = float(np.degrees(np.arccos(np.clip(np.dot(vi, vj) / (ni * nj),
                                                          -1.0, 1.0))))
                dev = float(np.min(np.abs(_IDEAL_ANGLES - ang)))
                if dev > DEV_FLOOR_DEG:
                    recs.append({"metal_idx": mi, "donor_i": i, "donor_j": j,
                                 "donor_syms": f"{syms[i]}/{syms[j]}",
                                 "angle": round(ang, 2),
                                 "dev_from_ideal": round(dev, 2),
                                 "verdict": "FLAG"})
    return recs


if __name__ == "__main__":
    # self-test: square-planar 90 deg -> 0 viol; squashed 50 deg angle -> 1 viol
    import sys
    syms = ["Pt", "N", "N", "N", "N"]
    P = np.array([[0, 0, 0], [2, 0, 0], [0, 2, 0], [-2, 0, 0], [0, -2, 0]])
    print("SP-4 90deg:", md_angle_realism_violations(syms, P))
    P[1] = [2 * np.cos(np.radians(50)), 2 * np.sin(np.radians(50)), 0]
    print("squashed 50deg:", md_angle_realism_violations(syms, P))
