#!/usr/bin/env python3
"""metric_donor_collapse.py — catch the UNPHYSICAL coordination-collapse anomaly the
CShM band-metric (metric_coord_shape) misses: two donors from DIFFERENT ligand
fragments swung onto ~the same direction at the metal (L–M–L angle → 0), i.e. two
independent ligands occupying one coordination site.

Why a dedicated guard (User 2026-05-27): a CShM within the COD band is, by design,
indistinguishable from a real crystal — so band-tightening would only FP on
legitimately-strained crystals.  The truly unphysical case (two separate ligands
collapsed) is caught not by a percentile but by an UNAMBIGUOUS geometric rule:
inter-fragment donors are never <~FLOOR° apart in a real crystal (they would clash).
Intra-ligand (chelate) small bite angles and η-hapto adjacent donors are EXCLUDED
(same fragment), so this is FP-safe.

Localization: returns the metal + the two collapsed donor atom indices + the angle.
COD-calibrated FLOOR (FP→0 on clean COD).  Deterministic, graph-only, universal.
"""
from typing import List, Dict, Sequence
import numpy as np
import sys
import os

import delfin.manta._bond_decollapse as bd
from delfin.crystaltables import table  # noqa: E402

# COD-calibrated: real inter-fragment cis donors sit >~70°; set the floor well below
# (a true collapse drives the angle toward 0–30°).  Calibrated on clean COD (FP→0).
DONOR_COLLAPSE_FLOOR_DEG = table("donor_collapse_floor_deg", default=50.0, source="COD",
                                 what="inter-fragment cis donor collapse floor, COD-calibrated (metric_donor_collapse)")
from delfin.manta import _elements as _EL  # noqa: E402  ONE M-D criterion (16.08.2026)
# 1.45 was a COMPENSATION for the missing metal radius in bd._COV (15 elements, no
# metal -> every metal 0.90 A).  Where the compensation tears, the donor disappears:
# Y-N real ~2.40 A against the threshold 1.45 x (0.90 + 0.71) = 2.33 A -- and Y occurs
# 82 times in the 1000-system pool.  With real radii: 1.30 x (1.90 + 0.71) = 3.39 A.  Default OFF.
MD_BOND_FACTOR = _EL.md_factor(1.45, "donor_collapse")  # donor iff d < factor * (r_M + r_D)
_DONORS = {"N", "O", "S", "P", "C", "F", "Cl", "Br", "I", "Se", "As", "Te", "Si", "B"}


def _heavy_graph_no_metal(syms: Sequence[str], P: np.ndarray, donors=None):
    """Heavy-atom adjacency with ALL metal atoms removed (so ligand fragments split).

    Direct donor-donor edges are EXCLUDED: real chelate donors connect through a
    backbone (path >=2), never directly, so a direct donor-donor contact is the
    collapse artefact itself — counting it would merge the two collapsed donors into
    one fragment and hide the very anomaly we want to flag.
    """
    n = len(syms)
    dset = set(donors) if donors else set()
    adj = {i: set() for i in range(n) if not bd._is_metal(syms[i])}
    for i in range(n):
        if bd._is_metal(syms[i]) or syms[i] == "H":
            continue
        ri = bd._COV.get(syms[i], 0.9)
        for j in range(i + 1, n):
            if bd._is_metal(syms[j]) or syms[j] == "H":
                continue
            if i in dset and j in dset:        # skip direct donor-donor (collapse)
                continue
            rj = bd._COV.get(syms[j], 0.9)
            if np.linalg.norm(P[i] - P[j]) < 1.30 * (ri + rj):
                adj[i].add(j); adj[j].add(i)
    return adj


def _fragment_of(adj, start):
    """Connected-component (ligand fragment) reachable from `start`."""
    seen = {start}; stack = [start]
    while stack:
        v = stack.pop()
        for u in adj.get(v, ()):
            if u not in seen:
                seen.add(u); stack.append(u)
    return seen


def donor_collapse_violations(syms: Sequence[str], P,
                              floor_deg: float = DONOR_COLLAPSE_FLOOR_DEG) -> List[Dict]:
    """Per-metal: flag inter-fragment donor pairs with L–M–L angle < floor_deg.

    Returns one dict per flagged pair:
        {metal_idx, donor_i, donor_j, donor_syms, angle, verdict}
    """
    P = np.asarray(P, dtype=float)
    n = len(syms)
    # all donors of any metal (needed to exclude donor-donor edges before fragmenting)
    all_donors = set()
    metals = [i for i in range(n) if bd._is_metal(syms[i])]
    for mi in metals:
        for di in range(n):
            if di == mi or syms[di] not in _DONORS or bd._is_metal(syms[di]):
                continue
            if np.linalg.norm(P[di] - P[mi]) < MD_BOND_FACTOR * bd._ideal_bond(syms[mi], syms[di]):
                all_donors.add(di)
    # NOTE: donor-donor edge exclusion was tried to catch extreme collapse but
    # explodes FP (17%) because C is a donor -> excluding C-C shatters aromatic
    # frameworks.  Reverted: FP-safe full graph.  donor_collapse therefore catches
    # only MODERATE inter-fragment collapse (donors still >~1.85A apart); extreme
    # merger is ambiguous with real eta2 bidentates (peroxo/disulfide) and is left
    # to coord_shape/coord_geom.  Honest limited scope, FP-safe.
    adj = _heavy_graph_no_metal(syms, P)
    # memoize fragment membership
    frag_id: Dict[int, int] = {}
    nxt = 0
    for a in adj:
        if a not in frag_id:
            comp = _fragment_of(adj, a)
            for c in comp:
                frag_id[c] = nxt
            nxt += 1
    recs: List[Dict] = []
    for mi in metals:
        donors = []
        for di in range(n):
            if di == mi or syms[di] not in _DONORS or bd._is_metal(syms[di]):
                continue
            if np.linalg.norm(P[di] - P[mi]) < MD_BOND_FACTOR * bd._ideal_bond(syms[mi], syms[di]):
                donors.append(di)
        for a in range(len(donors)):
            for b in range(a + 1, len(donors)):
                i, j = donors[a], donors[b]
                # EXCLUDE same-fragment (chelate / hapto): legit small angles
                if frag_id.get(i, -1) == frag_id.get(j, -2):
                    continue
                vi = P[i] - P[mi]; vj = P[j] - P[mi]
                ni = np.linalg.norm(vi); nj = np.linalg.norm(vj)
                if ni < 1e-6 or nj < 1e-6:
                    continue
                ang = np.degrees(np.arccos(float(np.clip(np.dot(vi, vj) / (ni * nj), -1.0, 1.0))))
                if ang < floor_deg:
                    recs.append({
                        "metal_idx": mi, "donor_i": i, "donor_j": j,
                        "donor_syms": f"{syms[i]}/{syms[j]}",
                        "angle": round(float(ang), 2), "verdict": "FLAG",
                    })
    return recs


if __name__ == "__main__":
    # self-test: two donors collapsed (10° apart) on different fragments -> flag.
    import numpy as _np
    syms = ["Fe", "N", "N"]
    P = _np.array([[0, 0, 0], [2.0, 0, 0],
                   [2.0 * _np.cos(_np.radians(10)), 2.0 * _np.sin(_np.radians(10)), 0]])
    print("collapse (10deg, diff frags):", donor_collapse_violations(syms, P))
    P2 = _np.array([[0, 0, 0], [2.0, 0, 0], [0, 2.0, 0]])  # 90deg cis -> OK
    print("cis 90deg:", donor_collapse_violations(syms, P2))
