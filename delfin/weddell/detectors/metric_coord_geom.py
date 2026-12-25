#!/usr/bin/env python3
"""metric_coord_geom.py — COORDINATION-POLYHEDRON geometry metric (2026-05-21).

Catches the blind spot where a metal is *coordinated* (right donor elements,
right M-D distances) but the *angular geometry* at the metal is wrong — e.g. a
CN6 with all six donors on one hemisphere instead of octahedral, or a CN4 that
is neither tetrahedral nor square-planar.

Mechanism (deterministic, graph-only):
  1. For each metal atom, collect donor atoms by distance:
        d(M,X) < _MD_FACTOR * _ideal_bond(M,X)   (default factor 1.65, because
        M-D covalent radii are unreliable; a 2.9 Å absolute cap also applies).
  2. η-coordination: donors that are mutually bonded heavy atoms forming a
     contiguous ring/face (a connected cluster of >=3 donors that are bonded to
     each other) are collapsed to a SINGLE coordination site at their centroid
     direction — so an η6-arene counts as ONE site, not six. This keeps the
     coordination number (CN) correct.
  3. CN = number of effective sites. Compute all site-M-site angles.
  4. Compare the angle multiset to the IDEAL polyhedron(s) for that CN, pick the
     BEST fit (minimum RMS angle deviation via greedy assignment of measured
     angles to ideal angles), and report that RMS deviation.
  5. Flag if best-fit RMS deviation exceeds the CCDC-calibrated tolerance.

Public API:
    coord_geom_violations(syms, P, tol=TOL_DEG) -> list
        returns one entry PER METAL whose best-fit RMS exceeds `tol`:
            [metal_idx, CN, best_polyhedron_name, rms_angle_dev_deg]

    coord_geom_report(syms, P) -> list
        returns one entry PER METAL (no threshold), for calibration:
            [metal_idx, CN, best_polyhedron_name, rms_angle_dev_deg]
"""
from __future__ import annotations

import sys
from typing import List, Sequence

import numpy as np

from delfin.manta._bond_decollapse import _ideal_bond, _is_metal, _COV  # noqa: E402

# ---------------------------------------------------------------------------
# Tuning constants (CCDC-calibrated — see calibration report)
# ---------------------------------------------------------------------------
from delfin.manta import _elements as _EL  # noqa: E402  ONE M-D criterion (16.08.2026)
from delfin.crystaltables import table
# 1.65 was a COMPENSATION for the missing metal radius in bd._COV -- the module docstring
# itself names the reason.  With real radii the factor drops to 1.30.  Default OFF.
_MD_FACTOR = _EL.md_factor(1.65, "coord_geom")   # M-D detection: d < factor * ideal_bond(M,X)
_MD_ABS_CAP = 2.90      # absolute M-D distance cap (Å)
_HAPTO_BOND_TOL = 0.45  # X-X bonded iff d < r_i+r_j+tol (covalent graph)
_HAPTO_MIN = 2          # >=2 mutually-bonded donors => collapse to one site
                        # (η2 alkene/allyl pairs AND ηn rings; chelate donors are
                        # NOT directly bonded so they stay as separate κ-sites)

# CCDC-calibrated angular tolerance (set so real crystal coordination spheres
# pass with ~0 false-positives; see metric_coord_geom_calibration report).
# COD-CORPUS RECALIBRATION 2026-05-21 (N=4000 cleaned real complexes):
# the old TOL_DEG=18.0 was the *p90* of real-structure best-fit RMS angle
# deviation -> it flagged 10.2% of real metals (Jahn-Teller, low-symmetry,
# distorted polyhedra are routinely 18-30 deg RMS).  Corpus percentiles:
# p50=8.3, p90=17.6, p95=21.4, p99=30.3, p99.9=43.5.  Set to 35.0 (~p99.7)
# -> per-metal FP ~0.3%, while still catching true topology-broken polyhedra
# (>>40 deg).  Justification: distortion is physical, not an artefact.
# COD-refit 2026-05-27: clean-COD rms p99.9=36.5 (35.0 gave 1.33% file-FP on n=1000);
# 37.0 -> ~0 FP. Unphysical donor-collapse is backstopped by the dedicated donor-angle
# guard, not by tightening this band (which would FP on legitimately strained crystals).
TOL_DEG = table("coord_geom_tol_deg", default=37.0, source="COD",
                what="polyhedron RMS angle tolerance, COD-refit 2026-05-27 (metric_coord_geom)")

# Hemispheric-imbalance limit (CN>=4): |Σ unit(M->site)| / CN.  A balanced real
# polyhedron is near 0; "all donors on one side" -> ~1.0.  On the valid CCDC set
# the max real value is 0.246 (the piano-stools, which lean toward their legs);
# 0.35 leaves a clean margin -> 0 FP.  This is the discriminator for the
# "metal coordinated but all donors on one hemisphere" blind spot, which an RMS
# angle deviation alone dilutes across the full pairwise-angle multiset.
# COD-CORPUS RECALIBRATION 2026-05-21: corpus imbalance p99=0.411,
# p99.5=0.463, p99.9=0.570.  Old 0.35 (~p97) flagged piano-stool / one-sided
# real geometries.  Set 0.50 (~p99.7) -> ~0.3% per-metal FP.
IMBALANCE_TOL = table("coord_geom_imbalance_tol", default=0.58, source="COD",
                      what="hemispheric-imbalance limit, COD-refit 2026-05-27 (metric_coord_geom)")   # COD-refit 2026-05-27: corpus imb p99.9=0.479-0.570; 0.50 still
#                        flagged ~1.3% (piano-stool / one-sided real geometries); 0.58 -> ~0 FP

# Ideal L-M-L angle sets per coordination number.  Each polyhedron lists the
# SORTED multiset of all pairwise vertex-center-vertex angles for the ideal
# geometry; the matcher greedily assigns measured angles to these ideals.
_IDEAL = {
    2: {
        "linear": [180.0],
        "bent": [109.5],          # rare but real (e.g. some main-group)
    },
    3: {
        "trigonal_planar": [120.0, 120.0, 120.0],
        "T_shape": [90.0, 90.0, 180.0],
        "pyramidal": [109.5, 109.5, 109.5],
        # half-sandwich CN3: one η-cap site + 2 legs (cap-leg ~125-130, leg-leg ~90)
        "piano_stool_2leg": [90.0, 128.0, 128.0],
    },
    4: {
        "tetrahedral": [109.5] * 6,
        "square_planar": [90.0, 90.0, 90.0, 90.0, 180.0, 180.0],
        "seesaw": [90.0, 90.0, 120.0, 90.0, 90.0, 180.0],
        # three-legged piano stool: one η-cap site + 3 legs.  leg-leg ~85,
        # cap-leg ~130 (calibrated to three reference half-sandwich crystals).
        "piano_stool_3leg": [85.0, 85.0, 85.0, 130.0, 130.0, 130.0],
    },
    5: {
        # trigonal bipyramidal: 3 equatorial(120) + 6 ax-eq(90) + 1 ax-ax(180)
        "trigonal_bipyramidal": [120.0, 120.0, 120.0,
                                 90.0, 90.0, 90.0, 90.0, 90.0, 90.0,
                                 180.0],
        # square pyramidal: 4 basal-basal cis(90) + 2 basal-basal trans(~150-180)
        # 4 apical-basal(~90-105). Use idealized C4v (basal angle 90, trans 150).
        "square_pyramidal": [90.0, 90.0, 90.0, 90.0,   # adjacent basal
                             150.0, 150.0,             # trans basal
                             100.0, 100.0, 100.0, 100.0],  # apical-basal
    },
    6: {
        "octahedral": [90.0] * 12 + [180.0] * 3,
        # trigonal prismatic: 6 ~81.8 (within-cap), 6 ~135.6, 3 ... use C3v ideal
        "trigonal_prismatic": [81.8, 81.8, 81.8, 81.8, 81.8, 81.8,
                              135.6, 135.6, 135.6, 135.6, 135.6, 135.6,
                              135.6, 135.6, 135.6],
    },
    7: {
        # pentagonal bipyramidal: 5 equatorial(72) cyclic + 10 ax-eq(90)
        # + 1 ax-ax(180) + 5 equatorial(144) second-neighbour
        "pentagonal_bipyramidal": ([72.0] * 5 + [144.0] * 5 +
                                  [90.0] * 10 + [180.0]),
        # capped octahedron / capped trigonal prism: approximate spread
        "capped_octahedral": ([78.0] * 9 + [120.0] * 9 + [160.0] * 3),
    },
    8: {
        "square_antiprism": ([74.0] * 8 + [120.0] * 12 + [142.0] * 8),
        "dodecahedral": ([73.0] * 8 + [120.0] * 12 + [145.0] * 8),
    },
}


def _covalent_bonded(syms: Sequence[str], P: np.ndarray, i: int, j: int) -> bool:
    ri = _COV.get(syms[i], 0.9)
    rj = _COV.get(syms[j], 0.9)
    d = float(np.linalg.norm(P[i] - P[j]))
    return d < ri + rj + _HAPTO_BOND_TOL


def _donor_indices(syms: Sequence[str], P: np.ndarray, mi: int) -> List[int]:
    """Atoms within M-D bonding distance of metal `mi` (excluding H, metals)."""
    donors = []
    for j in range(len(syms)):
        if j == mi or syms[j] == "H":
            continue
        d = float(np.linalg.norm(P[mi] - P[j]))
        if d < min(_MD_FACTOR * _ideal_bond(syms[mi], syms[j]), _MD_ABS_CAP):
            donors.append(j)
    return donors


def _collapse_hapto(syms: Sequence[str], P: np.ndarray,
                    mi: int, donors: List[int]) -> List[np.ndarray]:
    """Collapse contiguous donor clusters (η-rings/faces) to a single site.

    Returns a list of unit direction vectors (M -> site) — one per effective
    coordination site.  A cluster of >=_HAPTO_MIN mutually-bonded donors is
    represented by ONE direction = M -> cluster-centroid.  Isolated donors keep
    their own direction.
    """
    # Build adjacency among donors via the covalent graph.
    dset = set(donors)
    adj = {d: [] for d in donors}
    for a_i, a in enumerate(donors):
        for b in donors[a_i + 1:]:
            if _covalent_bonded(syms, P, a, b):
                adj[a].append(b)
                adj[b].append(a)
    # Connected components among donors.
    seen = set()
    sites: List[np.ndarray] = []
    for d in donors:
        if d in seen:
            continue
        comp = [d]
        seen.add(d)
        st = [d]
        while st:
            v = st.pop()
            for u in adj[v]:
                if u not in seen:
                    seen.add(u)
                    comp.append(u)
                    st.append(u)
        if len(comp) >= _HAPTO_MIN:
            # η-site: single direction toward centroid of the cluster.
            cen = np.mean([P[c] for c in comp], axis=0)
            vec = cen - P[mi]
            n = np.linalg.norm(vec)
            if n > 1e-6:
                sites.append(vec / n)
        else:
            # κ-donors (mono / small bridges that aren't a ring face): each is
            # its own site (a chelate's two donors are NOT bonded to each other
            # directly through a short edge, so they stay separate as intended).
            for c in comp:
                vec = P[c] - P[mi]
                n = np.linalg.norm(vec)
                if n > 1e-6:
                    sites.append(vec / n)
    return sites


def _pairwise_angles(dirs: List[np.ndarray]) -> List[float]:
    angs = []
    for a in range(len(dirs)):
        for b in range(a + 1, len(dirs)):
            c = float(np.clip(np.dot(dirs[a], dirs[b]), -1.0, 1.0))
            angs.append(float(np.degrees(np.arccos(c))))
    return angs


def _best_assignment_rms(measured: List[float], ideal: List[float]) -> float:
    """Min RMS deviation matching measured angles to ideal angles.

    Both lists have the same length (number of pairs is fixed by CN).  For small
    CN we brute-force the optimal assignment; for larger CN we use a sort-match
    heuristic (sorting both and pairing) which is optimal for the 1-D L2
    assignment problem (rearrangement inequality).
    """
    if len(measured) != len(ideal):
        # CN mismatch with this polyhedron's pair-count: not applicable.
        return float("inf")
    if not measured:
        return 0.0
    ms = sorted(measured)
    ids = sorted(ideal)
    diff = np.array(ms) - np.array(ids)
    return float(np.sqrt(np.mean(diff ** 2)))


def _coord_geom_eval(syms: Sequence[str], P: np.ndarray):
    """Yield (metal_idx, CN, best_poly, rms) for every metal in the structure."""
    P = np.asarray(P, dtype=float)
    metals = [i for i in range(len(syms)) if _is_metal(syms[i])]
    out = []
    for mi in metals:
        donors = _donor_indices(syms, P, mi)
        if len(donors) < 2:
            continue  # CN<2: no angle defined
        dirs = _collapse_hapto(syms, P, mi, donors)
        cn = len(dirs)
        if cn < 2:
            continue
        measured = _pairwise_angles(dirs)
        # Hemispheric imbalance (only meaningful for CN>=4; lower CN are
        # naturally one-sided, e.g. bent/T-shape).
        imb = (float(np.linalg.norm(np.sum(dirs, axis=0)) / cn)
               if cn >= 4 else 0.0)
        ideals = _IDEAL.get(cn)
        if not ideals:
            # CN with no tabulated ideal (e.g. CN>8): report rms = NaN,
            # name it 'unknown_CN<n>' (do not flag on RMS — undefined ideal —
            # but imbalance is still reported and can flag).
            out.append([mi, cn, f"unknown_CN{cn}", float("nan"), round(imb, 3)])
            continue
        best_name, best_rms = None, float("inf")
        for name, ideal in ideals.items():
            rms = _best_assignment_rms(measured, ideal)
            if rms < best_rms:
                best_rms, best_name = rms, name
        out.append([mi, cn, best_name, round(best_rms, 3), round(imb, 3)])
    return out


def coord_geom_report(syms: Sequence[str], P) -> List[list]:
    """All metals, no threshold (for calibration).
    Each entry: [metal_idx, CN, best_polyhedron, rms_angle_dev, imbalance]."""
    return _coord_geom_eval(syms, P)


def coord_geom_violations(syms: Sequence[str], P, tol: float = TOL_DEG,
                          imb_tol: float = IMBALANCE_TOL) -> List[list]:
    """Per-metal coordination-polyhedron violations.

    A metal is flagged if EITHER
      * the best-fit ideal-polyhedron RMS angle deviation exceeds `tol`, OR
      * the hemispheric imbalance (CN>=4) exceeds `imb_tol`  (all donors on one
        side — a wrong geometry the RMS deviation alone dilutes).

    Returns list of [metal_idx, CN, best_polyhedron, rms_angle_dev]  (per spec).
    NaN rms (undefined ideal CN) does not flag on RMS but can flag on imbalance.
    """
    res = []
    for mi, cn, name, rms, imb in _coord_geom_eval(syms, P):
        rms_bad = (rms == rms) and rms > tol     # rms==rms filters NaN
        imb_bad = imb > imb_tol
        if rms_bad or imb_bad:
            res.append([mi, cn, name, (rms if rms == rms else float("nan"))])
    return res


# ---------------------------------------------------------------------------
# CLI: run on a directory of XYZ (multi-frame supported, frame 0 used).
# ---------------------------------------------------------------------------
def _parse_xyz_frame0(path):
    lines = open(path).read().splitlines()
    n = int(lines[0].split()[0])
    syms, P = [], []
    for ln in lines[2:2 + n]:
        p = ln.split()
        if len(p) < 4:
            continue
        syms.append(p[0])
        P.append([float(p[1]), float(p[2]), float(p[3])])
    return syms, np.array(P, dtype=float)


def main(argv):
    import glob
    import os
    if not argv:
        print("usage: metric_coord_geom.py '<glob of .xyz files>'")
        return
    pat = argv[0]
    files = sorted(glob.glob(pat))
    print(f"# coord_geom on {len(files)} files  (tol={TOL_DEG}°)")
    for f in files:
        try:
            syms, P = _parse_xyz_frame0(f)
        except Exception as e:
            print(f"{os.path.basename(f)}: PARSE ERROR {e}")
            continue
        rep = coord_geom_report(syms, P)
        viol = coord_geom_violations(syms, P)
        tag = "FLAG" if viol else "ok"
        rows = "; ".join(f"M{r[0]}({syms[r[0]]}) CN{r[1]} {r[2]} "
                         f"rms={r[3]} imb={r[4]}" for r in rep)
        print(f"[{tag}] {os.path.basename(f)}: {rows}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main(sys.argv[1:]))
