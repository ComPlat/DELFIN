#!/usr/bin/env python
"""Ligand-specific geometry detector — chemistry-rich, ligand-class-aware checks.

Universal, geometry-only (no SMILES/refcode hardcodes). Ligand classes are
identified from the 3D topology (covalent neighbour graph) only.

Detection classes
-----------------

1. NHC (N-Heterocyclic Carbene, imidazol-2-ylidene)
   ----------------------------------------------------
   5-membered ring with the canonical pattern  N=C(carbene) - N=C - C=
   The carbene C is bonded to a metal and to two ring nitrogens.

   Metric:
     - n_c_n_angle (ring N-C(carbene)-N)        EXPECTED 100..115 deg (sp2)
     - ring_oop_max (max out-of-plane of ring atoms vs least-squares plane)
     - flag = 'ok' if both inside thresholds, else 'bad_*' codes.

2. Carbonyl (M-CO terminal vs bridging-mu2)
   -----------------------------------------
   C atom bonded to >=1 metal and to one O atom (degree 2 to C).

   Metric:
     - c_o_bond (C=O distance)
     - n_metal_bonds (# of metals within bond range to that C)
     - mode = 'terminal' (1 metal) | 'bridging' (2+ metals)
     - flag = 'ok' if c_o_bond fits expected range for that mode, else
       'co_too_long' / 'co_too_short' / 'co_mismatch_mode'.

3. Oxoanions (Nitrate NO3-, Sulfate SO4 2-, Carbonate CO3 2-)
   ----------------------------------------------------------
   Detect a central atom (N/S/C) bonded to ONLY oxygens (degree==3 for N/C,
   degree==4 for S; the 'bonded only to O' rule disambiguates from amide N
   etc.).

   Metric:
     - n_o_mean (mean central-O distance)
     - max_oop  (max out-of-plane for trigonal anions; not used for SO4)
     - max_angle_dev (max |angle - 109.5| for SO4 only)
     - flag = 'ok' / 'bad_planarity' / 'bad_bond_len' / 'bad_tetrahedral'.

4. Tolman cone half-angle (PR3 phosphine)
   ---------------------------------------
   P atom with 3 substituents (degree==4 if M-P present, else 3) bonded to a
   metal. Cone half-angle theta/2 is the maximum angle between the M->P axis
   and any peripheral atom of the substituent (R3, R2, R, terminal H).

   Metric:
     - cone_halfangle (max half-angle, degrees)
     - phosphine_class = 'PMe3' / 'PPh3' / 'PCy3' / 'PR3' (heuristic by
       neighbour-of-P element pattern)
     - expected, deviation reported when class is identifiable.

5. Aromatic-ring-shape patterns
   ------------------------------
   Detect rings of size 5 or 6 from the bond graph. Classify by element
   composition:
     - pyrrole   (5-ring, 1 N, planar)
     - imidazole (5-ring, 2 N, planar) — distinct from NHC by N-C-N angle
       (imidazolium/imidazole free is ~108-112 with H; NHC bonded to M)
     - pyridine  (6-ring, 1 N)
     - benzene   (6-ring, 0 N)
     - carbazol  (composite: 5-ring fused to two 6-rings, shares atoms)
   Metric: planarity (ring_oop_max).

CLI
---
    python find_ligand_specific.py <archive-dir> \
        --output <archive-dir>_ligspecific.jsonl

Read-only.
"""
from __future__ import annotations

import argparse
import json
import math
import os
import sys
from pathlib import Path
from typing import Dict, Iterable, List, Optional, Sequence, Tuple

# Reuse XYZ multi-frame parser
from delfin.weddell.detectors.find_triangle_h import parse_multiframe_xyz  # noqa: E402
from delfin.weddell.detectors._frame_invariant import invariant_plane_fit as _frame_invariant_plane  # noqa: E402

# --- Calibration-YAML wiring (canonical: config/detector_thresholds.yaml) ----
# Detector name: "ligand_specific"
# YAML key map (metric -> stat-key inside a pair-slot):
#   nhc_n_c_n_angle / "*":         p_low/p_high (-> 100/115 deg)
#   nhc_ring_oop_max / "*":        p_high (-> 0.10)
#   carbonyl_terminal_co / "*":    p_low/p_high (-> 1.10/1.18)
#   carbonyl_bridging_co / "*":    p_low/p_high (-> 1.15/1.25)
#   nitrate_n_o / "*":             p_low/p_high (-> 1.18/1.32)
#   nitrate_oop_max / "*":         p_high (-> 0.05)
#   carbonate_c_o / "*":           p_low/p_high (-> 1.20/1.36)
#   carbonate_oop_max / "*":       p_high (-> 0.05)
#   sulfate_s_o / "*":             p_low/p_high (-> 1.40/1.58)
#   sulfate_angle_dev_max / "*":   p_high (-> 8.0)
#   perchlorate_cl_o / "*":        p_low/p_high (-> 1.35/1.55)
#   perchlorate_angle_dev_max / "*": p_high (-> 8.0)
#   chlorate_cl_o / "*":           p_low/p_high (-> 1.40/1.60)
#   tolman_dev_max / "*":          p_high (-> 8.0)
#   ring_oop_max / "*":            p_high (-> 0.15)
#   bond_factor / "*":             p_high (-> 1.30)
def _runtime_thresholds(metric: str) -> dict:
    """Returns YAML-overrides for this detector+metric, or {} if no YAML."""
    from delfin.weddell.detectors.calibration_framework import load_runtime_thresholds_for  # noqa: E402
    return load_runtime_thresholds_for("ligand_specific", metric)

def _t(metric: str, key: str, default):
    """Get threshold: YAML wins if present, else default."""
    return _runtime_thresholds(metric).get(key, default)


def _t_range(metric: str, default_lo: float, default_hi: float, key: str = "*"):
    """Get a (lo, hi) range threshold from YAML; fall back to defaults."""
    slot = _t(metric, key, {})
    return (
        float(slot.get("p_low", default_lo)),
        float(slot.get("p_high", default_hi)),
    )


def _t_scalar(metric: str, default: float, key: str = "*", stat: str = "p_high"):
    """Get a scalar threshold from YAML; fall back to default."""
    slot = _t(metric, key, {})
    val = slot.get(stat)
    return float(val) if val is not None else default


# -------- Calibration thresholds --------------------------------------------

LIGAND_THRESHOLDS = {
    "nhc_n_c_n_angle": (99.0, 118.0),      # clean p0.1..p99.9 (was 100/115) -- ligspec FP audit 2026-07-15
    "nhc_ring_oop_max": 0.18,              # aromatic imidazol-2-ylidene, clean p99.9 (was 0.10)
    "nhc_ring_oop_max_sat": 0.25,          # saturated imidazolidin-2-ylidene legitimately puckers, clean p99.9
    "carbonyl_terminal_co": (1.10, 1.18),
    "carbonyl_bridging_co": (1.15, 1.25),
    "nitrate_oop_max": 0.10,               # match validated find_nitrate_geometry (was 0.05)
    "nitrate_n_o": (1.15, 1.40),           # coordinated M-O-N lengthening; validated (was 1.18/1.32)
    "carbonate_oop_max": 0.10,             # (was 0.05)
    "carbonate_c_o": (1.15, 1.40),         # coordinated/protonated bicarbonate C-OH (was 1.20/1.36)
    "sulfate_angle_dev_max": 11.0,         # clean p99.9=10.9 (was 8.0)
    "sulfate_s_o": (1.37, 1.61),           # clean p0.1..p99.9 (was 1.40/1.58)
    "perchlorate_angle_dev_max": 20.0,     # ubiquitous rotational-disorder tail (was 8.0)
    "perchlorate_cl_o": (1.24, 1.55),      # disorder-broadened p0.1 (was 1.35/1.55)
    "chlorate_cl_o": (1.40, 1.60),
    "tolman_dev_max": 8.0,
    "ring_oop_max": 0.15,
}

# Tolman cone literature values (degrees) for monodentate phosphines
TOLMAN_REF = {
    "PMe3": 118.0,
    "PPh3": 145.0,
    "PCy3": 170.0,
    "PEt3": 132.0,
    "P(OMe)3": 107.0,
    "P(OPh)3": 128.0,
}


# -------- Element / bond metadata -------------------------------------------

# Covalent radii (Pyykko, in A) used for bond detection. Reduced set.
COV_R = {
    "H": 0.31, "C": 0.76, "N": 0.71, "O": 0.66, "F": 0.57,
    "P": 1.07, "S": 1.05, "Cl": 1.02, "B": 0.84, "Si": 1.11,
    "Br": 1.20, "I": 1.39, "Se": 1.20, "Te": 1.38,
    # 3d
    "Sc": 1.70, "Ti": 1.60, "V": 1.53, "Cr": 1.39, "Mn": 1.39,
    "Fe": 1.32, "Co": 1.26, "Ni": 1.24, "Cu": 1.32, "Zn": 1.22,
    # 4d
    "Y": 1.90, "Zr": 1.75, "Nb": 1.64, "Mo": 1.54, "Tc": 1.47,
    "Ru": 1.46, "Rh": 1.42, "Pd": 1.39, "Ag": 1.45, "Cd": 1.44,
    # 5d
    "La": 2.07, "Hf": 1.75, "Ta": 1.70, "W": 1.62, "Re": 1.51,
    "Os": 1.44, "Ir": 1.41, "Pt": 1.36, "Au": 1.36, "Hg": 1.32,
    # main
    "Al": 1.21, "Ga": 1.22, "Ge": 1.20, "As": 1.19, "Sn": 1.39, "Sb": 1.39, "Pb": 1.46, "Bi": 1.48,
    "Na": 1.66, "K": 2.03, "Ca": 1.76, "Mg": 1.41, "Sr": 1.95, "Ba": 2.15,
}
COV_R_DEFAULT = 1.50

METALS = {
    "Sc", "Ti", "V", "Cr", "Mn", "Fe", "Co", "Ni", "Cu", "Zn",
    "Y", "Zr", "Nb", "Mo", "Tc", "Ru", "Rh", "Pd", "Ag", "Cd",
    "La", "Hf", "Ta", "W", "Re", "Os", "Ir", "Pt", "Au", "Hg",
    "Na", "K", "Ca", "Mg", "Sr", "Ba", "Al", "Ga", "Sn", "Pb", "Bi",
}

# bond cutoff = (r1 + r2) * BOND_FACTOR
BOND_FACTOR_LIGHT = 1.30   # H/C/N/O/F bond detection
BOND_FACTOR_METAL = 1.30   # M-X (donor) bond detection — looser
BOND_FACTOR_DEFAULT = 1.30


# -------- Geometry helpers ---------------------------------------------------

Vec3 = Tuple[float, float, float]


def vsub(a: Vec3, b: Vec3) -> Vec3:
    return (a[0] - b[0], a[1] - b[1], a[2] - b[2])


def vadd(a: Vec3, b: Vec3) -> Vec3:
    return (a[0] + b[0], a[1] + b[1], a[2] + b[2])


def vscl(a: Vec3, s: float) -> Vec3:
    return (a[0] * s, a[1] * s, a[2] * s)


def vdot(a: Vec3, b: Vec3) -> float:
    return a[0] * b[0] + a[1] * b[1] + a[2] * b[2]


def vcross(a: Vec3, b: Vec3) -> Vec3:
    return (
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    )


def vnorm(a: Vec3) -> float:
    return math.sqrt(vdot(a, a))


def vunit(a: Vec3) -> Optional[Vec3]:
    n = vnorm(a)
    if n < 1e-9:
        return None
    return (a[0] / n, a[1] / n, a[2] / n)


def dist(p: Vec3, q: Vec3) -> float:
    return math.sqrt((p[0] - q[0]) ** 2 + (p[1] - q[1]) ** 2 + (p[2] - q[2]) ** 2)


def angle_deg(a: Vec3, b: Vec3, c: Vec3) -> Optional[float]:
    """Angle a-b-c in degrees."""
    u = vsub(a, b)
    v = vsub(c, b)
    nu, nv = vnorm(u), vnorm(v)
    if nu < 1e-9 or nv < 1e-9:
        return None
    cosa = vdot(u, v) / (nu * nv)
    cosa = max(-1.0, min(1.0, cosa))
    return math.degrees(math.acos(cosa))


def least_squares_plane(points: Sequence[Vec3]) -> Optional[Tuple[Vec3, Vec3]]:
    """Return (centroid, unit_normal) of best-fit plane through points.

    Uses 3x3 covariance + power iteration for the smallest eigenvalue
    (eigenvec of smallest eigenvalue ~ plane normal).
    """
    n = len(points)
    if n < 3:
        return None
    if os.environ.get("WEDDELL2_ORIENT_INVARIANT", "0") == "1":
        # WEDDELL2 W29: the invariant centred-SVD fit; the row-cross candidate set
        # below re-ties under a rigid transform and falls back to the absolute axis.
        centroid, normal = _frame_invariant_plane(points)
        if centroid is None or normal is None:
            return None
        return centroid, tuple(normal)
    cx = sum(p[0] for p in points) / n
    cy = sum(p[1] for p in points) / n
    cz = sum(p[2] for p in points) / n
    centroid = (cx, cy, cz)
    # 3x3 cov
    Sxx = Syy = Szz = Sxy = Sxz = Syz = 0.0
    for p in points:
        dx, dy, dz = p[0] - cx, p[1] - cy, p[2] - cz
        Sxx += dx * dx
        Syy += dy * dy
        Szz += dz * dz
        Sxy += dx * dy
        Sxz += dx * dz
        Syz += dy * dz
    # Find smallest eigenvalue/eigenvector via inverse power iteration on
    # (M + eps*I) — but simpler: cross-product of two largest axes.
    # Approach: take two vectors with biggest variance (Sxx, Syy, Szz max),
    # build approximate basis, then normal = cross. Sufficient for planarity
    # check on near-planar 5/6-rings.
    M = [
        [Sxx, Sxy, Sxz],
        [Sxy, Syy, Syz],
        [Sxz, Syz, Szz],
    ]
    # Power iteration for biggest eigenvalue, then deflate twice — too costly.
    # Use closed-form: normal is the eigenvec of smallest eigenvalue of M.
    # Compute via 3 candidate normals from (e1 x e2), (e2 x e3), (e1 x e3) of
    # the row-space. Pick the one giving smallest sum-of-squared-distances.
    rows = [
        (Sxx, Sxy, Sxz),
        (Sxy, Syy, Syz),
        (Sxz, Syz, Szz),
    ]
    best = None
    best_ssq = None
    for i in range(3):
        for j in range(i + 1, 3):
            cand = vunit(vcross(rows[i], rows[j]))
            if cand is None:
                continue
            ssq = sum((cand[0] * (p[0] - cx) + cand[1] * (p[1] - cy) + cand[2] * (p[2] - cz)) ** 2 for p in points)
            if best is None or ssq < best_ssq:
                best = cand
                best_ssq = ssq
    if best is None:
        # fallback: arbitrary
        best = (0.0, 0.0, 1.0)
    return centroid, best


def max_oop_distance(points: Sequence[Vec3]) -> float:
    """Return the maximum out-of-plane distance of points from their best-fit plane."""
    plane = least_squares_plane(points)
    if plane is None:
        return 0.0
    centroid, normal = plane
    return max(
        abs(normal[0] * (p[0] - centroid[0]) + normal[1] * (p[1] - centroid[1]) + normal[2] * (p[2] - centroid[2]))
        for p in points
    )


# -------- Bond-graph helpers -------------------------------------------------

def cov_radius(sym: str) -> float:
    return COV_R.get(sym, COV_R_DEFAULT)


def is_metal(sym: str) -> bool:
    return sym in METALS


def build_bond_graph(atoms: List[Tuple[str, float, float, float]]) -> Tuple[List[List[int]], List[Vec3]]:
    """Distance-cutoff bond graph (N^2). Returns adj[i] = list of neighbour indices."""
    n = len(atoms)
    coords: List[Vec3] = [(a[1], a[2], a[3]) for a in atoms]
    syms = [a[0] for a in atoms]
    adj: List[List[int]] = [[] for _ in range(n)]
    radii = [cov_radius(s) for s in syms]
    for i in range(n):
        ri = radii[i]
        ci = coords[i]
        for j in range(i + 1, n):
            rj = radii[j]
            d2 = (ci[0] - coords[j][0]) ** 2 + (ci[1] - coords[j][1]) ** 2 + (ci[2] - coords[j][2]) ** 2
            cutoff = (ri + rj) * _t_scalar("bond_factor", BOND_FACTOR_DEFAULT)
            if d2 < cutoff * cutoff:
                adj[i].append(j)
                adj[j].append(i)
    return adj, coords


def find_rings(adj: List[List[int]], max_size: int = 6) -> List[List[int]]:
    """Find all simple rings of size 3..max_size. Each ring returned exactly once."""
    n = len(adj)
    seen: set = set()
    out: List[List[int]] = []
    for start in range(n):
        # DFS up to max_size
        stack = [(start, [start])]
        while stack:
            cur, path = stack.pop()
            if len(path) > max_size:
                continue
            for nb in adj[cur]:
                if nb == start and len(path) >= 3:
                    key = tuple(sorted(path))
                    if key not in seen:
                        seen.add(key)
                        out.append(list(path))
                elif nb not in path and nb > start:
                    # restrict to nb > start to dedupe traversal (each ring will be
                    # found from its smallest-index member only)
                    stack.append((nb, path + [nb]))
    return out


# -------- Detection: NHC ----------------------------------------------------

def detect_nhc(
    atoms: List[Tuple[str, float, float, float]],
    adj: List[List[int]],
    coords: List[Vec3],
    rings: List[List[int]],
) -> List[dict]:
    """Find NHC carbene rings.

    Pattern: 5-ring with sequence N - C(carbene) - N - C - C - (back to first N).
    The carbene C must additionally be bonded to a metal.
    """
    syms = [a[0] for a in atoms]
    out: List[dict] = []
    for ring in rings:
        if len(ring) != 5:
            continue
        # sort ring along its cycle (rings from find_rings are in DFS order; verify)
        cyc = order_ring(ring, adj)
        if cyc is None:
            continue
        ring_syms = [syms[i] for i in cyc]
        if ring_syms.count("N") != 2 or ring_syms.count("C") != 3:
            continue
        # find carbene candidate: a C with both neighbours in ring being N
        for k, idx in enumerate(cyc):
            if syms[idx] != "C":
                continue
            prev_i = cyc[(k - 1) % 5]
            next_i = cyc[(k + 1) % 5]
            if syms[prev_i] != "N" or syms[next_i] != "N":
                continue
            # must be bonded to a metal
            metal_neighbours = [j for j in adj[idx] if is_metal(syms[j])]
            if not metal_neighbours:
                continue
            # exclude cyclic urea / imidazolone (N-C(=O)-N): a real NHC carbene carbon bonds ONLY two
            # ring N + metal(s).  An O neighbour means a C=O (urea/amidate) mis-tagged as a carbene via
            # a spurious long M...C contact (one clean crystal) -- ligspec FP audit 2026-07-15.
            if any(syms[j] == "O" for j in adj[idx]):
                continue
            # compute metrics
            ang = angle_deg(coords[prev_i], coords[idx], coords[next_i])
            ring_pts = [coords[i] for i in cyc]
            oop = max_oop_distance(ring_pts)
            lo, hi = _t_range("nhc_n_c_n_angle", *LIGAND_THRESHOLDS["nhc_n_c_n_angle"])
            # saturated NHC (imidazolidin-2-ylidene): both backbone ring carbons are sp3 (degree>=4) ->
            # the non-aromatic ring puckers legitimately, so use a looser out-of-plane ceiling than the
            # aromatic imidazolylidene default (two clean crystals were normal saturated NHCs).
            backbone_c = [j for j in cyc if syms[j] == "C" and j != idx]
            saturated = len(backbone_c) == 2 and all(len(adj[b]) >= 4 for b in backbone_c)
            if saturated:
                oop_max = _t_scalar("nhc_ring_oop_max_sat", LIGAND_THRESHOLDS["nhc_ring_oop_max_sat"])
            else:
                oop_max = _t_scalar("nhc_ring_oop_max", LIGAND_THRESHOLDS["nhc_ring_oop_max"])
            flags = []
            if ang is None:
                flags.append("bad_angle_calc")
            elif ang < lo:
                flags.append("n_c_n_too_acute")
            elif ang > hi:
                flags.append("n_c_n_too_obtuse")
            if oop > oop_max:
                flags.append("ring_non_planar")
            out.append({
                "ring_atoms": list(cyc),
                "carbene_idx": idx,
                "n_indices": [prev_i, next_i],
                "metal_idx": metal_neighbours[0],
                "n_c_n_angle": round(ang, 2) if ang is not None else None,
                "ring_oop_max": round(oop, 4),
                "flag": "ok" if not flags else ",".join(flags),
            })
            break  # one carbene per ring
    return out


def order_ring(ring: List[int], adj: List[List[int]]) -> Optional[List[int]]:
    """Order ring atoms along the cycle. Return None if cycle is broken."""
    if not ring:
        return None
    rs = set(ring)
    out = [ring[0]]
    used = {ring[0]}
    cur = ring[0]
    while len(out) < len(ring):
        nxt = None
        for nb in adj[cur]:
            if nb in rs and nb not in used:
                nxt = nb
                break
        if nxt is None:
            return None
        out.append(nxt)
        used.add(nxt)
        cur = nxt
    # verify last atom is bonded to first
    if out[0] not in adj[out[-1]]:
        return None
    return out


# -------- Detection: Carbonyl -----------------------------------------------

def detect_carbonyl(
    atoms: List[Tuple[str, float, float, float]],
    adj: List[List[int]],
    coords: List[Vec3],
) -> List[dict]:
    syms = [a[0] for a in atoms]
    out: List[dict] = []
    for i, sym in enumerate(syms):
        if sym != "C":
            continue
        # collect oxygen neighbours, metal neighbours, other heavy neighbours
        oxygens = [j for j in adj[i] if syms[j] == "O"]
        metals = [j for j in adj[i] if is_metal(syms[j])]
        if not metals or len(oxygens) != 1:
            continue
        # exclude C with extra heavy neighbours (C-CO-C inside organic groups,
        # ester etc.) — for terminal/bridging M-CO, C has only the O and 1+ M.
        non_metal_non_O = [j for j in adj[i] if not is_metal(syms[j]) and syms[j] != "O" and syms[j] != "H"]
        if non_metal_non_O:
            continue
        o_idx = oxygens[0]
        # ensure that this O is itself terminal (not a bridging oxo): O must
        # be only bonded to this C (and possibly a hydrogen but rarely).
        o_heavy = [j for j in adj[o_idx] if syms[j] != "H"]
        if len(o_heavy) != 1:
            continue
        co_dist = dist(coords[i], coords[o_idx])
        n_metals = len(metals)
        mode = "terminal" if n_metals == 1 else "bridging"
        if mode == "terminal":
            lo, hi = _t_range("carbonyl_terminal_co", *LIGAND_THRESHOLDS["carbonyl_terminal_co"])
        else:
            lo, hi = _t_range("carbonyl_bridging_co", *LIGAND_THRESHOLDS["carbonyl_bridging_co"])
        flag = "ok"
        if co_dist < lo:
            flag = "co_too_short"
        elif co_dist > hi:
            flag = "co_too_long"
        # mode mismatch heuristic: if mode says terminal but bond ~1.20 Å, hint
        if mode == "terminal" and co_dist > 1.18 + 0.03:
            flag = "co_mismatch_mode"
        out.append({
            "c_idx": i,
            "o_idx": o_idx,
            "metal_indices": metals,
            "c_o_bond": round(co_dist, 4),
            "n_metal_bonds": n_metals,
            "mode": mode,
            "flag": flag,
        })
    return out


# -------- Detection: Oxoanions (NO3, SO4, CO3) ------------------------------

def detect_oxoanions(
    atoms: List[Tuple[str, float, float, float]],
    adj: List[List[int]],
    coords: List[Vec3],
) -> Tuple[List[dict], List[dict], List[dict], List[dict], List[dict]]:
    """Return (nitrate, sulfate, carbonate, perchlorate, chlorate) records."""
    syms = [a[0] for a in atoms]
    nitrate: List[dict] = []
    sulfate: List[dict] = []
    carbonate: List[dict] = []
    perchlorate: List[dict] = []
    chlorate: List[dict] = []
    for i, sym in enumerate(syms):
        # heavy neighbours (skip H, skip metals to find anion topology)
        heavy_nbrs = [j for j in adj[i] if syms[j] != "H"]
        non_metal_nbrs = [j for j in heavy_nbrs if not is_metal(syms[j])]
        # nitrate: N with exactly 3 O neighbours and no other non-metal heavy
        if sym == "N" and len(non_metal_nbrs) == 3:
            if all(syms[j] == "O" for j in non_metal_nbrs):
                o_idx = non_metal_nbrs
                bonds = [dist(coords[i], coords[j]) for j in o_idx]
                pts = [coords[i]] + [coords[j] for j in o_idx]
                oop = max_oop_distance(pts)
                lo, hi = _t_range("nitrate_n_o", *LIGAND_THRESHOLDS["nitrate_n_o"])
                flags = []
                if oop > _t_scalar("nitrate_oop_max", LIGAND_THRESHOLDS["nitrate_oop_max"]):
                    flags.append("bad_planarity")
                if any(b < lo or b > hi for b in bonds):
                    flags.append("bad_bond_len")
                nitrate.append({
                    "n_idx": i,
                    "o_indices": o_idx,
                    "n_o_mean": round(sum(bonds) / len(bonds), 4),
                    "n_o_bonds": [round(b, 4) for b in bonds],
                    "max_oop": round(oop, 4),
                    "flag": "ok" if not flags else ",".join(flags),
                })
        # carbonate: C with exactly 3 O neighbours and nothing else
        elif sym == "C" and len(non_metal_nbrs) == 3:
            if all(syms[j] == "O" for j in non_metal_nbrs):
                o_idx = non_metal_nbrs
                bonds = [dist(coords[i], coords[j]) for j in o_idx]
                pts = [coords[i]] + [coords[j] for j in o_idx]
                oop = max_oop_distance(pts)
                lo, hi = _t_range("carbonate_c_o", *LIGAND_THRESHOLDS["carbonate_c_o"])
                flags = []
                if oop > _t_scalar("carbonate_oop_max", LIGAND_THRESHOLDS["carbonate_oop_max"]):
                    flags.append("bad_planarity")
                if any(b < lo or b > hi for b in bonds):
                    flags.append("bad_bond_len")
                carbonate.append({
                    "c_idx": i,
                    "o_indices": o_idx,
                    "c_o_mean": round(sum(bonds) / len(bonds), 4),
                    "c_o_bonds": [round(b, 4) for b in bonds],
                    "max_oop": round(oop, 4),
                    "flag": "ok" if not flags else ",".join(flags),
                })
        # sulfate: S with exactly 4 O neighbours and nothing else
        elif sym == "S" and len(non_metal_nbrs) == 4:
            if all(syms[j] == "O" for j in non_metal_nbrs):
                o_idx = non_metal_nbrs
                bonds = [dist(coords[i], coords[j]) for j in o_idx]
                # 6 O-S-O angles; check max deviation from 109.5
                ideal = 109.5
                angles = []
                for a in range(4):
                    for b in range(a + 1, 4):
                        ang = angle_deg(coords[o_idx[a]], coords[i], coords[o_idx[b]])
                        if ang is not None:
                            angles.append(ang)
                max_dev = max(abs(ang - ideal) for ang in angles) if angles else None
                lo, hi = _t_range("sulfate_s_o", *LIGAND_THRESHOLDS["sulfate_s_o"])
                flags = []
                if max_dev is not None and max_dev > _t_scalar("sulfate_angle_dev_max", LIGAND_THRESHOLDS["sulfate_angle_dev_max"]):
                    flags.append("bad_tetrahedral")
                if any(b < lo or b > hi for b in bonds):
                    flags.append("bad_bond_len")
                sulfate.append({
                    "s_idx": i,
                    "o_indices": o_idx,
                    "s_o_mean": round(sum(bonds) / len(bonds), 4),
                    "s_o_bonds": [round(b, 4) for b in bonds],
                    "max_angle_dev": round(max_dev, 2) if max_dev is not None else None,
                    "flag": "ok" if not flags else ",".join(flags),
                })
        # perchlorate ClO4-: Cl with 4 O neighbours (tetrahedral)
        elif sym == "Cl" and len(non_metal_nbrs) == 4:
            if all(syms[j] == "O" for j in non_metal_nbrs):
                o_idx = non_metal_nbrs
                bonds = [dist(coords[i], coords[j]) for j in o_idx]
                ideal = 109.5
                angles = []
                for a in range(4):
                    for b in range(a + 1, 4):
                        ang = angle_deg(coords[o_idx[a]], coords[i], coords[o_idx[b]])
                        if ang is not None:
                            angles.append(ang)
                max_dev = max(abs(ang - ideal) for ang in angles) if angles else None
                lo, hi = _t_range("perchlorate_cl_o", *LIGAND_THRESHOLDS["perchlorate_cl_o"])
                flags = []
                if max_dev is not None and max_dev > _t_scalar("perchlorate_angle_dev_max", LIGAND_THRESHOLDS["perchlorate_angle_dev_max"]):
                    flags.append("bad_tetrahedral")
                if any(b < lo or b > hi for b in bonds):
                    flags.append("bad_bond_len")
                perchlorate.append({
                    "cl_idx": i,
                    "o_indices": o_idx,
                    "cl_o_mean": round(sum(bonds) / len(bonds), 4),
                    "cl_o_bonds": [round(b, 4) for b in bonds],
                    "max_angle_dev": round(max_dev, 2) if max_dev is not None else None,
                    "flag": "ok" if not flags else ",".join(flags),
                })
        # chlorate ClO3-: Cl with 3 O neighbours (trigonal pyramidal, NOT planar)
        elif sym == "Cl" and len(non_metal_nbrs) == 3:
            if all(syms[j] == "O" for j in non_metal_nbrs):
                o_idx = non_metal_nbrs
                bonds = [dist(coords[i], coords[j]) for j in o_idx]
                # ClO3- O-Cl-O angles ~106° (lone pair pushes O's down)
                ideal = 106.0
                angles = []
                for a in range(3):
                    for b in range(a + 1, 3):
                        ang = angle_deg(coords[o_idx[a]], coords[i], coords[o_idx[b]])
                        if ang is not None:
                            angles.append(ang)
                max_dev = max(abs(ang - ideal) for ang in angles) if angles else None
                lo, hi = _t_range("chlorate_cl_o", *LIGAND_THRESHOLDS["chlorate_cl_o"])
                flags = []
                if any(b < lo or b > hi for b in bonds):
                    flags.append("bad_bond_len")
                if max_dev is not None and max_dev > 12.0:
                    flags.append("bad_pyramidal")
                chlorate.append({
                    "cl_idx": i,
                    "o_indices": o_idx,
                    "cl_o_mean": round(sum(bonds) / len(bonds), 4),
                    "cl_o_bonds": [round(b, 4) for b in bonds],
                    "max_angle_dev": round(max_dev, 2) if max_dev is not None else None,
                    "flag": "ok" if not flags else ",".join(flags),
                })
    return nitrate, sulfate, carbonate, perchlorate, chlorate


# -------- Detection: Tolman cone --------------------------------------------

def classify_phosphine(
    p_idx: int,
    adj: List[List[int]],
    syms: List[str],
) -> Optional[str]:
    """Heuristic class identification by neighbour pattern around P.

    Looks at the 3 substituent atoms (non-metal) of P and their direct
    neighbours. Returns one of TOLMAN_REF keys or 'PR3' for unknown.
    """
    subs = [j for j in adj[p_idx] if not is_metal(syms[j])]
    if len(subs) != 3:
        return None
    sub_syms = [syms[s] for s in subs]
    if sub_syms.count("O") == 3:
        # P(OR)3 — phosphite. Check if R is methyl or phenyl
        # for each O, look at its non-P heavy neighbour
        r_atoms = []
        for o in subs:
            for nb in adj[o]:
                if nb != p_idx and syms[nb] == "C":
                    r_atoms.append(nb)
                    break
        if len(r_atoms) == 3:
            # methyl: each C has 0 heavy non-O neighbours and 3 H's
            n_arene = 0
            for c in r_atoms:
                heavy_c = [j for j in adj[c] if syms[j] in ("C", "N")]
                if len(heavy_c) >= 2:
                    n_arene += 1
            if n_arene >= 2:
                return "P(OPh)3"
            return "P(OMe)3"
        return None
    if sub_syms.count("C") != 3:
        return None
    # Each C: count its non-P heavy neighbours and aromatic-context
    c_classes = []
    for c in subs:
        heavy_c = [j for j in adj[c] if j != p_idx and syms[j] != "H"]
        n_heavy = len(heavy_c)
        # methyl: 0 heavy non-P, 3 H
        n_h = sum(1 for j in adj[c] if syms[j] == "H")
        if n_heavy == 0 and n_h >= 3:
            c_classes.append("Me")
        elif n_heavy == 1 and n_h >= 2:
            c_classes.append("Et_or_alk")  # CH2 of ethyl etc
        elif n_heavy >= 2:
            # could be phenyl (aromatic ring C) or cyclohexyl (sp3 C in 6-ring)
            # phenyl: this C is in aromatic ring. Test: this C has 2 C
            # neighbours in a 6-ring of all-C with hydrogen at each.
            # cyclohexyl: this C is sp3 (4 neighbours total = 1 P + 1 H + 2 C)
            if n_h >= 1 and n_heavy == 2:
                # likely aromatic if neighbours sum-of-angles ~ 360°
                c_classes.append("aryl_or_cyc")
            else:
                c_classes.append("aryl_or_cyc")
        else:
            c_classes.append("?")
    if all(c == "Me" for c in c_classes):
        return "PMe3"
    if all(c == "Et_or_alk" for c in c_classes):
        return "PEt3"
    # If all 3 are 'aryl_or_cyc', distinguish by checking if each C is in an
    # all-C 6-ring and the ring is planar (phenyl) vs puckered (cyclohexyl).
    if all(c == "aryl_or_cyc" for c in c_classes):
        # heuristic: count H per substituent C neighbour-tree:
        # Ph (C6H5): each ring-C has 1 H; total 5 H downstream (excluding ipso).
        # Cy (C6H11): each ring-C has 1-2 H; total 11 H per Cy (incl. ipso H).
        n_h_subgroup = [count_h_subtree(c, p_idx, adj, syms) for c in subs]
        avg_h = sum(n_h_subgroup) / 3.0 if n_h_subgroup else 0.0
        if avg_h >= 9.0:
            return "PCy3"
        if avg_h <= 6.5:
            return "PPh3"
        return "PR3"
    return "PR3"


def count_h_subtree(start: int, blocked: int, adj: List[List[int]], syms: List[str]) -> int:
    """BFS over substituent group starting at `start`, excluding `blocked`,
    count H atoms in the connected subtree."""
    seen = {blocked, start}
    queue = [start]
    n_h = 0
    while queue:
        cur = queue.pop()
        if syms[cur] == "H":
            n_h += 1
        for nb in adj[cur]:
            if nb not in seen:
                seen.add(nb)
                queue.append(nb)
    return n_h


def detect_tolman(
    atoms: List[Tuple[str, float, float, float]],
    adj: List[List[int]],
    coords: List[Vec3],
) -> List[dict]:
    syms = [a[0] for a in atoms]
    out: List[dict] = []
    for i, sym in enumerate(syms):
        if sym != "P":
            continue
        metals = [j for j in adj[i] if is_metal(syms[j])]
        if len(metals) != 1:
            continue  # need monodentate phosphine bonded to exactly one metal
        m_idx = metals[0]
        cls = classify_phosphine(i, adj, syms)
        if cls is None:
            continue
        # Tolman cone half-angle: max angle from M-P axis to ANY peripheral atom
        # of the substituent — use H atoms of the substituents (this is the
        # standard Tolman convention with VdW radii; we use bare atoms here).
        axis = vsub(coords[i], coords[m_idx])
        axis_u = vunit(axis)
        if axis_u is None:
            continue
        # collect all atoms in the substituent subtrees (exclude metal axis)
        subs = [j for j in adj[i] if not is_metal(syms[j])]
        peripheral_atoms: List[int] = []
        for s in subs:
            peripheral_atoms.extend(_collect_subtree_atoms(s, i, adj))
        max_half = 0.0
        max_atom = None
        for j in peripheral_atoms:
            v = vsub(coords[j], coords[m_idx])
            vu = vunit(v)
            if vu is None:
                continue
            cos_t = vdot(vu, axis_u)
            cos_t = max(-1.0, min(1.0, cos_t))
            half = math.degrees(math.acos(cos_t))
            if half > max_half:
                max_half = half
                max_atom = j
        full_cone = 2.0 * max_half
        ref = TOLMAN_REF.get(cls)
        flag = "ok"
        deviation = None
        if ref is not None:
            deviation = full_cone - ref
            if abs(deviation) > _t_scalar("tolman_dev_max", LIGAND_THRESHOLDS["tolman_dev_max"]):
                flag = "tolman_deviation_high"
        out.append({
            "phosphine_idx": i,
            "metal_idx": m_idx,
            "phosphine_class": cls,
            "cone_full_angle": round(full_cone, 2),
            "cone_halfangle": round(max_half, 2),
            "cone_defining_atom": max_atom,
            "expected_full_cone": ref,
            "deviation": round(deviation, 2) if deviation is not None else None,
            "flag": flag,
        })
    return out


def _collect_subtree_atoms(start: int, blocked: int, adj: List[List[int]]) -> List[int]:
    seen = {blocked, start}
    queue = [start]
    out = [start]
    while queue:
        cur = queue.pop()
        for nb in adj[cur]:
            if nb not in seen:
                seen.add(nb)
                queue.append(nb)
                out.append(nb)
    return out


# -------- Detection: Aromatic rings -----------------------------------------

def detect_aromatic_rings(
    atoms: List[Tuple[str, float, float, float]],
    adj: List[List[int]],
    coords: List[Vec3],
    rings: List[List[int]],
) -> List[dict]:
    syms = [a[0] for a in atoms]
    out: List[dict] = []
    for ring in rings:
        if len(ring) not in (5, 6):
            continue
        cyc = order_ring(ring, adj)
        if cyc is None:
            continue
        ring_syms = [syms[i] for i in cyc]
        if not all(s in ("C", "N", "O", "S") for s in ring_syms):
            continue  # not an organic aromatic candidate
        n_n = ring_syms.count("N")
        n_c = ring_syms.count("C")
        n_o = ring_syms.count("O")
        n_s = ring_syms.count("S")
        if len(ring) == 5:
            if n_n == 1 and n_c == 4:
                cls = "pyrrole"
            elif n_n == 2 and n_c == 3:
                cls = "imidazole_or_nhc"  # NHC handled separately by metal-bond
            elif n_o == 1 and n_c == 4:
                cls = "furan"
            elif n_s == 1 and n_c == 4:
                cls = "thiophene"
            else:
                cls = "5ring"
        else:  # size 6
            if n_n == 0 and n_c == 6:
                cls = "benzene"
            elif n_n == 1 and n_c == 5:
                cls = "pyridine"
            elif n_n == 2 and n_c == 4:
                cls = "diazine"
            else:
                cls = "6ring"
        ring_pts = [coords[i] for i in cyc]
        oop = max_oop_distance(ring_pts)
        flag = "ok"
        if oop > _t_scalar("ring_oop_max", LIGAND_THRESHOLDS["ring_oop_max"]):
            flag = "ring_non_planar"
        out.append({
            "ring_atoms": list(cyc),
            "size": len(ring),
            "class": cls,
            "elements": "".join(ring_syms),
            "ring_oop_max": round(oop, 4),
            "flag": flag,
        })
    return out


# -------- Frame processing --------------------------------------------------

def analyse_frame(
    file: Path,
    frame_idx: int,
    header: str,
    atoms: List[Tuple[str, float, float, float]],
) -> dict:
    adj, coords = build_bond_graph(atoms)
    rings = find_rings(adj, max_size=6)
    nhc = detect_nhc(atoms, adj, coords, rings)
    co = detect_carbonyl(atoms, adj, coords)
    nitrate, sulfate, carbonate, perchlorate, chlorate = detect_oxoanions(atoms, adj, coords)
    tolman = detect_tolman(atoms, adj, coords)
    rings_info = detect_aromatic_rings(atoms, adj, coords, rings)
    return {
        "file": str(file),
        "frame": frame_idx,
        "header": header.strip(),
        "n_atoms": len(atoms),
        "nhc": nhc,
        "carbonyl": co,
        "nitrate": nitrate,
        "sulfate": sulfate,
        "carbonate": carbonate,
        "perchlorate": perchlorate,
        "chlorate": chlorate,
        "tolman_cone": tolman,
        "aromatic_rings": rings_info,
    }


def iter_xyz_files(root: Path) -> Iterable[Path]:
    if root.is_file():
        yield root
        return
    for p in sorted(root.glob("*.xyz")):
        yield p


# -------- Main ---------------------------------------------------------------

def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("input", help="XYZ archive directory or single .xyz file")
    ap.add_argument(
        "--output",
        default=None,
        help="JSONL output (default: <input_basename>_ligspecific.jsonl)",
    )
    ap.add_argument("--limit-files", type=int, default=None)
    ap.add_argument("--limit-frames", type=int, default=None)
    ap.add_argument("--quiet", action="store_true")
    args = ap.parse_args()

    inp = Path(args.input)
    if not inp.exists():
        print(f"ERROR: {inp} does not exist", file=sys.stderr)
        return 2
    if args.output is None:
        base = inp.name.rstrip("/")
        out_path = inp.parent / f"{base}_ligspecific.jsonl"
    else:
        out_path = Path(args.output)

    files = list(iter_xyz_files(inp))
    if args.limit_files:
        files = files[: args.limit_files]

    n_frames = 0
    n_files = 0
    counts = {
        "nhc": 0, "nhc_bad": 0,
        "carbonyl_terminal": 0, "carbonyl_bridging": 0, "carbonyl_bad": 0,
        "nitrate": 0, "nitrate_bad": 0,
        "sulfate": 0, "sulfate_bad": 0,
        "carbonate": 0, "carbonate_bad": 0,
        "perchlorate": 0, "perchlorate_bad": 0,
        "chlorate": 0, "chlorate_bad": 0,
        "tolman": 0, "tolman_bad": 0,
        "rings": 0, "rings_non_planar": 0,
    }

    with out_path.open("w") as fh:
        for path in files:
            n_files += 1
            for frame_idx, (header, atoms) in enumerate(parse_multiframe_xyz(path)):
                if args.limit_frames and frame_idx >= args.limit_frames:
                    break
                rec = analyse_frame(path, frame_idx, header, atoms)
                fh.write(json.dumps(rec) + "\n")
                n_frames += 1
                # aggregate
                for r in rec["nhc"]:
                    counts["nhc"] += 1
                    if r["flag"] != "ok":
                        counts["nhc_bad"] += 1
                for r in rec["carbonyl"]:
                    if r["mode"] == "terminal":
                        counts["carbonyl_terminal"] += 1
                    else:
                        counts["carbonyl_bridging"] += 1
                    if r["flag"] != "ok":
                        counts["carbonyl_bad"] += 1
                for r in rec["nitrate"]:
                    counts["nitrate"] += 1
                    if r["flag"] != "ok":
                        counts["nitrate_bad"] += 1
                for r in rec["sulfate"]:
                    counts["sulfate"] += 1
                    if r["flag"] != "ok":
                        counts["sulfate_bad"] += 1
                for r in rec["carbonate"]:
                    counts["carbonate"] += 1
                    if r["flag"] != "ok":
                        counts["carbonate_bad"] += 1
                for r in rec["perchlorate"]:
                    counts["perchlorate"] += 1
                    if r["flag"] != "ok":
                        counts["perchlorate_bad"] += 1
                for r in rec["chlorate"]:
                    counts["chlorate"] += 1
                    if r["flag"] != "ok":
                        counts["chlorate_bad"] += 1
                for r in rec["tolman_cone"]:
                    counts["tolman"] += 1
                    if r["flag"] != "ok":
                        counts["tolman_bad"] += 1
                for r in rec["aromatic_rings"]:
                    counts["rings"] += 1
                    if r["flag"] != "ok":
                        counts["rings_non_planar"] += 1

    if not args.quiet:
        print(f"# Wrote {out_path}")
        print(f"# Files scanned : {n_files}")
        print(f"# Frames scanned: {n_frames}")
        print("# Detector aggregate counts:")
        for k, v in counts.items():
            print(f"  {k}: {v}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
