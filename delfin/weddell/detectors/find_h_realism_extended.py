#!/usr/bin/env python
"""H-realism extended detector — 7 NEW classes orthogonal to find_h_anomaly.

Universal, geometry-only, no SMILES/refcode/element-listing hardcodes.

Classes flagged (per frame):

  1. H_H_CLASH       : any H-H pair with d < 1.80 Å (steric clash).
                       Localized: (h1_idx, h2_idx, d).

  2. PI_HEAVY_OOP    : aromatic ring (5/6 sp²-heavy atoms forming planar
                       arrangement) with max ring-atom out-of-plane > 0.20 Å
                       (rigid aromatics expect <0.10 Å).
                       Localized: ring atom indices + max-OOP atom + dist.

  3. CH3_UMBRELLA    : sp³-CH₃ where Σ(H-C-H) ∉ [280°, 350°].
                       Ideal sum ≈ 328.5° (3×109.5°).
                       <280° → "collapsed" (umbrella over one face).
                       >350° → "inverted" (planar/flattened).

  4. CH2_SYMMETRY    : sp³-CH₂ where H-C-H angle off 109.5° by >10°
                       OR the two C-H bonds asymmetric (Δd > 0.05 Å).

  5. VINYL_H_OOP     : sp²-CH (parent C with 3 heavy-or-H neighbours forming
                       planar geometry, one H attached) where H is not in the
                       parent's plane (OOP > 0.15 Å).

  6. INTRA_H_BOND    : acidic H (parent ∈ {N,O,S}) with another acceptor in
                       {N,O,F,S} closer than 2.5 Å AND donor-H...acceptor
                       angle > 120°. Sub-classified:
                         - "h_bond"      d ∈ [2.0, 2.5] (legitimate)
                         - "tight"       d ∈ [1.7, 2.0] (short H-bond)
                         - "critical"    d <  1.7      (clash)

  7. H_BISECTOR_OFF  : aromatic CH where the parent C has 2 ring-bond
                       neighbours; H direction must lie on bisector of the
                       two C-neighbour bonds. off_angle > 25° → flag
                       (rotational mis-placement).

Output JSONL to <archive>_hrealism_ext.jsonl. Aggregate stats to stdout.
"""
from __future__ import annotations

import argparse
import json
import math
import sys
from pathlib import Path
from typing import Dict, List, Optional, Tuple

# Reuse XYZ parser
from delfin.weddell.detectors.find_triangle_h import parse_multiframe_xyz  # noqa: E402

# --- Calibration-YAML wiring (canonical: config/detector_thresholds.yaml) ----
# Detector name: "h_realism_extended"
# YAML key map (metric -> pair-key -> stat-keys):
#   hh_clash       / "*": p_low  (-> HH_CLASH_D)
#   ring_oop       / "*": p_high (-> RING_OOP_FLAG), p_planar (-> RING_OOP_PLANAR)
#   ch3_sum        / "*": p_low  (-> CH3_SUM_LOW), p_high (-> CH3_SUM_HIGH)
#   ch2_hch        / "*": ideal  (-> CH2_HCH_IDEAL), tol (-> CH2_HCH_TOL),
#                          bond_diff (-> CH2_BOND_DIFF)
#   vinyl_oop      / "*": p_high (-> VINYL_OOP_FLAG)
#   hbond          / "*": d_max (->HBOND_D_MAX), ang_min (->HBOND_ANG_MIN),
#                          tight (->HBOND_TIGHT), crit (->HBOND_CRIT)
#   bisector       / "*": p_high (-> BISECTOR_OFF_DEG)
#   planar_sum     / "*": p_low  (-> PLANAR_SUM_DEG)
#   bond_cutoff    / "*": mult   (-> BOND_CUTOFF_MULT)
from delfin.weddell.detectors.calibration_framework import load_runtime_thresholds_for  # noqa: E402

_DEFAULT_THRESHOLDS = {
    "h_realism_extended": {
        "hh_clash":    {"*": {"p_low":  1.80}},
        "ring_oop":    {"*": {"p_high": 0.20, "p_planar": 0.50}},
        "ch3_sum":     {"*": {"p_low":  280.0, "p_high": 350.0}},
        "ch2_hch":     {"*": {"ideal":  109.5, "tol":     10.0, "bond_diff": 0.05}},
        "vinyl_oop":   {"*": {"p_high": 0.15}},
        "hbond":       {"*": {"d_max":  2.50, "ang_min": 120.0,
                              "tight":  2.00, "crit":    1.70}},
        "bisector":    {"*": {"p_high": 25.0}},
        "planar_sum":  {"*": {"p_low":  350.0}},
        "bond_cutoff": {"*": {"mult":   1.30}},
    }
}

def _runtime_thresholds(metric: str) -> dict:
    """Returns YAML-overrides for this detector+metric, or {} if no YAML."""
    return load_runtime_thresholds_for("h_realism_extended", metric)

def _t(metric: str, key: str, default):
    """Get threshold: YAML wins if present, else default.
    Returns the pair-slot dict (e.g. {p_low,p_high,...}) for `key`, or default."""
    return _runtime_thresholds(metric).get(key, default)


# ---- Chemistry constants ----------------------------------------------------

# Approx covalent radii (Å) for heavy-heavy/heavy-H bond graph
_COV_R: Dict[str, float] = {
    "H": 0.31, "Li": 1.28, "Be": 0.96, "B": 0.84, "C": 0.76, "N": 0.71,
    "O": 0.66, "F": 0.57, "Na": 1.66, "Mg": 1.41, "Al": 1.21, "Si": 1.11,
    "P": 1.07, "S": 1.05, "Cl": 1.02, "K": 2.03, "Ca": 1.76, "Sc": 1.70,
    "Ti": 1.60, "V": 1.53, "Cr": 1.39, "Mn": 1.39, "Fe": 1.32, "Co": 1.26,
    "Ni": 1.24, "Cu": 1.32, "Zn": 1.22, "Ga": 1.22, "Ge": 1.20, "As": 1.19,
    "Se": 1.20, "Br": 1.20, "Y": 1.90, "Zr": 1.75, "Nb": 1.64, "Mo": 1.54,
    "Tc": 1.47, "Ru": 1.46, "Rh": 1.42, "Pd": 1.39, "Ag": 1.45, "Cd": 1.44,
    "In": 1.42, "Sn": 1.39, "Sb": 1.39, "Te": 1.38, "I": 1.39, "La": 2.07,
    "Hf": 1.75, "Ta": 1.70, "W": 1.62, "Re": 1.51, "Os": 1.44, "Ir": 1.41,
    "Pt": 1.36, "Au": 1.36, "Hg": 1.32, "Tl": 1.45, "Pb": 1.46, "Bi": 1.48,
}

# Donor / acceptor element sets for intramolecular H-bond scan
_HBOND_DONOR_PARENT = {"N", "O", "S"}
_HBOND_ACCEPTOR     = {"N", "O", "F", "S"}

# Thresholds (chemistry-motivated)
HH_CLASH_D       = 1.80    # Å — H-H closer than this is steric clash
RING_OOP_FLAG    = 0.20    # Å — aromatic ring max OOP > this → flag
RING_OOP_PLANAR  = 0.50    # Å — initial planarity check (must be < this for ring)
CH3_SUM_LOW      = 280.0   # ° — methyl umbrella collapsed
CH3_SUM_HIGH     = 350.0   # ° — methyl umbrella inverted
CH2_HCH_IDEAL    = 109.5   # °
CH2_HCH_TOL      = 10.0    # °
CH2_BOND_DIFF    = 0.05    # Å — symmetric C-H bonds
VINYL_OOP_FLAG   = 0.15    # Å — sp² CH out-of-plane
HBOND_D_MAX      = 2.50    # Å — donor-H...acceptor distance
HBOND_ANG_MIN    = 120.0   # ° — donor-H...acceptor angle min
HBOND_TIGHT      = 2.00    # Å — short H-bond boundary
HBOND_CRIT       = 1.70    # Å — H-bond clash boundary
BISECTOR_OFF_DEG = 25.0    # ° — aromatic CH bisector tolerance
PLANAR_SUM_DEG   = 350.0   # ° — sum-of-3-angles test for sp² parent

# Bond-graph cutoff multiplier (covalent radius sum * this)
BOND_CUTOFF_MULT = 1.30


# ---- Geometry helpers -------------------------------------------------------

def _dist(a, b) -> float:
    return math.sqrt((a[1]-b[1])**2 + (a[2]-b[2])**2 + (a[3]-b[3])**2)


def _vec(a, b):
    return (b[1]-a[1], b[2]-a[2], b[3]-a[3])


def _norm(v):
    m = math.sqrt(v[0]*v[0]+v[1]*v[1]+v[2]*v[2])
    if m < 1e-9:
        return None, 0.0
    return (v[0]/m, v[1]/m, v[2]/m), m


def _dot(a, b) -> float:
    return a[0]*b[0]+a[1]*b[1]+a[2]*b[2]


def _cross(a, b):
    return (a[1]*b[2]-a[2]*b[1], a[2]*b[0]-a[0]*b[2], a[0]*b[1]-a[1]*b[0])


def _angle_at(center, a, b) -> Optional[float]:
    """Angle a-center-b in degrees."""
    va = (a[1]-center[1], a[2]-center[2], a[3]-center[3])
    vb = (b[1]-center[1], b[2]-center[2], b[3]-center[3])
    na, _ = _norm(va)
    nb, _ = _norm(vb)
    if na is None or nb is None:
        return None
    c = max(-1.0, min(1.0, _dot(na, nb)))
    return math.degrees(math.acos(c))


def _angle3(p, q, r) -> Optional[float]:
    """Angle p-q-r in degrees (q is the vertex)."""
    return _angle_at(q, p, r)


def _best_fit_plane_normal(points: List[Tuple[float, float, float]]
                           ) -> Optional[Tuple[Tuple[float, float, float],
                                               Tuple[float, float, float]]]:
    """Return (centroid, unit-normal) of best-fit plane for >=3 points.

    Uses 3x3 covariance matrix + power-iteration on the smallest eigenvector
    (no numpy dependency). For typical 5-6 atom rings this is exact-enough.
    """
    n = len(points)
    if n < 3:
        return None
    cx = sum(p[0] for p in points) / n
    cy = sum(p[1] for p in points) / n
    cz = sum(p[2] for p in points) / n
    # 3x3 covariance
    sxx = sxy = sxz = syy = syz = szz = 0.0
    for p in points:
        dx, dy, dz = p[0]-cx, p[1]-cy, p[2]-cz
        sxx += dx*dx
        sxy += dx*dy
        sxz += dx*dz
        syy += dy*dy
        syz += dy*dz
        szz += dz*dz
    # Find normal as eigenvector of smallest eigenvalue.
    # Closed-form for 3x3 symmetric: solve characteristic polynomial via
    # cross-product trick — pick any 2 rows, cross-product gives normal
    # candidate; the row with the least magnitude difference is least reliable
    # so we try all 3 pair combinations of rows of (cov - I*lambda_min) and
    # pick the longest cross-product. For our small/well-conditioned cases
    # we use a simpler robust trick: the normal is in the null-space of
    # (cov - lambda_min*I); approximate by finding 3 points and computing
    # cross-product of two ring edges, then verify all points lie close.
    # Practical: take first 3 atoms, compute normal from cross-product of
    # edges, then verify with points.
    p0, p1, p2 = points[0], points[1], points[2]
    e1 = (p1[0]-p0[0], p1[1]-p0[1], p1[2]-p0[2])
    e2 = (p2[0]-p0[0], p2[1]-p0[1], p2[2]-p0[2])
    nrm = _cross(e1, e2)
    n_unit, mag = _norm(nrm)
    if n_unit is None:
        # Try alternate atom triplets
        for i in range(1, n - 1):
            for j in range(i + 1, n):
                p0_, p1_, p2_ = points[0], points[i], points[j]
                e1_ = (p1_[0]-p0_[0], p1_[1]-p0_[1], p1_[2]-p0_[2])
                e2_ = (p2_[0]-p0_[0], p2_[1]-p0_[1], p2_[2]-p0_[2])
                nrm_ = _cross(e1_, e2_)
                n_u, m_ = _norm(nrm_)
                if n_u is not None:
                    return (cx, cy, cz), n_u
        return None
    # If the cross-product was tiny (collinear triplet), refine: average
    # several cross-products from different triplets.
    if mag < 0.05:
        nx_ = ny_ = nz_ = 0.0
        cnt = 0
        for i in range(1, n - 1):
            for j in range(i + 1, n):
                e1_ = (points[i][0]-points[0][0],
                       points[i][1]-points[0][1],
                       points[i][2]-points[0][2])
                e2_ = (points[j][0]-points[0][0],
                       points[j][1]-points[0][1],
                       points[j][2]-points[0][2])
                cr = _cross(e1_, e2_)
                u, m_ = _norm(cr)
                if u is None:
                    continue
                # Align orientation with first valid normal
                if cnt > 0 and (u[0]*nx_ + u[1]*ny_ + u[2]*nz_) < 0:
                    u = (-u[0], -u[1], -u[2])
                nx_ += u[0]
                ny_ += u[1]
                nz_ += u[2]
                cnt += 1
        if cnt > 0:
            n_unit, _ = _norm((nx_, ny_, nz_))
            if n_unit is not None:
                return (cx, cy, cz), n_unit
    return (cx, cy, cz), n_unit


def _oop_dist(point, centroid, normal) -> float:
    """Signed-magnitude OOP distance of a point to plane(centroid, normal)."""
    v = (point[0]-centroid[0], point[1]-centroid[1], point[2]-centroid[2])
    return abs(_dot(v, normal))


# ---- Bond-graph + ring detection -------------------------------------------

def _build_bond_graph(atoms: List[Tuple[str, float, float, float]]
                      ) -> Tuple[List[List[int]], List[List[int]]]:
    """Build full and heavy-only adjacency lists (atom-index based).

    Returns (adj_full, adj_heavy_only_remapped)
    Where adj_full[i] = list of bonded atom indices (heavy or H).
    adj_heavy[i] = list of bonded heavy-atom indices, only meaningful for
    heavy-atom indices i (None-equivalent for H).
    """
    bond_cutoff_mult = _t("bond_cutoff", "*", {}).get("mult", BOND_CUTOFF_MULT)
    n = len(atoms)
    adj: List[List[int]] = [[] for _ in range(n)]
    for i in range(n):
        si = atoms[i][0]
        ri = _COV_R.get(si, 1.50)
        for j in range(i + 1, n):
            sj = atoms[j][0]
            rj = _COV_R.get(sj, 1.50)
            cutoff = (ri + rj) * bond_cutoff_mult
            d = _dist(atoms[i], atoms[j])
            if d <= cutoff:
                adj[i].append(j)
                adj[j].append(i)
    return adj, adj  # callers can filter with atoms[k][0] != "H"


def _find_rings_size(atoms, adj, sizes=(5, 6)) -> List[List[int]]:
    """DFS-based small-ring finder (heavy atoms only).

    Returns list of unique rings (atom-index lists, ordered around the ring).
    Universal — independent of element identity.
    """
    rings_set = set()
    rings: List[List[int]] = []
    n = len(atoms)
    heavy_set = [i for i in range(n) if atoms[i][0] != "H"]
    heavy_neigh = {i: [j for j in adj[i] if atoms[j][0] != "H"]
                   for i in heavy_set}

    def dfs(start: int, current: int, depth: int, path: List[int],
            visited: set):
        if depth > max(sizes):
            return
        for nb in heavy_neigh[current]:
            if nb == start and depth >= min(sizes):
                # Found a ring of length `depth`
                if depth in sizes:
                    key = tuple(sorted(path))
                    if key not in rings_set:
                        rings_set.add(key)
                        rings.append(list(path))
                continue
            if nb in visited:
                continue
            visited.add(nb)
            path.append(nb)
            dfs(start, nb, depth + 1, path, visited)
            path.pop()
            visited.remove(nb)

    for start in heavy_set:
        visited = {start}
        path = [start]
        dfs(start, start, 1, path, visited)
    return rings


# ---- Per-frame detection ----------------------------------------------------

def find_h_realism_extended(atoms: List[Tuple[str, float, float, float]]
                            ) -> Dict[str, list]:
    """Run all 7 detection classes on one frame, return dict-of-lists."""
    # Resolve thresholds (YAML overrides if present)
    hh_clash_d        = _t("hh_clash",   "*", {}).get("p_low",  HH_CLASH_D)
    _ring             = _t("ring_oop",   "*", {})
    ring_oop_flag     = _ring.get("p_high",   RING_OOP_FLAG)
    ring_oop_planar   = _ring.get("p_planar", RING_OOP_PLANAR)
    _ch3              = _t("ch3_sum",    "*", {})
    ch3_sum_low       = _ch3.get("p_low",  CH3_SUM_LOW)
    ch3_sum_high      = _ch3.get("p_high", CH3_SUM_HIGH)
    _ch2              = _t("ch2_hch",    "*", {})
    ch2_hch_ideal     = _ch2.get("ideal",     CH2_HCH_IDEAL)
    ch2_hch_tol       = _ch2.get("tol",       CH2_HCH_TOL)
    ch2_bond_diff     = _ch2.get("bond_diff", CH2_BOND_DIFF)
    vinyl_oop_flag    = _t("vinyl_oop",  "*", {}).get("p_high", VINYL_OOP_FLAG)
    # Severity-tier boundaries for intra-molecular H-bond classification.
    # Unified `severity_tiers` namespace (preferred) takes precedence over the
    # legacy `hbond.*` namespace.
    # Tunable YAML keys (severity_tiers.pair_thresholds):
    #   hbond_d_max       -> upper d cutoff (d_HA > this  => not an H-bond)
    #   hbond_ang_min     -> lower angle cutoff
    #   hbond_tight       -> d_HA < this  => cls="tight"
    #   hbond_crit        -> d_HA < this  => cls="critical"
    def _sev_t(key, default):
        v = _t("severity_tiers", key, None)
        if isinstance(v, dict):
            return v.get("value", default)
        return default if v is None else v
    _hb               = _t("hbond",      "*", {})
    hbond_d_max       = _sev_t("hbond_d_max",   _hb.get("d_max",   HBOND_D_MAX))
    hbond_ang_min     = _sev_t("hbond_ang_min", _hb.get("ang_min", HBOND_ANG_MIN))
    hbond_tight       = _sev_t("hbond_tight",   _hb.get("tight",   HBOND_TIGHT))
    hbond_crit        = _sev_t("hbond_crit",    _hb.get("crit",    HBOND_CRIT))
    bisector_off_deg  = _t("bisector",   "*", {}).get("p_high", BISECTOR_OFF_DEG)
    planar_sum_deg    = _t("planar_sum", "*", {}).get("p_low",  PLANAR_SUM_DEG)

    n = len(atoms)
    out = {
        "h_h_clashes":    [],
        "pi_heavy_oop":   [],
        "ch3_umbrella":   [],
        "ch2_symmetry":   [],
        "vinyl_h":        [],
        "intra_h_bond":   [],
        "h_bisector_off": [],
    }
    if n < 3:
        return out

    adj, _ = _build_bond_graph(atoms)
    h_indices = [i for i in range(n) if atoms[i][0] == "H"]
    heavy_indices = [i for i in range(n) if atoms[i][0] != "H"]

    # ---- 1. H-H CLASH ---------------------------------------------------
    nh = len(h_indices)
    for i in range(nh):
        a = atoms[h_indices[i]]
        for j in range(i + 1, nh):
            b = atoms[h_indices[j]]
            d = _dist(a, b)
            if d < hh_clash_d:
                out["h_h_clashes"].append({
                    "h1": h_indices[i], "h2": h_indices[j],
                    "d": round(d, 3),
                })

    # ---- Find aromatic rings (5/6 heavy atoms, planar) ------------------
    rings = _find_rings_size(atoms, adj, sizes=(5, 6))
    aromatic_rings: List[List[int]] = []
    ring_normals: Dict[Tuple[int, ...], Tuple[Tuple[float, float, float],
                                              Tuple[float, float, float]]] = {}
    for ring in rings:
        # Extract coords as triples
        pts = [(atoms[i][1], atoms[i][2], atoms[i][3]) for i in ring]
        plane = _best_fit_plane_normal(pts)
        if plane is None:
            continue
        cent, norm = plane
        max_oop = max(_oop_dist(p, cent, norm) for p in pts)
        if max_oop > ring_oop_planar:
            continue  # not planar enough → not aromatic
        # ---- 2. PI_HEAVY_OOP ----
        if max_oop > ring_oop_flag:
            # which atom is most off-plane
            max_atom = ring[0]
            max_d = 0.0
            for k, p in enumerate(pts):
                d = _oop_dist(p, cent, norm)
                if d > max_d:
                    max_d = d
                    max_atom = ring[k]
            out["pi_heavy_oop"].append({
                "ring_atoms": list(ring),
                "max_oop_atom": max_atom,
                "max_oop_dist": round(max_oop, 3),
            })
        aromatic_rings.append(ring)
        ring_normals[tuple(sorted(ring))] = (cent, norm)

    # Build ring lookup: heavy_idx -> list of rings (ordered atoms)
    atom_to_rings: Dict[int, List[List[int]]] = {}
    for ring in aromatic_rings:
        for a_idx in ring:
            atom_to_rings.setdefault(a_idx, []).append(ring)

    # Heavy neighbours of each atom (not H)
    heavy_neigh: Dict[int, List[int]] = {
        i: [j for j in adj[i] if atoms[j][0] != "H"]
        for i in range(n)
    }
    h_children: Dict[int, List[int]] = {
        i: [j for j in adj[i] if atoms[j][0] == "H"]
        for i in range(n)
    }

    # ---- 3. CH3_UMBRELLA ------------------------------------------------
    for c_idx in heavy_indices:
        if atoms[c_idx][0] != "C":
            continue
        hs = h_children[c_idx]
        if len(hs) != 3:
            continue
        # Sum of 3 H-C-H angles
        c_atom = atoms[c_idx]
        ang_sum = 0.0
        ok = True
        for i_ in range(3):
            for j_ in range(i_ + 1, 3):
                ang = _angle_at(c_atom, atoms[hs[i_]], atoms[hs[j_]])
                if ang is None:
                    ok = False
                    break
                ang_sum += ang
            if not ok:
                break
        if not ok:
            continue
        flag = None
        if ang_sum < ch3_sum_low:
            flag = "collapsed"
        elif ang_sum > ch3_sum_high:
            flag = "inverted"
        if flag is not None:
            out["ch3_umbrella"].append({
                "c_idx": c_idx,
                "h_indices": list(hs),
                "h_c_h_sum_angle": round(ang_sum, 1),
                "flag": flag,
            })

    # ---- 4. CH2_SYMMETRY ------------------------------------------------
    for c_idx in heavy_indices:
        if atoms[c_idx][0] != "C":
            continue
        hs = h_children[c_idx]
        if len(hs) != 2:
            continue
        # Heavy neighbours: must have 2 (sp³ CH₂)
        if len(heavy_neigh[c_idx]) != 2:
            continue
        c_atom = atoms[c_idx]
        h1, h2 = atoms[hs[0]], atoms[hs[1]]
        d1 = _dist(c_atom, h1)
        d2 = _dist(c_atom, h2)
        ang = _angle_at(c_atom, h1, h2)
        if ang is None:
            continue
        ang_off = abs(ang - ch2_hch_ideal)
        bond_diff = abs(d1 - d2)
        if ang_off > ch2_hch_tol or bond_diff > ch2_bond_diff:
            out["ch2_symmetry"].append({
                "c_idx": c_idx,
                "h_indices": list(hs),
                "hch_angle": round(ang, 2),
                "ang_off": round(ang_off, 2),
                "bond_d1": round(d1, 3),
                "bond_d2": round(d2, 3),
                "bond_diff": round(bond_diff, 3),
            })

    # ---- 5. VINYL_H_OOP -------------------------------------------------
    # sp² CH: parent C has exactly 1 H attached, 2 heavy neighbours,
    # and the parent C plus its 2 heavy-neighbours form a planar geometry
    # (sum of 3 angles around C ~ 360°). H must lie in that plane.
    for c_idx in heavy_indices:
        if atoms[c_idx][0] != "C":
            continue
        hs = h_children[c_idx]
        if len(hs) != 1:
            continue
        nbs = heavy_neigh[c_idx]
        if len(nbs) != 2:
            continue
        c_atom = atoms[c_idx]
        n1, n2 = atoms[nbs[0]], atoms[nbs[1]]
        h_atom = atoms[hs[0]]
        # Sum of 3 angles around C
        a_n1n2 = _angle_at(c_atom, n1, n2)
        a_n1h  = _angle_at(c_atom, n1, h_atom)
        a_n2h  = _angle_at(c_atom, n2, h_atom)
        if a_n1n2 is None or a_n1h is None or a_n2h is None:
            continue
        sum_ang = a_n1n2 + a_n1h + a_n2h
        if sum_ang < planar_sum_deg:
            continue  # not planar — sp³ CH₂ etc handled elsewhere
        # Plane normal from C-N1 and C-N2 vectors
        v1 = _vec(c_atom, n1)
        v2 = _vec(c_atom, n2)
        nrm = _cross(v1, v2)
        n_u, _ = _norm(nrm)
        if n_u is None:
            continue
        v_h = _vec(c_atom, h_atom)
        oop = abs(_dot(v_h, n_u))
        if oop > vinyl_oop_flag:
            out["vinyl_h"].append({
                "h_idx": hs[0],
                "c_idx": c_idx,
                "neighbour_idx": list(nbs),
                "sum_angles": round(sum_ang, 1),
                "h_oop_dist": round(oop, 3),
            })

    # ---- 6. INTRA_H_BOND ------------------------------------------------
    # For each acidic H (parent ∈ {N,O,S}): find any non-parent acceptor
    # in {N,O,F,S} closer than HBOND_D_MAX with X-H...A angle > 120°.
    h_parent: Dict[int, int] = {}  # h_idx -> parent heavy index
    for h_idx in h_indices:
        # Find nearest heavy
        h_at = atoms[h_idx]
        best_d = float("inf")
        best_p = -1
        for k_idx in heavy_indices:
            d = _dist(h_at, atoms[k_idx])
            if d < best_d:
                best_d = d
                best_p = k_idx
        if best_p >= 0:
            h_parent[h_idx] = best_p

    for h_idx, p_idx in h_parent.items():
        p_sym = atoms[p_idx][0]
        if p_sym not in _HBOND_DONOR_PARENT:
            continue
        h_at = atoms[h_idx]
        for a_idx in heavy_indices:
            if a_idx == p_idx:
                continue
            a_sym = atoms[a_idx][0]
            if a_sym not in _HBOND_ACCEPTOR:
                continue
            d_ha = _dist(h_at, atoms[a_idx])
            if d_ha > hbond_d_max:
                continue
            # Angle at H (donor parent — H — acceptor)
            ang = _angle_at(h_at, atoms[p_idx], atoms[a_idx])
            if ang is None or ang < hbond_ang_min:
                continue
            if d_ha < hbond_crit:
                cls = "critical"
            elif d_ha < hbond_tight:
                cls = "tight"
            else:
                cls = "h_bond"
            out["intra_h_bond"].append({
                "h_idx": h_idx,
                "donor_idx": p_idx,
                "donor_sym": p_sym,
                "acceptor_idx": a_idx,
                "acceptor_sym": a_sym,
                "d": round(d_ha, 3),
                "angle": round(ang, 1),
                "class": cls,
            })

    # ---- 7. H_BISECTOR_OFF ----------------------------------------------
    # For each H attached to an aromatic-ring heavy atom (parent C in ring,
    # 2 ring-neighbours): the C-H direction must lie on the bisector of the
    # two C-Cring bonds. Off-axis angle should be small (<25°).
    for h_idx in h_indices:
        p = h_parent.get(h_idx)
        if p is None:
            continue
        # Parent must be in an aromatic ring
        rings_of_p = atom_to_rings.get(p, [])
        if not rings_of_p:
            continue
        # Aromatic CH: parent has exactly 1 H and 2 heavy neighbours
        if len(h_children[p]) != 1:
            continue
        hn = heavy_neigh[p]
        if len(hn) != 2:
            continue
        # Both heavy neighbours should be ring-mates of the same ring
        ring_neigh = None
        for ring in rings_of_p:
            ring_set = set(ring)
            if hn[0] in ring_set and hn[1] in ring_set:
                ring_neigh = (hn[0], hn[1])
                break
        if ring_neigh is None:
            continue
        p_atom = atoms[p]
        n1 = atoms[ring_neigh[0]]
        n2 = atoms[ring_neigh[1]]
        h_at = atoms[h_idx]
        # Bisector direction: -(û(P→N1) + û(P→N2)), pointing outward
        u1, _ = _norm(_vec(p_atom, n1))
        u2, _ = _norm(_vec(p_atom, n2))
        if u1 is None or u2 is None:
            continue
        bx = -(u1[0] + u2[0])
        by = -(u1[1] + u2[1])
        bz = -(u1[2] + u2[2])
        b_u, _ = _norm((bx, by, bz))
        if b_u is None:
            continue
        u_h, _ = _norm(_vec(p_atom, h_at))
        if u_h is None:
            continue
        c = max(-1.0, min(1.0, _dot(b_u, u_h)))
        off_angle = math.degrees(math.acos(c))
        if off_angle > bisector_off_deg:
            out["h_bisector_off"].append({
                "h_idx": h_idx,
                "parent_c_idx": p,
                "ring_neighbour_idx": list(ring_neigh),
                "off_angle": round(off_angle, 2),
            })

    return out


# ---- Archive scanning -------------------------------------------------------

def scan_archive(arch_dir: Path, output_path: Optional[Path] = None) -> dict:
    files = [f for f in arch_dir.glob("*.xyz") if f.stat().st_size > 0]
    if output_path is None:
        output_path = arch_dir.parent / f"{arch_dir.name}_hrealism_ext.jsonl"

    n_files = len(files)
    n_files_flagged = 0
    n_frames_total = 0
    n_frames_flagged = 0
    n_total_h = 0
    by_class: Dict[str, int] = {
        "h_h_clashes": 0, "pi_heavy_oop": 0, "ch3_umbrella": 0,
        "ch2_symmetry": 0, "vinyl_h": 0, "intra_h_bond": 0,
        "h_bisector_off": 0,
    }
    per_file: List[Tuple[str, int, int]] = []

    with output_path.open("w") as out:
        for f in files:
            file_total = 0
            file_frames = 0
            file_h = 0
            for header, atoms in parse_multiframe_xyz(f):
                file_frames += 1
                n_h = sum(1 for a in atoms if a[0] == "H")
                file_h += n_h
                res = find_h_realism_extended(atoms)
                # count
                n_flag = sum(len(v) for v in res.values())
                if n_flag > 0:
                    n_frames_flagged += 1
                    file_total += n_flag
                    for k, lst in res.items():
                        by_class[k] += len(lst)
                # Always write a record (even empty), so the JSONL mirrors
                # frames 1:1 — easier downstream join with other detectors.
                rec = {
                    "file":  f.name,
                    "header": header,
                    "n_atoms": len(atoms),
                    "n_h": n_h,
                }
                rec.update(res)
                out.write(json.dumps(rec) + "\n")
            n_frames_total += file_frames
            n_total_h += file_h
            if file_total > 0:
                n_files_flagged += 1
                per_file.append((f.name, file_total, file_frames))

    per_file.sort(key=lambda r: r[1], reverse=True)
    return {
        "archive": str(arch_dir),
        "n_files": n_files,
        "n_files_flagged": n_files_flagged,
        "pct_files_flagged":
            round(100.0 * n_files_flagged / max(1, n_files), 2),
        "n_frames_total": n_frames_total,
        "n_frames_flagged": n_frames_flagged,
        "pct_frames_flagged":
            round(100.0 * n_frames_flagged / max(1, n_frames_total), 2),
        "n_total_h": n_total_h,
        "flag_per_1k_h":
            round(1000.0 * sum(by_class.values()) / max(1, n_total_h), 3),
        "by_class": by_class,
        "top_offenders": per_file[:10],
        "jsonl_path": str(output_path),
    }


def main() -> int:
    ap = argparse.ArgumentParser(
        description="Extended H-realism detector (7 classes orthogonal to "
                    "find_h_anomaly)")
    ap.add_argument("archives", nargs="+",
                    help="Directories containing .xyz files")
    ap.add_argument("--output", type=str, default=None,
                    help="Output JSONL path (only valid for single archive). "
                         "Default: <archive>_hrealism_ext.jsonl")
    args = ap.parse_args()

    rows = []
    explicit_out = Path(args.output) if args.output else None
    if explicit_out is not None and len(args.archives) > 1:
        print("ERROR: --output is only valid with a single archive",
              file=sys.stderr)
        return 2

    for arc in args.archives:
        p = Path(arc)
        if not p.is_dir():
            print(f"WARN: skip {arc} (not a directory)", file=sys.stderr)
            continue
        rows.append(scan_archive(p, output_path=explicit_out))

    print()
    header = (f"{'archive':<55} {'files':>6} {'%files':>7} "
              f"{'%frames':>8} {'/1k_H':>10}")
    print(header)
    for r in rows:
        print(f"{Path(r['archive']).name:<55} {r['n_files']:>6} "
              f"{r['pct_files_flagged']:>6.2f}% "
              f"{r['pct_frames_flagged']:>7.2f}% "
              f"{r['flag_per_1k_h']:>10.3f}")
    print()
    print("--- Counts by class ---")
    cls_keys = ["h_h_clashes", "pi_heavy_oop", "ch3_umbrella",
                "ch2_symmetry", "vinyl_h", "intra_h_bond", "h_bisector_off"]
    cls_lbls = ["HH_CLASH",  "PI_HVY_OOP", "CH3_UMB",
                "CH2_SYM",    "VINYL_H",   "H_BOND",  "BISECT_OFF"]
    print(f"{'archive':<55} " +
          " ".join(f"{l:>11}" for l in cls_lbls))
    for r in rows:
        bc = r["by_class"]
        print(f"{Path(r['archive']).name:<55} " +
              " ".join(f"{bc.get(k, 0):>11d}" for k in cls_keys))

    print()
    for r in rows:
        if r["top_offenders"]:
            print(f"=== {Path(r['archive']).name} top-10 offenders ===")
            for name, n_an, n_fr in r["top_offenders"]:
                print(f"  {name:<60} {n_an:>5} flags in {n_fr} frames")

    print()
    for r in rows:
        print(f"per-frame JSONL: {r['jsonl_path']}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
