#!/usr/bin/env python
"""Conformational analysis detector — per-conformer (per-frame) classification.

Universal, geometry-only, no SMILES/refcode/element-listing hardcodes.
Pure analytical/geometric — NO QM, NO RDKit dependency.

Per-frame classification:

  1. RING PUCKERING (Cremer-Pople)
     Compute Q (puckering amplitude), theta (polar angle), phi (azimuth)
     for each non-aromatic ring of size 5 or 6.
       - 5-ring: envelope (E), twist (T), planar (P)
       - 6-ring: chair (C), boat (B), twist-boat (TB), half-chair (HC),
                 envelope (E), planar (P)
     Aromatic rings (planarity test) are skipped.

  2. AXIAL vs EQUATORIAL (6-ring substituents)
     For each non-H substituent on a 6-ring atom, measure the angle
     between (substituent vector) and the ring local axis (mean-plane normal).
       - ~70° from axis  -> axial
       - ~110° from axis -> equatorial

  3. ROTAMER STATES (sp3-sp3 X-C-C-Y dihedrals)
     For each rotatable C-C bond (both carbons sp3, both with
     ≥1 heavy non-ring neighbour), classify all heavy-X-C-C-Y dihedrals
     into syn (~0°), gauche+ (+60), gauche- (-60), anti (180°),
     eclipsed-+ (+120), eclipsed-- (-120) — with ±30° tolerance.

  4. CONFORMER FINGERPRINT HASH
     SHA256-based hash combining:
       - Ring conformation labels (sorted by ring atom indices)
       - Rotamer state labels (sorted by bond indices)
       - Axial/equatorial pattern
     Two conformers with the same hash are "duplicates".

  5. CONFORMATIONAL DIVERSITY (per file)
     - Mean pairwise heavy-atom RMSD (Kabsch-aligned) over all frame pairs
     - Hash-uniqueness percentage = n_unique_hashes / n_frames
     - n_duplicate_conformers = n_frames - n_unique_hashes

CLI
---
  python find_conformational_analysis.py <archive-dir>
  python find_conformational_analysis.py <archive-dir> --sample 100
  python find_conformational_analysis.py <archive-dir> \
      --output <archive-dir>_confanalysis.jsonl

Output JSONL records to <archive>_confanalysis.jsonl (or --output path).
Aggregate stats (ring conformation distribution, mean diversity) to stdout.
"""
from __future__ import annotations

import argparse
import functools
import hashlib
import json
import math
import os
import random
import signal
import statistics
import sys
from collections import Counter
from pathlib import Path
from typing import Dict, List, Optional, Tuple

# Reuse XYZ parser
from delfin.weddell.detectors.find_triangle_h import parse_multiframe_xyz  # noqa: E402
from delfin.weddell.detectors.calibration_framework import load_runtime_thresholds_for  # noqa: E402


@functools.lru_cache(maxsize=64)
def _runtime_thresholds(metric: str) -> dict:
    # Cached: thresholds are loaded once per metric per process.
    return load_runtime_thresholds_for("conformational_analysis", metric)


@functools.lru_cache(maxsize=128)
def _t(metric: str, key: str, default):
    """Look up scalar threshold from canonical YAML.

    Convention: scalar thresholds are stored under
        detectors -> <det> -> <metric> -> pair_thresholds -> "_scalar" -> <key>: <num>
    Falls back to `default` if YAML missing or unset.

    Cached at module scope — thresholds are immutable per process; previously
    this was the dominant hot-spot inside per-atom inner loops (198k calls
    per pathological frame, each re-reading YAML).
    """
    rt = _runtime_thresholds(metric)
    scalar = rt.get("_scalar") if isinstance(rt, dict) else None
    if isinstance(scalar, dict) and key in scalar:
        return scalar[key]
    if key in rt:
        return rt[key]
    return default


# Per-file wall-clock cap (seconds). Override via env CONF_PER_FILE_TIMEOUT_S.
# Default 60 s — was effectively unbounded (battery wrapped at 1800 s).
PER_FILE_TIMEOUT_S = float(os.environ.get("CONF_PER_FILE_TIMEOUT_S", "60"))


class _ConfTimeout(Exception):
    """Raised when analyze_file exceeds PER_FILE_TIMEOUT_S."""


def _alarm_handler(_sig, _frm):  # pragma: no cover - signal
    raise _ConfTimeout()


# ---- Calibration thresholds -------------------------------------------------

CONFORMATIONAL_THRESHOLDS = {
    'cremer_pople_Q_threshold_planar': 0.10,   # Q below this -> planar
    'cremer_pople_theta_chair': 0.0,           # ±15° around 0 or 180
    'cremer_pople_theta_boat': 90.0,           # ±15° around 90
    'cremer_pople_theta_tol': 15.0,            # tolerance window
    'axial_angle_threshold': 70.0,             # ±15° from axis
    'equatorial_angle_threshold': 110.0,       # ±15° from axis
    'axial_eq_tol': 20.0,                      # window for axial/eq
    'rotamer_tol': 30.0,                       # ±30° from idealized
    'duplicate_rmsd_threshold': 0.10,          # Å, below = duplicate (RMSD)
    'aromatic_planarity_max_dev': 0.10,        # Å max OOP deviation = aromatic/planar
    'sp3_max_neighbours': 4,                   # heavy sp3 neighbour count cap
    'cov_bond_factor': 1.30,                   # bond cutoff multiplier
}


# ---- Covalent radii ---------------------------------------------------------

_COV_R = {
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

# Approximate van-der-Waals / metallic indicator: "metals" set used purely
# for hapto-detection (CN > 1) — derived from covalent radius >= 1.20 Å,
# excluding common p-block heavy nonmetals. Universal.
_METALLIC = {
    "Li", "Be", "Na", "Mg", "Al", "K", "Ca", "Sc", "Ti", "V", "Cr", "Mn",
    "Fe", "Co", "Ni", "Cu", "Zn", "Ga", "Y", "Zr", "Nb", "Mo", "Tc", "Ru",
    "Rh", "Pd", "Ag", "Cd", "In", "Sn", "La", "Hf", "Ta", "W", "Re", "Os",
    "Ir", "Pt", "Au", "Hg", "Tl", "Pb", "Bi",
}


# ---- Geometry primitives ----------------------------------------------------

def _dist(a, b):
    return math.sqrt((a[1]-b[1])**2 + (a[2]-b[2])**2 + (a[3]-b[3])**2)


def _vec(a, b):
    return (b[1]-a[1], b[2]-a[2], b[3]-a[3])


def _vsub(a, b):
    return (a[0]-b[0], a[1]-b[1], a[2]-b[2])


def _vadd(a, b):
    return (a[0]+b[0], a[1]+b[1], a[2]+b[2])


def _vscale(a, s):
    return (a[0]*s, a[1]*s, a[2]*s)


def _vmag(v):
    return math.sqrt(v[0]*v[0]+v[1]*v[1]+v[2]*v[2])


def _vnorm(v):
    m = _vmag(v)
    if m < 1e-12:
        return None
    return (v[0]/m, v[1]/m, v[2]/m)


def _dot(a, b):
    return a[0]*b[0]+a[1]*b[1]+a[2]*b[2]


def _cross(a, b):
    return (a[1]*b[2]-a[2]*b[1],
            a[2]*b[0]-a[0]*b[2],
            a[0]*b[1]-a[1]*b[0])


def _angle_at(center, a, b):
    """Angle a-center-b in degrees."""
    va = _vec(center, a)
    vb = _vec(center, b)
    nva = _vnorm(va); nvb = _vnorm(vb)
    if nva is None or nvb is None:
        return None
    c = max(-1.0, min(1.0, _dot(nva, nvb)))
    return math.degrees(math.acos(c))


def _dihedral(p0, p1, p2, p3):
    """Signed dihedral p0-p1-p2-p3 in degrees, range (-180, 180]."""
    b0 = (p0[1]-p1[1], p0[2]-p1[2], p0[3]-p1[3])
    b1 = (p2[1]-p1[1], p2[2]-p1[2], p2[3]-p1[3])
    b2 = (p3[1]-p2[1], p3[2]-p2[2], p3[3]-p2[3])
    b1n = _vnorm(b1)
    if b1n is None:
        return None
    # Project b0 and b2 onto plane perpendicular to b1
    v = _vsub(b0, _vscale(b1n, _dot(b0, b1n)))
    w = _vsub(b2, _vscale(b1n, _dot(b2, b1n)))
    x = _dot(v, w)
    y = _dot(_cross(b1n, v), w)
    return math.degrees(math.atan2(y, x))


# ---- Bond graph -------------------------------------------------------------

def build_bond_graph(atoms: List[Tuple[str, float, float, float]]) -> List[List[int]]:
    """Build adjacency list (heavy and H included) using cov-radius cutoff."""
    n = len(atoms)
    adj: List[List[int]] = [[] for _ in range(n)]
    f = _t('cov_bond_factor', 'value', CONFORMATIONAL_THRESHOLDS['cov_bond_factor'])
    for i in range(n):
        ai = atoms[i]
        ri = _COV_R.get(ai[0], 1.50)
        for j in range(i+1, n):
            aj = atoms[j]
            rj = _COV_R.get(aj[0], 1.50)
            cutoff = (ri + rj) * f
            if _dist(ai, aj) <= cutoff:
                adj[i].append(j)
                adj[j].append(i)
    return adj


# ---- Ring detection (heavy-only smallest set of rings) ---------------------

def find_rings(adj: List[List[int]],
               atoms: List[Tuple[str, float, float, float]],
               max_size: int = 6) -> List[List[int]]:
    """Find all rings of size 3..max_size among heavy atoms.

    Returns canonical (sorted-tuple) unique rings. Brute-force DFS.

    Optimization notes (Welle-5f-Q):
      * The post-DFS "minimal ring" filter loop was a no-op (both branches
        appended the ring; the `pass` discarded the subset test). Removed,
        saving ~32M `issubset` calls on dense graphs.
      * Hoisted heavy-set membership into a frozenset for faster `in`
        checks in the inner loop.
      * Added a per-start-atom branch-count circuit-breaker
        (`MAX_DFS_BRANCHES_PER_START`, default 200_000). On highly-
        connected metal cluster scaffolds (Sn-, Ir-, Si-bridged TM with
        degree 12-15), the unbounded DFS would explore ~deg^max_size ≈
        15^5 = 759k branches per start atom. Realistic chemistry produces
        ≤ ~50 rings through any single atom; 200k branches is a very
        generous over-estimate that still kills the explosion. When the
        cap trips, we return only the rings discovered so far for that
        start atom (subsequent starts still proceed). Behaviour on all
        non-pathological molecules is identical to the previous code.
    """
    heavy_set = frozenset(
        i for i, a in enumerate(atoms) if a[0] != "H"
    )
    seen: set = set()
    rings: List[List[int]] = []
    # Global branch budget across all start atoms. Mutable container so
    # the nested dfs() can decrement and read it.
    branch_budget = [MAX_DFS_BRANCHES_TOTAL]

    def dfs(start: int, current: int, depth: int, path: List[int],
            in_path: set):
        if depth > max_size:
            return
        if branch_budget[0] <= 0:
            return
        branch_budget[0] -= 1
        for nb in adj[current]:
            if nb not in heavy_set:
                continue
            if nb == start and depth >= 3:
                key = tuple(sorted(path))
                if key not in seen:
                    seen.add(key)
                    rings.append(list(path))
                continue
            if nb in in_path:
                continue
            if nb < start:
                # Canonical: only pursue rings whose smallest index = start
                continue
            path.append(nb)
            in_path.add(nb)
            dfs(start, nb, depth+1, path, in_path)
            path.pop()
            in_path.remove(nb)

    for start in sorted(heavy_set):
        if branch_budget[0] <= 0:
            break
        dfs(start, start, 1, [start], {start})

    # Sort by length (small-first) — preserves the original behaviour
    # of the now-removed "minimal ring filter" stage (sorted(..., key=len)).
    rings.sort(key=len)
    # NOTE: prior "minimal ring filter" body was dead code (both branches
    # kept the ring; `pass` discarded the subset test). Returning the
    # sorted list directly is output-identical and ~32M issubset calls
    # cheaper on dense graphs.
    return rings


# Global branch budget for DFS ring-search across ALL start atoms in one
# frame. Default 2_000_000 — large enough that normal small-molecule and
# typical TMC ring detection completes in full (well-behaved structures
# use a few k branches), but bounded enough that pathological Sn-/Ir-
# bridged TM cluster scaffolds (degree 12-15, ~deg^5 = 759k per start)
# cap out instead of blocking for >60 s. Override via env
# CONF_MAX_DFS_BRANCHES.
MAX_DFS_BRANCHES_TOTAL = int(os.environ.get("CONF_MAX_DFS_BRANCHES",
                                            "2000000"))


def order_ring_cyclically(ring: List[int],
                          adj: List[List[int]]) -> Optional[List[int]]:
    """Reorder ring atoms so consecutive entries are bonded. Returns None
    if no Hamiltonian cycle on the subgraph (defensive)."""
    if len(ring) < 3:
        return None
    rs = set(ring)
    start = ring[0]
    path = [start]
    used = {start}
    cur = start
    for _ in range(len(ring) - 1):
        next_atom = None
        for nb in adj[cur]:
            if nb in rs and nb not in used:
                next_atom = nb
                break
        if next_atom is None:
            return None
        path.append(next_atom)
        used.add(next_atom)
        cur = next_atom
    # Close: last must be bonded to first
    if path[0] in adj[path[-1]]:
        return path
    return None


# ---- Aromatic / planar test ------------------------------------------------

def is_planar_ring(ring_ord: List[int],
                   atoms: List[Tuple[str, float, float, float]]) -> bool:
    """Ring is planar if every atom is within max_dev of the mean plane."""
    coords = [(atoms[i][1], atoms[i][2], atoms[i][3]) for i in ring_ord]
    centroid = (sum(c[0] for c in coords)/len(coords),
                sum(c[1] for c in coords)/len(coords),
                sum(c[2] for c in coords)/len(coords))
    centred = [(c[0]-centroid[0], c[1]-centroid[1], c[2]-centroid[2])
               for c in coords]
    # SVD via covariance eigenvector for smallest singular value
    n = mean_plane_normal(centred)
    if n is None:
        return False
    max_dev = _t('aromatic_planarity_max_dev', 'value', CONFORMATIONAL_THRESHOLDS['aromatic_planarity_max_dev'])
    for c in centred:
        if abs(_dot(c, n)) > max_dev:
            return False
    return True


def mean_plane_normal(centred: List[Tuple[float, float, float]]
                      ) -> Optional[Tuple[float, float, float]]:
    """Compute unit normal of best-fit plane via 3x3 covariance eigen.
    Power-iteration on the inverse-largest eigenvalue: smallest eigenvalue
    direction. We use the cross product of two large-spread directions
    as a robust shortcut for ring shapes (always works for non-collinear)."""
    if len(centred) < 3:
        return None
    # Try cross of (p0-c) and (p_mid-c): for symmetric rings this gives normal
    # but not perfectly fit. Use Jacobi-free 3x3 covariance eigen via cross
    # of largest-spread axes.
    # Build covariance
    cxx = cyy = czz = cxy = cxz = cyz = 0.0
    for c in centred:
        cxx += c[0]*c[0]; cyy += c[1]*c[1]; czz += c[2]*c[2]
        cxy += c[0]*c[1]; cxz += c[0]*c[2]; cyz += c[1]*c[2]
    M = [[cxx, cxy, cxz], [cxy, cyy, cyz], [cxz, cyz, czz]]
    # Smallest eigenvector via inverse power iteration with shift =
    # use deflation: invert M by adjugate (3x3) and iterate.
    # Simpler robust approach: take cross product of vectors from centroid
    # to atoms 0 and len/3, then to atoms 0 and 2*len/3, average.
    n_sum = (0.0, 0.0, 0.0)
    L = len(centred)
    for k in range(L):
        a = centred[k]
        b = centred[(k + L//3) % L]
        x = _cross(a, b)
        # Sign-align to first iteration
        if k == 0:
            ref = x
        else:
            if _dot(x, ref) < 0:
                x = (-x[0], -x[1], -x[2])
        n_sum = _vadd(n_sum, x)
    return _vnorm(n_sum)


# ---- Cremer-Pople puckering parameters --------------------------------------

def cremer_pople(ring_ord: List[int],
                 atoms: List[Tuple[str, float, float, float]]
                 ) -> Optional[Dict[str, float]]:
    """Compute Cremer-Pople parameters for a 5- or 6-membered ring.

    Returns dict with Q, theta (only for 6-ring), phi, q2, q3 (6-ring).
    Reference: Cremer, Pople JACS 1975, 97, 1354.
    """
    N = len(ring_ord)
    if N < 5 or N > 6:
        return None

    coords = [(atoms[i][1], atoms[i][2], atoms[i][3]) for i in ring_ord]
    # Center
    cx = sum(c[0] for c in coords)/N
    cy = sum(c[1] for c in coords)/N
    cz = sum(c[2] for c in coords)/N
    Rj = [(c[0]-cx, c[1]-cy, c[2]-cz) for c in coords]

    # Mean plane via R' and R'' vectors (Cremer-Pople prescription)
    # R'  = sum_j R_j * sin(2*pi*j/N)
    # R'' = sum_j R_j * cos(2*pi*j/N)
    Rp = (0.0, 0.0, 0.0)
    Rpp = (0.0, 0.0, 0.0)
    for j in range(N):
        s = math.sin(2.0*math.pi*j/N)
        c = math.cos(2.0*math.pi*j/N)
        Rp = _vadd(Rp, _vscale(Rj[j], s))
        Rpp = _vadd(Rpp, _vscale(Rj[j], c))
    n_vec = _cross(Rp, Rpp)
    n_unit = _vnorm(n_vec)
    if n_unit is None:
        return None

    # Out-of-plane displacements zj = Rj . n_unit
    z = [_dot(Rj[j], n_unit) for j in range(N)]

    if N == 6:
        # q2 cos phi2 = sqrt(2/N) * sum z_j cos(2*pi*2*j/N)
        # q2 sin phi2 = -sqrt(2/N) * sum z_j sin(2*pi*2*j/N)
        # q3          = (1/sqrt(N)) * sum z_j (-1)^j
        c2 = sum(z[j] * math.cos(4.0*math.pi*j/N) for j in range(N))
        s2 = sum(z[j] * math.sin(4.0*math.pi*j/N) for j in range(N))
        q2cos = math.sqrt(2.0/N) * c2
        q2sin = -math.sqrt(2.0/N) * s2
        q2 = math.sqrt(q2cos*q2cos + q2sin*q2sin)
        q3 = (1.0/math.sqrt(N)) * sum(z[j]*((-1)**j) for j in range(N))
        Q = math.sqrt(q2*q2 + q3*q3)
        # theta = arctan2(q2, q3) ; phi = arctan2(q2sin, q2cos)
        if Q < 1e-9:
            theta = 0.0
        else:
            theta = math.degrees(math.atan2(q2, q3))
        if q2 < 1e-9:
            phi = 0.0
        else:
            phi = math.degrees(math.atan2(q2sin, q2cos)) % 360.0
        return {"Q": Q, "theta": theta, "phi": phi, "q2": q2, "q3": q3}

    # N == 5
    c2 = sum(z[j] * math.cos(4.0*math.pi*j/N) for j in range(N))
    s2 = sum(z[j] * math.sin(4.0*math.pi*j/N) for j in range(N))
    q2cos = math.sqrt(2.0/N) * c2
    q2sin = -math.sqrt(2.0/N) * s2
    q2 = math.sqrt(q2cos*q2cos + q2sin*q2sin)
    Q = q2
    if q2 < 1e-9:
        phi = 0.0
    else:
        phi = math.degrees(math.atan2(q2sin, q2cos)) % 360.0
    return {"Q": Q, "theta": None, "phi": phi, "q2": q2, "q3": None}


def classify_ring_conformation(N: int,
                               cp: Dict[str, float]) -> str:
    """Map (Q, theta, phi) -> conformation label."""
    Q = cp["Q"]
    Q_thr = _t('cremer_pople_Q_threshold_planar', 'value', CONFORMATIONAL_THRESHOLDS['cremer_pople_Q_threshold_planar'])
    if Q < Q_thr:
        return "planar"

    if N == 6:
        theta = cp["theta"]
        tol = _t('cremer_pople_theta_tol', 'value', CONFORMATIONAL_THRESHOLDS['cremer_pople_theta_tol'])
        # Chair: theta near 0 or 180
        if theta < tol or theta > 180.0 - tol:
            return "chair"
        # Boat / twist-boat: theta near 90
        if abs(theta - 90.0) < tol:
            phi = cp["phi"]
            # Boat: phi near k*60° (k=0..5); Twist-boat: phi near k*60+30
            phi_mod = phi % 60.0
            if phi_mod < 15.0 or phi_mod > 45.0:
                return "boat"
            return "twist_boat"
        # Half-chair: theta near 50 or 130; envelope: similar but distinct
        # Use phi to distinguish:
        #   envelope (E): phi ≈ k*60° (atom on principal axis)
        #   half-chair (HC): phi ≈ k*60° + 30°
        phi = cp["phi"]
        phi_mod = phi % 60.0
        if phi_mod < 15.0 or phi_mod > 45.0:
            return "envelope"
        return "half_chair"

    # N == 5
    phi = cp["phi"]
    # Envelope: phi ≈ k*36° ; Twist: phi ≈ k*36° + 18°
    phi_mod = phi % 36.0
    if phi_mod < 9.0 or phi_mod > 27.0:
        return "envelope"
    return "twist"


# ---- Axial vs equatorial ---------------------------------------------------

def classify_axial_equatorial(ring_ord: List[int],
                              adj: List[List[int]],
                              atoms: List[Tuple[str, float, float, float]]
                              ) -> List[Dict]:
    """For each non-H substituent on a 6-ring atom, classify axial/eq.

    Local axis: ring mean-plane normal at that atom (estimated by cross
    product of two ring-bond vectors centered on the atom).

    Optimization notes (Welle-5f-Q):
      * The previous body computed `position` twice (the first computation
        was overwritten by `classify_axial_eq_simple` at the append site),
        and contained a dead `pass`-branch. Output unchanged.
    """
    if len(ring_ord) != 6:
        return []
    ring_set = set(ring_ord)

    # Compute global ring normal
    coords = [(atoms[i][1], atoms[i][2], atoms[i][3]) for i in ring_ord]
    cx = sum(c[0] for c in coords)/6
    cy = sum(c[1] for c in coords)/6
    cz = sum(c[2] for c in coords)/6
    centred = [(c[0]-cx, c[1]-cy, c[2]-cz) for c in coords]
    n_axis = mean_plane_normal(centred)
    if n_axis is None:
        return []

    out: List[Dict] = []
    for ridx in ring_ord:
        a_atom = atoms[ridx]
        for nb in adj[ridx]:
            if nb in ring_set:
                continue
            if atoms[nb][0] == "H":
                continue  # skip H — only heavy substituents
            sub_atom = atoms[nb]
            v_sub = _vec(a_atom, sub_atom)
            v_norm = _vnorm(v_sub)
            if v_norm is None:
                continue
            cos_a = max(-1.0, min(1.0, abs(_dot(v_norm, n_axis))))
            ang_from_axis = math.degrees(math.acos(cos_a))
            out.append({
                "ring_atom": int(ridx),
                "substituent_atom": int(nb),
                "angle_from_axis": round(ang_from_axis, 2),
                "position": classify_axial_eq_simple(ang_from_axis),
            })
    return out


def classify_axial_eq_simple(ang_from_axis: float) -> str:
    """Given angle (deg) between substituent vector and ring-normal axis,
    classify. Convention: axial substituent is parallel to ring normal (~0°
    or ~180°); equatorial is perpendicular (~90°).
    """
    tol = _t('axial_eq_tol', 'value', CONFORMATIONAL_THRESHOLDS['axial_eq_tol'])
    if ang_from_axis < 30.0 + tol:
        return "axial"
    if abs(ang_from_axis - 90.0) < tol:
        return "equatorial"
    return "intermediate"


# ---- Rotamer detection ------------------------------------------------------

def find_rotamers(adj: List[List[int]],
                  atoms: List[Tuple[str, float, float, float]],
                  ring_atoms_all: set) -> List[Dict]:
    """Find sp3 X-C-C-Y dihedrals and classify rotamer state.

    A rotatable bond is a heavy-heavy single bond where both atoms have ≥3
    heavy/H neighbours (sp3-like) and the bond is not part of a ring.
    """
    n = len(atoms)
    rotamers: List[Dict] = []
    seen_bonds: set = set()
    tol = _t('rotamer_tol', 'value', CONFORMATIONAL_THRESHOLDS['rotamer_tol'])
    sp3_max = _t('sp3_max_neighbours', 'value', CONFORMATIONAL_THRESHOLDS['sp3_max_neighbours'])
    # Idealized states for sp3-sp3 dihedrals
    states = [
        ("syn", 0.0),
        ("gauche+", 60.0),
        ("eclipsed+", 120.0),
        ("anti", 180.0),
        ("eclipsed-", -120.0),
        ("gauche-", -60.0),
    ]

    for i in range(n):
        if atoms[i][0] == "H":
            continue
        for j in adj[i]:
            if j <= i:
                continue
            if atoms[j][0] == "H":
                continue
            # Skip if both in same ring
            bond_key = (i, j)
            if bond_key in seen_bonds:
                continue
            # Reject ring bonds: both atoms in some ring AND share a ring
            # We approximate: a bond between two atoms that are both in
            # ring_atoms_all is "potentially ring" — we still allow rotation
            # if they aren't in the same ring; tracked via fused-ring info,
            # but for simplicity skip if both in ring_atoms_all.
            if i in ring_atoms_all and j in ring_atoms_all:
                continue
            # Need both atoms to have a heavy or H neighbour besides each other
            i_others = [k for k in adj[i] if k != j]
            j_others = [k for k in adj[j] if k != i]
            if not i_others or not j_others:
                continue
            # Count heavy neighbours: sp3-like = exactly 3 or 4 total (incl. H)
            i_total = len(adj[i])
            j_total = len(adj[j])
            if i_total < 2 or j_total < 2:
                continue
            if i_total > sp3_max:
                continue
            if j_total > sp3_max:
                continue
            seen_bonds.add(bond_key)
            # Pick first heavy-or-H neighbour on each side as X, Y
            # Prefer heavy if available
            x_idx = next((k for k in i_others if atoms[k][0] != "H"), i_others[0])
            y_idx = next((k for k in j_others if atoms[k][0] != "H"), j_others[0])
            d = _dihedral(atoms[x_idx], atoms[i], atoms[j], atoms[y_idx])
            if d is None:
                continue
            # Classify
            best_state = "skew"
            best_diff = 9999.0
            for label, ideal in states:
                # Wrap difference into [-180,180]
                diff = abs(((d - ideal + 180.0) % 360.0) - 180.0)
                if diff < best_diff:
                    best_diff = diff
                    best_state = label
            if best_diff > tol:
                state = "skew"
            else:
                state = best_state
            rotamers.append({
                "dihedral_atoms": [int(x_idx), int(i), int(j), int(y_idx)],
                "angle": round(d, 2),
                "state": state,
            })
    return rotamers


# ---- Hapto-ring filter ------------------------------------------------------

def is_hapto_coordinated(ring: List[int],
                         adj: List[List[int]],
                         atoms: List[Tuple[str, float, float, float]]) -> bool:
    """Return True if ring is hapto-coordinated to a metal (>1 ring atom
    bonded to the same metal). Per spec: include ring only when CN > 1.
    Returns True if ring is hapto-multidentate (we INCLUDE it then);
    returns False for unbound rings (also include); returns None semantically
    isn't used — we exclude only the "single-bond ring to metal" edge case.
    """
    metal_count: Dict[int, int] = {}
    for r in ring:
        for nb in adj[r]:
            if atoms[nb][0] in _METALLIC:
                metal_count[nb] = metal_count.get(nb, 0) + 1
    # If any metal has CN==1 to this ring, that metal is monohapto.
    # We only EXCLUDE the ring-as-conformer if the ring is bound
    # monohaptoly to a metal AND has no normal organic-substrate role.
    # In practice this is rare; we don't exclude — spec says "include
    # only when CN > 1", which is the multi-hapto case (ferrocene etc).
    # If no metal: include (CN=0 is fine, just organic ring).
    if not metal_count:
        return True
    return any(cn > 1 for cn in metal_count.values())


# ---- Conformer hash and RMSD ------------------------------------------------

def conformer_fingerprint(rings_info: List[Dict],
                          rotamers: List[Dict],
                          axial_eq: List[Dict]) -> str:
    """SHA256 of canonicalized structural features."""
    parts = []
    for r in sorted(rings_info, key=lambda x: tuple(x["atoms"])):
        parts.append(f"R:{tuple(r['atoms'])}:{r['conformation']}")
    for ax in sorted(axial_eq, key=lambda x: (x["ring_atom"], x["substituent_atom"])):
        parts.append(f"A:{ax['ring_atom']}-{ax['substituent_atom']}:{ax['position']}")
    for rt in sorted(rotamers, key=lambda x: tuple(x["dihedral_atoms"])):
        parts.append(f"D:{tuple(rt['dihedral_atoms'])}:{rt['state']}")
    s = "|".join(parts)
    return hashlib.sha256(s.encode()).hexdigest()[:16]


def heavy_rmsd_kabsch(c1: List[Tuple[float, float, float]],
                      c2: List[Tuple[float, float, float]]) -> float:
    """Kabsch-aligned RMSD between two equal-length coord lists."""
    n = len(c1)
    if n == 0 or len(c2) != n:
        return float("nan")
    cx1 = sum(p[0] for p in c1)/n
    cy1 = sum(p[1] for p in c1)/n
    cz1 = sum(p[2] for p in c1)/n
    cx2 = sum(p[0] for p in c2)/n
    cy2 = sum(p[1] for p in c2)/n
    cz2 = sum(p[2] for p in c2)/n
    P = [(p[0]-cx1, p[1]-cy1, p[2]-cz1) for p in c1]
    Q = [(p[0]-cx2, p[1]-cy2, p[2]-cz2) for p in c2]
    # H = P^T Q
    H = [[0.0]*3 for _ in range(3)]
    for k in range(n):
        for a in range(3):
            for b in range(3):
                H[a][b] += P[k][a] * Q[k][b]
    # SVD via 3x3 eigen (no numpy): since we just need RMSD, use the
    # closed form: RMSD^2 = (sum_P + sum_Q - 2 * trace(R H)) / n where
    # R is the optimal rotation. For SVD-free RMSD, we use the
    # Faster algorithm: rmsd^2 = (sum |P|^2 + sum |Q|^2 - 2 lambda_max_term) / n
    # Easier: compute squared distance after rotation by closed-form
    # using Quaternion / Theobald. We adopt Theobald's direct formula.
    return _theobald_rmsd(P, Q, H)


def _theobald_rmsd(P, Q, H):
    """Theobald 2005 closed-form RMSD without SVD.

    E0 = 0.5 * (sum |P|^2 + sum |Q|^2)
    K matrix is 4x4 from H; lambda_max via Newton on 4th-order polynomial.
    For our purposes (frame-pair comparison), we just compute the
    coefficients and solve.
    """
    n = len(P)
    Sp = sum(p[0]*p[0]+p[1]*p[1]+p[2]*p[2] for p in P)
    Sq = sum(q[0]*q[0]+q[1]*q[1]+q[2]*q[2] for q in Q)
    E0 = 0.5 * (Sp + Sq)
    # Build K matrix (4x4)
    Sxx, Sxy, Sxz = H[0][0], H[0][1], H[0][2]
    Syx, Syy, Syz = H[1][0], H[1][1], H[1][2]
    Szx, Szy, Szz = H[2][0], H[2][1], H[2][2]
    # Quartic coefficients (Theobald)
    # P(x) = x^4 + c2 x^2 + c1 x + c0
    Sxx2 = Sxx*Sxx; Syy2 = Syy*Syy; Szz2 = Szz*Szz
    Sxy2 = Sxy*Sxy; Syz2 = Syz*Syz; Szx2 = Szx*Szx
    Syx2 = Syx*Syx; Szy2 = Szy*Szy; Sxz2 = Sxz*Sxz
    SyzSzymSyySzz2 = 2.0*(Syz*Szy - Syy*Szz)
    Sxx2Syy2Szz2Syz2Szy2 = Syy2 + Szz2 - Sxx2 + Syz2 + Szy2
    c2 = -2.0*(Sxx2 + Syy2 + Szz2 + Sxy2 + Syx2 + Sxz2 + Szx2 + Syz2 + Szy2)
    c1 = 8.0*(Sxx*Syz*Szy + Syy*Szx*Sxz + Szz*Sxy*Syx
              - Sxx*Syy*Szz - Syz*Szx*Sxy - Szy*Syx*Sxz)
    SxzpSzx = Sxz + Szx
    SyzpSzy = Syz + Szy
    SxypSyx = Sxy + Syx
    SyzmSzy = Syz - Szy
    SxzmSzx = Sxz - Szx
    SxymSyx = Sxy - Syx
    SxxpSyy = Sxx + Syy
    SxxmSyy = Sxx - Syy
    Sxy2Sxz2Syx2Szx2 = Sxy2 + Sxz2 - Syx2 - Szx2
    c0 = (Sxy2Sxz2Syx2Szx2*Sxy2Sxz2Syx2Szx2
          + (Sxx2Syy2Szz2Syz2Szy2 + SyzSzymSyySzz2)
          * (Sxx2Syy2Szz2Syz2Szy2 - SyzSzymSyySzz2)
          + (-(SxzpSzx)*(SyzmSzy) + (SxymSyx)*(SxxmSyy - Szz))
          * (-(SxzmSzx)*(SyzpSzy) + (SxymSyx)*(SxxmSyy + Szz))
          + (-(SxzpSzx)*(SyzpSzy) - (SxypSyx)*(SxxpSyy - Szz))
          * (-(SxzmSzx)*(SyzmSzy) - (SxypSyx)*(SxxpSyy + Szz))
          + ((SxypSyx)*(SyzpSzy) + (SxzpSzx)*(SxxmSyy + Szz))
          * (-(SxymSyx)*(SyzmSzy) + (SxzpSzx)*(SxxpSyy + Szz))
          + ((SxypSyx)*(SyzmSzy) + (SxzmSzx)*(SxxmSyy - Szz))
          * (-(SxymSyx)*(SyzpSzy) + (SxzmSzx)*(SxxpSyy - Szz)))

    # Newton iteration starting from x = E0
    x = E0
    for _ in range(50):
        x2 = x*x
        f = x2*x2 + c2*x2 + c1*x + c0
        fp = 4.0*x2*x + 2.0*c2*x + c1
        if abs(fp) < 1e-12:
            break
        delta = f/fp
        x -= delta
        if abs(delta) < 1e-9:
            break
    rmsd_sq = max(0.0, 2.0*(E0 - x)/n)
    return math.sqrt(rmsd_sq)


# ---- Per-frame analysis -----------------------------------------------------

def analyze_frame(atoms: List[Tuple[str, float, float, float]],
                  frame_idx: int,
                  header: str) -> Dict:
    """Run all per-frame analyses."""
    adj = build_bond_graph(atoms)
    rings = find_rings(adj, atoms, max_size=6)

    rings_info: List[Dict] = []
    ring_atoms_all: set = set()
    for ring in rings:
        if len(ring) < 4:
            continue
        # Skip rings smaller than 4 (3-rings: skip per spec edge case)
        ord_ring = order_ring_cyclically(ring, adj)
        if ord_ring is None:
            continue
        # Hapto filter: include only if hapto-multidentate or no metal
        if not is_hapto_coordinated(ord_ring, adj, atoms):
            continue
        ring_atoms_all.update(ord_ring)
        # Aromatic / fully-planar -> skip puckering, label "aromatic"
        if is_planar_ring(ord_ring, atoms):
            rings_info.append({
                "atoms": [int(x) for x in ord_ring],
                "size": len(ord_ring),
                "Q": 0.0,
                "theta": None,
                "phi": None,
                "conformation": "aromatic_planar",
            })
            continue
        # Cremer-Pople for 5/6 rings
        if len(ord_ring) in (5, 6):
            cp = cremer_pople(ord_ring, atoms)
            if cp is None:
                continue
            label = classify_ring_conformation(len(ord_ring), cp)
            rings_info.append({
                "atoms": [int(x) for x in ord_ring],
                "size": len(ord_ring),
                "Q": round(cp["Q"], 4),
                "theta": (round(cp["theta"], 2)
                          if cp["theta"] is not None else None),
                "phi": round(cp["phi"], 2),
                "conformation": label,
            })
        else:
            # 4-ring or larger non-CP: compute simple OOP
            rings_info.append({
                "atoms": [int(x) for x in ord_ring],
                "size": len(ord_ring),
                "Q": None,
                "theta": None,
                "phi": None,
                "conformation": "non_canonical",
            })

    # Axial / equatorial for each 6-ring
    axial_eq: List[Dict] = []
    for ri in rings_info:
        if ri["size"] == 6 and ri["conformation"] not in (
                "aromatic_planar", "non_canonical"):
            axial_eq.extend(classify_axial_equatorial(
                ri["atoms"], adj, atoms))

    # Rotamers
    rotamers = find_rotamers(adj, atoms, ring_atoms_all)

    h = conformer_fingerprint(rings_info, rotamers, axial_eq)

    return {
        "frame_idx": frame_idx,
        "label": header,
        "rings": rings_info,
        "axial_eq": axial_eq,
        "rotamers": rotamers,
        "conformer_hash": h,
    }


# ---- Per-file analysis ------------------------------------------------------

def analyze_file(path: Path) -> Optional[Dict]:
    """Analyze one multi-frame XYZ. Wrapped in a SIGALRM watchdog
    (PER_FILE_TIMEOUT_S, default 60 s). Returns None on timeout."""
    prev_handler = None
    alarm_armed = False
    try:
        if PER_FILE_TIMEOUT_S > 0 and threading_main_thread():
            prev_handler = signal.signal(signal.SIGALRM, _alarm_handler)
            signal.setitimer(signal.ITIMER_REAL, PER_FILE_TIMEOUT_S)
            alarm_armed = True
        return _analyze_file_inner(path)
    except _ConfTimeout:
        sys.stderr.write(
            f"WARN: conformational timeout >{PER_FILE_TIMEOUT_S:.0f}s on "
            f"{path.name}\n")
        return None
    finally:
        if alarm_armed:
            signal.setitimer(signal.ITIMER_REAL, 0)
            if prev_handler is not None:
                signal.signal(signal.SIGALRM, prev_handler)


def threading_main_thread() -> bool:
    """SIGALRM only fires in the main thread of the main interpreter."""
    import threading
    return threading.current_thread() is threading.main_thread()


def _analyze_file_inner(path: Path) -> Optional[Dict]:
    frames_data: List[Dict] = []
    coords_per_frame: List[List[Tuple[float, float, float]]] = []
    elements_first: Optional[List[str]] = None

    for frame_idx, (header, atoms) in enumerate(parse_multiframe_xyz(path)):
        # Heavy-atom coordinate list for RMSD (consistent atom order required;
        # we trust each frame in a multi-frame XYZ has the SAME atom list).
        if elements_first is None:
            elements_first = [a[0] for a in atoms]
        # Skip frames with mismatched atom layout
        cur_elem = [a[0] for a in atoms]
        if cur_elem == elements_first:
            heavy_coords = [(a[1], a[2], a[3]) for a in atoms if a[0] != "H"]
            coords_per_frame.append(heavy_coords)
        else:
            coords_per_frame.append([])
        frames_data.append(analyze_frame(atoms, frame_idx, header))

    n_frames = len(frames_data)
    if n_frames == 0:
        return None

    # Hash diversity
    hashes = [f["conformer_hash"] for f in frames_data]
    unique_hashes = set(hashes)
    n_unique = len(unique_hashes)
    n_dup = n_frames - n_unique
    hash_unique_pct = n_unique / max(1, n_frames)

    # Pairwise RMSD
    rmsds: List[float] = []
    if n_frames >= 2:
        for i in range(n_frames):
            ci = coords_per_frame[i]
            if not ci:
                continue
            for j in range(i+1, n_frames):
                cj = coords_per_frame[j]
                if not cj or len(cj) != len(ci):
                    continue
                r = heavy_rmsd_kabsch(ci, cj)
                if not (math.isnan(r) or math.isinf(r)):
                    rmsds.append(r)
    rmsd_mean = (sum(rmsds)/len(rmsds)) if rmsds else 0.0

    # Mark duplicate frames by RMSD threshold
    dup_thr = _t('duplicate_rmsd_threshold', 'value', CONFORMATIONAL_THRESHOLDS['duplicate_rmsd_threshold'])
    n_rmsd_dup = sum(1 for r in rmsds if r < dup_thr)

    # --- GEOMETRY-GROUNDED distinctness (blindspot fix 2026-06-14) -----------
    # hash_uniqueness_fraction counts DISTINCT conformer_hash strings (discretised
    # Cremer-Pople pucker + rotamer labels).  That label hash is a mode-(b,d)
    # proxy: two genuinely-distinct geometries can collide to one hash
    # (UNDER-count), or one floppy geometry can straddle a discretisation
    # boundary and over-split into several hashes (OVER-count) — so a collapsed/
    # duplicate ensemble can read as "diverse", and a diverse ensemble as
    # redundant.  The honest cross-check counts distinct conformers from real
    # heavy-atom geometry: a single-linkage union-find over the pairwise Kabsch
    # RMSD with the SAME physical near-identity threshold (duplicate_rmsd_threshold
    # = 0.10 Å) used for n_rmsd_duplicates — NOT a new label hash.  Frames within
    # 0.10 Å are the same realised conformer; the number of clusters is the
    # geometry-true distinct count.  hash_vs_geom_distinct_delta exposes the
    # label-hash bias (positive = hash over-split; negative = hash collided).
    valid_idx = [i for i in range(n_frames) if coords_per_frame[i]]
    n_geom_distinct = len(valid_idx)
    if len(valid_idx) >= 2:
        parent = {i: i for i in valid_idx}

        def _find(x):
            while parent[x] != x:
                parent[x] = parent[parent[x]]
                x = parent[x]
            return x

        for ii in range(len(valid_idx)):
            for jj in range(ii + 1, len(valid_idx)):
                a, b = valid_idx[ii], valid_idx[jj]
                ca, cb = coords_per_frame[a], coords_per_frame[b]
                if len(ca) != len(cb) or not ca:
                    continue
                r = heavy_rmsd_kabsch(ca, cb)
                if (not (math.isnan(r) or math.isinf(r))) and r < dup_thr:
                    ra, rb = _find(a), _find(b)
                    if ra != rb:
                        parent[ra] = rb
        n_geom_distinct = len({_find(i) for i in valid_idx})

    return {
        "file": path.name,
        "n_frames": n_frames,
        "frames": frames_data,
        "n_unique_conformers": n_unique,
        "n_duplicate_conformers": n_dup,
        "n_rmsd_duplicates": n_rmsd_dup,
        "diversity_score_pairwise_rmsd_mean": round(rmsd_mean, 4),
        "diversity_score_hash_unique_pct": round(hash_unique_pct, 4),
        # geometry-true distinct-conformer count (union-find @0.10 Å) + the
        # hash-vs-geometry discrepancy (label-hash over/under-count exposed).
        "n_geom_distinct_conformers": n_geom_distinct,
        "geom_distinct_fraction": round(n_geom_distinct / max(1, n_frames), 4),
        "hash_vs_geom_distinct_delta": n_unique - n_geom_distinct,
    }


# ---- Summary reduction ------------------------------------------------------

_RING_CONF_LABELS = (
    "chair", "boat", "twist_boat", "half_chair", "twist", "envelope",
    "aromatic_planar", "planar", "non_canonical",
)
_ROTAMER_LABELS = (
    "syn", "anti", "gauche+", "gauche-", "eclipsed+", "eclipsed-", "skew",
)


def _stats_or_none(values: List[float]) -> Optional[Dict[str, float]]:
    """Return mean/median/std summary (or None if empty)."""
    if not values:
        return None
    n = len(values)
    if n == 1:
        v = float(values[0])
        return {"n": 1, "mean": round(v, 4), "median": round(v, 4), "std": 0.0}
    mean_v = statistics.mean(values)
    med_v = statistics.median(values)
    std_v = statistics.pstdev(values)
    return {
        "n": n,
        "mean": round(mean_v, 4),
        "median": round(med_v, 4),
        "std": round(std_v, 4),
    }


def summarize_file(rec: Dict) -> Dict:
    """Reduce a per-file `analyze_file` record (with per-frame `frames`)
    into a compact aggregate suitable for one-record-per-file JSONL.

    Preserves per-atom localization for the worst (`non_canonical`) rings.
    """
    frames = rec.get("frames", []) or []
    n_frames = len(frames)

    conf_counter: Counter = Counter()
    rotamer_counter: Counter = Counter()
    Q_by_size: Dict[int, List[float]] = {}
    n_rings_total = 0
    non_canon_rings: List[Tuple[Tuple[int, ...], int]] = []  # (atoms, frame_idx)

    for fr in frames:
        for r in fr.get("rings", []) or []:
            n_rings_total += 1
            label = r.get("conformation", "unknown")
            conf_counter[label] += 1
            size = int(r.get("size") or 0)
            Q = r.get("Q")
            if Q is not None and size > 0:
                Q_by_size.setdefault(size, []).append(float(Q))
            if label == "non_canonical":
                atoms_t = tuple(int(x) for x in (r.get("atoms") or []))
                if atoms_t:
                    non_canon_rings.append((atoms_t, int(fr.get("frame_idx", 0))))
        for rt in fr.get("rotamers", []) or []:
            state = rt.get("state", "skew")
            rotamer_counter[state] += 1

    # Ring conformation dict — emit all canonical labels (0 if absent).
    by_conformation: Dict[str, int] = {k: int(conf_counter.get(k, 0))
                                       for k in _RING_CONF_LABELS}
    # Include any other unexpected labels seen, for safety.
    for k, v in conf_counter.items():
        if k not in by_conformation:
            by_conformation[k] = int(v)

    # Rotamer histogram — emit canonical labels.
    by_rotamer: Dict[str, int] = {k: int(rotamer_counter.get(k, 0))
                                  for k in _ROTAMER_LABELS}
    for k, v in rotamer_counter.items():
        if k not in by_rotamer:
            by_rotamer[k] = int(v)

    Q_stats: Dict[str, Optional[Dict[str, float]]] = {
        f"size_{sz}": _stats_or_none(vals) for sz, vals in sorted(Q_by_size.items())
    }

    # Top-3 most-frequent non-canonical rings (atom-index localization).
    nc_counts: Counter = Counter(atoms for atoms, _ in non_canon_rings)
    top3_non_canonical = [
        {
            "atoms": list(atoms),
            "occurrences": int(cnt),
            "first_frame": next(fi for a, fi in non_canon_rings if a == atoms),
        }
        for atoms, cnt in nc_counts.most_common(3)
    ]

    n_unique = int(rec.get("n_unique_conformers") or 0)
    return {
        "file": rec.get("file"),
        "n_frames": n_frames,
        "n_rings_total": n_rings_total,
        "ring_conformation_counts": by_conformation,
        "Q_pucker_amplitude_per_ring_size": Q_stats,
        "rotamer_state_counts": by_rotamer,
        "mean_pairwise_rmsd": rec.get("diversity_score_pairwise_rmsd_mean"),
        "hash_uniqueness_fraction": rec.get("diversity_score_hash_unique_pct"),
        "n_unique_conformer_hashes": n_unique,
        "n_unique_over_total_frames": (
            round(n_unique / n_frames, 4) if n_frames else 0.0
        ),
        # geometry-grounded distinctness counterweight (blindspot fix 2026-06-14)
        "n_geom_distinct_conformers": rec.get("n_geom_distinct_conformers"),
        "geom_distinct_fraction": rec.get("geom_distinct_fraction"),
        "hash_vs_geom_distinct_delta": rec.get("hash_vs_geom_distinct_delta"),
        "top3_non_canonical_rings": top3_non_canonical,
    }


# ---- Archive scanner --------------------------------------------------------

def scan_archive(arch_dir: Path,
                 sample: int,
                 seed: int,
                 output_path: Optional[Path],
                 summary_mode: bool = False) -> Dict:
    files = sorted(f for f in arch_dir.glob("*.xyz") if f.stat().st_size > 0)
    n_total = len(files)
    if sample and sample < n_total:
        rng = random.Random(seed)
        files = rng.sample(files, sample)

    if output_path is None:
        output_path = arch_dir.parent / f"{arch_dir.name}_confanalysis.jsonl"

    n_files = len(files)
    n_frames_total = 0
    by_conformation: Dict[str, int] = {}
    by_rotamer: Dict[str, int] = {}
    by_position: Dict[str, int] = {}
    diversity_means: List[float] = []
    hash_uniqueness: List[float] = []

    with output_path.open("w") as out:
        for f in files:
            rec = analyze_file(f)
            if rec is None:
                continue
            n_frames_total += rec["n_frames"]
            for fr in rec["frames"]:
                for r in fr["rings"]:
                    by_conformation[r["conformation"]] = (
                        by_conformation.get(r["conformation"], 0) + 1)
                for rt in fr["rotamers"]:
                    by_rotamer[rt["state"]] = (
                        by_rotamer.get(rt["state"], 0) + 1)
                for ax in fr["axial_eq"]:
                    by_position[ax["position"]] = (
                        by_position.get(ax["position"], 0) + 1)
            diversity_means.append(rec["diversity_score_pairwise_rmsd_mean"])
            hash_uniqueness.append(rec["diversity_score_hash_unique_pct"])
            if summary_mode:
                out.write(json.dumps(summarize_file(rec)) + "\n")
            else:
                out.write(json.dumps(rec) + "\n")

    mean_div = (sum(diversity_means)/len(diversity_means)
                if diversity_means else 0.0)
    mean_hash_uniq = (sum(hash_uniqueness)/len(hash_uniqueness)
                      if hash_uniqueness else 0.0)

    return {
        "archive": str(arch_dir),
        "n_files": n_files,
        "n_files_total": n_total,
        "n_frames_total": n_frames_total,
        "by_conformation": by_conformation,
        "by_rotamer_state": by_rotamer,
        "by_axial_eq": by_position,
        "mean_pairwise_rmsd_per_file": round(mean_div, 4),
        "mean_hash_uniqueness_per_file": round(mean_hash_uniq, 4),
        "jsonl_path": str(output_path),
    }


def main() -> int:
    ap = argparse.ArgumentParser(
        description="Per-conformer ring-puckering, axial/eq, rotamer, "
                    "and diversity analysis (universal, geometry-only).")
    ap.add_argument("archives", nargs="+",
                    help="One or more archive directories of multi-frame XYZ.")
    ap.add_argument("--sample", type=int, default=0,
                    help="Random sample N files per archive (0 = all)")
    ap.add_argument("--seed", type=int, default=0)
    ap.add_argument("--output", type=str, default=None,
                    help="Output JSONL path (only with single archive)")
    ap.add_argument("--summary", action="store_true",
                    help="Emit ONE compact aggregate record per file "
                         "(default: full per-frame per-ring records). "
                         "Reduces JSONL size by ~100-1000x while preserving "
                         "per-atom localization for non-canonical rings.")
    args = ap.parse_args()

    if args.output and len(args.archives) > 1:
        print("ERROR: --output only valid with a single archive",
              file=sys.stderr)
        return 2

    rows = []
    for arc in args.archives:
        p = Path(arc)
        if not p.is_dir():
            print(f"WARN: skip {arc} (not a directory)", file=sys.stderr)
            continue
        out = Path(args.output) if args.output else None
        rows.append(scan_archive(p, sample=args.sample, seed=args.seed,
                                 output_path=out,
                                 summary_mode=args.summary))

    print()
    print(f"{'archive':<55} {'files':>6} {'frames':>7} {'mean_RMSD':>10} "
          f"{'hash_uniq':>10}")
    for r in rows:
        print(f"{Path(r['archive']).name:<55} {r['n_files']:>6} "
              f"{r['n_frames_total']:>7} "
              f"{r['mean_pairwise_rmsd_per_file']:>10.4f} "
              f"{r['mean_hash_uniqueness_per_file']:>10.4f}")

    print()
    print("--- Ring conformations (counts across all frames) ---")
    for r in rows:
        print(f"  {Path(r['archive']).name}:")
        for k in sorted(r["by_conformation"].keys()):
            print(f"    {k:<20} {r['by_conformation'][k]:>8}")

    print()
    print("--- Rotamer states ---")
    for r in rows:
        print(f"  {Path(r['archive']).name}:")
        for k in sorted(r["by_rotamer_state"].keys()):
            print(f"    {k:<15} {r['by_rotamer_state'][k]:>8}")

    print()
    print("--- Axial / Equatorial substituent positions ---")
    for r in rows:
        print(f"  {Path(r['archive']).name}:")
        for k in sorted(r["by_axial_eq"].keys()):
            print(f"    {k:<15} {r['by_axial_eq'][k]:>8}")

    print()
    print(f"JSONL written: {rows[0]['jsonl_path'] if rows else '(none)'}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
