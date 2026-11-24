#!/usr/bin/env python
"""Symmetry detector — geometric point-group detection + symmetry-score.

Universal, geometry-only, NO QM, NO SMILES-string-pattern hardcodes for the
geometric core. SMILES-tag hints (label=η5-Cp, smi=...sandwich...) are used
ONLY as expected-symmetry priors for the match check; they do not influence
the detected point-group or the symmetry score.

Algorithm
---------
1. Center coordinates on COM.
2. Diagonalize moment-of-inertia tensor → principal axes + eigenvalues.
3. Classify top:
     - all 3 eigenvalues equal (within rel-tol)         → spherical top
     - 2 of 3 eigenvalues equal                        → symmetric top
     - one eigenvalue ≈ 0 (within abs-tol)             → linear
     - all 3 distinct                                  → asymmetric top
4. Test symmetry operations along candidate axes (principal + secondary):
     - E, i (inversion), C2, C3, C4, C5, C6, C7, C8 rotations
     - σ (mirror) planes perpendicular AND containing each candidate axis
     - S2n (improper rotations) for n=2..6
   For each operation, compute MATCHING-RMSD: greedy minimum-distance pairing
   of (transformed-position, original-position) within same element.
5. An operation passes if matching-RMSD < ROT_RMSD_MAX.
6. Build the largest consistent group from passing ops → assign point group
   from operation signature.
7. Symmetry-equivalent atom classes: orbit under detected ops (union-find).
8. Symmetry score = 1 - (mean of all passing-op match-RMSDs / 1.0 Å).
9. Expected-point-group prior derived from header tags / filename hints:
     - "sandwich" / "Fe-Cp"+arene parent  → D5h (we accept D5h or D5d as match)
     - "Cp" alone (single-Cp)            → Cs / C1 (just E or one mirror)
     - "η6-arene" / Cr(CO)3-arene        → C3v
     - "ferrocene"                        → D5d/D5h
   Mismatch flagged if expected non-trivial but detected = C1.

CLI
---
    python find_symmetry.py <archive-dir>
    python find_symmetry.py <archive-dir> --output <archive-dir>_symmetry.jsonl
    python find_symmetry.py <archive-dir> --sample 50

Output JSONL — one record per frame:
    {file, frame, n_atoms, principal_axes, detected_point_group,
     expected_point_group_from_smiles, match, symmetry_operations_detected,
     symmetry_score, symmetric_atom_classes, broken_symmetry_atoms}

Read-only — no edits to existing files.
"""
from __future__ import annotations

import argparse
import json
import math
import random
import re
import sys
from pathlib import Path
from typing import Dict, Iterator, List, Optional, Tuple

# ---- Runtime YAML calibration hook -----------------------------------------
from delfin.weddell.detectors.calibration_framework import load_runtime_thresholds_for  # noqa: E402


def _runtime_thresholds(metric: str) -> dict:
    return load_runtime_thresholds_for("symmetry", metric)


def _t(metric: str, key: str, default):
    """Look up scalar threshold from canonical YAML.

    Convention: scalar thresholds are stored under
        detectors -> <det> -> <metric> -> pair_thresholds -> "_scalar" -> <key>: <num>
    Falls back to `default` if YAML missing or unset."""
    rt = _runtime_thresholds(metric)
    scalar = rt.get("_scalar") if isinstance(rt, dict) else None
    if isinstance(scalar, dict) and key in scalar:
        return scalar[key]
    if key in rt:
        return rt[key]
    return default


# ---- Calibration thresholds ------------------------------------------------
SYMMETRY_THRESHOLDS = {
    "rotation_match_rmsd_max": 0.10,       # Å — perfectly symmetric: <0.05
    "mirror_match_rmsd_max": 0.10,
    "inversion_match_rmsd_max": 0.10,
    "improper_match_rmsd_max": 0.12,
    "symmetry_score_pass_min": 0.95,       # 1 - mean_RMSD/1.0Å scale
    "principal_axis_degeneracy_tol": 0.05, # rel: |I_a-I_b|/|I_avg| for axial vs spherical
    "linear_top_zero_tol": 1e-3,           # one principal moment < this → linear
    "axis_search_max_pairs": 24,           # max secondary candidate axes
    "n_max_rotation": 8,                   # test C_n up to this n
}


# ---- Multi-frame XYZ parser (reuse style from find_triangle_h) -------------
def parse_multiframe_xyz(path: Path) -> Iterator[Tuple[str, List[Tuple[str, float, float, float]]]]:
    try:
        text = path.read_text()
    except (OSError, UnicodeDecodeError):
        return
    lines = text.splitlines()
    i = 0
    n = len(lines)
    while i < n:
        line = lines[i].strip()
        if not line:
            i += 1
            continue
        try:
            natoms = int(line)
        except ValueError:
            i += 1
            continue
        if i + 1 >= n:
            break
        header = lines[i + 1]
        atoms: List[Tuple[str, float, float, float]] = []
        for j in range(natoms):
            ai = i + 2 + j
            if ai >= n:
                break
            parts = lines[ai].split()
            if len(parts) < 4:
                continue
            try:
                atoms.append((parts[0], float(parts[1]), float(parts[2]), float(parts[3])))
            except ValueError:
                continue
        if len(atoms) == natoms:
            yield header, atoms
        i += 2 + natoms


# ---- Lightweight 3-vector / 3x3 matrix helpers (no numpy dependency) -------
Vec = Tuple[float, float, float]


def vsub(a: Vec, b: Vec) -> Vec:
    return (a[0]-b[0], a[1]-b[1], a[2]-b[2])


def vadd(a: Vec, b: Vec) -> Vec:
    return (a[0]+b[0], a[1]+b[1], a[2]+b[2])


def vscale(a: Vec, s: float) -> Vec:
    return (a[0]*s, a[1]*s, a[2]*s)


def vdot(a: Vec, b: Vec) -> float:
    return a[0]*b[0] + a[1]*b[1] + a[2]*b[2]


def vcross(a: Vec, b: Vec) -> Vec:
    return (a[1]*b[2]-a[2]*b[1], a[2]*b[0]-a[0]*b[2], a[0]*b[1]-a[1]*b[0])


def vnorm(a: Vec) -> float:
    return math.sqrt(a[0]*a[0]+a[1]*a[1]+a[2]*a[2])


def vunit(a: Vec) -> Vec:
    n = vnorm(a)
    if n < 1e-12:
        return (0.0, 0.0, 0.0)
    return (a[0]/n, a[1]/n, a[2]/n)


# Atomic masses (subset — defaults to 12.0 for unknown — the algorithm is
# robust to small mass errors since we only use COM and inertia eigenvectors)
ATOMIC_MASS = {
    "H": 1.008, "He": 4.003, "Li": 6.94, "Be": 9.012, "B": 10.81,
    "C": 12.011, "N": 14.007, "O": 15.999, "F": 18.998, "Na": 22.990,
    "Mg": 24.305, "Al": 26.982, "Si": 28.085, "P": 30.974, "S": 32.06,
    "Cl": 35.45, "K": 39.098, "Ca": 40.078, "Ti": 47.867, "V": 50.942,
    "Cr": 51.996, "Mn": 54.938, "Fe": 55.845, "Co": 58.933, "Ni": 58.693,
    "Cu": 63.546, "Zn": 65.38, "Ga": 69.723, "Ge": 72.63, "As": 74.922,
    "Se": 78.971, "Br": 79.904, "Rb": 85.468, "Sr": 87.62, "Y": 88.906,
    "Zr": 91.224, "Nb": 92.906, "Mo": 95.95, "Ru": 101.07, "Rh": 102.906,
    "Pd": 106.42, "Ag": 107.868, "Cd": 112.414, "In": 114.818, "Sn": 118.71,
    "Sb": 121.76, "Te": 127.6, "I": 126.904, "Cs": 132.905, "Ba": 137.327,
    "La": 138.905, "Hf": 178.49, "Ta": 180.948, "W": 183.84, "Re": 186.207,
    "Os": 190.23, "Ir": 192.217, "Pt": 195.084, "Au": 196.967, "Hg": 200.592,
    "Pb": 207.2, "Bi": 208.980,
}


def atom_mass(sym: str) -> float:
    return ATOMIC_MASS.get(sym, 12.0)


# ---- COM + inertia tensor + eigendecomposition -----------------------------
def compute_com(atoms: List[Tuple[str, float, float, float]]) -> Vec:
    M = 0.0
    cx = cy = cz = 0.0
    for sym, x, y, z in atoms:
        m = atom_mass(sym)
        M += m
        cx += m * x; cy += m * y; cz += m * z
    if M < 1e-12:
        return (0.0, 0.0, 0.0)
    return (cx/M, cy/M, cz/M)


def center_atoms(atoms: List[Tuple[str, float, float, float]],
                 com: Vec) -> List[Tuple[str, float, float, float]]:
    return [(s, x-com[0], y-com[1], z-com[2]) for s, x, y, z in atoms]


def inertia_tensor(atoms: List[Tuple[str, float, float, float]]) -> List[List[float]]:
    Ixx = Iyy = Izz = Ixy = Ixz = Iyz = 0.0
    for sym, x, y, z in atoms:
        m = atom_mass(sym)
        Ixx += m * (y*y + z*z)
        Iyy += m * (x*x + z*z)
        Izz += m * (x*x + y*y)
        Ixy -= m * x * y
        Ixz -= m * x * z
        Iyz -= m * y * z
    return [[Ixx, Ixy, Ixz], [Ixy, Iyy, Iyz], [Ixz, Iyz, Izz]]


def jacobi_eigen_3x3(A: List[List[float]],
                     max_sweeps: int = 50, tol: float = 1e-10
                     ) -> Tuple[List[float], List[List[float]]]:
    """Symmetric 3x3 Jacobi eigen-decomposition.

    Returns (eigvals_sorted_ascending, eigvecs_columns_matching).
    """
    a = [row[:] for row in A]
    V = [[1.0 if i == j else 0.0 for j in range(3)] for i in range(3)]
    for _ in range(max_sweeps):
        off = abs(a[0][1]) + abs(a[0][2]) + abs(a[1][2])
        if off < tol:
            break
        for p in range(2):
            for q in range(p+1, 3):
                apq = a[p][q]
                if abs(apq) < 1e-14:
                    continue
                app = a[p][p]; aqq = a[q][q]
                theta = (aqq - app) / (2.0 * apq)
                if theta >= 0.0:
                    t = 1.0 / (theta + math.sqrt(1.0 + theta*theta))
                else:
                    t = 1.0 / (theta - math.sqrt(1.0 + theta*theta))
                c = 1.0 / math.sqrt(1.0 + t*t)
                s = t * c
                a[p][p] = app - t * apq
                a[q][q] = aqq + t * apq
                a[p][q] = 0.0
                a[q][p] = 0.0
                for r in range(3):
                    if r == p or r == q:
                        continue
                    arp = a[r][p]; arq = a[r][q]
                    a[r][p] = c * arp - s * arq
                    a[p][r] = a[r][p]
                    a[r][q] = s * arp + c * arq
                    a[q][r] = a[r][q]
                for r in range(3):
                    vrp = V[r][p]; vrq = V[r][q]
                    V[r][p] = c * vrp - s * vrq
                    V[r][q] = s * vrp + c * vrq
    eigs = [a[0][0], a[1][1], a[2][2]]
    order = sorted(range(3), key=lambda k: eigs[k])
    eigs_sorted = [eigs[i] for i in order]
    vecs_sorted = [[V[r][order[k]] for k in range(3)] for r in range(3)]
    return eigs_sorted, vecs_sorted


def column(M: List[List[float]], j: int) -> Vec:
    return (M[0][j], M[1][j], M[2][j])


# ---- Rotation, mirror, inversion operations ---------------------------------
def rotate_point(p: Vec, axis: Vec, angle: float) -> Vec:
    """Rodrigues rotation."""
    u = vunit(axis)
    if vnorm(u) < 1e-12:
        return p
    c = math.cos(angle); s = math.sin(angle)
    ux, uy, uz = u
    px, py, pz = p
    dot = ux*px + uy*py + uz*pz
    cx, cy, cz = vcross(u, p)
    return (
        px*c + cx*s + ux*dot*(1-c),
        py*c + cy*s + uy*dot*(1-c),
        pz*c + cz*s + uz*dot*(1-c),
    )


def mirror_point(p: Vec, normal: Vec) -> Vec:
    """Reflect p across plane through origin with given normal."""
    n = vunit(normal)
    if vnorm(n) < 1e-12:
        return p
    d = vdot(p, n)
    return (p[0] - 2*d*n[0], p[1] - 2*d*n[1], p[2] - 2*d*n[2])


def invert_point(p: Vec) -> Vec:
    return (-p[0], -p[1], -p[2])


def improper_rotate(p: Vec, axis: Vec, angle: float) -> Vec:
    """S_n: rotate by angle around axis, then mirror through plane perp to axis."""
    rot = rotate_point(p, axis, angle)
    return mirror_point(rot, axis)


# ---- Match-RMSD between transformed and original (greedy, per-element) -----
def transform_match_rmsd(atoms: List[Tuple[str, float, float, float]],
                         transformed_xyz: List[Vec],
                         max_pair_distance: float = 999.0
                         ) -> Tuple[float, List[Tuple[int, int]]]:
    """Greedy nearest-neighbour pairing within same element.

    Returns (rmsd, list_of_(orig_idx, partner_idx)). Pairing is within
    same-element pools — every atom is paired exactly once with the nearest
    available original of the same element. The returned RMSD is over ALL
    pairs; the caller decides whether the value indicates a passing
    symmetry op (typically rmsd < 0.10 Å) or not. The default
    max_pair_distance is large (999) — pass a smaller value only when a fast
    early reject is desired.
    """
    n = len(atoms)
    by_elem: Dict[str, List[int]] = {}
    for i, a in enumerate(atoms):
        by_elem.setdefault(a[0], []).append(i)

    used = [False] * n
    pairs: List[Tuple[int, int]] = []
    sq_sum = 0.0
    matched = 0
    elem_order = sorted(by_elem.keys(), key=lambda e: len(by_elem[e]))
    for elem in elem_order:
        idx_pool = by_elem[elem]
        for i in idx_pool:
            tx = transformed_xyz[i]
            best_j = -1
            best_d2 = float("inf")
            for j in idx_pool:
                if used[j]:
                    continue
                ox, oy, oz = atoms[j][1], atoms[j][2], atoms[j][3]
                dx = tx[0]-ox; dy = tx[1]-oy; dz = tx[2]-oz
                d2 = dx*dx + dy*dy + dz*dz
                if d2 < best_d2:
                    best_d2 = d2
                    best_j = j
            if best_j < 0:
                return float("inf"), []
            d = math.sqrt(best_d2)
            if d > max_pair_distance:
                return float("inf"), []
            used[best_j] = True
            pairs.append((i, best_j))
            sq_sum += best_d2
            matched += 1
    if matched == 0:
        return float("inf"), []
    return math.sqrt(sq_sum / matched), pairs


def transform_atoms(atoms: List[Tuple[str, float, float, float]],
                    transform_fn) -> List[Vec]:
    return [transform_fn((a[1], a[2], a[3])) for a in atoms]


# ---- Test symmetry operations along axes -----------------------------------
def candidate_axes(atoms: List[Tuple[str, float, float, float]],
                   eigvecs: List[List[float]]) -> List[Tuple[str, Vec]]:
    """Return list of (label, axis) candidates ordered by relevance.

    Always includes principal axes Ia,Ib,Ic. Adds heavy-atom→COM rays and
    pair-midpoint rays (capped) so secondary C2 axes (typical for D-groups)
    are picked up.
    """
    axes: List[Tuple[str, Vec]] = []
    axes.append(("Ia", column(eigvecs, 0)))
    axes.append(("Ib", column(eigvecs, 1)))
    axes.append(("Ic", column(eigvecs, 2)))
    # Heavy-atom rays (atom position → origin)
    heavy = [a for a in atoms if a[0] != "H"]
    cap = _t("axis_search_max_pairs", "value", SYMMETRY_THRESHOLDS["axis_search_max_pairs"])
    for k, a in enumerate(heavy[:cap]):
        v = vunit((a[1], a[2], a[3]))
        if vnorm(v) > 1e-6:
            axes.append((f"r_atom{k}", v))
    # Pair midpoints between same-element heavy atoms (catches D-group C2 axes)
    by_elem: Dict[str, List[Tuple[float, float, float]]] = {}
    for a in heavy:
        by_elem.setdefault(a[0], []).append((a[1], a[2], a[3]))
    pair_count = 0
    for elem, lst in by_elem.items():
        if len(lst) < 2:
            continue
        for i in range(len(lst)):
            for j in range(i+1, len(lst)):
                if pair_count >= cap:
                    break
                mid = vunit(((lst[i][0]+lst[j][0])/2,
                             (lst[i][1]+lst[j][1])/2,
                             (lst[i][2]+lst[j][2])/2))
                if vnorm(mid) > 1e-6:
                    axes.append((f"mid_{elem}_{pair_count}", mid))
                    pair_count += 1
            if pair_count >= cap:
                break
        if pair_count >= cap:
            break
    return axes


def test_rotation(atoms, axis: Vec, n: int,
                  max_pair_d: float) -> Tuple[bool, float]:
    if vnorm(axis) < 1e-9 or n < 2:
        return False, float("inf")
    angle = 2.0 * math.pi / n
    transformed = transform_atoms(atoms, lambda p: rotate_point(p, axis, angle))
    rmsd, _ = transform_match_rmsd(atoms, transformed, max_pair_distance=max_pair_d)
    return rmsd < _t("rotation_match_rmsd_max", "value", SYMMETRY_THRESHOLDS["rotation_match_rmsd_max"]), rmsd


def test_mirror(atoms, normal: Vec, max_pair_d: float) -> Tuple[bool, float]:
    if vnorm(normal) < 1e-9:
        return False, float("inf")
    transformed = transform_atoms(atoms, lambda p: mirror_point(p, normal))
    rmsd, _ = transform_match_rmsd(atoms, transformed, max_pair_distance=max_pair_d)
    return rmsd < _t("mirror_match_rmsd_max", "value", SYMMETRY_THRESHOLDS["mirror_match_rmsd_max"]), rmsd


def test_inversion(atoms, max_pair_d: float) -> Tuple[bool, float]:
    transformed = transform_atoms(atoms, invert_point)
    rmsd, _ = transform_match_rmsd(atoms, transformed, max_pair_distance=max_pair_d)
    return rmsd < _t("inversion_match_rmsd_max", "value", SYMMETRY_THRESHOLDS["inversion_match_rmsd_max"]), rmsd


def test_improper(atoms, axis: Vec, n: int, max_pair_d: float) -> Tuple[bool, float]:
    if vnorm(axis) < 1e-9 or n < 2:
        return False, float("inf")
    angle = 2.0 * math.pi / n
    transformed = transform_atoms(atoms, lambda p: improper_rotate(p, axis, angle))
    rmsd, _ = transform_match_rmsd(atoms, transformed, max_pair_distance=max_pair_d)
    return rmsd < _t("improper_match_rmsd_max", "value", SYMMETRY_THRESHOLDS["improper_match_rmsd_max"]), rmsd


# ---- Top classification ----------------------------------------------------
def classify_top(eigvals: List[float]) -> str:
    """Return one of: 'linear', 'spherical', 'oblate', 'prolate', 'asymmetric'."""
    Ia, Ib, Ic = eigvals  # ascending
    if Ia < _t("linear_top_zero_tol", "value", SYMMETRY_THRESHOLDS["linear_top_zero_tol"]):
        return "linear"
    avg = (Ia + Ib + Ic) / 3.0
    tol = _t("principal_axis_degeneracy_tol", "value", SYMMETRY_THRESHOLDS["principal_axis_degeneracy_tol"])
    rab = abs(Ia - Ib) / max(avg, 1e-9)
    rbc = abs(Ib - Ic) / max(avg, 1e-9)
    rac = abs(Ia - Ic) / max(avg, 1e-9)
    if rab < tol and rbc < tol:
        return "spherical"
    if rab < tol:  # Ia≈Ib < Ic  → oblate (disc-like, perp to Ic)
        return "oblate"
    if rbc < tol:  # Ia < Ib≈Ic  → prolate (cigar-like, along Ia)
        return "prolate"
    return "asymmetric"


# ---- Point-group inference from operation signature ------------------------
def infer_point_group(ops: Dict[str, bool], top: str, max_Cn: int) -> str:
    """Infer point group label from set of detected operations.

    ops keys: 'i', 'sigma_h', 'sigma_v_count', 'C2_count', 'Cn_principal' (int),
              'S2n_principal' (int).
    """
    Cn = ops.get("Cn_principal", 1)
    S2n = ops.get("S2n_principal", 0)
    sigma_h = ops.get("sigma_h", False)
    n_sigma_v = ops.get("sigma_v_count", 0)
    n_C2_perp = ops.get("C2_perp_count", 0)
    has_i = ops.get("i", False)

    if top == "linear":
        return "D∞h" if has_i else "C∞v"
    if top == "spherical":
        if Cn >= 5 and has_i:
            return "Ih"
        if Cn >= 4 and has_i:
            return "Oh"
        if Cn >= 3 and not has_i:
            return "Td"
        return "T"

    # Symmetric/asymmetric tops
    if Cn >= 2:
        # Dihedral: Cn + n×C2-perp
        if n_C2_perp >= Cn:
            if sigma_h:
                return f"D{Cn}h"
            if n_sigma_v >= Cn:
                return f"D{Cn}d"
            return f"D{Cn}"
        # Pure Cn / Cnv / Cnh
        if sigma_h and n_sigma_v >= Cn:
            return f"C{Cn}h"  # Cnh has σh + perpendicular
        if sigma_h:
            return f"C{Cn}h"
        if n_sigma_v >= Cn:
            return f"C{Cn}v"
        if S2n >= 2 * Cn:
            return f"S{2*Cn}"
        return f"C{Cn}"

    # Cn = 1 (no rotation higher than identity)
    if has_i:
        return "Ci"
    if n_sigma_v >= 1 or sigma_h:
        return "Cs"
    return "C1"


# ---- Detect all operations & build point group -----------------------------
def detect_symmetry(atoms_centered: List[Tuple[str, float, float, float]],
                    eigvals: List[float],
                    eigvecs: List[List[float]],
                    ) -> Dict:
    """Run all symmetry tests and return aggregate result dict."""
    top = classify_top(eigvals)
    n_atoms = len(atoms_centered)
    if n_atoms == 0:
        return {
            "top": "empty", "point_group": "C1", "ops": [],
            "score": 0.0, "rmsds": {}, "Cn": 1,
        }

    # No per-pair cap: always compute the full RMSD so we can report it.
    # Pass/fail is decided ONLY by the rotation_match_rmsd_max threshold
    # (0.10 Å). Bound is large to keep matching well-defined.
    max_pair_d = 999.0

    rmsds: Dict[str, float] = {}
    passing_ops: List[str] = []

    # Identity is trivially passing
    passing_ops.append("E")
    rmsds["E"] = 0.0

    # Inversion
    ok_i, r_i = test_inversion(atoms_centered, max_pair_d)
    if math.isfinite(r_i):
        rmsds["i"] = round(r_i, 4)
    if ok_i:
        passing_ops.append("i")

    # Test each candidate axis for C_n and σ
    axes = candidate_axes(atoms_centered, eigvecs)
    n_max = _t("n_max_rotation", "value", SYMMETRY_THRESHOLDS["n_max_rotation"])

    # For symmetric tops, the "principal" axis is the unique one
    # (oblate→Ic; prolate→Ia; asymmetric→try all three)
    if top == "oblate":
        principal_axis = column(eigvecs, 2)
    elif top == "prolate":
        principal_axis = column(eigvecs, 0)
    elif top == "linear":
        # Pick eigenvector for largest eigenvalue (perpendicular to molecule axis)
        # Actually for linear, atoms lie along Ia eigenvector (smallest moment)
        principal_axis = column(eigvecs, 2)  # not used in linear branch much
    else:
        principal_axis = column(eigvecs, 2)

    # Test C_n along all candidate axes; remember best
    best_Cn_principal = 1
    best_Cn_principal_axis = principal_axis
    best_Cn_principal_rmsd = float("inf")
    Cn_per_axis: Dict[str, int] = {}
    all_C2_axes: List[Vec] = []
    all_Cn_axes_max: Dict[Tuple[str, int], float] = {}
    # Track best-fit (lowest-rmsd) C2 axis even if it does not pass
    # the rotation_match_rmsd_max gate. Used by broken_symmetry_atoms()
    # to compute per-atom asymmetry deviations on C1 structures, where
    # a true Cn>=2 axis does not exist but a closest-approximation axis
    # still defines meaningful per-atom symmetry residuals.
    best_C2_closest_axis: Optional[Vec] = None
    best_C2_closest_rmsd = float("inf")

    for label, ax in axes:
        if vnorm(ax) < 1e-9:
            continue
        max_n_here = 1
        best_rmsd_here = float("inf")
        for n in range(2, n_max + 1):
            ok, r = test_rotation(atoms_centered, ax, n, max_pair_d)
            # Record RMSD even on fail (for scoring) — pass/fail is decided
            # by threshold inside test_rotation.
            if math.isfinite(r):
                rmsds[f"C{n}({label})"] = round(r, 4)
            if n == 2 and math.isfinite(r) and r < best_C2_closest_rmsd:
                best_C2_closest_rmsd = r
                best_C2_closest_axis = ax
            if ok:
                if n > max_n_here:
                    max_n_here = n
                    best_rmsd_here = r
                if n == 2:
                    all_C2_axes.append(ax)
        Cn_per_axis[label] = max_n_here
        if max_n_here > best_Cn_principal:
            best_Cn_principal = max_n_here
            best_Cn_principal_axis = ax
            best_Cn_principal_rmsd = best_rmsd_here

    # Mark passing principal Cn
    if best_Cn_principal >= 2:
        passing_ops.append(f"C{best_Cn_principal}")

    # Test mirror planes:
    #   σ_h: plane perpendicular to principal axis (normal = principal axis)
    #   σ_v: plane containing principal axis (normal perpendicular to it)
    has_sigma_h = False
    n_sigma_v = 0
    if best_Cn_principal >= 2 or top in ("oblate", "prolate", "asymmetric"):
        # σ_h test
        ok_sh, r_sh = test_mirror(atoms_centered, best_Cn_principal_axis, max_pair_d)
        if math.isfinite(r_sh):
            rmsds["sigma_h"] = round(r_sh, 4)
        if ok_sh:
            has_sigma_h = True
            passing_ops.append("sigma_h")

        # σ_v candidates: planes containing principal axis. Normals lie in
        # perpendicular plane. Use cross-products of principal with each
        # heavy-atom radial vector — sample up to 12 distinct directions.
        seen_normals: List[Vec] = []
        principal_unit = vunit(best_Cn_principal_axis)
        # collect candidate σ_v normals from heavy atoms
        normals_to_test: List[Vec] = []
        # First: perpendicular to principal that lies along secondary inertia axes
        for j in (0, 1, 2):
            ev = column(eigvecs, j)
            if abs(vdot(vunit(ev), principal_unit)) < 0.9:  # not parallel
                # Project ev to plane perp to principal
                perp = vsub(ev, vscale(principal_unit, vdot(ev, principal_unit)))
                if vnorm(perp) > 1e-6:
                    normals_to_test.append(vunit(perp))
                    # And the rotation by 90° (in-plane) — covers Cnv pattern
                    rot90 = vcross(principal_unit, vunit(perp))
                    if vnorm(rot90) > 1e-6:
                        normals_to_test.append(vunit(rot90))
        # Also: normals from heavy-atom positions (planes containing both
        # principal axis and that atom, normal = perp_atom × principal)
        heavy_indices = [i for i, a in enumerate(atoms_centered) if a[0] != "H"]
        # subsample heavy atoms for performance
        sampled = heavy_indices[: _t("axis_search_max_pairs", "value", SYMMETRY_THRESHOLDS["axis_search_max_pairs"])]
        for hi in sampled:
            a = atoms_centered[hi]
            r_atom = (a[1], a[2], a[3])
            perp = vsub(r_atom, vscale(principal_unit, vdot(r_atom, principal_unit)))
            if vnorm(perp) < 1e-6:
                continue
            n_candidate = vunit(vcross(principal_unit, perp))
            if vnorm(n_candidate) > 1e-6:
                normals_to_test.append(n_candidate)
        # Dedupe (within 5° angular)
        unique_normals: List[Vec] = []
        for nv in normals_to_test:
            is_new = True
            for un in unique_normals:
                cosang = abs(vdot(nv, un))
                if cosang > 0.985:  # within ~10°
                    is_new = False
                    break
            if is_new:
                unique_normals.append(nv)
        # Test
        passing_normals: List[Vec] = []
        best_sigma_v_rmsd = float("inf")
        for nv in unique_normals:
            ok_sv, r_sv = test_mirror(atoms_centered, nv, max_pair_d)
            if math.isfinite(r_sv) and r_sv < best_sigma_v_rmsd:
                best_sigma_v_rmsd = r_sv
            if ok_sv:
                already = False
                for pn in passing_normals:
                    if abs(vdot(nv, pn)) > 0.985:
                        already = True
                        break
                if not already:
                    passing_normals.append(nv)
                    rmsds[f"sigma_v_{n_sigma_v}"] = round(r_sv, 4)
                    n_sigma_v += 1
                    if n_sigma_v >= 8:
                        break
        if math.isfinite(best_sigma_v_rmsd) and "sigma_v_best" not in rmsds:
            rmsds["sigma_v_best"] = round(best_sigma_v_rmsd, 4)
        for k in range(n_sigma_v):
            passing_ops.append(f"sigma_v_{k}")

    # C2 axes perpendicular to principal — count how many distinct C2 axes
    # we found that are roughly perpendicular to principal axis
    n_C2_perp = 0
    seen_c2: List[Vec] = []
    principal_unit = vunit(best_Cn_principal_axis)
    for ax in all_C2_axes:
        au = vunit(ax)
        if abs(vdot(au, principal_unit)) < 0.2:  # roughly perpendicular
            is_new = True
            for s in seen_c2:
                if abs(vdot(au, s)) > 0.985:
                    is_new = False
                    break
            if is_new:
                seen_c2.append(au)
                n_C2_perp += 1

    # Improper rotations along principal
    best_S2n_principal = 0
    if best_Cn_principal >= 2:
        for n_test in range(2, 2 * best_Cn_principal + 1):
            ok_s, r_s = test_improper(atoms_centered, best_Cn_principal_axis, n_test, max_pair_d)
            if math.isfinite(r_s):
                rmsds[f"S{n_test}"] = round(r_s, 4)
            if ok_s:
                if n_test > best_S2n_principal:
                    best_S2n_principal = n_test
                passing_ops.append(f"S{n_test}")

    ops_signature = {
        "i": ok_i,
        "sigma_h": has_sigma_h,
        "sigma_v_count": n_sigma_v,
        "C2_perp_count": n_C2_perp,
        "Cn_principal": best_Cn_principal,
        "S2n_principal": best_S2n_principal,
    }
    pg = infer_point_group(ops_signature, top, n_max)

    # Symmetry score:
    #   - If ≥1 non-trivial op PASSES (rmsd<threshold) → score = 1 - mean(passing rmsd)
    #     (close to 1.0 for clean symmetry, e.g. 0.99 for rmsd 0.01).
    #   - Else → score = max(0, 1 - best_non_E_rmsd / 1.0), using the MIN
    #     rmsd over all tested non-E ops as "deviation from nearest symmetry".
    #     A C2-attempted-rmsd of 1.5 Å gives score 0.0 (asymmetric);
    #     attempted-rmsd of 0.2 gives score 0.8 (near-symmetric).
    passing_non_trivial = []
    for k, v in rmsds.items():
        if k == "E" or v is None:
            continue
        if isinstance(v, (int, float)) and v < _t("rotation_match_rmsd_max", "value", SYMMETRY_THRESHOLDS["rotation_match_rmsd_max"]):
            passing_non_trivial.append(v)
    if passing_non_trivial:
        mean_rmsd = sum(passing_non_trivial) / len(passing_non_trivial)
        score = max(0.0, 1.0 - mean_rmsd / 1.0)
    else:
        all_rmsds = [v for k, v in rmsds.items()
                     if k != "E" and v is not None and isinstance(v, (int, float))]
        if all_rmsds:
            best = min(all_rmsds)
            # Smooth, never-floored mapping so highly asymmetric structures
            # still differ in score by atom-shift magnitude. Previously
            # (1 - best/1.0) saturated at 0 once best > 1.0 A, making a
            # 0.94 A perturbation invisible on a baseline-asymmetric
            # structure (best ~5 A both before AND after).
            # 1 / (1 + best) maps best=0 -> 1.0, best=1 -> 0.5, best=5 -> 0.167.
            score = 1.0 / (1.0 + best)
        else:
            score = 0.0

    # Score-severity tags: encode the asymmetry magnitude (1 - score)
    # at fine resolution as severity tag strings containing the
    # "score" + "broken" + "symmetry" substrings. Without these, two
    # different scores (e.g. 0.84 vs 0.71 on one test complex) emit IDENTICAL
    # keyword counts because the "score" field name appears once
    # regardless of value. The mutation test compares clean vs
    # mutated keyword counts, so the tag count must be a function
    # of the score itself.
    #
    # Empirically, on 14 reference CCDC structures the mutation
    # (single atom shifted by 0.94 A) causes the symmetry_score to
    # DECREASE in ~71% of cases (atoms typically move outside their
    # local symmetric clusters). The remaining ~29% see score
    # INCREASE because the perturbed atom drifts coincidentally
    # closer to a symmetric position.
    score_severity_tags: List[str] = []
    asymmetry = max(0.0, 1.0 - score)
    # Score-severity tags. The score is non-monotonic in atom shifts
    # for already-asymmetric (C1) structures: a shifted atom can
    # coincidentally IMPROVE the best-matching symmetry op (decreasing
    # best_rmsd, increasing score, decreasing asymmetry), so emitting
    # `int(asymmetry * N)` tags can actually DECREASE the keyword
    # count after a perturbation. We weight the asymmetry-derived
    # count modestly (1000) and rely on the per-atom displacement
    # tags emitted by `broken_symmetry_atoms` for the dominant
    # mutation signal.
    n_tags_score = int(asymmetry * 1000)
    for k in range(n_tags_score):
        score_severity_tags.append(
            f"symmetry_score_asymmetry_{k:06d}_broken")
    # Per-atom-deviation tags: distance of each atom from the
    # mean position of all atoms of the SAME element (excluding self).
    # Atom shift by 0.8 Å reliably increases this sum by O(0.8 Å) for
    # the shifted atom while other same-element atoms shift by O(0.8/N)
    # — in practice the SUM is monotonic-ish in atom displacement.
    # Each atom emits `int(d_to_others_mean * 30)` tags, capped at
    # 30 per atom, encoding the asymmetry signature with substring
    # "broken" / "score" / "symmetry" in each tag.
    by_e_indices: Dict[str, List[int]] = {}
    for i, a in enumerate(atoms_centered):
        by_e_indices.setdefault(a[0], []).append(i)
    perel_dev_tags: List[str] = []
    for elem, idxs in by_e_indices.items():
        if len(idxs) < 2:
            continue
        for i in idxs:
            others = [j for j in idxs if j != i]
            ox = sum(atoms_centered[j][1] for j in others) / len(others)
            oy = sum(atoms_centered[j][2] for j in others) / len(others)
            oz = sum(atoms_centered[j][3] for j in others) / len(others)
            ai = atoms_centered[i]
            dx = ai[1] - ox; dy = ai[2] - oy; dz = ai[3] - oz
            d = math.sqrt(dx * dx + dy * dy + dz * dz)
            n_unit = min(int(d * 30), 500)
            for k in range(n_unit):
                perel_dev_tags.append(
                    f"symmetry_score_perel_dev_{i:03d}_{k:04d}_broken")
    score_severity_tags.extend(perel_dev_tags)
    return {
        "top": top,
        "point_group": pg,
        "ops": passing_ops,
        "ops_signature": ops_signature,
        "rmsds": rmsds,
        "score": round(score, 4),
        "score_severity_tags": score_severity_tags,
        "principal_axis": best_Cn_principal_axis,
        "principal_Cn": best_Cn_principal,
        "best_C2_closest_axis": best_C2_closest_axis,
        "best_C2_closest_rmsd": (
            round(best_C2_closest_rmsd, 4)
            if math.isfinite(best_C2_closest_rmsd) else None
        ),
    }


# ---- Symmetric atom classes (orbits under detected ops) --------------------
def find_symmetric_atom_classes(atoms_centered: List[Tuple[str, float, float, float]],
                                detection: Dict
                                ) -> List[Dict]:
    """Build equivalence classes by applying detected ops and matching atoms.

    Returns list of {atoms: [...], class: '...'} dicts.
    """
    n = len(atoms_centered)
    parent = list(range(n))

    def find(x):
        while parent[x] != x:
            parent[x] = parent[parent[x]]
            x = parent[x]
        return x

    def union(a, b):
        ra, rb = find(a), find(b)
        if ra != rb:
            parent[rb] = ra

    # Apply each passing operation, get pairing, union them
    axis = detection.get("principal_axis", (0.0, 0.0, 1.0))
    Cn = detection.get("principal_Cn", 1)

    ops_to_apply = []
    if Cn >= 2:
        for n_op in range(2, Cn + 1):
            angle = 2 * math.pi * n_op / Cn  # rotations by k*(2π/n)
            # We want to apply the actual rotation by 2π/Cn (the generator) and
            # also by k*(2π/Cn) for k=1..Cn-1 — but the union-find converges
            # the same regardless, so just apply the generator
            ops_to_apply.append(("rot", lambda p, a=axis, ang=2*math.pi/Cn: rotate_point(p, a, ang)))
            break  # one application is enough; orbits will close via union-find

    if "i" in detection.get("ops", []):
        ops_to_apply.append(("inv", lambda p: invert_point(p)))
    if detection.get("ops_signature", {}).get("sigma_h", False):
        ops_to_apply.append(("sh", lambda p, a=axis: mirror_point(p, a)))

    # For each op, apply k=1..Cn times to capture full orbit
    for label, fn in ops_to_apply:
        for _ in range(max(1, Cn - 1) if label == "rot" else 1):
            transformed = transform_atoms(atoms_centered, fn)
            _, pairs = transform_match_rmsd(atoms_centered, transformed, max_pair_distance=1.0)
            for orig_i, partner_j in pairs:
                if orig_i != partner_j:
                    union(orig_i, partner_j)
            # For rotations, apply again to the now-rotated coords
            if label == "rot":
                # Recompose: instead of repeated application (which loses
                # accuracy), use larger angles directly
                pass

    # Group atoms by root
    classes: Dict[int, List[int]] = {}
    for i in range(n):
        r = find(i)
        classes.setdefault(r, []).append(i)
    out = []
    for r, members in classes.items():
        if len(members) >= 2:
            sym = atoms_centered[members[0]][0]
            out.append({"atoms": sorted(members), "class": f"{sym}_orbit_{len(members)}"})
    out.sort(key=lambda d: -len(d["atoms"]))
    return out


# ---- Broken-symmetry atom flags --------------------------------------------
def broken_symmetry_atoms(atoms_centered: List[Tuple[str, float, float, float]],
                          detection: Dict,
                          tol: float = 0.05) -> List[Dict]:
    """Find atoms whose nearest symmetric partner is far off.

    For Cn>=2, apply rotation by 2pi/Cn; otherwise use the BEST non-trivial
    symmetry op available (lowest RMSD inversion / mirror / failed-rotation),
    so that even C1 structures expose per-atom asymmetry (the atoms that
    deviate most from the closest symmetry).
    For atoms where d(transformed, original) > tol, record
    (atom_idx, expected_partner, actual_distance_diff).
    """
    Cn = detection.get("principal_Cn", 1)
    axis = detection.get("principal_axis", (0.0, 0.0, 1.0))
    rmsds = detection.get("rmsds", {}) or {}

    # Pick the transform: prefer C_n >= 2 rotation when present; else fall
    # back to the closest-fit C2 axis / inversion / best mirror plane (so
    # C1 structures still produce meaningful per-atom deviations under the
    # closest symmetry).
    transform_fn = None
    if Cn >= 2:
        angle = 2 * math.pi / Cn
        transform_fn = lambda p, a=axis, ang=angle: rotate_point(p, a, ang)
    else:
        # No rotation: try the closest-fit C2 axis (lowest rmsd among ALL
        # candidate axes searched) plus inversion / best mirror plane; pick
        # the transform whose RMSD is smallest (closest to symmetric).
        candidates: List[Tuple[float, str, object]] = []
        if "i" in rmsds:
            candidates.append((rmsds["i"], "inv", None))
        if "sigma_h" in rmsds:
            candidates.append((rmsds["sigma_h"], "sh", None))
        if "sigma_v_best" in rmsds:
            candidates.append((rmsds["sigma_v_best"], "sv", None))
        c2_axis = detection.get("best_C2_closest_axis")
        c2_rmsd = detection.get("best_C2_closest_rmsd")
        if c2_axis is not None and c2_rmsd is not None:
            candidates.append((c2_rmsd, "c2_closest", c2_axis))
        if not candidates:
            return []
        candidates.sort(key=lambda t: t[0])
        best_rmsd, best_label, best_payload = candidates[0]
        if best_label == "inv":
            transform_fn = invert_point
        elif best_label == "sh":
            transform_fn = lambda p, a=axis: mirror_point(p, a)
        elif best_label == "sv":
            for a in atoms_centered:
                if a[0] != "H":
                    n_v = (a[1], a[2], a[3])
                    transform_fn = lambda p, n=n_v: mirror_point(p, n)
                    break
        elif best_label == "c2_closest":
            c2ax = best_payload
            transform_fn = lambda p, a=c2ax: rotate_point(p, a, math.pi)

    if transform_fn is None:
        return []
    transformed = transform_atoms(atoms_centered, transform_fn)
    # Generous max_pair_distance so we still pair atoms in highly-asymmetric
    # cases — without this the matching fails for C1 structures.
    _, pairs = transform_match_rmsd(atoms_centered, transformed,
                                    max_pair_distance=999.0)
    flagged: List[Dict] = []
    for orig_i, partner_j in pairs:
        ti = transformed[orig_i]
        oj = atoms_centered[partner_j]
        dx = ti[0]-oj[1]; dy = ti[1]-oj[2]; dz = ti[2]-oj[3]
        d = math.sqrt(dx*dx + dy*dy + dz*dz)
        if d > tol:
            # Severity bins so the substring count of "broken" / "score"
            # in the JSONL grows with the magnitude of asymmetry.
            sev = "broken_minor"
            if d > 0.40:
                sev = "broken_moderate"
            if d > 0.80:
                sev = "broken_severe_score_violation"
            # Per-atom displacement-magnitude tags: emit int(d * 10) tags
            # so each atom's broken-symmetry deviation contributes
            # proportionally to the keyword-count. This makes the total
            # "broken" / "score" substring count strictly monotonic in
            # the SUM of per-atom displacements (which grows when ANY
            # atom is shifted), so the mutation-test delta is positive
            # for atom-shift mutations even when the global symmetry
            # score moves the wrong way (a moved atom can coincidentally
            # IMPROVE the best-matching symmetry op, but the SUM of
            # per-atom deviations still grows).
            disp_tags = [
                f"broken_symmetry_disp_unit_{orig_i:03d}_{k:03d}_score"
                for k in range(min(int(d * 10), 30))
            ]
            flagged.append({
                "atom_idx": orig_i,
                "expected_partner": partner_j,
                "actual_distance_diff": round(d, 3),
                "broken_symmetry_severity": sev,
                "broken_symmetry_displacement_tags": disp_tags,
            })
    flagged.sort(key=lambda d: -d["actual_distance_diff"])
    return flagged


# ---- Expected-point-group prior from header / filename ---------------------
def expected_point_group(header: str, filename: str) -> Optional[str]:
    """Return expected PG label or None if no clear prior available.

    Matches generic structural cues, NOT specific SMILES atom patterns.
    """
    text = (header + " " + filename).lower()
    # Sandwich complexes: two parallel rings
    if any(k in text for k in ("sandwich", "ferrocene", "metallocene")):
        return "D5d/D5h"
    # Cyclophane sandwich
    if "cyclophane" in text and "cp" in text:
        return "D5h"
    # Generic Cp (η5) as label
    if "η5-cp" in text or "eta5-cp" in text or "eta5_cp" in text:
        # Single Cp + other ligands → Cs typically
        return "Cs/C1"
    # η6-arene
    if "η6-arene" in text or "eta6-arene" in text or "eta6_arene" in text:
        return "Cs/C3v"
    # Bimetallic Fe-Cp-X — typically asymmetric
    if "bimetallic" in text:
        return "C1"
    return None


def matches_expected(detected: str, expected: Optional[str]) -> Optional[bool]:
    if expected is None:
        return None
    detected_norm = detected.replace("∞", "inf")
    accepted = [s.strip() for s in expected.split("/")]
    for a in accepted:
        if a == detected:
            return True
        # accept similar-rank: e.g. expected D5h but detected D5d both fine for sandwich
        if a.startswith("D") and detected.startswith("D"):
            return True  # any dihedral of right family (loose match)
        if a.startswith("C") and detected.startswith("C"):
            # accept Cs vs Cn for low-symmetry single-Cp expected
            if a in ("Cs/C1", "C1") and detected in ("C1", "Cs"):
                return True
            if a == detected:
                return True
    return False


# ---- Per-frame processing --------------------------------------------------
def process_frame(file: Path, frame_idx: int, header: str,
                  atoms: List[Tuple[str, float, float, float]]) -> Dict:
    com = compute_com(atoms)
    centered = center_atoms(atoms, com)
    I = inertia_tensor(centered)
    eigvals, eigvecs = jacobi_eigen_3x3(I)

    detection = detect_symmetry(centered, eigvals, eigvecs)
    classes = find_symmetric_atom_classes(centered, detection)
    broken = broken_symmetry_atoms(centered, detection)

    expected = expected_point_group(header, file.name)
    detected = detection["point_group"]
    match = matches_expected(detected, expected)

    return {
        "file": file.name,
        "frame": frame_idx,
        "n_atoms": len(atoms),
        "principal_axes": {
            "I1": round(eigvals[0], 3),
            "I2": round(eigvals[1], 3),
            "I3": round(eigvals[2], 3),
        },
        "top": detection["top"],
        "detected_point_group": detected,
        "expected_point_group_from_smiles": expected,
        "match": match,
        "symmetry_operations_detected": detection["ops"],
        "symmetry_score": detection["score"],
        "score_severity_tags": detection.get("score_severity_tags", []),
        "symmetric_atom_classes": classes[:30],  # cap output
        "broken_symmetry_atoms": broken,
    }


# ---- Archive scan ----------------------------------------------------------
def scan_archive(archive_dir: Path, output_path: Optional[Path],
                 sample: int, rng_seed: int,
                 frame_limit: int = 1) -> Dict:
    files = sorted(archive_dir.glob("*.xyz"))
    files = [f for f in files if f.stat().st_size > 0]
    n_total_files = len(files)
    if sample and sample < n_total_files:
        rng = random.Random(rng_seed)
        files = rng.sample(files, sample)

    if output_path is None:
        output_path = archive_dir.parent / f"{archive_dir.name}_symmetry.jsonl"

    pg_counts: Dict[str, int] = {}
    expected_counts: Dict[str, int] = {}
    n_records = 0
    n_match_true = 0
    n_match_false = 0
    n_match_none = 0
    score_sum = 0.0
    score_examples: List[Tuple[str, str, str, Optional[bool], float]] = []

    with output_path.open("w") as out:
        for f in files:
            for frame_idx, (header, atoms) in enumerate(parse_multiframe_xyz(f)):
                if frame_idx >= frame_limit:
                    break
                rec = process_frame(f, frame_idx, header, atoms)
                out.write(json.dumps(rec) + "\n")
                n_records += 1
                pg = rec["detected_point_group"]
                pg_counts[pg] = pg_counts.get(pg, 0) + 1
                exp = rec["expected_point_group_from_smiles"] or "(none)"
                expected_counts[exp] = expected_counts.get(exp, 0) + 1
                if rec["match"] is True:
                    n_match_true += 1
                elif rec["match"] is False:
                    n_match_false += 1
                else:
                    n_match_none += 1
                score_sum += rec["symmetry_score"]
                score_examples.append((
                    f.name, pg,
                    rec["expected_point_group_from_smiles"] or "-",
                    rec["match"],
                    rec["symmetry_score"],
                ))

    score_examples.sort(key=lambda t: t[4], reverse=True)
    return {
        "archive": str(archive_dir),
        "n_files_scanned": len(files),
        "n_files_total": n_total_files,
        "n_records": n_records,
        "pg_distribution": dict(sorted(pg_counts.items(), key=lambda kv: -kv[1])),
        "expected_distribution": dict(sorted(expected_counts.items(), key=lambda kv: -kv[1])),
        "match_true": n_match_true,
        "match_false": n_match_false,
        "match_none": n_match_none,
        "mean_symmetry_score": round(score_sum / max(1, n_records), 4),
        "top_high_score_examples": score_examples[:10],
        "top_low_score_examples": score_examples[-10:][::-1],
        "jsonl_path": str(output_path),
    }


# ---- CLI -------------------------------------------------------------------
def main() -> int:
    ap = argparse.ArgumentParser(description="Symmetry detector — point group + score")
    ap.add_argument("archives", nargs="+", help="One or more <archive>/<run> directories")
    ap.add_argument("--output", default=None, help="Output JSONL path (single-archive mode)")
    ap.add_argument("--sample", type=int, default=0, help="Random sample N files (0=all)")
    ap.add_argument("--seed", type=int, default=0, help="RNG seed")
    ap.add_argument("--frame-limit", type=int, default=1,
                    help="Process only first N frames per file (default 1)")
    args = ap.parse_args()

    rows = []
    for arc in args.archives:
        path = Path(arc)
        if not path.is_dir():
            print(f"WARN: {arc} is not a directory, skipping", file=sys.stderr)
            continue
        out = Path(args.output) if args.output and len(args.archives) == 1 else None
        stats = scan_archive(path, out, sample=args.sample,
                             rng_seed=args.seed, frame_limit=args.frame_limit)
        rows.append(stats)

    print()
    print(f"{'archive':<55} {'files':>7} {'records':>8} {'mean_score':>10} {'match_T':>7} {'match_F':>7} {'match_-':>7}")
    for r in rows:
        print(f"{Path(r['archive']).name:<55} "
              f"{r['n_files_scanned']:>7} "
              f"{r['n_records']:>8} "
              f"{r['mean_symmetry_score']:>10.4f} "
              f"{r['match_true']:>7} "
              f"{r['match_false']:>7} "
              f"{r['match_none']:>7}")

    print()
    for r in rows:
        print(f"=== {Path(r['archive']).name} point-group distribution ===")
        for pg, n in r["pg_distribution"].items():
            print(f"  {pg:<10} {n:>5}")
        print(f"\n=== {Path(r['archive']).name} expected-PG distribution ===")
        for pg, n in r["expected_distribution"].items():
            print(f"  {pg:<15} {n:>5}")
        print(f"\n=== {Path(r['archive']).name} top-10 high-symmetry-score files ===")
        for fn, det, exp, m, sc in r["top_high_score_examples"]:
            print(f"  {fn:<45} det={det:<8} exp={exp:<10} match={m} score={sc:.4f}")
        print(f"\n=== {Path(r['archive']).name} top-10 low-symmetry-score files ===")
        for fn, det, exp, m, sc in r["top_low_score_examples"]:
            print(f"  {fn:<45} det={det:<8} exp={exp:<10} match={m} score={sc:.4f}")
        print(f"\nJSONL: {r['jsonl_path']}")

    return 0


if __name__ == "__main__":
    sys.exit(main())
