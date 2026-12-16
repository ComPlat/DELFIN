"""F1+ — Continuous Shape Measure (CShM) augmentation.

CShM is the industry-standard scalar metric for coordination polyhedron
similarity (Llunell, Casanova, Cirera, Alvarez et al.).  It gives a
distance to ideal polyhedron in the range [0, 100] independent of
scale / rotation / atom labelling:

  S(Q) = min_R ( 1/N · Σ |q_i - R · p_i|² ) / (1/N · Σ |q_i - q_centroid|²) × 100

Scale:
  S < 0.1   — essentially ideal polyhedron
  S < 1.0   — slightly distorted
  1 < S < 3 — significantly distorted but assignable
  S > 3     — ambiguous / wrong polyhedron

Implementation: Procrustes alignment via Kabsch + permutation search.
For small N (≤8) we enumerate; for larger N we use Hungarian-like
greedy nearest-neighbor.
"""
from __future__ import annotations

import json
from itertools import permutations
from typing import Dict, List, Tuple

import numpy as np
from rdkit import Chem


# Same _TOPO_GEOMETRY_VECTORS as compute_polyhedron_match.py
import sys
from pathlib import Path
from delfin.weddell.detectors.compute_polyhedron_match import (
    _TOPO_GEOMETRY_VECTORS, _CN_CANDIDATES,
    parse_xyz_atoms, find_metals_in_xyz, closest_n_donors,
    expected_cn_per_metal_from_smiles,
)


def _kabsch_rotation(P: np.ndarray, Q: np.ndarray) -> np.ndarray:
    """Optimal rotation matrix mapping P (n,3) onto Q (n,3) (centered)."""
    H = P.T @ Q
    U, S, Vt = np.linalg.svd(H)
    d = np.sign(np.linalg.det(Vt.T @ U.T))
    return Vt.T @ np.diag([1, 1, d]) @ U.T


def _normalized(arr: np.ndarray) -> np.ndarray:
    """Zero-centered, unit-RMS."""
    arr = arr - arr.mean(axis=0)
    rms = np.sqrt((arr * arr).sum() / len(arr))
    if rms < 1e-9:
        return arr
    return arr / rms


def cshm_score(observed_unit_vecs: np.ndarray,
               ideal_unit_vecs: np.ndarray,
               max_perms: int = 40320) -> float:
    """Compute CShM score (0=ideal, 100=worst).

    Tries permutations of the ideal vectors that match the CN, each one
    Kabsch-aligned, picks the smallest resulting normalized squared
    distance, then maps to S = 100 × min_residual / observed_variance.

    For N ≤ 7 enumerates all N! permutations; for N=8 (40320) uses limit;
    for N > 8 uses greedy NN matching as approximation.
    """
    n = len(observed_unit_vecs)
    if n != len(ideal_unit_vecs):
        return float("inf")
    if n < 2:
        return 0.0

    P = _normalized(np.asarray(observed_unit_vecs, dtype=float))
    Q = _normalized(np.asarray(ideal_unit_vecs, dtype=float))

    obs_var = float((P * P).sum() / n)
    if obs_var < 1e-9:
        return 0.0

    best = float("inf")

    # Enumerate permutations of Q for small N
    if n <= 7 or (n == 8 and max_perms >= 40320):
        idxs = list(range(n))
        n_tried = 0
        for perm in permutations(idxs):
            n_tried += 1
            if n_tried > max_perms:
                break
            Q_perm = Q[list(perm)]
            R = _kabsch_rotation(P, Q_perm)
            P_aligned = P @ R.T
            diff = P_aligned - Q_perm
            residual = float((diff * diff).sum() / n)
            if residual < best:
                best = residual
    else:
        # Greedy: fix Q, for each P-vector pick closest free Q-vector,
        # iterate few rounds with Kabsch refinement
        used = [False] * n
        order = []
        for i in range(n):
            best_j = -1
            best_d = float("inf")
            for j in range(n):
                if used[j]:
                    continue
                d = float(np.linalg.norm(P[i] - Q[j]))
                if d < best_d:
                    best_d = d
                    best_j = j
            used[best_j] = True
            order.append(best_j)
        Q_perm = Q[order]
        R = _kabsch_rotation(P, Q_perm)
        P_aligned = P @ R.T
        diff = P_aligned - Q_perm
        best = float((diff * diff).sum() / n)

    return 100.0 * best / obs_var


def cshm_per_metal_report(xyz: str, smiles: str) -> List[Dict]:
    """For each metal, compute CShM against every candidate polyhedron
    for its CN and return the lowest (best-matching) shape."""
    atoms = parse_xyz_atoms(xyz)
    heavy = [(s, p) for s, p in atoms if s != "H"]
    expected = expected_cn_per_metal_from_smiles(smiles)
    metals_xyz = find_metals_in_xyz(heavy)
    out = []
    used = set()
    for (m_xyz, m_sym, m_pos), (smi_sym, exp_cn) in zip(metals_xyz, expected):
        if m_sym != smi_sym:
            continue
        donors = closest_n_donors(m_pos, heavy, exp_cn,
                                   exclude_idxs={m_xyz} | used)
        if len(donors) < 2:
            out.append({
                "metal_sym": m_sym, "cn": len(donors),
                "best_polyhedron": None, "cshm": None,
            })
            continue
        donor_vecs = np.array([heavy[d[0]][1] - m_pos for d in donors])
        candidates = _CN_CANDIDATES.get(len(donors), [])
        best_cshm = float("inf")
        best_geom = None
        for geom in candidates:
            ideal = _TOPO_GEOMETRY_VECTORS.get(geom)
            if ideal is None:
                continue
            ideal_arr = np.array(ideal, dtype=float)
            if len(ideal_arr) != len(donor_vecs):
                continue
            s = cshm_score(donor_vecs, ideal_arr)
            if s < best_cshm:
                best_cshm = s
                best_geom = geom
        out.append({
            "metal_sym": m_sym,
            "cn": len(donors),
            "best_polyhedron": best_geom,
            "cshm": (round(best_cshm, 3) if best_cshm != float("inf") else None),
            "donor_syms": [d[1] for d in donors],
        })
        used.update(d[0] for d in donors)
    return out


if __name__ == "__main__":
    test = """7
ideal Oh
Co     0.000000     0.000000     0.000000
N      2.000000     0.000000     0.000000
N     -2.000000     0.000000     0.000000
N      0.000000     2.000000     0.000000
N      0.000000    -2.000000     0.000000
N      0.000000     0.000000     2.000000
N      0.000000     0.000000    -2.000000
"""
    smi = "[NH3][Co]([NH3])([NH3])([NH3])([NH3])[NH3]"
    print(json.dumps(cshm_per_metal_report(test, smi), indent=2))
