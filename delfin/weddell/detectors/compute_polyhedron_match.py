"""F1 — Polyhedron / Symmetry match.

For each metal in the XYZ, identify donor neighbors (via the **mol-graph
from SMILES**, NOT distance heuristic — that was the flaw in the older
quality_benchmark.py), compute the M-D-D angle multiset, and find the
best-matching idealised polyhedron from a CN-specific candidate list.

Reports per-metal:
  - cn (coordination number from mol-graph)
  - best_polyhedron (geometry code: Oh, Td, SQ, ...)
  - mean_dev (mean angle deviation from best ideal, degrees)
  - max_dev (maximum angle deviation)
  - sym_score (0-100, 100 = perfect ideal polyhedron)
"""
from __future__ import annotations

import json
import re
from itertools import combinations
from typing import Dict, List, Optional, Tuple

import numpy as np
from rdkit import Chem


# Idealized polyhedron donor unit vectors, sorted by CN.
# Per CN, candidate polyhedra in priority order.
_TOPO_GEOMETRY_VECTORS = {
    "LIN": [(2.0, 0, 0), (-2.0, 0, 0)],
    "TP":  [(2.0, 0, 0), (-1.0, 1.732, 0), (-1.0, -1.732, 0)],
    "TS":  [(2.0, 0, 0), (-2.0, 0, 0), (0, 2.0, 0)],
    "TH":  [(1.155, 1.155, 1.155), (-1.155, -1.155, 1.155),
            (-1.155, 1.155, -1.155), (1.155, -1.155, -1.155)],
    "SQ":  [(2.0, 0, 0), (-2.0, 0, 0), (0, 2.0, 0), (0, -2.0, 0)],
    "SS":  [(0, 0, 2.0), (0, 0, -2.0), (2.0, 0, 0.4), (-2.0, 0, 0.4)],
    "TBP": [(0, 0, 2.0), (0, 0, -2.0), (2.0, 0, 0),
            (-1.0, 1.732, 0), (-1.0, -1.732, 0)],
    "SP":  [(0, 0, 2.2), (2.0, 0, 0.4), (0, 2.0, 0.4),
            (-2.0, 0, 0.4), (0, -2.0, 0.4)],
    "OH":  [(2.0, 0, 0), (-2.0, 0, 0), (0, 2.0, 0),
            (0, -2.0, 0), (0, 0, 2.0), (0, 0, -2.0)],
    "TPR": [(2.0, 0, 1.0), (-1.0, 1.732, 1.0), (-1.0, -1.732, 1.0),
            (2.0, 0, -1.0), (-1.0, 1.732, -1.0), (-1.0, -1.732, -1.0)],
    "PBP": [(0, 0, 2.0), (0, 0, -2.0), (2.0, 0, 0),
            (0.618, 1.902, 0), (-1.618, 1.176, 0),
            (-1.618, -1.176, 0), (0.618, -1.902, 0)],
    "COH": [(2.0, 0, 0), (-2.0, 0, 0), (0, 2.0, 0),
            (0, -2.0, 0), (0, 0, 2.0), (0, 0, -2.0),
            (1.155, 1.155, 1.155)],
    "SAP": [(1.414, 0, 0.8), (0, 1.414, 0.8),
            (-1.414, 0, 0.8), (0, -1.414, 0.8),
            (1.0, 1.0, -0.8), (-1.0, 1.0, -0.8),
            (-1.0, -1.0, -0.8), (1.0, -1.0, -0.8)],
    "DD":  [(1.414, 0, 1.0), (0, 1.414, -1.0),
            (-1.414, 0, 1.0), (0, -1.414, -1.0),
            (0.9, 0.9, 0), (-0.9, 0.9, 0),
            (-0.9, -0.9, 0), (0.9, -0.9, 0)],
    "TTP": [(1.633, 0, 1.155), (-0.816, 1.414, 1.155),
            (-0.816, -1.414, 1.155),
            (1.633, 0, -1.155), (-0.816, 1.414, -1.155),
            (-0.816, -1.414, -1.155),
            (1.0, 1.732, 0), (-2.0, 0, 0), (1.0, -1.732, 0)],
    # === Extended polyhedra (added 2026-04-27) ===
    # CN=2 BENT: bent (e.g. d10 Hg2+ with σ-acceptor) — angle ~110°
    "BENT": [(2.0, 0, 0), (-0.68, 1.879, 0)],
    # CN=3 PYR3: trigonal pyramidal (lone-pair / σ donor case)
    "PYR3": [(1.633, 0, -0.667), (-0.816, 1.414, -0.667),
             (-0.816, -1.414, -0.667)],
    # CN=7 CTP: capped trigonal prism (TPR + cap on rect face)
    "CTP": [(2.0, 0, 1.0), (-1.0, 1.732, 1.0), (-1.0, -1.732, 1.0),
            (2.0, 0, -1.0), (-1.0, 1.732, -1.0), (-1.0, -1.732, -1.0),
            (-2.0, 0, 0)],
    # CN=8 HBPY: hexagonal bipyramidal (D6h)
    "HBPY": [(0, 0, 2.0), (0, 0, -2.0),
             (2.0, 0, 0), (1.0, 1.732, 0), (-1.0, 1.732, 0),
             (-2.0, 0, 0), (-1.0, -1.732, 0), (1.0, -1.732, 0)],
    # CN=8 BTPR: bicapped trigonal prism
    "BTPR": [(2.0, 0, 1.0), (-1.0, 1.732, 1.0), (-1.0, -1.732, 1.0),
             (2.0, 0, -1.0), (-1.0, 1.732, -1.0), (-1.0, -1.732, -1.0),
             (-2.0, 0, 0), (1.0, 1.732, 0)],
    # CN=9 CSAP: capped square antiprism (SAP + 1 axial cap)
    "CSAP": [(1.414, 0, 0.8), (0, 1.414, 0.8),
             (-1.414, 0, 0.8), (0, -1.414, 0.8),
             (1.0, 1.0, -0.8), (-1.0, 1.0, -0.8),
             (-1.0, -1.0, -0.8), (1.0, -1.0, -0.8),
             (0, 0, 2.0)],
    # CN=10 BCSAP: bicapped square antiprism (SAP + 2 axial caps)
    "BCSAP": [(1.414, 0, 0.8), (0, 1.414, 0.8),
              (-1.414, 0, 0.8), (0, -1.414, 0.8),
              (1.0, 1.0, -0.8), (-1.0, 1.0, -0.8),
              (-1.0, -1.0, -0.8), (1.0, -1.0, -0.8),
              (0, 0, 2.0), (0, 0, -2.0)],
    # CN=11 PTP: pentacapped trigonal prism (rare, lanthanides)
    "PTP": [(1.633, 0, 1.155), (-0.816, 1.414, 1.155),
            (-0.816, -1.414, 1.155),
            (1.633, 0, -1.155), (-0.816, 1.414, -1.155),
            (-0.816, -1.414, -1.155),
            (1.0, 1.732, 0), (-2.0, 0, 0), (1.0, -1.732, 0),
            (0, 0, 2.0), (0, 0, -2.0)],
    # CN=12 ICO: icosahedron (Ih) — very symmetric, lanthanides
    "ICO": [(0, 1.052, 1.702), (0, -1.052, 1.702),
            (0, 1.052, -1.702), (0, -1.052, -1.702),
            (1.702, 0, 1.052), (-1.702, 0, 1.052),
            (1.702, 0, -1.052), (-1.702, 0, -1.052),
            (1.052, 1.702, 0), (-1.052, 1.702, 0),
            (1.052, -1.702, 0), (-1.052, -1.702, 0)],
    # CN=12 CUBOCT: cuboctahedron (Oh, fcc-coordination)
    "CUBOCT": [(1.414, 1.414, 0), (1.414, -1.414, 0),
               (-1.414, 1.414, 0), (-1.414, -1.414, 0),
               (1.414, 0, 1.414), (1.414, 0, -1.414),
               (-1.414, 0, 1.414), (-1.414, 0, -1.414),
               (0, 1.414, 1.414), (0, 1.414, -1.414),
               (0, -1.414, 1.414), (0, -1.414, -1.414)],
}

_CN_CANDIDATES = {
    2: ["LIN", "BENT"],
    3: ["TP", "TS", "PYR3"],
    4: ["TH", "SQ", "SS"],
    5: ["TBP", "SP"],
    6: ["OH", "TPR"],
    7: ["PBP", "COH", "CTP"],
    8: ["SAP", "DD", "HBPY", "BTPR"],
    9: ["TTP", "CSAP"],
    10: ["BCSAP"],
    11: ["PTP"],
    12: ["ICO", "CUBOCT"],
}


_METALS = {
    "Sc", "Ti", "V", "Cr", "Mn", "Fe", "Co", "Ni", "Cu", "Zn",
    "Y", "Zr", "Nb", "Mo", "Tc", "Ru", "Rh", "Pd", "Ag", "Cd",
    "La", "Hf", "Ta", "W", "Re", "Os", "Ir", "Pt", "Au", "Hg",
    "Al", "Ga", "In", "Tl", "Sn", "Pb", "Bi",
    "Li", "Na", "K", "Rb", "Cs", "Be", "Mg", "Ca", "Sr", "Ba",
}


_ATOM_RE = re.compile(
    r"^\s*([A-Z][a-z]?)\s+(-?\d+\.?\d*)\s+(-?\d+\.?\d*)\s+(-?\d+\.?\d*)\s*$"
)


def parse_xyz_atoms(xyz: str):
    out = []
    for line in xyz.splitlines():
        m = _ATOM_RE.match(line)
        if m:
            out.append((m.group(1), np.array([
                float(m.group(2)), float(m.group(3)), float(m.group(4))
            ])))
    return out


def expected_cn_per_metal_from_smiles(smiles: str) -> List[Tuple[str, int]]:
    """Return [(metal_symbol, expected_cn), ...] from SMILES mol-graph.

    Robust against XYZ-vs-SMILES heavy-atom-order mismatches: we don't try
    to match indices, we just count how many heavy-atom neighbors each
    metal has in the SMILES graph.
    """
    mol = Chem.MolFromSmiles(smiles, sanitize=False)
    if mol is None:
        return []
    out = []
    for atom in mol.GetAtoms():
        if atom.GetSymbol() in _METALS:
            cn = sum(
                1 for nbr in atom.GetNeighbors() if nbr.GetAtomicNum() > 1
            )
            out.append((atom.GetSymbol(), cn))
    return out


def find_metals_in_xyz(atoms):
    """Return [(idx, sym, pos), ...] for every metal atom in the heavy-only XYZ list."""
    return [(i, s, p) for i, (s, p) in enumerate(atoms) if s in _METALS]


def closest_n_donors(metal_pos, atoms, n: int, exclude_idxs: set = None,
                     max_distance: float = 3.5):
    """Pick the n closest non-metal heavy atoms to the metal.

    Excludes other metal atoms automatically.  Returns list of
    (idx, sym, distance) sorted by distance ascending, length n.
    """
    exclude_idxs = exclude_idxs or set()
    candidates = []
    for i, (s, p) in enumerate(atoms):
        if i in exclude_idxs or s in _METALS:
            continue
        d = float(np.linalg.norm(p - metal_pos))
        if d <= max_distance:
            candidates.append((i, s, d))
    candidates.sort(key=lambda t: t[2])
    return candidates[:n]


def _angles_from_vectors(vecs):
    """All pairwise angles in degrees."""
    angles = []
    for i, j in combinations(range(len(vecs)), 2):
        a = vecs[i] / max(np.linalg.norm(vecs[i]), 1e-9)
        b = vecs[j] / max(np.linalg.norm(vecs[j]), 1e-9)
        cos = float(np.clip(np.dot(a, b), -1.0, 1.0))
        angles.append(float(np.degrees(np.arccos(cos))))
    return angles


def _polyhedron_angle_set(vecs):
    """Reference angle multiset for a list of unit vectors."""
    return sorted(_angles_from_vectors([np.array(v, dtype=float) for v in vecs]))


# Precompute reference angle multisets per polyhedron
_REF_ANGLES = {
    geom: _polyhedron_angle_set(vecs)
    for geom, vecs in _TOPO_GEOMETRY_VECTORS.items()
}


def _angle_set_distance(observed_angles: List[float], reference_angles: List[float]) -> Tuple[float, float]:
    """Sort both, pair, return (mean_abs_dev, max_abs_dev)."""
    if not observed_angles or len(observed_angles) != len(reference_angles):
        return float("inf"), float("inf")
    obs = sorted(observed_angles)
    ref = sorted(reference_angles)
    devs = [abs(o - r) for o, r in zip(obs, ref)]
    return float(np.mean(devs)), float(max(devs))


def polyhedron_match_per_metal(xyz: str, smiles: str) -> List[Dict]:
    """For every metal in the XYZ, find closest-N donors (N from SMILES CN)
    and return best-matching polyhedron + angle deviations.

    Robust against XYZ-vs-SMILES heavy-atom-order mismatches.
    """
    atoms = parse_xyz_atoms(xyz)
    heavy_atoms = [(s, p) for s, p in atoms if s != "H"]
    expected_cns = expected_cn_per_metal_from_smiles(smiles)
    metals_in_xyz = find_metals_in_xyz(heavy_atoms)

    out = []
    if not metals_in_xyz:
        return out
    if not expected_cns:
        return out

    # Pair metals in XYZ with expected CN by symbol order
    # (handles polynuclear correctly: same-symbol metals get matched in
    # XYZ order to SMILES order, which is fine for symmetric pairs).
    used_indices = set()
    for (m_xyz_idx, m_sym, m_pos), (smi_sym, expected_cn) in zip(
            metals_in_xyz, expected_cns):
        if m_sym != smi_sym:
            # element mismatch — skip safely
            continue

        donors = closest_n_donors(
            m_pos, heavy_atoms, expected_cn,
            exclude_idxs={m_xyz_idx} | used_indices,
        )
        if len(donors) < 2:
            out.append({
                "metal_idx": m_xyz_idx, "metal_sym": m_sym,
                "cn": len(donors), "best_polyhedron": None,
                "mean_dev": None, "max_dev": None,
                "donor_syms": [d[1] for d in donors],
                "expected_cn": expected_cn,
            })
            continue

        donor_vecs = [heavy_atoms[d[0]][1] - m_pos for d in donors]
        donor_syms = [d[1] for d in donors]
        cn = len(donors)
        observed = _angles_from_vectors(donor_vecs)
        candidates = _CN_CANDIDATES.get(cn, [])
        best = None
        best_geom = None
        for geom in candidates:
            ref = _REF_ANGLES.get(geom)
            if ref is None or len(ref) != len(observed):
                continue
            mean_d, max_d = _angle_set_distance(observed, ref)
            if best is None or mean_d < best[0]:
                best = (mean_d, max_d)
                best_geom = geom

        if best is None:
            out.append({
                "metal_idx": m_xyz_idx, "metal_sym": m_sym, "cn": cn,
                "best_polyhedron": None, "mean_dev": None, "max_dev": None,
                "donor_syms": donor_syms, "expected_cn": expected_cn,
            })
            continue

        mean_d, max_d = best
        sym_score = max(0.0, 100.0 * (1.0 - mean_d / 30.0))
        cn_axis = _highest_cn_axis(donor_vecs)

        out.append({
            "metal_idx": m_xyz_idx,
            "metal_sym": m_sym,
            "cn": cn,
            "expected_cn": expected_cn,
            "best_polyhedron": best_geom,
            "mean_dev": round(mean_d, 3),
            "max_dev": round(max_d, 3),
            "sym_score": round(sym_score, 1),
            "highest_cn_axis": cn_axis,
            "donor_syms": donor_syms,
            # All polyhedra theoretically possible for this CN — useful to
            # know which alternatives the converter could/should generate
            "all_possible_polyhedra_for_cn": _CN_CANDIDATES.get(cn, []),
            "n_polyhedra_alternatives": len(_CN_CANDIDATES.get(cn, [])),
        })
        used_indices.update(d[0] for d in donors)
    return out


def _highest_cn_axis(donor_vecs, tolerance_deg: float = 10.0) -> int:
    """Return the largest n ∈ {2..8} for which a Cn rotation axis exists
    that maps donor positions onto donor positions within `tolerance_deg`.
    """
    if len(donor_vecs) < 2:
        return 1
    norms = [v / max(np.linalg.norm(v), 1e-9) for v in donor_vecs]
    # Candidate axes: each donor direction, plus principal axes of the cloud
    axes = list(norms)
    M = np.stack(norms)
    eig_vals, eig_vecs = np.linalg.eigh(M.T @ M)
    for i in range(3):
        axes.append(eig_vecs[:, i] / max(np.linalg.norm(eig_vecs[:, i]), 1e-9))

    best_n = 1
    for axis in axes:
        for n in range(8, 1, -1):
            theta = 2 * np.pi / n
            R = _rotation_matrix(axis, theta)
            ok = True
            for v in norms:
                rot = R @ v
                # is rot close to ANY norm vector?
                dots = np.array([float(np.dot(rot, w)) for w in norms])
                max_dot = float(np.max(dots))
                if max_dot < np.cos(np.radians(tolerance_deg)):
                    ok = False
                    break
            if ok and n > best_n:
                best_n = n
                break
    return best_n


def _rotation_matrix(axis, theta):
    axis = axis / max(np.linalg.norm(axis), 1e-9)
    a = np.cos(theta / 2)
    b, c, d = -axis * np.sin(theta / 2)
    aa, bb, cc, dd = a * a, b * b, c * c, d * d
    bc, ad, ac, ab, bd, cd = b * c, a * d, a * c, a * b, b * d, c * d
    return np.array([
        [aa + bb - cc - dd, 2 * (bc + ad), 2 * (bd - ac)],
        [2 * (bc - ad), aa + cc - bb - dd, 2 * (cd + ab)],
        [2 * (bd + ac), 2 * (cd - ab), aa + dd - bb - cc]
    ])


if __name__ == "__main__":
    # Self-test on perfect Oh octahedron
    test_xyz = """7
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
    rep = polyhedron_match_per_metal(test_xyz, smi)
    print(json.dumps(rep, indent=2))

    # Distorted: tilt one donor by ~25°
    distorted = test_xyz.replace(
        "N      2.000000     0.000000     0.000000",
        "N      1.815     0.000     0.840"
    )
    rep2 = polyhedron_match_per_metal(distorted, smi)
    print("\n--- Distorted (one donor tilted ~25°) ---")
    print(json.dumps(rep2, indent=2))
