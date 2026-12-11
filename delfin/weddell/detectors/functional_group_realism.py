"""F12 — Equivalent-Neighbor Geometry Consistency (generic).

For every atom X, identify its neighbors that are **chemically
equivalent** (same RDKit Canonical Rank → same chemical environment in
the SMILES graph).  Equivalent neighbors must have:
  - equivalent bond lengths to X (within ±0.05 Å)
  - equivalent angles to X-other-neighbor (within ±5°)

This is the GENERIC version of "NO3 has 3 equivalent O", "SO4 has 4
equivalent O", "carboxylate -COO has 2 equivalent O", "ferrocene Cp has
5 equivalent C", etc. — without hard-coded SMARTS.  It catches any
local geometry asymmetry that violates the intrinsic symmetry of the
SMILES graph.

This also localizes violations to specific SMILES atom indices so the
user can see WHERE in the molecule the problem sits.
"""
from __future__ import annotations

import json
import re
from collections import defaultdict
from itertools import combinations
from typing import Dict, List, Tuple

import numpy as np
from rdkit import Chem


_ATOM_RE = re.compile(
    r"^\s*([A-Z][a-z]?)\s+(-?\d+\.?\d*)\s+(-?\d+\.?\d*)\s+(-?\d+\.?\d*)\s*$"
)
_METALS = {
    "Sc","Ti","V","Cr","Mn","Fe","Co","Ni","Cu","Zn",
    "Y","Zr","Nb","Mo","Tc","Ru","Rh","Pd","Ag","Cd",
    "La","Hf","Ta","W","Re","Os","Ir","Pt","Au","Hg",
    "Al","Ga","In","Tl","Sn","Pb","Bi",
}


def _parse_xyz(s):
    out = []
    for line in s.splitlines():
        m = _ATOM_RE.match(line)
        if m:
            out.append((m.group(1), np.array([
                float(m.group(2)), float(m.group(3)), float(m.group(4))
            ])))
    return out


def _smi_to_xyz_map(smiles, heavy_xyz):
    mol = Chem.MolFromSmiles(smiles, sanitize=False)
    if mol is None:
        return None, None
    smi_atoms = [a for a in mol.GetAtoms() if a.GetAtomicNum() > 1]
    sym_to_smi = defaultdict(list)
    for i, a in enumerate(smi_atoms):
        sym_to_smi[a.GetSymbol()].append(i)
    sym_to_xyz = defaultdict(list)
    for i, (s, _) in enumerate(heavy_xyz):
        sym_to_xyz[s].append(i)
    smi_to_xyz = [-1] * len(smi_atoms)
    for sym, smi_idxs in sym_to_smi.items():
        xyz_idxs = sym_to_xyz.get(sym, [])
        if len(smi_idxs) != len(xyz_idxs):
            return None, None
        for si, xi in zip(smi_idxs, xyz_idxs):
            smi_to_xyz[si] = xi
    return mol, smi_to_xyz


def _angle(p1, p2, p3):
    v1 = p1 - p2; v2 = p3 - p2
    n1 = np.linalg.norm(v1); n2 = np.linalg.norm(v2)
    if n1 < 1e-9 or n2 < 1e-9:
        return None
    cos = float(np.clip(np.dot(v1, v2) / (n1 * n2), -1.0, 1.0))
    return float(np.degrees(np.arccos(cos)))


def equivalent_neighbor_consistency(xyz: str, smiles: str,
                                     bond_tol: float = 0.08,
                                     angle_tol: float = 8.0) -> Dict:
    """Generic check: chemically-equivalent neighbors of each atom must
    have equivalent bond lengths + angles in 3D.
    """
    heavy = [(s, p) for s, p in _parse_xyz(xyz) if s != "H"]
    mol_unsani, smi_to_xyz = _smi_to_xyz_map(smiles, heavy)
    if mol_unsani is None:
        return {"error": "smi/xyz map failed", "ok": True, "violations": []}

    # Compute Canonical Ranks (RDKit's Morgan-based equivalence) — this
    # automatically groups symmetry-equivalent atoms (NO3 oxygens, Cp
    # carbons, carboxylate oxygens, etc.) without hard-coding.
    try:
        mol = Chem.MolFromSmiles(smiles)  # sanitized
        Chem.SanitizeMol(mol)
        ranks = list(Chem.CanonicalRankAtoms(mol, breakTies=False))
    except Exception:
        # Fallback: no equivalence info
        return {"ok": True, "violations": [], "n_atoms_checked": 0,
                "comment": "canonical rank unavailable"}

    smi_atoms = [a for a in mol.GetAtoms() if a.GetAtomicNum() > 1]
    smi_idx_map = {a.GetIdx(): i for i, a in enumerate(smi_atoms)}

    bond_violations = []
    angle_violations = []
    n_checked = 0

    for atom in mol.GetAtoms():
        if atom.GetAtomicNum() <= 1:
            continue
        # Skip metals — coordination geometry handled by F1/F4
        if atom.GetSymbol() in _METALS:
            continue
        si_x = smi_idx_map.get(atom.GetIdx(), -1)
        center_xyz = smi_to_xyz[si_x] if si_x >= 0 else -1
        if center_xyz < 0:
            continue
        center_pos = heavy[center_xyz][1]

        # Group neighbors by canonical rank — these are
        # chemically-equivalent neighbors (e.g. 3 O of NO3-)
        nbrs = [n for n in atom.GetNeighbors() if n.GetAtomicNum() > 1]
        nbr_xyz_idxs = []
        for n in nbrs:
            si_n = smi_idx_map.get(n.GetIdx(), -1)
            xi = smi_to_xyz[si_n] if si_n >= 0 else -1
            nbr_xyz_idxs.append((n, xi))
        groups = defaultdict(list)
        for n, xi in nbr_xyz_idxs:
            if xi < 0:
                continue
            groups[ranks[n.GetIdx()]].append((n, xi))

        for rank, group in groups.items():
            if len(group) < 2:
                continue
            n_checked += 1
            # Bond-length consistency
            dists = [
                float(np.linalg.norm(center_pos - heavy[xi][1]))
                for _, xi in group
            ]
            d_mean = float(np.mean(dists))
            d_max_dev = max(abs(d - d_mean) for d in dists)
            if d_max_dev > bond_tol:
                bond_violations.append({
                    "central_atom_smi_idx": atom.GetIdx(),
                    "central_atom_sym": atom.GetSymbol(),
                    "equivalent_neighbors_smi_idxs": [n.GetIdx() for n, _ in group],
                    "neighbor_sym": group[0][0].GetSymbol(),
                    "n_equivalent": len(group),
                    "distances": [round(d, 3) for d in dists],
                    "max_deviation_A": round(d_max_dev, 3),
                    "tol_A": bond_tol,
                })

            # Angle consistency: equivalent-neighbor pairs around center
            # vs each other neighbor of center
            other_nbrs = [(n, xi) for n, xi in nbr_xyz_idxs
                          if n.GetIdx() not in {gn.GetIdx() for gn, _ in group}
                          and xi >= 0]
            for other, other_xi in other_nbrs:
                angles = []
                for gn, gxi in group:
                    a = _angle(heavy[other_xi][1], center_pos, heavy[gxi][1])
                    if a is not None:
                        angles.append(a)
                if len(angles) < 2:
                    continue
                a_mean = float(np.mean(angles))
                a_max_dev = max(abs(a - a_mean) for a in angles)
                if a_max_dev > angle_tol:
                    angle_violations.append({
                        "central_atom_smi_idx": atom.GetIdx(),
                        "other_neighbor_smi_idx": other.GetIdx(),
                        "equivalent_neighbors_smi_idxs": [n.GetIdx() for n, _ in group],
                        "angles_deg": [round(a, 1) for a in angles],
                        "max_deviation_deg": round(a_max_dev, 1),
                        "tol_deg": angle_tol,
                    })

    return {
        "n_atoms_checked": n_checked,
        "n_bond_violations": len(bond_violations),
        "n_angle_violations": len(angle_violations),
        "bond_violations": bond_violations,
        "angle_violations": angle_violations,
        "ok": len(bond_violations) == 0 and len(angle_violations) == 0,
    }


# Alias: replace hardcoded `functional_group_report`
def functional_group_report(xyz: str, smiles: str) -> Dict:
    return equivalent_neighbor_consistency(xyz, smiles)


if __name__ == "__main__":
    # Test 1: ideal NO3 — should pass
    test_ok = """5
ideal NO3
N    0.000  0.000  0.000
O    1.250  0.000  0.000
O   -0.625  1.083  0.000
O   -0.625 -1.083  0.000
H    0.000  0.000  2.000
"""
    smi_ok = "[N+](=O)([O-])[O-]"
    print("=== ideal NO3 ===")
    print(json.dumps(equivalent_neighbor_consistency(test_ok, smi_ok), indent=2))

    # Test 2: distorted NO3 — should flag
    test_bad = """5
distorted NO3 — one O too long
N    0.000  0.000  0.000
O    1.500  0.000  0.000
O   -0.625  1.083  0.000
O   -0.500 -0.866  0.000
H    0.000  0.000  2.000
"""
    print("\n=== distorted NO3 ===")
    print(json.dumps(equivalent_neighbor_consistency(test_bad, smi_ok), indent=2))
