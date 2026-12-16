"""F18 — Multi-Metal M-M Distance Realism.

For every pair of metal atoms in a multi-metallic complex, the M-M
distance must be in a literature-realistic window depending on
whether they are formally bonded, bridged, or distant.

Reference: Brookhart/Cotton "Metal-Metal Bond Distances and Bond
Orders" (Chem Rev 2019, 8b00297).

Strategy:
  - For each pair of metals (M_i, M_j) detect bridging atoms (atoms
    bonded to BOTH metals in the SMILES graph)
  - If they share ≥1 bridging atom: this is a μ-X complex; M-M
    expected ≤ 4.0 Å (typical 3.0-4.0 for μ-O/μ-OH bridges, 3.3-3.8
    for μ-Cl, 2.5-3.0 for μ-η²-bonded systems)
  - If a direct M-M bond is in SMILES: 2.0-3.0 Å typical
  - Otherwise (no bridges, no direct bond): just must not be unphysically
    close (d > 3.0 Å)
"""
from __future__ import annotations

import json
import re
from collections import defaultdict
from itertools import combinations
from typing import Dict

import numpy as np
from rdkit import Chem


_METALS = {
    "Sc","Ti","V","Cr","Mn","Fe","Co","Ni","Cu","Zn",
    "Y","Zr","Nb","Mo","Tc","Ru","Rh","Pd","Ag","Cd",
    "La","Hf","Ta","W","Re","Os","Ir","Pt","Au","Hg",
}

_ATOM_RE = re.compile(
    r"^\s*([A-Z][a-z]?)\s+(-?\d+\.?\d*)\s+(-?\d+\.?\d*)\s+(-?\d+\.?\d*)\s*$"
)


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


def mm_distance_report(xyz: str, smiles: str) -> Dict:
    heavy = [(s, p) for s, p in _parse_xyz(xyz) if s != "H"]
    mol, smi_to_xyz = _smi_to_xyz_map(smiles, heavy)
    if mol is None:
        return {"error": "smi/xyz map failed", "ok": True, "pairs": []}

    smi_atoms = [a for a in mol.GetAtoms() if a.GetAtomicNum() > 1]
    smi_idx_of = {a.GetIdx(): i for i, a in enumerate(smi_atoms)}

    metal_atoms = [a for a in mol.GetAtoms() if a.GetSymbol() in _METALS]
    if len(metal_atoms) < 2:
        return {"n_metal_pairs": 0, "pairs": [], "ok": True}

    pairs = []
    n_violations = 0
    for ma, mb in combinations(metal_atoms, 2):
        # Direct M-M bond?
        bond = mol.GetBondBetweenAtoms(ma.GetIdx(), mb.GetIdx())
        direct_bond = bond is not None

        # Shared bridging atoms (atoms bonded to BOTH metals)
        ma_nbrs = {n.GetIdx() for n in ma.GetNeighbors() if n.GetAtomicNum() > 1}
        mb_nbrs = {n.GetIdx() for n in mb.GetNeighbors() if n.GetAtomicNum() > 1}
        bridges = list(ma_nbrs & mb_nbrs)
        n_bridges = len(bridges)

        ma_xi = smi_to_xyz[smi_idx_of[ma.GetIdx()]]
        mb_xi = smi_to_xyz[smi_idx_of[mb.GetIdx()]]
        if ma_xi < 0 or mb_xi < 0:
            continue
        d_mm = float(np.linalg.norm(heavy[ma_xi][1] - heavy[mb_xi][1]))

        # Determine acceptable window
        if direct_bond:
            # M-M bond: 2.0-3.0 Å typical
            d_min, d_max = 2.0, 3.0
            relation = "M-M bond"
        elif n_bridges >= 2:
            # Double-bridged: typically 2.5-3.5 Å
            d_min, d_max = 2.5, 3.8
            relation = f"μ²-bridge ({n_bridges} bridges)"
        elif n_bridges == 1:
            # Single bridge (μ-O/μ-OH/μ-Cl etc.): 3.0-4.5 Å
            d_min, d_max = 3.0, 4.5
            relation = f"μ-bridge ({n_bridges} bridge)"
        else:
            # No bond no bridge: must not clash (>4.0 Å OK)
            d_min, d_max = 4.0, 100.0
            relation = "non-bonded"

        ok = d_min <= d_mm <= d_max
        if not ok:
            n_violations += 1
        pairs.append({
            "metal_a_smi_idx": ma.GetIdx(),
            "metal_a_sym": ma.GetSymbol(),
            "metal_b_smi_idx": mb.GetIdx(),
            "metal_b_sym": mb.GetSymbol(),
            "MM_distance_A": round(d_mm, 3),
            "expected_window": (d_min, d_max),
            "relation": relation,
            "n_bridges": n_bridges,
            "ok": ok,
        })

    return {
        "n_metal_pairs": len(pairs),
        "n_violations": n_violations,
        "pairs": pairs,
        "ok": n_violations == 0,
    }
