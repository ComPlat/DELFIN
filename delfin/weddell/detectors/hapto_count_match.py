"""F17 — Hapto η-Count Matches SMILES Declaration.

For each metal that the SMILES declares as η-coordinated (≥3
metal-bonded carbons in a single contiguous ring fragment), the 3D
output must reproduce that η-count by having those C atoms within
the literature M-C distance window.

Detects: SMILES says η⁵-Cp, output has only 3 M-C close (η³-allyl-like
slip) — DELFIN failed to reproduce the declared hapto-mode.
"""
from __future__ import annotations

import json
import re
from collections import defaultdict
from typing import Dict, List

import numpy as np
from rdkit import Chem


_METALS = {
    "Sc","Ti","V","Cr","Mn","Fe","Co","Ni","Cu","Zn",
    "Y","Zr","Nb","Mo","Tc","Ru","Rh","Pd","Ag","Cd",
    "La","Hf","Ta","W","Re","Os","Ir","Pt","Au","Hg",
}

# Literature M-C distance window per η-count (slightly looser than
# F13's centroid-distance — here we check individual M-C ranges).
_MC_RANGES = {
    2: (1.8, 2.6),
    3: (1.9, 2.5),
    4: (1.8, 2.4),
    5: (1.9, 2.4),
    6: (1.9, 2.4),
    7: (2.0, 2.5),
    8: (2.0, 2.5),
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


def hapto_count_match_report(xyz: str, smiles: str) -> Dict:
    """Per metal declared as hapto in SMILES: count actual M-C bonds in
    output within literature window, compare to declared η-count."""
    heavy = [(s, p) for s, p in _parse_xyz(xyz) if s != "H"]
    mol, smi_to_xyz = _smi_to_xyz_map(smiles, heavy)
    if mol is None:
        # Map-failure-trap fix (blindspot 2026-06-12): map failure = NOT verified.
        # Returning ok:True silently passed broken η-systems. ok:None = UNDECIDABLE.
        return {"error": "smi/xyz map failed", "ok": None, "blocks": [],
                "n_blocks": 0, "n_verified_blocks": 0,
                "undecidable_reason": "smi_xyz_map_failed"}

    smi_atoms = [a for a in mol.GetAtoms() if a.GetAtomicNum() > 1]
    smi_idx_of = {a.GetIdx(): i for i, a in enumerate(smi_atoms)}

    blocks = []
    n_violations = 0
    n_skipped_blocks = 0  # declared hapto metals whose atoms could not be mapped

    for atom in mol.GetAtoms():
        if atom.GetSymbol() not in _METALS:
            continue
        m_idx = atom.GetIdx()
        c_neighbors = [
            n.GetIdx() for n in atom.GetNeighbors() if n.GetAtomicNum() == 6
        ]
        if len(c_neighbors) < 3:
            continue
        # Check: are these C's connected via bonds (NOT through metal)?
        adj = defaultdict(set)
        for ci in c_neighbors:
            for cj in c_neighbors:
                if ci == cj: continue
                bond = mol.GetBondBetweenAtoms(ci, cj)
                if bond is not None:
                    adj[ci].add(cj)
        # Largest connected component
        visited = set()
        biggest = []
        for ci in c_neighbors:
            if ci in visited: continue
            queue = [ci]; comp = set()
            while queue:
                u = queue.pop()
                if u in visited: continue
                visited.add(u); comp.add(u)
                for v in adj.get(u, set()):
                    if v not in visited:
                        queue.append(v)
            if len(comp) > len(biggest):
                biggest = sorted(comp)
        if len(biggest) < 3:
            continue

        declared_eta = len(biggest)

        # Actual M-C distances
        m_xi = smi_to_xyz[smi_idx_of.get(m_idx, -1)] if smi_idx_of.get(m_idx, -1) >= 0 else -1
        if m_xi < 0:
            n_skipped_blocks += 1
            continue
        m_pos = heavy[m_xi][1]
        d_min, d_max = _MC_RANGES.get(declared_eta, (1.8, 2.6))
        actual_mc_close = 0
        actual_distances = []
        for ci in biggest:
            ci_xi = smi_to_xyz[smi_idx_of.get(ci, -1)] if smi_idx_of.get(ci, -1) >= 0 else -1
            if ci_xi < 0: continue
            d = float(np.linalg.norm(m_pos - heavy[ci_xi][1]))
            actual_distances.append(round(d, 3))
            if d_min <= d <= d_max:
                actual_mc_close += 1

        match = actual_mc_close == declared_eta
        if not match:
            n_violations += 1
        blocks.append({
            "metal_smi_idx": m_idx,
            "metal_sym": atom.GetSymbol(),
            "declared_eta": declared_eta,
            "actual_eta_close_to_metal": actual_mc_close,
            "MC_distances_A": actual_distances,
            "MC_window": (d_min, d_max),
            "matches_smiles": match,
        })

    # Map-failure-trap fix (blindspot 2026-06-12): ok reflects what was VERIFIED.
    # mol parsed but no hapto block could be mapped/checked -> UNDECIDABLE, not ok.
    n_verified = len(blocks)
    # A metal in SMILES with >=3 ring-C was a hapto candidate; if all such
    # candidates were skipped (m_xi<0) we verified nothing.
    if n_skipped_blocks > 0 and n_verified == 0:
        ok = None
    else:
        ok = (n_violations == 0)
    return {
        "n_blocks": len(blocks),
        "n_verified_blocks": n_verified,
        "n_skipped_blocks": n_skipped_blocks,
        "n_violations": n_violations,
        "blocks": blocks,
        "ok": ok,
    }
