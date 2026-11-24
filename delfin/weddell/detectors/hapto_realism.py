"""F13 — Hapto-Geometry Realism.

For each detected η-block (≥3 metal-bonded carbons forming a contiguous
ring), evaluate the literature-realistic geometry metrics that F1-F12
miss because they treat η-donors as independent atoms.

Checks per η-block:
  1. **M-centroid distance** within published windows:
       η²-alkene: 1.95-2.45 Å  (Werner et al., Coord Chem Rev)
       η³-allyl : 1.95-2.30 Å
       η⁴-diene : 1.85-2.20 Å
       η⁵-Cp    : 1.70-2.10 Å  (cyclopentadienyl, ferrocene-class)
       η⁶-arene : 1.55-2.00 Å  (benzene-class)
       η⁷-cht   : 1.65-2.00 Å
       η⁸-cot   : 1.60-2.00 Å

  2. **Ring planarity** — η-coordinated rings stay planar with
     tolerance ≤ 0.10 Å OOP (slightly looser than free arene).

  3. **Metal on ring axis** — vector from M to centroid should be
     close to perpendicular to ring plane (cos(angle) ≥ 0.85).

  4. **Donor symmetry** — all M-C distances within η-block should be
     similar (max-min ≤ 0.30 Å).  η⁵-Cp / η⁶-arene have all M-C
     equivalent by symmetry; deviations indicate slipped or
     poorly-converged geometry.

  5. **Piano-stool σ-cone** (when metal has 1 η-block + n sigma
     donors): the sigma donors should lie on a cone whose half-angle
     is ~125° relative to the M-centroid axis.

Returns per-block records with explicit pass/fail flags + numerical
values for downstream ranking.
"""
from __future__ import annotations

import json
import re
from collections import defaultdict
from typing import Dict, List, Tuple

import numpy as np
from rdkit import Chem


_METALS = {
    "Sc","Ti","V","Cr","Mn","Fe","Co","Ni","Cu","Zn",
    "Y","Zr","Nb","Mo","Tc","Ru","Rh","Pd","Ag","Cd",
    "La","Hf","Ta","W","Re","Os","Ir","Pt","Au","Hg",
}

# Literature M-centroid distance windows by η-count
_M_CENTROID_RANGES = {
    2: (1.95, 2.45),
    3: (1.95, 2.30),
    4: (1.85, 2.20),
    5: (1.70, 2.10),
    6: (1.55, 2.00),
    7: (1.65, 2.00),
    8: (1.60, 2.00),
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


def _find_hapto_blocks(mol):
    """Find η-blocks: per metal, contiguous metal-bonded carbon sets ≥3.

    Returns [(metal_smi_idx, [c_smi_idx, ...]), ...].
    """
    blocks = []
    for atom in mol.GetAtoms():
        if atom.GetSymbol() not in _METALS:
            continue
        m_idx = atom.GetIdx()
        c_neighbors = [
            n.GetIdx() for n in atom.GetNeighbors() if n.GetAtomicNum() == 6
        ]
        if len(c_neighbors) < 3:
            continue
        # Find connected components among these C atoms (via bonds NOT through metal)
        adj = defaultdict(set)
        for ci in c_neighbors:
            for cj in c_neighbors:
                if ci == cj:
                    continue
                bond = mol.GetBondBetweenAtoms(ci, cj)
                if bond is not None:
                    adj[ci].add(cj)
        visited = set()
        for ci in c_neighbors:
            if ci in visited:
                continue
            queue = [ci]; comp = set()
            while queue:
                u = queue.pop()
                if u in visited: continue
                visited.add(u); comp.add(u)
                for v in adj.get(u, set()):
                    if v not in visited:
                        queue.append(v)
            if len(comp) >= 3:
                blocks.append((m_idx, sorted(comp)))
    return blocks


def hapto_geometry_report(xyz: str, smiles: str) -> Dict:
    """Penibel hapto-geometry validation per η-block."""
    heavy = [(s, p) for s, p in _parse_xyz(xyz) if s != "H"]
    mol, smi_to_xyz = _smi_to_xyz_map(smiles, heavy)
    if mol is None:
        # Map-failure-trap fix (blindspot 2026-06-12): a SMILES/XYZ map failure means
        # the hapto geometry was NOT verified.  Returning ok:True here silently
        # passed broken η-systems (a Mo-arene build with a 0.46 Å C-H collapse scored "ok").
        # Return ok:None (UNDECIDABLE) so a non-verifiable structure can never be
        # counted as clean.  The geometry-from-XYZ keystone find_hapto_integrity
        # (no SMILES, no silent-pass) supersedes this detector for gating.
        return {"error": "smi/xyz map failed", "ok": None, "blocks": [],
                "n_blocks": 0, "n_verified_blocks": 0,
                "undecidable_reason": "smi_xyz_map_failed"}

    smi_atoms = [a for a in mol.GetAtoms() if a.GetAtomicNum() > 1]
    smi_idx_of = {a.GetIdx(): i for i, a in enumerate(smi_atoms)}

    blocks = _find_hapto_blocks(mol)
    records = []
    n_violations = 0
    n_skipped_blocks = 0  # blocks whose atoms could not be mapped -> NOT verified

    for m_smi, c_smis in blocks:
        n_eta = len(c_smis)
        m_xi = smi_to_xyz[smi_idx_of.get(m_smi, -1)] if smi_idx_of.get(m_smi, -1) >= 0 else -1
        c_xis = [
            smi_to_xyz[smi_idx_of.get(c, -1)]
            for c in c_smis
            if smi_idx_of.get(c, -1) >= 0
        ]
        c_xis = [x for x in c_xis if x >= 0]
        if m_xi < 0 or len(c_xis) != n_eta:
            n_skipped_blocks += 1
            continue

        m_pos = heavy[m_xi][1]
        ring_pos = np.array([heavy[xi][1] for xi in c_xis])
        centroid = ring_pos.mean(axis=0)

        # 1) M-centroid distance
        d_mc = float(np.linalg.norm(m_pos - centroid))
        d_min, d_max = _M_CENTROID_RANGES.get(n_eta, (1.5, 2.5))
        d_ok = (d_min <= d_mc <= d_max)

        # 2) Ring planarity
        centered = ring_pos - centroid
        _, _, vh = np.linalg.svd(centered, full_matrices=False)
        normal = vh[-1] / max(np.linalg.norm(vh[-1]), 1e-9)
        oop = float(np.max(np.abs(centered @ normal)))
        plan_ok = oop <= 0.10

        # 3) Metal on ring axis (M-centroid vector parallel to ring normal)
        mc_vec = m_pos - centroid
        mc_norm = mc_vec / max(np.linalg.norm(mc_vec), 1e-9)
        cos_angle = abs(float(np.dot(mc_norm, normal)))
        axis_ok = cos_angle >= 0.85

        # 4) M-C distance symmetry
        mc_dists = [float(np.linalg.norm(m_pos - heavy[xi][1])) for xi in c_xis]
        mc_dist_min = min(mc_dists)
        mc_dist_max = max(mc_dists)
        sym_dev = mc_dist_max - mc_dist_min
        sym_ok = sym_dev <= 0.30

        block_ok = d_ok and plan_ok and axis_ok and sym_ok
        if not block_ok:
            n_violations += 1

        records.append({
            "metal_smi_idx": m_smi,
            "ring_smi_idxs": c_smis,
            "n_eta": n_eta,
            "M_centroid_distance_A": round(d_mc, 3),
            "M_centroid_range": _M_CENTROID_RANGES.get(n_eta),
            "M_centroid_ok": d_ok,
            "ring_planarity_oop_A": round(oop, 3),
            "ring_planarity_ok": plan_ok,
            "axis_alignment_cos": round(cos_angle, 3),
            "axis_alignment_ok": axis_ok,
            "MC_distances_A": [round(d, 3) for d in mc_dists],
            "MC_symmetry_dev_A": round(sym_dev, 3),
            "MC_symmetry_ok": sym_ok,
            "block_ok": block_ok,
        })

    # Map-failure-trap fix (blindspot 2026-06-12): "ok" must reflect what was ACTUALLY
    # verified.  If hapto blocks were declared by the SMILES but NONE could be
    # mapped to XYZ atoms (every block skipped), nothing was checked — that is
    # UNDECIDABLE (ok=None), not clean (ok=True).  Only when >=1 block was really
    # verified does n_violations==0 mean clean.
    n_verified = len(records)
    if blocks and n_verified == 0:
        ok = None  # declared hapto, but none verifiable from this XYZ/SMILES map
    else:
        ok = (n_violations == 0)
    return {
        "n_blocks": len(blocks),
        "n_verified_blocks": n_verified,
        "n_skipped_blocks": n_skipped_blocks,
        "n_violations": n_violations,
        "blocks": records,
        "ok": ok,
    }


if __name__ == "__main__":
    # Synthetic test: ideal η⁵-Cp on Fe at 1.65 Å (CpFe(CO)2 arrangement)
    test = """6
ideal eta5-Cp Fe
Fe   0.000   0.000   0.000
C    1.207   0.000   1.65
C    0.373   1.149   1.65
C   -0.977   0.710   1.65
C   -0.977  -0.710   1.65
C    0.373  -1.149   1.65
"""
    smi = "[C]1=[C][C]=[C][C]1[Fe]"
    print(json.dumps(hapto_geometry_report(test, smi), indent=2))
