"""F4 — Non-bonded VdW Clash Check + π-System Planarity.

Two complementary checks:

  1. **VdW-Clash**: For every pair of atoms that are NOT bonded in the
     SMILES graph (and not 1-3 / 1-4 neighbors), the inter-atomic distance
     must be ≥ ``CLASH_FACTOR × (vdW_a + vdW_b)``.  Default factor 0.85 —
     allows slight overlap from H-bonds + dispersion contacts but flags
     real steric clashes.

  2. **π-System Planarity (penibel)**: For every aromatic/conjugated
     π-system (any 5/6-ring with sp²/aromatic atoms PLUS extended π
     spans through fused rings), measure max out-of-plane deviation
     across all sp²/aromatic atoms in the system.  Flag if > 0.05 Å.
     Excludes hapto-coordinated rings (legitimately tilted).
"""
from __future__ import annotations

import json
import re
from typing import Dict, List

import numpy as np
from rdkit import Chem


# Bondi vdW radii (Å), augmented with covalent estimates for missing
_VDW = {
    "H": 1.20, "He": 1.40, "Li": 1.81, "Be": 1.52, "B": 1.92, "C": 1.70,
    "N": 1.55, "O": 1.52, "F": 1.47, "Ne": 1.54, "Na": 2.27, "Mg": 1.73,
    "Al": 1.84, "Si": 2.10, "P": 1.80, "S": 1.80, "Cl": 1.75, "Ar": 1.88,
    "K": 2.75, "Ca": 2.31, "Sc": 2.15, "Ti": 2.11, "V": 2.07, "Cr": 2.06,
    "Mn": 2.05, "Fe": 2.04, "Co": 2.00, "Ni": 1.97, "Cu": 1.96, "Zn": 2.01,
    "Ga": 1.87, "Ge": 2.11, "As": 1.85, "Se": 1.90, "Br": 1.85, "Kr": 2.02,
    "Rb": 3.03, "Sr": 2.49, "Y": 2.32, "Zr": 2.23, "Nb": 2.18, "Mo": 2.17,
    "Tc": 2.16, "Ru": 2.13, "Rh": 2.10, "Pd": 2.10, "Ag": 2.11, "Cd": 2.18,
    "In": 1.93, "Sn": 2.17, "Sb": 2.06, "Te": 2.06, "I": 1.98, "Xe": 2.16,
    "Cs": 3.43, "Ba": 2.68, "La": 2.43, "Hf": 2.23, "Ta": 2.22, "W": 2.18,
    "Re": 2.16, "Os": 2.16, "Ir": 2.13, "Pt": 2.13, "Au": 2.14, "Hg": 2.23,
    "Tl": 1.96, "Pb": 2.02, "Bi": 2.07,
}

_METALS = {
    "Sc", "Ti", "V", "Cr", "Mn", "Fe", "Co", "Ni", "Cu", "Zn",
    "Y", "Zr", "Nb", "Mo", "Tc", "Ru", "Rh", "Pd", "Ag", "Cd",
    "La", "Hf", "Ta", "W", "Re", "Os", "Ir", "Pt", "Au", "Hg",
    "Al", "Ga", "In", "Tl", "Sn", "Pb", "Bi",
}


_ATOM_RE = re.compile(
    r"^\s*([A-Z][a-z]?)\s+(-?\d+\.?\d*)\s+(-?\d+\.?\d*)\s+(-?\d+\.?\d*)\s*$"
)


def _parse_xyz(s: str):
    out = []
    for line in s.splitlines():
        m = _ATOM_RE.match(line)
        if m:
            out.append((m.group(1), np.array([
                float(m.group(2)), float(m.group(3)), float(m.group(4))
            ])))
    return out


def _smiles_to_atom_pairs(smiles: str):
    """Return (heavy_atom_count, neighbor_set_per_atom) where neighbor_set
    includes 1-2 (bonded) AND 1-3 neighbors (avoid false 1-3 clashes)."""
    mol = Chem.MolFromSmiles(smiles, sanitize=False)
    if mol is None:
        return 0, []
    heavy_idx = {}
    for atom in mol.GetAtoms():
        if atom.GetAtomicNum() > 1:
            heavy_idx[atom.GetIdx()] = len(heavy_idx)
    n = len(heavy_idx)
    direct_neigh = [set() for _ in range(n)]
    for bond in mol.GetBonds():
        a, b = bond.GetBeginAtomIdx(), bond.GetEndAtomIdx()
        if a in heavy_idx and b in heavy_idx:
            ia = heavy_idx[a]; ib = heavy_idx[b]
            direct_neigh[ia].add(ib)
            direct_neigh[ib].add(ia)
    # Include 1-3 neighbors (atoms 2 bonds away)
    extended = []
    for i in range(n):
        s = set(direct_neigh[i])
        for j in direct_neigh[i]:
            s.update(direct_neigh[j])
        s.discard(i)
        extended.append(s)
    return n, extended


def _heavy_xyz_atoms(xyz: str):
    return [(s, p) for s, p in _parse_xyz(xyz) if s != "H"]


def vdw_clash_report(xyz: str, smiles: str, factor: float = 0.85,
                     skip_metal_pairs: bool = True) -> Dict:
    """Detect non-bonded atom pairs whose VdW spheres overlap.

    For pairs that are NOT 1-2 or 1-3 neighbors in SMILES graph, distance
    must be ≥ factor × (vdW_a + vdW_b).  Metal-Metal pairs skipped by
    default (multi-metal short M-M contacts can be legitimate).
    """
    heavy = _heavy_xyz_atoms(xyz)
    n_heavy_xyz = len(heavy)
    n_heavy_smi, ext_neighbors = _smiles_to_atom_pairs(smiles)

    if n_heavy_xyz != n_heavy_smi:
        return {"error": f"atom count mismatch: smi={n_heavy_smi} xyz={n_heavy_xyz}", "clashes": []}

    clashes = []
    for i in range(n_heavy_xyz):
        sym_i = heavy[i][0]
        pos_i = heavy[i][1]
        r_i = _VDW.get(sym_i, 1.7)
        is_metal_i = sym_i in _METALS
        for j in range(i + 1, n_heavy_xyz):
            if j in ext_neighbors[i]:
                continue
            sym_j = heavy[j][0]
            is_metal_j = sym_j in _METALS
            if skip_metal_pairs and is_metal_i and is_metal_j:
                continue
            r_j = _VDW.get(sym_j, 1.7)
            min_d = factor * (r_i + r_j)
            d = float(np.linalg.norm(pos_i - heavy[j][1]))
            if d < min_d:
                clashes.append({
                    "atoms": (sym_i, sym_j),
                    "indices": (i, j),
                    "distance": round(d, 3),
                    "min_allowed": round(min_d, 3),
                    "overlap": round(min_d - d, 3),
                })
    return {
        "factor": factor,
        "n_heavy": n_heavy_xyz,
        "n_clashes": len(clashes),
        "clashes": clashes,
        "ok": len(clashes) == 0,
    }


def _connected_components_in_aromatic(mol):
    """Find connected aromatic atom groups (extended π systems)."""
    aromatic_atoms = {a.GetIdx() for a in mol.GetAtoms() if a.GetIsAromatic()}
    components = []
    visited = set()
    for start in aromatic_atoms:
        if start in visited:
            continue
        stack = [start]
        comp = set()
        while stack:
            u = stack.pop()
            if u in visited:
                continue
            visited.add(u)
            comp.add(u)
            for nbr in mol.GetAtomWithIdx(u).GetNeighbors():
                if nbr.GetIdx() in aromatic_atoms and nbr.GetIdx() not in visited:
                    stack.append(nbr.GetIdx())
        if comp:
            components.append(comp)
    return components


def pi_planarity_report(xyz: str, smiles: str, max_oop: float = 0.05) -> Dict:
    """Penibel: measure max out-of-plane deviation across each connected
    aromatic π-system.  Excludes systems with any metal-bonded ring atom
    (those are legitimately tilted by η-coordination).
    """
    mol = Chem.MolFromSmiles(smiles)  # sanitized to set aromaticity
    if mol is None:
        return {"error": "smiles parse failed", "violations": []}

    heavy = _heavy_xyz_atoms(xyz)
    smi_atoms = [a for a in mol.GetAtoms() if a.GetAtomicNum() > 1]
    if len(heavy) != len(smi_atoms):
        return {"error": "atom count mismatch", "violations": []}

    # Map SMILES atom-index → heavy-list index (greedy element multiset)
    from collections import defaultdict
    sym_to_smi = defaultdict(list)
    for i, a in enumerate(smi_atoms):
        sym_to_smi[a.GetSymbol()].append(i)
    sym_to_xyz = defaultdict(list)
    for i, (s, _) in enumerate(heavy):
        sym_to_xyz[s].append(i)
    smi_to_xyz = [-1] * len(smi_atoms)
    for sym, smi_idxs in sym_to_smi.items():
        xyz_idxs = sym_to_xyz.get(sym, [])
        if len(smi_idxs) != len(xyz_idxs):
            return {"error": f"element count mismatch for {sym}", "violations": []}
        for si, xi in zip(smi_idxs, xyz_idxs):
            smi_to_xyz[si] = xi

    components = _connected_components_in_aromatic(mol)
    violations = []
    for comp in components:
        # Skip if any atom is bonded to a metal
        skip = False
        for ai in comp:
            atom = mol.GetAtomWithIdx(ai)
            for nbr in atom.GetNeighbors():
                if nbr.GetSymbol() in _METALS:
                    skip = True
                    break
            if skip:
                break
        if skip:
            continue
        if len(comp) < 4:
            continue  # too small to define a plane meaningfully

        # Collect XYZ positions
        smi_to_pos = {a.GetIdx(): i for i, a in enumerate(smi_atoms)}
        positions = []
        for ai in comp:
            si = smi_to_pos.get(ai, -1)
            xi = smi_to_xyz[si] if si >= 0 else -1
            if xi >= 0:
                positions.append(heavy[xi][1])
        if len(positions) < 4:
            continue
        pts = np.array(positions)
        centroid = pts.mean(axis=0)
        centered = pts - centroid
        _, _, vh = np.linalg.svd(centered, full_matrices=False)
        normal = vh[-1] / max(np.linalg.norm(vh[-1]), 1e-9)
        oop = float(np.max(np.abs(centered @ normal)))
        if oop > max_oop:
            violations.append({
                "system_size": len(comp),
                "max_oop": round(oop, 3),
                "tol": max_oop,
            })
    return {
        "max_oop_tolerance": max_oop,
        "n_systems_checked": len(components),
        "n_violations": len(violations),
        "violations": violations,
        "ok": len(violations) == 0,
    }


def metal_in_pi_plane_report(xyz: str, smiles: str,
                              max_oop_angle: float = 25.0) -> Dict:
    """For every metal that κ-coordinates a planar π-ring (i.e. donor atom
    in an aromatic ring, NOT η-binding), the metal should lie close to
    that ring's plane.  Penibel.

    For each (metal, donor)-pair where donor is in an aromatic ring:
      - compute ring's best-fit plane (normal n)
      - compute angle between (M - donor_centroid) and ring-normal-projection
      - expected: angle close to 0° (M roughly in ring plane);
        equivalently distance(M, ring-plane) ≤ tan(max_oop_angle) × radius
      - VIOLATION: M sits more than max_oop_angle° above/below ring plane

    Used to detect e.g. salen-N / pyridine-N coordinations where the metal
    has been pushed out of the ligand's natural binding plane (a frequent
    UFF artefact for transition-metal complexes).
    """
    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        return {"error": "smiles parse failed", "violations": []}
    heavy = _heavy_xyz_atoms(xyz)
    smi_atoms = [a for a in mol.GetAtoms() if a.GetAtomicNum() > 1]
    if len(heavy) != len(smi_atoms):
        return {"error": "atom count mismatch", "violations": []}

    # Map SMILES → XYZ index by element multiset
    from collections import defaultdict
    sym_to_smi = defaultdict(list)
    for i, a in enumerate(smi_atoms):
        sym_to_smi[a.GetSymbol()].append(i)
    sym_to_xyz = defaultdict(list)
    for i, (s, _) in enumerate(heavy):
        sym_to_xyz[s].append(i)
    smi_to_xyz = [-1] * len(smi_atoms)
    for sym, smi_idxs in sym_to_smi.items():
        xyz_idxs = sym_to_xyz.get(sym, [])
        if len(smi_idxs) != len(xyz_idxs):
            return {"error": f"element count mismatch {sym}", "violations": []}
        for si, xi in zip(smi_idxs, xyz_idxs):
            smi_to_xyz[si] = xi

    violations = []
    n_checked = 0
    ring_info = mol.GetRingInfo()
    if ring_info is None:
        return {"violations": [], "n_checked": 0, "ok": True}

    smi_idx_of = {a.GetIdx(): i for i, a in enumerate(smi_atoms)}
    for atom in mol.GetAtoms():
        if atom.GetSymbol() not in _METALS:
            continue
        m_smi = smi_idx_of.get(atom.GetIdx(), -1)
        if m_smi < 0:
            continue
        m_xyz = smi_to_xyz[m_smi]
        if m_xyz < 0:
            continue
        m_pos = heavy[m_xyz][1]

        # Walk through donor neighbors that are aromatic ring atoms
        for nbr in atom.GetNeighbors():
            if nbr.GetAtomicNum() <= 1:
                continue
            if not nbr.GetIsAromatic():
                continue
            # Skip η-binding: if metal has ≥3 carbon-aromatic neighbors
            # in same ring → hapto, not κ
            if nbr.GetSymbol() == "C":
                same_ring_metal_nbrs = [
                    n for n in atom.GetNeighbors()
                    if n.GetIsAromatic() and n.GetSymbol() == "C"
                ]
                if len(same_ring_metal_nbrs) >= 3:
                    continue

            # Find the ring containing this donor
            for ring in ring_info.AtomRings():
                if nbr.GetIdx() not in ring:
                    continue
                if not all(mol.GetAtomWithIdx(i).GetIsAromatic() for i in ring):
                    continue
                # Build XYZ positions for the ring atoms
                ring_positions = []
                for ai in ring:
                    si = smi_idx_of.get(ai, -1)
                    xi = smi_to_xyz[si] if si >= 0 else -1
                    if xi >= 0:
                        ring_positions.append(heavy[xi][1])
                if len(ring_positions) < 4:
                    continue
                pts = np.array(ring_positions)
                centroid = pts.mean(axis=0)
                centered = pts - centroid
                _, _, vh = np.linalg.svd(centered, full_matrices=False)
                normal = vh[-1] / max(np.linalg.norm(vh[-1]), 1e-9)

                # Distance of metal from ring plane
                m_centered = m_pos - centroid
                d_oop = float(abs(np.dot(m_centered, normal)))
                # Effective ring radius
                r_ring = float(np.mean(np.linalg.norm(centered, axis=1)))
                # Convert to angle: arctan(d_oop / r_ring)
                if r_ring > 1e-9:
                    angle_deg = float(np.degrees(np.arctan2(d_oop, r_ring)))
                else:
                    angle_deg = 90.0

                n_checked += 1
                if angle_deg > max_oop_angle:
                    violations.append({
                        "metal_sym": atom.GetSymbol(),
                        "donor_sym": nbr.GetSymbol(),
                        "ring_size": len(ring),
                        "metal_oop_distance": round(d_oop, 3),
                        "ring_radius": round(r_ring, 3),
                        "angle_deg": round(angle_deg, 1),
                        "tol": max_oop_angle,
                    })
                break  # only need to check one ring per donor

    return {
        "max_oop_angle_tol": max_oop_angle,
        "n_checked": n_checked,
        "n_violations": len(violations),
        "violations": violations,
        "ok": len(violations) == 0,
    }


if __name__ == "__main__":
    import sys
    if len(sys.argv) < 3:
        # Self-test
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
        clash = vdw_clash_report(test_xyz, smi)
        print("VdW clash check:", json.dumps(clash, indent=2))
        # Squeeze one N too close → 1.4 Å from Co
        squeezed = test_xyz.replace(
            "N      2.000000     0.000000     0.000000",
            "N      1.000000     0.000000     0.000000"
        )
        # Force it to clash with a neighbor N
        squeezed = squeezed.replace(
            "N      0.000000     2.000000     0.000000",
            "N      1.100000     1.100000     0.000000"
        )
        clash2 = vdw_clash_report(squeezed, smi)
        print("\nSqueezed:", json.dumps(clash2, indent=2))
    else:
        smi = sys.argv[1]
        xyz_path = sys.argv[2]
        with open(xyz_path) as f:
            xyz = f.read()
        print(json.dumps(vdw_clash_report(xyz, smi), indent=2))
        print(json.dumps(pi_planarity_report(xyz, smi), indent=2))
