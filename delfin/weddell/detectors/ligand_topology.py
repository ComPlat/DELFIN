"""F11 — Ligand Topology Classification for Multidentate Ligands.

For each multidentate ligand (a connected set of donor atoms attached to
the same metal), classify the *forced* binding mode based on the SMILES
backbone connectivity.  This refines the theoretical-isomer count that
the pure Pólya enumerator over-generates for chelate-constrained ligands.

Classifications per ligand:
  - 'bidentate-cis'        : 2 donors, must be cis (90° span)
  - 'tridentate-mer'       : 3 donors in same connected aromatic π system
                             (e.g. terpy, pyridyl-imine-pyridyl) → only meridional
  - 'tridentate-fac-rigid' : 3 donors in single ring of size 7-10 atoms
                             (tacn-style 9-N3 macrocycle)        → only facial
  - 'tridentate-flexible'  : sp3 chain backbone (e.g. dien)      → both fac and mer
  - 'tetradentate-planar'  : 4 donors in same connected aromatic π system
                             (porphyrin, salen, phthalocyanine)  → planar → 2 axial slots
  - 'tetradentate-cis'     : 4 sp3 chain donors                   → cis-cis arrangement
  - 'tetradentate-cyclic'  : 4 donors in a single saturated macrocycle
                             (cyclam, cyclen)                    → cis-trans-N4
  - 'pentadentate' / 'hexadentate' / etc. — special cases

Returns per-metal a list of ligand classifications + per-ligand donor-list-indices.
"""
from __future__ import annotations

import json
from typing import Dict, List, Set, Tuple

from rdkit import Chem


_METALS = {
    "Sc", "Ti", "V", "Cr", "Mn", "Fe", "Co", "Ni", "Cu", "Zn",
    "Y", "Zr", "Nb", "Mo", "Tc", "Ru", "Rh", "Pd", "Ag", "Cd",
    "La", "Hf", "Ta", "W", "Re", "Os", "Ir", "Pt", "Au", "Hg",
    "Al", "Ga", "In", "Tl", "Sn", "Pb", "Bi",
}


def _ligand_groups_per_metal(mol) -> Dict[int, List[Tuple[List[int], List[int]]]]:
    """For each metal index, return list of (donor_atom_indices,
    ligand_atom_indices) pairs. Each tuple = one connected ligand
    fragment.  donor_atom_indices is a subset of ligand_atom_indices
    that are the atoms directly bonded to the metal.
    """
    out = {}
    for atom in mol.GetAtoms():
        if atom.GetSymbol() not in _METALS:
            continue
        m_idx = atom.GetIdx()
        donors = [n.GetIdx() for n in atom.GetNeighbors()
                  if n.GetAtomicNum() > 1]
        # Group donors that are connected through non-metal atoms (BFS in mol
        # graph excluding the metal we're sitting on)
        donor_to_group = {}
        groups = []
        for d in donors:
            if d in donor_to_group:
                continue
            # BFS from d ignoring metal m_idx
            visited = {d}
            queue = [d]
            ligand_atoms = set([d])
            while queue:
                u = queue.pop()
                a = mol.GetAtomWithIdx(u)
                for nbr in a.GetNeighbors():
                    if nbr.GetIdx() == m_idx:
                        continue
                    if nbr.GetSymbol() in _METALS:
                        continue
                    if nbr.GetIdx() in visited:
                        continue
                    visited.add(nbr.GetIdx())
                    queue.append(nbr.GetIdx())
                    ligand_atoms.add(nbr.GetIdx())
            # Find which donors are in this ligand
            grp_donors = [d2 for d2 in donors if d2 in ligand_atoms]
            for gd in grp_donors:
                donor_to_group[gd] = len(groups)
            groups.append((grp_donors, sorted(ligand_atoms)))
        out[m_idx] = groups
    return out


def _all_donors_in_same_aromatic_pi_system(mol, donor_idxs: List[int]) -> bool:
    """True if all donors lie within a single connected aromatic atom
    component (= same π conjugated backbone)."""
    aromatic_atoms = {a.GetIdx() for a in mol.GetAtoms() if a.GetIsAromatic()}
    # Are any donors NOT aromatic? Then not all in same π system.
    # But donors can be N+/imine which RDKit may not flag aromatic.
    # Relax: walk component containing first donor through aromatic+conjugated
    # bonds.
    if not all(d in aromatic_atoms or _has_aromatic_neighbor(mol, d)
               for d in donor_idxs):
        return False
    # BFS through aromatic bonds + double-bond edges from first donor
    seed = donor_idxs[0]
    visited = {seed}
    queue = [seed]
    while queue:
        u = queue.pop()
        for nbr in mol.GetAtomWithIdx(u).GetNeighbors():
            if nbr.GetIdx() in visited:
                continue
            if nbr.GetSymbol() in _METALS:
                continue
            bond = mol.GetBondBetweenAtoms(u, nbr.GetIdx())
            if bond is None:
                continue
            if bond.GetIsAromatic() or bond.GetBondTypeAsDouble() >= 1.5:
                visited.add(nbr.GetIdx())
                queue.append(nbr.GetIdx())
    return all(d in visited for d in donor_idxs)


def _has_aromatic_neighbor(mol, atom_idx: int) -> bool:
    a = mol.GetAtomWithIdx(atom_idx)
    return any(n.GetIsAromatic() for n in a.GetNeighbors())


def _all_donors_in_single_small_ring(mol, donor_idxs: List[int],
                                      max_ring_size: int = 12) -> bool:
    """All donors share a single ring (e.g. cyclam, tacn macrocycle)."""
    ring_info = mol.GetRingInfo()
    if ring_info is None:
        return False
    for ring in ring_info.AtomRings():
        if len(ring) > max_ring_size:
            continue
        if all(d in ring for d in donor_idxs):
            return True
    return False


def classify_ligand(mol, donor_idxs: List[int],
                     ligand_atom_idxs: List[int]) -> str:
    """Classify a single ligand (set of donors connected through one
    backbone) into a topology category."""
    n = len(donor_idxs)
    if n == 1:
        return "monodentate"
    if n == 2:
        return "bidentate-cis"

    if n == 3:
        if _all_donors_in_same_aromatic_pi_system(mol, donor_idxs):
            return "tridentate-mer"
        if _all_donors_in_single_small_ring(mol, donor_idxs, max_ring_size=10):
            return "tridentate-fac-rigid"
        return "tridentate-flexible"

    if n == 4:
        if _all_donors_in_same_aromatic_pi_system(mol, donor_idxs):
            return "tetradentate-planar"
        if _all_donors_in_single_small_ring(mol, donor_idxs, max_ring_size=16):
            return "tetradentate-macrocyclic"
        return "tetradentate-flexible"

    if n == 5:
        return "pentadentate-flexible"
    if n == 6:
        if _all_donors_in_single_small_ring(mol, donor_idxs, max_ring_size=18):
            return "hexadentate-macrocyclic"
        return "hexadentate-flexible"

    return f"polydentate-{n}"


def ligand_topology_report(smiles: str) -> Dict:
    """Return per-metal ligand-topology classification."""
    mol = Chem.MolFromSmiles(smiles, sanitize=False)
    if mol is None:
        return {"error": "smiles parse failed", "metals": []}
    try:
        Chem.SanitizeMol(mol)
    except Exception:
        try:
            mol.UpdatePropertyCache(strict=False)
            Chem.SetAromaticity(mol)
        except Exception:
            pass

    groups = _ligand_groups_per_metal(mol)
    out = {"metals": []}
    for m_idx, ligand_groups in groups.items():
        m_atom = mol.GetAtomWithIdx(m_idx)
        records = []
        for donor_idxs, lig_atoms in ligand_groups:
            cls = classify_ligand(mol, donor_idxs, lig_atoms)
            records.append({
                "n_donors": len(donor_idxs),
                "donor_atom_idxs": sorted(donor_idxs),
                "donor_syms": [mol.GetAtomWithIdx(d).GetSymbol() for d in donor_idxs],
                "ligand_n_atoms": len(lig_atoms),
                "topology": cls,
            })
        out["metals"].append({
            "metal_idx": m_idx,
            "metal_sym": m_atom.GetSymbol(),
            "ligands": records,
        })
    return out


if __name__ == "__main__":
    import sys
    samples = [
        ("Co(Cl)3(DMF)3 mono", 'Cl[Co-3](Cl)(Cl)(/[O+]=C/N(C)C)(/[O+]=C/N(C)C)/[O+]=C/N(C)C'),
        ("Cr-EDTA flexible", 'O=C1C[N]2(CC(O3)=O)[C@H](CCCC4)[C@@H]4[N](CC(O5)=O)(CC(O6)=O)[Cr]2356O1'),
        ("Cr-cyclam", 'N#C[Cr+]123([NH]4CCC[NH]1CC[NH]2CCC[NH]3CC4)C#N'),
        ("Ir-ppy2-acac", 'CC1=CC(C)=[O+][Ir-3]2([N+]3=C4C=CC=C3)(C5=CC=CC=C54)(O1)[N+]6=CC=CC=C6C7=C2C=CC=C7'),
    ]
    for name, smi in samples:
        rep = ligand_topology_report(smi)
        print(f"\n=== {name} ===")
        print(json.dumps(rep, indent=2))
