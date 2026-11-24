"""F7 — Stereo Consistency Check.

For chiral SMILES (specified centers / E-Z double bonds), the 3D
coordinates must reproduce the declared stereochemistry.

Uses RDKit's `AssignStereochemistryFrom3D` and compares against the
SMILES-declared centers / bond directions.
"""
from __future__ import annotations

import json
from typing import Dict, List

from rdkit import Chem
from rdkit.Chem import AllChem


def _xyz_to_rdkit_mol_with_coords(xyz: str, smiles: str):
    """Build RDKit mol from SMILES with bond info, then inject XYZ
    coordinates. Returns (mol, success_bool)."""
    template = Chem.MolFromSmiles(smiles, sanitize=False)
    if template is None:
        return None, False
    try:
        Chem.SanitizeMol(template)
    except Exception:
        try:
            template.UpdatePropertyCache(strict=False)
        except Exception:
            return None, False

    # Add hydrogens to template
    template_h = Chem.AddHs(template)
    n_template = template_h.GetNumAtoms()

    # Parse XYZ atoms (heavy + H)
    import re
    rx = re.compile(
        r"^\s*([A-Z][a-z]?)\s+(-?\d+\.?\d*)\s+(-?\d+\.?\d*)\s+(-?\d+\.?\d*)\s*$"
    )
    coords = []
    for line in xyz.splitlines():
        m = rx.match(line)
        if m:
            coords.append((m.group(1), float(m.group(2)), float(m.group(3)), float(m.group(4))))

    # Skip if H-count differs significantly (XYZ may have implicit H not added)
    template_no_h = Chem.RemoveHs(template_h)
    n_heavy = template_no_h.GetNumAtoms()
    n_xyz_heavy = sum(1 for s, *_ in coords if s != "H")
    if n_xyz_heavy != n_heavy:
        return None, False

    # Match XYZ heavy atoms to template heavy atoms by element multiset order
    from rdkit.Geometry import Point3D
    # Use a fresh non-H template for stereo from 3D
    mol = Chem.RWMol(template_no_h)
    conf = Chem.Conformer(mol.GetNumAtoms())

    # Greedy element-aware mapping: per element, pair in original order
    from collections import defaultdict
    template_by_sym = defaultdict(list)
    for i, atom in enumerate(mol.GetAtoms()):
        template_by_sym[atom.GetSymbol()].append(i)
    xyz_heavy = [(s, x, y, z) for s, x, y, z in coords if s != "H"]
    xyz_by_sym = defaultdict(list)
    for i, (s, x, y, z) in enumerate(xyz_heavy):
        xyz_by_sym[s].append((i, x, y, z))

    for sym, t_idxs in template_by_sym.items():
        x_list = xyz_by_sym.get(sym, [])
        if len(t_idxs) != len(x_list):
            return None, False
        for ti, (xi, x, y, z) in zip(t_idxs, x_list):
            conf.SetAtomPosition(ti, Point3D(x, y, z))

    mol.AddConformer(conf, assignId=True)
    return mol, True


def stereo_consistency_report(xyz: str, smiles: str) -> Dict:
    """Compare declared SMILES chirality / E-Z to the coordinates' implied stereo.

    Reports counts of mismatched centers + bond stereos.
    """
    template = Chem.MolFromSmiles(smiles)
    if template is None:
        # blindspot fix 2026-06-12: a SMILES parse failure means stereo could NOT
        # be verified — return ok:None (UNDECIDABLE), never ok:True.  An ok:True
        # here let unverifiable structures count as stereo-consistent.
        return {"error": "smiles parse failed", "ok": None}

    # Extract declared stereo from SMILES
    declared_centers = Chem.FindMolChiralCenters(template, includeUnassigned=False)
    declared_centers_dict = {idx: tag for idx, tag in declared_centers}

    declared_bond_stereos = []
    for bond in template.GetBonds():
        if bond.GetStereo() not in (Chem.BondStereo.STEREONONE, Chem.BondStereo.STEREOANY):
            declared_bond_stereos.append(
                (bond.GetBeginAtomIdx(), bond.GetEndAtomIdx(),
                 str(bond.GetStereo()))
            )

    if not declared_centers and not declared_bond_stereos:
        return {
            "n_declared_centers": 0,
            "n_declared_bond_stereos": 0,
            "n_mismatched_centers": 0,
            "n_mismatched_bonds": 0,
            "ok": True,
        }

    # Build a mol with XYZ coordinates, then assign stereo from 3D
    mol_3d, ok = _xyz_to_rdkit_mol_with_coords(xyz, smiles)
    if not ok or mol_3d is None:
        return {
            "n_declared_centers": len(declared_centers),
            "n_declared_bond_stereos": len(declared_bond_stereos),
            "error": "could not build 3D mol",
            "ok": False,
        }
    try:
        Chem.AssignStereochemistryFrom3D(mol_3d)
    except Exception as e:
        return {
            "n_declared_centers": len(declared_centers),
            "n_declared_bond_stereos": len(declared_bond_stereos),
            "error": f"AssignStereochemistryFrom3D failed: {e}",
            "ok": False,
        }

    # Compare
    centers_3d = Chem.FindMolChiralCenters(mol_3d, includeUnassigned=False)
    centers_3d_dict = {idx: tag for idx, tag in centers_3d}

    mismatched_centers = []
    for idx, declared_tag in declared_centers_dict.items():
        actual = centers_3d_dict.get(idx)
        if actual is None:
            mismatched_centers.append({
                "atom_idx": idx, "declared": declared_tag, "actual": "none"
            })
        elif actual != declared_tag:
            mismatched_centers.append({
                "atom_idx": idx, "declared": declared_tag, "actual": actual
            })

    mismatched_bonds = []
    for begin, end, declared in declared_bond_stereos:
        bond = mol_3d.GetBondBetweenAtoms(begin, end)
        if bond is None:
            mismatched_bonds.append({
                "begin_idx": begin, "end_idx": end,
                "declared": declared, "actual": "missing",
            })
            continue
        actual = str(bond.GetStereo())
        if actual not in (declared, "STEREOANY", "STEREONONE"):
            mismatched_bonds.append({
                "begin_idx": begin, "end_idx": end,
                "declared": declared, "actual": actual,
            })

    return {
        "n_declared_centers": len(declared_centers),
        "n_declared_bond_stereos": len(declared_bond_stereos),
        "n_mismatched_centers": len(mismatched_centers),
        "n_mismatched_bonds": len(mismatched_bonds),
        "mismatched_centers": mismatched_centers,
        "mismatched_bonds": mismatched_bonds,
        "ok": len(mismatched_centers) == 0 and len(mismatched_bonds) == 0,
    }
