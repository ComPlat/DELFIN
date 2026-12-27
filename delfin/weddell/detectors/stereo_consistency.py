"""F7 — Stereo Consistency Check.

For chiral SMILES (specified centers / E-Z double bonds), the 3D
coordinates must reproduce the declared stereochemistry.

Uses RDKit's `AssignStereochemistryFrom3D` and compares against the
SMILES-declared centers / bond directions.

Which coordinate belongs to which SMILES atom. By default the heavy atoms are
paired per element in file order, which is only right for a frame written in
SMILES order: a crystal (or any frame) in another atom order is read with
centres swapped, and its verdict changes when its atoms are permuted. Behind
WEDDELL_STEREO_GRAPHMAP=1 (default off) the frame is mapped onto the SMILES by
its bond graph first (_stereo_graphmap, the mapping of the global-optimiser
stereo gate), every symmetry placement of the stereo atoms is read, and the
frame matches when one placement matches. Unlike the gate, a frame whose bond
graph holds every SMILES bond plus up to three contacts (bonds the coordinates
show and the SMILES does not have) is still mapped when the mapping is
unambiguous (a clash must not hide an inverted centre). A frame with a missing
bond, more contacts or another hydrogen count is undecidable (ok None). Stereo that rests on atoms differing only by isotope,
charge or bond order cannot be read from coordinates: when the readings differ
it is undecidable, unless the frame is written in SMILES order.
"""
from __future__ import annotations

import json
import os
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

    Switch WEDDELL_STEREO_GRAPHMAP off (default): stereo_report_in_smiles_order,
    the heavy atoms paired per element in file order. On: through the bond
    graph, independent of the atom order of *xyz* (see the module docstring).
    Reports counts of mismatched centers + bond stereos; ok None when the
    stereo cannot be judged.
    """
    if stereo_graphmap_enabled():
        return _stereo_report_through_graph(xyz, smiles)
    return stereo_report_in_smiles_order(xyz, smiles)


def stereo_report_in_smiles_order(xyz: str, smiles: str) -> Dict:
    """The stereo reading for coordinates whose heavy atoms are in SMILES order.

    The heavy atoms of *xyz* are paired with those of the SMILES per element in
    file order. That is right for a frame written in SMILES order (a builder
    that keeps the order, or a frame mapped by stereo_graph_mapping) and
    wrong otherwise.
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


#: Default off (Paper-1 byte identity): "1" maps the frame onto the SMILES by
#: its bond graph before the stereo is read.
STEREO_GRAPHMAP_SWITCH = "WEDDELL_STEREO_GRAPHMAP"


def stereo_graphmap_enabled() -> bool:
    return os.environ.get(STEREO_GRAPHMAP_SWITCH, "0").strip() == "1"


def _stereo_graph_undecidable(template, why: str) -> Dict:
    n_bonds = sum(1 for b in template.GetBonds()
                  if b.GetStereo() not in (Chem.BondStereo.STEREONONE,
                                           Chem.BondStereo.STEREOANY))
    return {
        "n_declared_centers": len(Chem.FindMolChiralCenters(template, includeUnassigned=False)),
        "n_declared_bond_stereos": n_bonds,
        "error": why,
        "atom_mapping": "none",
        "ok": None,
    }


def _stereo_report_through_graph(xyz: str, smiles: str) -> Dict:
    """One reading per symmetry placement of the stereo atoms; a match wins,
    else the reading with the fewest mismatches (ties: the lowest SMILES atom
    indices, so the reported place does not depend on the atom order).

    Undecidable: no graph mapping, a reader that cannot answer, a search that
    reached a bound without a match, or a SMILES that tells stereo atoms
    apart by isotope, charge or bond order only (which coordinates cannot
    show) when the placements read differently -- then only a frame written
    in SMILES order is read, in that order."""
    from delfin.weddell.detectors._stereo_graphmap import (
        MAX_MAPPINGS, stereo_graph_mapping, stereo_graph_relevant_atoms)

    template = Chem.MolFromSmiles(smiles)
    if template is None or not stereo_graph_relevant_atoms(template):
        # unreadable SMILES or nothing declared: the reader answers without
        # looking at the coordinates
        return stereo_report_in_smiles_order(xyz, smiles)
    mapped = stereo_graph_mapping(xyz, smiles, MAX_MAPPINGS, allow_extra_bonds=True)
    if not mapped.texts:
        return _stereo_graph_undecidable(
            template, mapped.note or "no bond-graph mapping of the frame onto the SMILES "
                                     "(another species, another hydrogen count, another "
                                     "connectivity, or a bond not read)")
    readings = []
    for text in mapped.texts:
        report = stereo_report_in_smiles_order(text, smiles)
        if report.get("ok") is True and not mapped.hidden:
            report["atom_mapping"] = "graph"
            return report
        readings.append(report)
    if mapped.hidden and len({(r.get("ok"), bool(r.get("error"))) for r in readings}) > 1:
        if mapped.in_order_text is not None:
            report = stereo_report_in_smiles_order(mapped.in_order_text, smiles)
            report["atom_mapping"] = "file_order"
            return report
        return _stereo_graph_undecidable(
            template, "the SMILES tells stereo atoms apart by isotope, charge or bond "
                      "order only, which the coordinates cannot show, and the readings differ")
    match = next((r for r in readings if r.get("ok") is True), None)
    if match is not None:
        match["atom_mapping"] = "graph"
        return match
    if mapped.bound_reached:
        return _stereo_graph_undecidable(
            template, f"symmetry: no match before a bound was reached ({mapped.note})")
    unread = next((r for r in readings if r.get("ok") is not False or r.get("error")), None)
    if unread is not None:
        return _stereo_graph_undecidable(
            template, str(unread.get("error") or "the reader gave no answer"))

    def stereo_reading_rank(r):
        return (r["n_mismatched_centers"] + r["n_mismatched_bonds"],
                sorted(c["atom_idx"] for c in r.get("mismatched_centers", [])),
                sorted((b["begin_idx"], b["end_idx"]) for b in r.get("mismatched_bonds", [])))

    best = min(readings, key=stereo_reading_rank)
    best["atom_mapping"] = "graph"
    return best
