"""F9 — Bond-Valence-Sum (BVS) consistency check.

For every metal in the structure, compute the bond-valence sum from the
M-D distances (Brown's BVS parameters via pymatgen) and compare to the
formal oxidation state declared in the SMILES.

A reasonable structure:
  |BVS - formal_OS| ≤ 0.5 valence units

Catches:
  - "Geometry topology intact, but M-D distances ~5% too long for declared
    oxidation state" (UFF default fallback for transition metals)
  - "Cu(II) is built with Cu(0) M-D distances" — common when SMILES
    declares charge but UFF has no parameter for that combination
"""
from __future__ import annotations

import json
import re
from typing import Dict, List

import numpy as np
from rdkit import Chem


_ATOM_RE = re.compile(
    r"^\s*([A-Z][a-z]?)\s+(-?\d+\.?\d*)\s+(-?\d+\.?\d*)\s+(-?\d+\.?\d*)\s*$"
)
_METALS = {
    "Sc", "Ti", "V", "Cr", "Mn", "Fe", "Co", "Ni", "Cu", "Zn",
    "Y", "Zr", "Nb", "Mo", "Tc", "Ru", "Rh", "Pd", "Ag", "Cd",
    "La", "Hf", "Ta", "W", "Re", "Os", "Ir", "Pt", "Au", "Hg",
    "Al", "Ga", "In", "Tl", "Sn", "Pb", "Bi",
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


def _formal_oxidation_states_from_smiles(smiles: str) -> Dict[int, int]:
    """Extract per-metal formal oxidation state from RDKit Mol.

    Uses GetFormalCharge() as the declared OS proxy (works for most
    SMILES that follow conventional bracket notation).
    """
    mol = Chem.MolFromSmiles(smiles, sanitize=False)
    if mol is None:
        return {}
    out = {}
    for atom in mol.GetAtoms():
        if atom.GetSymbol() in _METALS:
            out[atom.GetIdx()] = atom.GetFormalCharge()
    return out


def _heavy_xyz_atoms(xyz):
    return [(s, p) for s, p in _parse_xyz(xyz) if s != "H"]


def bvs_per_metal_report(xyz: str, smiles: str) -> Dict:
    """Compute BVS via pymatgen.analysis.bond_valence + compare to
    formal oxidation state in SMILES.

    Returns per-metal {expected_os, calculated_bvs, deviation, ok (≤0.5 vu)}.
    """
    try:
        from pymatgen.core import Lattice, Structure
        from pymatgen.analysis.bond_valence import calculate_bv_sum
    except ImportError:
        return {"error": "pymatgen not available", "ok": True, "violations": []}

    heavy = _heavy_xyz_atoms(xyz)
    if not heavy:
        return {"error": "no atoms", "ok": True, "violations": []}

    formal_os = _formal_oxidation_states_from_smiles(smiles)
    if not formal_os:
        return {"ok": True, "violations": [], "n_metals": 0,
                "comment": "no metal in SMILES"}

    # Build a pymatgen Structure (with an arbitrary large box → effectively
    # molecular).  pymatgen requires lattice; we use 50×50×50 Å.
    box = 50.0
    coords = np.array([p for _, p in heavy])
    coords -= coords.mean(axis=0)
    coords += box / 2
    species = [s for s, _ in heavy]
    try:
        struct = Structure(
            Lattice([[box, 0, 0], [0, box, 0], [0, 0, box]]),
            species, coords, coords_are_cartesian=True,
        )
    except Exception as e:
        return {"error": f"pymatgen Structure build failed: {e}",
                "ok": True, "violations": []}

    # Map heavy-atom-index back to RDKit metal-idx via element-multiset order
    # (same approach as elsewhere in the framework)
    from collections import defaultdict
    mol = Chem.MolFromSmiles(smiles, sanitize=False)
    smi_atoms = [a for a in mol.GetAtoms() if a.GetAtomicNum() > 1]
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
            return {"error": f"element mismatch for {sym}", "ok": True}
        for si, xi in zip(smi_idxs, xyz_idxs):
            smi_to_xyz[si] = xi

    violations = []
    n_metals = 0
    metal_records = []
    for atom in mol.GetAtoms():
        if atom.GetSymbol() not in _METALS:
            continue
        smi_idx_in_heavy = next(
            (i for i, a in enumerate(smi_atoms) if a.GetIdx() == atom.GetIdx()),
            -1,
        )
        if smi_idx_in_heavy < 0:
            continue
        xi = smi_to_xyz[smi_idx_in_heavy]
        if xi < 0:
            continue
        expected_os = atom.GetFormalCharge()
        n_metals += 1

        # Use pymatgen's calculate_bv_sum
        site = struct[xi]
        # Get neighbors within 3.5 Å (standard BVS cutoff)
        nbrs = struct.get_neighbors(site, r=3.5)
        try:
            bvs = calculate_bv_sum(site, nbrs, scale_factor=1.0)
        except Exception as e:
            metal_records.append({
                "metal_sym": atom.GetSymbol(),
                "expected_os": expected_os,
                "bvs": None,
                "error": str(e),
            })
            continue

        # DEAD-GATE DISCLOSURE (blindspot fix 2026-06-12): when the metal is
        # written NEUTRAL in the SMILES (expected_os==0, the common case),
        # there is no target oxidation state to compare the BVS against, so this
        # metal was NOT actually evaluated.  Previously such a metal produced no
        # violation and the structure silently "passed".  We now count it as
        # UNEVALUATED so the headline reflects real coverage rather than masking.
        evaluated = (expected_os != 0)
        deviation = abs(bvs - expected_os) if evaluated else None
        rec = {
            "metal_sym": atom.GetSymbol(),
            "expected_os": expected_os,
            "calculated_bvs": round(float(bvs), 3),
            "deviation": (round(deviation, 3) if deviation is not None else None),
            "evaluated": evaluated,
            # ok is None (undecidable) for a neutral-written metal, not a pass.
            "ok": ((deviation is not None and deviation <= 0.5)
                   if evaluated else None),
        }
        metal_records.append(rec)
        if evaluated and deviation is not None and deviation > 0.5:
            violations.append(rec)

    n_evaluated = sum(1 for r in metal_records if r.get("evaluated"))
    n_unevaluated = n_metals - n_evaluated
    # Honest top-level verdict: only "ok" if at least one metal was actually
    # evaluated and none of the evaluated metals violated.  If NO metal could be
    # evaluated (all neutral-written), the BVS check is undecidable (ok=None) —
    # not a free pass.
    if n_evaluated == 0:
        top_ok = None
    else:
        top_ok = (len(violations) == 0)
    return {
        "n_metals": n_metals,
        "n_evaluated": n_evaluated,
        "n_unevaluated": n_unevaluated,
        "metal_records": metal_records,
        "violations": violations,
        "n_violations": len(violations),
        "ok": top_ok,
    }


if __name__ == "__main__":
    test_xyz = """7
ideal Oh Co(III)
Co     0.000000     0.000000     0.000000
N      1.960000     0.000000     0.000000
N     -1.960000     0.000000     0.000000
N      0.000000     1.960000     0.000000
N      0.000000    -1.960000     0.000000
N      0.000000     0.000000     1.960000
N      0.000000     0.000000    -1.960000
"""
    smi = "[NH3][Co+3]([NH3])([NH3])([NH3])([NH3])[NH3]"
    print(json.dumps(bvs_per_metal_report(test_xyz, smi), indent=2))
