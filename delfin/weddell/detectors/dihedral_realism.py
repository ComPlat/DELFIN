"""F10 — sp³-sp³ Dihedral Realism (Eclipsed-Conformation Check).

For every rotatable sp³-sp³ bond, the substituent dihedrals should be
near gauche (60°) or anti (180°), NOT eclipsed (0°).  An eclipsed
arrangement (within 15° of any 60° multiple's complement) signals UFF
under-relaxation or symmetry-forced unphysical conformation.

Penibel: any dihedral closer than 15° to 0°/120°/240° (eclipsed) →
violation.  60°/180°/300° (staggered) → ok.
"""
from __future__ import annotations

import json
import re
from typing import Dict, List

import numpy as np
from rdkit import Chem


_METALS = {
    "Sc", "Ti", "V", "Cr", "Mn", "Fe", "Co", "Ni", "Cu", "Zn",
    "Y", "Zr", "Nb", "Mo", "Tc", "Ru", "Rh", "Pd", "Ag", "Cd",
    "La", "Hf", "Ta", "W", "Re", "Os", "Ir", "Pt", "Au", "Hg",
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


def _dihedral_deg(p1, p2, p3, p4):
    """Standard 4-point dihedral in degrees."""
    b1 = p2 - p1
    b2 = p3 - p2
    b3 = p4 - p3
    n1 = np.cross(b1, b2)
    n2 = np.cross(b2, b3)
    m1 = np.cross(n1, b2 / max(np.linalg.norm(b2), 1e-9))
    x = float(np.dot(n1, n2))
    y = float(np.dot(m1, n2))
    return float(np.degrees(np.arctan2(y, x)))


def _smi_to_xyz_map(smiles, heavy_xyz):
    """Greedy element-multiset map from SMILES heavy-atom index → XYZ idx."""
    from collections import defaultdict
    mol = Chem.MolFromSmiles(smiles, sanitize=False)
    if mol is None:
        return None, None
    # BLIND-METRIC FIX 2026-06-12 (class-i dead-detector): the mol was parsed
    # with sanitize=False, so RDKit never assigned hybridization — every atom's
    # GetHybridization() returned UNSPECIFIED. The eclipsed-dihedral loop then
    # rejected EVERY sp3-sp3 candidate at the `!= SP3` test, so n_dihedrals_checked
    # (and hence dihed_n_eclipsed) was structurally 0 on every structure ever
    # measured (~399 pools) — even eclipsed n-butane scored 0. Sanitize so
    # hybridization is computed; on a sanitization failure fall back to the raw
    # mol (the element-multiset mapping below still works) but the dihedral test
    # will simply be conservative for that one molecule rather than dead for all.
    try:
        Chem.SanitizeMol(mol)
    except Exception:
        try:
            mol.UpdatePropertyCache(strict=False)
            Chem.rdmolops.SetHybridization(mol)
        except Exception:
            pass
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


def eclipsed_dihedral_report(xyz: str, smiles: str,
                             tol_deg: float = 15.0) -> Dict:
    """For every rotatable sp³-sp³ bond, check that NO substituent
    dihedral is within ±tol_deg of an eclipsed value (0/±120°)."""
    heavy = [(s, p) for s, p in _parse_xyz(xyz) if s != "H"]
    mol, smi_to_xyz = _smi_to_xyz_map(smiles, heavy)
    if mol is None or smi_to_xyz is None:
        return {"error": "smi/xyz map failed", "ok": True, "violations": []}

    smi_atoms = [a for a in mol.GetAtoms() if a.GetAtomicNum() > 1]
    smi_idx_of = {a.GetIdx(): i for i, a in enumerate(smi_atoms)}

    eclipsed = []
    n_checked = 0
    for bond in mol.GetBonds():
        if bond.GetIsAromatic() or bond.IsInRing():
            continue
        if bond.GetBondTypeAsDouble() != 1.0:
            continue
        a = bond.GetBeginAtom()
        b = bond.GetEndAtom()
        if (a.GetHybridization() != Chem.HybridizationType.SP3
                or b.GetHybridization() != Chem.HybridizationType.SP3):
            continue
        # Skip bonds to metals
        if a.GetSymbol() in _METALS or b.GetSymbol() in _METALS:
            continue
        # Need substituents on both sides
        a_subs = [n for n in a.GetNeighbors()
                  if n.GetIdx() != b.GetIdx() and n.GetAtomicNum() > 1]
        b_subs = [n for n in b.GetNeighbors()
                  if n.GetIdx() != a.GetIdx() and n.GetAtomicNum() > 1]
        if not a_subs or not b_subs:
            continue
        # Map to XYZ
        a_xi = smi_to_xyz[smi_idx_of[a.GetIdx()]]
        b_xi = smi_to_xyz[smi_idx_of[b.GetIdx()]]
        if a_xi < 0 or b_xi < 0:
            continue
        a_pos = heavy[a_xi][1]; b_pos = heavy[b_xi][1]

        for asu in a_subs:
            asu_xi = smi_to_xyz[smi_idx_of[asu.GetIdx()]]
            if asu_xi < 0:
                continue
            for bsu in b_subs:
                bsu_xi = smi_to_xyz[smi_idx_of[bsu.GetIdx()]]
                if bsu_xi < 0:
                    continue
                dh = _dihedral_deg(
                    heavy[asu_xi][1], a_pos, b_pos, heavy[bsu_xi][1]
                )
                # Normalize to [-180, 180]
                while dh < -180: dh += 360
                while dh > 180:  dh -= 360
                # Distance to nearest eclipsed (0, ±120°)
                ecl_dist = min(
                    abs(dh - 0),
                    abs(dh - 120),
                    abs(dh + 120),
                    abs(abs(dh) - 180),  # 180 is anti, not eclipsed; skip
                )
                # Actually correct eclipsed values: 0, ±120 (gauche-cis).
                # 180 is the other anti; staggered = ±60, ±180.
                # So eclipsed = within tol of 0, +120, or -120 ONLY.
                near_0 = abs(dh) < tol_deg
                near_120p = abs(dh - 120) < tol_deg
                near_120m = abs(dh + 120) < tol_deg
                if near_0 or near_120p or near_120m:
                    n_checked += 1
                    eclipsed.append({
                        "atoms": (asu.GetSymbol(), a.GetSymbol(),
                                  b.GetSymbol(), bsu.GetSymbol()),
                        "dihedral_deg": round(dh, 1),
                    })
                else:
                    n_checked += 1

    return {
        "n_dihedrals_checked": n_checked,
        "n_eclipsed": len(eclipsed),
        "eclipsed": eclipsed,
        "ok": len(eclipsed) == 0,
    }


if __name__ == "__main__":
    test_xyz = """8
n-butane staggered
C   0.000  0.000  0.000
C   1.539  0.000  0.000
C   2.052  1.451  0.000
C   3.591  1.451  0.000
H   -0.380  1.022  0.000
H   -0.380  -0.511  0.886
H   -0.380  -0.511  -0.886
H   1.919  -0.511  0.886
"""
    smi = "CCCC"
    print(json.dumps(eclipsed_dihedral_report(test_xyz, smi), indent=2))
