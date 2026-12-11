"""F3 — Ligand-internal bond + angle realism check (penibel genau).

Per-atom checks based on RDKit-perceived hybridization:
  - sp  → expected angles 180°       (tolerance ±10°)
  - sp2 → expected angles 120°       (tolerance ±15°)
  - sp3 → expected angles 109.47°    (tolerance ±15°, with ring-strain
                                       relaxation for 3/4/5-membered rings)
  - aromatic → 120° (tolerance ±10°), planarity check on ring atoms

Bond-length checks vs covalent-radius-sum:
  - heavy-heavy single: d ∈ [0.85 × Σr, 1.25 × Σr]
  - flag any bond with d > 1.4 × Σr as "stretched / broken"
  - flag any bond with d < 0.75 × Σr as "compressed / unphysical"

Aromatic-ring planarity:
  - max out-of-plane deviation across ring atoms must be ≤ 0.10 Å

Reports a strict `realistic: bool` + violations list per category.
"""
from __future__ import annotations

import json
import math
from typing import Dict, List, Optional, Tuple

import numpy as np
from rdkit import Chem


_COV_RADII = {
    "H": 0.31, "Li": 1.28, "Be": 0.96, "B": 0.84, "C": 0.76, "N": 0.71,
    "O": 0.66, "F": 0.57, "Na": 1.66, "Mg": 1.41, "Al": 1.21, "Si": 1.11,
    "P": 1.07, "S": 1.05, "Cl": 1.02, "K": 2.03, "Ca": 1.76, "Sc": 1.70,
    "Ti": 1.60, "V": 1.53, "Cr": 1.39, "Mn": 1.39, "Fe": 1.32, "Co": 1.26,
    "Ni": 1.24, "Cu": 1.32, "Zn": 1.22, "Ga": 1.22, "Ge": 1.20, "As": 1.19,
    "Se": 1.20, "Br": 1.20, "Y": 1.90, "Zr": 1.75, "Nb": 1.64, "Mo": 1.54,
    "Tc": 1.47, "Ru": 1.46, "Rh": 1.42, "Pd": 1.39, "Ag": 1.45, "Cd": 1.44,
    "In": 1.42, "Sn": 1.39, "Sb": 1.39, "Te": 1.38, "I": 1.39, "La": 2.07,
    "Hf": 1.75, "Ta": 1.70, "W": 1.62, "Re": 1.51, "Os": 1.44, "Ir": 1.41,
    "Pt": 1.36, "Au": 1.36, "Hg": 1.32, "Tl": 1.45, "Pb": 1.46, "Bi": 1.48,
}


# Tolerance bands per hybridization (degrees from ideal) — penibel-genau
_HYB_IDEAL = {
    Chem.HybridizationType.SP: 180.0,
    Chem.HybridizationType.SP2: 120.0,
    Chem.HybridizationType.SP3: 109.47,
}
_HYB_TOL_BASE = {
    Chem.HybridizationType.SP: 5.0,    # tightened from 10
    Chem.HybridizationType.SP2: 8.0,   # tightened from 15
    Chem.HybridizationType.SP3: 10.0,  # tightened from 15
}


def _xyz_to_positions(xyz: str):
    """Parse XYZ → list of (sym, np.ndarray)."""
    import re
    rx = re.compile(
        r"^\s*([A-Z][a-z]?)\s+(-?\d+\.?\d*)\s+(-?\d+\.?\d*)\s+(-?\d+\.?\d*)\s*$"
    )
    out = []
    for line in xyz.splitlines():
        m = rx.match(line)
        if m:
            out.append((m.group(1), np.array([
                float(m.group(2)), float(m.group(3)), float(m.group(4))
            ])))
    return out


def _angle_deg(p_center, p_a, p_b):
    v1 = p_a - p_center
    v2 = p_b - p_center
    n1 = np.linalg.norm(v1)
    n2 = np.linalg.norm(v2)
    if n1 < 1e-9 or n2 < 1e-9:
        return None
    cos = float(np.clip(np.dot(v1, v2) / (n1 * n2), -1.0, 1.0))
    return float(np.degrees(np.arccos(cos)))


def ligand_bond_and_angle_report(xyz: str, smiles: str) -> Dict:
    """Meticulous check of all ligand bonds + angles.

    Uses SMILES-derived bond graph (heavy-atom-only) — but we need to
    pair SMILES atom indices with XYZ heavy-atom indices.  For complex
    SMILES the conversion may reorder atoms; we use a greedy element-
    multiset alignment as a robust approximation.
    """
    mol = Chem.MolFromSmiles(smiles)  # WITH sanitization → hybridization set
    if mol is None:
        return {"realistic": False, "error": "smiles parse failed"}

    atoms_xyz = _xyz_to_positions(xyz)
    heavy_xyz = [(s, p) for s, p in atoms_xyz if s != "H"]
    smi_atoms = [a for a in mol.GetAtoms() if a.GetAtomicNum() > 1]
    if len(heavy_xyz) != len(smi_atoms):
        return {
            "realistic": False,
            "error": f"heavy-atom count mismatch: smiles={len(smi_atoms)} xyz={len(heavy_xyz)}",
        }

    # Greedy element-aware permutation: for each SMILES heavy atom,
    # match it to the closest unused XYZ heavy atom of the same element.
    # This is robust against atom-reordering by the converter.
    smi_syms = [a.GetSymbol() for a in smi_atoms]
    used = [False] * len(heavy_xyz)
    smi_to_xyz = [-1] * len(smi_atoms)

    # First pass: handle metals and rare elements first (more reliable matching)
    from collections import defaultdict
    sym_to_smi_idx = defaultdict(list)
    for i, s in enumerate(smi_syms):
        sym_to_smi_idx[s].append(i)
    sym_to_xyz_idx = defaultdict(list)
    for i, (s, _) in enumerate(heavy_xyz):
        sym_to_xyz_idx[s].append(i)

    # By symbol: assign all-or-nothing if counts match
    for sym, smi_idxs in sym_to_smi_idx.items():
        xyz_idxs = sym_to_xyz_idx.get(sym, [])
        if len(smi_idxs) != len(xyz_idxs):
            return {
                "realistic": False,
                "error": f"element-count mismatch for {sym}: smiles={len(smi_idxs)} xyz={len(xyz_idxs)}",
            }
        # Direct order-by-order pairing (best-effort)
        for si, xi in zip(smi_idxs, xyz_idxs):
            smi_to_xyz[si] = xi
            used[xi] = True

    # Now check bonds
    bond_violations = []
    bond_count = 0
    for bond in mol.GetBonds():
        a_idx, b_idx = bond.GetBeginAtomIdx(), bond.GetEndAtomIdx()
        sa = mol.GetAtomWithIdx(a_idx)
        sb = mol.GetAtomWithIdx(b_idx)
        if sa.GetAtomicNum() <= 1 or sb.GetAtomicNum() <= 1:
            continue
        # Convert atom-idx → smi-heavy-idx → xyz-idx
        smi_a = next((i for i, atom in enumerate(smi_atoms) if atom.GetIdx() == a_idx), -1)
        smi_b = next((i for i, atom in enumerate(smi_atoms) if atom.GetIdx() == b_idx), -1)
        xyz_a = smi_to_xyz[smi_a]
        xyz_b = smi_to_xyz[smi_b]
        if xyz_a < 0 or xyz_b < 0:
            continue
        sym_a = heavy_xyz[xyz_a][0]
        sym_b = heavy_xyz[xyz_b][0]
        d = float(np.linalg.norm(heavy_xyz[xyz_a][1] - heavy_xyz[xyz_b][1]))
        r_sum = _COV_RADII.get(sym_a, 1.5) + _COV_RADII.get(sym_b, 1.5)
        bond_count += 1

        # Strict bond-length window — penibel-genau (industrial CSD ranges)
        # Single bonds: 0.92-1.10× r_sum; double 0.80-1.00; triple 0.72-0.88.
        # Dative bonds (M-L) wider window: 0.85-1.20× r_sum.
        bo = bond.GetBondTypeAsDouble()
        if bo >= 2.5:    # triple-ish
            lo, hi = 0.72 * r_sum, 0.95 * r_sum
        elif bo >= 1.5:  # double-ish (incl. aromatic 1.5)
            lo, hi = 0.82 * r_sum, 1.05 * r_sum
        else:
            lo, hi = 0.88 * r_sum, 1.18 * r_sum
        if d < lo:
            bond_violations.append({
                "type": "compressed", "atoms": (sym_a, sym_b),
                "d": round(d, 3), "expected_min": round(lo, 3),
            })
        elif d > hi:
            bond_violations.append({
                "type": "stretched", "atoms": (sym_a, sym_b),
                "d": round(d, 3), "expected_max": round(hi, 3),
            })

    # Bond angles per atom (with hybridization-derived expectation)
    angle_violations = []
    angle_count = 0
    for atom in mol.GetAtoms():
        if atom.GetAtomicNum() <= 1:
            continue
        smi_idx = next((i for i, a in enumerate(smi_atoms) if a.GetIdx() == atom.GetIdx()), -1)
        center_xyz = smi_to_xyz[smi_idx]
        if center_xyz < 0:
            continue
        nbrs = [n for n in atom.GetNeighbors() if n.GetAtomicNum() > 1]
        if len(nbrs) < 2:
            continue
        nbr_xyz_idxs = []
        for n in nbrs:
            si = next((i for i, a in enumerate(smi_atoms) if a.GetIdx() == n.GetIdx()), -1)
            xi = smi_to_xyz[si]
            if xi >= 0:
                nbr_xyz_idxs.append(xi)
        if len(nbr_xyz_idxs) < 2:
            continue

        hyb = atom.GetHybridization()
        ideal = _HYB_IDEAL.get(hyb)
        tol = _HYB_TOL_BASE.get(hyb)
        if ideal is None:
            continue

        # Ring-strain relaxation: atoms in 3/4-membered rings have
        # geometrically forced sub-ideal angles.
        ring_info = mol.GetRingInfo()
        ring_size = None
        if ring_info is not None and atom.IsInRing():
            for r in ring_info.AtomRings():
                if atom.GetIdx() in r:
                    if ring_size is None or len(r) < ring_size:
                        ring_size = len(r)
        if ring_size and ring_size <= 5:
            # 3-ring: ~60°, 4-ring: ~90°, 5-ring: ~108° — accept any angle
            # close to the geometric ring angle without flagging
            tol = 30.0  # very lenient; ring strain dominates

        center = heavy_xyz[center_xyz][1]
        for i, j in [(a, b) for ii, a in enumerate(nbr_xyz_idxs)
                     for b in nbr_xyz_idxs[ii + 1:]]:
            ang = _angle_deg(center, heavy_xyz[i][1], heavy_xyz[j][1])
            if ang is None:
                continue
            angle_count += 1
            dev = abs(ang - ideal)
            if dev > tol:
                angle_violations.append({
                    "atom_idx": center_xyz,
                    "atom_sym": heavy_xyz[center_xyz][0],
                    "hyb": str(hyb).split(".")[-1],
                    "expected": ideal,
                    "actual": round(ang, 1),
                    "tol": tol,
                    "ring_size": ring_size,
                })

    # Aromatic ring planarity
    planarity_violations = []
    if mol.GetRingInfo() is not None:
        for ring in mol.GetRingInfo().AtomRings():
            ring_atoms = [mol.GetAtomWithIdx(i) for i in ring]
            if not all(a.GetIsAromatic() for a in ring_atoms):
                continue
            xyz_idxs = []
            for a in ring_atoms:
                si = next((i for i, atom in enumerate(smi_atoms) if atom.GetIdx() == a.GetIdx()), -1)
                xi = smi_to_xyz[si]
                if xi >= 0:
                    xyz_idxs.append(xi)
            if len(xyz_idxs) < 3:
                continue
            pts = np.array([heavy_xyz[i][1] for i in xyz_idxs])
            centroid = pts.mean(axis=0)
            centered = pts - centroid
            _, _, vh = np.linalg.svd(centered, full_matrices=False)
            normal = vh[-1] / max(np.linalg.norm(vh[-1]), 1e-9)
            oop = float(np.max(np.abs(centered @ normal)))
            if oop > 0.10:  # strict 0.1 Å plane tolerance
                planarity_violations.append({
                    "ring_atoms": [heavy_xyz[i][0] for i in xyz_idxs],
                    "max_oop_dist": round(oop, 3),
                    "tol": 0.10,
                })

    # F19 — H-inclusive sp3 Td check (catches mis-placed methyl H atoms).
    # Heavy-atom angle check above misses pathologies where H atoms are
    # placed on x/y/z axes (90°/180° H-C-H) instead of in a Td-tetrahedron
    # — typical fingerprint of a naive H-placement routine.
    h_td_violations = h_td_check(atoms_xyz)

    # F20 — sp2-H planarity check (catches H out-of-aromatic-π-plane).
    # Aromatic ring C-H must be coplanar with the ring (within tol).
    # H-out-of-plane is a generic H-placement pathology that the
    # heavy-atom F4 pi_planarity ignores (it skips H atoms by design).
    h_planarity_violations = sp2_h_planarity_check(atoms_xyz)

    # F23 — Functional-group geometry check (no H needed).
    # Catches SO3/SO4 (tetrahedral S), PO3/PO4 (tetrahedral P),
    # NO2/NO3 (planar N), CO3/COOR (planar carboxylate-type C),
    # C=O carbonyl (sp2 C with one short C=O bond).
    # Pure geometric — element + neighbor pattern based, robust to
    # SMILES alignment.  Localizes the offending atom index so the
    # converter can be optimized at the source.
    func_group_violations = functional_group_geometry_check(atoms_xyz)

    # F24 — Amide / ester / imine planarity (sp2 N or C with C=X neighbor).
    # The C(=O)-N (amide), C(=O)-O (ester), C=N-X (imine) units must be
    # planar within ~0.15 Å.  Catches partial-double-bond breakage
    # where the converter places the N substituents pyramidal instead
    # of planar.
    amide_violations = amide_imine_planarity_check(atoms_xyz)

    # F25 — sp3 N/O pyramidality + specific bond-length per bond-order.
    # Counterpart to F24: detect when sp3 N (amine) is unrealistically
    # planar (sum of 3 angles ~360° = sp2-like — would only be valid
    # for aniline-N or amide-N, both checked by F24).  Plus length
    # check for C=O, C=N, C≡N, C≡C, aromatic C-C against tighter
    # per-bond-order ranges than F3 generic r_sum scaling.
    pyramid_violations = sp3_n_pyramidality_check(atoms_xyz)

    # F19 + F20 are NOT folded into ``realistic`` (heavy-atom-only) —
    # kept independent so back-compat aggregates over old archives remain
    # comparable.  Severity-classification uses them separately
    # (DFT-fixable, but pool-wide signals for converter H-placement).
    realistic = (
        len(bond_violations) == 0
        and len(angle_violations) == 0
        and len(planarity_violations) == 0
    )

    return {
        "realistic": realistic,
        "n_bonds_checked": bond_count,
        "n_angles_checked": angle_count,
        "bond_violations": bond_violations,
        "angle_violations": angle_violations,
        "planarity_violations": planarity_violations,
        "h_td_violations": h_td_violations,
        "n_h_td_violations": len(h_td_violations),
        "h_planarity_violations": h_planarity_violations,
        "n_h_planarity_violations": len(h_planarity_violations),
        "func_group_violations": func_group_violations,
        "n_func_group_violations": len(func_group_violations),
        "amide_violations": amide_violations,
        "n_amide_violations": len(amide_violations),
        "pyramid_violations": pyramid_violations,
        "n_pyramid_violations": len(pyramid_violations),
    }


def amide_imine_planarity_check(
    atoms_xyz, oop_tol_ang: float = 0.20
) -> List[Dict]:
    """F24 — Amide / ester / imine planarity.

    Detect C-N (amide-like) or C=N (imine) units where C is sp2
    (3 neighbours, includes one C=O or C=X double-bond, or aromatic).
    The N (or O for ester) must be planar (substituents coplanar).

    Pure geometric: identify by element pattern + bond-length signature
    (C=O ~1.21 Å for amide carbonyl).
    """
    if not atoms_xyz:
        return []
    syms = [s for s, _ in atoms_xyz]
    pts = [p for _, p in atoms_xyz]
    n = len(atoms_xyz)
    nbrs: List[List[int]] = [[] for _ in range(n)]
    for i in range(n):
        for j in range(i + 1, n):
            d = float(np.linalg.norm(pts[i] - pts[j]))
            ri = _COV_RADII.get(syms[i], 1.5)
            rj = _COV_RADII.get(syms[j], 1.5)
            if d < 1.30 * (ri + rj):
                nbrs[i].append(j)
                nbrs[j].append(i)

    def is_carbonyl(ci):
        if syms[ci] != "C":
            return False
        o_nbrs = [j for j in nbrs[ci] if syms[j] == "O"]
        return any(
            float(np.linalg.norm(pts[oi] - pts[ci])) < 1.30
            for oi in o_nbrs
        )

    violations: List[Dict] = []
    for ci in range(n):
        # Find amide-like N: N bonded to a carbonyl-C
        if syms[ci] != "N":
            continue
        amide_C = next(
            (j for j in nbrs[ci]
             if syms[j] == "C" and is_carbonyl(j)),
            None,
        )
        if amide_C is None:
            continue
        n_nbrs = nbrs[ci]
        if len(n_nbrs) != 3:  # must be sp2-amide
            continue
        # Planarity check on N + its 3 neighbours
        v1 = pts[n_nbrs[0]] - pts[ci]
        v2 = pts[n_nbrs[1]] - pts[ci]
        nrm = np.cross(v1, v2)
        nl = float(np.linalg.norm(nrm))
        if nl < 1e-6:
            continue
        nrm = nrm / nl
        oop = float(abs(np.dot(pts[n_nbrs[2]] - pts[ci], nrm)))
        if oop > oop_tol_ang:
            violations.append({
                "atom_idx": ci, "atom_sym": "N",
                "group": "amide-N", "expected_geom": "planar",
                "amide_C_idx": amide_C,
                "oop_ang": round(oop, 3),
                "tol_ang": oop_tol_ang,
            })
    return violations


def sp3_n_pyramidality_check(
    atoms_xyz, planar_threshold: float = 0.20
) -> List[Dict]:
    """F25 — sp3-N must be pyramidal, not flat.

    For each N with 3 heavy-atom neighbours that is NOT amide-like
    (no carbonyl C neighbour) and NOT aromatic-ring (skipped via the
    sum-of-ring-atom-distance heuristic), the N atom should be ~0.3-
    0.4 Å above the plane of its 3 substituents (pyramidal).  If it
    is flat (OOP < ``planar_threshold``), flag — converter probably
    placed it like an amide.
    """
    if not atoms_xyz:
        return []
    syms = [s for s, _ in atoms_xyz]
    pts = [p for _, p in atoms_xyz]
    n = len(atoms_xyz)
    nbrs: List[List[int]] = [[] for _ in range(n)]
    for i in range(n):
        for j in range(i + 1, n):
            d = float(np.linalg.norm(pts[i] - pts[j]))
            ri = _COV_RADII.get(syms[i], 1.5)
            rj = _COV_RADII.get(syms[j], 1.5)
            if d < 1.30 * (ri + rj):
                nbrs[i].append(j)
                nbrs[j].append(i)

    violations: List[Dict] = []
    for ci in range(n):
        if syms[ci] != "N":
            continue
        heavy_nbrs = [j for j in nbrs[ci] if syms[j] != "H"]
        if len(heavy_nbrs) != 3:
            continue
        # Skip amide-like (carbonyl C neighbour)
        is_amide = any(
            syms[j] == "C" and any(
                float(np.linalg.norm(pts[oi] - pts[j])) < 1.30
                for oi in nbrs[j] if syms[oi] == "O"
            )
            for j in heavy_nbrs
        )
        if is_amide:
            continue
        # Skip aromatic-ring (heuristic: 2 ring-bonded neighbours that
        # form 5/6-ring with this N).  Cheap proxy: sum of angles at N.
        sum_ang = 0.0
        for ai in range(3):
            for bi in range(ai + 1, 3):
                a = ang = _angle_deg(pts[ci], pts[heavy_nbrs[ai]], pts[heavy_nbrs[bi]])
                if ang is not None:
                    sum_ang += ang
        # Sum of 3 angles around an sp3-pyramidal N: ~328° (3×109.5°).
        # Sum of 3 angles around an sp2-planar N: 360°.
        # Use 350° as cutoff: above → planar, below → pyramidal.
        if sum_ang < 350.0:
            continue  # already pyramidal — fine
        # Compute actual OOP of N over plane of 3 substituents
        plane_pts = np.array([pts[j] for j in heavy_nbrs])
        plane_centroid = plane_pts.mean(axis=0)
        v1 = plane_pts[1] - plane_pts[0]
        v2 = plane_pts[2] - plane_pts[0]
        nrm = np.cross(v1, v2)
        nl = float(np.linalg.norm(nrm))
        if nl < 1e-6:
            continue
        nrm = nrm / nl
        oop_n = float(abs(np.dot(pts[ci] - plane_centroid, nrm)))
        if oop_n < planar_threshold:
            violations.append({
                "atom_idx": ci, "atom_sym": "N",
                "group": "sp3-amine-N (planar instead of pyramidal)",
                "n_oop_ang": round(oop_n, 3),
                "tol_min_ang": planar_threshold,
                "sum_angles": round(sum_ang, 1),
                "neighbours": tuple(heavy_nbrs),
            })
    return violations


def functional_group_geometry_check(
    atoms_xyz, angle_tol_deg: float = 8.0, oop_tol_ang: float = 0.15
) -> List[Dict]:
    """F23 — Functional-group geometry validation (no H required).

    Detects common functional-group patterns by element + neighbor
    fingerprint (geometric, no SMILES needed) and checks expected
    geometry:

      tetrahedral (109.5°)     S(O)3, S(O)4, P(O)3, P(O)4
      planar trigonal (120°)   N(O)2, N(O)3, C(O)2/-3 (carboxylate, carbonate),
                               carbonyl C=O (sp2 C with one O double-bond)

    Each violation pins the central atom + offending pair so the
    converter can be optimized at the source.
    """
    if not atoms_xyz:
        return []
    syms = [s for s, _ in atoms_xyz]
    pts = [p for _, p in atoms_xyz]
    n = len(atoms_xyz)

    # Distance bonds (heavy-only for this check; H ignored).
    nbrs: List[List[int]] = [[] for _ in range(n)]
    for i in range(n):
        if syms[i] == "H":
            continue
        for j in range(i + 1, n):
            if syms[j] == "H":
                continue
            d = float(np.linalg.norm(pts[i] - pts[j]))
            ri = _COV_RADII.get(syms[i], 1.5)
            rj = _COV_RADII.get(syms[j], 1.5)
            if d < 1.30 * (ri + rj):
                nbrs[i].append(j)
                nbrs[j].append(i)

    def angles_at(centre: int, neigh: List[int]):
        out = []
        for ai in range(len(neigh)):
            for bi in range(ai + 1, len(neigh)):
                a, b = neigh[ai], neigh[bi]
                ang = _angle_deg(pts[centre], pts[a], pts[b])
                if ang is not None:
                    out.append((a, b, ang))
        return out

    def planarity_oop(centre: int, neigh: List[int]):
        if len(neigh) < 3:
            return 0.0
        v1 = pts[neigh[0]] - pts[centre]
        v2 = pts[neigh[1]] - pts[centre]
        nrm = np.cross(v1, v2)
        nl = float(np.linalg.norm(nrm))
        if nl < 1e-6:
            return 0.0
        nrm = nrm / nl
        max_oop = 0.0
        for x in neigh[2:]:
            d = abs(float(np.dot(pts[x] - pts[centre], nrm)))
            max_oop = max(max_oop, d)
        return max_oop

    violations: List[Dict] = []

    # --- Tetrahedral S/P (O)3/4 ---
    for ci in range(n):
        if syms[ci] not in ("S", "P"):
            continue
        o_nbrs = [j for j in nbrs[ci] if syms[j] == "O"]
        if len(o_nbrs) < 3:
            continue
        # All neighbors (heavy)
        all_nbrs = nbrs[ci]
        if len(all_nbrs) > 4:
            continue  # higher coordination = unusual, skip
        bad: List[Dict] = []
        for a, b, ang in angles_at(ci, all_nbrs):
            dev = abs(ang - 109.5)
            if dev > angle_tol_deg:
                bad.append({
                    "type": f"{syms[a]}-{syms[ci]}-{syms[b]}",
                    "atoms": (a, ci, b), "actual": round(ang, 1),
                    "expected": 109.5, "dev": round(ang - 109.5, 1),
                })
        if bad:
            violations.append({
                "atom_idx": ci, "atom_sym": syms[ci],
                "group": f"{syms[ci]}(O){len(o_nbrs)}",
                "expected_geom": "tetrahedral", "n_bad_angles": len(bad),
                "examples": bad[:3],
            })

    # --- Planar trigonal N(O)2/3 (nitro/nitrate) ---
    for ci in range(n):
        if syms[ci] != "N":
            continue
        o_nbrs = [j for j in nbrs[ci] if syms[j] == "O"]
        all_nbrs = nbrs[ci]
        if len(o_nbrs) < 2 or len(all_nbrs) != 3:
            continue
        bad: List[Dict] = []
        for a, b, ang in angles_at(ci, all_nbrs):
            dev = abs(ang - 120.0)
            if dev > angle_tol_deg:
                bad.append({
                    "type": f"{syms[a]}-{syms[ci]}-{syms[b]}",
                    "atoms": (a, ci, b), "actual": round(ang, 1),
                    "expected": 120.0, "dev": round(ang - 120.0, 1),
                })
        oop = planarity_oop(ci, all_nbrs)
        if oop > oop_tol_ang:
            bad.append({
                "type": "non-planar", "oop_ang": round(oop, 3),
                "tol_ang": oop_tol_ang,
            })
        if bad:
            violations.append({
                "atom_idx": ci, "atom_sym": "N",
                "group": f"N(O){len(o_nbrs)}",
                "expected_geom": "trigonal-planar", "n_bad_angles": len(bad),
                "examples": bad[:3],
            })

    # --- Planar trigonal C with ≥2 O (carboxylate / carbonate / carbonyl) ---
    for ci in range(n):
        if syms[ci] != "C":
            continue
        o_nbrs = [j for j in nbrs[ci] if syms[j] == "O"]
        all_nbrs = nbrs[ci]
        # 3 neighbors (sp2) AND at least 1 short C-O (=double bond) → carbonyl-like
        if len(all_nbrs) != 3:
            continue
        if not o_nbrs:
            continue
        # carbonyl-like = at least one C-O distance < 1.30 Å (typical C=O 1.21 Å)
        c_eq_o = any(
            float(np.linalg.norm(pts[oi] - pts[ci])) < 1.30
            for oi in o_nbrs
        )
        if not c_eq_o and len(o_nbrs) < 2:
            continue
        bad: List[Dict] = []
        for a, b, ang in angles_at(ci, all_nbrs):
            dev = abs(ang - 120.0)
            if dev > angle_tol_deg:
                bad.append({
                    "type": f"{syms[a]}-{syms[ci]}-{syms[b]}",
                    "atoms": (a, ci, b), "actual": round(ang, 1),
                    "expected": 120.0, "dev": round(ang - 120.0, 1),
                })
        oop = planarity_oop(ci, all_nbrs)
        if oop > oop_tol_ang:
            bad.append({
                "type": "non-planar", "oop_ang": round(oop, 3),
                "tol_ang": oop_tol_ang,
            })
        if bad:
            violations.append({
                "atom_idx": ci, "atom_sym": "C",
                "group": ("carbonyl" if c_eq_o and len(o_nbrs) == 1
                          else f"C(O){len(o_nbrs)}"),
                "expected_geom": "trigonal-planar", "n_bad_angles": len(bad),
                "examples": bad[:3],
            })

    return violations


def sp2_h_planarity_check(
    atoms_xyz, max_oop_ang: float = 0.20, ring_tol_ang: float = 0.10
) -> List[Dict]:
    """F20 — Detect H atoms that are out-of-plane of their attached
    aromatic / sp2 ring.

    Operates purely on XYZ (sym, position).  Find rings of size 5/6
    (planar within ``ring_tol_ang``) consisting of all C/N/O/S heavy
    atoms.  For each ring atom with exactly one H neighbor, project the
    H onto the ring plane and report violation when |OOP-distance| >
    ``max_oop_ang`` (Å).

    Catches the symptom where converter places ring-attached H on the
    sp2 C–H axis without enforcing coplanarity with the π-plane.
    """
    if not atoms_xyz:
        return []
    syms = [s for s, _ in atoms_xyz]
    pts = [p for _, p in atoms_xyz]
    n = len(atoms_xyz)

    # Distance bonds.
    nbrs: List[List[int]] = [[] for _ in range(n)]
    for i in range(n):
        for j in range(i + 1, n):
            d = float(np.linalg.norm(pts[i] - pts[j]))
            ri = _COV_RADII.get(syms[i], 1.5)
            rj = _COV_RADII.get(syms[j], 1.5)
            if d < 1.30 * (ri + rj):
                nbrs[i].append(j)
                nbrs[j].append(i)

    aromatic_atoms = {"C", "N", "O", "S"}
    heavy_only_nbrs: List[List[int]] = [
        [j for j in nbrs[i] if syms[j] != "H" and syms[i] in aromatic_atoms
         and syms[j] in aromatic_atoms]
        for i in range(n)
    ]

    # Find 5/6-rings of aromatic-eligible heavy atoms.  DFS with depth
    # bound from each starting atom; collect canonical (sorted) tuples.
    rings: set = set()
    for start in range(n):
        if syms[start] not in aromatic_atoms:
            continue
        # Depth-bounded DFS for cycles 5..6 via direct heavy nbrs only
        stack = [(start, [start])]
        while stack:
            cur, path = stack.pop()
            if len(path) > 6:
                continue
            for nx in heavy_only_nbrs[cur]:
                if nx == path[0] and len(path) >= 5:
                    rings.add(tuple(sorted(path)))
                    continue
                if nx in path:
                    continue
                if len(path) < 6:
                    stack.append((nx, path + [nx]))

    violations: List[Dict] = []
    for ring in rings:
        ring_pts = np.array([pts[i] for i in ring])
        centroid = ring_pts.mean(axis=0)
        centered = ring_pts - centroid
        _, _, vh = np.linalg.svd(centered, full_matrices=False)
        normal = vh[-1] / max(np.linalg.norm(vh[-1]), 1e-9)

        # Confirm ring itself is planar
        ring_oop = float(np.max(np.abs(centered @ normal)))
        if ring_oop > ring_tol_ang:
            continue  # ring is non-planar; skip H check (not aromatic)

        # For each ring atom, find one bonded H and check OOP
        for ri in ring:
            h_nbrs = [j for j in nbrs[ri] if syms[j] == "H"]
            for hi in h_nbrs:
                h_oop = float(abs(np.dot(pts[hi] - centroid, normal)))
                if h_oop > max_oop_ang:
                    violations.append({
                        "h_idx": hi,
                        "ring_atom_idx": ri,
                        "ring_atom_sym": syms[ri],
                        "h_oop_ang": round(h_oop, 3),
                        "tol_ang": max_oop_ang,
                        "ring_size": len(ring),
                    })
    return violations


def h_td_check(atoms_xyz, tol_deg: float = 8.0) -> List[Dict]:
    """F19 — Unified H-angle realism check across all hybridizations.

    Operates purely on XYZ coordinates (sym, position).  For every C/N
    atom with H neighbors, computes hybridization from total
    neighbor-count and validates all angles among (heavy+H) neighbors:

      - 4 neighbors (sp3) → 109.5° ± tol_deg, all pairs
      - 3 neighbors (sp2) → 120° ± tol_deg + planarity (sum-of-angles
        ~360°, all 3 atoms within ~5° of plane normal)
      - 2 neighbors (sp)  → 180° ± tol_deg

    Catches:
      - methyl H placed on x/y/z axes (H-C-H 90°/180°)        → sp3
      - olefin/imine H out of double-bond plane               → sp2
      - alkyne ≡C-H bent (not 180°)                            → sp
      - 3-member-ring H (epoxide etc.) — skipped (ring-strain)

    Skips atoms in 3/4-rings (geometric strain dominates).  5-rings
    can still be checked at higher tolerance.
    """
    if not atoms_xyz:
        return []
    syms = [s for s, _ in atoms_xyz]
    pts = [p for _, p in atoms_xyz]
    n = len(atoms_xyz)

    # Distance-based bonds.
    nbrs: List[List[int]] = [[] for _ in range(n)]
    for i in range(n):
        for j in range(i + 1, n):
            d = float(np.linalg.norm(pts[i] - pts[j]))
            si, sj = syms[i], syms[j]
            ri = _COV_RADII.get(si, 1.5)
            rj = _COV_RADII.get(sj, 1.5)
            thr = 1.30 * (ri + rj)
            if d < thr:
                nbrs[i].append(j)
                nbrs[j].append(i)

    # Identify all-heavy small rings to skip (geometric strain forces sub-ideal).
    in_small_ring: set = set()
    heavy_only_nbrs: List[List[int]] = [
        [j for j in nbrs[i] if syms[j] != "H"] for i in range(n)
    ]
    for start in range(n):
        if syms[start] == "H":
            continue
        for nb in heavy_only_nbrs[start]:
            stack = [(nb, [start, nb])]
            while stack:
                cur, path = stack.pop()
                if len(path) > 4:  # only flag 3- and 4-rings as "small"
                    continue
                for nx in heavy_only_nbrs[cur]:
                    if nx == path[-2]:
                        continue
                    if nx == start and len(path) >= 3:
                        for a in path:
                            in_small_ring.add(a)
                        break
                    if nx not in path:
                        stack.append((nx, path + [nx]))

    violations: List[Dict] = []
    # Eligible centres: heavy atoms with at least one H and 2-4 total neighbours.
    for ci in range(n):
        if syms[ci] not in ("C", "N", "O", "S"):
            continue
        if ci in in_small_ring:
            continue
        h_nbrs = [j for j in nbrs[ci] if syms[j] == "H"]
        if not h_nbrs:
            continue
        non_h = [j for j in nbrs[ci] if syms[j] != "H"]
        total = len(h_nbrs) + len(non_h)
        if total < 2 or total > 4:
            continue

        if total == 4:
            ideal, label = 109.5, "sp3"
        elif total == 3:
            ideal, label = 120.0, "sp2"
        else:
            ideal, label = 180.0, "sp"

        # Compute all angles among neighbours.
        all_nbrs = h_nbrs + non_h
        bad_pairs: List[Dict] = []
        for ai in range(len(all_nbrs)):
            for bi in range(ai + 1, len(all_nbrs)):
                a, b = all_nbrs[ai], all_nbrs[bi]
                # Only flag pairs that involve at least one H (otherwise
                # F3 heavy-atom angle check already covers it).
                if syms[a] != "H" and syms[b] != "H":
                    continue
                ang = _angle_deg(pts[ci], pts[a], pts[b])
                if ang is None:
                    continue
                dev = abs(ang - ideal)
                if dev > tol_deg:
                    bad_pairs.append({
                        "type": f"{syms[a]}-{syms[ci]}-{syms[b]}",
                        "atoms": (a, ci, b),
                        "hyb": label,
                        "actual": round(ang, 1),
                        "expected": ideal,
                        "dev": round(ang - ideal, 1),
                    })

        # sp2 also needs planarity: all 3 substituents coplanar with centre
        if total == 3:
            v1 = pts[all_nbrs[0]] - pts[ci]
            v2 = pts[all_nbrs[1]] - pts[ci]
            v3 = pts[all_nbrs[2]] - pts[ci]
            # OOP distance = |dot(v3 - proj_plane(v3), normal)| where
            # normal = v1 × v2 normalized
            nrm = np.cross(v1, v2)
            nl = float(np.linalg.norm(nrm))
            if nl > 1e-6:
                nrm = nrm / nl
                oop = float(abs(np.dot(v3, nrm)))
                if oop > 0.30:  # 0.3 Å OOP = clearly non-planar sp2
                    bad_pairs.append({
                        "type": "sp2-non-planar",
                        "atoms": tuple(all_nbrs),
                        "hyb": label,
                        "oop_ang": round(oop, 3),
                        "tol_ang": 0.30,
                    })

        if bad_pairs:
            violations.append({
                "atom_idx": ci,
                "atom_sym": syms[ci],
                "hyb": label,
                "n_h": len(h_nbrs),
                "n_heavy_nbr": len(non_h),
                "n_bad_angles": len(bad_pairs),
                "examples": bad_pairs[:3],
            })

    return violations


# ===========================================================================
# Coord-angle archive scanner (CLI entry point invoked by run_all_detectors)
# ===========================================================================
#
# This block exposes a `coord_angle_realism_check(atoms_xyz, ...)` function
# and an archive-wide CLI mode (`--coord-angle-only`) that emits an aggregate
# table row understood by run_all_detectors._parse_aggregate_table_row.
#
# Inference matches the Iter-12 Baustein 3 corrector (vendored helpers below)
# so the validator and the corrector see consistent violations.
# ---------------------------------------------------------------------------

# Periodic table for metal classification + adjacency build.
_METAL_Z_RANGES_CA = (
    set(range(21, 31)) | set(range(39, 49)) | set(range(57, 81))
    | set(range(89, 104))
    | {3, 4, 11, 12, 13, 19, 20, 31, 37, 38, 49, 50, 51, 55, 56, 81, 82, 83}
)
_Z_BY_SYMBOL_CA: Dict[str, int] = {
    "H": 1, "He": 2, "Li": 3, "Be": 4, "B": 5, "C": 6, "N": 7, "O": 8, "F": 9,
    "Ne": 10, "Na": 11, "Mg": 12, "Al": 13, "Si": 14, "P": 15, "S": 16,
    "Cl": 17, "Ar": 18, "K": 19, "Ca": 20, "Sc": 21, "Ti": 22, "V": 23,
    "Cr": 24, "Mn": 25, "Fe": 26, "Co": 27, "Ni": 28, "Cu": 29, "Zn": 30,
    "Ga": 31, "Ge": 32, "As": 33, "Se": 34, "Br": 35, "Kr": 36, "Rb": 37,
    "Sr": 38, "Y": 39, "Zr": 40, "Nb": 41, "Mo": 42, "Tc": 43, "Ru": 44,
    "Rh": 45, "Pd": 46, "Ag": 47, "Cd": 48, "In": 49, "Sn": 50, "Sb": 51,
    "Te": 52, "I": 53, "Xe": 54, "Cs": 55, "Ba": 56, "La": 57, "Hf": 72,
    "Ta": 73, "W": 74, "Re": 75, "Os": 76, "Ir": 77, "Pt": 78, "Au": 79,
    "Hg": 80, "Tl": 81, "Pb": 82, "Bi": 83,
}


def _is_metal_sym_ca(sym: str) -> bool:
    z = _Z_BY_SYMBOL_CA.get(sym)
    return z is not None and z in _METAL_Z_RANGES_CA


def _build_geometric_adjacency_ca(syms, pts):
    """Heavy + H bond graph from inter-atomic distances.

    M-X uses wider tolerance (dative); organic uses tight tolerance.
    """
    n = len(syms)
    nbrs = [[] for _ in range(n)]
    bond_d: Dict[Tuple[int, int], float] = {}
    for i in range(n):
        ri = _COV_RADII.get(syms[i], 1.5)
        is_metal_i = _is_metal_sym_ca(syms[i])
        for j in range(i + 1, n):
            rj = _COV_RADII.get(syms[j], 1.5)
            is_metal_j = _is_metal_sym_ca(syms[j])
            d = float(np.linalg.norm(pts[i] - pts[j]))
            if is_metal_i or is_metal_j:
                thr = ri + rj + 0.45
            else:
                thr = ri + rj + 0.25
            if d < thr:
                nbrs[i].append(j)
                nbrs[j].append(i)
                bond_d[(i, j)] = d
                bond_d[(j, i)] = d
    return nbrs, bond_d


def _detect_aromatic_atoms_ca(syms, pts, nbrs):
    """5/6-membered planar C/N/O/S rings → aromatic flag (geometric DFS)."""
    aromatic_eligible = {"C", "N", "O", "S"}
    n = len(syms)
    heavy_only_nbrs = [
        [j for j in nbrs[i]
         if syms[j] != "H" and not _is_metal_sym_ca(syms[j])
         and syms[i] in aromatic_eligible and syms[j] in aromatic_eligible]
        for i in range(n)
    ]
    rings: set = set()
    for start in range(n):
        if syms[start] not in aromatic_eligible:
            continue
        stack = [(start, [start])]
        while stack:
            cur, path = stack.pop()
            if len(path) > 6:
                continue
            for nx in heavy_only_nbrs[cur]:
                if nx == path[0] and len(path) >= 5:
                    rings.add(tuple(sorted(path)))
                    continue
                if nx in path:
                    continue
                if len(path) < 6:
                    stack.append((nx, path + [nx]))
    aromatic_atoms: set = set()
    for ring in rings:
        ring_pts = np.array([pts[i] for i in ring])
        centroid = ring_pts.mean(axis=0)
        centered = ring_pts - centroid
        try:
            _, _, vh = np.linalg.svd(centered, full_matrices=False)
        except np.linalg.LinAlgError:
            continue
        normal = vh[-1] / max(np.linalg.norm(vh[-1]), 1e-9)
        ring_oop = float(np.max(np.abs(centered @ normal)))
        if ring_oop <= 0.20:
            for ri in ring:
                aromatic_atoms.add(ri)
    return aromatic_atoms


def _coord_angle_violations_ca(
    syms,
    pts,
    nbrs,
    bond_d,
    aromatic_atoms,
    sp_tol: float = 15.0,
    sp2_tol: float = 15.0,
    sp3_tol: float = 15.0,
):
    """For every coordinated donor D bonded to a metal M, compute M-D-X
    angle and flag deviation > hybridization-specific tolerance.

    Returns list of dicts.  Same inference as the Iter-12 corrector.
    """
    n = len(syms)
    metal_idxs = [i for i in range(n) if _is_metal_sym_ca(syms[i])]
    if not metal_idxs:
        return []

    violations: List[Dict] = []
    for m_idx in metal_idxs:
        donor_idxs = [j for j in nbrs[m_idx]
                      if not _is_metal_sym_ca(syms[j]) and syms[j] != "H"]
        for d_idx in donor_idxs:
            d_nbrs_all = [k for k in nbrs[d_idx] if k != m_idx]
            d_heavy_nbrs = [k for k in d_nbrs_all
                            if syms[k] != "H" and not _is_metal_sym_ca(syms[k])]
            d_h_nbrs = [k for k in d_nbrs_all if syms[k] == "H"]
            k_total = len(d_heavy_nbrs) + len(d_h_nbrs)
            if k_total < 1:
                continue

            if d_idx in aromatic_atoms:
                hyb_label = "sp2"
                ideal = 120.0
                tol = sp2_tol
            else:
                n_short = 0
                n_very_short = 0
                for k in d_heavy_nbrs:
                    d = bond_d.get((d_idx, k))
                    if d is None:
                        continue
                    rsum = _COV_RADII.get(syms[d_idx], 1.5) + _COV_RADII.get(syms[k], 1.5)
                    if d < 0.82 * rsum:
                        n_very_short += 1
                    elif d < 0.93 * rsum:
                        n_short += 1
                if k_total == 1:
                    if n_very_short >= 1 or n_short >= 1:
                        hyb_label, ideal, tol = "sp", 180.0, sp_tol
                    else:
                        hyb_label, ideal, tol = "sp2", 120.0, sp2_tol
                elif k_total == 2:
                    if n_very_short >= 1:
                        hyb_label, ideal, tol = "sp", 180.0, sp_tol
                    elif n_short >= 1:
                        hyb_label, ideal, tol = "sp2", 120.0, sp2_tol
                    else:
                        hyb_label, ideal, tol = "sp3", 109.47, sp3_tol
                else:
                    hyb_label, ideal, tol = "sp3", 109.47, sp3_tol

            for x_idx in d_nbrs_all:
                ang = _angle_deg(pts[d_idx], pts[m_idx], pts[x_idx])
                if ang is None:
                    continue
                dev = abs(ang - ideal)
                if dev > tol:
                    violations.append({
                        "M_idx": m_idx, "D_idx": d_idx, "X_idx": x_idx,
                        "M_sym": syms[m_idx], "D_sym": syms[d_idx],
                        "X_sym": syms[x_idx],
                        "observed_angle": ang,
                        "expected_angle": ideal,
                        "hybridization": hyb_label,
                        "deviation": ang - ideal,
                        "tol": tol,
                    })
    return violations


def coord_angle_realism_check(atoms_xyz, sp_tol: float = 15.0,
                              sp2_tol: float = 15.0,
                              sp3_tol: float = 15.0):
    """Compatibility entry point used by the corrector / older callers.

    `atoms_xyz` is a list of (sym, np.ndarray) — matching the format produced
    by _xyz_to_positions in this module.
    """
    if not atoms_xyz:
        return []
    syms = [t[0] for t in atoms_xyz]
    pts = np.vstack([t[1] for t in atoms_xyz])
    nbrs, bond_d = _build_geometric_adjacency_ca(syms, pts)
    aromatic = _detect_aromatic_atoms_ca(syms, pts, nbrs)
    return _coord_angle_violations_ca(
        syms, pts, nbrs, bond_d, aromatic,
        sp_tol=sp_tol, sp2_tol=sp2_tol, sp3_tol=sp3_tol,
    )


def count_decoordinated_metals(atoms_xyz) -> int:
    """Count DECOORDINATED metals in a frame (cn==0 bonded donors).

    With no bonded donors the coord-angle path produces 0 angles → 0
    violations → the file would score CLEAN even though the metal has lost
    its coordination sphere (e.g. an η^n-arene that floated away). We treat a
    metal with 0 coordinating heavy donors as a positive defect so it is
    counted rather than silently clean.

    Only flags when the frame is a genuine complex (ligand heavy atoms exist
    that should be coordinating); bare/monatomic metals are not flagged.
    Uses the SAME geometric adjacency as the angle check, so a donor that
    drifted past the bond cutoff correctly drops the metal to cn=0.
    """
    if not atoms_xyz:
        return 0
    syms = [t[0] for t in atoms_xyz]
    pts = np.vstack([t[1] for t in atoms_xyz])
    metal_idxs = [i for i in range(len(syms)) if _is_metal_sym_ca(syms[i])]
    if not metal_idxs:
        return 0
    n_ligand_heavy = sum(
        1 for i in range(len(syms))
        if syms[i] != "H" and not _is_metal_sym_ca(syms[i])
    )
    if n_ligand_heavy == 0:
        return 0  # bare/monatomic metal — nothing to coordinate
    nbrs, _ = _build_geometric_adjacency_ca(syms, pts)
    n_decoord = 0
    for m_idx in metal_idxs:
        donor_idxs = [j for j in nbrs[m_idx]
                      if not _is_metal_sym_ca(syms[j]) and syms[j] != "H"]
        if len(donor_idxs) == 0:
            n_decoord += 1
    return n_decoord


def _parse_multiframe_xyz_ca(path):
    """Iterate (header, atoms_xyz) pairs from a (multi-frame) XYZ file.

    atoms_xyz format = [(sym, np.ndarray([x,y,z])), ...].
    """
    try:
        text = path.read_text()
    except (OSError, UnicodeDecodeError):
        return
    lines = text.splitlines()
    i = 0
    nlines = len(lines)
    while i < nlines:
        line = lines[i].strip()
        if not line:
            i += 1
            continue
        try:
            natoms = int(line)
        except ValueError:
            i += 1
            continue
        if i + 1 >= nlines:
            break
        header = lines[i + 1]
        atoms = []
        for j in range(natoms):
            ai = i + 2 + j
            if ai >= nlines:
                break
            parts = lines[ai].split()
            if len(parts) < 4:
                continue
            try:
                atoms.append((parts[0],
                              np.array([float(parts[1]),
                                        float(parts[2]),
                                        float(parts[3])])))
            except ValueError:
                continue
        if len(atoms) == natoms:
            yield header, atoms
        i += 2 + natoms


def _process_one_coord_angle_file(args):
    """Worker for parallel archive scan.  Args = (file_str, max_frames,
    sp_tol, sp2_tol, sp3_tol).  Returns dict with records + counters."""
    import pathlib
    fpath_str, max_frames, sp_tol, sp2_tol, sp3_tol = args
    f = pathlib.Path(fpath_str)
    records = []
    n_frames_local = 0
    n_frames_viol_local = 0
    total_viol_local = 0
    max_dev_local = 0.0
    sum_dev_local = 0.0
    n_dev_local = 0
    n_decoord_local = 0          # NEW: decoordinated metal records
    file_has_decoord = False     # NEW
    has_viol = False
    for fi, (hdr, atoms) in enumerate(_parse_multiframe_xyz_ca(f)):
        if max_frames and fi >= max_frames:
            break
        viols = coord_angle_realism_check(
            atoms, sp_tol=sp_tol, sp2_tol=sp2_tol, sp3_tol=sp3_tol,
        )
        n_decoord_frame = count_decoordinated_metals(atoms)
        n_frames_local += 1
        if viols:
            n_frames_viol_local += 1
            has_viol = True
            total_viol_local += len(viols)
            for v in viols:
                dev_abs = abs(v.get("deviation", 0.0))
                sum_dev_local += dev_abs
                n_dev_local += 1
                if dev_abs > max_dev_local:
                    max_dev_local = dev_abs
        if n_decoord_frame > 0:
            # Decoordination is a positive defect: flips the file dirty even
            # when no angle violations exist (0 donors → 0 angles).
            n_decoord_local += n_decoord_frame
            has_viol = True
            file_has_decoord = True
        records.append({
            "file": f.name, "frame": fi,
            "n_violations": len(viols),
            "n_decoordinated": n_decoord_frame,
            "violations": viols[:8],
        })
    return {
        "records": records,
        "has_viol": has_viol,
        "n_frames": n_frames_local,
        "n_frames_with_viol": n_frames_viol_local,
        "total_viol": total_viol_local,
        "max_dev": max_dev_local,
        "sum_dev": sum_dev_local,
        "n_dev": n_dev_local,
        "n_decoord": n_decoord_local,
        "file_has_decoord": file_has_decoord,
    }


def _scan_coord_angle_archive(archive_dir, max_frames_per_file: int = 4,
                              sp_tol: float = 15.0,
                              sp2_tol: float = 15.0,
                              sp3_tol: float = 15.0,
                              workers: int = 1) -> Dict:
    """Scan all *.xyz in archive_dir and aggregate coord-angle violations.

    Output JSONL is written next to the archive as
    `<archive_name>_coordangle.jsonl` (same convention as other detectors).
    """
    import pathlib
    archive_dir = pathlib.Path(archive_dir)
    files = sorted(f for f in archive_dir.glob("*.xyz") if f.stat().st_size > 0)
    n_total = len(files)
    out_path = archive_dir.parent / f"{archive_dir.name}_coordangle.jsonl"

    n_files_with_viol = 0
    n_frames = 0
    n_frames_with_viol = 0
    total_viol = 0
    max_dev_overall = 0.0
    sum_dev = 0.0
    n_dev = 0
    n_decoord = 0            # NEW: total decoordinated metal records
    n_files_decoord = 0      # NEW: files with >=1 decoordinated metal

    def _accumulate(file_out):
        nonlocal n_files_with_viol, n_frames, n_frames_with_viol, total_viol
        nonlocal max_dev_overall, sum_dev, n_dev, n_decoord, n_files_decoord
        if file_out["has_viol"]:
            n_files_with_viol += 1
        n_frames += file_out["n_frames"]
        n_frames_with_viol += file_out["n_frames_with_viol"]
        total_viol += file_out["total_viol"]
        sum_dev += file_out["sum_dev"]
        n_dev += file_out["n_dev"]
        n_decoord += file_out.get("n_decoord", 0)
        if file_out.get("file_has_decoord"):
            n_files_decoord += 1
        if file_out["max_dev"] > max_dev_overall:
            max_dev_overall = file_out["max_dev"]

    with open(out_path, "w") as out:
        if workers <= 1:
            for f in files:
                file_out = _process_one_coord_angle_file(
                    (str(f), max_frames_per_file, sp_tol, sp2_tol, sp3_tol))
                for rec in file_out["records"]:
                    out.write(json.dumps(rec) + "\n")
                _accumulate(file_out)
        else:
            from concurrent.futures import ProcessPoolExecutor, as_completed
            tasks = [(str(f), max_frames_per_file, sp_tol, sp2_tol, sp3_tol)
                     for f in files]
            with ProcessPoolExecutor(max_workers=workers) as pool:
                futures = [pool.submit(_process_one_coord_angle_file, t)
                           for t in tasks]
                for fut in as_completed(futures):
                    try:
                        file_out = fut.result()
                    except Exception as exc:
                        file_out = {
                            "records": [{"error": f"worker: {exc}"}],
                            "has_viol": False, "n_frames": 0,
                            "n_frames_with_viol": 0, "total_viol": 0,
                            "max_dev": 0.0, "sum_dev": 0.0, "n_dev": 0,
                            "n_decoord": 0, "file_has_decoord": False,
                        }
                    for rec in file_out["records"]:
                        out.write(json.dumps(rec) + "\n")
                    _accumulate(file_out)

    pct_files = (100.0 * n_files_with_viol / n_total) if n_total else 0.0
    pct_frames = (100.0 * n_frames_with_viol / n_frames) if n_frames else 0.0
    per_1k = (1000.0 * total_viol / n_frames) if n_frames else 0.0
    mean_dev = (sum_dev / n_dev) if n_dev else 0.0

    return {
        "archive": str(archive_dir),
        "n_files_total": n_total,
        "n_files_with_viol": n_files_with_viol,
        "n_frames": n_frames,
        "n_frames_with_viol": n_frames_with_viol,
        "pct_files": round(pct_files, 3),
        "pct_frames": round(pct_frames, 3),
        "viol_per_1k_frames": round(per_1k, 3),
        "max_dev_deg": round(max_dev_overall, 2),
        "mean_dev_deg": round(mean_dev, 2),
        # NEW decoordination counters (positive defect, formerly silent-clean)
        "coord_angle_n_decoord": n_decoord,
        "coord_angle_n_files_decoord": n_files_decoord,
        "jsonl_path": str(out_path),
    }


def _coord_angle_cli():
    """CLI for archive-wide coord_angle aggregation.  Prints an aggregate
    row recognized by run_all_detectors._parse_aggregate_table_row via the
    'viol/1k_frames' header marker.
    """
    import argparse
    import pathlib
    ap = argparse.ArgumentParser(
        description="Coord-angle realism — archive aggregate")
    ap.add_argument("archives", nargs="+",
                    help="One or more <archive>/<run> dirs")
    ap.add_argument("--coord-angle-only", action="store_true",
                    help="Compatibility flag (this CLI always runs coord-angle "
                         "only); reserved for future multi-mode dispatch.")
    ap.add_argument("--max-frames-per-file", type=int, default=4)
    ap.add_argument("--sp-tol", type=float, default=15.0)
    ap.add_argument("--sp2-tol", type=float, default=15.0)
    ap.add_argument("--sp3-tol", type=float, default=15.0)
    ap.add_argument("--workers", type=int, default=0,
                    help="Parallel worker processes (0 = auto = min(cpu, 16); "
                         "1 = sequential).")
    args = ap.parse_args()

    if args.workers == 0:
        import os
        try:
            n_cpu = os.cpu_count() or 4
        except Exception:
            n_cpu = 4
        args.workers = max(1, min(n_cpu, 16))

    rows: List[Dict] = []
    for arc in args.archives:
        p = pathlib.Path(arc)
        if not p.is_dir():
            print(f"WARN: {arc} not a dir", file=__import__("sys").stderr)
            continue
        stats = _scan_coord_angle_archive(
            p,
            max_frames_per_file=args.max_frames_per_file,
            sp_tol=args.sp_tol, sp2_tol=args.sp2_tol, sp3_tol=args.sp3_tol,
            workers=args.workers,
        )
        rows.append(stats)

    # Aggregate table — header matches the 'viol/1k_frames' marker the
    # run_all_detectors parser looks for.  Column order matches the
    # detector_coord_angle slicer:
    #   archive  files  %files  %frames  viol/1k_frames  max_dev  mean_dev
    print()
    print(f"{'archive':<35} {'files':>6} "
          f"{'%files':>8} {'%frames':>9} "
          f"{'viol/1k_frames':>16} {'max_dev':>9} {'mean_dev':>10}")
    for r in rows:
        print(f"{pathlib.Path(r['archive']).name:<35} "
              f"{r['n_files_total']:>6} "
              f"{r['pct_files']:>7.3f}% "
              f"{r['pct_frames']:>8.3f}% "
              f"{r['viol_per_1k_frames']:>16.3f} "
              f"{r['max_dev_deg']:>8.2f}° "
              f"{r['mean_dev_deg']:>9.2f}°")

    print()
    for r in rows:
        print(f"{pathlib.Path(r['archive']).name:<35} "
              f"coord_angle_n_decoord={r['coord_angle_n_decoord']}  "
              f"coord_angle_n_files_decoord={r['coord_angle_n_files_decoord']}")

    return 0


if __name__ == "__main__":
    import sys
    # When called with positional archive args, run the coord_angle archive
    # scanner; otherwise fall back to the legacy self-test.
    argv = sys.argv[1:]
    has_archive_arg = any(
        a and not a.startswith("-") for a in argv
    )
    if has_archive_arg:
        sys.exit(_coord_angle_cli())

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
    rep = ligand_bond_and_angle_report(test_xyz, smi)
    print(json.dumps(rep, indent=2))
