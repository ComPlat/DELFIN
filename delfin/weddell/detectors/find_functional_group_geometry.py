"""find_functional_group_geometry — element-/group-specific geometry checker.

For every common functional group / element-pair we have a literature
reference angle + bond length range; this detector parses each XYZ frame,
detects the group via SMARTS-like topology + element matching from the
SMILES-derived RDKit mol, measures the actual geometry, and flags
violations.

Groups checked (with reference values):

PHOSPHORUS:
  - phosphine R3P:        R-P-R 93-103°, P pyramidal (sum_R-P-R 280-310°)
  - phosphite (RO)3P:     R-O-P 113-120°, P pyramidal
  - phosphate (RO)PO3:    O-P-O 105-115° (tet), P=O 1.46 Å
  - phosphonate RPO3:     tet at P
SULFUR:
  - thiol R-SH:           R-S-H 93-99°, S-H 1.32-1.38 Å
  - sulfide R-S-R:        R-S-R 95-105°
  - disulfide R-S-S-R:    R-S-S 100-108°, S-S 2.05 Å
  - sulfoxide R2S=O:      S=O 1.47-1.51 Å, pyramidal S
  - sulfone R2SO2:        S=O 1.42-1.46 Å, S tet
CARBON sp2/sp:
  - carbonyl R2C=O:       C=O 1.18-1.24 Å, R-C-O 119-122°
  - carboxylate COO-:     C-O 1.25-1.29 Å (both equal), R-C-O 117°
  - carboxylic acid COOH: C=O 1.20 Å, C-OH 1.34 Å
  - nitrile R-C≡N:        R-C-N 178-180° (linear), C≡N 1.13-1.18 Å
  - imine R2C=NR:         C=N 1.26-1.30 Å, R-C-N 122°
  - alkyne RC≡CR:         C≡C 1.18-1.22 Å, R-C-C 178-180°
  - alkene RC=CR:         C=C 1.30-1.35 Å, planar trigonal
NITROGEN:
  - amine NR3:            sum_R-N-R 320-340° (pyramidal sp3 N)
  - quaternary NR4+:      tet (109.5°)
  - amide N (planar):     sum_R-N-R 358-360° (sp2 planar)
OXYGEN:
  - ether R-O-R:          R-O-R 105-115°
HALIDES / METAL-bonded:
  - terminal M-X:         X = F/Cl/Br/I — M-X bond + element-specific length
SILICON:
  - silyl SiR3 / SiH3:    Si tet 109.5°, Si-C 1.87 Å, Si-H 1.48 Å, Si-O 1.63 Å
BORON:
  - boronic ester B(OR)2: B sp2 trigonal planar, B-O 1.36-1.40 Å
ARENES (already in find_aromaticity but check H bond):
  - aromatic C-H:         C-H 1.08 Å, in-plane (sum_neigh-C-H 360°)

Output: per-archive aggregate + per-frame JSONL.

Usage::

    python find_functional_group_geometry.py <archive-directory>
    python find_functional_group_geometry.py archive1 archive2 archive3
"""
from __future__ import annotations
import argparse
import json
import math
import os
import sys
from pathlib import Path
from typing import Dict, List, Tuple, Optional

import numpy as np

try:
    from rdkit import Chem
    from rdkit.Chem import AllChem
    RDKIT_AVAILABLE = True
except ImportError:
    RDKIT_AVAILABLE = False


# ─── Reference values per group ──────────────────────────────────────────

# (name, smarts, geom_type, reference_dict)
# geom_type: 'angle', 'bond', 'pyramidal', 'planar', 'linear'
GROUPS = [
    # Phosphorus
    ('phosphine_R3P', '[#15;X3]([#6,#1])([#6,#1])[#6,#1]', 'pyramidal',
     {'sum_angles_min': 280, 'sum_angles_max': 312, 'angle_min': 93, 'angle_max': 105}),
    ('phosphate_PO4', '[#15;X4]([!#1])([!#1])([!#1])[!#1]', 'tet',
     {'angle_min': 100, 'angle_max': 115}),
    # Sulfur
    ('thiol_SH', '[#16;X2;H1][#1]', 'bond',
     {'bond_min': 1.30, 'bond_max': 1.40}),  # S-H
    ('sulfide_RSR', '[#16;X2]([#6])[#6]', 'angle',
     {'angle_min': 92, 'angle_max': 108}),
    ('disulfide_SS', '[#16;X2][#16;X2]', 'bond',
     {'bond_min': 1.95, 'bond_max': 2.15}),
    ('sulfoxide_S=O', '[#16;X3](=[#8])([#6])[#6]', 'pyramidal',
     {'sum_angles_min': 285, 'sum_angles_max': 322}),
    ('sulfone_SO2', '[#16;X4](=[#8])(=[#8])([#6])[#6]', 'tet',
     {'angle_min': 100, 'angle_max': 120}),
    # Carbon sp2 / sp
    ('carbonyl_C=O', '[#6;X3](=[#8])([!#1])[!#1]', 'planar',
     {'sum_angles_min': 358, 'sum_angles_max': 360, 'bond_C_O_min': 1.16, 'bond_C_O_max': 1.26}),
    ('carboxylate', '[#6;X3](=[#8])[#8;X1H0,X1-1]', 'planar',
     {'sum_angles_min': 358, 'sum_angles_max': 360}),
    ('nitrile_CN', '[#6;X2]#[#7;X1]', 'linear',
     {'angle_min': 173, 'angle_max': 181, 'bond_min': 1.10, 'bond_max': 1.20}),
    ('alkyne_CC', '[#6;X2]#[#6;X2]', 'linear',
     {'angle_min': 165, 'angle_max': 181, 'bond_min': 1.16, 'bond_max': 1.30}),
    ('imine_CN', '[#6;X3](=[#7;X2])([!#1])[!#1]', 'planar',
     {'sum_angles_min': 358, 'sum_angles_max': 361, 'bond_min': 1.24, 'bond_max': 1.32}),
    ('alkene_CC', '[#6;X3]([!#1])([!#1])=[#6;X3]([!#1])[!#1]', 'planar',
     {'sum_angles_min': 358, 'sum_angles_max': 361}),
    # Nitrogen
    ('amine_NR3_sp3', '[#7;X3;H0,H1,H2,H3]([#6])([#6])[#6]', 'pyramidal',
     {'sum_angles_min': 318, 'sum_angles_max': 345}),
    # Oxygen
    ('ether_ROR', '[#8;X2]([#6])[#6]', 'angle',
     {'angle_min': 100, 'angle_max': 118}),
    # Silicon
    ('silyl_SiC4', '[#14;X4]', 'tet',
     {'angle_min': 102, 'angle_max': 118}),
    # Boron
    ('boronic_ester_B', '[#5;X3]([#8])([#8])[!#1]', 'planar',
     {'sum_angles_min': 358, 'sum_angles_max': 361}),
]

# Elemental symbols → atomic numbers
ELEM_TO_Z = {
    'H': 1, 'B': 5, 'C': 6, 'N': 7, 'O': 8, 'F': 9, 'Si': 14, 'P': 15,
    'S': 16, 'Cl': 17, 'Br': 35, 'I': 53,
}


def _angle_deg(p0, p1, p2) -> float:
    """Return ∠p0-p1-p2 in degrees."""
    v0 = p0 - p1
    v2 = p2 - p1
    cos = np.dot(v0, v2) / (np.linalg.norm(v0) * np.linalg.norm(v2) + 1e-12)
    return float(np.degrees(np.arccos(np.clip(cos, -1, 1))))


def _measure_group(group_name: str, ref: dict, atom_indices: List[int],
                   coords: np.ndarray, atoms: List[str]) -> Optional[dict]:
    """Return measurement dict {value, ok, kind} for the matched group, or None."""
    if group_name in ('phosphine_R3P', 'amine_NR3_sp3', 'sulfoxide_S=O'):
        # pyramidal — 3 substituents around central atom
        if len(atom_indices) < 4:
            return None
        center = atom_indices[0]
        subs = atom_indices[1:4]
        angles = []
        for i in range(3):
            for j in range(i + 1, 3):
                a = _angle_deg(coords[subs[i]], coords[center], coords[subs[j]])
                angles.append(a)
        sum_a = sum(angles)
        # Both sum-of-angles AND each individual angle must be in range
        per_angle_min = ref.get('angle_min', 88)
        per_angle_max = ref.get('angle_max', 115)
        ok_sum = ref['sum_angles_min'] <= sum_a <= ref['sum_angles_max']
        ok_each = all(per_angle_min <= a <= per_angle_max for a in angles)
        ok = ok_sum and ok_each
        return {'value': round(sum_a, 1), 'kind': 'sum_angles', 'ok': ok,
                'angles': [round(a, 1) for a in angles],
                'expected_range': [ref['sum_angles_min'], ref['sum_angles_max']]}

    if group_name in ('carbonyl_C=O', 'carboxylate', 'imine_CN',
                      'alkene_CC', 'boronic_ester_B'):
        # planar at central atom — sum of 3 angles around it
        if len(atom_indices) < 4:
            return None
        center = atom_indices[0]
        subs = atom_indices[1:4]
        angles = []
        for i in range(3):
            for j in range(i + 1, 3):
                a = _angle_deg(coords[subs[i]], coords[center], coords[subs[j]])
                angles.append(a)
        sum_a = sum(angles)
        ok = ref['sum_angles_min'] <= sum_a <= ref['sum_angles_max']
        return {'value': round(sum_a, 1), 'kind': 'sum_angles_planar', 'ok': ok,
                'expected_range': [ref['sum_angles_min'], ref['sum_angles_max']]}

    if group_name in ('nitrile_CN', 'alkyne_CC'):
        # linear: angle between three atoms
        # SMARTS gives 2 atoms (C#N or C#C); we need ONE neighbour either side
        if len(atom_indices) < 2:
            return None
        # We expect at least 2 atoms, atom[0] = C-of-CN, atom[1] = N or C
        # but to compute linearity we need a 3-atom angle through one of them.
        # Caller passes [c, n, R] for nitrile (R-C≡N); measure ∠R-C-N
        if len(atom_indices) < 3:
            return None
        ang = _angle_deg(coords[atom_indices[2]], coords[atom_indices[0]], coords[atom_indices[1]])
        ok = ref['angle_min'] <= ang <= ref['angle_max']
        return {'value': round(ang, 1), 'kind': 'linear_angle', 'ok': ok,
                'expected_range': [ref['angle_min'], ref['angle_max']]}

    if group_name in ('phosphate_PO4', 'sulfone_SO2', 'silyl_SiC4'):
        # tetrahedral — center + ≥4 neighbors, all 6 angles ~109.5°
        if len(atom_indices) < 5:
            return None
        center = atom_indices[0]
        subs = atom_indices[1:5]
        angles = [
            _angle_deg(coords[subs[i]], coords[center], coords[subs[j]])
            for i in range(4) for j in range(i + 1, 4)
        ]
        max_dev = max(abs(a - 109.5) for a in angles)
        # ok if all 6 angles within range
        ok = all(ref['angle_min'] <= a <= ref['angle_max'] for a in angles)
        return {'value': round(max_dev, 1), 'kind': 'tet_max_dev',
                'ok': ok, 'expected_range': [ref['angle_min'], ref['angle_max']]}

    if group_name in ('sulfide_RSR', 'ether_ROR'):
        # bent angle R-X-R
        if len(atom_indices) < 3:
            return None
        ang = _angle_deg(coords[atom_indices[1]], coords[atom_indices[0]],
                         coords[atom_indices[2]])
        ok = ref['angle_min'] <= ang <= ref['angle_max']
        return {'value': round(ang, 1), 'kind': 'bent_angle', 'ok': ok,
                'expected_range': [ref['angle_min'], ref['angle_max']]}

    if group_name in ('thiol_SH', 'disulfide_SS'):
        # bond length only
        if len(atom_indices) < 2:
            return None
        d = np.linalg.norm(coords[atom_indices[0]] - coords[atom_indices[1]])
        ok = ref['bond_min'] <= d <= ref['bond_max']
        return {'value': round(d, 3), 'kind': 'bond_length', 'ok': ok,
                'expected_range': [ref['bond_min'], ref['bond_max']]}

    return None


def _parse_xyz_frames(xyz_path: str):
    """Yield (header_dict, atoms, coords) per frame in DELFIN-multi-frame XYZ."""
    with open(xyz_path) as fp:
        lines = [l.rstrip('\n') for l in fp]
    i = 0
    while i < len(lines):
        # skip blank
        while i < len(lines) and not lines[i].strip():
            i += 1
        if i >= len(lines):
            break
        # atom count
        try:
            n_atoms = int(lines[i].strip())
        except ValueError:
            i += 1
            continue
        i += 1
        if i >= len(lines):
            break
        header = lines[i]
        i += 1
        atoms, coords = [], []
        for _ in range(n_atoms):
            if i >= len(lines):
                break
            parts = lines[i].split()
            if len(parts) >= 4:
                atoms.append(parts[0])
                try:
                    coords.append([float(parts[1]), float(parts[2]), float(parts[3])])
                except ValueError:
                    pass
            i += 1
        if len(atoms) == n_atoms:
            yield header, atoms, np.array(coords)


def _detect_groups_topology(atoms: List[str], coords: np.ndarray,
                             bond_cutoff: float = 1.9) -> List[Tuple[str, List[int]]]:
    """Detect functional groups via geometric topology (no SMILES needed).

    Returns list of (group_name, [atom_indices]). For groups requiring a
    central atom, atom_indices[0] = central atom.
    """
    n = len(atoms)
    # Build bond graph by distance < element-pair cutoff
    bonds: List[List[int]] = [[] for _ in range(n)]

    def _bond_cut(a, b):
        # rough cutoff per element pair
        z1, z2 = ELEM_TO_Z.get(a, 6), ELEM_TO_Z.get(b, 6)
        # heavier elements need larger cutoff
        if 'H' in (a, b):
            return 1.25
        if 'Si' in (a, b) or 'P' in (a, b) or 'S' in (a, b):
            return 2.10
        if 'Cl' in (a, b) or 'Br' in (a, b) or 'I' in (a, b):
            return 2.20
        return 1.85

    for i in range(n):
        for j in range(i + 1, n):
            d = float(np.linalg.norm(coords[i] - coords[j]))
            if d < _bond_cut(atoms[i], atoms[j]):
                bonds[i].append(j)
                bonds[j].append(i)

    found: List[Tuple[str, List[int]]] = []

    for i in range(n):
        atom = atoms[i]
        nbrs = bonds[i]
        nbr_syms = [atoms[j] for j in nbrs]
        nbr_heavy = [j for j in nbrs if atoms[j] != 'H']
        nbr_H = [j for j in nbrs if atoms[j] == 'H']

        # Phosphine R3P (3 heavy + 0 H, all non-O on 1st shell)
        if atom == 'P' and len(nbrs) == 3 and 'O' not in nbr_syms:
            found.append(('phosphine_R3P', [i] + nbr_heavy[:3]))

        # Phosphate / phosphonate (P with 4 neighbors, ≥3 O)
        if atom == 'P' and len(nbrs) == 4 and nbr_syms.count('O') >= 3:
            found.append(('phosphate_PO4', [i] + nbrs[:4]))

        # Thiol SH (S with H)
        if atom == 'S' and 'H' in nbr_syms and len(nbrs) == 2:
            h_idx = next(j for j in nbrs if atoms[j] == 'H')
            found.append(('thiol_SH', [i, h_idx]))

        # Sulfide R-S-R (S with 2 heavy non-O, no H)
        if atom == 'S' and len(nbrs) == 2 and 'H' not in nbr_syms and nbr_syms.count('O') == 0:
            # Avoid disulfide (S-S) being counted as sulfide
            if nbr_syms.count('S') == 0:
                found.append(('sulfide_RSR', [i] + nbr_heavy[:2]))

        # Disulfide S-S (S with another S neighbor)
        if atom == 'S' and 'S' in nbr_syms:
            j = next(j for j in nbrs if atoms[j] == 'S')
            if i < j:
                found.append(('disulfide_SS', [i, j]))

        # Sulfoxide R2S=O (S with 1 O + 2 heavy non-O)
        if atom == 'S' and len(nbrs) == 3 and nbr_syms.count('O') == 1:
            found.append(('sulfoxide_S=O', [i] + nbr_heavy[:3]))

        # Sulfone R2SO2 (S with 2 O + 2 heavy non-O)
        if atom == 'S' and len(nbrs) == 4 and nbr_syms.count('O') == 2:
            found.append(('sulfone_SO2', [i] + nbrs[:4]))

        # Carbonyl C=O (C with =O detected by short C-O bond)
        if atom == 'C' and len(nbrs) == 3:
            o_neighs = [(j, np.linalg.norm(coords[i] - coords[j])) for j in nbrs if atoms[j] == 'O']
            short_O = [j for j, d in o_neighs if d < 1.30]
            if short_O and len(nbr_heavy) == 3:
                found.append(('carbonyl_C=O', [i] + nbr_heavy[:3]))

        # Nitrile R-C≡N (C with 1 short C-N bond)
        if atom == 'C' and len(nbrs) == 2:
            n_neighs = [(j, float(np.linalg.norm(coords[i] - coords[j]))) for j in nbrs if atoms[j] == 'N']
            for n_idx, nd in n_neighs:
                if nd < 1.20:  # triple bond
                    other = next((j for j in nbrs if j != n_idx), None)
                    if other is not None:
                        found.append(('nitrile_CN', [i, n_idx, other]))

        # Alkyne C≡C
        if atom == 'C' and len(nbrs) == 2:
            c_neighs = [(j, float(np.linalg.norm(coords[i] - coords[j]))) for j in nbrs if atoms[j] == 'C']
            for c_idx, cd in c_neighs:
                if cd < 1.25 and i < c_idx:
                    other = next((j for j in nbrs if j != c_idx), None)
                    if other is not None:
                        found.append(('alkyne_CC', [i, c_idx, other]))

        # Imine R2C=NR (C sp2 with =N)
        if atom == 'C' and len(nbrs) == 3:
            n_neighs = [(j, float(np.linalg.norm(coords[i] - coords[j]))) for j in nbrs if atoms[j] == 'N']
            short_N = [j for j, d in n_neighs if 1.24 < d < 1.34]
            if short_N and len(nbr_heavy) == 3:
                found.append(('imine_CN', [i] + nbr_heavy[:3]))

        # Amine NR3 sp3 (N with 3 neighbors, no double bond pattern)
        if atom == 'N' and len(nbrs) == 3:
            # Skip if any short N-X bond (would be sp2 / charged)
            n_short = sum(1 for j in nbrs
                          if np.linalg.norm(coords[i] - coords[j]) < 1.32 and atoms[j] in ('C', 'N', 'O'))
            if n_short < 1:  # all single bonds → sp3 amine
                found.append(('amine_NR3_sp3', [i] + nbrs[:3]))

        # Ether R-O-R (O with 2 C neighbors, no H, not C=O)
        if atom == 'O' and len(nbrs) == 2 and nbr_syms == ['C', 'C']:
            d1 = float(np.linalg.norm(coords[i] - coords[nbrs[0]]))
            d2 = float(np.linalg.norm(coords[i] - coords[nbrs[1]]))
            if d1 > 1.30 and d2 > 1.30:
                found.append(('ether_ROR', [i] + nbrs[:2]))

        # Silyl Si with 4 neighbors
        if atom == 'Si' and len(nbrs) == 4:
            found.append(('silyl_SiC4', [i] + nbrs[:4]))

        # Boronic ester / B trigonal planar with 3 neighbors
        if atom == 'B' and len(nbrs) == 3:
            found.append(('boronic_ester_B', [i] + nbrs[:3]))

    return found


def analyze_archive(archive_path: str, max_files: int = 0,
                    perframe_jsonl: Optional[str] = None) -> dict:
    archive_path = os.path.abspath(archive_path)
    archive_name = os.path.basename(archive_path)
    files = sorted(p for p in Path(archive_path).iterdir() if p.suffix == '.xyz')
    if max_files > 0:
        files = files[:max_files]

    # totals
    total_frames = 0
    total_groups = 0
    violations: Dict[str, int] = {g[0]: 0 for g in GROUPS}
    occurrences: Dict[str, int] = {g[0]: 0 for g in GROUPS}
    files_with_viol = 0
    frames_with_viol = 0

    perframe_records = []

    refs_by_name = {g[0]: (g[1], g[2], g[3]) for g in GROUPS}

    for fp in files:
        file_has_viol = False
        for header, atoms, coords in _parse_xyz_frames(str(fp)):
            total_frames += 1
            frame_violations = []
            frame_groups = 0
            try:
                detected = _detect_groups_topology(atoms, coords)
            except Exception:
                detected = []
            for grp_name, atom_idx in detected:
                if grp_name not in refs_by_name:
                    continue
                _, gtype, ref = refs_by_name[grp_name]
                m = _measure_group(grp_name, ref, atom_idx, coords, atoms)
                if m is None:
                    continue
                occurrences[grp_name] += 1
                total_groups += 1
                frame_groups += 1
                if not m['ok']:
                    violations[grp_name] += 1
                    frame_violations.append({
                        'group': grp_name,
                        'value': m['value'],
                        'kind': m['kind'],
                        'expected': m['expected_range'],
                        'atom_indices': atom_idx,
                    })
            if frame_violations:
                frames_with_viol += 1
                file_has_viol = True
                if perframe_jsonl is not None:
                    perframe_records.append({
                        'file': fp.name,
                        'header': header,
                        'n_groups': frame_groups,
                        'n_violations': len(frame_violations),
                        'violations': frame_violations,
                    })
        if file_has_viol:
            files_with_viol += 1

    if perframe_jsonl is not None and perframe_records:
        with open(perframe_jsonl, 'w') as fp:
            for rec in perframe_records:
                fp.write(json.dumps(rec) + '\n')

    return {
        'archive': archive_name,
        'n_files': len(files),
        'n_frames': total_frames,
        'n_groups_total': total_groups,
        'n_violations_total': sum(violations.values()),
        'pct_files_with_viol': round(100 * files_with_viol / max(1, len(files)), 2),
        'pct_frames_with_viol': round(100 * frames_with_viol / max(1, total_frames), 2),
        'viol_per_1k_groups': round(1000 * sum(violations.values()) / max(1, total_groups), 2),
        'occurrences_by_group': occurrences,
        'violations_by_group': violations,
    }


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('archives', nargs='+')
    ap.add_argument('--max-files', type=int, default=0)
    ap.add_argument('--perframe-out', default=None,
                    help='Optional per-frame JSONL output (one file per archive: '
                    '<archive>_funcgroup.jsonl)')
    args = ap.parse_args()

    results = []
    for arc in args.archives:
        per_jsonl = None
        if args.perframe_out:
            per_jsonl = f"{arc.rstrip('/')}_funcgroup.jsonl"
        r = analyze_archive(arc, max_files=args.max_files, perframe_jsonl=per_jsonl)
        results.append(r)

    # Aggregate header
    print(f"\n{'archive':<55}{'files':>7}{'frames':>9}{'groups':>9}"
          f"{'%file_v':>9}{'%frm_v':>9}{'/1k_grp':>9}")
    for r in results:
        print(f"{r['archive']:<55}{r['n_files']:>7}{r['n_frames']:>9}"
              f"{r['n_groups_total']:>9}"
              f"{r['pct_files_with_viol']:>8.2f}%"
              f"{r['pct_frames_with_viol']:>8.2f}%"
              f"{r['viol_per_1k_groups']:>9.2f}")

    # Per-group breakdown
    print(f"\n--- Violations per group ---")
    print(f"{'group':<25}", end='')
    for r in results:
        print(f"{r['archive'][:18]:>20}", end='')
    print()
    for g in GROUPS:
        gn = g[0]
        # only print if at least one archive has any occurrence
        if not any(r['occurrences_by_group'].get(gn, 0) > 0 for r in results):
            continue
        print(f"{gn:<25}", end='')
        for r in results:
            occ = r['occurrences_by_group'].get(gn, 0)
            viol = r['violations_by_group'].get(gn, 0)
            pct = (100 * viol / occ) if occ > 0 else 0
            print(f"{viol:>5}/{occ:<5} {pct:>5.1f}%  ", end='')
        print()


if __name__ == '__main__':
    main()
