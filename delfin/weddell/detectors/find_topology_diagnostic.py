"""Per-bond topology diagnostic detector.

For each XYZ file: parse SMILES bonds, check each one is realized in XYZ
(distance within sum of covalent radii × 1.30). Report per-file:
  - missing_bonds: SMILES bonds NOT realized (atom-pair distance > expected×1.30)
  - extra_bonds:   atom pairs within bonding distance in XYZ that are NOT SMILES bonds
                   (excluding metal-coordination which uses dative bonds)
  - hapto_substituent_drift: for hapto rings, atoms that left their expected
                              bond partner (the user's specific failure pattern)

Usage:
  python find_topology_diagnostic.py <archive_dir> [--smiles-pool <pool.txt>]
                                                   [--limit N] [--verbose]
"""
import argparse
import json
import os
import re
import sys
from pathlib import Path
from typing import Dict, List, Tuple, Optional, Set

# Covalent radii (Angstroms) — Pyykko consensus values 2009
COVALENT_RADII = {
    'H': 0.31, 'He': 0.28, 'Li': 1.28, 'Be': 0.96, 'B': 0.84, 'C': 0.76,
    'N': 0.71, 'O': 0.66, 'F': 0.57, 'Ne': 0.58, 'Na': 1.66, 'Mg': 1.41,
    'Al': 1.21, 'Si': 1.11, 'P': 1.07, 'S': 1.05, 'Cl': 1.02, 'Ar': 1.06,
    'K': 2.03, 'Ca': 1.76, 'Sc': 1.70, 'Ti': 1.60, 'V': 1.53, 'Cr': 1.39,
    'Mn': 1.39, 'Fe': 1.32, 'Co': 1.26, 'Ni': 1.24, 'Cu': 1.32, 'Zn': 1.22,
    'Ga': 1.22, 'Ge': 1.20, 'As': 1.19, 'Se': 1.20, 'Br': 1.20, 'Kr': 1.16,
    'Rb': 2.20, 'Sr': 1.95, 'Y': 1.90, 'Zr': 1.75, 'Nb': 1.64, 'Mo': 1.54,
    'Tc': 1.47, 'Ru': 1.46, 'Rh': 1.42, 'Pd': 1.39, 'Ag': 1.45, 'Cd': 1.44,
    'In': 1.42, 'Sn': 1.39, 'Sb': 1.39, 'Te': 1.38, 'I': 1.39, 'Xe': 1.40,
    'Cs': 2.44, 'Ba': 2.15, 'La': 2.07, 'Hf': 1.75, 'Ta': 1.70, 'W': 1.62,
    'Re': 1.51, 'Os': 1.44, 'Ir': 1.41, 'Pt': 1.36, 'Au': 1.36, 'Hg': 1.32,
    'Tl': 1.45, 'Pb': 1.46, 'Bi': 1.48,
}
METALS = {'Sc','Ti','V','Cr','Mn','Fe','Co','Ni','Cu','Zn','Y','Zr','Nb',
          'Mo','Tc','Ru','Rh','Pd','Ag','Cd','La','Hf','Ta','W','Re','Os',
          'Ir','Pt','Au','Hg','Al','Ga','In','Sn','Tl','Pb','Bi'}

# Bonding-distance tolerance: dist <= (r1+r2) * TOL → bonded
BOND_TOL = 1.30
HAPTO_TOL = 1.45  # slightly looser for hapto M-C
HEADER_RE = re.compile(r'smi\s*=\s*([^\s]+)')


def parse_xyz(xyz_text: str) -> Tuple[List[str], List[Tuple[float, float, float]], Optional[str]]:
    """Returns (symbols, coords, smiles_from_header). Handles both standard
    XYZ (line1=N, line2=comment) and raw-atom-only output from
    smiles_to_xyz_isomers (no header)."""
    lines = xyz_text.splitlines()
    if not lines:
        return [], [], None
    # Detect format: try first line as atom count
    start_idx = 0
    smiles = None
    try:
        n_declared = int(lines[0].strip())
        # Standard XYZ format
        if len(lines) >= 2:
            header = lines[1]
            smi_match = HEADER_RE.search(header)
            smiles = smi_match.group(1) if smi_match else None
        start_idx = 2
    except (ValueError, IndexError):
        # Raw atom format
        start_idx = 0
    syms, coords = [], []
    for i in range(start_idx, len(lines)):
        parts = lines[i].split()
        if len(parts) < 4: continue
        try:
            x, y, z = float(parts[1]), float(parts[2]), float(parts[3])
        except ValueError:
            continue
        syms.append(parts[0])
        coords.append((x, y, z))
    return syms, coords, smiles


def parse_smiles_bonds(smiles: str, heavy_only: bool = True):
    """Returns (rdkit_mol, heavy_symbols, list[(i, j, bond_order)]) or (None, [], []).
    In heavy_only mode (default), Hs are NOT added — heavy-atom indices map 1:1
    to heavy atoms in DELFIN XYZ output (assumed preserved by smiles_converter)."""
    try:
        from rdkit import Chem
        from rdkit.RDLogger import DisableLog
        DisableLog('rdApp.*')
    except ImportError:
        return None, [], []
    try:
        mol = Chem.MolFromSmiles(smiles, sanitize=False)
        if mol is None: return None, [], []
        try:
            mol.UpdatePropertyCache(strict=False)
        except Exception:
            pass
        if heavy_only:
            target_mol = mol  # no AddHs
        else:
            target_mol = Chem.AddHs(mol, addCoords=False, addResidueInfo=False)
        syms = [a.GetSymbol() for a in target_mol.GetAtoms()]
        bonds = []
        for b in target_mol.GetBonds():
            i = b.GetBeginAtomIdx(); j = b.GetEndAtomIdx()
            bt = b.GetBondTypeAsDouble()
            bonds.append((i, j, bt))
        return target_mol, syms, bonds
    except Exception:
        return None, [], []


def dist(a, b):
    return ((a[0]-b[0])**2 + (a[1]-b[1])**2 + (a[2]-b[2])**2) ** 0.5


def bond_threshold(s1: str, s2: str, tol: float = BOND_TOL) -> float:
    r1 = COVALENT_RADII.get(s1, 1.0)
    r2 = COVALENT_RADII.get(s2, 1.0)
    return (r1 + r2) * tol


def analyze_file(xyz_path: Path, smiles_pool: Optional[Dict[str, str]] = None) -> Dict:
    """Returns per-file topology diagnostic record."""
    try:
        with open(xyz_path) as f:
            xyz_text = f.read()
    except Exception as e:
        return {'file': xyz_path.name, 'error': f'READ:{e}'}
    syms, coords, smi_header = parse_xyz(xyz_text)
    if not syms:
        return {'file': xyz_path.name, 'error': 'PARSE_XYZ'}
    # Resolve SMILES: prefer pool lookup (header smi= is often just smiles_id),
    # fall back to header smi= if pool not provided or no match.
    smiles = None
    stem = xyz_path.stem
    # Strip _isoN suffix
    base_stem = re.sub(r'_(iso|conf|isomer)\d+$', '', stem, flags=re.I)
    if smiles_pool:
        smiles = smiles_pool.get(stem) or smiles_pool.get(base_stem) or smiles_pool.get(smi_header)
    if smiles is None:
        # If header field looks like SMILES (contains brackets / no obvious id pattern)
        if smi_header and (any(c in smi_header for c in '[]()=#') or len(smi_header) > 30):
            smiles = smi_header
    if smiles is None:
        return {'file': xyz_path.name, 'error': 'NO_SMILES', 'smi_header': smi_header}
    # Heavy-atom-only mode: parses SMILES without AddHs, indices map 1:1 to
    # heavy atoms in DELFIN XYZ (assuming preserved order).
    mol, smi_syms, smi_bonds = parse_smiles_bonds(smiles, heavy_only=True)
    if mol is None:
        return {'file': xyz_path.name, 'smiles': smiles, 'error': 'SMI_PARSE'}
    # Filter XYZ to heavy atoms only, build mapping xyz_heavy_idx -> xyz_full_idx
    heavy_xyz_idx = [i for i, s in enumerate(syms) if s != 'H']
    heavy_syms = [syms[i] for i in heavy_xyz_idx]
    heavy_coords = [coords[i] for i in heavy_xyz_idx]
    n_smi = len(smi_syms)
    n_heavy = len(heavy_syms)
    if n_smi != n_heavy:
        return {
            'file': xyz_path.name, 'smiles': smiles,
            'n_smi_heavy': n_smi, 'n_xyz_heavy': n_heavy,
            'error': f'HEAVY_COUNT_MISMATCH n_smi={n_smi} n_xyz={n_heavy}',
            'smi_syms': smi_syms[:30],
            'xyz_syms_heavy': heavy_syms[:30],
        }
    # Verify symbol-by-position consistency (DELFIN preserves rdkit heavy order)
    mismatched_positions = []
    for k, (ss, xs) in enumerate(zip(smi_syms, heavy_syms)):
        if ss != xs:
            mismatched_positions.append({'pos': k, 'smi': ss, 'xyz': xs})
    if mismatched_positions:
        # Some elements like [CH] in SMILES vs C in xyz are equivalent; flag only
        # different element symbols
        true_mis = [m for m in mismatched_positions if m['smi'].lstrip('[').rstrip(']').rstrip('+-0123456789') != m['xyz']]
        if true_mis:
            return {
                'file': xyz_path.name, 'smiles': smiles,
                'error': 'ATOM_ORDER_MISMATCH', 'examples': true_mis[:5],
            }
    # Check each SMILES bond against heavy_coords (heavy indices map 1:1)
    missing_bonds = []
    bonded_pairs = set()
    for i, j, bt in smi_bonds:
        si, sj = heavy_syms[i], heavy_syms[j]
        d = dist(heavy_coords[i], heavy_coords[j])
        tol = HAPTO_TOL if (si in METALS or sj in METALS) and bt < 1.5 else BOND_TOL
        thr = bond_threshold(si, sj, tol)
        if d > thr:
            missing_bonds.append({
                'i': i, 'j': j, 'sym_i': si, 'sym_j': sj,
                'dist': round(d, 3), 'thr': round(thr, 3),
                'ratio': round(d/thr, 3), 'bond_order': bt,
            })
        bonded_pairs.add((min(i,j), max(i,j)))
    # Extra heavy-heavy bonds not in SMILES (excl. metal dative bonds)
    extra_bonds = []
    for i in range(n_heavy):
        for j in range(i+1, n_heavy):
            if (i,j) in bonded_pairs: continue
            si, sj = heavy_syms[i], heavy_syms[j]
            if si in METALS or sj in METALS: continue
            d = dist(heavy_coords[i], heavy_coords[j])
            thr = bond_threshold(si, sj, BOND_TOL)
            if d <= thr:
                extra_bonds.append({
                    'i': i, 'j': j, 'sym_i': si, 'sym_j': sj,
                    'dist': round(d, 3), 'thr': round(thr, 3),
                    'ratio': round(d/thr, 3),
                })
    # Hapto-substituent drift: rings of C with M neighbor -> check ring-C-substituent
    hapto_drift = []
    try:
        ri = mol.GetRingInfo()
        for ring in ri.AtomRings():
            if not all(heavy_syms[a] == 'C' for a in ring): continue
            metal_neighbors = set()
            for a in ring:
                for nb in mol.GetAtomWithIdx(a).GetNeighbors():
                    if heavy_syms[nb.GetIdx()] in METALS:
                        metal_neighbors.add(nb.GetIdx())
            if not metal_neighbors: continue
            for a in ring:
                for nb in mol.GetAtomWithIdx(a).GetNeighbors():
                    nb_idx = nb.GetIdx()
                    if nb_idx in ring: continue
                    if nb_idx in metal_neighbors: continue
                    d = dist(heavy_coords[a], heavy_coords[nb_idx])
                    thr = bond_threshold(heavy_syms[a], heavy_syms[nb_idx], BOND_TOL)
                    if d > thr:
                        hapto_drift.append({
                            'ring_atom': a, 'subst_atom': nb_idx,
                            'sym_subst': heavy_syms[nb_idx],
                            'dist': round(d, 3), 'thr': round(thr, 3),
                            'note': f'C{a} (hapto-ring) lost substituent {heavy_syms[nb_idx]}{nb_idx}',
                        })
    except Exception:
        pass
    # Replace top-level syms/n_xyz with heavy view for downstream use
    n_xyz = n_heavy

    return {
        'file': xyz_path.name,
        'smiles': smiles,
        'n_atoms': n_xyz,
        'n_smi_bonds': len(smi_bonds),
        'n_missing_bonds': len(missing_bonds),
        'n_extra_bonds': len(extra_bonds),
        'n_hapto_drift': len(hapto_drift),
        'topology_intact': len(missing_bonds) == 0 and len(extra_bonds) == 0 and len(hapto_drift) == 0,
        'missing_bonds': missing_bonds[:20],
        'extra_bonds': extra_bonds[:20],
        'hapto_drift': hapto_drift[:20],
    }


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('archive_dir')
    ap.add_argument('--smiles-pool', help='Optional pool file id|SMILES to fall back when xyz header lacks smi=')
    ap.add_argument('--limit', type=int, default=0)
    ap.add_argument('--output')
    ap.add_argument('--verbose', action='store_true')
    args = ap.parse_args()

    archive = Path(args.archive_dir)
    if not archive.is_dir():
        print(f"ERROR: not a directory: {archive}")
        return 1

    pool = {}
    if args.smiles_pool:
        with open(args.smiles_pool) as f:
            for line in f:
                line = line.strip()
                if not line or line.startswith('#'): continue
                if '|' not in line: continue
                sid, smi = line.split('|', 1)
                pool[sid] = smi.split('|')[0]  # first | section is SMILES

    files = sorted(archive.glob('*.xyz'))
    if args.limit:
        files = files[:args.limit]

    results = []
    n_intact = n_missing = n_extra = n_drift = 0
    for fp in files:
        rec = analyze_file(fp, smiles_pool=pool)
        results.append(rec)
        if rec.get('topology_intact'):
            n_intact += 1
        if rec.get('n_missing_bonds', 0) > 0:
            n_missing += 1
        if rec.get('n_extra_bonds', 0) > 0:
            n_extra += 1
        if rec.get('n_hapto_drift', 0) > 0:
            n_drift += 1
        if args.verbose:
            print(f"  {fp.name}: missing={rec.get('n_missing_bonds',0)} "
                  f"extra={rec.get('n_extra_bonds',0)} drift={rec.get('n_hapto_drift',0)}")

    summary = {
        'archive': str(archive),
        'n_files': len(results),
        'n_intact': n_intact,
        'n_with_missing': n_missing,
        'n_with_extra': n_extra,
        'n_with_drift': n_drift,
        'pct_intact': round(100*n_intact/max(1,len(results)), 2),
    }
    print("=== TOPOLOGY DIAGNOSTIC SUMMARY ===")
    for k, v in summary.items():
        print(f"  {k}: {v}")

    if args.output:
        with open(args.output, 'w') as f:
            for r in results:
                f.write(json.dumps(r) + '\n')
        print(f"Per-file records: {args.output}")
    return 0


if __name__ == '__main__':
    sys.exit(main())
