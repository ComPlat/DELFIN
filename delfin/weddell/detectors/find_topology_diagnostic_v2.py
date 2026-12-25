"""Per-bond topology diagnostic v2 (Welle-3 T8.2, 2026-05-15).

v1 bugs fixed:
  (1) multi-frame XYZ files: v1 reads ALL atoms as one frame (HEAVY_COUNT_MISMATCH).
      v2 splits frames using N-atom header marker.
  (2) BOND_TOL=1.30 false-flags non-bonded halide pairs (Br-Br 3.02 Å in
      see-saw Td, Cl-Cl 2.85 Å in SQ trans). v2 uses element-pair-aware
      thresholds: halide-halide gets TOL=1.10 (true r1+r2 covalent only).
  (3) v1 has no per-bond category. v2 labels each bond as
      {'sigma_ml','hapto_mc','mm','organic','halide_pair'} for accuracy table.

Frame splitting: standard XYZ multi-frame format
  line0: N (atom count)
  line1: header (smi=...)
  lines 2..N+1: atoms
  next: line N+2 = N, line N+3 = header, etc.

Usage:
  python find_topology_diagnostic_v2.py <archive_dir>
    --smiles-pool <pool.txt>    optional id|SMILES mapping (header strips '_isoN')
    --gold-mode                 use gold_standard/xyz fixed mapping
    --limit N                   process first N files
    --output <jsonl>            write per-frame records (1 line per frame)
"""
import argparse, json, re, sys
from pathlib import Path
from typing import Dict, List, Tuple, Optional

COVALENT_RADII = {  # Pyykko 2009
    'H':0.31,'He':0.28,'Li':1.28,'Be':0.96,'B':0.84,'C':0.76,'N':0.71,'O':0.66,
    'F':0.57,'Ne':0.58,'Na':1.66,'Mg':1.41,'Al':1.21,'Si':1.11,'P':1.07,'S':1.05,
    'Cl':1.02,'Ar':1.06,'K':2.03,'Ca':1.76,'Sc':1.70,'Ti':1.60,'V':1.53,'Cr':1.39,
    'Mn':1.39,'Fe':1.32,'Co':1.26,'Ni':1.24,'Cu':1.32,'Zn':1.22,'Ga':1.22,'Ge':1.20,
    'As':1.19,'Se':1.20,'Br':1.20,'Kr':1.16,'Rb':2.20,'Sr':1.95,'Y':1.90,'Zr':1.75,
    'Nb':1.64,'Mo':1.54,'Tc':1.47,'Ru':1.46,'Rh':1.42,'Pd':1.39,'Ag':1.45,'Cd':1.44,
    'In':1.42,'Sn':1.39,'Sb':1.39,'Te':1.38,'I':1.39,'Xe':1.40,'Cs':2.44,'Ba':2.15,
    'La':2.07,'Hf':1.75,'Ta':1.70,'W':1.62,'Re':1.51,'Os':1.44,'Ir':1.41,'Pt':1.36,
    'Au':1.36,'Hg':1.32,'Tl':1.45,'Pb':1.46,'Bi':1.48,
}
METALS = {'Sc','Ti','V','Cr','Mn','Fe','Co','Ni','Cu','Zn','Y','Zr','Nb','Mo','Tc',
          'Ru','Rh','Pd','Ag','Cd','La','Hf','Ta','W','Re','Os','Ir','Pt','Au','Hg',
          'Al','Ga','In','Sn','Tl','Pb','Bi'}
HALIDES = {'F','Cl','Br','I'}
BOND_TOL_ORG = 1.20      # organic C-C/C-N/C-O default
BOND_TOL_ML  = 1.30      # M-L sigma
BOND_TOL_MC_HAPTO = 1.45 # M-C hapto-ring
BOND_TOL_HALIDE_PAIR = 1.05  # Br-Br/Cl-Cl non-bonded gate (tighter to avoid FP)
HEADER_RE = re.compile(r'smi\s*=\s*([^\s]+)')


def parse_xyz_frames(xyz_text: str):
    """Yield (frame_idx, symbols, coords, smi_id) for each frame in a multi-frame XYZ."""
    lines = xyz_text.splitlines()
    i, fidx = 0, 0
    while i < len(lines):
        if not lines[i].strip():
            i += 1; continue
        try:
            n = int(lines[i].strip())
        except ValueError:
            i += 1; continue
        if i + 1 >= len(lines): break
        header = lines[i+1]
        m = HEADER_RE.search(header)
        smi_id = m.group(1) if m else None
        syms, coords = [], []
        for k in range(i+2, min(i+2+n, len(lines))):
            parts = lines[k].split()
            if len(parts) < 4: continue
            try: x,y,z = float(parts[1]), float(parts[2]), float(parts[3])
            except ValueError: continue
            syms.append(parts[0]); coords.append((x,y,z))
        if syms:
            yield fidx, syms, coords, smi_id
            fidx += 1
        i += 2 + n


def parse_smiles_heavy(smi):
    """Returns (mol, heavy_syms, [(i,j,bt)]) using heavy-atom-only parse."""
    try:
        from rdkit import Chem
        from rdkit.RDLogger import DisableLog; DisableLog('rdApp.*')
    except ImportError: return None, [], []
    try:
        mol = Chem.MolFromSmiles(smi, sanitize=False)
        if mol is None: return None, [], []
        try: mol.UpdatePropertyCache(strict=False)
        except Exception: pass
        syms = [a.GetSymbol() for a in mol.GetAtoms()]
        bonds = [(b.GetBeginAtomIdx(), b.GetEndAtomIdx(), b.GetBondTypeAsDouble())
                 for b in mol.GetBonds()]
        return mol, syms, bonds
    except Exception: return None, [], []


def dist(a, b): return ((a[0]-b[0])**2+(a[1]-b[1])**2+(a[2]-b[2])**2) ** 0.5

def bond_category(si, sj, bt):
    """Classify each SMILES bond: sigma_ml | hapto_mc | mm | organic."""
    if si in METALS and sj in METALS: return 'mm'
    if si in METALS or sj in METALS:
        # hapto if dative-style low bond order OR aromatic in ring (bt < 1.5)
        return 'hapto_mc' if bt < 1.5 and ((si=='C' and sj in METALS) or (sj=='C' and si in METALS)) else 'sigma_ml'
    return 'organic'

def bond_threshold(si, sj, category):
    r1 = COVALENT_RADII.get(si, 1.0); r2 = COVALENT_RADII.get(sj, 1.0)
    if category == 'hapto_mc': tol = BOND_TOL_MC_HAPTO
    elif category == 'sigma_ml': tol = BOND_TOL_ML
    elif si in HALIDES and sj in HALIDES: tol = BOND_TOL_HALIDE_PAIR
    else: tol = BOND_TOL_ORG
    return (r1 + r2) * tol


def _tdv2_identity_fidelity_on():
    import os
    return os.environ.get("DELFIN_EYE_IDENTITY_MAP_FIDELITY", "0") == "1"


def analyze_frame(syms, coords, smiles):
    """Per-frame: SMILES-bonds vs heavy-XYZ. Categorizes each bond."""
    mol, smi_syms, smi_bonds = parse_smiles_heavy(smiles)
    if mol is None: return {'error': 'SMI_PARSE'}
    heavy_xyz_idx = [i for i,s in enumerate(syms) if s != 'H']
    heavy_syms = [syms[i] for i in heavy_xyz_idx]
    heavy_coords = [coords[i] for i in heavy_xyz_idx]
    import os as _os
    if _os.environ.get("WEDDELL2_INVARIANT", "0") == "1":
        from delfin.weddell.detectors.invariant_topology import analyze_frame_invariant
        _mol, _syms, _bonds = parse_smiles_heavy(smiles)
        if _mol is None:
            return {"error": "SMI_PARSE"}
        return analyze_frame_invariant(_syms, _bonds, heavy_syms, heavy_coords)
    if len(smi_syms) != len(heavy_syms):
        return {'error': f'HEAVY_COUNT_MISMATCH smi={len(smi_syms)} xyz={len(heavy_syms)}'}
    mismatch = [(k, ss, xs) for k,(ss,xs) in enumerate(zip(smi_syms, heavy_syms))
                if ss.lstrip('[').rstrip(']').rstrip('+-0123456789') != xs]
    if mismatch:
        return {'error': 'ATOM_ORDER_MISMATCH', 'examples': mismatch[:3]}
    # Per-bond check + categorization
    cat_stats = {}  # cat -> {ok, missing}
    missing, bonded = [], set()
    for i,j,bt in smi_bonds:
        si, sj = heavy_syms[i], heavy_syms[j]
        cat = bond_category(si, sj, bt)
        d = dist(heavy_coords[i], heavy_coords[j])
        thr = bond_threshold(si, sj, cat)
        cs = cat_stats.setdefault(cat, {'ok':0,'missing':0,'n':0})
        cs['n'] += 1
        if d > thr:
            cs['missing'] += 1
            missing.append({'i':i,'j':j,'sym_i':si,'sym_j':sj,'cat':cat,
                            'dist':round(d,3),'thr':round(thr,3),'ratio':round(d/thr,3),'bt':bt})
        else:
            cs['ok'] += 1
        bonded.add((min(i,j), max(i,j)))
    # The element sequence alone is NO proof of the identity map (17.09.2026, one reference crystal: a pure-carbon
    # cage with element-sorted atoms passed ATOM_ORDER and reported 15 missing + 15 extra bonds on
    # a clean crystal).  A faithful map realises >= 90 % of the organic SMILES bonds; below that the
    # frame is not mis-built but mis-MAPPED.  Dark switch DELFIN_EYE_IDENTITY_MAP_FIDELITY (default 0).
    if _tdv2_identity_fidelity_on():
        _n_org = sum(1 for i, j, bt in smi_bonds if heavy_syms[i] not in METALS and heavy_syms[j] not in METALS)
        _n_org_missing = sum(1 for mm in missing if mm['sym_i'] not in METALS and mm['sym_j'] not in METALS)
        if _n_org > 0 and (_n_org - _n_org_missing) / _n_org < 0.90:
            return {'error': 'MAPPING_UNFAITHFUL', 'fidelity': round((_n_org - _n_org_missing) / _n_org, 3)}
    # Extras (non-metal pairs only; metal coords handled via dative/sigma_ml already)
    extra = []
    n_h = len(heavy_syms)
    for i in range(n_h):
        for j in range(i+1, n_h):
            if (i,j) in bonded: continue
            si, sj = heavy_syms[i], heavy_syms[j]
            if si in METALS or sj in METALS: continue
            d = dist(heavy_coords[i], heavy_coords[j])
            # Use halide-pair-aware threshold (key v2 fix)
            cat = 'halide_pair' if (si in HALIDES and sj in HALIDES) else 'organic'
            thr = bond_threshold(si, sj, cat)
            if d <= thr:
                extra.append({'i':i,'j':j,'sym_i':si,'sym_j':sj,'cat':'extra_'+cat,
                              'dist':round(d,3),'thr':round(thr,3),'ratio':round(d/thr,3)})
    return {
        'n_heavy': n_h, 'n_smi_bonds': len(smi_bonds),
        'n_missing': len(missing), 'n_extra': len(extra),
        'intact': (len(missing)==0 and len(extra)==0),
        'cat_stats': cat_stats,
        'missing': missing[:15], 'extra': extra[:15],
    }


def load_smiles_pool(path):
    pool = {}
    with open(path) as f:
        for line in f:
            line = line.strip()
            if not line or line.startswith('#'): continue
            if '|' not in line: continue
            sid, smi = line.split('|', 1)
            pool[sid.strip()] = smi.split('|')[0].strip()
    return pool


def load_gold_mapping(gold_set_path):
    pool = {}
    with open(gold_set_path) as f:
        for line in f:
            line = line.strip()
            if not line or line.startswith('#'): continue
            parts = line.split('|')
            if len(parts) >= 2: pool[parts[0]] = parts[1]
    return pool


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('archive_dir')
    ap.add_argument('--smiles-pool')
    ap.add_argument('--gold-mode', action='store_true')
    ap.add_argument('--limit', type=int, default=0)
    ap.add_argument('--output')
    ap.add_argument('--verbose', action='store_true')
    args = ap.parse_args()

    arc = Path(args.archive_dir)
    if not arc.is_dir():
        print(f"ERROR: not a directory: {arc}"); return 1

    pool = {}
    if args.smiles_pool:
        pool = load_smiles_pool(args.smiles_pool)
    if args.gold_mode:
        pool = load_gold_mapping(Path(__file__).parent.parent/'gold_standard'/'gold_set.txt')

    files = sorted(arc.glob('*.xyz'))
    if args.limit: files = files[:args.limit]

    records, n_frames, n_intact, n_err = [], 0, 0, 0
    agg_cats = {}  # cat -> {ok, missing}
    for fp in files:
        try: text = fp.read_text()
        except Exception as e:
            n_err += 1; records.append({'file': fp.name, 'error': f'READ:{e}'}); continue
        stem = fp.stem
        base = re.sub(r'_(iso|conf|isomer)\d+$', '', stem, flags=re.I)
        for fidx, syms, coords, smi_id in parse_xyz_frames(text):
            # Resolve SMILES from pool via stem/base/smi_id; fallback to header if SMILES-looking
            smi = pool.get(stem) or pool.get(base) or pool.get(smi_id)
            if smi is None and smi_id and (any(c in smi_id for c in '[]()=#') or len(smi_id) > 30):
                smi = smi_id
            if smi is None:
                n_err += 1
                records.append({'file': fp.name, 'frame': fidx, 'error': 'NO_SMILES', 'smi_id': smi_id})
                continue
            rec = analyze_frame(syms, coords, smi)
            rec['file'] = fp.name; rec['frame'] = fidx
            if 'error' not in rec:
                n_frames += 1
                if rec['intact']: n_intact += 1
                for cat, cs in rec['cat_stats'].items():
                    agg = agg_cats.setdefault(cat, {'ok':0,'missing':0,'n':0})
                    agg['ok'] += cs['ok']; agg['missing'] += cs['missing']; agg['n'] += cs['n']
            else:
                n_err += 1
            records.append(rec)
            if args.verbose:
                print(f"  {fp.name}@f{fidx}: m={rec.get('n_missing',-1)} e={rec.get('n_extra',-1)} "
                      f"intact={rec.get('intact','?')}")

    print("=== TOPOLOGY DIAGNOSTIC v2 SUMMARY ===")
    print(f"  archive: {arc}")
    print(f"  files: {len(files)}  frames_ok: {n_frames}  errors: {n_err}")
    print(f"  intact: {n_intact} / {n_frames}  ({100*n_intact/max(1,n_frames):.2f}%)")
    print("  per-category accuracy:")
    for cat, cs in sorted(agg_cats.items()):
        if cs['n'] == 0: continue
        print(f"    {cat:14s}  n={cs['n']:6d}  ok={cs['ok']:6d}  miss={cs['missing']:5d}  "
              f"({100*cs['ok']/cs['n']:.2f}% correct)")

    if args.output:
        with open(args.output, 'w') as f:
            for r in records: f.write(json.dumps(r) + '\n')
        print(f"records → {args.output}")
    return 0


if __name__ == '__main__':
    sys.exit(main())
