"""FORENSIC: old champion build (best_V2R, commit ddde3273) vs CURRENT build
(4a7b133e) on the SAME refcode. Intrinsic geometry (alignment-free, frame-0):
bonddev (organic vs cov-sum), metaldev (M-L vs experimental target), clash,
mcoord (vs SMILES expected). If OLD is better -> regression -> diff the commits.
argv: <rid> <smi>  (reads best_V2R/<rid_without_prefix>.xyz)"""

# Paths of the paper's working tree: PAPER_WORKSPACE (default ~/agent_workspace) and PAPER_HOME
# (default ~) replace the absolute locations of the original runs (see papers/2026_manta_weddell/README.md).
def _paper_path(rel, workspace=False):
    import os as _os
    if workspace:
        base = _os.environ.get('PAPER_WORKSPACE') or _os.path.expanduser('~/agent_workspace')
    else:
        base = _os.environ.get('PAPER_HOME') or _os.path.expanduser('~')
    return _os.path.join(base, rel)

import os,sys
os.environ['DELFIN_UI_INLINE']='1'; os.environ['DELFIN_MAX_PROCESS_WORKERS']='2'; os.environ['DELFIN_MAX_THREAD_WORKERS']='2'
sys.path.insert(0,_paper_path('ComPlat/DELFIN')); sys.path.insert(0,_paper_path('quality_framework/scripts', workspace=True))
from rdkit import Chem,RDLogger; RDLogger.DisableLog('rdApp.*')
import numpy as np, delfin.smiles_converter as sc, find_inter_ligand_clash as F
rid,smi=sys.argv[1],sys.argv[2]; COV=F._COV_RADII
ARCH=_paper_path('MANTA/POOLS/V2R-50K-2026-06-23/archive/best_V2R', workspace=True)
PT=Chem.GetPeriodicTable(); _M=set(range(21,31))|set(range(39,49))|set(range(57,81))|set(range(89,104))|{50,51,82,83,49,31,81,52,32,33}
# DERIVED, never copied (2026-08-05) -- see the note in harness/mantavsquick.py.  The hardcoded
# list that stood here shared only 11 names with the real 28-flag champion.
from delfin.cli_manta import _CHAMPION_FLAGS as FLAGS
def champ():
    for f in FLAGS: os.environ['DELFIN_FFFREE_'+f]='1'
    os.environ['DELFIN_FFFREE_BUILDER']='1'; os.environ['DELFIN_FRAME_RANK_FIX']='1'; os.environ['DELFIN_CHIRAL_ENUM']='1'
m0=Chem.MolFromSmiles(smi,sanitize=False); Chem.FastFindRings(m0); hs=[a.GetSymbol() for a in m0.GetAtoms()]
nb={}
for b in m0.GetBonds():
    a,bb=b.GetBeginAtomIdx(),b.GetEndAtomIdx(); nb.setdefault(a,set()).add(bb); nb.setdefault(bb,set()).add(a)
metal_idx=[i for i,s in enumerate(hs) if PT.GetAtomicNumber(s) in _M]
exp_mcoord=len(nb.get(metal_idx[0],())) if metal_idx else 0
def analyze(xyz):
    heavy=[p for p in (l.split() for l in str(xyz).splitlines()) if len(p)==4 and p[0]!='H' and p[0].isalpha()]
    if not heavy: return None
    xs=[p[0] for p in heavy]
    try: P=np.array([[float(p[1]),float(p[2]),float(p[3])] for p in heavy])
    except Exception: return None
    n=len(xs); ismetal=[PT.GetAtomicNumber(s) in _M for s in xs]
    ndev=[]; mdev=[]; clash=0; mcoord=0
    for i in range(n):
        for j in range(i+1,n):
            d=float(np.linalg.norm(P[i]-P[j])); cs=COV.get(xs[i],.9)+COV.get(xs[j],.9)
            if ismetal[i] or ismetal[j]:
                msym=xs[i] if ismetal[i] else xs[j]; dsym=xs[j] if ismetal[i] else xs[i]
                ideal=float(sc._get_ml_bond_length(msym,dsym))
                if d<1.5*ideal: mdev.append(d-ideal)
                if d<1.18*ideal: mcoord+=1
            else:
                if d<0.72*cs: clash+=1
                elif d<1.30*cs: ndev.append(d-cs)
    bd=float(np.sqrt(np.mean(np.square(ndev)))) if ndev else 0.0
    mdv=float(np.sqrt(np.mean(np.square(mdev)))) if mdev else 0.0
    return dict(bonddev=round(bd,3),metaldev=round(mdv,3),mLsign=round(float(np.mean(mdev)),3) if mdev else 0,clash=clash,mcoord=mcoord,nheavy=n)
# OLD: first frame of best_V2R xyz
bare=rid.split('_',1)[-1]
oldp=f'{ARCH}/{bare}.xyz'
old=None
if os.path.exists(oldp):
    L=open(oldp).read().splitlines()
    try:
        N=int(L[0].split()[0]); frame='\n'.join(L[2:2+N])
    except Exception:
        frame='\n'.join(L)
    old=analyze(frame)
# CURRENT
champ()
try:
    iso,err=sc.smiles_to_xyz_isomers(smi, apply_uff=True, collapse_label_variants=False, include_binding_mode_isomers=True, deterministic=True, quality_mode='fast', max_isomers=2)
    cur=analyze(iso[0][0]) if iso else None
except Exception as e: cur=('ERR',str(e)[:40])
print(f'{rid}\texp_mcoord={exp_mcoord}\tOLD(ddde3273)={old}\tCUR(4a7b133e)={cur}')
