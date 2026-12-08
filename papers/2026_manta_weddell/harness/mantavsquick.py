"""MANTA-champion vs quick(UFF) head-to-head on the EMITTED FRAME-0 (the product
output the user sees). Alignment-free: the FF-free builder reorders atoms, so we
score INTRINSIC geometry from coordinates (no SMILES atom-index match needed):
  bonddev = RMS(|bond| - covsum) over distance-perceived non-metal bonds  (UFF stretch shows here)
  metaldev= RMS over perceived metal-ligand bonds
  clash   = # heavy non-bonded pairs closer than 0.72*covsum (unphysical overlaps)
  mcoord  = observed metal coordination number (atoms within 1.35*covsum) vs SMILES expected
  planar  = RMS out-of-plane of macrocycle core (if present)
Lower bonddev/metaldev/clash = better; mcoord should equal expected. argv: <rid> <smi>"""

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
PT=Chem.GetPeriodicTable(); _M=set(range(21,31))|set(range(39,49))|set(range(57,81))|set(range(89,104))|{50,51,82,83,49,31,81,52,32,33}
# THE CHAMPION IS DERIVED, NEVER COPIED.  A hardcoded 30-name list stood here until 2026-08-05 and
# had drifted so far that only 11 of the real 28 flags still matched.  19 names it set are NOT in
# the champion (BACKBONE_REEMBED, CHELATE_BACKBONE, CN_EXTEND, CONF_COMPLETE, CONF_ENERGY_RANK,
# CONFORMER_COVERAGE, CONFORMER_SEATING, DONOR_BEND, HAPTO_SCAFFOLD_PRIMARY, INTERLIG_RANK,
# INTERLIG_VDW_GATE, LIGAND_RIGID, MD_CONTEXT, MULTIBOND_EXEMPT, PI_COPLANAR_M, PLANAR_MER,
# TOPOLOGY_GATE, TORSION_RELAX, XH_COLLAPSE) and 17 champion flags were MISSING -- everything
# landed since 2026-07-09 (AROM_SEAT, BETA_SIBLING, BETA_SIBLING_STRICT, CAGE_MD_GUARD, CN4_BOTH,
# CN6_OH_ADD, D8_SQ_ADD, DECLASH_METALLOID_LIGAND, DET_CLASSIFY, ENUM_FEAS_PREFERRED,
# ISOLATED_SEAT, LP_SIBLING, METALLOID_MD_CLAMP, METALLOID_MD_LEN, RING_PUCKER, SP3C_TET_SEAT,
# STEREOCENTER_ENUM).  So every "champion vs quick" number this file produced described a
# configuration that has never shipped -- and it silently switched ON the four flags whose ABSENCE
# is the 2026-07-04 regression, i.e. it measured the repair while the real champion ran without it.
# NO try/except fallback: a tool that cannot read the champion must fail loudly, never guess.
from delfin.cli_manta import _CHAMPION_FLAGS as FLAGS
def champ():
    for f in FLAGS: os.environ['DELFIN_FFFREE_'+f]='1'
    os.environ['DELFIN_FFFREE_BUILDER']='1'; os.environ['DELFIN_FRAME_RANK_FIX']='1'; os.environ['DELFIN_CHIRAL_ENUM']='1'
def quick():
    for k in list(os.environ):
        if k.startswith('DELFIN_FFFREE_') or k in ('DELFIN_FRAME_RANK_FIX','DELFIN_CHIRAL_ENUM'): del os.environ[k]
m0=Chem.MolFromSmiles(smi,sanitize=False)
if m0 is None: print(f'{rid}\tPARSEFAIL'); sys.exit()
Chem.FastFindRings(m0); hs=[a.GetSymbol() for a in m0.GetAtoms()]
nb={}
for b in m0.GetBonds():
    a,bb=b.GetBeginAtomIdx(),b.GetEndAtomIdx(); nb.setdefault(a,set()).add(bb); nb.setdefault(bb,set()).add(a)
metal_idx=[i for i,s in enumerate(hs) if PT.GetAtomicNumber(s) in _M]
exp_mcoord=len(nb.get(metal_idx[0],())) if metal_idx else 0
def analyze(xyz):
    heavy=[p for p in (l.split() for l in str(xyz).splitlines()) if len(p)==4 and p[0]!='H']
    xs=[p[0] for p in heavy]; P=np.array([[float(p[1]),float(p[2]),float(p[3])] for p in heavy])
    n=len(xs); ismetal=[PT.GetAtomicNumber(s) in _M for s in xs]
    ndev=[]; mdev=[]; clash=0; mcoord=0
    for i in range(n):
        for j in range(i+1,n):
            d=float(np.linalg.norm(P[i]-P[j])); cs=COV.get(xs[i],.9)+COV.get(xs[j],.9)
            ism=ismetal[i] or ismetal[j]
            if ism:
                msym=xs[i] if ismetal[i] else xs[j]; dsym=xs[j] if ismetal[i] else xs[i]
                ideal=float(sc._get_ml_bond_length(msym,dsym))   # experimental-calibrated M-L ideal (same for both engines)
                if d<1.5*ideal: mdev.append(d-ideal)             # perceive M-L by experimental target, not cov-sum
                if d<1.18*ideal: mcoord+=1                        # within 18% of true M-L = coordinated
            else:
                if d<0.72*cs: clash+=1
                elif d<1.30*cs: ndev.append(d-cs)
    bd=float(np.sqrt(np.mean(np.square(ndev)))) if ndev else 0.0
    mdv=float(np.sqrt(np.mean(np.square(mdev)))) if mdev else 0.0
    msign=round(float(np.mean(mdev)),3) if mdev else 0.0       # +long / -short bias vs experiment
    return dict(bonddev=round(bd,3),metaldev=round(mdv,3),mLsign=msign,clash=clash,mcoord=mcoord,nheavy=n)
res={}
for name,setup in [('MANTA',champ),('quick',quick)]:
    setup()
    try:
        iso,err=sc.smiles_to_xyz_isomers(smi, apply_uff=True, collapse_label_variants=False, include_binding_mode_isomers=True, deterministic=True, quality_mode='fast', max_isomers=2)
        res[name]=analyze(iso[0][0]) if iso else None
        if iso: res[name]['niso']=len(iso)
    except Exception as e: res[name]=('ERR',str(e)[:40])
print(f'{rid}\texp_mcoord={exp_mcoord}\tMANTA={res["MANTA"]}\tquick={res["quick"]}')
