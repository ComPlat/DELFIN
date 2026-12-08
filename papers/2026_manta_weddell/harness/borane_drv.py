
# Paths of the paper's working tree: PAPER_WORKSPACE (default ~/agent_workspace) and PAPER_HOME
# (default ~) replace the absolute locations of the original runs (see papers/2026_manta_weddell/README.md).
def _paper_path(rel, workspace=False):
    import os as _os
    if workspace:
        base = _os.environ.get('PAPER_WORKSPACE') or _os.path.expanduser('~/agent_workspace')
    else:
        base = _os.environ.get('PAPER_HOME') or _os.path.expanduser('~')
    return _os.path.join(base, rel)

import os,sys,numpy as np
sys.path.insert(0,_paper_path("MANTA2/anchor/delfin_4a7b133e", workspace=True))
from rdkit import RDLogger,Chem; RDLogger.DisableLog("rdApp.*")
from delfin.cli_manta import _apply_construction_env
_apply_construction_env("champion")
for k in os.environ.get("UNSET_FLAGS","").split(","):
    if k.strip(): os.environ.pop("DELFIN_FFFREE_"+k.strip(),None)
for k in os.environ.get("EXTRA_FLAGS","").split(","):
    if k.strip(): os.environ[k.strip()]="1"
import delfin.smiles_converter as sc
iso,e=sc.smiles_to_xyz_isomers(sys.argv[1],apply_uff=True,deterministic=True,quality_mode="fast",max_isomers=3)
if not iso: print("no isomers"); sys.exit()
A=[p for p in (l.split() for l in iso[0][0].splitlines()) if len(p)==4 and p[0].isalpha()]
xs=[p[0] for p in A]; P=np.array([[float(x) for x in p[1:4]] for p in A])
pt=Chem.GetPeriodicTable(); _M=set(range(21,31))|set(range(39,49))|{48}
mi=[i for i,s in enumerate(xs) if pt.GetAtomicNumber(s) in _M]
m=mi[0]; ds=sorted((float(np.linalg.norm(P[m]-P[i])),xs[i]) for i in range(len(xs)) if i!=m and xs[i] not in ("H","B"))
print(" ".join(f"{s}{d:.2f}" for d,s in ds[:4]))
