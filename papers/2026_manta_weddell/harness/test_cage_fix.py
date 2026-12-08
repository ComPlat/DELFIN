
# Paths of the paper's working tree: PAPER_WORKSPACE (default ~/agent_workspace) and PAPER_HOME
# (default ~) replace the absolute locations of the original runs (see papers/2026_manta_weddell/README.md).
def _paper_path(rel, workspace=False):
    import os as _os
    if workspace:
        base = _os.environ.get('PAPER_WORKSPACE') or _os.path.expanduser('~/agent_workspace')
    else:
        base = _os.environ.get('PAPER_HOME') or _os.path.expanduser('~')
    return _os.path.join(base, rel)

import sys; sys.path.insert(0,_paper_path("MANTA2/harness", workspace=True)); import loop
import numpy as np, shutil
from rdkit import Chem; from pathlib import Path
pt=Chem.GetPeriodicTable(); _M=set(range(21,31))|set(range(39,49))|set(range(57,81))|set(range(89,104))|{48}
CCDC=Path(_paper_path("MANTA2/ccdc/clean_v2", workspace=True))
def env(path):
    L=Path(path).read_text().splitlines()
    try:N=int(L[0].split()[0]);L=L[2:2+N]
    except:pass
    A=[l.split() for l in L if len(l.split())==4 and l.split()[0].isalpha()]
    xs=[a[0] for a in A]; P=np.array([[float(a[1]),float(a[2]),float(a[3])] for a in A])
    mi=[i for i,s in enumerate(xs) if pt.GetAtomicNumber(s) in _M]
    if not mi: return "no metal"
    m=mi[0]; ds=sorted((float(np.linalg.norm(P[m]-P[i])),xs[i]) for i in range(len(xs)) if i!=m and xs[i]!='H' and xs[i]!='B')
    return xs[m]+"-donor: "+" ".join(f"{s}{d:.2f}" for d,s in ds[:6])
for label,on in [("OFF",""),("ON","CAGE_SHELL")]:
    arc=f"results/_cage_{label}"; shutil.rmtree(arc,ignore_errors=True)
    b=loop.build("results/test_borane.txt",arc,config="champion",on=on,nmax=3,parallel=3,per_timeout=180)
    print(f"=== CAGE_SHELL {label} (build {b}) ===")
    for r in ("TMC009015","TMC000983","TMC000986"):
        f=Path(arc)/f"{r}.xyz"
        if f.exists(): print(f"  {r} MANTA: {env(f)}")
        cr=CCDC/f"{r}.xyz"
        if label=="OFF" and cr.exists(): print(f"  {r} CCDC : {env(cr)}")
