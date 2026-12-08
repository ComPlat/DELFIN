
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
P=_paper_path("MANTA2/results/pool1k.txt", workspace=True); B=_paper_path("MANTA2/results", workspace=True)
import shutil
for label,on in [("p1k_champ",""),("p1k_union","UFF_UNION")]:
    arc=f"{B}/archive_{label}"; shutil.rmtree(arc,ignore_errors=True)
    b=loop.build(P,arc,config="champion",on=on,nmax=0,parallel=14,per_timeout=300)
    print(f"{label} build:",b,flush=True)
    s=loop.score_ccdc(arc,label); print(f"{label} score:",{k:s[k] for k in ('n','p50','recall_2.0')},flush=True)
print("DONE_POOL1K",flush=True)
