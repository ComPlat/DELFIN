
# Paths of the paper's working tree: PAPER_WORKSPACE (default ~/agent_workspace) and PAPER_HOME
# (default ~) replace the absolute locations of the original runs (see papers/2026_manta_weddell/README.md).
def _paper_path(rel, workspace=False):
    import os as _os
    if workspace:
        base = _os.environ.get('PAPER_WORKSPACE') or _os.path.expanduser('~/agent_workspace')
    else:
        base = _os.environ.get('PAPER_HOME') or _os.path.expanduser('~')
    return _os.path.join(base, rel)

import json
R = _paper_path("MANTA2/results", workspace=True)
def L(n): return {r["refcode"]: r for r in json.load(open("%s/rows_%s.json"%(R,n))) if r.get("refcode")}
BASE={"off":L("RVBASEmini_off"),"on":L("RVBASEmini_on")}
CN  ={"off":L("RVCNmini_off"),  "on":L("RVCNmini_on")}
for rc in ("TMC126498","TMC053006","TMC137965"):
    print("="*72); print(rc); print("="*72)
    alle=set()
    for D in (BASE,CN):
        for a in ("off","on"): alle |= set(D[a].get(rc,{}))
    inter = [k for k in sorted(alle) if any(t in k for t in
             ("cn_","ccdc_isomer","n_isomers","n_frames","broken","valid","topo","donor"))]
    print("  %-30s %-13s %-13s %-13s %-13s" % ("Feld","BASE off","BASE on","CN off","CN on"))
    for k in inter:
        v=[BASE["off"].get(rc,{}).get(k),BASE["on"].get(rc,{}).get(k),
           CN["off"].get(rc,{}).get(k),CN["on"].get(rc,{}).get(k)]
        s=[str(x)[:12] for x in v]
        if len(set(s))>1:
            print("  %-30s %-13s %-13s %-13s %-13s" % (k,s[0],s[1],s[2],s[3]))
    print()
