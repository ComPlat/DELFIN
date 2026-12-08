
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
R=_paper_path("MANTA2/results", workspace=True)
def L(n): return {r["refcode"]:r for r in json.load(open("%s/rows_%s.json"%(R,n))) if r.get("refcode")}
S={"BASE":("RVBASEmini_off","RVBASEmini_on"),
   "CN(alt)":("RVCNmini_off","RVCNmini_on"),
   "CN+Rueckf":("RVCN2mini_off","RVCN2mini_on"),
   "CN+GEOM":("RVCG_mini_off","RVCG_mini_on"),
   "NACHGEB.":("RVCG2_mini_off","RVCG2_mini_on")}
D={k:(L(a),L(b)) for k,(a,b) in S.items()}
for rc in ("TMC126498","TMC137965","TMC151948","TMC053006","TMC130259","TMC112580","TMC000003","TMC226271"):
    print("="*78); print(rc); print("="*78)
    print("  %-12s %-26s %-12s %-12s" % ("Variante","ccdc_isomer_fp off->on","realized","theory/cnq"))
    for k in S:
        o,n = D[k][0].get(rc,{}), D[k][1].get(rc,{})
        fp = "%s -> %s" % (str(o.get("ccdc_isomer_fp"))[:11], str(n.get("ccdc_isomer_fp"))[:11])
        rz = "%s->%s" % (o.get("ccdc_isomer_realized"), n.get("ccdc_isomer_realized"))
        th = "%s->%s" % (o.get("n_isomers_theory"), n.get("n_isomers_theory"))
        src = o.get("cn_vote_source") or "-"
        print("  %-12s %-26s %-12s %-12s  %s" % (k, fp, rz, th, src))
    print()
