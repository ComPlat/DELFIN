"""Erst GUELTIGKEIT (Mini gegen Voll ohne Schalter), dann die zwei Schalter."""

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
def L(n):
    return {r["refcode"]: r for r in json.load(open("%s/rows_%s.json" % (R, n))) if r.get("refcode")}
VOLL = {"off": L("mirrleg6k_off"), "on": L("mirrleg6k_on")}
BASE = {"off": L("RVBASEmini_off"), "on": L("RVBASEmini_on")}
CN   = {"off": L("RVCNmini_off"),   "on": L("RVCNmini_on")}
BV   = {"off": L("RVBVmini_off"),   "on": L("RVBVmini_on")}
RCS = ["TMC137965","TMC151948","TMC126498","TMC053006","TMC112580","TMC000003","TMC226271","TMC130259"]
F = ["n_isomers_theory","n_isomers_missing","ccdc_isomer_realized","graph_geom_bv_sev",
     "manifold_gate","best_valid_rmsd","n_frames"]

print("="*78); print("(1) GUELTIGKEIT: Mini-Grundlinie gegen VOLLES Archiv, beide Arme"); print("="*78)
schlecht=0; gepr=0
for rc in RCS:
    for arm in ("off","on"):
        v,b = VOLL[arm].get(rc), BASE[arm].get(rc)
        if not v or not b: print("  %-8s %-3s FEHLT" % (rc,arm)); schlecht+=1; continue
        for f in F:
            gepr+=1
            if v.get(f)!=b.get(f):
                print("  ⛔ %-8s %-3s %-22s voll=%s mini=%s"%(rc,arm,f,v.get(f),b.get(f))); schlecht+=1
print("  %d Feldvergleiche, %d Abweichungen" % (gepr,schlecht))
print("  %s" % ("✅ Mini-Archiv reproduziert das volle -- die Abkuerzung ist gueltig."
               if schlecht==0 else "⛔ ABWEICHUNGEN -- die Abkuerzung ist NICHT gueltig."))

for name,D,felder in (("(2) CN_VOTE_VALID_ONLY",CN,["n_isomers_theory","n_isomers_missing","ccdc_isomer_realized"]),
                      ("(3) BV_MANIFOLD_MIN",BV,["graph_geom_bv_sev","manifold_gate","best_valid_rmsd"])):
    print("\n"+"="*78); print(name); print("="*78)
    print("  %-8s %-24s %-17s %-17s" % ("rc","Feld","GRUNDLINIE off->on","MIT SCHALTER off->on"))
    for rc in RCS:
        for f in felder:
            gb,gc = BASE["off"].get(rc,{}).get(f), BASE["on"].get(rc,{}).get(f)
            sb,sc = D["off"].get(rc,{}).get(f), D["on"].get(rc,{}).get(f)
            marke = ""
            if (gb!=gc) and (sb==sc): marke = "   <== DIFFERENZ WEG"
            elif (gb==gc) and (sb!=sc): marke = "   <== NEUE DIFFERENZ"
            print("  %-8s %-24s %-8s->%-8s %-8s->%-8s%s" % (rc,f,gb,gc,sb,sc,marke))
        print()
