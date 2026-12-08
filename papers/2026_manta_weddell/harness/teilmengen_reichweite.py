"""523 Systeme, jedes elfte: Reichweite und Kollateral von CN+GEOM.

Zwei GETRENNTE Fragen, die nie vermischt werden duerfen:
  REICHWEITE  wie viele Systeme lesen ueberhaupt anders?      (je Arm, Schalter gegen Basis)
  TORWIRKUNG  wie aendert sich das off->on-URTEIL?            (das zaehlt fuer die Landung)
"""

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
BO,BN = L("mirrleg6k_off"), L("mirrleg6k_on")          # Basis (volles Archiv)
SO,SN = L("RVSUB_off"),     L("RVSUB_on")              # mit CN+GEOM, 523er Teilmenge
gem = sorted(set(SO) & set(SN) & set(BO) & set(BN))
print("Teilmenge: %d Systeme in allen vier Zeilendateien" % len(gem))

def flach(d,p=""):
    o={}
    for k,v in d.items():
        q=p+k
        if isinstance(v,dict): o.update(flach(v,q+"."))
        elif isinstance(v,(list,tuple)): o[q]=json.dumps(v,sort_keys=True)
        else: o[q]=v
    return o

# ---------- REICHWEITE: liest der Schalter das System anders? ----------
an_off = [rc for rc in gem if flach(BO[rc])!=flach(SO[rc])]
an_on  = [rc for rc in gem if flach(BN[rc])!=flach(SN[rc])]
beide  = set(an_off)|set(an_on)
print("\nREICHWEITE (Schalter aendert die Lesart)")
print("  off-Arm  %3d von %d (%.1f %%)" % (len(an_off),len(gem),100.0*len(an_off)/len(gem)))
print("  on-Arm   %3d von %d (%.1f %%)" % (len(an_on),len(gem),100.0*len(an_on)/len(gem)))
print("  vereinigt %3d von %d (%.1f %%)  -> auf 6000 ~%d"
      % (len(beide),len(gem),100.0*len(beide)/len(gem),round(6000.0*len(beide)/len(gem))))

# ---------- TORWIRKUNG: die vier Faehigkeitsterme, off->on ----------
CAPS=["ccdc_isomer_realized","ccdc_pucker_realized","ccdc_backbone_realized",
      "ccdc_arrangement_realized","stereo_config_realized","topo_correct_frame"]
def verlust(O,N,feld):
    return [rc for rc in gem if O[rc].get(feld) is True and N[rc].get(feld) is not True]
def gebaut(r):
    t,m=r.get("n_isomers_theory"),r.get("n_isomers_missing")
    return (t-m) if isinstance(t,int) and isinstance(m,int) else None
def iso_lost(O,N):
    out=[]
    for rc in gem:
        a,b=gebaut(O[rc]),gebaut(N[rc])
        if a is not None and b is not None and b<a: out.append(rc)
    return out
print("\nTORWIRKUNG -- off gegen on, BASIS vs MIT SCHALTERN")
print("  %-28s %8s %8s   %s" % ("Term","BASIS","SCHALTER","Delta"))
for f in CAPS:
    b,s = len(verlust(BO,BN,f)), len(verlust(SO,SN,f))
    print("  %-28s %8d %8d   %+d%s" % (f,b,s,s-b," <== SCHLECHTER" if s>b else ""))
b,s = len(iso_lost(BO,BN)), len(iso_lost(SO,SN))
print("  %-28s %8d %8d   %+d%s" % ("gebaute Isomere gesunken",b,s,s-b," <== SCHLECHTER" if s>b else ""))

# ---------- KOLLATERAL: zerstoert der Schalter eine Lesart im SELBEN Arm? ----------
print("\nKOLLATERAL (Schalter macht eine Faehigkeit im SELBEN Arm unlesbar)")
for f in CAPS:
    k=[rc for rc in gem if BO[rc].get(f) is True and SO[rc].get(f) is not True]
    if k: print("  ⛔ %-26s off-Arm: %d Systeme  %s" % (f,len(k),k[:6]))
none_neu=[rc for rc in gem if BO[rc].get("ccdc_isomer_fp") is not None
          and SO[rc].get("ccdc_isomer_fp") is None]
print("  ccdc_isomer_fp wird UNLESBAR (off-Arm): %d %s" % (len(none_neu),none_neu[:6]))
