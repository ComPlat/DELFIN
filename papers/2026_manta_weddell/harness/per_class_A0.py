#!/usr/bin/env python
"""Per-class A0 breakdown: champion vs quick min-RMSD-vs-CCDC by chemical class.
Answers 'is the quick-beats-MANTA loss systemic or local?' across borane/hapto/
heavy-mg/multi-metal/sigma. Reads results/rmsd_A0.csv + rmsd_A0_quick.csv +
the A0 pool's class structure (40 per class, in order)."""

# Paths of the paper's working tree: PAPER_WORKSPACE (default ~/agent_workspace) and PAPER_HOME
# (default ~) replace the absolute locations of the original runs (see papers/2026_manta_weddell/README.md).
def _paper_path(rel, workspace=False):
    import os as _os
    if workspace:
        base = _os.environ.get('PAPER_WORKSPACE') or _os.path.expanduser('~/agent_workspace')
    else:
        base = _os.environ.get('PAPER_HOME') or _os.path.expanduser('~')
    return _os.path.join(base, rel)

import csv, statistics as st
from pathlib import Path
R=Path(_paper_path("MANTA2/results", workspace=True))
POOL=R/"A0_classbalanced.txt"
CLASSES=["borane-cluster","hapto","heavy-mg-donor","multi-metal","sigma"]; PER=40
# refcode -> class (positional: first 40 borane, next 40 hapto, ...)
rid2cls={}
lines=[l.strip() for l in open(POOL) if l.strip()]
for i,l in enumerate(lines):
    rid=l.split("|",1)[0]; rid2cls[rid]=CLASSES[min(i//PER,len(CLASSES)-1)]
def load(csvf):
    per={}
    if not Path(csvf).exists(): return per
    with open(csvf) as fh:
        body=[x for x in fh if not x.startswith("#")]
    for row in csv.DictReader(body):
        v=row.get("rmsd_heavy")
        try: per[row["refcode"]]=float(v)
        except: pass
    return per
champ=load(R/"rmsd_A0.csv"); quick=load(R/"rmsd_A0_quick.csv")
def stats(vals):
    return (len(vals), round(st.median(vals),3) if vals else None,
            round(sum(v<2.0 for v in vals)/len(vals),3) if vals else None)
print(f"{'class':16} | {'champ n/p50/rec2':>22} | {'quick n/p50/rec2':>22} | champ_better/ties/quick_better (per-refcode)")
print("-"*110)
tot=[0,0,0]
for cls in CLASSES:
    cv=[champ[r] for r in rid2cls if rid2cls[r]==cls and r in champ]
    qv=[quick[r] for r in rid2cls if rid2cls[r]==cls and r in quick]
    cb=ti=qb=0
    for r in rid2cls:
        if rid2cls[r]!=cls: continue
        if r in champ and r in quick:
            d=champ[r]-quick[r]
            if d< -0.1: cb+=1
            elif d> 0.1: qb+=1
            else: ti+=1
    tot[0]+=cb; tot[1]+=ti; tot[2]+=qb
    cn,cp,cr=stats(cv); qn,qp,qr=stats(qv)
    print(f"{cls:16} | {str(cn)+'/'+str(cp)+'/'+str(cr):>22} | {str(qn)+'/'+str(qp)+'/'+str(qr):>22} | {cb}/{ti}/{qb}")
print("-"*110)
print(f"{'TOTAL champ-better/ties/quick-better (tol 0.1A):':<60} {tot[0]}/{tot[1]}/{tot[2]}")
print("(champ-better = MANTA closer to crystal; quick-better = GATE VIOLATION to fix)")
