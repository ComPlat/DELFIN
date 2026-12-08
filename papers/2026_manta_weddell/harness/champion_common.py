#!/usr/bin/env python
"""Rigorous prep: score ALL top champion archives on a COMMON 50K-refcode set
(same refcodes for everyone) vs CCDC → best_hist_common. In the morning, current's
50K build is scored on the SAME set → head-to-head regression map vs champions.
Low parallelism (50K build has priority)."""

# Paths of the paper's working tree: PAPER_WORKSPACE (default ~/agent_workspace) and PAPER_HOME
# (default ~) replace the absolute locations of the original runs (see papers/2026_manta_weddell/README.md).
def _paper_path(rel, workspace=False):
    import os as _os
    if workspace:
        base = _os.environ.get('PAPER_WORKSPACE') or _os.path.expanduser('~/agent_workspace')
    else:
        base = _os.environ.get('PAPER_HOME') or _os.path.expanduser('~')
    return _os.path.join(base, rel)

import os, sys, subprocess, csv, statistics as st, random
for v in ("OMP_NUM_THREADS","OPENBLAS_NUM_THREADS","MKL_NUM_THREADS","NUMBA_NUM_THREADS","NUMEXPR_NUM_THREADS"):
    os.environ[v]="1"
sys.path.insert(0,_paper_path("MANTA2/harness", workspace=True)); import loop
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor, as_completed
random.seed(23)
M2=Path(_paper_path("MANTA2", workspace=True)); POOLS=Path(_paper_path("MANTA/POOLS", workspace=True))
CCDC=M2/"ccdc/clean_v2"; PY=loop.PY; SCORER=str(M2/"scorers/csd_rmsd_best_isomer.py")
OUT=M2/"results/_champ_common"; OUT.mkdir(parents=True, exist_ok=True)
# COMMON set: 3000 refcodes from best_50k that have crystals
pool=[l.split("|",1)[0] for l in open(M2/"pools/smiles_pools/best_50k_2026_06_16.txt") if "|" in l]
common=[r for r in pool if (CCDC/f"{r}.xyz").exists()]; random.shuffle(common); common=common[:3000]
(M2/"results/common_refs.txt").write_text("\n".join(common)+"\n")
csd=OUT/"csd_common"; csd.mkdir(exist_ok=True)
for r in common:
    try:(csd/f"{r}.xyz").symlink_to(CCDC/f"{r}.xyz")
    except:pass
print(f"COMMON set: {len(common)} refcodes -> results/common_refs.txt",flush=True)
def find_archive(p):
    pp=POOLS/p; best=None;bn=0
    for root,dirs,files in os.walk(pp):
        n=sum(1 for f in files if f.endswith('.xyz'))
        if n>bn:bn=n;best=root
        if root[len(str(pp)):].count(os.sep)>=2:dirs[:]=[]
    return best
TOP=["V2R-50K-2026-06-23","SHIP-DECOLL-LIGRIGID-50K-2026-06-24","SHIP-CAND-50K-2026-06-19",
     "FULLSTACK-DENSECLEAN-f333bcc9-BEST50K-2026-06-18","FULLSTACK-6835621-BEST50K-2026-06-16",
     "19821fb-champion-vollpool","smokes_123a130","golden-6f552e1-fffree-VOLLPOOL50K-2026-06-12",
     "MOGUL-PRIMARY-STABLE-VOLLPOOL50K-bac9070-2026-06-08","HEAD-b25c8b4-loop2-VOLLPOOL50K-2026-06-14"]
def run(label,arc):
    out=OUT/f"rmsd_{label}.csv"
    try: subprocess.run([PY,SCORER,"--csd-dir",str(csd),"--delfin-archive",arc,"--output",str(out),"--timeout","45"],capture_output=True,timeout=21600)
    except Exception: pass
    return label,out
perarch={}
with ThreadPoolExecutor(max_workers=10) as ex:   # one per archive, each scans 3000 — keep modest
    futs=[]
    for p in TOP:
        a=find_archive(p)
        if a: futs.append(ex.submit(run,p,a))
    for f in as_completed(futs):
        label,out=f.result()
        if out and out.exists():
            for row in csv.DictReader([x for x in open(out) if not x.startswith("#")]):
                try: perarch.setdefault(label,{})[row["refcode"]]=float(row["rmsd_heavy"])
                except: pass
best={}
for label,d in perarch.items():
    for r,x in d.items(): best[r]=min(best.get(r,9e9),x)
with open(M2/"docs/champion_best_hist_common.tsv","w") as fh:
    fh.write("refcode\tbest_champion_rmsd\tn_champs_built\n")
    cnt={}
    for d in perarch.values():
        for r in d: cnt[r]=cnt.get(r,0)+1
    for r,x in sorted(best.items()): fh.write(f"{r}\t{round(x,3)}\t{cnt.get(r,0)}\n")
with open(M2/"docs/champion_common_summary.tsv","w") as fh:
    fh.write("archive\tn_on_common\tp50\n")
    for label,d in sorted(perarch.items(),key=lambda kv:-len(kv[1])):
        v=list(d.values()); fh.write(f"{label}\t{len(v)}\t{round(st.median(v),3) if v else ''}\n")
bv=list(best.values())
print(f"best_hist_common over {len(best)} refcodes: p50={round(st.median(bv),3) if bv else None}  recall@2.0={round(sum(x<2 for x in bv)/len(bv),3) if bv else None}",flush=True)
print("-> docs/champion_best_hist_common.tsv + champion_common_summary.tsv + results/common_refs.txt",flush=True)
print("DONE_CHAMP_COMMON",flush=True)
