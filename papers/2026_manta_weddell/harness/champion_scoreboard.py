#!/usr/bin/env python
"""Overnight side-job (LOW parallelism — must not disturb the 50K run): score the
top champion ARCHIVES vs CCDC on a bounded crystal-having sample → per-archive p50
+ per-refcode best_hist. The 'where we stand vs the real champions' regression map.
Robust: skips failures. Writes docs/champion_scoreboard.tsv."""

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
random.seed(11)
M2=Path(_paper_path("MANTA2", workspace=True)); POOLS=Path(_paper_path("MANTA/POOLS", workspace=True))
CCDC=M2/"ccdc/clean_v2"; PY=loop.PY; SCORER=str(M2/"scorers/csd_rmsd_best_isomer.py")
OUT=M2/"results/_champ_score"; OUT.mkdir(parents=True, exist_ok=True)
SAMPLE=1200          # crystal-having refcodes per archive
TOTAL_CONC=24        # total concurrent scorers (keep low — 50K has priority)

# top substantive champion archives (path under POOLS, archive subdir)
def find_archive(pool):
    p=POOLS/pool
    best=None;bn=0
    for root,dirs,files in os.walk(p):
        n=sum(1 for f in files if f.endswith('.xyz'))
        if n>bn: bn=n; best=root
        if root[len(str(p)):].count(os.sep)>=2: dirs[:]=[]
    return best,bn
TOP=["V2R-50K-2026-06-23","SHIP-DECOLL-LIGRIGID-50K-2026-06-24","SHIP-CAND-50K-2026-06-19",
     "FULLSTACK-DENSECLEAN-f333bcc9-BEST50K-2026-06-18","FULLSTACK-6835621-BEST50K-2026-06-16",
     "19821fb-champion-vollpool","smokes_123a130","golden-6f552e1-fffree-VOLLPOOL50K-2026-06-12",
     "MOGUL-PRIMARY-STABLE-VOLLPOOL50K-bac9070-2026-06-08","HEAD-b25c8b4-loop2-VOLLPOOL50K-2026-06-14"]

jobs=[]   # (archive_label, shard_idx, refcodes, archive_path)
for pool in TOP:
    arc,n=find_archive(pool)
    if not arc or n<200: print(f"skip {pool} (no archive)",flush=True); continue
    rids=[]
    for f in os.listdir(arc):
        if f.endswith('.xyz'):
            rid=f[:-4]
            # archive stems may have prefixes; match a refcode token that has a crystal
            for tok in [rid]+rid.replace('_',' ').replace('-',' ').split():
                if (CCDC/(tok+'.xyz')).exists(): rids.append(tok); break
    rids=list(dict.fromkeys(rids)); random.shuffle(rids); rids=rids[:SAMPLE]
    if not rids: continue
    nshard=3
    for s in range(nshard):
        jobs.append((pool, s, rids[s::nshard], arc))
    print(f"{pool}: {len(rids)} scoreable refcodes, archive {arc.split('/')[-1]}",flush=True)

def run(label,sidx,refs,arc):
    csd=OUT/f"csd_{label}_{sidx}"; csd.mkdir(parents=True,exist_ok=True)
    for r in refs:
        try:(csd/f"{r}.xyz").symlink_to(CCDC/f"{r}.xyz")
        except:pass
    out=OUT/f"rmsd_{label}_{sidx}.csv"
    try: subprocess.run([PY,SCORER,"--csd-dir",str(csd),"--delfin-archive",arc,"--output",str(out),"--timeout","45"],capture_output=True,timeout=14400)
    except Exception: pass
    return label,out

perarch={}
with ThreadPoolExecutor(max_workers=TOTAL_CONC) as ex:
    futs=[ex.submit(run,l,s,r,a) for (l,s,r,a) in jobs if r]
    for f in as_completed(futs):
        label,out=f.result()
        if out and out.exists():
            for row in csv.DictReader([x for x in open(out) if not x.startswith("#")]):
                try: perarch.setdefault(label,{})[row["refcode"]]=float(row["rmsd_heavy"])
                except: pass

# per-archive p50 + best_hist
best_hist={}
with open(M2/"docs/champion_scoreboard.tsv","w") as fh:
    fh.write("archive\tn_scored\tp50_rmsd\trecall@2.0\n")
    for label,d in sorted(perarch.items(), key=lambda kv:-len(kv[1])):
        v=list(d.values())
        fh.write(f"{label}\t{len(v)}\t{round(st.median(v),3) if v else ''}\t{round(sum(x<2 for x in v)/len(v),3) if v else ''}\n")
        for r,x in d.items(): best_hist[r]=min(best_hist.get(r,9e9),x)
with open(M2/"docs/champion_best_hist.tsv","w") as fh:
    fh.write("refcode\tbest_champion_rmsd\n")
    for r,x in sorted(best_hist.items()): fh.write(f"{r}\t{round(x,3)}\n")
print(f"\nDONE champion scoreboard: {len(perarch)} archives, best_hist over {len(best_hist)} refcodes",flush=True)
print("-> docs/champion_scoreboard.tsv + docs/champion_best_hist.tsv",flush=True)
print("DONE_CHAMP_SCOREBOARD",flush=True)
