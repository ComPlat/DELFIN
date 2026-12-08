
# Paths of the paper's working tree: PAPER_WORKSPACE (default ~/agent_workspace) and PAPER_HOME
# (default ~) replace the absolute locations of the original runs (see papers/2026_manta_weddell/README.md).
def _paper_path(rel, workspace=False):
    import os as _os
    if workspace:
        base = _os.environ.get('PAPER_WORKSPACE') or _os.path.expanduser('~/agent_workspace')
    else:
        base = _os.environ.get('PAPER_HOME') or _os.path.expanduser('~')
    return _os.path.join(base, rel)

import sys,subprocess,csv,statistics as st,os
for v in ("OMP_NUM_THREADS","OPENBLAS_NUM_THREADS","MKL_NUM_THREADS","NUMBA_NUM_THREADS"): os.environ[v]="1"
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor,as_completed
M2=Path(_paper_path("MANTA2", workspace=True));PY=_paper_path("micromamba/envs/delfin/bin/python")
SCORER=str(M2/"scorers/csd_rmsd_best_isomer.py"); CSD=str(M2/"results/_champ_common/csd_common")
OUT=M2/"results/_cur_env";OUT.mkdir(parents=True,exist_ok=True)
def score(label,arc,nshard=32):
    rids=[l.strip() for l in open(M2/"results/common_refs.txt") if l.strip()]
    shards=[rids[i::nshard] for i in range(nshard)]
    def one(i,sh):
        cdir=OUT/f"csd_{label}_{i}";cdir.mkdir(exist_ok=True)
        for r in sh:
            src=Path(CSD)/f"{r}.xyz"
            if src.exists():
                try:(cdir/f"{r}.xyz").symlink_to(src)
                except:pass
        o=OUT/f"{label}_{i}.csv"
        try:subprocess.run([PY,SCORER,"--csd-dir",str(cdir),"--delfin-archive",arc,"--output",str(o),"--timeout","45"],capture_output=True,timeout=7200)
        except:pass
        return o
    vals={}
    with ThreadPoolExecutor(max_workers=nshard) as ex:
        for f in as_completed([ex.submit(one,i,s) for i,s in enumerate(shards) if s]):
            o=f.result()
            if o and o.exists():
                for row in csv.DictReader([x for x in open(o) if not x.startswith('#')]):
                    try:vals[row["refcode"]]=float(row["rmsd_heavy"])
                    except:pass
    return vals
cur=score("cur",str(M2/"results/archive_50k_champ")); uni=score("uni",str(M2/"results/archive_50k_union"))
best={}
for l in open(M2/"docs/champion_best_hist_common.tsv").read().splitlines()[1:]:
    p=l.split("\t");
    if len(p)>=2:
        try:best[p[0]]=float(p[1])
        except:pass
common=[r for r in best if r in cur]
cwin=sum(1 for r in common if cur[r]<best[r]-0.1); close=sum(1 for r in common if abs(cur[r]-best[r])<=0.1); clos=sum(1 for r in common if cur[r]>best[r]+0.1)
print(f"current-50K on common: n={len(cur)} p50={round(st.median(list(cur.values())),3)}")
print(f"union-50K on common:   n={len(uni)} p50={round(st.median(list(uni.values())),3) if uni else None}")
print(f"champion-envelope best_hist p50={round(st.median([best[r] for r in common]),3)} (n={len(common)})")
print(f"current vs envelope (both present {len(common)}): current-better {cwin}  tie {close}  envelope-better {clos}")
uc=[r for r in best if r in uni]
uw=sum(1 for r in uc if uni[r]<best[r]-0.1); ul=sum(1 for r in uc if uni[r]>best[r]+0.1)
print(f"UNION vs envelope (both {len(uc)}): union-better {uw}  envelope-better {ul}  union p50 {round(st.median([uni[r] for r in uc]),3)} vs env {round(st.median([best[r] for r in uc]),3)}")
print("DONE_ENV")
