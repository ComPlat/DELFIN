"""Dead-simple robust cross-process determinism check. For each refcode, run K=2
INDEPENDENT subprocess builds via buildone.py (deterministic=True = my fix, cifix
inline, pinned workers) and compare the sha12 it prints. Streams each verdict so a
stall never loses progress. Classifies IDENTICAL / NONDET(sha differs) /
FAIL(<2 builds) / SLOW(timeout)."""

# Paths of the paper's working tree: PAPER_WORKSPACE (default ~/agent_workspace) and PAPER_HOME
# (default ~) replace the absolute locations of the original runs (see papers/2026_manta_weddell/README.md).
def _paper_path(rel, workspace=False):
    import os as _os
    if workspace:
        base = _os.environ.get('PAPER_WORKSPACE') or _os.path.expanduser('~/agent_workspace')
    else:
        base = _os.environ.get('PAPER_HOME') or _os.path.expanduser('~')
    return _os.path.join(base, rel)

import subprocess, sys, os
from concurrent.futures import ThreadPoolExecutor, as_completed
BEST = _paper_path("MANTA/SMILES_POOLS/best_50k_2026_06_16.txt", workspace=True)
B = _paper_path("MANTA/OVERNIGHT_A_2026_06_29_DETERMINISM/buildone.py", workspace=True)
PY = _paper_path("micromamba/envs/delfin/bin/python")
N = int(os.environ.get("N", "120")); STRIDE = int(os.environ.get("STRIDE", "37"))
TO = int(os.environ.get("TO", "90")); MAXW = int(os.environ.get("MAXW", "16"))
K = int(os.environ.get("K", "2"))
rows = [l.split("|", 1)[0] for l in open(BEST) if "|" in l][::STRIDE][:N]
print(f"det-check N={len(rows)} K={K} timeout={TO}s workers={MAXW}", flush=True)

def one_build(rid):
    try:
        r = subprocess.run([PY, "-u", B, rid, "1"], capture_output=True, text=True, timeout=TO)
        for ln in r.stdout.splitlines():
            p = ln.split()
            if len(p) == 3 and p[0].replace(".", "").isdigit():
                return (p[2], int(p[1]))  # (sha12, n_iso)
        return None
    except subprocess.TimeoutExpired:
        return "TIMEOUT"

def work(rid):
    res = [one_build(rid) for _ in range(K)]
    if any(r == "TIMEOUT" for r in res):
        return rid, "SLOW", res
    res = [r for r in res if r]
    if len(res) < 2:
        return rid, "FAIL", res
    shas = {r[0] for r in res}; ns = {r[1] for r in res}
    if len(shas) == 1:
        return rid, "IDENTICAL", res[0]
    return rid, ("NONDET-COUNT" if len(ns) > 1 else "NONDET-COORD"), res

from collections import Counter
tally = Counter(); nondet = []
with ThreadPoolExecutor(max_workers=MAXW) as ex:
    futs = [ex.submit(work, r) for r in rows]
    done = 0
    for f in as_completed(futs):
        rid, verdict, res = f.result()
        tally[verdict] += 1; done += 1
        if verdict.startswith("NONDET"):
            nondet.append((rid, res))
            print(f"  [{verdict}] {rid}: {res}", flush=True)
        if done % 20 == 0:
            print(f"  ...{done}/{len(rows)}  {dict(tally)}", flush=True)
print(f"\n=== DET-CHECK TALLY (N={len(rows)}, K={K}) ===", flush=True)
for k, v in tally.most_common():
    print(f"  {k:14s} {v}", flush=True)
built = tally['IDENTICAL'] + sum(v for k, v in tally.items() if k.startswith('NONDET'))
print(f"\nBYTE-ID rate among BUILT (excl FAIL/SLOW): {tally['IDENTICAL']}/{built} "
      f"= {100.0*tally['IDENTICAL']/built:.1f}%" if built else "no builds", flush=True)
print(f"NONDETERMINISTIC refcodes: {[r for r,_ in nondet]}", flush=True)
print("DONE", flush=True)
