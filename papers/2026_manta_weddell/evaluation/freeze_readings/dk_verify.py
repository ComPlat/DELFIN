#!/usr/bin/env python3
"""dk_verify.py -- timing sample, cost fit, finish-time estimate and exactness check for dk_shard.py (24.11.2026).

    dk_verify.py sample  DIR N_RANDOM N_HEAVY SEED OUT.ids   random systems + heavy ones (top 5 % of the estimate,
                                                             without the 15 heaviest), sorted ids
    dk_verify.py fit     DIR [SUB]                           per-system wall time of singleton shards (SUB/times.tsv)
                                                             -> nnls fit on dk_shard.shard_feats (1, MB, c, c^2, c^2 h^2)
                                                             -> DIR/fit.json (c = min(clean, 1000), h = heavy atoms)
    dk_verify.py predict DIR WORKERS START_ISO [--sorted-rid] [--elapsed-now]
                                                             list-schedule simulation of all systems on WORKERS cores:
                                                             --sorted-rid = distinct.py's own order (imap_unordered,
                                                             chunksize 1, sorted rid), else heaviest first
    dk_verify.py compare REF.json TEST.json [--subset]       per-system results byte-identical (json of each value)?
                                                             --subset: only the systems TEST has
"""
import heapq
import json
import random
import sys
from datetime import datetime, timedelta, timezone
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import dk_shard as S  # noqa: E402

def feats(k):
    return S.shard_feats(k)

def cmd_sample(d, nr, nh, seed, out):
    K = S.shard_read_kosten(d)
    ids = sorted(K)
    rng = random.Random(int(seed))
    pick = set(rng.sample(ids, int(nr)))
    order = sorted(ids, key=lambda r: (-K[r]["est"], r))
    top = [r for r in order[15:max(16, len(order) // 20)] if r not in pick]
    pick |= set(rng.sample(top, min(int(nh), len(top))))
    Path(out).write_text("".join(r + "\n" for r in sorted(pick)))
    print(f"{len(pick)} systems -> {out}; heavy picks from estimate ranks 16..{len(order) // 20}")

def cmd_fit(d, sub="verify"):
    from scipy.optimize import nnls
    d = Path(d)
    K = S.shard_read_kosten(d)
    plan = {ln.split("\t")[0]: ln.split("\t")[3] for ln in open(d / sub / "plan.tsv").read().splitlines()[1:]}
    X, y, ids = [], [], []
    for ln in open(d / sub / "times.tsv").read().splitlines():
        sh, n, _e, dt, _t = ln.split("\t")
        if n != "1":
            continue
        rid = plan[sh]
        X.append(feats(K[rid]))
        y.append(float(dt))
        ids.append(rid)
    X, y = np.array(X), np.array(y)
    coef, _ = nnls(X, y)
    p = X @ coef
    print(f"{len(y)} systems; coef {coef.round(6).tolist()}; sum measured {y.sum():.0f} s, fitted {p.sum():.0f} s; "
          f"median |rel err| {np.median(np.abs(p - y) / np.maximum(y, 1)):.2f}")
    big = np.argsort(-y)[:8]
    for i in big:
        k = K[ids[i]]
        print(f"   {ids[i]}  measured {y[i]:8.1f} s  fitted {p[i]:8.1f} s  clean {k['nc']} heavy {k['h']} "
              f"MB {k['bytes'] / 1e6:.0f}")
    json.dump({"coef": coef.tolist(), "n": len(y)}, open(d / "fit.json", "w"))

def cmd_predict(d, workers, start, sorted_rid=False):
    d = Path(d)
    assert (d / "fit.json").exists(), "run fit first"
    K = S.shard_read_kosten(d)
    ids = sorted(K)
    t = {r: K[r]["est"] for r in ids}
    order = ids if sorted_rid else sorted(ids, key=lambda r: -t[r])
    h = [0.0] * int(workers)
    heapq.heapify(h)
    for r in order:
        heapq.heappush(h, heapq.heappop(h) + t[r])
    span = max(h)
    t0 = datetime.fromisoformat(start)
    tot = sum(t.values())
    top = sorted(ids, key=lambda r: -t[r])[:5]
    print(f"{d.name}: {len(ids)} systems, total {tot / 3600:.1f} core-h, heaviest "
          + ", ".join(f"{r} {t[r] / 3600:.2f} h" for r in top))
    print(f"   {workers} workers, {'sorted-rid order' if sorted_rid else 'heaviest first'}: makespan "
          f"{span / 3600:.1f} h -> finish {(t0 + timedelta(seconds=span)).astimezone(timezone.utc):%Y-%m-%d %H:%M} UTC")

def cmd_compare(ref, test, subset=False):
    a, b = json.load(open(ref)), json.load(open(test))
    ra, rb = next(iter(a["res"].values())), next(iter(b["res"].values()))
    if subset:                 # test covers only part of ref (e.g. the finished shards of a stopped plan)
        assert set(rb) <= set(ra), "test has systems ref lacks"
        ra = {r: ra[r] for r in rb}
        a = dict(a, systems=sorted(rb))
    same_sys = sorted(ra) == sorted(rb) and sorted(a["systems"]) == sorted(b["systems"])
    diff = [r for r in ra if json.dumps(ra[r]) != json.dumps(rb.get(r))]
    print(f"systems ref {len(ra)} test {len(rb)} same set {same_sys}; thr {a['thr']} vs {b['thr']}; "
          f"keys top-level {sorted(a)} vs {sorted(b)}; per-system byte-identical {len(ra) - len(diff)}/{len(ra)}")
    if diff:
        print("   DIFFER: " + ", ".join(diff[:20]))
    sys.exit(0 if same_sys and not diff and a["thr"] == b["thr"] and sorted(a) == sorted(b) else 1)

if __name__ == "__main__":
    a = sys.argv
    if a[1] == "sample":
        cmd_sample(*a[2:7])
    elif a[1] == "fit":
        cmd_fit(*a[2:4])
    elif a[1] == "predict":
        cmd_predict(a[2], a[3], a[4], "--sorted-rid" in a)
    elif a[1] == "compare":
        cmd_compare(a[2], a[3], "--subset" in a)
    else:
        sys.exit(__doc__)
