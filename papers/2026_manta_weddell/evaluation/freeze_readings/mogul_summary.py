"""mogul_summary.py -- summary of out/mogul_sample/results.jsonl (see mogul_sample.py; post hoc, not registered).

Per tool: frames scored / unscorable / failed, mean and median Mogul realism (share of assessed bonds, angles and
torsions not unusual against the CSD), share of frames below 0.70 (the loop's July threshold), and the paired
difference MANTA - tool in mean realism over the molecules both have scored (bootstrap 95 % CI, 2000 resamples,
fixed seed).  Agreement with WEDDELL, pooled and per tool: AUC of realism for WEDDELL-clean vs not-clean emitted
frame 0 (probability that a clean frame has the higher realism, ties 1/2), and the 2x2 table WEDDELL clean x
realism >= 0.70.
Out: out/mogul_sample/summary.json (+ printed table).
"""
import collections
import json
import os
import random
import statistics as st

H = os.path.dirname(os.path.abspath(__file__))
D = os.path.join(H, "out", "mogul_sample")
THR = 0.70


def auc(pos, neg):
    if not pos or not neg:
        return None
    neg_s = sorted(neg)
    import bisect
    s = 0.0
    for p in pos:
        lo = bisect.bisect_left(neg_s, p)
        hi = bisect.bisect_right(neg_s, p)
        s += lo + 0.5 * (hi - lo)
    return round(s / (len(pos) * len(neg)), 3)


def table(recs):
    t = collections.Counter()
    for r in recs:
        t[("clean" if r["f0c"] else "not_clean", "mogul_ok" if r["realism"] >= THR else "mogul_low")] += 1
    return {f"{a}|{b}": t[(a, b)] for a in ("clean", "not_clean") for b in ("mogul_ok", "mogul_low")}


def main():
    rows = [json.loads(ln) for ln in open(os.path.join(D, "results.jsonl"))]
    last = {}
    for r in rows:  # a later line (re-try) replaces an earlier one; a 180-s timeout of the first pass is no score
        if r["status"] == "unscorable" and "timed out" in str(r.get("err")):
            r = dict(r, status="timeout")
        last[(r["tool"], r["rid"])] = r
    by = collections.defaultdict(list)
    for r in last.values():
        by[r["tool"]].append(r)
    out = {"threshold": THR, "n_sample": len(open(os.path.join(D, "sample.txt")).read().split()), "tools": {}}
    ok_all = [r for r in last.values() if r["status"] == "ok" and r["f0c"] is not None]
    man = {r["rid"]: r["realism"] for r in by.get("manta", []) if r["status"] == "ok"}
    rng = random.Random(20261121)
    for t, rs in sorted(by.items()):
        ok = [r for r in rs if r["status"] == "ok"]
        v = [r["realism"] for r in ok]
        rec = {"n": len(rs), "ok": len(ok), "unscorable": sum(r["status"] == "unscorable" for r in rs),
               "failed": sum(r["status"] not in ("ok", "unscorable") for r in rs),
               "mean": round(st.fmean(v), 3) if v else None, "median": round(st.median(v), 3) if v else None,
               "below_thr_pct": round(100 * sum(x < THR for x in v) / len(v), 1) if v else None,
               "weddell_clean_pct": round(100 * sum(bool(r["f0c"]) for r in ok) / len(ok), 1) if ok else None,
               "auc_clean_vs_not": auc([r["realism"] for r in ok if r["f0c"]],
                                       [r["realism"] for r in ok if r["f0c"] is False]),
               "table": table([r for r in ok if r["f0c"] is not None])}
        if t != "manta" and man:
            pairs = [(man[r["rid"]], r["realism"]) for r in ok if r["rid"] in man]
            if pairs:
                d = [a - b for a, b in pairs]
                bs = sorted(st.fmean(rng.choices(d, k=len(d))) for _ in range(2000))
                rec["paired_manta_minus_tool"] = {"n": len(d), "diff": round(st.fmean(d), 3),
                                                  "ci": [round(bs[49], 3), round(bs[1949], 3)]}
        out["tools"][t] = rec
    out["pooled"] = {"n": len(ok_all), "auc_clean_vs_not": auc([r["realism"] for r in ok_all if r["f0c"]],
                                                              [r["realism"] for r in ok_all if r["f0c"] is False]),
                     "table": table(ok_all)}
    json.dump(out, open(os.path.join(D, "summary.json"), "w"), indent=1, sort_keys=True)
    print(f"{'tool':22s}{'ok':>5s}{'unsc':>6s}{'fail':>6s}{'mean':>7s}{'med':>7s}{'<0.7%':>7s}{'Wclean%':>8s}"
          f"{'AUC':>7s}  paired MANTA-tool")
    for t, r in out["tools"].items():
        p = r.get("paired_manta_minus_tool")
        print(f"{t:22s}{r['ok']:5d}{r['unscorable']:6d}{r['failed']:6d}{r['mean'] or 0:7.3f}{r['median'] or 0:7.3f}"
              f"{r['below_thr_pct'] or 0:7.1f}{r['weddell_clean_pct'] or 0:8.1f}{r['auc_clean_vs_not'] or 0:7.3f}  "
              + (f"{p['diff']:+.3f} [{p['ci'][0]:+.3f}, {p['ci'][1]:+.3f}] n={p['n']}" if p else ""))
    print("pooled:", out["pooled"])


if __name__ == "__main__":
    main()
