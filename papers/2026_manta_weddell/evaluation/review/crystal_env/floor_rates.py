"""floor_rates.py FILE [FILE ...] -- crystal flag rate of paired_floor.py outputs: crystals read, errors, crystals with
n_hard > 0 (share of the read ones), median / p95 time per crystal, and the hard finding types that flag (count of
crystals).  Aggregates only (no refcodes).  Several files -> also the pooled rate."""
import collections
import json
import statistics as st
import sys


def fr_one(path):
    recs = [json.loads(ln) for ln in open(path) if ln.strip()]
    ok = [r for r in recs if "error" not in r]
    flag = [r for r in ok if r["n_hard"] > 0]
    ty = collections.Counter(t for r in flag for t in r["hard_types"])
    ts = sorted(r["t"] for r in recs)
    return {"n": len(recs), "errors": len(recs) - len(ok), "flagged": len(flag),
            "rate_pct": round(100 * len(flag) / len(ok), 2) if ok else None,
            "t_median_s": round(st.median(ts), 2), "t_p95_s": round(ts[int(0.95 * (len(ts) - 1))], 2),
            "t_sum_s": round(sum(ts)), "hard_types": dict(ty.most_common(12))}


def main():
    tot_n = tot_f = 0
    for p in sys.argv[1:]:
        r = fr_one(p)
        tot_n += r["n"] - r["errors"]
        tot_f += r["flagged"]
        print(p.split("/")[-1], json.dumps(r))
    if len(sys.argv) > 2:
        print("pooled", tot_f, "/", tot_n, round(100 * tot_f / tot_n, 2), "%")


if __name__ == "__main__":
    main()
