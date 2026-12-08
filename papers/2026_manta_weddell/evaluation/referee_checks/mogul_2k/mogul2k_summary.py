#!/usr/bin/env python3
"""mogul2k_summary.py -- analysis 3 (referee C, 29.11.2026): aggregates of the 2000-molecule Mogul sample
(mogul2k_sample.py).  Definitions as the paper's mogul_summary.py / mogul_sample_numbers.py / REVIEW mogul_agreement.py:
  realism        share of assessed bonds, angles, torsions (enough CSD hits) not unusual; one emitted frame 0 per
                 tool and molecule; a later line for the same tool x molecule replaces an earlier one; a timed-out
                 'unscorable' counts as timeout (no score)
  mean, median, below_pct (realism < 0.70), clean_pct (WEDDELL: emitted frame 0 clean, fair digest f0c)
  bond_pct, angle_pct, torsion_pct   unusual / assessed, pooled over the tool's scored frames
  auc            P(realism of a WEDDELL-clean frame > that of a not-clean one), ties 1/2
  paired         MANTA minus tool, mean realism over molecules both scored
Intervals: 95 % percentile bootstrap over MOLECULES (2000 resamples, seed 20261124 as the paper's agreement
statistics); one replicate set shared by all tools, a statistic is recomputed on the molecules of the replicate
that the tool has scored (ratios as ratio of sums).  Complete-case block: molecules every tool scored.
Out: OUT_JSON (aggregates only, no refcodes) + printed table.

usage: mogul2k_summary.py RESULTS_JSONL SAMPLE_TXT OUT_JSON
"""
import bisect
import collections
import json
import random
import statistics as st
import sys

THR = 0.70
SEED = 20261124
NB = 2000
PAPER = {"manta": 0.767, "rxembed": 0.818, "molassembler": 0.37, "mecobi": 0.884, "mecobi_norelax": 0.778,
         "architector": 0.874, "architector_norelax": 0.833}          # curated.mogul_sample <tool>_mean (300)


def auc(pos, neg):
    if not pos or not neg:
        return None
    neg_s = sorted(neg)
    s = 0.0
    for p in pos:
        lo = bisect.bisect_left(neg_s, p)
        hi = bisect.bisect_right(neg_s, p)
        s += lo + 0.5 * (hi - lo)
    return s / (len(pos) * len(neg))


def ci(v):
    v = sorted(x for x in v if x is not None)
    if not v:
        return [None, None]
    return [v[int(0.025 * len(v))], v[min(len(v) - 1, int(0.975 * len(v)))]]


def stats_of(recs):
    """recs: list of ok records (one per molecule, possibly repeated by the bootstrap)."""
    if not recs:
        return None
    v = [r["realism"] for r in recs]
    out = {"mean": st.fmean(v), "below_pct": 100.0 * sum(x < THR for x in v) / len(v),
           "clean_pct": 100.0 * sum(bool(r["f0c"]) for r in recs) / len(recs),
           "auc": auc([r["realism"] for r in recs if r["f0c"]], [r["realism"] for r in recs if r["f0c"] is False])}
    for k, nm in (("bonds", "bond_pct"), ("angles", "angle_pct"), ("torsions", "torsion_pct")):
        a = sum(r[k][0] for r in recs)
        b = sum(r[k][1] for r in recs)
        out[nm] = 100.0 * b / a if a else None
    return out


def main():
    rp, sp, outp = sys.argv[1:4]
    sample = open(sp).read().split()
    last = {}
    for ln in open(rp):
        r = json.loads(ln)
        if r["status"] == "unscorable" and "timed out" in str(r.get("err")):
            r = dict(r, status="timeout")
        last[(r["tool"], r["rid"])] = r
    tools = sorted({t for t, _ in last}, key=lambda t: (t != "manta", t))
    ok = {t: {r: last[(t, r)] for r in sample if (t, r) in last and last[(t, r)]["status"] == "ok"} for t in tools}
    cnt = {t: dict(collections.Counter(last[(t, r)]["status"] for r in sample if (t, r) in last)) for t in tools}
    complete = [r for r in sample if all(r in ok[t] for t in tools)]
    rng = random.Random(SEED)
    reps = [[rng.randrange(len(sample)) for _ in sample] for _ in range(NB)]
    res = {"n_sample": len(sample), "n_complete": len(complete), "threshold": THR, "B": NB, "seed": SEED,
           "status": cnt, "tools": {}, "complete_case": {}}
    for blkname, mols in (("tools", sample), ("complete_case", complete)):
        idx = {r: i for i, r in enumerate(mols)}
        mreps = reps if blkname == "tools" else [[rng.randrange(len(mols)) for _ in mols] for _ in range(NB)]
        for t in tools:
            recs = [ok[t][r] for r in mols if r in ok[t]]
            est = stats_of(recs)
            if est is None:
                continue
            est["n_scored"] = len(recs)
            est["median"] = st.median([x["realism"] for x in recs])
            boots = collections.defaultdict(list)
            for rep in mreps:
                rr = [ok[t][mols[i]] for i in rep if mols[i] in ok[t]]
                b = stats_of(rr) or {}
                for k, v in b.items():
                    boots[k].append(v)
            for k in list(boots):
                est[k + "_ci"] = ci(boots[k])
            if t != "manta":
                pairs = [mols[i] for i in range(len(mols)) if mols[i] in ok[t] and mols[i] in ok["manta"]]
                d = {r: ok["manta"][r]["realism"] - ok[t][r]["realism"] for r in pairs}
                if d:
                    pi = {r: idx[r] for r in d}
                    bd = []
                    for rep in mreps:
                        xs = [d[mols[i]] for i in rep if mols[i] in d]
                        bd.append(st.fmean(xs) if xs else None)
                    est["paired_manta_minus_tool"] = {"n": len(d), "diff": st.fmean(d.values()), "ci": ci(bd)}
                    del pi
            est["paper_300_mean"] = PAPER.get(t)
            res[blkname][t] = est
    # pooled agreement over all tools (each tool x molecule one frame)
    allr = [ok[t][r] for t in tools for r in sample if r in ok[t]]
    pa = auc([x["realism"] for x in allr if x["f0c"]], [x["realism"] for x in allr if x["f0c"] is False])
    bpa = []
    for rep in reps:
        rr = [ok[t][sample[i]] for t in tools for i in rep if sample[i] in ok[t]]
        bpa.append(auc([x["realism"] for x in rr if x["f0c"]], [x["realism"] for x in rr if x["f0c"] is False]))
    tab = collections.Counter(("clean" if x["f0c"] else "not_clean", "mogul_ok" if x["realism"] >= THR else "mogul_low")
                              for x in allr)
    res["pooled"] = {"n_frames": len(allr), "auc": pa, "auc_ci": ci(bpa),
                     "table": {f"{a}|{b}": tab[(a, b)] for a in ("clean", "not_clean") for b in ("mogul_ok", "mogul_low")}}
    json.dump(res, open(outp, "w"), indent=1, sort_keys=True)
    f = lambda x, n=3: "  -  " if x is None else f"{x:.{n}f}"  # noqa: E731
    print(f"sample {len(sample)}, complete {len(complete)}; pooled AUC {f(pa)} [{f(res['pooled']['auc_ci'][0])}, "
          f"{f(res['pooled']['auc_ci'][1])}] over {len(allr)} frames")
    for blk in ("tools", "complete_case"):
        print(f"== {blk}")
        print(f"{'tool':20s}{'n':>6s}{'mean':>7s}{'95% CI':>16s}{'<0.7%':>7s}{'bond%':>7s}{'angle%':>8s}{'tors%':>7s}"
              f"{'Wcl%':>6s}{'AUC':>7s}{'95% CI':>16s}  MANTA-tool [CI]   paper300")
        for t, e in res[blk].items():
            p = e.get("paired_manta_minus_tool")
            print(f"{t:20s}{e['n_scored']:6d}{f(e['mean']):>7s} [{f(e['mean_ci'][0])}, {f(e['mean_ci'][1])}]"
                  f"{f(e['below_pct'], 1):>7s}{f(e['bond_pct'], 1):>7s}{f(e['angle_pct'], 1):>8s}{f(e['torsion_pct'], 1):>7s}"
                  f"{f(e['clean_pct'], 1):>6s}{f(e['auc']):>7s} [{f(e['auc_ci'][0])}, {f(e['auc_ci'][1])}]  "
                  + (f"{p['diff']:+.3f} [{p['ci'][0]:+.3f}, {p['ci'][1]:+.3f}]" if p else " " * 22)
                  + f"   {f(e['paper_300_mean'])}")


if __name__ == "__main__":
    main()
