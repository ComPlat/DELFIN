"""runtime_analysis.py --results DIR [--pools P1,P2] [--boot 2000] [--no-bootstrap] [--paper] -- evaluation of the runtime
measurement (status_rep*.jsonl, noop_rep*.jsonl from slurm/laufzeit.sbatch or smoke/lz_smoke.sh).

Per tool and rep, and pooled over reps (entry value = mean of its reps):
  n, ok / empty / fail / timeout (timeouts enter every time statistic AT THE LIMIT -- a lower bound -- and are
  listed separately), wall and CPU seconds per entry (median, mean, p90), seconds per frame (sum over ok entries /
  frames of ok entries), CPU/wall (thread check; > 1.05 means more than one core was busy), max RSS.
Agreement rep1 vs rep2: per-entry ratio wall_rep2/wall_rep1 (median, p10, p90, share outside +-10 %), status
  agreement, frame-count agreement, byte identity of the xyz (sha256).
Paired per-entry ratios: every tool against MANTA (entries ok in both), median and molecule bootstrap CI.
Bootstrap over molecules (one molecule one vote, ANALYSE_2026_10_20_ml_targets/skripte/_molw.py; molecule = RDKit
  canonical SMILES of the input from the freeze pools): a molecule's value = mean over its entries; molecules are
  resampled with replacement (fixed seed); 95 % percentile intervals of median, mean, s/frame and the ratio to MANTA.
No-op: process wall and CPU of the import-only runs (start + imports), median per tool.
--paper: frame counts of the paper calib runs next to the measured ones (same code path must give the same counts).
Writes DIR/analyse.json and prints the tables."""
import argparse
import glob
import json
import math
import os
import pwd
import random
import sys
from collections import defaultdict

AW = os.path.join(pwd.getpwuid(os.getuid()).pw_dir, "agent_workspace")
sys.path.insert(0, f"{AW}/ANALYSE_2026_10_20_ml_targets/skripte")
TOOLS = ["manta", "architector", "molsimplify", "mace", "molassembler", "rxembed", "mecobi_xtb", "mecobi_norelax"]
POOLS = [f"{AW}/justus_batch/RUN_2026_10_manta/inputs/freeze/server.txt",
         f"{AW}/justus_batch/RUN_2026_10_manta/inputs/freeze/cluster.txt"]


def lz_q(v, q):
    v = sorted(v)
    if not v:
        return float("nan")
    k = (len(v) - 1) * q
    f, c = math.floor(k), math.ceil(k)
    return v[f] if f == c else v[f] + (v[c] - v[f]) * (k - f)


def lz_mean(v):
    return sum(v) / len(v) if v else float("nan")


def lz_load(results):
    S = defaultdict(dict)        # (tool, rep) -> rid -> rec
    N = defaultdict(list)        # tool -> noop recs
    meta = defaultdict(list)
    for f in sorted(glob.glob(os.path.join(results, "status_rep*.jsonl"))):
        for ln in open(f):
            try:
                j = json.loads(ln)
            except ValueError:
                continue
            if j.get("kind") == "system" and j.get("wall_s") is None:
                meta["driver_error"].append({k: j.get(k) for k in ("tool", "rep", "rid", "tool_status")})
            elif j.get("kind") == "system":
                S[(j["tool"], j["rep"])][j["rid"]] = j
            else:
                meta[j.get("kind")].append({k: j.get(k) for k in ("tool", "rep", "host", "job", "t_unix", "cpuinfo",
                                                                 "seed", "n", "todo")})
    for f in sorted(glob.glob(os.path.join(results, "noop_rep*.jsonl"))):
        for ln in open(f):
            try:
                j = json.loads(ln)
            except ValueError:
                continue
            N[j["tool"]].append(j)
    return S, N, meta


def lz_stats(recs, limit):
    wall = [(r.get("timeout_s") or limit) if r["status"] == "timeout" else r["wall_s"] for r in recs]  # timeout = its limit (lower bound)
    cpu = [r["cpu_s"] for r in recs]
    ok = [r for r in recs if r["status"] == "ok"]
    fr = sum(r["n_frames"] for r in ok)
    ratio = [r["cpu_s"] / r["wall_s"] for r in recs if r["wall_s"] > 0.5]
    st = defaultdict(int)
    for r in recs:
        st[r["status"]] += 1
    return {"n": len(recs), "status": dict(st), "timeout_pct": round(100.0 * st["timeout"] / len(recs), 2) if recs else None,
            "wall_median": lz_q(wall, .5), "wall_mean": lz_mean(wall), "wall_p90": lz_q(wall, .9),
            "cpu_median": lz_q(cpu, .5), "cpu_mean": lz_mean(cpu), "cpu_p90": lz_q(cpu, .9),
            "wall_per_frame": (sum(r["wall_s"] for r in ok) / fr) if fr else None,
            "cpu_per_frame": (sum(r["cpu_s"] for r in ok) / fr) if fr else None,
            "frames_per_ok_entry": fr / len(ok) if ok else None,
            "cpu_wall_median": lz_q(ratio, .5), "cpu_wall_p99": lz_q(ratio, .99),
            "rss_median_mb": lz_q([r["maxrss_kb"] / 1024 for r in recs], .5),
            "rss_max_mb": max((r["maxrss_kb"] / 1024 for r in recs), default=None),
            "timeouts": sorted(r["rid"] for r in recs if r["status"] == "timeout"),
            "time_share_bound": sorted(r["rid"] for r in recs if (r.get("time_share_exceeded") or 0) > 0),
            "hosts": sorted({r["host"] for r in recs}), "load1_median": lz_q([r["load1"] for r in recs], .5)}


def lz_pooled(S, tool, reps):
    """entry -> pooled record (mean of reps' wall/cpu; status ok only if ok in every rep)."""
    out = {}
    have = [S[(tool, r)] for r in reps if (tool, r) in S]
    if not have:
        return out
    ids = set.intersection(*[set(h) for h in have])
    for rid in ids:
        rs = [h[rid] for h in have]
        sts = {r["status"] for r in rs}
        st = "timeout" if "timeout" in sts else ("ok" if sts == {"ok"} else sorted(sts)[0])
        out[rid] = {"rid": rid, "status": st, "wall_s": lz_mean([r["wall_s"] for r in rs]),
                    "cpu_s": lz_mean([r["cpu_s"] for r in rs]), "maxrss_kb": max(r["maxrss_kb"] for r in rs),
                    "n_frames": rs[0]["n_frames"], "host": ",".join(sorted({r["host"] for r in rs})),
                    "load1": lz_mean([r["load1"] for r in rs]), "timeout_s": rs[0].get("timeout_s"),
                    "time_share_exceeded": max((r.get("time_share_exceeded") or 0) for r in rs)}
    return out


def lz_rep_agreement(a, b):
    ids = sorted(set(a) & set(b))
    rat = [b[r]["wall_s"] / a[r]["wall_s"] for r in ids
           if a[r]["status"] == b[r]["status"] == "ok" and a[r]["wall_s"] > 0.5]
    cr = [b[r]["cpu_s"] / a[r]["cpu_s"] for r in ids
          if a[r]["status"] == b[r]["status"] == "ok" and a[r]["cpu_s"] > 0.5]
    same_st = sum(a[r]["status"] == b[r]["status"] for r in ids)
    same_fr = sum(a[r]["n_frames"] == b[r]["n_frames"] for r in ids)
    same_b = sum(1 for r in ids if a[r].get("xyz_sha256") and a[r].get("xyz_sha256") == b[r].get("xyz_sha256"))
    both_out = sum(1 for r in ids if a[r].get("xyz_sha256") and b[r].get("xyz_sha256"))
    return {"n": len(ids), "wall_ratio_median": lz_q(rat, .5), "wall_ratio_p10": lz_q(rat, .1),
            "wall_ratio_p90": lz_q(rat, .9), "share_outside_10pct": (sum(1 for x in rat if abs(math.log(x)) > math.log(1.1))
                                                                     / len(rat)) if rat else None,
            "cpu_ratio_median": lz_q(cr, .5), "status_same": same_st, "frames_same": same_fr,
            "bytes_same": same_b, "both_with_output": both_out}


def lz_molecules(ids, pools):
    try:
        from rdkit import Chem
        if Chem.MolFromSmiles("CCO") is None:
            raise RuntimeError("RDKit does not parse")
        import _molw
        mol = _molw.molecule_of(pools, ids)
        return {r: mol.get(r, r) for r in ids}, "_molw.molecule_of (RDKit canonical SMILES)"
    except Exception as e:  # noqa: BLE001
        return {r: r for r in ids}, f"FALLBACK one entry = one molecule ({type(e).__name__}: {e})"


def lz_mol_values(recs, mol, field):
    by = defaultdict(list)
    for rid, r in recs.items():
        by[mol[rid]].append(r[field])
    return {m: lz_mean(v) for m, v in by.items()}


def lz_boot(T, mol, B, seed, ref="manta"):
    """T: tool -> pooled recs.  Molecule bootstrap of median/mean wall, s/frame, ratio to ref."""
    rng = random.Random(seed)
    mols = sorted({mol[r] for recs in T.values() for r in recs})
    per = {}
    for t, recs in T.items():
        w = lz_mol_values(recs, mol, "wall_s")
        okr = {r: x for r, x in recs.items() if x["status"] == "ok"}
        fw = lz_mol_values(okr, mol, "wall_s")
        ff = lz_mol_values(okr, mol, "n_frames")
        rr = {}
        if ref in T and t != ref:
            byr = defaultdict(list)
            for rid, x in recs.items():
                y = T[ref].get(rid)
                if y and x["status"] == "ok" and y["status"] == "ok" and x["wall_s"] > 0 and y["wall_s"] > 0:
                    byr[mol[rid]].append(math.log(x["wall_s"] / y["wall_s"]))
            rr = {m: lz_mean(v) for m, v in byr.items()}
        per[t] = (w, fw, ff, rr)

    def lz_stat(t, sample):
        w, fw, ff, rr = per[t]
        wv = [w[m] for m in sample if m in w]
        fs = sum(fw[m] for m in sample if m in fw)
        fn = sum(ff[m] for m in sample if m in ff)
        rv = [rr[m] for m in sample if m in rr]
        return (lz_q(wv, .5), lz_mean(wv), fs / fn if fn else float("nan"),
                math.exp(lz_q(rv, .5)) if rv else float("nan"))
    point = {t: lz_stat(t, mols) for t in per}
    boots = {t: [] for t in per}
    for _ in range(B):
        s = [mols[rng.randrange(len(mols))] for _ in mols]
        for t in per:
            boots[t].append(lz_stat(t, s))
    out = {}
    for t in per:
        cols = list(zip(*boots[t])) if boots[t] else [[]] * 4
        out[t] = {}
        for i, k in enumerate(("wall_median", "wall_mean", "wall_per_frame", "ratio_to_manta")):
            v = [x for x in cols[i] if x == x]
            out[t][k] = {"point": point[t][i], "ci95": [lz_q(v, .025), lz_q(v, .975)] if v else None}
        ranks = []
        for b in range(B):
            meds = sorted((boots[u][b][0], u) for u in per)
            ranks.append([u for _, u in meds].index(t) + 1)
        out[t]["rank_by_median"] = {"point": sorted((point[u][0], u) for u in per).index((point[t][0], t)) + 1,
                                    "share_rank1": sum(1 for x in ranks if x == 1) / B if B else None}
    return out, len(mols)


def lz_paper_frames(ids):
    """frame counts of the paper calib runs (status records; MANTA: frzdet_a archive)."""
    out = defaultdict(dict)
    for t, f in (("rxembed", "KONKURRENZ_RXEMBED/runner/out/rxembed_calib_v3b/status.jsonl"),        # v3 paper forms (16.11.)
                 ("molassembler", "KONKURRENZ_MOLASSEMBLER/runner/out/molassembler_calib_v3/status.jsonl"),
                 ("mecobi_xtb", "KONKURRENZ_MECOBI/runner/out/mecobi_calib_v3/status.jsonl"),
                 ("mecobi_norelax", "KONKURRENZ_MECOBI/runner/out/mecobi_norelax_calib_v3b/status.jsonl")):
        for ln in open(os.path.join(AW, f)):
            if ln.startswith("{"):
                j = json.loads(ln)
                out[t][j["rid"]] = j.get("n_frames", 0) or 0
    for t in ("architector", "molsimplify", "mace"):
        for f in glob.glob(f"{AW}/justus_returned/runs_2026_10/{t}_calib/out/*/chunk_*/run_summary.jsonl"):
            for ln in open(f):
                if ln.startswith("{"):
                    j = json.loads(ln)
                    out[t][j["refcode"]] = j.get("n_frames", 0) or 0
    arc = f"{AW}/MANTA2/results/archive_manta_frzdet_a_srv"
    for rid in ids:
        p = os.path.join(arc, rid + ".xyz")
        n = 0
        if os.path.exists(p):
            with open(p) as fh:
                for ln in fh:
                    if " frame" in ln and ln.startswith(rid):
                        n += 1
        out["manta"][rid] = n
    return out


def lz_fmt(x, nd=2):
    return "-" if x is None or (isinstance(x, float) and x != x) else (f"{x:.{nd}f}" if isinstance(x, float) else str(x))


def lz_main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--results", required=True)
    ap.add_argument("--pools", default=",".join(POOLS))
    ap.add_argument("--boot", type=int, default=2000)
    ap.add_argument("--seed", type=int, default=20261115)
    ap.add_argument("--no-bootstrap", action="store_true")
    ap.add_argument("--paper", action="store_true")
    ap.add_argument("--limit", type=float, default=21600, help="fallback; each record carries its own timeout_s")
    a = ap.parse_args()
    S, N, meta = lz_load(a.results)
    reps = sorted({r for (_, r) in S})
    tools = [t for t in TOOLS if any((t, r) in S for r in reps)]
    res = {"reps": reps, "tools": tools, "per_rep": {}, "pooled": {}, "rep_agreement": {}, "noop": {},
           "blocks": meta.get("block_start", [])}
    print(f"Results {a.results}: reps {reps}, tools {tools}")
    if meta.get("driver_error"):
        print(f"!! {len(meta['driver_error'])} systems with driver error (no measurement, NOT in the times): "
              f"{meta['driver_error'][:5]}")
    res["driver_errors"] = meta.get("driver_error", [])
    hdr = (f"{'tool':15s} {'rep':>4s} {'n':>4s} {'ok':>4s} {'TO':>3s} {'wall_med':>9s} {'wall_mean':>9s} "
           f"{'wall_p90':>9s} {'cpu_med':>9s} {'cpu_mean':>9s} {'s/frame':>8s} {'fr/ok':>7s} {'cpu/wall':>8s} "
           f"{'rssMB':>6s}  host")
    print(hdr)
    for t in tools:
        for r in reps:
            if (t, r) not in S:
                continue
            s = lz_stats(list(S[(t, r)].values()), a.limit)
            res["per_rep"][f"{t}|{r}"] = s
            print(f"{t:15s} {r:4d} {s['n']:4d} {s['status'].get('ok', 0):4d} {s['status'].get('timeout', 0):3d} "
                  f"{lz_fmt(s['wall_median']):>9s} {lz_fmt(s['wall_mean']):>9s} {lz_fmt(s['wall_p90']):>9s} "
                  f"{lz_fmt(s['cpu_median']):>9s} {lz_fmt(s['cpu_mean']):>9s} {lz_fmt(s['wall_per_frame'], 3):>8s} "
                  f"{lz_fmt(s['frames_per_ok_entry'], 1):>7s} {lz_fmt(s['cpu_wall_median'], 3):>8s} "
                  f"{lz_fmt(s['rss_median_mb'], 0):>6s}  {','.join(s['hosts'])}")
    T = {t: lz_pooled(S, t, reps) for t in tools}
    common = set.intersection(*[set(v) for v in T.values()]) if T else set()
    print(f"\nPooled over reps, common entries of all tools: n={len(common)}")
    print(hdr)
    for t in tools:
        recs = {r: x for r, x in T[t].items() if r in common}
        s = lz_stats(list(recs.values()), a.limit)
        res["pooled"][t] = s
        print(f"{t:15s} {'all':>4s} {s['n']:4d} {s['status'].get('ok', 0):4d} {s['status'].get('timeout', 0):3d} "
              f"{lz_fmt(s['wall_median']):>9s} {lz_fmt(s['wall_mean']):>9s} {lz_fmt(s['wall_p90']):>9s} "
              f"{lz_fmt(s['cpu_median']):>9s} {lz_fmt(s['cpu_mean']):>9s} {lz_fmt(s['wall_per_frame'], 3):>8s} "
              f"{lz_fmt(s['frames_per_ok_entry'], 1):>7s} {lz_fmt(s['cpu_wall_median'], 3):>8s} "
              f"{lz_fmt(s['rss_median_mb'], 0):>6s}  {','.join(s['hosts'])}")
        if s["timeouts"]:
            print(f"{'':15s} time limit (limit of the tool, lower bound): {', '.join(s['timeouts'])}")
        if s.get("time_share_bound"):
            print(f"{'':15s} time share of one geometry reached (addendum 5, wall set by the limit): "
                  f"{', '.join(s['time_share_bound'])}")
    if len(reps) >= 2:
        print(f"\nrep {reps[0]} vs rep {reps[1]} (ratio rep{reps[1]}/rep{reps[0]}, only ok on both sides):")
        for t in tools:
            if (t, reps[0]) in S and (t, reps[1]) in S:
                g = lz_rep_agreement(S[(t, reps[0])], S[(t, reps[1])])
                res["rep_agreement"][t] = g
                print(f"  {t:15s} n {g['n']:4d}  wall {lz_fmt(g['wall_ratio_median'], 3)} "
                      f"[{lz_fmt(g['wall_ratio_p10'], 3)}, {lz_fmt(g['wall_ratio_p90'], 3)}]  >10 %: "
                      f"{lz_fmt(g['share_outside_10pct'], 3)}  cpu {lz_fmt(g['cpu_ratio_median'], 3)}  "
                      f"status same {g['status_same']}  frames same {g['frames_same']}  "
                      f"bytes same {g['bytes_same']}/{g['both_with_output']}")
    print("\nNo-op (interpreter start + imports, process):")
    for t in tools:
        v = N.get(t, [])
        if v:
            res["noop"][t] = {"n": len(v), "wall_median": lz_q([x["wall_s"] for x in v], .5),
                              "cpu_median": lz_q([x["cpu_s"] for x in v], .5),
                              "first_wall": [x["wall_s"] for x in v if x.get("k") == 0]}
            print(f"  {t:15s} n {len(v):3d}  wall median {res['noop'][t]['wall_median']:.2f} s  "
                  f"cpu median {res['noop'][t]['cpu_median']:.2f} s  first run per block {res['noop'][t]['first_wall']}")
    if not a.no_bootstrap and common:
        mol, how = lz_molecules(sorted(common), [p for p in a.pools.split(",") if p])
        Tc = {t: {r: x for r, x in T[t].items() if r in common} for t in tools}
        bs, nm = lz_boot(Tc, mol, a.boot, a.seed)
        res["bootstrap"] = {"molecules": nm, "molecule_definition": how, "B": a.boot, "seed": a.seed, "by_tool": bs}
        print(f"\nBootstrap over molecules (one molecule one vote; {nm} molecules from {len(common)} entries; "
              f"{how}; B={a.boot}, seed {a.seed}); values pooled over reps, time limit as lower bound:")
        for t in tools:
            b = bs[t]

            def lz_ci(k, nd=2):
                c = b[k]["ci95"]
                return f"{lz_fmt(b[k]['point'], nd)} [{lz_fmt(c[0], nd) if c else '-'}, {lz_fmt(c[1], nd) if c else '-'}]"
            print(f"  {t:15s} median {lz_ci('wall_median')}  mean {lz_ci('wall_mean')}  s/frame "
                  f"{lz_ci('wall_per_frame', 3)}  ratio to MANTA {lz_ci('ratio_to_manta', 3)}  "
                  f"rank {b['rank_by_median']['point']} (rank 1 in {lz_fmt(b['rank_by_median']['share_rank1'], 3)})")
    if a.paper and common:
        pf = lz_paper_frames(sorted(common))
        print("\nframe counts against the paper run (same code path; rep 1):")
        res["paper_frames"] = {}
        for t in tools:
            if (t, reps[0]) not in S:
                continue
            m = S[(t, reps[0])]
            same = sum(1 for r in common if r in pf[t] and m[r]["n_frames"] == pf[t][r])
            have = sum(1 for r in common if r in pf[t])
            diff = sorted(r for r in common if r in pf[t] and m[r]["n_frames"] != pf[t][r])
            res["paper_frames"][t] = {"same": same, "compared": have, "differ": diff}
            print(f"  {t:15s} same {same}/{have}" + (f"  differing: {', '.join(diff[:12])}" if diff else ""))
    json.dump(res, open(os.path.join(a.results, "analyse.json"), "w"), indent=1, default=str)


if __name__ == "__main__":
    lz_main()
