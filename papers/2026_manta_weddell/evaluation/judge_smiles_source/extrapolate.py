#!/usr/bin/env python3
"""extrapolate.py RUN_DIR -- per tool and stratum: change paper -> v2 re-read on the sample, scaled to the common set.

Sample strata (RUN_DIR/sample.tsv) are random draws of the affected common molecules (out_compare/per_id.tsv:
in_common, category h_diff): cp_arene, hapto_other, nonhapto (all).  A sampled molecule the tool did not build or
read keeps its paper value (0) under both SMILES.  Per stratum the mean change per molecule times the stratum size
gives the expected change in molecules; summed over strata and divided by the common set (12 609) gives the change
in percentage points.  95 % interval: bootstrap over the sampled molecules within strata (2000, seed 12).
Frame level: share of frames carrying smiles_topology ("wrong connectivity") and any hard finding, paper rows vs
v2 rows, on the Cp/arene stratum (pooled over frames and mean per molecule).
Writes RUN_DIR/extrapolation.json.
"""
import csv
import json
import os
import random
import sys
from collections import Counter, defaultdict

HERE = os.path.dirname(os.path.abspath(__file__))
TOOLS = ("manta", "rxembed", "molassembler", "mecobi")
EP = ("clean", "f0c", "f0df", "iso")
N_COMMON = 12609
N_CP_CLASS = 853
TAX = ("smiles_topology", "pyramidal_sp2", "smiles_hyb-angle", "core_torn", "h_axis_H_proximal_via_donor",
       "intclash_pair", "donor_local_geom_linear", "core_bond", "core_md", "xh_hh_clash", "smiles_xh-angle",
       "smiles_h-contact", "smiles_aromatic-nonplanar", "core_planar")   # paper taxonomy classes + SMILES-H classes


def b(x):
    return 1 if x == "True" else 0


def run_extra():
    run = sys.argv[1]
    per = list(csv.DictReader(open(os.path.join(HERE, "out_compare", "per_id.tsv")), delimiter="\t"))
    aff = [r for r in per if r["in_common"] == "True" and r["category"] == "h_diff"]
    size = Counter("cp_arene" if r["cp_arene"] == "True" else ("hapto_other" if r["hapto"] == "True" else "nonhapto")
                   for r in aff)
    strat = {r["refcode"]: r["stratum"] for r in csv.DictReader(open(os.path.join(run, "sample.tsv")), delimiter="\t")}
    nsamp = Counter(strat.values())
    res = {"stratum_size_common": dict(size), "sample_size": dict(nsamp), "tools": {}}
    rng = random.Random(12)
    for t in TOOLS:
        p = os.path.join(run, "cmp", f"{t}.tsv")
        if not os.path.exists(p):
            continue
        rows = {r["refcode"]: r for r in csv.DictReader(open(p), delimiter="\t")}
        # per molecule deltas (0 for sampled molecules without a reading of this tool)
        d = {k: defaultdict(list) for k in EP}
        base = {k: defaultdict(list) for k in EP}
        tyc = defaultdict(lambda: Counter())
        nrow_eq = 0
        for rc, s in strat.items():
            r = rows.get(rc)
            for k in EP:
                if r is None:
                    d[k][s].append(0); base[k][s].append(0); continue
                pk, vk = f"paper_{k}", f"v2_{k}"
                if k == "iso":
                    pv, vv = (1 if r["paper_iso"] == "True" else 0), (1 if r["v2_iso"] == "True" else 0)
                else:
                    pv, vv = b(r[pk]), b(r[vk])
                d[k][s].append(vv - pv); base[k][s].append(pv)
            if r is not None:
                nrow_eq += r["row_batch_eq_paper"] == "True"
                for ty in filter(None, r["paper_ty"].split(",")):
                    tyc[ty]["paper"] += 1
                for ty in filter(None, r["v2_ty"].split(",")):
                    tyc[ty]["v2"] += 1
        out = {"n_read_both": len(rows), "batch_rows_equal_paper": nrow_eq, "endpoints": {}}
        for k in EP:
            est = sum(size[s] * (sum(d[k][s]) / len(d[k][s])) for s in size if d[k][s])
            boots = []
            for _ in range(2000):
                tot = 0.0
                for s in size:
                    v = d[k][s]
                    if v:
                        tot += size[s] * sum(rng.choice(v) for _ in v) / len(v)
                boots.append(tot)
            boots.sort()
            out["endpoints"][k] = {
                "per_stratum_sample": {s: {"n": len(d[k][s]), "paper": sum(base[k][s]),
                                           "v2": sum(base[k][s]) + sum(d[k][s]),
                                           "gained": sum(1 for x in d[k][s] if x > 0),
                                           "lost": sum(1 for x in d[k][s] if x < 0)} for s in d[k]},
                "delta_molecules_common": round(est, 1),
                "delta_pp_common": round(100 * est / N_COMMON, 2),
                "delta_pp_common_ci95": [round(100 * boots[49] / N_COMMON, 2), round(100 * boots[1949] / N_COMMON, 2)],
                "delta_pp_cp_arene_class": round(100 * size["cp_arene"] * (sum(d[k]["cp_arene"]) /
                                                 max(1, len(d[k]["cp_arene"]))) / N_CP_CLASS, 1),
                "cp_arene_sample_paper_pct": round(100 * sum(base[k]["cp_arene"]) / max(1, len(base[k]["cp_arene"])), 1),
                "cp_arene_sample_v2_pct": round(100 * (sum(base[k]["cp_arene"]) + sum(d[k]["cp_arene"])) /
                                                max(1, len(base[k]["cp_arene"])), 1)}
        out["hard_types_systems_paper_v2"] = {ty: [c["paper"], c["v2"]] for ty, c in
                                              sorted(tyc.items(), key=lambda x: -abs(x[1]["paper"] - x[1]["v2"]))
                                              if c["paper"] != c["v2"]}
        # frame level on raw rows
        pr = {r["refcode"]: r for r in json.load(open(os.path.join(HERE, "paper_rows", f"{t}.json")))}
        vr = {}
        mp = os.path.join(run, "merged", f"rows_v2_{t}.json")
        if os.path.exists(mp):
            vr = {r["refcode"]: r for r in json.load(open(mp)) if "refcode" in r}
        fl = {}
        for s in nsamp:
            acc = {"paper": [0, 0, defaultdict(list), []], "v2": [0, 0, defaultdict(list), []]}
            for rc, ss in strat.items():
                if ss != s or rc not in vr or rc not in pr:
                    continue
                for c, R in (("paper", pr[rc]), ("v2", vr[rc])):
                    nf = R.get("n_frames") or 0
                    if not nf:
                        continue
                    fv = R.get("fv_types") or {}
                    acc[c][0] += nf; acc[c][1] += R.get("n_hard_frames") or 0
                    acc[c][3].append((R.get("n_hard_frames") or 0) / nf)
                    for ty in TAX:
                        acc[c][2][ty].append((fv.get(ty) or 0) / nf)
            fl[s] = {c: {"frames": a[0], "n_molecules": len(a[3]),
                         "hard_frame_pct_pooled": round(100 * a[1] / a[0], 1) if a[0] else None,
                         "hard_frame_pct_mean_per_molecule": round(100 * sum(a[3]) / len(a[3]), 1) if a[3] else None,
                         "class_frame_pct_mean_per_molecule": {ty: round(100 * sum(v) / len(v), 1)
                                                               for ty, v in a[2].items() if v}}
                     for c, a in acc.items()}
        out["frame_level"] = fl
        res["tools"][t] = out
    json.dump(res, open(os.path.join(run, "extrapolation.json"), "w"), indent=1)
    print(json.dumps(res, indent=1))


if __name__ == "__main__":
    run_extra()
