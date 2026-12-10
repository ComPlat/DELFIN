"""Fig. 3 data on the frozen build read with the final WEDDELL version, one vote per molecule (author decision A).

Usage: python fig3_frozen.py --rows ROWS.json --archive ARCHIVE_DIR --pool POOL.txt --floor GAP1[,GAP2...] \
          --tables DRAFT/data/tables --out OUT.json [--B 2000] [--workers 16]

Per entry the build path of every frame and its hard types (headline_paths.frame_paths_of_entry: harness probe,
aligned with fv_frame_types); per molecule the first read and aligned entry (canonical SMILES of the pool).
Groups:
  constructor molecules   >= 1 constructor frame; at the freeze commit each also carries appended legacy frames
      own        the constructor's own frames
      appended   the legacy frames appended to the same molecules
      all        all frames of these molecules
  legacy molecules        no constructor frame
Primary statistic: mean over molecules of the molecule's hard-frame fraction (one molecule, one vote); the pooled
frame rate (ratio of sums) is given as secondary.  Clean molecule = no hard frame (over built molecules; an unread
molecule is not clean); 'own clean' = no hard frame among the constructor's own frames.
Paired: own minus appended on the same molecules (all, and per structural class with >= 10 molecules).
Finding classes: per-molecule mean share of frames carrying the hard type; crystal floor = share of the clean
crystal set carrying it, parsed from the realitygap lines of the readings (--floor; one crystal reading for all).
Intervals: percentile bootstrap over molecules (paired_bootstrap.compare_tools: B replicates, seed 12; one
replicate set shared by the columns of one call).  Tables carry aggregates only (no refcode).
"""
import argparse
import csv
import json
import math
import os
import re
import sys
from collections import Counter
from concurrent.futures import ProcessPoolExecutor

import numpy as np

H = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, H)
sys.path.insert(0, os.path.expanduser("~/draft_SMILES2xyz/data"))
from headline_paths import frame_paths_of_entry  # noqa: E402
from per_molecule import molecule_map  # noqa: E402
from paired_bootstrap import Metric, compare_tools  # noqa: E402
from build_paper_data import read_pool_smiles, smiles_class  # noqa: E402

NAN = float("nan")
CLASSES = ["CN <= 3", "CN 4", "CN 5", "CN 6", "CN >= 7", "hapto (eta)", "multinuclear"]


def crystal_floor(paths):
    out = {}
    pat = re.compile(r"^\[reality\]\s+(\S+)\s+\d+\s+[\d.]+%\s+([\d.]+)%")
    for p in paths:
        if p.endswith(".jsonl"):
            # paired crystal floor (weddell/tools/paired_floor.py): share of the crystals carrying the hard type;
            # a type absent from every crystal is a measured 0 (the floor covers every type of the battery)
            recs = [json.loads(ln) for ln in open(p) if ln.strip()]
            n = len(recs)
            cnt = Counter(t for r in recs for t in (r.get("hard_types") or {}))
            return {"__n__": n, **{t: 100.0 * c / n for t, c in cnt.items()}}
    for p in paths:
        for line in open(p, errors="replace"):
            m = pat.match(line.strip())
            if m and m.group(1) not in out:
                out[m.group(1)] = float(m.group(2))
    return out


def one_call(table, tools, metrics, B, ref=None):
    res = compare_tools(table, tools, metrics, ref=ref, B=B, m_family=max(1, len(metrics)))
    out = {}
    for r in res:
        d = r.as_row()
        out[(d["metric"], d["kind"], d["tool"])] = {k: (None if isinstance(v, float) and not math.isfinite(v) else v)
                                                   for k, v in d.items()}
    return out


def r3(x):
    return None if x is None else round(float(x), 3)


def build_tables():
    ap = argparse.ArgumentParser()
    ap.add_argument("--rows", required=True)
    ap.add_argument("--archive", required=True)
    ap.add_argument("--pool", required=True)
    ap.add_argument("--floor", required=True)
    ap.add_argument("--tables", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--B", type=int, default=2000)
    ap.add_argument("--workers", type=int, default=16)
    a = ap.parse_args()

    pool = read_pool_smiles(a.pool)
    _, groups, _, _ = molecule_map(pool)
    rows = json.load(open(a.rows))
    rows = {r["refcode"]: r for r in rows if r.get("refcode") in pool}
    tasks = [(rc, r.get("fv_frame_types"), r.get("n_hard_frames"), r.get("n_frames"), a.archive)
             for rc, r in rows.items()]
    E = {}
    with ProcessPoolExecutor(max_workers=a.workers) as ex:
        for rc, rec in ex.map(frame_paths_of_entry, tasks, chunksize=50):
            if rec is not None:
                E[rc] = rec
    M = []
    cls_cache = {}
    for g, rcs in sorted(groups.items()):
        built = [rc for rc in rcs if rc in E]
        if not built:
            continue
        rep = next((rc for rc in built if E[rc].get("aligned")), None)
        base = E[rep or next((rc for rc in built if E[rc]["read"]), built[0])]
        smi = pool[built[0]]
        if smi not in cls_cache:
            cls_cache[smi] = smiles_class(smi)["cls"]
        m = {"cls": cls_cache[smi], "path": "constructor" if base["arch_ff"] > 0 else "legacy",
             "read": bool(base["read"]), "aligned": rep is not None}
        m["clean"] = 1.0 if (base["read"] and base["n_frames"] > 0 and base["n_hard"] == 0) else 0.0
        if rep is not None:
            m.update({k: E[rep][k] for k in ("ff_frames", "ff_hard", "lg_frames", "lg_hard", "ff_types", "lg_types")})
        M.append(m)

    con = [m for m in M if m["path"] == "constructor"]
    leg = [m for m in M if m["path"] == "legacy"]

    def frac(m, side):
        if not m["aligned"]:
            return NAN
        if side == "all":
            f, h = m["ff_frames"] + m["lg_frames"], m["ff_hard"] + m["lg_hard"]
        else:
            f, h = m[side + "_frames"], m[side + "_hard"]
        return h / f if f else NAN

    def cols(ms, side):
        fr = np.array([frac(m, side) for m in ms])
        if side == "all":
            num = np.array([(m["ff_hard"] + m["lg_hard"]) if m["aligned"] else NAN for m in ms], float)
            den = np.array([(m["ff_frames"] + m["lg_frames"]) if m["aligned"] else NAN for m in ms], float)
        else:
            num = np.array([m[side + "_hard"] if m["aligned"] and m[side + "_frames"] else NAN for m in ms], float)
            den = np.array([m[side + "_frames"] if m["aligned"] and m[side + "_frames"] else NAN for m in ms], float)
        own_clean = np.array([1.0 if (m["aligned"] and m.get("ff_frames") and m["ff_hard"] == 0) else 0.0
                              for m in ms])
        return {"frac": fr, "num": num, "den": den, "clean": np.array([m["clean"] for m in ms]),
                "own_clean": own_clean}

    METS = [Metric("hard_mean_of_molecules", "frac", None, 100.0, "lower", "molecule"),
            Metric("hard_pooled", "num", "den", 100.0, "lower", "frame"),
            Metric("clean_built", "clean", None, 100.0, "higher", "molecule"),
            Metric("own_clean_built", "own_clean", None, 100.0, "higher", "molecule")]
    G = {"constructor_own": (con, "ff"), "constructor_appended": (con, "lg"), "constructor_all": (con, "all"),
         "legacy_molecules": (leg, "all"), "all_molecules": (M, "all")}
    head = []
    J = {"n_molecules_built": len(M), "n_constructor": len(con), "n_legacy": len(leg),
         "n_constructor_read": sum(m["read"] for m in con), "n_legacy_read": sum(m["read"] for m in leg),
         "n_constructor_with_appended": sum(1 for m in con if m["aligned"] and m["lg_frames"] > 0),
         "constructor_share_pct": 100.0 * len(con) / len(M), "B": a.B, "seed": 12, "groups": {}}
    for gname, (ms, side) in G.items():
        R = one_call({gname: cols(ms, side)}, [gname], METS, a.B)
        d = {"n": len(ms)}
        for me in METS:
            e = R[(me.key, "estimate", gname)]
            d[me.key] = [r3(e["est"]), r3(e["lo"]), r3(e["hi"]), e["n"]]
        J["groups"][gname] = d
        head.append([gname, len(ms)] + [x for me in METS for x in d[me.key][:3]])
    os.makedirs(a.tables, exist_ok=True)
    with open(os.path.join(a.tables, "fig3_frozen_groups.csv"), "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["group", "n_molecules"] + [f"{me.key}{s}" for me in METS for s in ("", "_lo", "_hi")])
        w.writerows(head)

    # per-molecule fractions for the distribution panel (no identifiers)
    with open(os.path.join(a.tables, "fig3_frozen_permol.csv"), "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["group", "hard_fraction"])
        for gname in ("constructor_own", "constructor_appended", "legacy_molecules"):
            ms, side = G[gname]
            for v in sorted(frac(m, side) for m in ms):
                if not math.isnan(v):
                    w.writerow([gname, round(v, 6)])

    # paired own minus appended, all and per class
    both = [m for m in con if m["aligned"] and m["ff_frames"] > 0 and m["lg_frames"] > 0]
    PM = [Metric("hard_mean_of_molecules", "frac", None, 100.0, "lower", "molecule"),
          Metric("hard_pooled", "num", "den", 100.0, "lower", "frame")]

    def paired(ms):
        T = {"own": cols(ms, "ff"), "appended": cols(ms, "lg")}
        R = one_call(T, ["own", "appended"], PM, a.B, ref="own")
        o = {"n": len(ms)}
        for me in PM:
            for t in ("own", "appended"):
                e = R[(me.key, "estimate", t)]
                o[f"{t}_{me.key}"] = [r3(e["est"]), r3(e["lo"]), r3(e["hi"])]
            e = R[(me.key, "difference", "appended")]
            o[f"diff_{me.key}"] = [r3(e["est"]), r3(e["lo"]), r3(e["hi"])]
        rf = np.array([frac(m, "ff") for m in ms])
        rl = np.array([frac(m, "lg") for m in ms])
        o["sign"] = {"own_lower": int(np.sum(rf < rl)), "equal": int(np.sum(rf == rl)),
                     "own_higher": int(np.sum(rf > rl))}
        return o

    J["paired"] = {"all": paired(both)}
    crow = []
    for c in CLASSES:
        ms = [m for m in both if m["cls"] == c]
        lg_c = [m for m in leg if m["cls"] == c]
        p = paired(ms) if len(ms) >= 10 else None
        if p:
            J["paired"][c] = p
        lm = None
        if len(lg_c) >= 10:
            R = one_call({"l": cols(lg_c, "all")}, ["l"], PM[:1], a.B)
            e = R[("hard_mean_of_molecules", "estimate", "l")]
            lm = [r3(e["est"]), r3(e["lo"]), r3(e["hi"])]
        crow.append([c, len(ms), len(lg_c)]
                    + (p["own_hard_mean_of_molecules"] + p["appended_hard_mean_of_molecules"]
                       + p["diff_hard_mean_of_molecules"] if p else [None] * 9)
                    + (lm or [None] * 3))
    crow.append(["all", len(both), len(leg)] + J["paired"]["all"]["own_hard_mean_of_molecules"]
                + J["paired"]["all"]["appended_hard_mean_of_molecules"]
                + J["paired"]["all"]["diff_hard_mean_of_molecules"]
                + J["groups"]["legacy_molecules"]["hard_mean_of_molecules"][:3])
    with open(os.path.join(a.tables, "fig3_frozen_classes.csv"), "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["class", "n_paired", "n_legacy", "own", "own_lo", "own_hi", "appended", "appended_lo",
                    "appended_hi", "diff", "diff_lo", "diff_hi", "legacy_mol", "legacy_mol_lo", "legacy_mol_hi"])
        w.writerows(crow)

    # finding classes: per-molecule mean share of frames carrying the type
    floor = crystal_floor(a.floor.split(","))
    tc = Counter()
    for m in M:
        if m["aligned"]:
            for side in ("ff", "lg"):
                for t, v in m[side + "_types"].items():
                    tc[t] += v
    frows = []
    for t, _ in tc.most_common(15):
        def share(ms, side):
            v = []
            for m in ms:
                if not m["aligned"]:
                    continue
                if side == "all":
                    f = m["ff_frames"] + m["lg_frames"]
                    n = m["ff_types"].get(t, 0) + m["lg_types"].get(t, 0)
                else:
                    f, n = m[side + "_frames"], m[side + "_types"].get(t, 0)
                if f:
                    v.append(n / f)
            return 100.0 * float(np.mean(v)) if v else None
        frows.append([t, r3(share(con, "ff")), r3(share(con, "lg")), r3(share(leg, "all")), (r3(floor.get(t, 0.0)) if "__n__" in floor else floor.get(t))])
    frows.sort(key=lambda r: -max(x or 0 for x in r[1:4]))
    with open(os.path.join(a.tables, "fig3_frozen_findings.csv"), "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["finding_class", "own_pct", "appended_pct", "legacy_mol_pct", "clean_crystal_pct"])
        w.writerows(frows)
    J["findings"] = frows
    json.dump(J, open(a.out, "w"), indent=1)
    print(json.dumps({k: J[k] for k in ("n_molecules_built", "n_constructor", "n_legacy", "constructor_share_pct")}))
    for g, d in J["groups"].items():
        print(g, d)
    for c, p in J["paired"].items():
        print(c, p["n"], "own", p["own_hard_mean_of_molecules"], "app", p["appended_hard_mean_of_molecules"],
              "diff", p["diff_hard_mean_of_molecules"], "pooled diff", p["diff_hard_pooled"], p["sign"])


if __name__ == "__main__":
    build_tables()
