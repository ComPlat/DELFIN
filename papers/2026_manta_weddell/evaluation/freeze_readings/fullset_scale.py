#!/usr/bin/env python3
"""fullset_scale.py -- 24.11.2026: the full-set numbers of the scale section (Fig. 7 of the draft) from the one
reading of the frozen full build, with the SAME definitions as the pool numbers of the paper.

Usage:
  python fullset_scale.py --rows ROWS_nt6.json --archive ARCHIVE --pool BATCH_POOL_ccdc_.txt \
      --pool6000 POOL_6000.txt --build BUILD_ALL.json --times BT1.json,BT2.json --machines srv:BUILD1.json,cl:BUILD2.json \
      --tables DRAFT/data/tables --out OUT.json [--cache ENTRIES_ccdc_.json] [--B 2000] [--workers 32]

Definitions reused (not re-implemented):
  * per frame: build path (harness probe, constructor polyhedron label) aligned with the reading's per-frame hard
    types -- PENDINGS_2026_11_23/headline_paths.frame_paths_of_entry (distinct frames as the reading counts them);
  * molecule: RDKit canonical SMILES of the input (draft data/per_molecule.molecule_map); representative = first
    read and aligned entry in refcode order, else first read, else first built (as headline_paths / fig3_frozen);
  * constructor molecule: representative carries >= 1 constructor frame; legacy molecule: none;
  * hard_mean = mean over molecules of the molecule's hard-frame fraction (primary in Fig. 3, one vote per
    molecule), hard_pooled = hard frames / frames (secondary); all_clean = no hard frame (fig3_frozen 'clean');
  * crystal isomer: draft build_paper_data.system_table + molecule_systems (mean over the molecule's read entries
    that determine it), crystal_isomer_pct = sum / determinable molecules (as isomers_reading.py);
  * metal x coordination number: draft build_paper_data.tables_metal_cn (mononuclear, non-hapto, >= 10);
  * build status per molecule: built if any entry was built, else time-out, else memory, else empty
    (je_molekuel_status.py).
New for the full set (the task's denominator rule): every molecule of the input set is in the denominator of the
'_all' shares; a molecule without a frame or without a verdict counts as one without a clean frame.
one_clean = >= 1 frame without a hard finding (judge only, as si.fair clean_eye).
Scope 'pool6000' recomputes the same numbers on the 6000-entry development pool (pool_6000.txt SMILES) from the
same reading: it must reproduce curated.fig3_permol / isomers_frozen_final, which checks this implementation.
Intervals: percentile bootstrap over molecules (paired_bootstrap.compare_tools, B, seed 12).
Writes aggregates only to OUT.json and the tables; per-entry cache (refcodes) only to --cache (_ccdc_ in name).
"""
import argparse
import csv
import json
import math
import os
import sys
from collections import Counter
from concurrent.futures import ProcessPoolExecutor

import numpy as np

sys.path.insert(0, os.path.expanduser("~/agent_workspace/PENDINGS_2026_11_23"))
sys.path.insert(0, os.path.expanduser("~/draft_SMILES2xyz/data"))
from headline_paths import frame_paths_of_entry  # noqa: E402
from per_molecule import molecule_map  # noqa: E402
from paired_bootstrap import Metric, compare_tools  # noqa: E402
import build_paper_data as BPD  # noqa: E402

NAN = float("nan")
RT_BINS = np.logspace(-0.3, 4.0, 36)      # the bins of the runtime panel (figures/panels/fig6.py)


def fs_r3(x):
    return None if x is None or (isinstance(x, float) and not math.isfinite(x)) else round(float(x), 3)


def fs_est(table, mets, B):
    R = compare_tools({"g": table}, ["g"], mets, ref=None, B=B)
    out = {}
    for r in R:
        d = r.as_row()
        out[d["metric"]] = {"est": fs_r3(d["est"]), "lo": fs_r3(d["lo"]), "hi": fs_r3(d["hi"]), "n": d["n"]}
    return out


def fs_molecules(groups, E, rows, status):
    """One record per molecule (all molecules of the scope, built or not)."""
    M = []
    for g, rcs in sorted(groups.items()):
        built = [rc for rc in rcs if rc in E]
        m = {"mol": g, "n_entries": len(rcs)}
        if not built:
            st = [status.get(rc) for rc in rcs]
            m["status"] = ("timeout" if "timeout" in st else "oom" if "oom" in st else
                           "empty" if "empty" in st else "missing")
            m.update(built=False, read=False)
            M.append(m)
            continue
        rep = next((rc for rc in built if E[rc].get("aligned")), None)
        rep_read = rep or next((rc for rc in built if E[rc]["read"]), None)
        base = E[rep_read or built[0]]
        m.update(status="ok", built=True, read=bool(base["read"]), aligned=rep is not None,
                 path="constructor" if base["arch_ff"] > 0 else "legacy")
        if not base["read"]:
            m["unread_kind"] = "no_verdict_row" if (rep_read or built[0]) not in rows else "formula_mismatch"
        if base["read"]:
            m.update(n_frames=base["n_frames"], n_hard=base["n_hard"])
        if rep is not None:
            r = E[rep]
            m.update(ff_frames=r["ff_frames"], ff_hard=r["ff_hard"], lg_frames=r["lg_frames"], lg_hard=r["lg_hard"])
        M.append(m)
    return M


def fs_headline(M, B):
    """Shares over every molecule (_all), over built (_built) and over read (_read) molecules; hard rates."""
    def col(ms):
        built = np.array([1.0 if m["built"] else 0.0 for m in ms])
        read = np.array([1.0 if m["read"] else 0.0 for m in ms])
        nf = np.array([float(m["n_frames"]) if m["read"] else NAN for m in ms])
        nh = np.array([float(m["n_hard"]) if m["read"] else NAN for m in ms])
        one = np.array([1.0 if (m["read"] and m["n_frames"] - m["n_hard"] > 0) else 0.0 for m in ms])
        alc = np.array([1.0 if (m["read"] and m["n_frames"] > 0 and m["n_hard"] == 0) else 0.0 for m in ms])
        frac = np.array([(m["ff_hard"] + m["lg_hard"]) / (m["ff_frames"] + m["lg_frames"])
                         if m.get("aligned") and (m["ff_frames"] + m["lg_frames"]) else NAN for m in ms])
        nanb = np.where(built > 0, 0.0, NAN)        # restricts a share to built molecules
        nanr = np.where(read > 0, 0.0, NAN)         # ... to read molecules
        return {"built": built, "read_all": read, "read_b": read + nanb, "one_all": one, "one_b": one + nanb,
                "one_r": one + nanr, "alc_all": alc, "alc_b": alc + nanb, "alc_r": alc + nanr,
                "nh": nh, "nf": nf, "frac": frac}
    mets = [Metric("built_pct_all", "built", None, 100.0, "higher", "molecule"),
            Metric("read_pct_all", "read_all", None, 100.0, "higher", "molecule"),
            Metric("read_pct_built", "read_b", None, 100.0, "higher", "molecule"),
            Metric("one_clean_pct_all", "one_all", None, 100.0, "higher", "molecule"),
            Metric("one_clean_pct_built", "one_b", None, 100.0, "higher", "molecule"),
            Metric("one_clean_pct_read", "one_r", None, 100.0, "higher", "molecule"),
            Metric("all_clean_pct_all", "alc_all", None, 100.0, "higher", "molecule"),
            Metric("all_clean_pct_built", "alc_b", None, 100.0, "higher", "molecule"),
            Metric("all_clean_pct_read", "alc_r", None, 100.0, "higher", "molecule"),
            Metric("hard_pooled_pct", "nh", "nf", 100.0, "lower", "frame"),
            Metric("hard_mean_pct", "frac", None, 100.0, "lower", "molecule")]
    out = {"all": fs_est(col(M), mets, B)}
    for p in ("constructor", "legacy"):
        ms = [m for m in M if m.get("path") == p]
        out[p] = fs_est(col(ms), mets[4:], B)
    con = [m for m in M if m.get("path") == "constructor"]
    own = {"nh": np.array([float(m["ff_hard"]) if m.get("aligned") and m["ff_frames"] else NAN for m in con]),
           "nf": np.array([float(m["ff_frames"]) if m.get("aligned") and m["ff_frames"] else NAN for m in con]),
           "frac": np.array([m["ff_hard"] / m["ff_frames"] if m.get("aligned") and m["ff_frames"] else NAN
                             for m in con])}
    out["constructor_own_frames"] = fs_est(own, [Metric("hard_pooled_pct", "nh", "nf", 100.0, "lower", "frame"),
                                                 Metric("hard_mean_pct", "frac", None, 100.0, "lower", "molecule")], B)
    return out


def fs_counts(M):
    b = [m for m in M if m["built"]]
    rd = [m for m in b if m["read"]]
    con = [m for m in b if m["path"] == "constructor"]
    st = Counter(m["status"] for m in M)
    return {"molecules": len(M), "built": len(b), "timeout": st["timeout"], "oom": st["oom"], "empty": st["empty"],
            "missing": st["missing"], "read": len(rd), "unread": len(b) - len(rd),
            "unread_formula_mismatch": sum(1 for m in b if m.get("unread_kind") == "formula_mismatch"),
            "unread_no_verdict": sum(1 for m in b if m.get("unread_kind") == "no_verdict_row"),
            "constructor_molecules": len(con), "constructor_share_pct_built": 100.0 * len(con) / len(b),
            "frames_read": int(sum(m["n_frames"] for m in rd)), "hard_frames_read": int(sum(m["n_hard"] for m in rd)),
            "one_clean": sum(1 for m in rd if m["n_frames"] - m["n_hard"] > 0),
            "all_clean": sum(1 for m in rd if m["n_frames"] > 0 and m["n_hard"] == 0)}


def fs_crystal_isomer(rows_list, pool, mol_of, builder, B):
    S = BPD.system_table([r for r in rows_list if r.get("refcode") in pool], builder, pool)
    Mi = BPD.molecule_systems(S, mol_of)
    xi = np.array([m["xtal_iso_frac"] if (m["read"] and m.get("xtal_iso_frac") is not None) else NAN for m in Mi])
    th = np.array([float(m["n_theory"]) if (m["read"] and m.get("n_theory") and m.get("n_built") is not None)
                   else NAN for m in Mi])
    re_ = np.array([float(min(m["n_built"], m["n_theory"])) if (m["read"] and m.get("n_theory")
                                                                 and m.get("n_built") is not None) else NAN
                    for m in Mi])
    r = fs_est({"xi": xi, "th": th, "re": re_},
               [Metric("crystal_isomer_pct", "xi", None, 100.0, "higher", "molecule"),
                Metric("pooled_coverage_pct", "re", "th", 100.0, "higher", "isomer")], B)
    r["n_crystal_determinable"] = int(np.sum(np.isfinite(xi)))
    r["n_molecules_with_row"] = len(Mi)
    return r, S, Mi


def fs_runtime(E_path, args):
    """Wall time per built entry (as run, no build cache), per build path and machine; histogram on RT_BINS."""
    T = {}
    for f in args.times.split(","):
        T.update(json.load(open(f)))
    mach = {}
    for spec in args.machines.split(","):
        nm, f = spec.split(":", 1)
        for rc, s in json.load(open(f)).items():
            mach[rc] = (nm, s)
    vals = {"constructor": [], "legacy": []}
    per_m = {}
    for rc, (nm, s) in mach.items():
        d = per_m.setdefault(nm, {"n": 0, "timeout": 0, "ok": []})
        d["n"] += 1
        d["timeout"] += s == "timeout"
        if s == "ok" and rc in T and rc in E_path:
            d["ok"].append(float(T[rc]))
            vals[E_path[rc]].append(float(T[rc]))
    allv = np.array(vals["constructor"] + vals["legacy"])
    n_all = sum(d["n"] for d in per_m.values())
    n_to = sum(d["timeout"] for d in per_m.values())
    out = {"n_entries": n_all, "n_timeout": n_to, "timeout_pct": fs_r3(100.0 * n_to / n_all),
           "n_built_timed": int(len(allv)), "median_s": fs_r3(np.median(allv)),
           "p90_s": fs_r3(np.percentile(allv, 90)), "p95_s": fs_r3(np.percentile(allv, 95)),
           "machines": {}, "paths": {}}
    for nm, d in per_m.items():
        v = np.array(d["ok"])
        out["machines"][nm] = {"n_entries": d["n"], "timeout_pct": fs_r3(100.0 * d["timeout"] / d["n"]),
                               "n_built": int(len(v)), "median_s": fs_r3(np.median(v)),
                               "p95_s": fs_r3(np.percentile(v, 95))}
    hist = []
    for p, v in vals.items():
        v = np.array(v)
        out["paths"][p] = {"n": int(len(v)), "median_s": fs_r3(np.median(v)), "p90_s": fs_r3(np.percentile(v, 90))}
        h, _ = np.histogram(v[v > 0], bins=RT_BINS)
        for i, c in enumerate(h):
            hist.append([p, round(float(RT_BINS[i]), 4), round(float(RT_BINS[i + 1]), 4), int(c)])
        out["paths"][p]["below_first_bin"] = int(np.sum(v < RT_BINS[0]))
        out["paths"][p]["above_last_bin"] = int(np.sum(v > RT_BINS[-1]))
    with open(os.path.join(args.tables, "runtime_fullset_hist.csv"), "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["builder_path", "bin_lo_s", "bin_hi_s", "n_entries"])
        w.writerows(hist)
    return out


def fs_main():
    ap = argparse.ArgumentParser()
    for k in ("rows", "archive", "pool", "pool6000", "build", "times", "machines", "tables", "out"):
        ap.add_argument("--" + k, required=True)
    ap.add_argument("--cache")
    ap.add_argument("--B", type=int, default=2000)
    ap.add_argument("--workers", type=int, default=32)
    a = ap.parse_args()
    if a.cache and "_ccdc_" not in a.cache:
        sys.exit("--cache must contain _ccdc_")
    status = json.load(open(a.build))
    pool = BPD.read_pool_smiles(a.pool)
    assert set(pool) == set(status), "pool and build record differ"
    rows_list = json.load(open(a.rows))
    if isinstance(rows_list, dict):
        rows_list = list(rows_list.values())
    rows = {r["refcode"]: r for r in rows_list}
    print(f"rows {len(rows)}, pool {len(pool)}", flush=True)
    if a.cache and os.path.exists(a.cache):
        E = json.load(open(a.cache))
    else:
        ok = sorted(rc for rc, s in status.items() if s == "ok")
        tasks = []
        for rc in ok:
            r = rows.get(rc, {})
            tasks.append((rc, r.get("fv_frame_types"), r.get("n_hard_frames"), r.get("n_frames"), a.archive))
        E = {}
        with ProcessPoolExecutor(max_workers=a.workers) as ex:
            for rc, rec in ex.map(frame_paths_of_entry, tasks, chunksize=200):
                if rec is not None:
                    rec.pop("ff_types", None)
                    rec.pop("lg_types", None)
                    E[rc] = rec
        if a.cache:
            json.dump(E, open(a.cache, "w"))
    est_ = Counter()
    for rc, rec in E.items():
        est_["built_with_frames"] += 1
        est_["read"] += rec["read"]
        est_["aligned"] += rec.get("aligned", False)
        est_["read_not_aligned"] += rec["read"] and not rec.get("aligned", False)
    print("entries", dict(est_), flush=True)
    builder = {rc: ("FFFREI" if rec["arch_ff"] > 0 else "LEGACY") for rc, rec in E.items()}
    E_path = {rc: ("constructor" if rec["arch_ff"] > 0 else "legacy") for rc, rec in E.items()}

    J = {"rows": os.path.basename(a.rows), "archive": os.path.basename(a.archive.rstrip("/")), "B": a.B, "seed": 12,
         "entry_status": dict(Counter(status.values())), "entries_with_frames": dict(est_),
         "entries": {"n": len(status), "built": sum(1 for s in status.values() if s == "ok"),
                     "read": sum(1 for rc, rec in E.items() if rec["read"]),
                     "unread_formula_mismatch": sum(1 for rc, rec in E.items() if not rec["read"] and rc in rows),
                     "unread_no_verdict": sum(1 for rc, rec in E.items() if not rec["read"] and rc not in rows),
                     "constructor": sum(1 for p in E_path.values() if p == "constructor"),
                     "frames_distinct": sum(rec["arch_frames"] for rec in E.values()),
                     "frames_constructor_distinct": sum(rec["arch_ff"] for rec in E.values())},
         "scopes": {}}
    J["entries"]["constructor_pct"] = 100.0 * J["entries"]["constructor"] / J["entries"]["built"]
    J["entries"]["frames_constructor_pct"] = (100.0 * J["entries"]["frames_constructor_distinct"]
                                              / J["entries"]["frames_distinct"])
    for scope, pf in (("full", a.pool), ("pool6000", a.pool6000)):
        sp = BPD.read_pool_smiles(pf)
        mol_of, groups, _, _ = molecule_map(sp)
        M = fs_molecules(groups, E, rows, status)
        d = {"counts": fs_counts(M), "headline": fs_headline(M, a.B)}
        xi, S, Mi = fs_crystal_isomer(rows_list, sp, mol_of, builder, a.B)
        d["isomers"] = xi
        sfx = "_fullset" if scope == "full" else "_pool6000_check"
        BPD.tables_metal_cn(S, a.tables, suffix=sfx)
        cells = BPD.tables_metal_cn(Mi, a.tables, suffix=sfx + "_per_molecule")
        d["metal_cn_cells_per_molecule"] = len(cells)
        J["scopes"][scope] = d
        print(scope, json.dumps(d["counts"]), flush=True)
        print(scope, json.dumps(d["headline"]["all"]), flush=True)
        print(scope, json.dumps(xi), flush=True)
    for f in ("by_metal_cn_pool6000_check.csv", "by_metal_cn_pool6000_check_per_molecule.csv"):
        os.replace(os.path.join(a.tables, f), os.path.join(os.path.dirname(os.path.abspath(a.out)), f))
    J["runtime"] = fs_runtime(E_path, a)
    print(json.dumps(J["runtime"]), flush=True)
    json.dump(J, open(a.out, "w"), indent=1)


if __name__ == "__main__":
    fs_main()
