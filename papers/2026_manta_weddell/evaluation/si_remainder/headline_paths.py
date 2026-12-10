"""Constructor path against legacy path, per molecule, under one WEDDELL reading (pending items of Fig. 3).

Usage:
  python headline_paths.py --rows ROWS.json --archive ARCHIVE_DIR --pool POOL.txt --label L \
      --out OUT.json [--private OUT_ccdc_.csv] [--B 10000] [--workers 16]

Per entry: the per-frame build path from the harness probe (probe 1: polyhedron label of the constructor;
draft data/hard_by_path_freeze.paths, distinct frames in archive order) aligned with the reading's per-frame
hard finding types (row field fv_frame_types; non-empty list = hard frame).  An entry is aligned when the
reading's frame count equals the archive's distinct-frame count and its count of non-empty lists equals
n_hard_frames; only aligned entries enter frame-level rates by path.

Per molecule (RDKit canonical SMILES of the pool, draft data/per_molecule.molecule_map): the representative is
the first read and aligned entry in refcode order (build fields are identical within a molecule; checked in
per_molecule.group_consistency for the paper's reading).  A molecule is a constructor molecule when that entry
carries at least one constructor frame (at the freeze commit such entries also carry appended legacy frames:
the union since the ninth landing), otherwise a legacy molecule.  A built molecule without a read entry counts
as not clean (as in the paper's headline) and does not enter frame rates.

(a) headline per group: hard frames / frames (all frames of the molecule; for constructor molecules also the
    constructor frames alone), clean molecules / built molecules; per-molecule cluster bootstrap (draft
    data/paired_bootstrap.py, percentile 95 %, B replicates, seed 12).
(b) within-system: constructor molecules that also carry legacy frames: pooled hard rate of their constructor
    frames and of their legacy frames (each molecule once; per entry as well, for comparison with the earlier
    build's per-entry count).
(c) paired comparison on the same molecules: constructor minus legacy, pooled frame rate (ratio of sums) and
    mean of per-molecule rates (one molecule one vote), paired cluster bootstrap; sign counts; per structural
    class (SMILES graph, build_paper_data.smiles_class) and per hard-finding type.
Writes only aggregates to OUT.json; the per-molecule table with refcodes goes to --private (_ccdc_ in the name).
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

DRAFT = os.path.expanduser("~/draft_SMILES2xyz/data")
sys.path.insert(0, DRAFT)
from hard_by_path_freeze import paths  # noqa: E402
from per_molecule import molecule_map  # noqa: E402
from paired_bootstrap import Metric, compare_tools  # noqa: E402
from build_paper_data import read_pool_smiles, smiles_class  # noqa: E402


def frame_paths_of_entry(args):
    rc, ft, nh, nf, adir = args
    p = paths(os.path.join(adir, rc + ".xyz"))
    if p is None:
        return rc, None
    rec = {"arch_frames": len(p), "arch_ff": sum(p)}
    if nf is None:          # not read by the eye
        rec["read"] = False
        return rc, rec
    rec["read"] = True
    rec["n_frames"] = nf
    rec["n_hard"] = nh or 0
    if ft is None:
        ft = [[] for _ in p]
    ok = len(ft) == len(p) and (nh is None or sum(1 for t in ft if t) == nh) and nf == len(p)
    rec["aligned"] = ok
    if not ok:
        return rc, rec
    ff_t, lg_t = Counter(), Counter()
    ffh = lgh = ffc = lgc = 0
    for is_ff, t in zip(p, ft):
        hard = bool(t)
        for x in set(t or []):
            (ff_t if is_ff else lg_t)[x] += 1
        if is_ff:
            ffh += hard
            ffc += not hard
        else:
            lgh += hard
            lgc += not hard
    rec.update(ff_frames=sum(p), ff_hard=ffh, lg_frames=len(p) - sum(p), lg_hard=lgh,
               ff_clean_frames=ffc, lg_clean_frames=lgc, ff_types=dict(ff_t), lg_types=dict(lg_t))
    return rc, rec


def res_rows(results):
    out = []
    for r in results:
        d = r.as_row()
        out.append({k: (None if isinstance(v, float) and not math.isfinite(v) else v) for k, v in d.items()})
    return out


def run():
    ap = argparse.ArgumentParser()
    ap.add_argument("--rows", required=True)
    ap.add_argument("--archive", required=True)
    ap.add_argument("--pool", required=True)
    ap.add_argument("--label", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--private")
    ap.add_argument("--B", type=int, default=10000)
    ap.add_argument("--workers", type=int, default=16)
    a = ap.parse_args()
    if a.private and "_ccdc_" not in a.private:
        sys.exit("--private must contain _ccdc_")

    pool = read_pool_smiles(a.pool)
    _, groups, _, _ = molecule_map(pool)
    rows = json.load(open(a.rows))
    if isinstance(rows, dict):
        rows = list(rows.values())
    rows = {r["refcode"]: r for r in rows if r.get("refcode") in pool}
    tasks = [(rc, r.get("fv_frame_types"), r.get("n_hard_frames"), r.get("n_frames"), a.archive)
             for rc, r in rows.items()]
    E = {}
    with ProcessPoolExecutor(max_workers=a.workers) as ex:
        for rc, rec in ex.map(frame_paths_of_entry, tasks, chunksize=50):
            if rec is not None:
                E[rc] = rec
    st = Counter()
    st["rows"] = len(rows)
    for rec in E.values():
        st["built_with_frames"] += 1
        st["read"] += rec["read"]
        st["aligned"] += rec.get("aligned", False)
        st["read_not_aligned"] += rec["read"] and not rec.get("aligned", False)

    # ---------------------------------------------------------------- per molecule
    cls_cache = {}
    M = []
    for g, rcs in sorted(groups.items()):
        built = [rc for rc in rcs if rc in E]
        if not built:
            continue
        rep = next((rc for rc in built if E[rc].get("aligned")), None)
        rep_read = rep or next((rc for rc in built if E[rc]["read"]), None)
        base = E[rep_read or built[0]]
        smi = pool[built[0]]
        if smi not in cls_cache:
            cls_cache[smi] = smiles_class(smi)["cls"]
        m = {"mol": g, "refcode": rep_read or built[0], "cls": cls_cache[smi],
             "path": "constructor" if base["arch_ff"] > 0 else "legacy",
             "read": base["read"], "aligned": rep is not None, "n_entries": len(rcs)}
        if base["read"]:
            m.update(n_frames=base["n_frames"], n_hard=base["n_hard"],
                     clean=int(base["n_frames"] > 0 and base["n_hard"] == 0))
        if rep is not None:
            r = E[rep]
            for k in ("ff_frames", "ff_hard", "lg_frames", "lg_hard", "ff_clean_frames", "lg_clean_frames",
                      "ff_types", "lg_types"):
                m[k] = r[k]
        M.append(m)

    out = {"label": a.label, "rows": os.path.basename(a.rows), "archive": os.path.basename(a.archive.rstrip("/")),
           "pool": os.path.basename(a.pool), "entry_status": dict(st), "B": a.B, "seed": 12,
           "n_pool_molecules": len(groups)}
    nan = float("nan")

    def arr(ms, f):
        return np.array([float(m[f]) if f in m and m[f] is not None else nan for m in ms])

    # ---------------------------------------------------------------- (a) headline per group
    head = {}
    mets = [Metric("hard_frame_pct", "n_hard", "n_frames", 100.0, "lower", "frame"),
            Metric("clean_pct_built", "clean_b", None, 100.0, "higher", "molecule"),
            Metric("clean_pct_read", "clean", None, 100.0, "higher", "molecule"),
            Metric("hard_frame_pct_constructor_frames", "ff_hard", "ff_frames", 100.0, "lower", "frame"),
            Metric("hard_frame_pct_legacy_frames", "lg_hard", "lg_frames", 100.0, "lower", "frame")]
    for grp in ("constructor", "legacy", "all"):
        ms = [m for m in M if grp == "all" or m["path"] == grp]
        T = {"n_hard": arr(ms, "n_hard"), "n_frames": arr(ms, "n_frames"), "clean": arr(ms, "clean"),
             "clean_b": np.array([float(m.get("clean", 0)) for m in ms]),
             "ff_hard": arr(ms, "ff_hard"), "ff_frames": arr(ms, "ff_frames"),
             "lg_hard": arr(ms, "lg_hard"), "lg_frames": arr(ms, "lg_frames")}
        R = compare_tools({grp: T}, [grp], mets, ref=None, B=a.B)
        head[grp] = {"n_molecules_built": len(ms), "n_molecules_read": sum(1 for m in ms if m["read"]),
                     "n_molecules_aligned": sum(1 for m in ms if m["aligned"]),
                     "n_frames": int(np.nansum(T["n_frames"])), "n_hard_frames": int(np.nansum(T["n_hard"])),
                     "n_clean": int(np.nansum(T["clean"])),
                     "n_molecules_with_legacy_frames": sum(1 for m in ms if (m.get("lg_frames") or 0) > 0),
                     "n_constructor_frames": int(np.nansum(T["ff_frames"])),
                     "n_legacy_frames": int(np.nansum(T["lg_frames"])),
                     "estimates": res_rows(R)}
    out["share_constructor_molecules_pct"] = 100.0 * head["constructor"]["n_molecules_built"] / len(M)
    out["n_molecules_built"] = len(M)
    out["headline"] = head

    # ---------------------------------------------------------------- (b)+(c) both paths in one molecule
    both = [m for m in M if m["aligned"] and m["ff_frames"] > 0 and m["lg_frames"] > 0]
    out["within"] = {"n_molecules": len(both)}
    if both:
        ent = [e for e in E.values() if e.get("aligned") and e["ff_frames"] > 0 and e["lg_frames"] > 0]
        out["within"]["per_entry"] = {
            "n_entries": len(ent),
            "constructor_hard_pct": 100.0 * sum(e["ff_hard"] for e in ent) / sum(e["ff_frames"] for e in ent),
            "legacy_hard_pct": 100.0 * sum(e["lg_hard"] for e in ent) / sum(e["lg_frames"] for e in ent),
            "n_constructor_frames": sum(e["ff_frames"] for e in ent),
            "n_legacy_frames": sum(e["lg_frames"] for e in ent)}

        def paired(ms, types=()):
            T = {"constructor": {"h": arr(ms, "ff_hard"), "f": arr(ms, "ff_frames"),
                                 "r": arr(ms, "ff_hard") / arr(ms, "ff_frames"),
                                 "c": (arr(ms, "ff_clean_frames") > 0).astype(float)},
                 "legacy": {"h": arr(ms, "lg_hard"), "f": arr(ms, "lg_frames"),
                            "r": arr(ms, "lg_hard") / arr(ms, "lg_frames"),
                            "c": (arr(ms, "lg_clean_frames") > 0).astype(float)}}
            mm = [Metric("hard_frame_pct_pooled", "h", "f", 100.0, "lower", "frame"),
                  Metric("hard_frame_pct_mean_of_molecules", "r", None, 100.0, "lower", "molecule"),
                  Metric("one_clean_frame_pct", "c", None, 100.0, "higher", "molecule")]
            for t in types:
                T["constructor"]["t_" + t] = np.array([float(m["ff_types"].get(t, 0)) for m in ms])
                T["legacy"]["t_" + t] = np.array([float(m["lg_types"].get(t, 0)) for m in ms])
                mm.append(Metric("type:" + t, "t_" + t, "f", 100.0, "lower", "frame"))
            return res_rows(compare_tools(T, ["constructor", "legacy"], mm, ref="constructor", B=a.B,
                                          m_family=len(mm)))

        rf = arr(both, "ff_hard") / arr(both, "ff_frames")
        rl = arr(both, "lg_hard") / arr(both, "lg_frames")
        out["within"]["sign"] = {"constructor_lower": int(np.sum(rf < rl)), "equal": int(np.sum(rf == rl)),
                                 "constructor_higher": int(np.sum(rf > rl))}
        out["within"]["n_constructor_frames"] = int(np.nansum(arr(both, "ff_frames")))
        out["within"]["n_legacy_frames"] = int(np.nansum(arr(both, "lg_frames")))
        tc = Counter()
        for m in both:
            for t, v in m["ff_types"].items():
                tc[t] += v
            for t, v in m["lg_types"].items():
                tc[t] += v
        types = [t for t, v in tc.most_common() if v >= 200]
        out["within"]["paired_all"] = paired(both, types)
        out["within"]["by_class"] = {}
        for c in sorted({m["cls"] for m in both}):
            ms = [m for m in both if m["cls"] == c]
            if len(ms) >= 10:
                out["within"]["by_class"][c] = {"n_molecules": len(ms), "paired": paired(ms)}

    # hybridisation-angle detector on constructor frames (the reason for the re-reading)
    def type_share(ms, side, t):
        f = sum(m.get(side + "_frames", 0) for m in ms if m["aligned"])
        n = sum(m[side + "_types"].get(t, 0) for m in ms if m["aligned"])
        return {"frames": f, "with_type": n, "pct": 100.0 * n / f if f else None}
    out["hyb_angle"] = {s: type_share(M, s, "smiles_hyb-angle") for s in ("ff", "lg")}

    json.dump(out, open(a.out, "w"), indent=1)
    if a.private:
        with open(a.private, "w", newline="") as fh:
            w = csv.writer(fh)
            cols = ["mol", "refcode", "cls", "path", "read", "aligned", "n_entries", "n_frames", "n_hard", "clean",
                    "ff_frames", "ff_hard", "lg_frames", "lg_hard"]
            w.writerow(cols)
            for m in M:
                w.writerow([m.get(c) for c in cols])
    print(json.dumps({k: out[k] for k in ("label", "entry_status", "share_constructor_molecules_pct")}, indent=1))


if __name__ == "__main__":
    run()
