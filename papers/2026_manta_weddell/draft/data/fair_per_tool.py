#!/usr/bin/env python3
"""fair_per_tool.py -- the WEDDELL evaluations of the Supplementary data note for EVERY tool of the held-out
comparison (analysis `fair_per_tool` of si_analyses.py, run after `stage1_fair`; keys si.ftool.*, tables
data/tables/si_ftool_*.csv, figures figures/new/si_ftool_*.{pdf,png,svg} drawn by data/fair_per_tool_figures.py).

The pool tables of the Supplementary data note (hard frames, hard-finding classes against the crystal floor,
structural classes, metal by coordination number, isomer coverage, crystal isomer) are MANTA's frozen build on
the 6000-entry pool.  Here the same definitions are applied to every tool of the fair comparison (block
`stage1_fair` of final_inputs.yaml), on the SAME molecules: the held-out common set of fair_heldout.py (subset
'common', read from the private fair_sets.json that stage1_fair writes in the same run), one vote per molecule
(weights 1/entries of the molecule; the held-out set is SMILES-deduplicated, so normally 1).

Per system and tool (a tool that did not build a molecule of the common set keeps it in every denominator over
the set and scores 0 there; shares over READ molecules say so):
  hard share     n_hard_frames / n_frames of the tool's judged frames (hard = >= 1 hard WEDDELL finding); mean over
                 read molecules (one vote per molecule); the frame-pooled ratio of sums is in the CSV
  clean          >= 1 clean frame (judge and probe; the primary endpoint of si.fair.common.*), over the set
  no hard frame  read, >= 1 frame, no hard frame (the 'clean molecule' of the pool tables), over the set
  valid          >= 1 topologically correct frame (WEDDELL topo_correct_frame), over read molecules
  class share    share of the molecule's frames carrying a hard-finding class (rows fv_frame_types), mean over read
                 molecules; crystal floor = the pool's metal crystals (hard_classes_realitygap.csv, same version)
  isomers        expected set = the most frequent count over the tools' readings (as si.fair isocov); coverage
                 min(built, expected) / expected, binned 0 / 1-49 / 50-99 / 100 %, over the molecules with an
                 expected set (not built = 0 %); crystal isomer as the tool's own reading determines it
                 (ccdc_isomer_realized: built on a topologically valid frame)
  d count        four-coordinate d8 / d10 polyhedron defaults per tool: curated.polyhedron_defaults_common (copied
                 into a table here, not recomputed)
  frame count    frames per molecule (mean, median, 90th percentile) and clean among the first k frames (si.fair)
  chemical space clean and no-hard-frame shares by ligand class and by centre metal; ligand classes from the
                 SMILES-graph decomposition of the common set (stage1_fair.decomposition, bench_competitors/
                 delfin_decomp.py) with the pool's classifier (si_analyses.ligand_classes_of)
  taxonomy       share of frames carrying each of the ten most frequent hard classes by structural and ligand class
Structural classes from the SMILES graph only (build_paper_data.smiles_class: multinuclear before hapto before CN);
groups with fewer than MIN_N molecules carry no rate.  Bootstrap: 2000 resamples of CSD families (seed 12).

Private caches (per refcode, no coordinates) in {private}/fair_cache/ftool_*.json; tables are aggregates only.
"""
from __future__ import annotations

import csv
import json
import math
import os
import re
import sys
from collections import Counter, defaultdict
from multiprocessing import get_context

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import fair_heldout as FH  # noqa: E402
import paper_inputs as PI  # noqa: E402

CACHE_VERSION = 2
MIN_N = 10
TOP_CELLS = 16
TAX_MIN_N = 20                           # groups of the taxonomy (as the pool version)
# order and names of the comparison tables of the SI (Table si-fair-losses)
ORDER = ("manta", "mecobi", "mecobi_norelax", "mace", "mace_ext", "architector", "architector_norelax",
         "molsimplify", "molassembler", "rxembed")
NAME = {"manta": "MANTA", "mecobi": "MeCoBi (xTB)", "mecobi_norelax": "MeCoBi, no relaxation",
        "mace": "epic-MACE", "mace_ext": "epic-MACE, extended", "architector": "Architector",
        "architector_norelax": "Architector, no relaxation", "molsimplify": "molSimplify",
        "molassembler": "Molassembler", "rxembed": "rxembed"}
CLASS_ORDER = ["CN <= 3", "CN 4", "CN 5", "CN 6", "CN >= 7", "hapto (eta)", "multinuclear"]
DENT_ORDER = ["monodentate only", "bidentate", "tridentate", "tetradentate+"]
COV_BINS = (("0", lambda c: c <= 0), ("1_49", lambda c: 0 < c < 50), ("50_99", lambda c: 50 <= c < 100),
            ("100", lambda c: c >= 100))


def ft_slug(s):
    s = str(s).lower().replace("<=", "le").replace(">=", "ge").replace("+", "plus").replace("(eta)", "")
    return re.sub(r"[^a-z0-9]+", "_", s).strip("_")


# ============================================================================ per-system inputs (cached)
def _ft_rows_job(args):
    label, rows_p, ids, cache = args
    stamp = [os.path.basename(rows_p), os.path.getsize(rows_p), int(os.path.getmtime(rows_p))]
    if os.path.exists(cache):
        try:
            d = json.load(open(cache))
            if d.get("version") == CACHE_VERSION and d.get("stamp") == stamp and d.get("n_ids") == len(ids):
                return label, d["sys"]
        except Exception:
            pass
    print(f"[ftool] reading {os.path.basename(rows_p)}", flush=True)
    idset = set(ids)
    R = json.load(open(rows_p))
    R = list(R.values()) if isinstance(R, dict) else R
    out = {}
    for r in R:
        if not isinstance(r, dict) or r.get("refcode") not in idset or r.get("n_frames") is None:
            continue
        ft = r.get("fv_frame_types") or []
        ty = Counter()
        for tys in ft:
            for x in set(tys or []):
                ty[x] += 1
        out[r["refcode"]] = {"nf": r.get("n_frames") or 0, "nh": r.get("n_hard_frames") or 0, "ty": dict(ty),
                             "nft": len(ft), "nhft": sum(1 for tys in ft if tys),
                             "topo": bool(r.get("topo_correct_frame")), "nit": r.get("n_isomers_theory"),
                             "nib": r.get("n_isomers_built"), "xiso": r.get("ccdc_isomer_realized"),
                             "xin": r.get("ccdc_isomer_in_expected")}
    del R
    json.dump({"version": CACHE_VERSION, "stamp": stamp, "n_ids": len(ids), "sys": out}, open(cache, "w"))
    return label, out


def ft_rows_digests(jobs, workers):
    """{label: {refcode: record}}, the rows files read in a small process pool (one file per process)."""
    if not jobs:
        return {}
    with get_context("fork").Pool(max(1, min(workers, len(jobs)))) as pl:
        return dict(pl.imap_unordered(_ft_rows_job, jobs))


def ft_smiles_classes(smiles, cache):
    if os.path.exists(cache):
        d = json.load(open(cache))
        if set(d) == set(smiles):
            return d
    import build_paper_data as BPD
    d = {}
    for rid, s in smiles.items():
        c = BPD.smiles_class(s)
        d[rid] = {"cls": c["cls"], "dent": c.get("dent_cls"), "metal": c.get("metal"), "cn": c.get("cn")}
    json.dump(d, open(cache, "w"))
    return d


# ============================================================================ statistics
def ft_boot_mean(vals, wts, fam, B=2000, seed=12):
    """95 % percentile CI of sum(w*v)/sum(w), resampling CSD families (all entries of a family together)."""
    if not len(vals):
        return (None, None)
    fams = sorted(set(fam))
    fi = {f: i for i, f in enumerate(fams)}
    nu, de = np.zeros(len(fams)), np.zeros(len(fams))
    for v, w, f in zip(vals, wts, fam):
        nu[fi[f]] += w * v
        de[fi[f]] += w
    rng = np.random.default_rng(seed)
    out = []
    while len(out) < B:
        k = min(250, B - len(out))
        idx = rng.integers(0, len(fams), size=(k, len(fams)))
        out.extend((nu[idx].sum(1) / np.maximum(de[idx].sum(1), 1e-12)).tolist())
    return (float(np.percentile(out, 2.5)), float(np.percentile(out, 97.5)))


def ft_wmean(pairs):
    """pairs = [(value, weight)] -> weighted mean or None."""
    W = sum(w for _v, w in pairs)
    return None if W <= 0 else sum(v * w for v, w in pairs) / W


def ft_wquant(v, w, q):
    if not v:
        return None
    o = np.argsort(v)
    v, w = np.asarray(v, float)[o], np.asarray(w, float)[o]
    c = np.cumsum(w) / w.sum()
    return float(v[min(int(np.searchsorted(c, q)), len(v) - 1)])


# ============================================================================ the analysis
def analysis_fair_per_tool(cfg, N, si_write_csv, tdir, ligand_classes=None, ligand_order=None):
    """Writes the tables and numbers; returns (written table paths, data for the figures)."""
    N.drop_prefix("si.ftool.")
    fc = FH.fair_cfg(cfg)
    roots = cfg["roots"]
    results = roots["results"]
    cache_dir = os.path.join(roots["private"], "fair_cache")
    sp = os.path.join(cache_dir, "fair_sets.json")
    if not PI.input_exists(fc.get("members")) or not os.path.exists(sp):
        print("[ftool] pending: no held-out members or no fair_sets.json (run stage1_fair first)", flush=True)
        return [], None
    smiles = FH.read_ids_smiles(fc["members"])
    ids = sorted(smiles)
    sets = json.load(open(sp))
    common = sorted(sets.get("common") or [])
    nomace = sorted(sets.get("common_without_mace") or [])   # not registered: the common rule without epic-MACE
    mol = FH.molecule_keys(smiles, os.path.join(cache_dir, "stage1_molecules.json"))
    nmol = Counter(mol.values())
    w = {r: 1.0 / nmol[mol[r]] for r in ids}
    fam = {r: r[:6] for r in ids}
    src = os.path.basename(fc["members"])
    tc = fc.get("tools") or {}
    tools = [t for t in ORDER if t in tc] + [t for t in tc if t not in ORDER]
    # ---- per tool: build status, reading, fair digest (clean frames), rows digest (frame types)
    status, reading, D, label = {}, {}, {}, {}
    jobs = []
    for t in tools:
        c = tc[t] or {}
        L = label[t] = c.get("label")
        bs = json.load(open(c["build"])) if PI.input_exists(c.get("build")) else {}
        status[t] = {r: bs.get(r, "missing") for r in ids}
        rp, rd = FH.rows_choice(results, L, bool(c.get("provisional")), c.get("rows_partial"), fc.get("rows_dir"))
        reading[t] = (rp, rd)
        dp = os.path.join(cache_dir, f"fair_digest_{L}.json")
        if rp is None or not os.path.exists(dp):
            continue
        dd = json.load(open(dp))
        if dd.get("version") != FH.DIGEST_VERSION:
            print(f"[ftool] {t}: fair digest of an older version, skipped", flush=True)
            continue
        D[t] = dd["sys"]
        jobs.append((L, rp, ids, os.path.join(cache_dir, f"ftool_rows_{L}.json")))
    RD = ft_rows_digests(jobs, int(fc.get("workers") or 4))
    ready = [t for t in tools if t in D and label[t] in RD]
    pend = [t for t in tools if t not in ready]
    cls = ft_smiles_classes({r: smiles[r] for r in ids}, os.path.join(cache_dir, "ftool_classes.json"))

    def put(key, value, definition, st="final"):
        if value is None or (isinstance(value, float) and not math.isfinite(value)):
            return
        N.put("si.ftool." + key, value, definition, src, status=st)

    put("n_common", len(common), "molecules of the held-out common set on which every per-tool evaluation is made")
    put("n_tools", len(ready), "tools evaluated per tool (final WEDDELL reading)")

    # ---- per system values
    V = {}
    chk_bad = Counter()
    for t in ready:
        V[t] = {}
        for r in sorted(set(common) | set(nomace)):
            built = status[t][r] in FH.BUILT
            rec = D[t].get(r) or {}
            rr = RD[label[t]].get(r)
            read = built and rec.get("row") == "read" and rr is not None
            if read and (rr["nft"] > rr["nf"] or rr["nhft"] != rr["nh"]):
                chk_bad[t] += 1
            V[t][r] = dict(read=read, nf=rr["nf"] if read else 0, nh=rr["nh"] if read else 0,
                           clean=1.0 if (read and (rec.get("ncl") or 0) > 0) else 0.0,
                           ty=rr["ty"] if read else {}, topo=bool(read and rr["topo"]),
                           nib=rr["nib"] if read else None, nit=rr["nit"] if read else None,
                           xiso=rr["xiso"] if read else None, st=status[t][r])
        put(f"check.{t}.n_frame_list_mismatch", chk_bad[t], f"{NAME[t]}: read common molecules whose per-frame type "
            "list is longer than n_frames or whose hard frames in it differ from n_hard_frames (0 = consistent; "
            "the list may end before the last clean frames, which are counted from n_frames)")
    # expected isomer set: the most frequent count over the tools' readings (as si.fair isocov)
    votes = defaultdict(list)
    for t in ready:
        for r in common:
            n = V[t][r]["nit"]
            if isinstance(n, int) and n > 0:
                votes[r].append(n)
    theory = {r: Counter(v).most_common(1)[0][0] for r, v in votes.items()}

    def ft_numbers(t, rs):
        """the per-tool numbers on the molecules rs."""
        rd = [r for r in rs if V[t][r]["read"] and V[t][r]["nf"] > 0]
        o = {"n": len(rs), "n_read": len(rd)}
        o["hard_pct"] = None if not rd else 100 * ft_wmean([(V[t][r]["nh"] / V[t][r]["nf"], w[r]) for r in rd])
        F = sum(w[r] * V[t][r]["nf"] for r in rd)
        o["hard_pooled_pct"] = None if not F else 100 * sum(w[r] * V[t][r]["nh"] for r in rd) / F
        o["clean_pct"] = None if not rs else 100 * ft_wmean([(V[t][r]["clean"], w[r]) for r in rs])
        rds = set(rd)
        o["nohard_pct"] = None if not rs else 100 * ft_wmean([(1.0 if (r in rds and V[t][r]["nh"] == 0) else 0.0,
                                                               w[r]) for r in rs])
        o["valid_pct"] = None if not rd else 100 * ft_wmean([(1.0 if V[t][r]["topo"] else 0.0, w[r]) for r in rd])
        o["frames_mean"] = None if not rd else ft_wmean([(V[t][r]["nf"], w[r]) for r in rd])
        o["frames_median"] = ft_wquant([V[t][r]["nf"] for r in rd], [w[r] for r in rd], 0.5)
        return o

    # ================= (1) headline per tool
    head, hrows = {}, []
    for t in ready:
        s = head[t] = ft_numbers(t, common)
        rd = [r for r in common if V[t][r]["read"] and V[t][r]["nf"] > 0]
        lo, hi = ft_boot_mean([V[t][r]["nh"] / V[t][r]["nf"] for r in rd], [w[r] for r in rd], [fam[r] for r in rd])
        s["hard_lo"], s["hard_hi"] = (None if lo is None else 100 * lo), (None if hi is None else 100 * hi)
        lo, hi = ft_boot_mean([1.0 if (V[t][r]["read"] and V[t][r]["nf"] > 0 and V[t][r]["nh"] == 0) else 0.0
                               for r in common], [w[r] for r in common], [fam[r] for r in common])
        s["nohard_lo"], s["nohard_hi"] = (None if lo is None else 100 * lo), (None if hi is None else 100 * hi)
        s["n_frames"] = int(sum(V[t][r]["nf"] for r in rd))
        s["frames_p90"] = ft_wquant([V[t][r]["nf"] for r in rd], [w[r] for r in rd], 0.9)
        s["n_not_built"] = sum(1 for r in common if V[t][r]["st"] not in FH.BUILT)
        s["n_one_frame_pct"] = (100.0 * sum(1 for r in rd if V[t][r]["nf"] == 1) / len(rd)) if rd else None
        nm = NAME[t]
        for k, dfn in (("n_read", "common molecules the tool built and WEDDELL read"),
                       ("n_not_built", "common molecules the tool did not build (failed, empty, time-out, memory)"),
                       ("n_frames", "judged frames on the common set"),
                       ("frames_mean", "mean judged frames per read molecule"),
                       ("frames_median", "median judged frames per read molecule"),
                       ("frames_p90", "90th percentile of judged frames per read molecule"),
                       ("n_one_frame_pct", "read molecules with exactly one judged frame (%)"),
                       ("hard_pct", "mean per-molecule share of hard frames (%), over read molecules"),
                       ("hard_lo", "95 % CI low of hard_pct (bootstrap over CSD families)"),
                       ("hard_hi", "95 % CI high of hard_pct"),
                       ("hard_pooled_pct", "hard frames / frames pooled over the read molecules (%)"),
                       ("clean_pct", ">= 1 clean frame (judge and probe), % of the common set"),
                       ("nohard_pct", "no hard frame at all (every frame hard-free), % of the common set"),
                       ("nohard_lo", "95 % CI low of nohard_pct"), ("nohard_hi", "95 % CI high of nohard_pct"),
                       ("valid_pct", ">= 1 topologically correct frame, % of read molecules")):
            put(f"head.{t}.{k}", s.get(k), f"{nm}, held-out common set: {dfn}")
        hrows.append([t, NAME[t], reading[t][1]] + [s.get(k) for k in (
            "n", "n_read", "n_not_built", "n_frames", "frames_mean", "frames_median", "frames_p90", "n_one_frame_pct",
            "hard_pct", "hard_lo", "hard_hi", "hard_pooled_pct", "clean_pct", "nohard_pct", "nohard_lo", "nohard_hi",
            "valid_pct")])
    for t in pend:
        hrows.append([t, NAME.get(t, t), "pending"] + [None] * 17)
    si_write_csv("si_ftool_headline.csv", ["tool", "name", "reading", "n_common", "n_read", "n_not_built", "n_frames",
                 "frames_per_molecule_mean", "frames_per_molecule_median", "frames_per_molecule_p90",
                 "one_frame_pct", "hard_frame_pct_mean_per_molecule", "hard_ci_lo", "hard_ci_hi",
                 "hard_frame_pct_pooled", "clean_pct", "no_hard_frame_pct", "no_hard_ci_lo", "no_hard_ci_hi",
                 "valid_pct_of_read"], hrows)

    # ================= (2) hard-finding classes: share of frames per molecule, crystal floor
    floor = {}
    rg = os.path.join(tdir, "hard_classes_realitygap.csv")
    if os.path.exists(rg):
        for r_ in csv.DictReader(open(rg)):
            floor[r_["finding_class"]] = float(r_["clean_crystal_pct"])
    csh, cmol = {}, {}
    for t in ready:
        rd = [r for r in common if V[t][r]["read"] and V[t][r]["nf"] > 0]
        W = sum(w[r] for r in rd)
        acc, accm = Counter(), Counter()
        for r in rd:
            for ty, n in V[t][r]["ty"].items():
                acc[ty] += w[r] * n / V[t][r]["nf"]
                accm[ty] += w[r]
        csh[t] = {ty: 100 * v / W for ty, v in acc.items()} if W else {}
        cmol[t] = {ty: 100 * v / W for ty, v in accm.items()} if W else {}
    # the classes shown: MANTA's twelve of the pool table plus every tool's four largest
    top12 = []
    p12 = os.path.join(tdir, "hard_classes_top12_per_molecule.csv")
    if os.path.exists(p12):
        top12 = [r_["finding_class"] for r_ in csv.DictReader(open(p12))]
    shown = list(top12)
    for t in ready:
        for ty, _v in sorted(csh[t].items(), key=lambda kv: -kv[1])[:4]:
            if ty not in shown:
                shown.append(ty)
    allty = sorted({ty for t in ready for ty in csh[t]}, key=lambda ty: -max(csh[t].get(ty, 0) for t in ready))
    si_write_csv("si_ftool_hard_classes.csv", ["finding_class", "shown_in_si", "crystal_floor_pct"]
                 + [f"{t}_frame_pct" for t in ready] + [f"{t}_molecule_pct" for t in ready],
                 [[ty, int(ty in shown), floor.get(ty)] + [round(csh[t].get(ty, 0.0), 4) for t in ready]
                  + [round(cmol[t].get(ty, 0.0), 4) for t in ready] for ty in allty])
    put("classes.n_shown", len(shown), "hard-finding classes shown per tool (MANTA's twelve of the pool table and "
        "every tool's four largest)")
    for ty in shown:
        k = ft_slug(ty)
        if floor.get(ty) is not None:
            put(f"classes.{k}.crystal", floor[ty], f"pool metal crystals carrying the hard class '{ty}' (%)")
        for t in ready:
            put(f"classes.{k}.{t}", csh[t].get(ty, 0.0), f"{NAME[t]}, held-out common set: mean per-molecule share "
                f"of frames carrying the hard class '{ty}' (%)")
    for t in ready:
        if csh[t]:
            dom = max(csh[t].items(), key=lambda kv: kv[1])
            put(f"classes.dominant.{t}.share", dom[1], f"{NAME[t]}: share of frames carrying its most frequent "
                f"hard class ('{dom[0]}', %)")

    # ================= (3) structural classes and denticity, on the common set (every tool) and, because the
    # common set is in effect epic-MACE's domain (CN 4 and 6), also on the common set without epic-MACE (not
    # registered; epic-MACE marked as outside its domain)
    srows, struct, struct_nm = [], {}, {}
    for setname, rset, tl, store, pre in (("common", common, ready, struct, "struct"),
                                          ("common_without_mace", nomace, [t for t in ready if not t.startswith("mace")],
                                           struct_nm, "struct_nm")):
        for grp, key, order in (("structural", "cls", CLASS_ORDER), ("denticity", "dent", DENT_ORDER)):
            for c in order:
                rs = [r for r in rset if cls[r][key] == c]
                put(f"{pre}.{ft_slug(c)}.n", len(rs), f"molecules of the subset '{setname}' in the {grp} class "
                    f"'{c}' (SMILES graph)")
                for t in tl:
                    s = store[(c, t)] = ft_numbers(t, rs)
                    srows.append([setname, grp, c, t, s["n"], s["n_read"], s["hard_pct"], s["hard_pooled_pct"],
                                  s["clean_pct"], s["nohard_pct"], s["valid_pct"], s["frames_mean"]])
                    if len(rs) < MIN_N:
                        continue
                    for m, dfn in (("hard_pct", "mean per-molecule share of hard frames (%)"),
                                   ("clean_pct", ">= 1 clean frame (%)"), ("nohard_pct", "no hard frame (%)"),
                                   ("valid_pct", ">= 1 topologically correct frame (% of read)"),
                                   ("frames_mean", "mean frames per read molecule")):
                        put(f"{pre}.{ft_slug(c)}.{t}.{m}", s[m], f"{NAME[t]}, molecules of the subset '{setname}' "
                            f"in the {grp} class '{c}': {dfn}")
    put("n_common_without_mace", len(nomace), "molecules of the common set without epic-MACE (not registered)")
    si_write_csv("si_ftool_classes.csv", ["subset", "grouping", "class", "tool", "n_molecules", "n_read",
                 "hard_frame_pct_mean_per_molecule", "hard_frame_pct_pooled", "clean_pct", "no_hard_frame_pct",
                 "valid_pct_of_read", "frames_per_molecule_mean"], srows)

    # ================= (4) metal x coordination number (mononuclear, non-hapto; cells with >= MIN_N molecules)
    cells = defaultdict(list)
    for r in common:
        c = cls[r]
        if c["metal"] and c["cn"] and c["cls"].startswith("CN"):
            cells[(c["metal"], c["cn"])].append(r)
    keep = sorted([k for k, v in cells.items() if len(v) >= MIN_N], key=lambda k: (-len(cells[k]), k))
    mrows, mcn = [], {}
    for (m, cn) in keep:
        rs = cells[(m, cn)]
        for t in ready:
            s = mcn[(m, cn, t)] = ft_numbers(t, rs)
            mrows.append([m, cn, t, s["n"], s["n_read"], s["hard_pct"], s["clean_pct"], s["nohard_pct"]])
    si_write_csv("si_ftool_metal_cn.csv", ["metal", "cn", "tool", "n_molecules", "n_read",
                 "hard_frame_pct_mean_per_molecule", "clean_pct", "no_hard_frame_pct"], mrows)
    put("metal_cn.n_cells", len(keep), f"metal x CN cells of the common set with >= {MIN_N} molecules")
    put("metal_cn.n_molecules", sum(len(cells[k]) for k in keep), "common molecules in those cells")
    put("metal_cn.n_top", min(TOP_CELLS, len(keep)), "cells shown in the table (most frequent)")
    for (m, cn) in keep[:TOP_CELLS]:
        k = f"{ft_slug(m)}{cn}"
        put(f"metal_cn.{k}.n", len(cells[(m, cn)]), f"common molecules with centre {m} and CN {cn}")
        for t in ready:
            s = mcn[(m, cn, t)]
            put(f"metal_cn.{k}.{t}.clean_pct", s["clean_pct"], f"{NAME[t]}: >= 1 clean frame, {m} CN {cn} (%)")
            put(f"metal_cn.{k}.{t}.hard_pct", s["hard_pct"], f"{NAME[t]}: mean hard-frame share, {m} CN {cn} (%)")

    # ================= (5) isomers
    irows, iso = [], {}
    rt = [r for r in common if r in theory]
    put("iso.n_theory", len(rt), "common molecules with a non-empty expected isomer set (most frequent count "
        "over the tools' readings)")
    for t in ready:
        nb = {r: (min(V[t][r]["nib"], theory[r]) if V[t][r]["read"] and isinstance(V[t][r]["nib"], (int, float))
                  else 0) for r in rt}
        cov = {r: 100.0 * nb[r] / theory[r] for r in rt}
        bins = {b: sum(w[r] for r in rt if f(cov[r])) for b, f in COV_BINS}
        rd = [r for r in common if V[t][r]["read"]]
        s = dict(yes=sum(w[r] for r in rd if V[t][r]["xiso"] is True),
                 no=sum(w[r] for r in rd if V[t][r]["xiso"] is False),
                 nd=sum(w[r] for r in rd if V[t][r]["xiso"] is None),
                 not_read=sum(w[r] for r in common if not V[t][r]["read"]),
                 above=sum(1 for r in rd if isinstance(V[t][r]["nib"], int) and isinstance(V[t][r]["nit"], int)
                           and V[t][r]["nib"] > V[t][r]["nit"]),
                 pooled=(100.0 * sum(nb.values()) / sum(theory[r] for r in rt)) if rt else None,
                 mean_cov=(sum(w[r] * cov[r] for r in rt) / sum(w[r] for r in rt)) if rt else None)
        s["pct_det"] = 100 * s["yes"] / (s["yes"] + s["no"]) if (s["yes"] + s["no"]) else None
        own = [r for r in rd if r in theory and isinstance(V[t][r]["nit"], int)]
        s["own_eq_pct"] = 100.0 * sum(1 for r in own if V[t][r]["nit"] == theory[r]) / len(own) if own else None
        for b, _f in COV_BINS:
            s[f"bin_{b}"] = bins[b]
            s[f"bin_{b}_pct"] = 100.0 * bins[b] / sum(w[r] for r in rt) if rt else None
        iso[t] = s
        irows.append([t, len(rt)] + [round(bins[b], 3) for b, _ in COV_BINS] + [s["pooled"], s["mean_cov"], s["yes"],
                     s["no"], s["nd"], s["not_read"], s["pct_det"], s["above"], s["own_eq_pct"]])
        nm = NAME[t]
        for k, dfn in (("pooled", "expected isomers built, pooled over the molecules with an expected set (%)"),
                       ("mean_cov", "mean per-molecule share of the expected set built (%)"),
                       ("bin_0", "molecules realising none of the expected set"),
                       ("bin_1_49", "molecules realising 1-49 % of it"), ("bin_50_99", "molecules realising 50-99 %"),
                       ("bin_100", "molecules realising all of it"),
                       ("bin_0_pct", "% realising none"), ("bin_1_49_pct", "% realising 1-49 %"),
                       ("bin_50_99_pct", "% realising 50-99 %"), ("bin_100_pct", "% realising all"),
                       ("yes", "read molecules on which the crystal isomer is built on a valid frame"),
                       ("no", "read molecules on which it is determinable and not built"),
                       ("nd", "read molecules on which the tool's reading cannot determine it"),
                       ("not_read", "common molecules the tool did not build"),
                       ("pct_det", "crystal isomer built, % of the molecules its own reading determines"),
                       ("above", "read molecules whose realised count exceeds the tool's own expected count"),
                       ("own_eq_pct", "the tool's own expected count equals the common one (% of read molecules)")):
            v = s.get(k)
            if isinstance(v, float) and not k.endswith("pct") and k not in ("pooled", "mean_cov"):
                v = int(round(v)) if abs(v - round(v)) < 1e-9 else round(v, 3)
            put(f"iso.{t}.{k}", v, f"{nm}, held-out common set: {dfn}")
    si_write_csv("si_ftool_isomers.csv", ["tool", "n_with_expected_set", "cov_0", "cov_1_49", "cov_50_99", "cov_100",
                 "pooled_coverage_pct", "mean_coverage_pct", "crystal_isomer_yes", "crystal_isomer_no",
                 "crystal_isomer_nd", "not_built", "crystal_isomer_pct_of_determinable",
                 "realised_above_own_expected", "own_expected_equals_common_pct"], irows)

    # ================= (6) frame count: clean among the first k frames (si.fair.common.*)
    def reg(key):
        e = N.d.get(key)
        return None if e is None else e.get("value")
    frows = []
    for t in ready:
        frows.append([t] + [reg(f"si.fair.common.{t}.clean_k{k}") for k in (1, 3, 10)]
                     + [reg(f"si.fair.common.{t}.clean"), head[t]["frames_mean"], head[t]["frames_median"],
                        head[t]["frames_p90"], head[t]["n_one_frame_pct"], head[t]["nohard_pct"]])
    si_write_csv("si_ftool_frame_count.csv", ["tool", "clean_first1_pct", "clean_first3_pct", "clean_first10_pct",
                 "clean_all_frames_pct", "frames_mean", "frames_median", "frames_p90", "one_frame_pct",
                 "no_hard_frame_pct"], frows)
    few = []
    for t in ready:
        a, b = reg(f"si.fair.common.{t}.clean"), reg(f"si.fair.common.{t}.clean_k1")
        if a is None or b is None:
            continue
        put(f"gain.{t}", a - b, f"{NAME[t]}: >= 1 clean frame among all frames minus among the first frame, common set "
            "[percentage points]")
        if (head[t]["frames_median"] or 0) < 10:
            few.append(a - b)
    if few:
        put("gain.max_few", max(few), "largest gain from the first to all frames among the tools with a median below "
            "ten frames per molecule [percentage points]")

    # ================= (7) d count (curated, copied into a table)
    cur = {}
    cp = os.path.join(HERE, "curated_numbers.json")
    if os.path.exists(cp):
        cur = (json.load(open(cp)).get("polyhedron_defaults_common") or {}).get("value") or {}
    dk = ("d8_first_pct", "d8_majority_pct", "d8_any_pct", "d8_frame_share_pct", "d10_first_pct", "d10_majority_pct",
          "d10_any_pct", "d10_frame_share_pct")
    si_write_csv("si_ftool_dcount.csv", ["tool"] + list(dk),
                 [[t] + [((cur.get("tools") or {}).get(t) or {}).get(k) for k in dk] for t in ready])

    # ================= (8) chemical space: clean shares by ligand class and by metal (counterpart of the pool's
    # metal x ligand-class map).  Ligand classes from the SMILES-graph decomposition of the common set
    # (bench_competitors/delfin_decomp.py, the same split and classifier as the pool's); a molecule belongs to every
    # class among its ligands; a molecule the decomposition could not split is 'unclassified'.
    chem, lig_order, metals = {}, [], []
    tax, tax_types, tax_groups = {}, [], []
    if ligand_classes:
        lig_order = list(ligand_order or sorted({c for r in common for c in (ligand_classes.get(r) or (None, ()))[1]}))
        LCm = {r: (ligand_classes.get(r) or (None, {"unclassified"})) for r in common}
        put("chem.n_unclassified", sum(1 for r in common if "unclassified" in LCm[r][1]),
            "common molecules the ligand decomposition could not split (no ligand class)")
        mcount = Counter(LCm[r][0] for r in common if LCm[r][0])
        metals = [m for m, _n in mcount.most_common(16)]
        crow = []
        for kind, keys, member in (("ligand", lig_order, lambda r, k: k in LCm[r][1]),
                                   ("metal", metals, lambda r, k: LCm[r][0] == k)):
            for k in keys:
                rs = [r for r in common if member(r, k)]
                put(f"chem.{kind}.{ft_slug(k)}.n", len(rs), f"common molecules with {kind} '{k}'")
                for t in ready:
                    s = chem[(kind, k, t)] = ft_numbers(t, rs) if len(rs) >= MIN_N else {"n": len(rs)}
                    crow.append([kind, k, t, len(rs), s.get("clean_pct"), s.get("nohard_pct"), s.get("hard_pct")])
                    if len(rs) >= MIN_N:
                        put(f"chem.{kind}.{ft_slug(k)}.{t}.clean_pct", s["clean_pct"], f"{NAME[t]}: >= 1 clean "
                            f"frame, common molecules with {kind} '{k}' (%)")
                        put(f"chem.{kind}.{ft_slug(k)}.{t}.nohard_pct", s["nohard_pct"], f"{NAME[t]}: no hard frame, "
                            f"common molecules with {kind} '{k}' (%)")
        si_write_csv("si_ftool_chemspace.csv", ["grouping", "group", "tool", "n_molecules", "clean_pct",
                     "no_hard_frame_pct", "hard_frame_pct_mean_per_molecule"], crow)

        # ================= (9) hard-finding types by structural and ligand class (counterpart of the pool's
        # taxonomy): mean per-molecule share of frames carrying each of the ten most frequent classes (mean over the
        # tools of their common-set shares), per group with >= TAX_MIN_N molecules; dominant = the class with the
        # largest share in the group, over every class
        allty = {ty for t in ready for ty in csh[t]}
        tax_types = sorted(allty, key=lambda ty: -sum(csh[t].get(ty, 0.0) for t in ready))[:10]
        groups = [("structural class", c, [r for r in common if cls[r]["cls"] == c]) for c in CLASS_ORDER] + \
                 [("ligand class", c, [r for r in common if c in LCm[r][1]]) for c in lig_order]
        trow = []
        for gk, g, rs in groups:
            if len(rs) < TAX_MIN_N:
                continue
            tax_groups.append((gk, g, len(rs)))
            for t in ready:
                rd = [r for r in rs if V[t][r]["read"] and V[t][r]["nf"] > 0]
                W = sum(w[r] for r in rd)
                acc = Counter()
                for r in rd:
                    for ty, n in V[t][r]["ty"].items():
                        acc[ty] += w[r] * n / V[t][r]["nf"]
                sh = {ty: 100.0 * v / W for ty, v in acc.items()} if W else {}
                dom = max(sh.items(), key=lambda kv: kv[1]) if sh else (None, 0.0)
                tax[(g, t)] = dict(sh=sh, dom=dom[0], dom_share=dom[1], n_read=len(rd))
                trow.append([gk, g, t, len(rs), len(rd), dom[0], dom[1]] + [sh.get(ty, 0.0) for ty in tax_types])
                put(f"tax.{ft_slug(g)}.{t}.dominant_share", dom[1], f"{NAME[t]}: share of frames carrying the dominant "
                    f"hard class ('{dom[0]}') in the {gk} '{g}' of the common set (%)")
        si_write_csv("si_ftool_taxonomy.csv", ["grouping", "group", "tool", "n_molecules", "n_read", "dominant_class",
                     "dominant_frame_pct"] + [f"{ty}_frame_pct" for ty in tax_types], trow)

    for t in pend:
        print(f"[ftool] {t}: pending (no reading or no digest)", flush=True)
    data = dict(ready=ready, name=NAME, head=head, csh=csh, shown=shown, floor=floor, struct=struct, struct_nm=struct_nm,
                n_nomace=len(nomace),
                class_order=CLASS_ORDER, dent_order=DENT_ORDER, keep=keep, ncell={k: len(v) for k, v in cells.items()},
                mcn=mcn, iso=iso, frows=frows, cur=cur, n_common=len(common), n_theory=len(rt), min_n=MIN_N,
                unread={t: reg(f"si.fair.status.{t}.n_unread") for t in ready}, reading=reading,
                chem=chem, lig_order=lig_order, metals=metals, tax=tax, tax_types=tax_types, tax_groups=tax_groups)
    return [os.path.join(tdir, f) for f in ("si_ftool_headline.csv", "si_ftool_hard_classes.csv",
                                            "si_ftool_classes.csv", "si_ftool_metal_cn.csv", "si_ftool_isomers.csv",
                                            "si_ftool_frame_count.csv", "si_ftool_dcount.csv", "si_ftool_chemspace.csv",
                                            "si_ftool_taxonomy.csv")], data
