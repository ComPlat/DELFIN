#!/usr/bin/env python3
"""extra_metrics.py -- the two additional Ebene-C measures of the pre-registration (Nachtrag 13.11.2026, 1 C):
share of frames whose bond graph or coordination number changes during the relaxation, and the mean displacement,
per tool; per frame AND per molecule (the endpoints are per molecule; the per-molecule TSV is the input of the
clustered bootstrap of the common endpoint step).

    extra_metrics.py --post POST_STAGE/post_<T>.tsv.gz --cframes C_RUN/ebene_c_frames.tsv --tool T
                     --out-json NEW.json --out-tsv NEW.tsv

Two scopes:
  all_units  every relaxed unit (frame x allowed spin) with an xTB geometry (relaxed_read = 1)
  ebene_c    the Ebene-C frames (k best per isomer, chosen spin, written = 1 in ebene_c_frames.tsv)
Per scope:
  graph_changed   a covalent bond (incl. metal-ligand; d < 1.3 x sum of Cordero radii, xtb_unit.py) broken or formed
  cn_changed      the coordination number of a metal changed (same criterion)
  graph_or_cn     either of the two  <- the pre-registered measure
  isokey_graph_changed  the bond-graph part of the isomer key (1.20 x radii, 1-WL, post_xtb_reading.py) changed
  isomer_changed  the isomer key (graph + arrangement at the metal) changed
  rmsd_heavy      Kabsch RMSD of the heavy atoms start -> relaxed (A); mean and median
Per molecule: the share of its frames with graph_or_cn, its mean rmsd_heavy; the summary gives the mean over
molecules (each molecule once).  Standard library only.
"""
import argparse
import collections
import json
import os
import statistics
import sys

sys.path.insert(0, os.path.expanduser("~/agent_workspace/justus_batch/RUN_2026_10_xtb/tools"))
from choose_spin import lese_tsv  # noqa: E402

FLAGS = ("graph_changed", "cn_changed", "graph_or_cn", "isokey_graph_changed", "isomer_changed")


def relax_change_flags(r):
    g = int(r["n_bonds_broken"] or 0) + int(r["n_bonds_formed"] or 0) > 0
    cn = r["cn_changed"] in ("1", "True", "true")
    return {"graph_changed": g, "cn_changed": cn, "graph_or_cn": g or cn,
            "isokey_graph_changed": r.get("graph_changed_iso") == "1", "isomer_changed": r.get("iso_changed") == "1"}


def rmsd_of(r):
    v = r.get("rmsd_heavy")
    return None if v in ("", "None", None) else float(v)


def ebene_c_summary(rows):
    out = {"frames": len(rows)}
    if not rows:
        return out
    fl = [relax_change_flags(r) for r in rows]
    for f in FLAGS:
        out[f + "_pct"] = round(100.0 * sum(x[f] for x in fl) / len(rows), 2)
    rm = [x for x in map(rmsd_of, rows) if x is not None]
    out["rmsd_heavy_mean"] = round(statistics.fmean(rm), 4) if rm else None
    out["rmsd_heavy_median"] = round(statistics.median(rm), 4) if rm else None
    by = collections.defaultdict(list)
    for r in rows:
        by[r["id"]].append(r)
    share = [sum(relax_change_flags(r)["graph_or_cn"] for r in v) / len(v) for v in by.values()]
    mrm = [statistics.fmean([x for x in map(rmsd_of, v) if x is not None] or [0.0]) for v in by.values()]
    out["molecules"] = len(by)
    out["per_molecule_graph_or_cn_pct_mean"] = round(100.0 * statistics.fmean(share), 2)
    out["per_molecule_any_graph_or_cn_pct"] = round(100.0 * sum(s > 0 for s in share) / len(share), 2)
    out["per_molecule_rmsd_heavy_mean"] = round(statistics.fmean(mrm), 4)
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--post", required=True)
    ap.add_argument("--cframes", default="")
    ap.add_argument("--tool", required=True)
    ap.add_argument("--out-json", required=True)
    ap.add_argument("--out-tsv", required=True)
    a = ap.parse_args()
    for p in (a.out_json, a.out_tsv):
        if os.path.exists(p):
            sys.exit("%s exists" % p)
    post = [r for r in lese_tsv(a.post) if r.get("relaxed_read") == "1"]
    res = {"tool": a.tool, "all_units": ebene_c_summary(post)}
    ec = []
    if a.cframes:
        keep = {(r["id"], r["frame"], r["chosen_uhf"]) for r in lese_tsv(a.cframes) if r["written"] == "1"}
        ec = [r for r in post if (r["id"], r["frame"], r["uhf"]) in keep]
        res["ebene_c"] = ebene_c_summary(ec)
    with open(a.out_json, "w") as fh:
        json.dump(res, fh, indent=1)
    with open(a.out_tsv, "w") as fh:
        fh.write("scope\tid\tframe\tuhf\t" + "\t".join(FLAGS) + "\trmsd_heavy\n")
        for scope, rows in (("all_units", post), ("ebene_c", ec)):
            for r in rows:
                f = relax_change_flags(r)
                fh.write("%s\t%s\t%s\t%s\t%s\t%s\n" % (scope, r["id"], r["frame"], r["uhf"],
                                                       "\t".join(str(int(f[x])) for x in FLAGS), r["rmsd_heavy"]))
    print(json.dumps(res, indent=1))


if __name__ == "__main__":
    main()
