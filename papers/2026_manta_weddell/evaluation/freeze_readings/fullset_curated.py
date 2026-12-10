#!/usr/bin/env python3
"""fullset_curated.py -- 24.11.2026: the registry value of curated.freeze2_fullset from out/fullset_scale.json.

Usage: python fullset_curated.py out/fullset_scale.json   (prints one JSON line: the 'value' object)
Percentages rounded to 3 decimals; intervals as [lo, hi]; pool6000_* = the same code on the 6000-entry pool
(reproduces curated.fig3_permol and curated.isomers_frozen_final; denominators include the built molecules
without any verdict row, which fig3_frozen.py leaves out).
"""
import json
import sys


def fs_value(J):
    F, P = J["scopes"]["full"], J["scopes"]["pool6000"]
    c, h, x = F["counts"], F["headline"], F["isomers"]
    v = {"entries": J["entries"]["n"], "entries_built": J["entries"]["built"], "entries_read": J["entries"]["read"],
         "entries_unread_formula": J["entries"]["unread_formula_mismatch"],
         "entries_unread_no_verdict": J["entries"]["unread_no_verdict"],
         "entries_constructor": J["entries"]["constructor"],
         "entries_constructor_pct": round(J["entries"]["constructor_pct"], 3),
         "frames_distinct": J["entries"]["frames_distinct"],
         "frames_constructor_pct": round(J["entries"]["frames_constructor_pct"], 3),
         "molecules": c["molecules"], "built": c["built"], "read": c["read"], "unread": c["unread"],
         "unread_formula": c["unread_formula_mismatch"], "unread_no_verdict": c["unread_no_verdict"],
         "frames_read": c["frames_read"], "hard_frames_read": c["hard_frames_read"],
         "constructor_molecules": c["constructor_molecules"],
         "constructor_share_pct": round(c["constructor_share_pct_built"], 3)}
    for k in ("built_pct_all", "read_pct_all", "read_pct_built", "one_clean_pct_all", "one_clean_pct_built",
              "one_clean_pct_read", "all_clean_pct_all", "all_clean_pct_built", "all_clean_pct_read",
              "hard_pooled_pct", "hard_mean_pct"):
        v[k] = h["all"][k]["est"]
        v[k + "_ci95"] = [h["all"][k]["lo"], h["all"][k]["hi"]]
    for p in ("constructor", "legacy"):
        for k in ("one_clean_pct_built", "all_clean_pct_built", "hard_pooled_pct", "hard_mean_pct"):
            v[f"{p}_{k}"] = h[p][k]["est"]
            v[f"{p}_{k}_ci95"] = [h[p][k]["lo"], h[p][k]["hi"]]
    for k in ("hard_pooled_pct", "hard_mean_pct"):
        v["own_" + k] = h["constructor_own_frames"][k]["est"]
        v["own_" + k + "_ci95"] = [h["constructor_own_frames"][k]["lo"], h["constructor_own_frames"][k]["hi"]]
    v["crystal_isomer_pct"] = x["crystal_isomer_pct"]["est"]
    v["crystal_isomer_pct_ci95"] = [x["crystal_isomer_pct"]["lo"], x["crystal_isomer_pct"]["hi"]]
    v["crystal_determinable"] = x["n_crystal_determinable"]
    v["pooled_coverage_pct"] = x["pooled_coverage_pct"]["est"]
    v["pooled_coverage_pct_ci95"] = [x["pooled_coverage_pct"]["lo"], x["pooled_coverage_pct"]["hi"]]
    v["metal_cn_cells"] = F["metal_cn_cells_per_molecule"]
    R = J["runtime"]
    v.update(time_median_s=R["median_s"], time_p90_s=R["p90_s"], time_p95_s=R["p95_s"], timeout_pct=R["timeout_pct"],
             time_median_server_s=R["machines"]["srv"]["median_s"], time_median_cluster_s=R["machines"]["cl"]["median_s"],
             time_median_constructor_s=R["paths"]["constructor"]["median_s"],
             time_median_legacy_s=R["paths"]["legacy"]["median_s"],
             time_n_constructor=R["paths"]["constructor"]["n"], time_n_legacy=R["paths"]["legacy"]["n"])
    pc, ph, px = P["counts"], P["headline"], P["isomers"]
    v.update(pool6000_molecules=pc["molecules"], pool6000_built=pc["built"], pool6000_read=pc["read"],
             pool6000_one_clean_pct_all=ph["all"]["one_clean_pct_all"]["est"],
             pool6000_one_clean_pct_built=ph["all"]["one_clean_pct_built"]["est"],
             pool6000_one_clean_pct_read=ph["all"]["one_clean_pct_read"]["est"],
             pool6000_all_clean_pct_built=ph["all"]["all_clean_pct_built"]["est"],
             pool6000_hard_pooled_pct=ph["all"]["hard_pooled_pct"]["est"],
             pool6000_hard_mean_pct=ph["all"]["hard_mean_pct"]["est"],
             pool6000_read_pct_built=ph["all"]["read_pct_built"]["est"],
             pool6000_constructor_share_pct=round(pc["constructor_share_pct_built"], 3),
             pool6000_crystal_isomer_pct=px["crystal_isomer_pct"]["est"])
    return v


if __name__ == "__main__":
    print(json.dumps(fs_value(json.load(open(sys.argv[1])))))
