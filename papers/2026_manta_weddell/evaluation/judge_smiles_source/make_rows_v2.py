#!/usr/bin/env python3
"""make_rows_v2.py [OUT_DIR] -- paper readings with the SMILES source corrected (27.11.2026).

The paper's judge readings took the SMILES of each system from MANTA2/Batch.txt (eye.py without
EYE_SMILES_POOL), the old input file in which 11 164 entries lost their hapto hydrogens; the tools were built
from Batch_v2.  run_full_v2.sh re-read every affected stage-1 system (affected_stage1.txt) of every paper
reading with the Batch_v2 SMILES (eye_job.sh v2, same judge environment otherwise).

Per tool: the final paper rows (rows_RVF_<label>_nt6.json) with the row of every re-read system replaced by its
re-read row; all other rows unchanged and in the same order.  A re-read system without a paper row is NOT added
(listed as v2_only, not added; the paper reading stopped there).  Writes OUT_DIR/rows_RVF_<label>_smv2.json and OUT_DIR/make_rows_v2_summary.json.
The paper rows themselves are never touched.
"""
import glob
import json
import os
import sys

AW = os.path.expanduser("~/agent_workspace")
RES = f"{AW}/MANTA2/results"
HERE = os.path.dirname(os.path.abspath(__file__))
V2 = os.path.join(HERE, "full_v2", "out")
LABEL = {"manta": "canon_manta_freeze2_all", "rxembed": "canon_cmp_rxembed_s1_v3b",
         "molassembler": "canon_cmp_molassembler_s1_v3", "mecobi": "canon_cmp_mecobi_s1_merged_fix1c",
         "mecobi_norelax": "canon_cmp_mecobi_norelax_s1_merged_fix1b", "architector": "canon_cmp_architector_s1",
         "architector_norelax": "canon_cmp_architector_norelax_s1", "molsimplify": "canon_cmp_molsimplify_s1",
         "mace": "canon_cmp_mace_s1", "mace_ext": "canon_cmp_mace_ext_s1"}


def v2_rows(tool):
    out, bad = {}, []
    for p in sorted(glob.glob(os.path.join(V2, tool, "*.json"))):
        try:
            R = json.load(open(p))
        except Exception:
            bad.append(os.path.basename(p))
            continue
        for r in R if isinstance(R, list) else []:
            if isinstance(r, dict) and r.get("refcode"):
                out[r["refcode"]] = r
    return out, bad


def run_make():
    od = sys.argv[1] if len(sys.argv) > 1 else os.path.join(RES, "smiles_v2")
    os.makedirs(od, exist_ok=True)
    # further readings as TOOL=LABEL arguments (reread_label.sh): only those are made, the summary is per call
    extra = dict(a.split("=", 1) for a in sys.argv[2:])
    labels = extra or LABEL
    summ = {}
    for t, L in labels.items():
        src = os.path.join(RES, f"rows_RVF_{L}_nt6.json")
        if not os.path.exists(src):
            src = os.path.join(RES, f"rows_RVF_{L}.json")
        P = json.load(open(src))
        P = list(P.values()) if isinstance(P, dict) else P
        new, bad = v2_rows(t)
        seen, rows, rep, same = set(), [], 0, 0
        for r in P:
            rc = r.get("refcode") if isinstance(r, dict) else None
            if rc in new:
                rep += 1
                same += (r == new[rc])
                rows.append(new[rc])
                seen.add(rc)
            else:
                rows.append(r)
        added = sorted(set(new) - seen)
        # not added: the correction changes the SMILES source only, not which systems the paper reading covers
        dst = os.path.join(od, f"rows_RVF_{L}_smv2.json")
        json.dump(rows, open(dst + ".tmp", "w"))
        os.replace(dst + ".tmp", dst)
        summ[t] = {"label": L, "paper_rows": os.path.basename(src), "n_paper": len(P), "n_v2": len(new),
                   "replaced": rep, "replaced_identical": same, "v2_only_not_added": len(added), "v2_only_ids": added[:50],
                   "unreadable_v2_files": bad, "out": os.path.basename(dst), "n_out": len(rows)}
        print(f"{t:20s} paper {len(P):6d}  v2 {len(new):5d}  replaced {rep:5d} (identical {same:4d})  "
              f"v2-only (not added) {len(added):3d}  bad {len(bad)}", flush=True)
    sname = "make_rows_v2_summary.json" if not extra else "make_rows_v2_summary_" + "_".join(sorted(extra)) + ".json"
    json.dump(summ, open(os.path.join(od, sname), "w"), indent=1)


if __name__ == "__main__":
    run_make()
