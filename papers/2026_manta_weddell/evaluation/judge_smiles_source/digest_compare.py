#!/usr/bin/env python3
"""digest_compare.py RUN_DIR TOOL [TOOL ...] -- paper digest vs re-read digests (batch / v2 SMILES) per system.

RUN_DIR/out/<cond>/<tool>/*.json are eye rows of the re-read (eye_job.sh).  They are merged per (cond, tool) and
turned into the paper's per-system digest with the paper's own code (draft data/fair_heldout.build_digest: same
probe, same frame-0 audit, same emit map, same distinkt.dk_flags), then compared with the paper digest
(paper_data_private/fair_cache/fair_digest_<label>.json, built from rows_RVF_<label>_nt6.json).
Also compares the raw rows of the batch re-read with the paper rows (paper_rows/<tool>.json) field by field.

Per-system endpoints (fair_heldout.system_values): clean = ncl > 0; clean_eye = fce not None; f0_clean = f0c;
f0_df = f0c and audit ok without severe unit; iso = ccdc_isomer_realized True; hard types ty; nh/ne.
Writes RUN_DIR/cmp/<tool>.tsv, RUN_DIR/cmp/summary.json.
"""

# Paths of the paper's working tree: PAPER_WORKSPACE (default ~/agent_workspace) and PAPER_HOME
# (default ~) replace the absolute locations of the original runs (see papers/2026_manta_weddell/README.md).
def _paper_path(rel, workspace=False):
    import os as _os
    if workspace:
        base = _os.environ.get('PAPER_WORKSPACE') or _os.path.expanduser('~/agent_workspace')
    else:
        base = _os.environ.get('PAPER_HOME') or _os.path.expanduser('~')
    return _os.path.join(base, rel)

import glob
import json
import os
import sys
from collections import Counter

sys.path.insert(0, _paper_path("draft_SMILES2xyz/data"))
import fair_heldout as FH  # noqa: E402

AW = _paper_path("", workspace=True)
RES = f"{AW}/MANTA2/results"
EXT = f"{AW}/FREEZE2_AUSWERTUNG/out"
SCRIPTS = f"{AW}/ANALYSE_2026_10_20_ml_targets/skripte"
CACHE = f"{RES}/paper_data_private/fair_cache"
HERE = os.path.dirname(os.path.abspath(__file__))
LABEL = {"manta": "canon_manta_freeze2_all", "rxembed": "canon_cmp_rxembed_s1_v3b",
         "molassembler": "canon_cmp_molassembler_s1_v3", "mecobi": "canon_cmp_mecobi_s1_merged_fix1c"}
VOLATILE = ("eye_seconds", "t_eye", "elapsed", "battery_failed_frames")


def endpoints(rec):
    if not rec or rec.get("row") != "read":
        return {"read": False, "clean": False, "clean_eye": False, "f0c": False, "f0_df": False, "iso": None,
                "ty": [], "nh": 0, "ne": 0}
    sev = rec.get("a_sev")
    f0df = bool(rec.get("f0c")) and rec.get("a_st") == "ok" and sev is not None and not set(sev)
    return {"read": True, "clean": (rec.get("ncl") or 0) > 0, "clean_eye": rec.get("fce") is not None,
            "f0c": bool(rec.get("f0c")), "f0_df": f0df, "iso": rec.get("iso"), "ty": sorted(rec.get("ty") or []),
            "nh": rec.get("nh") or 0, "ne": rec.get("ne") or 0}


def merge_rows(run, cond, tool):
    rows = []
    for p in sorted(glob.glob(os.path.join(run, "out", cond, tool, "*.json"))):
        try:
            R = json.load(open(p))
        except Exception:
            continue
        rows += [r for r in R if isinstance(r, dict)]
    mp = os.path.join(run, "merged", f"rows_{cond}_{tool}.json")
    os.makedirs(os.path.dirname(mp), exist_ok=True)
    json.dump(rows, open(mp, "w"))
    return mp, {r["refcode"]: r for r in rows if "refcode" in r}


def run_cmp():
    run, tools = sys.argv[1], sys.argv[2:]
    os.makedirs(os.path.join(run, "cmp"), exist_ok=True)
    summ = {}
    for t in tools:
        L = LABEL[t]
        paper = json.load(open(os.path.join(CACHE, f"fair_digest_{L}.json")))["sys"]
        prows = {r["refcode"]: r for r in json.load(open(os.path.join(HERE, "paper_rows", f"{t}.json")))}
        dig, raw = {}, {}
        for cond in ("batch", "v2"):
            mp, raw[cond] = merge_rows(run, cond, t)
            ids = set(raw[cond])
            cdir = os.path.join(run, "digest", cond)
            os.makedirs(cdir, exist_ok=True)
            dig[cond] = FH.build_digest(L, mp, os.path.join(EXT, f"probe_{L}_ccdc_.jsonl"),
                                        os.path.join(EXT, f"audit_f0emit_{L}_ccdc_.jsonl"), RES, ids, SCRIPTS, cdir,
                                        workers=4, emit_p=os.path.join(EXT, f"emit_map_{L}.json")) if ids else {}
        ids = sorted(set(raw["batch"]) & set(raw["v2"]))
        S = Counter()
        tyd = {"paper": Counter(), "batch": Counter(), "v2": Counter()}
        with open(os.path.join(run, "cmp", f"{t}.tsv"), "w") as fh:
            fh.write("refcode\trow_batch_eq_paper\tdiff_fields_batch\tdigest_batch_eq_paper\t"
                     "paper_clean\tv2_clean\tpaper_f0c\tv2_f0c\tpaper_f0df\tv2_f0df\tpaper_iso\tv2_iso\t"
                     "paper_nh\tv2_nh\tne\tpaper_ty\tv2_ty\n")
            for rc in ids:
                pr, br = prows.get(rc), raw["batch"].get(rc)
                dfl = sorted(k for k in set(pr or {}) | set(br or {})
                             if k not in VOLATILE and (pr or {}).get(k) != (br or {}).get(k)) if pr else ["no_paper_row"]
                ep, eb, ev = endpoints(paper.get(rc)), endpoints(dig["batch"].get(rc)), endpoints(dig["v2"].get(rc))
                S["n"] += 1
                S["row_batch_eq_paper"] += (not dfl)
                S["digest_batch_eq_paper"] += (eb == ep)
                for k in ("clean", "clean_eye", "f0c", "f0_df"):
                    S[f"paper_{k}"] += ep[k]
                    S[f"batch_{k}"] += eb[k]
                    S[f"v2_{k}"] += ev[k]
                    S[f"{k}_gained"] += (ev[k] and not ep[k])
                    S[f"{k}_lost"] += (ep[k] and not ev[k])
                S["paper_iso"] += ep["iso"] is True
                S["v2_iso"] += ev["iso"] is True
                S["iso_changed"] += (ep["iso"] != ev["iso"])
                S["paper_nh"] += ep["nh"]
                S["v2_nh"] += ev["nh"]
                S["ne"] += ep["ne"]
                S["paper_any_hard_frame_free"] += ep["read"] and ep["nh"] < ep["ne"]
                S["v2_any_hard_frame_free"] += ev["read"] and ev["nh"] < ev["ne"]
                for c, e in (("paper", ep), ("batch", eb), ("v2", ev)):
                    for ty in e["ty"]:
                        tyd[c][ty] += 1
                fh.write("\t".join(str(x) for x in (
                    rc, not dfl, ",".join(dfl[:12]), eb == ep, ep["clean"], ev["clean"], ep["f0c"], ev["f0c"],
                    ep["f0_df"], ev["f0_df"], ep["iso"], ev["iso"], ep["nh"], ev["nh"], ep["ne"],
                    ",".join(ep["ty"]), ",".join(ev["ty"]))) + "\n")
        alltypes = sorted(set(tyd["paper"]) | set(tyd["v2"]))
        summ[t] = {"counts": dict(S),
                   "hard_types_systems": {ty: [tyd["paper"][ty], tyd["batch"][ty], tyd["v2"][ty]] for ty in alltypes
                                          if tyd["paper"][ty] != tyd["v2"][ty] or tyd["paper"][ty] >= 3}}
    json.dump(summ, open(os.path.join(run, "cmp", "summary.json"), "w"), indent=1)
    print(json.dumps(summ, indent=1))


if __name__ == "__main__":
    run_cmp()
