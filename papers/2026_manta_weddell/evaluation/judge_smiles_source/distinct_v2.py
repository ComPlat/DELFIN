#!/usr/bin/env python3
"""distinct_v2.py prep|splice LABEL TOOL -- distinct clean frames (addendum 7) on the SMILES-corrected rows.

The distinct count of a system depends only on that system (its rows flags, probe and archive frames), so only
the re-read systems are counted again (distinct.py, same parameters as FREEZE2_AUSWERTUNG/fair_extern.sh) and
spliced into a copy of the paper's distinct file; nothing else changes.

  prep    writes WORK/keep_<L>.ids (the re-read systems), WORK/rows_<L>.json and WORK/probe_<L>.jsonl (those
          systems only) and, for MANTA, the stage-1 restriction of its smv2 rows under the name fair_extern.sh uses
          (smiles_v2/sub_fair_manta/rows_rows_RVF_<L>_smv2.json, the name load_distinct checks)
  splice  WORK/part_<L>.json (distinct.py on the prep files) + paper file -> smiles_v2/distinkt_fair_<L>_ccdc_.json,
          whose arms field names the smv2 rows file (fair_heldout.load_distinct accepts it for those rows only)
"""
import json
import os
import sys

AW = os.path.expanduser("~/agent_workspace")
RES = f"{AW}/MANTA2/results"
SV2 = f"{RES}/smiles_v2"
EXT = f"{AW}/FREEZE2_AUSWERTUNG/out"
HERE = os.path.dirname(os.path.abspath(__file__))
WORK = os.path.join(HERE, "full_v2", "distinct")
MANTA = "canon_manta_freeze2_all"


def rows_full(L):
    return os.path.join(SV2, f"rows_RVF_{L}_smv2.json")


def rows_for_spec(L):
    if L == MANTA:
        return os.path.join(SV2, "sub_fair_manta", f"rows_rows_RVF_{L}_smv2.json")
    return rows_full(L)


def probe_for(L):
    return os.path.join(EXT, f"probe_{L}_ccdc_.jsonl")


def run_prep(L, tool):
    os.makedirs(WORK, exist_ok=True)
    keep = sorted(f[:-5] for f in os.listdir(os.path.join(HERE, "full_v2", "out", tool)) if f.endswith(".json"))
    R = json.load(open(rows_full(L)))
    ks = set(keep)
    if L == MANTA:
        ids = {ln.split("|")[0].split(";")[0].strip() for ln in open(os.path.join(EXT, "stage1_ids_ccdc_.txt"))}
        sub = [r for r in R if r.get("refcode") in ids]
        os.makedirs(os.path.dirname(rows_for_spec(L)), exist_ok=True)
        json.dump(sub, open(rows_for_spec(L), "w"))
        print(f"{L}: stage-1 restriction {len(sub)} rows -> {rows_for_spec(L)}")
    part = [r for r in R if r.get("refcode") in ks]
    json.dump(part, open(os.path.join(WORK, f"rows_{L}.json"), "w"))
    n = 0
    with open(os.path.join(WORK, f"probe_{L}.jsonl"), "w") as fh:
        for ln in open(probe_for(L)):
            if json.loads(ln)["rid"] in ks:
                fh.write(ln)
                n += 1
    open(os.path.join(WORK, f"keep_{L}.ids"), "w").write("\n".join(keep) + "\n")
    print(f"{L}: {len(keep)} re-read, {len(part)} rows, {n} probe lines")


def run_splice(L, tool):
    old = json.load(open(os.path.join(EXT, f"distinkt_fair_{L}_ccdc_.json")))
    part = json.load(open(os.path.join(WORK, f"part_{L}.json")))
    lab_o, lab_p = next(iter(old["res"])), next(iter(part["res"]))
    po = old["res"][lab_o]
    pn = part["res"][lab_p]
    changed = sum(1 for r, v in pn.items() if (po.get(r) or {}).get("n_clean_distinct") != v.get("n_clean_distinct"))
    new_ids = sorted(set(pn) - set(po))
    po.update(pn)
    old["arms"] = {lab_o: f"{L},{rows_for_spec(L)},{probe_for(L)}"}
    old["smiles_v2"] = {"recounted": len(pn), "n_clean_distinct_changed": changed, "not_in_paper_file": new_ids[:50],
                        "paper_file": os.path.join(EXT, f"distinkt_fair_{L}_ccdc_.json"),
                        "part": os.path.join(WORK, f"part_{L}.json")}
    dst = os.path.join(SV2, f"distinkt_fair_{L}_ccdc_.json")
    json.dump(old, open(dst + ".tmp", "w"))
    os.replace(dst + ".tmp", dst)
    print(f"{L}: recounted {len(pn)}, n_clean_distinct changed {changed}, new {len(new_ids)} -> {dst}")


if __name__ == "__main__":
    mode, L, tool = sys.argv[1:4]
    {"prep": run_prep, "splice": run_splice}[mode](L, tool)
