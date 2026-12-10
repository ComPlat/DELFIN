#!/usr/bin/env python3
"""distinct_one.py prep|splice LABEL RID -- the distinct-frame count for ONE re-read system, spliced into the
SMILES-corrected distinct file (smiles_v2/distinkt_fair_<L>_ccdc_.json) that already holds every other recount.

Used 27.11.2026 for molassembler TMC169185, whose re-read first timed out and finished later (eye_job.sh,
EYE_JOB_TIMEOUT=24h).  prep writes WORK/one_<RID>_rows.json and WORK/one_<RID>_probe.jsonl from the smv2 rows and
the paper probe; distinct.py is then run on them (distinct_one.sh); splice puts the result into the smv2 file
(backup <file>.before_<RID>.json kept by the caller) and records it under smiles_v2.late.
"""
import json
import os
import sys

AW = os.path.expanduser("~/agent_workspace")
SV2 = f"{AW}/MANTA2/results/smiles_v2"
EXT = f"{AW}/FREEZE2_AUSWERTUNG/out"
WORK = os.path.join(os.path.dirname(os.path.abspath(__file__)), "full_v2", "distinct")


def one_prep(L, rid):
    rows = [r for r in json.load(open(f"{SV2}/rows_RVF_{L}_smv2.json")) if r.get("refcode") == rid]
    if len(rows) != 1:
        sys.exit(f"{rid}: {len(rows)} rows in smv2")
    json.dump(rows, open(f"{WORK}/one_{rid}_rows.json", "w"))
    n = 0
    with open(f"{WORK}/one_{rid}_probe.jsonl", "w") as fh:
        for ln in open(f"{EXT}/probe_{L}_ccdc_.jsonl"):
            if json.loads(ln)["rid"] == rid:
                fh.write(ln)
                n += 1
    print(f"{rid}: 1 row, {n} probe line(s)")


def one_splice(L, rid):
    dst = f"{SV2}/distinkt_fair_{L}_ccdc_.json"
    d = json.load(open(dst))
    part = json.load(open(f"{WORK}/one_{rid}_part.json"))
    lab, labp = next(iter(d["res"])), next(iter(part["res"]))
    new = part["res"][labp].get(rid)
    if new is None:
        sys.exit(f"{rid} not in part file")
    old = d["res"][lab].get(rid)
    d["res"][lab][rid] = new
    d.setdefault("smiles_v2", {}).setdefault("late", []).append(
        {"rid": rid, "old_n_clean_distinct": (old or {}).get("n_clean_distinct"),
         "new_n_clean_distinct": new.get("n_clean_distinct")})
    json.dump(d, open(dst + ".tmp", "w"))
    os.replace(dst + ".tmp", dst)
    print(f"{rid}: n_clean_distinct {(old or {}).get('n_clean_distinct')} -> {new.get('n_clean_distinct')}")


if __name__ == "__main__":
    mode, L, rid = sys.argv[1:4]
    {"prep": one_prep, "splice": one_splice}[mode](L, rid)
