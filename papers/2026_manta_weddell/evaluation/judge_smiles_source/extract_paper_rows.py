#!/usr/bin/env python3
"""extract_paper_rows.py ROWS_JSON IDS_FILE OUT_JSON -- keep the paper reading's rows for the given refcodes.

ROWS_JSON is a final paper reading (rows_RVF_<label>_nt6.json, a list of per-system rows).  IDS_FILE: one
refcode per line (first tab-separated column; a header line 'refcode'/'stratum' is skipped).
"""
import json
import sys


def run_extract():
    rows_p, ids_p, out_p = sys.argv[1:4]
    ids = set()
    for ln in open(ids_p):
        p = ln.rstrip("\n").split("\t")
        rc = p[-1] if len(p) > 1 else p[0]
        if rc and rc not in ("refcode",):
            ids.add(rc)
    R = json.load(open(rows_p))
    R = list(R.values()) if isinstance(R, dict) else R
    keep = [r for r in R if isinstance(r, dict) and r.get("refcode") in ids]
    json.dump(keep, open(out_p, "w"))
    print(f"{rows_p}: {len(keep)} rows for {len(ids)} ids")


if __name__ == "__main__":
    run_extract()
