#!/usr/bin/env python3
"""fullset_check.py -- 24.11.2026: verification of the full-set reading before the full-set numbers (Fig. 7 / scale).

Usage: python fullset_check.py OUT.json

Reads rows_RVF_canon_manta_freeze2_all_nt6.json (main reading + second reading), the two part build records and
the union build record and reports, per part (server / cluster / second reading):
  rows, rows with a verdict (n_frames present), rows without a verdict and their status/reason fields,
  ok systems without any row, and the WEDDELL_ML_COLLAPSE fingerprint: the column ml_len_collapse_n is written
  only when WEDDELL_ML_COLLAPSE=1 (memory note 09.11.2026), so a read row with ml_len_collapse_n None means the
  reading ran without the complete freeze environment.
Aggregates only (no refcodes in the output except up to 20 examples per class, private folder).
"""
import json
import sys
from collections import Counter
from pathlib import Path

R = Path.home() / "agent_workspace/MANTA2/results"


def main():
    out = sys.argv[1]
    srv = set(json.loads((R / "build_manta_freeze2_srv.json").read_text()))
    cl = set(json.loads((R / "build_manta_freeze2.json").read_text()))
    allb = json.loads((R / "build_canon_manta_freeze2_all.json").read_text())
    nl6 = {r.get("refcode") for r in json.loads((R / "rows_RVF_canon_manta_freeze2_all_nl6.json").read_text())}
    rows = json.loads((R / "rows_RVF_canon_manta_freeze2_all_nt6.json").read_text())
    if isinstance(rows, dict):
        rows = list(rows.values())
    ok = {rc for rc, s in allb.items() if s == "ok"}
    have = set()
    rep = {}
    ex = {}
    for r in rows:
        rc = r.get("refcode")
        have.add(rc)
        part = "nl6" if rc in nl6 else ("srv" if rc in srv else ("cl" if rc in cl else "?"))
        d = rep.setdefault(part, Counter())
        d["rows"] += 1
        read = "n_frames" in r
        d["read"] += read
        if read:
            v = r.get("ml_len_collapse_n", "MISSING")
            d["ml_collapse_missing"] += v == "MISSING"
            d["ml_collapse_none"] += v is None
            d["ml_collapse_set"] += v not in ("MISSING", None)
        else:
            why = str(r.get("status") or r.get("reason") or r.get("error") or "?")[:60]
            d["unread:" + why] += 1
            ex.setdefault(why, [])
            if len(ex[why]) < 3:
                ex[why].append({k: (v if not isinstance(v, (list, dict)) else "...") for k, v in list(r.items())[:25]})
    rep = {k: dict(v) for k, v in rep.items()}
    J = {"n_rows": len(rows), "n_ok": len(ok), "ok_without_row": len(ok - have),
         "rows_not_ok": len(have - ok), "status_all": dict(Counter(allb.values())), "parts": rep,
         "unread_examples_fields": ex}
    Path(out).write_text(json.dumps(J, indent=1, default=str))
    print(json.dumps({k: J[k] for k in ("n_rows", "n_ok", "ok_without_row", "rows_not_ok", "status_all", "parts")},
                     indent=1))


if __name__ == "__main__":
    main()
