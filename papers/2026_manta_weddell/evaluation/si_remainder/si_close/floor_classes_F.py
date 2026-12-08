#!/usr/bin/env python3
"""floor_classes_F.py -- 24.11.2026: per finding class, the share of the pool's own crystals that carry a hard
finding of that class when read by the FINAL WEDDELL version (paired floor with graph map, the reading of
PENDINGS_2026_11_23/crystal_floor_F.sh; registry entry curated.crystal_hard_pct holds the totals).

Usage: python floor_classes_F.py RESULTS_DIR OUT.json
Aggregates only (no refcodes in the output).  A crystal counts once per class (hard_types > 0).
"""
import json
import sys
from collections import Counter


def one(path):
    n, n_hard, cls, unmapped = 0, 0, Counter(), 0
    for line in open(path):
        r = json.loads(line)
        n += 1
        ht = {k: v for k, v in (r.get("hard_types") or {}).items() if v}
        if r.get("n_hard", 0) > 0:
            n_hard += 1
        for k in ht:
            cls[k] += 1
        if r.get("graph_map") not in ("isomorphism",):
            unmapped += 1
    return {"n_crystals": n, "n_hard": n_hard, "hard_pct": round(100.0 * n_hard / n, 3),
            "n_not_graph_mapped": unmapped,
            "classes": {k.replace("-", "_"): {"n": c, "pct": round(100.0 * c / n, 3)}
                        for k, c in sorted(cls.items(), key=lambda kv: (-kv[1], kv[0]))}}


def main():
    res, out = sys.argv[1], sys.argv[2]
    v = {s: one(f"{res}/paired_floor_{s}_gmap_F.jsonl") for s in ("metal", "org")}
    json.dump(v, open(out, "w"), indent=1)
    for s, d in v.items():
        print(s, d["n_crystals"], d["n_hard"], d["hard_pct"], "not graph-mapped", d["n_not_graph_mapped"])
        for k, c in list(d["classes"].items())[:14]:
            print("   ", k, c["n"], c["pct"])


if __name__ == "__main__":
    main()
