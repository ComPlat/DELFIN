"""Child of the codlik tests: one WEDDELL reading in a fresh process (the registry is read at import).

    python tests/_codlik_child.py XYZ [SMILES]

Prints one JSON line: the verdict of full_verdict.run_full (n_hard, every finding's type, hard
flag and atoms, the cod_coord_score field when present, the registry names), the gate score the
eye computes from it, and the compact judge record's cod_coord_score field.
"""
import json
import sys

import numpy as np

from delfin.common.weddell_judge import compact_record
from delfin.weddell.detectors import full_verdict as FV


def _codlik_child_main():
    path = sys.argv[1]
    smiles = sys.argv[2] if len(sys.argv) > 2 else None
    with open(path, encoding="utf-8") as fh:
        lines = fh.read().splitlines()
    n = int(lines[0].split()[0])
    syms, pts = [], []
    for ln in lines[2:2 + n]:
        t = ln.split()
        syms.append(t[0])
        pts.append([float(x) for x in t[1:4]])
    v = FV.run_full(syms, np.array(pts, float), smiles)
    extra = [f for f in v["findings"] if f.get("hard") and not str(f.get("type", "")).startswith("core")]
    gate = round(float(v.get("realism_score") or 0.0) + sum(float(f.get("severity", 0.0)) for f in extra), 3)
    rec = compact_record(v, "full", syms)
    print(json.dumps({
        "n_hard": v["n_hard"],
        "findings": sorted([f["type"], bool(f["hard"]), list(f["atoms"])] for f in v["findings"]),
        "has_score": "cod_coord_score" in v,
        "score": v.get("cod_coord_score"),
        "record_has_score": "cod_coord_score" in rec,
        "registry": [row[0] for row in FV._REGISTRY],
        "gate": gate,
        "realism": v.get("realism_score"),
        "sources": sorted([f["type"], sorted(f["sources"])] for f in v["findings"]),
        "notes_emitted": (v.get("per_detector") or {}).get("cod_coord_likelihood"),
    }, sort_keys=True))


if __name__ == "__main__":
    _codlik_child_main()
