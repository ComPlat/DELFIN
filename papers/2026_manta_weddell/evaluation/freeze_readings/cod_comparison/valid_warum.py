#!/usr/bin/env python3
"""valid_warum.py -- 14.11.2026: why do fewer systems carry a valid (crystal-topology, realistic) frame with the
shipped COD tables than with the frozen CSD tables?  Aggregates only (no refcode, no crystal value per system).

For the systems valid in one arm only, sums per arm: hard-finding types (fv_types), M-L length fields of the row
(ml_len_uncoord_n, ml_len_collapse_n, ml_len_worst_sev), frames, and whether the arm has a frame at all.

    python valid_warum.py CSD_ROWS COD_ROWS
"""
import json
import sys
from collections import Counter


def vw_load(p):
    return {r["refcode"]: r for r in json.load(open(p)) if isinstance(r, dict) and r.get("n_frames") is not None}


def vw_summary(rs, ids):
    fv, ml = Counter(), Counter()
    for e in ids:
        r = rs[e]
        for k, v in (r.get("fv_types") or {}).items():
            fv[k] += int(v) if isinstance(v, (int, float)) else 1
        for k in ("ml_len_uncoord_n", "ml_len_collapse_n"):
            ml[k] += int(r.get(k) or 0)
        ml["ml_len_worst_sev>=2"] += int((r.get("ml_len_worst_sev") or 0) >= 2)
        ml["frames"] += int(r.get("n_frames") or 0)
        ml["hard_frames"] += int(r.get("n_hard_frames") or 0)
        ml["best_valid_rmsd_set"] += int(r.get("best_valid_rmsd") is not None)
    return fv, ml


def main():
    a, b = vw_load(sys.argv[1]), vw_load(sys.argv[2])
    both = sorted(set(a) & set(b))
    lost = [e for e in both if a[e].get("topo_correct_frame") and not b[e].get("topo_correct_frame")]
    gain = [e for e in both if b[e].get("topo_correct_frame") and not a[e].get("topo_correct_frame")]
    print(f"both read {len(both)}; valid csd only {len(lost)}, cod only {len(gain)}")
    for nm, ids in (("valid in csd only", lost), ("valid in cod only", gain)):
        fa, ma = vw_summary(a, ids)
        fb, mb = vw_summary(b, ids)
        print(f"\n== {nm} ({len(ids)} systems)")
        print("   row fields  csd / cod:", {k: (ma[k], mb[k]) for k in sorted(set(ma) | set(mb))})
        keys = sorted(set(fa) | set(fb), key=lambda k: -(abs(fb[k] - fa[k])))
        print("   hard types with largest change (csd -> cod):",
              ", ".join(f"{k} {fa[k]}->{fb[k]}" for k in keys[:12]))


if __name__ == "__main__":
    main()
