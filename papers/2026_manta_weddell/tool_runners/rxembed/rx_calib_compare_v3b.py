"""rx_calib_compare_v3b.py -- calib v3 (one limit for all geometries) vs v3b (equal time share per geometry):
per run systems, status counts, frames, time; per geometry frames, statuses (v3b) / errors (v3), time; per system
differences (status, frame count, byte identity of the xyz).  Reads only rxembed's own run records."""
import collections
import filecmp
import json
import os
import statistics

B = os.path.join(os.path.dirname(os.path.abspath(__file__)), "out")


def rcb_load(lab):
    d = {}
    for ln in open(os.path.join(B, lab, "status.jsonl")):
        try:
            r = json.loads(ln)
        except Exception:  # noqa: BLE001
            continue
        d[r["rid"]] = r
    return d


v3, v3b = rcb_load("rxembed_calib_v3"), rcb_load("rxembed_calib_v3b")
for lab, d in (("v3", v3), ("v3b", v3b)):
    ts = [r["time_s"] for r in d.values() if r.get("time_s") is not None]
    fg, tg, stg = collections.Counter(), collections.Counter(), collections.Counter()
    for r in d.values():
        for g, n in (r.get("per_geom") or {}).items():
            fg[g] += n
        for g, t in (r.get("geom_time_s") or {}).items():
            tg[g] += t
        if "geom_status" in r:
            for g, s in r["geom_status"].items():
                stg[(g, s)] += 1
        else:
            for g in (r.get("per_geom") or {}):
                stg[(g, "fail" if g in (r.get("geom_errors") or {}) else ("ok" if r["per_geom"][g] else "empty"))] += 1
    print("%-4s n %3d %s frames %6d (ok-geometry frames %s) time median %.1f sum %.0f max %.0f" % (
        lab, len(d), dict(sorted(collections.Counter(r["status"] for r in d.values()).items())),
        sum(r.get("n_frames") or 0 for r in d.values()),
        sum(r.get("n_frames_ok_geoms", r.get("n_frames") or 0) or 0 for r in d.values()),
        statistics.median(ts), sum(ts), max(ts)))
    print("     frames/geometry", dict(fg))
    print("     time/geometry s", {g: round(t) for g, t in tg.items()})
    print("     status/geometry", {f"{g}:{s}": n for (g, s), n in sorted(stg.items())})
common = sorted(set(v3) & set(v3b))
same_bytes, diff = 0, []
for rid in common:
    a = os.path.join(B, "rxembed_calib_v3", "archive_rxembed_calib_v3", rid + ".xyz")
    b = os.path.join(B, "rxembed_calib_v3b", "archive_rxembed_calib_v3b", rid + ".xyz")
    if os.path.exists(a) and os.path.exists(b) and filecmp.cmp(a, b, shallow=False):
        same_bytes += 1
    else:
        diff.append((rid, v3[rid]["status"], v3[rid].get("n_frames"), v3b[rid]["status"], v3b[rid].get("n_frames"),
                     v3b[rid].get("geometry")))
print("both finished: %d, xyz byte-identical: %d" % (len(common), same_bytes))
for row in diff:
    print("  differs:", row)
