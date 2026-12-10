"""rx_calib_compare_v3.py -- calib before/after: rxembed_calib (covalent Batch_v2, default polyhedron),
rxembed_calib_jensen (Rasmussen dative, default polyhedron), rxembed_calib_v3 (v3 input rule, every polyhedron).
Per run: systems, status counts, frames, median/sum time; v3 frames per geometry and time share per geometry;
per system v3 vs covalent (built in both, frame ratio).  Reads only rxembed's own status files."""
import collections
import json
import os
import statistics

B = os.path.join(os.path.dirname(os.path.abspath(__file__)), "out")


def rcc_load(lab):
    d = {}
    for ln in open(os.path.join(B, lab, "status.jsonl")):
        try:
            r = json.loads(ln)
        except Exception:  # noqa: BLE001
            continue
        d[r["rid"]] = r
    return d


runs = {lab: rcc_load(lab) for lab in ("rxembed_calib", "rxembed_calib_jensen", "rxembed_calib_v3")}
for lab, d in runs.items():
    st = collections.Counter(r["status"] for r in d.values())
    ts = [r["time_s"] for r in d.values() if r.get("time_s") is not None]
    print("%-22s n %3d  %s  frames %6d  time median %.1f s  sum %.0f s  max %.0f s" % (
        lab, len(d), dict(sorted(st.items())), sum(r.get("n_frames") or 0 for r in d.values()),
        statistics.median(ts), sum(ts), max(ts)))
v3 = runs["rxembed_calib_v3"]
fg, tg, err = collections.Counter(), collections.Counter(), collections.Counter()
for r in v3.values():
    for g, n in (r.get("per_geom") or {}).items():
        fg[g] += n
    for g, t in (r.get("geom_time_s") or {}).items():
        tg[g] += t
    for g in (r.get("geom_errors") or {}):
        err[g] += 1
print("v3 frames per geometry:", dict(fg))
print("v3 time per geometry (s):", {g: round(t) for g, t in tg.items()})
print("v3 geometry errors (systems):", dict(err))
print("v3 sources:", dict(collections.Counter(r.get("source") for r in v3.values())))
a = runs["rxembed_calib"]
both = [rid for rid in v3 if v3[rid]["status"] == "ok" and a.get(rid, {}).get("status") == "ok"]
same_default = 0
for rid in both:
    r = v3[rid]
    g0 = r["geometry"].split(",")[0]
    if (r.get("per_geom") or {}).get(g0) == a[rid].get("n_frames"):
        same_default += 1
print("ok in v3 and covalent: %d; default-geometry frame count of v3 = covalent frame count: %d" % (len(both), same_default))
print("only v3 ok:", sorted(rid for rid in v3 if v3[rid]["status"] == "ok" and a.get(rid, {}).get("status") != "ok"))
print("only covalent ok:", sorted(rid for rid in a if a[rid]["status"] == "ok" and v3.get(rid, {}).get("status") != "ok"))
ratio = [v3[rid]["time_s"] / a[rid]["time_s"] for rid in both if a[rid].get("time_s")]
print("time ratio v3/covalent per system: median %.2f, p90 %.2f" % (
    statistics.median(ratio), sorted(ratio)[int(0.9 * len(ratio))]))
