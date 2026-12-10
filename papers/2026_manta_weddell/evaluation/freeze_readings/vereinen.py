#!/usr/bin/env python3
"""vereinen.py -- union of the freeze-2 parts (server + cluster) into ONE arm, with hard checks (09.11.2026).

    vereinen.py --out-label canon_manta_freeze2_all
                --part LABEL,BUILD_JSON,ROWS_JSON,PROBE_JSONL,POOL [--part ...]
                --probe-out OUT_ccdc_.jsonl [--results DIR]

Per part: LABEL is the canonical archive label (results/archive_<LABEL>), BUILD_JSON the build record of the
UN-canonicalised archive ({rid: status}), ROWS_JSON the eye rows (list, key refcode), PROBE_JSONL the probe
(key rid), POOL the pool the part was built from (RID|SMILES).

Refuses (exit 2, writes nothing) when
  * two pools share a system, or a part's build record misses a system of its pool;
  * an ok system has no archive file, or an archive file has no ok status;
  * an eye row or a probe line names a system outside its pool, or a system appears twice.
Writes results/archive_<out-label>/ (symlinks to the part files), results/build_<out-label>.json,
results/rows_RVF_<out-label>.json, the probe union, and prints the status census: per part and in total,
how many systems are ok / empty / timeout / oom / fail, and how many ok systems have an eye row and a probe
line (a missing row is printed, never dropped silently).
"""
import argparse
import json
import os
import sys
from collections import Counter
from pathlib import Path


def ver_pool(path):
    ids = []
    for ln in open(path):
        if ln.strip():
            ids.append(ln.split("|", 1)[0].split(";", 1)[0].strip())
    return ids


def ver_fail(msg):
    print(f"FATAL: {msg}", file=sys.stderr)
    sys.exit(2)


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--out-label", required=True)
    ap.add_argument("--part", action="append", required=True)
    ap.add_argument("--probe-out", required=True)
    ap.add_argument("--results", default=os.path.expanduser("~/agent_workspace/MANTA2/results"))
    a = ap.parse_args(argv)
    R = Path(a.results)
    out_arc = R / f"archive_{a.out_label}"
    for p in (out_arc, R / f"build_{a.out_label}.json", R / f"rows_RVF_{a.out_label}.json", Path(a.probe_out)):
        if p.exists():
            ver_fail(f"{p} exists (never overwritten)")

    parts, seen = [], {}
    for spec in a.part:
        lab, bj, rj, pj, pool = spec.split(",")
        ids = ver_pool(pool)
        if len(set(ids)) != len(ids):
            ver_fail(f"{pool}: duplicate ids")
        for i in ids:
            if i in seen:
                ver_fail(f"{i} in two pools ({seen[i]}, {pool})")
            seen[i] = pool
        build = json.load(open(bj))
        miss = [i for i in ids if i not in build]
        if miss:
            ver_fail(f"{bj}: {len(miss)} systems of the pool without a build status, e.g. {miss[:5]}")
        arc = R / f"archive_{lab}"
        files = {f[:-4] for f in os.listdir(arc) if f.endswith(".xyz")}
        ok = {i for i in ids if build[i] == "ok"}
        if ok - files:
            ver_fail(f"{arc}: {len(ok - files)} ok systems without a file, e.g. {sorted(ok - files)[:5]}")
        if files - ok:
            ver_fail(f"{arc}: {len(files - ok)} files without an ok status, e.g. {sorted(files - ok)[:5]}")
        rows = json.load(open(rj))
        rids = [r["refcode"] for r in rows]
        if len(set(rids)) != len(rids):
            ver_fail(f"{rj}: duplicate rows")
        if set(rids) - set(ids):
            ver_fail(f"{rj}: rows outside the pool, e.g. {sorted(set(rids) - set(ids))[:5]}")
        probe = [ln for ln in open(pj) if ln.strip()]
        pids = [json.loads(ln)["rid"] for ln in probe]
        if len(set(pids)) != len(pids):
            ver_fail(f"{pj}: duplicate probe lines")
        if set(pids) - set(ids):
            ver_fail(f"{pj}: probe lines outside the pool, e.g. {sorted(set(pids) - set(ids))[:5]}")
        parts.append(dict(lab=lab, ids=ids, build=build, arc=arc, ok=ok, rows=rows, rids=set(rids),
                          probe=probe, pids=set(pids)))

    total = Counter()
    for p in parts:
        c = Counter(p["build"][i] for i in p["ids"])
        total.update(c)
        no_row = sorted(p["ok"] - p["rids"])
        no_probe = sorted(p["ok"] - p["pids"])
        print(f"{p['lab']}: {len(p['ids'])} systems, status {dict(sorted(c.items()))}; ok without eye row "
              f"{len(no_row)} {no_row[:10]}; ok without probe line {len(no_probe)} {no_probe[:10]}")
    print(f"TOTAL: {len(seen)} systems, status {dict(sorted(total.items()))}")

    out_arc.mkdir(parents=True)
    for p in parts:
        for i in sorted(p["ok"]):
            os.symlink(p["arc"] / f"{i}.xyz", out_arc / f"{i}.xyz")
    build = {i: p["build"][i] for p in parts for i in p["ids"]}
    with open(R / f"build_{a.out_label}.json", "w") as fh:
        json.dump(build, fh, sort_keys=True)
    with open(R / f"rows_RVF_{a.out_label}.json", "w") as fh:
        json.dump([r for p in parts for r in p["rows"]], fh)
    with open(a.probe_out, "w") as fh:
        for p in parts:
            fh.writelines(p["probe"])
    print(f"written: {out_arc} ({len(os.listdir(out_arc))} links), build/rows_RVF_{a.out_label}.json, {a.probe_out}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
