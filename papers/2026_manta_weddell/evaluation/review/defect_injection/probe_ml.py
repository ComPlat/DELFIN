#!/usr/bin/env python3
"""probe_ml.py DATA PHASE [WORKERS] -- the paper's M-L closeness probe (reichweite/rw_probe.py --crystal,
read-only import, unchanged) on the variants of DATA/pkg_PHASE whose class is c0_* or c8_ml.
rw_probe looks the crystal up by the system name; the variant names carry a suffix (<RC>__<class>_<mag>),
so its crystal lookup rw_crystal_path is redirected to the refcode part -- the only change, and it does
not touch the probe's logic.  Output: DATA/probe_PHASE.jsonl (per variant: frames[0].ml_dev, F_ml, map).
"""
import glob
import json
import os
import sys
from multiprocessing import Pool

RW = os.path.expanduser("~/agent_workspace/ANALYSE_2026_10_19_goodhart_sonde/reichweite")
sys.path.insert(0, RW)
import rw_probe as RP  # noqa: E402

_orig = RP.rw_crystal_path


def dj_crystal_by_refcode(rid):
    return _orig(rid.split("__", 1)[0])


RP.rw_crystal_path = dj_crystal_by_refcode


def dj_one(job):
    try:
        return RP.rw_system(job)
    except Exception as e:
        return {"rid": job[0], "err": f"{type(e).__name__}: {e}"[:200]}


def main():
    data, phase = sys.argv[1], sys.argv[2]
    w = min(24, int(sys.argv[3]) if len(sys.argv) > 3 else 24)
    smi = {}
    for ln in open(os.path.join(data, f"pool_{phase}.txt")):
        a, b = ln.rstrip("\n").split("|", 1)
        smi[a] = b
    jobs = []
    for p in sorted(glob.glob(os.path.join(data, f"pkg_{phase}", "chunk*", "*_ON.xyz"))):
        name = os.path.basename(p)[:-len("_ON.xyz")]
        cls = name.split("__", 1)[1]
        if cls.startswith("c0_") or cls.startswith("c8_ml"):
            jobs.append((name, p, smi.get(name), True))
    with Pool(w) as pl, open(os.path.join(data, f"probe_{phase}.jsonl"), "w") as fh:
        for r in pl.imap_unordered(dj_one, jobs, chunksize=2):
            fh.write(json.dumps(r) + "\n")
    print(f"{len(jobs)} variants probed -> probe_{phase}.jsonl")


if __name__ == "__main__":
    main()
