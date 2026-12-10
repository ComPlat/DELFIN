#!/usr/bin/env python
"""Run a competitor over a benchmark pool, one subprocess per system, hard per-system timeout.

    bench_run.py {architector|molsimplify} [--pool bench_pool.txt] [--pilot 20]
                 [--workers 16] [--timeout 600] [--mode full|default] [--archive DIR]

Default archive dir: archive_bench_<tool>/ (architector --mode default -> archive_bench_architector_default/).
A timed-out system is killed with its whole process group (xtb children included) and recorded
in _meta/<REF>.json as status 'timeout'.  Summary: <archive>/_run_summary.jsonl.
--pilot N: N systems, one per stratum, strata taken largest-allocation first (bench_members.csv
order, i.e. sha1 order inside each stratum) -- deterministic.
Start with the bench_arch python.  Max 16 workers (shared machine).
"""
import argparse
import collections
import csv
import json
import os
import signal
import subprocess
import sys
import time
from concurrent.futures import ThreadPoolExecutor

HERE = os.path.dirname(os.path.abspath(__file__))


def bench_pilot_refs(n):
    rows = list(csv.DictReader(open(os.path.join(HERE, "bench_members.csv"))))
    by = collections.OrderedDict()
    for r in rows:
        by.setdefault(r["stratum"], []).append(r["refcode"])
    order = sorted(by, key=lambda s: (-len(by[s]), s))
    out, depth = [], 0
    while len(out) < n and any(len(by[s]) > depth for s in order):
        for s in order:
            if len(by[s]) > depth and len(out) < n:
                out.append(by[s][depth])
        depth += 1
    return out


def bench_one(tool, ref, specs, archive, workroot, timeout, mode):
    work = os.path.join(workroot, ref)
    os.makedirs(workroot, exist_ok=True)
    logp = os.path.join(workroot, ref + ".log")
    cmd = [sys.executable, os.path.join(HERE, "bench_worker.py"), tool, ref, specs, archive,
           work, "--mode", mode]
    t0 = time.time()
    with open(logp, "w") as log:
        env = dict(os.environ)
        env.pop("LD_LIBRARY_PATH", None)  # /opt/orca/lib libstdc++ would shadow the env's own
        p = subprocess.Popen(cmd, stdout=log, stderr=subprocess.STDOUT, start_new_session=True,
                             env=env)
        try:
            p.wait(timeout=timeout)
            st = None
        except subprocess.TimeoutExpired:
            os.killpg(p.pid, signal.SIGKILL)
            p.wait()
            st = "timeout"
    wall = round(time.time() - t0, 2)
    mp = os.path.join(archive, "_meta", ref + ".json")
    if st == "timeout" or not os.path.exists(mp):
        meta = {"refcode": ref, "tool": tool, "mode": mode,
                "status": st or "crash(rc=%s)" % p.returncode, "n_frames": 0}
        xyz = os.path.join(archive, ref + ".xyz")
        if os.path.exists(xyz):
            os.remove(xyz)
        os.makedirs(os.path.dirname(mp), exist_ok=True)
        json.dump(meta, open(mp, "w"), indent=1)
    else:
        meta = json.load(open(mp))
    meta["wall_total_s"] = wall
    meta["timeout_s"] = timeout
    return meta


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("tool", choices=["architector", "molsimplify"])
    ap.add_argument("--pool", default=os.path.join(HERE, "bench_pool.txt"))
    ap.add_argument("--specs", default=os.path.join(HERE, "decomp_pool6000.jsonl"))
    ap.add_argument("--pilot", type=int, default=0)
    ap.add_argument("--workers", type=int, default=16)
    ap.add_argument("--timeout", type=int, default=600)
    ap.add_argument("--timeout-high", type=int, default=0,
                    help="timeout for CN >= 7 systems (0 = same as --timeout)")
    ap.add_argument("--refs-file", default=None, help="one refcode per line (overrides --pool)")
    ap.add_argument("--mode", default="full", choices=["full", "default"])
    ap.add_argument("--archive", default=None)
    a = ap.parse_args()
    workers = min(16, a.workers)
    arch = a.archive or os.path.join(
        HERE, "archive_bench_%s%s" % (a.tool, "_default" if (a.tool == "architector"
                                                              and a.mode == "default") else ""))
    os.makedirs(os.path.join(arch, "_meta"), exist_ok=True)
    if a.refs_file:
        refs = [l.strip() for l in open(a.refs_file) if l.strip()]
    elif a.pilot:
        refs = bench_pilot_refs(a.pilot)
    else:
        refs = [l.split("|", 1)[0] for l in open(a.pool) if l.strip()]
    cn = {r["refcode"]: int(r["cn"]) for r in csv.DictReader(open(os.path.join(HERE, "bench_members.csv")))}
    tmo = {r: (a.timeout_high if (a.timeout_high and cn.get(r, 0) >= 7) else a.timeout) for r in refs}
    refs = sorted(refs, key=lambda r: -tmo[r])  # long-timeout systems first: shorter tail
    workroot = os.path.join(HERE, "work", os.path.basename(arch))
    t0 = time.time()
    summ = open(os.path.join(arch, "_run_summary.jsonl"), "a")
    with ThreadPoolExecutor(max_workers=workers) as ex:
        futs = [ex.submit(bench_one, a.tool, r, a.specs, arch, workroot, tmo[r], a.mode)
                for r in refs]
        for f in futs:
            m = f.result()
            summ.write(json.dumps(m) + "\n")
            summ.flush()
            print("%-8s %-40s frames=%-3d wall=%7.1fs" % (m["refcode"], m["status"][:40],
                                                         m["n_frames"], m["wall_total_s"]),
                  flush=True)
    print("TOTAL %d systems, %.1f s wall, %d workers" % (len(refs), time.time() - t0, workers))
