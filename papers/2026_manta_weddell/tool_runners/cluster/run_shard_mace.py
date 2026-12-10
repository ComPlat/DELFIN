#!/usr/bin/env python
"""Run epic-MACE over ONE shard: one mace_worker.py subprocess per system, hard timeout.

    run_shard_mace.py mace SHARD.txt SPECS.jsonl CHUNK_DIR
                 [--workers 48] [--timeout 21600] [--timeout-high 0 (= --timeout)]
                 [--mode paper|extended  (MACE geometries, mace_convert.GEOMS)] [--python PY]

run_shard.py (Architector/molSimplify) with exactly two changes: the child is mace_worker.py
(run in the bench_mace env) and --mode selects MACE's geometry set.  Scheduling, timeout,
kill of the process group, resume and _meta finalisation are identical.
As run_shard.py, relative to bench_run.py (none of it touches what a system produces):
  * the list is a shard file (REFCODE;SMILES); the CN comes from the spec.  Start order: longer
    timeout first, then higher CN (the slow systems) -- order only, no effect on any output;
  * no 16-worker cap (cluster node);
  * resumable: a refcode whose _meta/<REF>.json is already final is skipped, so a resubmitted
    array index continues where the killed task stopped;
  * the child is reaped with os.wait4, so its peak RSS (ru_maxrss) is recorded (rss_gb);
  * everything goes under CHUNK_DIR: archive/ (<REF>.xyz, _meta/<REF>.json),
    archive/_run_summary.jsonl, work/ (per-system work dirs, deleted on success), logs/.
Environment of the child: LD_LIBRARY_PATH dropped (as bench_run.py), OMP/MKL/OPENBLAS/NUMEXPR=1
(bench_worker.py sets them itself), PYTHONHASHSEED=0.
"""
import argparse
import json
import os
import signal
import subprocess
import sys
import threading
import time
from concurrent.futures import ThreadPoolExecutor

HERE = os.path.dirname(os.path.abspath(__file__))

def shard_load_cn(specs, refs):
    want, cn = set(refs), {}
    for l in open(specs):
        r = json.loads(l)
        if r["refcode"] in want:
            cn[r["refcode"]] = int(r.get("cn") or 0)
    return cn

def shard_one(py, tool, ref, specs, archive, workroot, logroot, timeout, mode):
    work = os.path.join(workroot, ref)
    logp = os.path.join(logroot, ref + ".log")
    cmd = [py, os.path.join(HERE, "mace_worker.py"), ref, specs, archive, work,
           "--geoms", mode]
    env = dict(os.environ)
    env.pop("LD_LIBRARY_PATH", None)
    env["PYTHONHASHSEED"] = "0"
    for v in ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
        env[v] = "1"
    t0 = time.time()
    killed = {"v": False}
    with open(logp, "w") as log:
        p = subprocess.Popen(cmd, stdout=log, stderr=subprocess.STDOUT, start_new_session=True,
                             env=env)

        def _kill():
            killed["v"] = True
            try:
                os.killpg(p.pid, signal.SIGKILL)
            except ProcessLookupError:
                pass
        tm = threading.Timer(timeout, _kill)
        tm.start()
        _, status, ru = os.wait4(p.pid, 0)
        tm.cancel()
        # os.waitstatus_to_exitcode is python >= 3.9; the MACE env is python 3.7
        p.returncode = (os.WEXITSTATUS(status) if os.WIFEXITED(status)
                        else -os.WTERMSIG(status))
        if killed["v"]:   # also reap stragglers of the group
            try:
                os.killpg(p.pid, signal.SIGKILL)
            except ProcessLookupError:
                pass
    wall = round(time.time() - t0, 2)
    st = "timeout" if killed["v"] else None
    mp = os.path.join(archive, "_meta", ref + ".json")
    if st == "timeout" or not os.path.exists(mp):
        meta = {"refcode": ref, "tool": tool, "mode": mode,
                "status": st or "crash(rc=%s)" % p.returncode, "n_frames": 0}
        xyz = os.path.join(archive, ref + ".xyz")
        if os.path.exists(xyz):   # censored (limit/crash): kept aside, never deleted (06.10.2026)
            os.makedirs(os.path.join(archive, "_censored"), exist_ok=True)
            os.replace(xyz, os.path.join(archive, "_censored", ref + ".xyz"))
    else:
        meta = json.load(open(mp))
    meta["wall_total_s"] = wall
    meta["timeout_s"] = timeout
    meta["rss_gb"] = round(ru.ru_maxrss / 1048576.0, 3)
    meta["final"] = True
    json.dump(meta, open(mp, "w"), indent=1)
    return meta

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("tool", choices=["mace"])
    ap.add_argument("shard")
    ap.add_argument("specs")
    ap.add_argument("chunk")
    ap.add_argument("--workers", type=int, default=48)
    ap.add_argument("--timeout", type=int, default=21600)
    ap.add_argument("--timeout-high", type=int, default=0, help="CN >= 7 (0 = same as --timeout)")
    ap.add_argument("--mode", default="paper", choices=["paper", "extended"],
                    help="MACE geometries (mace_convert.GEOMS)")
    ap.add_argument("--python", default=sys.executable)
    a = ap.parse_args()
    refs = [l.split(";", 1)[0].strip() for l in open(a.shard) if l.strip()]
    archive = os.path.join(a.chunk, "archive")
    workroot = os.path.join(a.chunk, "work")
    logroot = os.path.join(a.chunk, "logs")
    for d in (os.path.join(archive, "_meta"), workroot, logroot):
        os.makedirs(d, exist_ok=True)
    cn = shard_load_cn(a.specs, refs)
    todo = []
    for r in refs:
        mp = os.path.join(archive, "_meta", r + ".json")
        if os.path.exists(mp):
            try:
                if json.load(open(mp)).get("final"):
                    continue
            except ValueError:
                pass
        todo.append(r)
    tmo = {r: (a.timeout_high if (a.timeout_high and cn.get(r, 0) >= 7) else a.timeout) for r in todo}
    todo.sort(key=lambda r: (-tmo[r], -cn.get(r, 0)))  # long timeout, then high CN first: shorter tail
    json.dump({"tool": a.tool, "mode": a.mode, "workers": a.workers, "timeout": a.timeout,
               "timeout_high": a.timeout_high, "python": a.python, "host": os.uname().nodename,
               "n_shard": len(refs), "n_todo": len(todo), "start": time.time()},
              open(os.path.join(a.chunk, "run_meta_%d.json" % int(time.time())), "w"), indent=1)
    t0 = time.time()
    summ = open(os.path.join(archive, "_run_summary.jsonl"), "a")
    with ThreadPoolExecutor(max_workers=a.workers) as ex:
        futs = [ex.submit(shard_one, a.python, a.tool, r, a.specs, archive, workroot, logroot,
                          tmo[r], a.mode) for r in todo]
        for f in futs:
            m = f.result()
            summ.write(json.dumps(m) + "\n")
            summ.flush()
            print("%-8s %-40s frames=%-3d wall=%7.1fs rss=%.2fG" % (
                m["refcode"], m["status"][:40], m["n_frames"], m["wall_total_s"], m["rss_gb"]),
                flush=True)
    print("TOTAL %d/%d systems run, %.1f s wall, %d workers" % (len(todo), len(refs),
                                                               time.time() - t0, a.workers))

if __name__ == "__main__":
    main()
