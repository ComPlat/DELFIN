#!/usr/bin/env python3
"""compare_units.py -- two xTB runs of the same units, tolerance ZERO (determinism / re-use check).

    compare_units.py --a RD_A --b RD_B [--out REPORT.json]

Units = RD/res/shard_*/units/<id>/f<k>_u<u>.json.  Compared on the common keys (id, frame, uhf):
  result   every field of the unit JSON EXCEPT the volatile ones (wall_s cpu_s started finished host slurm_job
           slurm_array_task xtb [binary path] cmd [carries the binary path] log), serialised with sorted keys:
           geometry, energy, status, convergence, RMSD, bond and CN changes, every M-L distance -> byte-equal or not
  log      the gzip'd xtb output, decompressed, without the lines that carry time, date, host, directory or PID
           (xtb prints them in the header and the timing block) -> byte-equal or not
Also max |dE| (Eh) and max |dx| (A) over the units whose result differs, and units only in A / only in B.
Standard library only.
"""
import argparse
import glob
import gzip
import json
import os
import re

VOLATILE = {"wall_s", "cpu_s", "started", "finished", "host", "slurm_job", "slurm_array_task", "xtb", "cmd", "log"}
LOG_DROP = re.compile(r"(\bsec\b|\(real\)|ratio c/w|wall-time|cpu-time|time|date|hostname|directory|program call|PID|started run|finished run|"
                      r"\* *started|\* *finished|speedup|calculation directory|omp threads|OMP)", re.I)


def units(rd):
    out = {}
    for p in glob.glob(os.path.join(rd, "res", "shard_*", "units", "*", "f*_u*.json")):
        rid = os.path.basename(os.path.dirname(p))
        k, u = os.path.basename(p)[1:-5].split("_u")
        out[(rid, int(k), int(u))] = p
    return out


def result_bytes(p):
    j = json.load(open(p))
    return j, json.dumps({k: v for k, v in j.items() if k not in VOLATILE}, sort_keys=True).encode()


def log_bytes(p):
    q = p[:-5] + ".out.gz"
    if not os.path.exists(q):
        return None
    with gzip.open(q, "rt", errors="replace") as fh:
        return "".join(ln for ln in fh if not LOG_DROP.search(ln)).encode()


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--a", required=True)
    ap.add_argument("--b", required=True)
    ap.add_argument("--out", default="")
    a = ap.parse_args()
    ua, ub = units(a.a), units(a.b)
    common = sorted(set(ua) & set(ub))
    n_res_eq = n_log_eq = n_log_cmp = 0
    max_de = max_dx = 0.0
    diffs = []
    for key in common:
        ja, ba = result_bytes(ua[key])
        jb, bb = result_bytes(ub[key])
        if ba == bb:
            n_res_eq += 1
        else:
            de = abs((ja.get("energy") or 0) - (jb.get("energy") or 0))
            dx = 0.0
            if ja.get("geo") and jb.get("geo") and len(ja["geo"]) == len(jb["geo"]):
                dx = max(abs(x - y) for p, q in zip(ja["geo"], jb["geo"]) for x, y in zip(p[1:], q[1:]))
            max_de, max_dx = max(max_de, de), max(max_dx, dx)
            diffs.append({"unit": "%s f%d u%d" % key, "status": [ja.get("status"), jb.get("status")],
                          "dE": de, "dx": dx})
        la, lb = log_bytes(ua[key]), log_bytes(ub[key])
        if la is not None and lb is not None:
            n_log_cmp += 1
            n_log_eq += int(la == lb)
    rep = {"a": os.path.abspath(a.a), "b": os.path.abspath(a.b), "units_a": len(ua), "units_b": len(ub),
           "common": len(common), "only_a": len(set(ua) - set(ub)), "only_b": len(set(ub) - set(ua)),
           "result_byte_equal": n_res_eq, "result_differs": len(common) - n_res_eq,
           "log_compared": n_log_cmp, "log_byte_equal_without_time_lines": n_log_eq,
           "max_abs_dE_Eh": max_de, "max_abs_dx_A": max_dx, "differing_units": diffs[:50],
           "verdict": "GLEICH" if (n_res_eq == len(common) and n_log_eq == n_log_cmp and common) else "VERSCHIEDEN"}
    if a.out:
        if os.path.exists(a.out):
            raise SystemExit("%s exists" % a.out)
        with open(a.out, "w") as fh:
            json.dump(rep, fh, indent=1)
    print(json.dumps({k: rep[k] for k in rep if k != "differing_units"}))


if __name__ == "__main__":
    main()
