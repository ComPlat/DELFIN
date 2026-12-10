#!/usr/bin/env python3
"""sample_pool.py -- analysis 2 (referee C, 29.11.2026): a fixed smoke sample of the 6000-entry development pool to
measure the build cost of the pre-loop commit before the full build.  Order = md5('referee-c-2026-11-29|' + refcode),
first N lines, drawn before any build of the sample was seen.  Writes the sample pool (private) and prints the frozen
build's summed wall time on the same entries (buildtime_manta_frzdet_a_srv.json) as the reference for extrapolation.

usage: sample_pool.py POOL N OUT BUILDTIME_FROZEN
"""
import hashlib
import json
import sys


def main():
    pool, n, out, bt = sys.argv[1], int(sys.argv[2]), sys.argv[3], sys.argv[4]
    lines = [ln.rstrip("\n") for ln in open(pool) if ln.strip()]
    key = lambda s: hashlib.md5(("referee-c-2026-11-29|" + s.split("|", 1)[0].strip()).encode()).hexdigest()
    pick = sorted(lines, key=key)[:n]
    with open(out, "w") as fh:
        fh.write("\n".join(pick) + "\n")
    t = json.load(open(bt))
    ids = [s.split("|", 1)[0].strip() for s in pick]
    vals = [float(t[r]) for r in ids if r in t]
    allv = [float(v) for v in t.values()]
    print(json.dumps({"n_sample": len(pick), "frozen_sum_h_sample": round(sum(vals) / 3600, 2),
                      "frozen_sum_h_pool": round(sum(allv) / 3600, 1), "n_pool_times": len(allv)}))


if __name__ == "__main__":
    main()
