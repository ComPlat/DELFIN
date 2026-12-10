#!/usr/bin/env python3
"""make_pool.py -- analysis 1 (referee C, 29.11.2026): the build pool of MANTA-COD on the held-out common set.

Reads the paper's common set (fair_sets.json, written by the draft's data/fair_heldout.py, 12 609 refcodes), takes
for each refcode the EXACT Batch_v2 input line the frozen build used (pool_freeze2_server.txt + freeze2_cluster.txt,
first occurrence), writes the pool (ID|SMILES, private: refcodes) and estimates the build cost from the frozen
build's own per-entry wall times (buildtime_manta_freeze2_srv.json server part, buildtime_manta_freeze2.json cluster
part).  Prints aggregates only.

usage: make_pool.py FAIR_SETS POOL_SRV POOL_CL BT_SRV BT_CL OUT_POOL
"""
import json
import sys


def main():
    fs, p_srv, p_cl, bt_srv, bt_cl, out = sys.argv[1:7]
    common = json.load(open(fs))["common"]
    want = set(common)
    lines, src = {}, {}
    for tag, p in (("srv", p_srv), ("cl", p_cl)):
        for ln in open(p):
            s = ln.rstrip("\n")
            if not s:
                continue
            rid = s.split("|", 1)[0].strip()
            if rid in want and rid not in lines:
                lines[rid] = s
                src[rid] = tag
    miss = [r for r in common if r not in lines]
    if miss:
        sys.exit(f"FEHLER: {len(miss)} common refcodes not in the Batch_v2 pools")
    with open(out, "w") as fh:
        for r in sorted(common):
            fh.write(lines[r] + "\n")
    bts = json.load(open(bt_srv))
    btc = json.load(open(bt_cl))
    tot = {"srv": 0.0, "cl": 0.0}
    n = {"srv": 0, "cl": 0}
    nt = 0
    for r in common:
        t = (bts if src[r] == "srv" else btc).get(r)
        if t is None:
            continue
        tot[src[r]] += float(t)
        n[src[r]] += 1
        nt += float(t) >= 7199
    print(json.dumps({"n_common": len(common), "from_server_part": n["srv"], "from_cluster_part": n["cl"],
                      "build_h_server_part": round(tot["srv"] / 3600, 1),
                      "build_h_cluster_part": round(tot["cl"] / 3600, 1),
                      "n_at_timeout": nt}, indent=1))


if __name__ == "__main__":
    main()
