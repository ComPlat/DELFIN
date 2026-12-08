#!/usr/bin/env python3
"""Overlap of two build pools for a cross-run determinism pair (read-only).

    cross_overlap.py POOL_A POOL_B OUT_IDS.txt [--json OUT.json]

Pools are 'ID|SMILES' lines.  Writes the ids present in both pools whose input SMILES are
byte-identical (one id per line, sorted) and prints / writes the counts:
  n_a, n_b, n_id_overlap, n_same_input, n_diff_input.
Only counts are reported, never the SMILES of the differing entries.
"""
import argparse
import json


def read_pool(path):
    d = {}
    with open(path, "rb") as fh:
        for line in fh:
            line = line.rstrip(b"\n")
            if not line:
                continue
            i, s = line.split(b"|", 1)
            if i in d:
                raise SystemExit("duplicate id %r in %s" % (i, path))
            d[i] = s
    return d


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("pool_a")
    ap.add_argument("pool_b")
    ap.add_argument("out_ids")
    ap.add_argument("--json", default=None)
    a = ap.parse_args()
    pa, pb = read_pool(a.pool_a), read_pool(a.pool_b)
    both = sorted(set(pa) & set(pb))
    same = [i for i in both if pa[i] == pb[i]]
    with open(a.out_ids, "w") as fh:
        for i in same:
            fh.write(i.decode() + "\n")
    doc = {"pool_a": a.pool_a, "pool_b": a.pool_b, "n_a": len(pa), "n_b": len(pb),
           "n_id_overlap": len(both), "n_same_input": len(same), "n_diff_input": len(both) - len(same)}
    print(json.dumps(doc))
    if a.json:
        json.dump(doc, open(a.json, "w"), indent=1)


if __name__ == "__main__":
    main()
