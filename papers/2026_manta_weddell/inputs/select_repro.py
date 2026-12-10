#!/usr/bin/env python
"""500 held-out systems for the reproducibility runs of BOTH tools (second, independent run).

    select_repro.py [--n 500] [--list heldout_20k.txt] [--census census/conversion_shipped.csv]
                    [--features heldout_features.tsv] [--out repro500.txt]

Only systems of heldout_20k convertible for Architector AND molSimplify (one list for both;
a system that cannot be converted gives no reproducibility information).  Round-robin over the primary strata (row, topo, cn, dent),
largest stratum first (ties by key), inside a stratum in heldout_20k.txt order (which is the
stratified van-der-Corput order of select_heldout.py) -- deterministic, no RNG.
Writes REFCODE;SMILES lines.
"""
import argparse
import collections
import csv
import os

HERE = os.path.dirname(os.path.abspath(__file__))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--n", type=int, default=500)
    ap.add_argument("--list", default=os.path.join(HERE, "heldout_20k.txt"))
    ap.add_argument("--census", default=os.path.join(HERE, "census", "conversion_shipped.csv"))
    ap.add_argument("--features", default=os.path.join(HERE, "heldout_features.tsv"))
    ap.add_argument("--out", default=os.path.join(HERE, "repro500.txt"))
    a = ap.parse_args()
    ok = {r["refcode"] for r in csv.DictReader(open(a.census))
          if r["architector"] == "ok" and r["molsimplify"] == "ok"}
    strat = {r["refcode"]: r["primary_stratum"]
             for r in csv.DictReader(open(a.features), delimiter="\t")}
    lines = [l.rstrip("\n") for l in open(a.list) if l.strip()]
    by = collections.OrderedDict()
    for l in lines:
        r = l.split(";", 1)[0]
        if r in ok:
            by.setdefault(strat[r], []).append(l)
    order = sorted(by, key=lambda s: (-len(by[s]), s))
    out, d = [], 0
    while len(out) < a.n and any(len(by[s]) > d for s in order):
        for s in order:
            if len(by[s]) > d and len(out) < a.n:
                out.append(by[s][d])
        d += 1
    open(a.out, "w").write("\n".join(out) + "\n")
    print("%d systems from %d strata -> %s" % (len(out), len({strat[l.split(';', 1)[0]]
                                                               for l in out}), a.out))


if __name__ == "__main__":
    main()
