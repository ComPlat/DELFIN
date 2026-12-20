#!/usr/bin/env python3
"""bond_pair_ideals.py — Phase 0.2 prep for the bond_distort metric fix.

The current bond_distort metric flags a heavy-heavy bond if its length deviates
from a single _ideal_bond(a,b) value by more than a global band [-25%, +8.5%].
On the genuinely-clean COD gold set ~4-6% still flag — the residual is electron-
poor / ionic pairs (B-B, Al-O, Li-O, ...) whose true equilibrium length is not
captured by one transferable ideal. The fix is PER-ELEMENT-PAIR empirical ideals
+ tolerance bands measured directly from clean crystal structures.

This tool measures, per sorted element pair, the distribution of bonded heavy-
heavy distances over a clean corpus and emits {n, p1, p2.5, p50, p97.5, p99,
mean} per pair. Pairs with n>=MIN_N get an empirical ideal (p50) + band
(p1..p99); the bond_distort metric then uses these instead of the global band,
falling back to _ideal_bond for unseen/sparse pairs.

Read-only. Deterministic. Run as part of Phase 0.2 on the v2-gold corpus:
  python3 bond_pair_ideals.py --clean <folder of clean crystal .xyz files> \
      --list <id list> --out bond_pair_ideals.json
"""
from __future__ import annotations
import argparse
import json
import os
import sys
from collections import defaultdict

import numpy as np

import delfin.manta._bond_decollapse as bd  # noqa: E402

MIN_N = 30  # min observations for a per-pair empirical ideal


def parse_xyz(path):
    L = open(path).read().splitlines()
    n = int(L[0]); syms = []; pts = []
    for ln in L[2:2 + n]:
        p = ln.split()
        if len(p) < 4:
            continue
        syms.append(p[0]); pts.append([float(p[1]), float(p[2]), float(p[3])])
    return syms, np.array(pts, float)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--clean", required=True, help="dir holding <id>.xyz")
    ap.add_argument("--list", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--max", type=int, default=0)
    args = ap.parse_args()

    ids = [ln.strip() for ln in open(args.list) if ln.strip()]
    if args.max:
        ids = ids[:args.max]
    files = [os.path.join(args.clean, i + ".xyz") for i in ids]
    print(f"[bond-pair] N={len(files)} files", flush=True)

    lengths = defaultdict(list)   # "A-B" (sorted) -> [distances]
    errors = 0
    for k, f in enumerate(files):
        try:
            syms, P = parse_xyz(f)
        except Exception:
            errors += 1
            continue
        if len(syms) < 3:
            continue
        try:
            b = bd._geometric_bonds_frame(syms, P)
        except Exception:
            errors += 1
            continue
        for i, j in b:
            a1, a2 = syms[i], syms[j]
            if a1 == "H" or a2 == "H":
                continue
            key = "-".join(sorted((a1, a2)))
            lengths[key].append(float(np.linalg.norm(P[i] - P[j])))
        if (k + 1) % 5000 == 0:
            print(f"[bond-pair] {k+1}/{len(files)} pairs={len(lengths)}", flush=True)

    out = {}
    for key, arr in lengths.items():
        a = np.array(arr, float)
        n = len(a)
        rec = {
            "n": n,
            "p1": round(float(np.percentile(a, 1)), 4),
            "p2_5": round(float(np.percentile(a, 2.5)), 4),
            "p50": round(float(np.percentile(a, 50)), 4),
            "p97_5": round(float(np.percentile(a, 97.5)), 4),
            "p99": round(float(np.percentile(a, 99)), 4),
            "mean": round(float(a.mean()), 4),
            "ideal_old": round(float(bd._ideal_bond(*key.split("-"))), 4),
            "use": n >= MIN_N,
        }
        out[key] = rec

    # report the pairs where the old single ideal sits OUTSIDE the empirical
    # [p1,p99] band -> exactly the ones causing bond_distort false positives.
    mism = {k: v for k, v in out.items()
            if v["use"] and not (v["p1"] <= v["ideal_old"] <= v["p99"])}
    summary = {
        "n_pairs": len(out),
        "n_pairs_used": sum(1 for v in out.values() if v["use"]),
        "n_ideal_outside_band": len(mism),
        "mismatched_pairs": sorted(mism.keys()),
        "errors": errors,
    }
    json.dump({"summary": summary, "pairs": out},
              open(args.out, "w"), indent=2)
    print(f"[bond-pair] DONE pairs={summary['n_pairs']} "
          f"used={summary['n_pairs_used']} "
          f"ideal-outside-band={summary['n_ideal_outside_band']}", flush=True)
    print(f"[bond-pair] mismatched (old ideal outside empirical band): "
          f"{summary['mismatched_pairs'][:25]}", flush=True)


if __name__ == "__main__":
    main()
