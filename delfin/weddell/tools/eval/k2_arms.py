#!/usr/bin/env python3
"""k2_arms.py -- the M-L target arms against the paired crystal floor K2 (20.10.2026).

Input: rw_probe.py --crystal output per arm (per-frame ml_dev = build - crystal M-D per donor, and the
probe's severe classes).  Same definitions as k2_build_rate.py: a system reaches K2 at t when one
severe-clean frame has max|d M-L| <= t.  Compared on the systems present (with crystal M-D) in ALL
arms.  Prints aggregates only.

    python k2_arms.py LABEL1=probe1_ccdc_.jsonl LABEL2=... [--metals Fe,Co,Cu]
"""
import json
import sys
from collections import defaultdict

import numpy as np

SEVERE = ("A_inter", "A_intrab", "B_intra", "C_hstr", "G_broken", "D_lost", "E_extraX")
T = (0.03, 0.05, 0.08, 0.10)


def load(path):
    out = {}
    for ln in open(path):
        r = json.loads(ln)
        out[r["rid"]] = r
    return out


def per_system(r):
    """(best clean max|d| or inf, frame0 clean max or inf, n frames, n severe frames, metal) or None."""
    frames = [f for f in r.get("frames") or [] if "skip" not in f]
    nf = len(frames)
    nsev = sum(1 for f in frames if any(f.get(k) for k in SEVERE))
    fr = [f for f in frames if f.get("ml_dev")]
    metal = (r.get("metals") or ["?"])[0]
    if not fr:
        return None, nf, nsev, metal
    mx = [max(abs(x[0]) for x in f["ml_dev"]) for f in fr]
    clean = [m for m, f in zip(mx, fr) if not any(f.get(k) for k in SEVERE)]
    best = min(clean) if clean else np.inf
    f0 = mx[0] if fr[0].get("k") == 0 and not any(fr[0].get(k) for k in SEVERE) else np.inf
    return (best, f0), nf, nsev, metal


def main(argv):
    arms = [a.split("=", 1) for a in argv[1:] if "=" in a and not a.startswith("--")]
    metals = argv[argv.index("--metals") + 1].split(",") if "--metals" in argv else ["Fe", "Co", "Cu", "Ni", "Zn", "Pd", "Pt"]
    data = {lab: load(p) for lab, p in arms}
    common = set.intersection(*[set(d) for d in data.values()])
    print(f"systems in all arms: {len(common)}")
    res = {}
    for lab, d in data.items():
        rows = {}
        for rid in common:
            k, nf, ns, m = per_system(d[rid])
            rows[rid] = (k, nf, ns, m)
        res[lab] = rows
    measurable = [rid for rid in common if all(res[lab][rid][0] is not None for lab in res)]
    print(f"with crystal M-D in all arms: {len(measurable)}")
    print("arm            frames  severe  sev_frac  median_best  " + "  ".join(f"<= {t:.2f}" for t in T)
          + "  frame0<=0.05")
    for lab in res:
        nf = sum(res[lab][rid][1] for rid in common)
        ns = sum(res[lab][rid][2] for rid in common)
        b = np.array([res[lab][rid][0][0] for rid in measurable])
        z = np.array([res[lab][rid][0][1] for rid in measurable])
        fin = b[np.isfinite(b)]
        print(f"{lab:13s} {nf:7d} {ns:7d}  {ns / max(1, nf):7.3f}  {np.median(fin) if len(fin) else float('nan'):10.3f}  "
              + "  ".join(f"{np.mean(b <= t):7.3f}" for t in T) + f"  {np.mean(z <= 0.05):10.3f}")
    print("\nper metal: share <= 0.05 (median best clean), n")
    bym = defaultdict(list)
    for rid in measurable:
        bym[res[arms[0][0]][rid][3]].append(rid)
    for m in metals + sorted(set(bym) - set(metals), key=lambda x: -len(bym[x]))[:6]:
        ids = bym.get(m, [])
        if not ids:
            continue
        cells = []
        for lab in res:
            b = np.array([res[lab][rid][0][0] for rid in ids])
            fin = b[np.isfinite(b)]
            cells.append(f"{lab}: {np.mean(b <= 0.05):.3f} ({np.median(fin) if len(fin) else float('nan'):.3f})")
        print(f"  {m:3s} n={len(ids):3d}  " + "   ".join(cells))
    labs = list(res)
    if len(labs) >= 2:
        base = labs[0]
        print("\npaired vs " + base + ": systems better / worse in best clean max|d| (> 0.01 A), "
              "and reaching / losing K2 at 0.05")
        for lab in labs[1:]:
            better = worse = gain = lose = 0
            for rid in measurable:
                a, b = res[base][rid][0][0], res[lab][rid][0][0]
                if b < a - 0.01:
                    better += 1
                elif b > a + 0.01:
                    worse += 1
                gain += (a > 0.05 >= b)
                lose += (b > 0.05 >= a)
            print(f"  {lab}: better {better}, worse {worse}; K2(0.05) gained {gain}, lost {lose}")


if __name__ == "__main__":
    main(sys.argv)
