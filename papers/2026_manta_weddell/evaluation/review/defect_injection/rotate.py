#!/usr/bin/env python3
"""rotate.py -- EXPLORATORY addition (not in PLAN.md, decided after the main run showed that the
c0_rigid negative control flips coord_angle_realized on 87 of 600 crystals): the crystal-anchored classes
c6/c7/c8 re-read after the SAME rigid motion as c0_rigid (seeded dj_inj_rigid of the refcode), because real
builds never sit in the crystal's coordinate frame while every injected variant does.

  rotate.py make DATA SRC DST          every c0_*/c6_*/c7_*/c8_* variant of pkg_SRC, rigidly moved, -> pkg_DST
                                       (same names, 12 per chunk) + pool_DST.txt
  rotate.py compare DATA SRC DST OUT   per class x magnitude the detection fields in SRC vs DST (aggregates)
"""
import glob
import json
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
CLS = ("c0_control", "c6_isomer", "c7_poly", "c8_ml")


def dj_read(path):
    L = open(path).read().splitlines()
    n = int(L[0])
    s = [l.split()[0] for l in L[2:2 + n]]
    P = np.array([[float(x) for x in l.split()[1:4]] for l in L[2:2 + n]])
    return s, P, L[1]


def dj_make(data, src, dst):
    import inject_lib as L
    pool = {}
    for ln in open(os.path.join(data, f"pool_{src}.txt")):
        a, b = ln.rstrip("\n").split("|", 1)
        pool[a] = b
    files = sorted(f for f in glob.glob(os.path.join(data, f"pkg_{src}", "chunk*", "*_ON.xyz"))
                   if os.path.basename(f).split("__", 1)[1].startswith(CLS))
    out = open(os.path.join(data, f"pool_{dst}.txt"), "w")
    for k, f in enumerate(files):
        name = os.path.basename(f)[:-7]
        rc = name.split("__", 1)[0]
        s, P, com = dj_read(f)
        rng = L.dj_seeded(rc, "c0_rigid")
        ax = np.array([rng.gauss(0, 1) for _ in range(3)])
        R = L.dj_rot(ax, rng.uniform(0.3, 3.0))
        t = np.array([rng.uniform(-5, 5) for _ in range(3)])
        c = P.mean(axis=0)
        Q = (P - c) @ R.T + c + t
        cd = os.path.join(data, f"pkg_{dst}", f"chunk{k // 12:04d}")
        os.makedirs(cd, exist_ok=True)
        L.dj_write_xyz(os.path.join(cd, f"{name}_ON.xyz"), s, Q, com + " rigid")
        os.symlink(os.path.realpath(f.replace("_ON.xyz", "_CCDC.xyz")), os.path.join(cd, f"{name}_CCDC.xyz"))
        out.write(f"{name}|{pool[name]}\n")
    out.close()
    print(f"{len(files)} variants -> pkg_{dst}")


def dj_rows(data, ph):
    d = {}
    for f in glob.glob(os.path.join(data, f"rows_{ph}", "*.json")):
        for r in json.load(open(f)):
            d[r["refcode"]] = r
    return d


def dj_compare(data, src, dst, outp):
    from analyse import dj_wilson
    A, B = dj_rows(data, src), dj_rows(data, dst)
    ctrlA = {k.split("__")[0]: v for k, v in A.items() if k.endswith("__c0_control_control")}
    ctrlB = {k.split("__")[0]: v for k, v in B.items() if k.endswith("__c0_control_control")}
    res = {}
    groups = {}
    for name in B:
        if name not in A:
            continue
        groups.setdefault(name.split("__", 1)[1], []).append(name)
    for g, names in sorted(groups.items()):
        for fld in ("ccdc_isomer_realized", "poly_match", "coord_angle_realized", "ml_len_realized"):
            for tag, rows, ctrl in (("crystal_frame", A, ctrlA), ("rotated", B, ctrlB)):
                sel = [n for n in names if (ctrl.get(n.split("__")[0]) or {}).get(fld) is True]
                if g.startswith("c0_"):
                    sel = [n for n in names if (ctrlA.get(n.split("__")[0]) or {}).get(fld) is True]
                k = sum(1 for n in sel if rows[n].get(fld) is not True)
                lo, hi = dj_wilson(k, len(sel))
                res[f"rot.{g}.{fld}.{tag}"] = {"value": {"n": len(sel), "k": k, "rate": round(k / len(sel), 4) if sel else None,
                                                         "ci95": [lo, hi]},
                                               "def": f"{g}: {fld} not True where the control (same frame) is True; {tag}"}
    json.dump(res, open(outp, "w"), indent=1)
    for key, v in res.items():
        if key.endswith(".rotated"):
            a = res[key.replace(".rotated", ".crystal_frame")]["value"]
            b = v["value"]
            print(f"{key[4:-8]:60s} crystal frame {a['k']}/{a['n']}  rotated {b['k']}/{b['n']}")


if __name__ == "__main__":
    if sys.argv[1] == "make":
        dj_make(sys.argv[2], sys.argv[3], sys.argv[4])
    else:
        dj_compare(sys.argv[2], sys.argv[3], sys.argv[4], sys.argv[5])
