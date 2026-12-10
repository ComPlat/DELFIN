#!/usr/bin/env python3
"""dbg_clash.py DATA KEPT -- diagnostic for the clash injection: per refcode the rotor candidates and
why each fails (start ratio, intra floor, metal contact).  Development aid; prints no eye output."""
import math
import sys
import os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
import inject_lib as L
import prep

st = prep.dj_load_stage1()
for rc in [l.strip() for l in open(sys.argv[2]) if l.strip()]:
    cx = L.DjComplex(rc, st[rc])
    n_rot = 0
    for (i, j) in sorted(cx.bridges):
        if cx.m in (i, j) or cx.lig_of.get(i) not in cx.coord_ligs:
            continue
        if cx.G.edges[i, j].get("order") != "SINGLE":
            continue
        for p, q in ((i, j), (j, i)):
            side = cx.dj_side_without_metal(p, q)
            if side is None:
                continue
            beyond = [k for k in side if k != q]
            if not beyond:
                continue
            n_rot += 1
            lk = cx.lig_of[q]
            other = [k for k in cx.dj_heavy_nonmetal() if cx.lig_of.get(k) != lk]
            r0 = min((np.linalg.norm(cx.P[a] - cx.P[b]) / (L.dj_vdw(cx.syms[a]) + L.dj_vdw(cx.syms[b]))
                      for a in beyond for b in other), default=9)
            print(rc, "rotor", cx.syms[p], cx.syms[q], "n_beyond", len(beyond), "n_other", len(other), "r0", round(float(r0), 3),
                  "n_ligands", len(cx.ligands), "coord", len(cx.coord_ligs))
    print(rc, "rotors", n_rot, "ligands", len(cx.ligands))
