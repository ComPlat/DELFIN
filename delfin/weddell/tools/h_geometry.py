#!/usr/bin/env python3
"""h_geometry.py — ONE geometric quantity per X-H bond, defined for every element, compared
against crystals per measured signature.

User, 2026-07-31: "but can't one see something like that universally? not only on CH3 CH2,
also NH2 etc."  Right, and it is the project's own rule: atom- and bond-specific, never functional
groups.  "CH3 / CH2 / NH2" is vocabulary; a universal statement needs a quantity that exists
for every X-H bond in the periodic table.

THE QUANTITY.  For a hydrogen H on a heavy atom X, take the unit vectors from X to all of its
OTHER neighbours (heavy and hydrogen alike) and sum them.  The direction that sum leaves open
is -sum; call it v.  Then

    delta = angle( X->H , v )

is defined for every X-H bond with at least one other neighbour, reads the same for a methyl
C, an amine N, a water O, a borane B or a stannane Sn, and names no group.

It does NOT have to be zero.  For an ideal sp3 centre all four unit vectors cancel, so
delta = 0 (methane, ethane methyl); for an amine N the lone pair is not an atom, so the three
bonds do not cancel and delta sits at some fixed non-zero value.  That is the point: the
reference is MEASURED per signature from crystals, never assumed from a hybridisation label.
The question is only whether OUR distribution sits where the crystals' does.

SIGNATURE (no vocabulary, purely what the graph says):
    element | number of heavy neighbours | number of H | in-ring?

Reported alongside:
    d(X-H)      the bond length, same binning
    d(metal)    distance of X to the nearest metal -- the axis that separates a hydrogen
                dragged into the coordination sphere (a seating defect) from one distorted
                six angstroms away (the ligand's own H placement, which seating cannot touch)

Usage:
  h_geometry.py ours  <archive_dir> [--jobs N] [--max-sys N] [--out F.json]
  h_geometry.py cryst [N] [--jobs N] [--out F.json]
  h_geometry.py cmp   <ours.json> <cryst.json> [--min-n 40]

``cryst`` samples N crystals from the user's own reference folder, configured through
``WEDDELL_CRYSTAL_DIR`` (see delfin.weddell._config and tools/calibrate_full.py).
"""
import json
import math
import os
import sys
from collections import defaultdict

os.environ.setdefault("OMP_NUM_THREADS", "1")

import numpy as np  # noqa: E402

METALS = set(
    "Li Be Na Mg Al K Ca Sc Ti V Cr Mn Fe Co Ni Cu Zn Ga Rb Sr Y Zr Nb Mo Tc Ru Rh Pd Ag Cd "
    "In Sn Sb Cs Ba La Ce Pr Nd Pm Sm Eu Gd Tb Dy Ho Er Tm Yb Lu Hf Ta W Re Os Ir Pt Au Hg Tl "
    "Pb Bi Th U Np Pu".split())

# Cordero covalent radii; only used for "is this a bond", not for any target.
COV = {"H": 0.31, "B": 0.84, "C": 0.76, "N": 0.71, "O": 0.66, "F": 0.57, "Si": 1.11,
       "P": 1.07, "S": 1.05, "Cl": 1.02, "As": 1.19, "Se": 1.20, "Br": 1.20, "Te": 1.38,
       "I": 1.39, "Sb": 1.39, "Sn": 1.39, "Ge": 1.20, "Al": 1.21, "Ga": 1.22, "In": 1.42,
       "Pb": 1.46, "Bi": 1.48}


def _bonds(syms, P):
    """Geometric adjacency.  Metals excluded from the H-parent search: a hydrogen is assigned
    to the light atom it is covalently bound to, never to a metal it merely approaches."""
    n = len(syms)
    adj = defaultdict(list)
    R = np.asarray(P, float)
    for i in range(n):
        ri = COV.get(syms[i], 1.35)
        for j in range(i + 1, n):
            rj = COV.get(syms[j], 1.35)
            if syms[i] in METALS or syms[j] in METALS:
                continue
            if float(np.linalg.norm(R[i] - R[j])) <= (ri + rj) * 1.30:
                adj[i].append(j); adj[j].append(i)
    return adj


def _in_ring(adj, a, maxlen=7):
    """Is atom a on a cycle of length <= maxlen?  BFS back to the start."""
    for nb in adj[a]:
        seen = {a, nb}
        front = [(nb, 1)]
        while front:
            x, d = front.pop(0)
            if d >= maxlen:
                continue
            for y in adj[x]:
                if y == a and d >= 2:
                    return 1
                if y not in seen:
                    seen.add(y); front.append((y, d + 1))
    return 0


def _measure(syms, P):
    """(signature, delta_deg, d_XH, d_metal) for every X-H bond."""
    R = np.asarray(P, float)
    adj = _bonds(syms, P)
    mets = [i for i in range(len(syms)) if syms[i] in METALS]
    MP = R[mets] if mets else None
    out = []
    for h in range(len(syms)):
        if syms[h] != "H":
            continue
        par = [j for j in adj[h] if syms[j] != "H"]
        if len(par) != 1:
            continue
        x = par[0]
        others = [j for j in adj[x] if j != h]
        if not others:
            continue
        v = np.zeros(3)
        for j in others:
            d = R[j] - R[x]
            nn = float(np.linalg.norm(d))
            if nn > 1e-9:
                v += d / nn
        nv = float(np.linalg.norm(v))
        if nv < 1e-6:
            continue
        v = -v / nv
        u = R[h] - R[x]
        du = float(np.linalg.norm(u))
        if du < 1e-6:
            continue
        u = u / du
        delta = math.degrees(math.acos(max(-1.0, min(1.0, float(np.dot(u, v))))))
        nh = sum(1 for j in adj[x] if syms[j] == "H")
        nheavy = sum(1 for j in adj[x] if syms[j] != "H")
        sig = f"{syms[x]}|{nheavy}|{nh}|{_in_ring(adj, x)}"
        dm = (round(float(np.min(np.linalg.norm(MP - R[x], axis=1))), 2)
              if MP is not None else None)
        out.append((sig, round(delta, 2), round(du, 3), dm))
    return out


def _frames(path):
    L = open(path).read().splitlines()
    out, i = [], 0
    while i < len(L):
        try:
            n = int(L[i].split()[0])
        except (ValueError, IndexError):
            break
        s, Q = [], []
        for ln in L[i + 2:i + 2 + n]:
            t = ln.split()
            if len(t) >= 4:
                s.append(t[0]); Q.append([float(z) for z in t[1:4]])
        if len(s) == n:
            out.append((s, np.array(Q, float)))
        i += n + 2
    return out


def _job(a):
    try:
        return _measure(a[0], a[1])
    except Exception:
        return []


def _collect(work, jobs, out_path, label):
    print(f"# {label}, jobs={jobs}", flush=True)
    import multiprocessing as mp
    agg = defaultdict(lambda: {"delta": [], "d": [], "near": 0, "far": 0})
    done = 0
    with mp.get_context("fork").Pool(jobs) as pool:
        for recs in pool.imap_unordered(_job, work, chunksize=8):
            done += 1
            for sig, delta, d, dm in recs:
                a = agg[sig]
                a["delta"].append(delta); a["d"].append(d)
                if dm is not None:
                    a["near" if dm <= 5.0 else "far"] += 1
            if done % 2000 == 0:
                print(f"  {done}/{len(work)}", flush=True)
    rec = {k: {"n": len(v["delta"]),
               "delta": [round(float(np.percentile(v["delta"], p)), 2) for p in (10, 50, 90)],
               "d": [round(float(np.percentile(v["d"], p)), 3) for p in (10, 50, 90)],
               "near": v["near"], "far": v["far"]}
           for k, v in agg.items()}
    with open(out_path, "w") as fh:
        json.dump(rec, fh, indent=1)
    print(f"# {sum(x['n'] for x in rec.values())} X-H bonds, {len(rec)} signatures -> {out_path}")


def ours(arch, jobs, max_sys, out_path):
    files = sorted(f for f in os.listdir(arch) if f.endswith(".xyz"))
    if max_sys:
        files = files[:max_sys]
    work = []
    for f in files:
        try:
            work.extend(_frames(os.path.join(arch, f)))
        except Exception:
            continue
    _collect(work, jobs, out_path, f"{len(work)} built frames from {len(files)} systems")


def cryst(n, jobs, out_path):
    from delfin.weddell.tools import calibrate_full as CF
    work = [(s, P) for _r, s, P, _s in CF._load_big(n)]
    _collect(work, jobs, out_path, f"{len(work)} clean CCDC crystals")


def cmp_(ours_p, cryst_p, min_n=40):
    O = json.load(open(ours_p)); C = json.load(open(cryst_p))
    rows = []
    for sig, o in O.items():
        c = C.get(sig)
        if not c or o["n"] < min_n or c["n"] < min_n:
            continue
        # width of the crystals' own band, so a deviation is judged against how tight the
        # quantity actually is for THAT signature -- not against a number I picked.
        w = max(1.0, (c["delta"][2] - c["delta"][0]) / 2.0)
        rows.append(((o["delta"][1] - c["delta"][1]) / w, sig, o, c))
    rows.sort(key=lambda r: -abs(r[0]))
    print(f"# {len(rows)} signatures with n>={min_n} on both sides "
          f"(of {len(O)} ours / {len(C)} crystals)")
    print(f"# delta = angle between X->H and the direction the other substituents leave open")
    print(f"# z = (our p50 - crystal p50) / half the crystals' own p10-p90 width\n")
    print(f"{'X|heavy|H|ring':16s} {'n ours':>8s} {'delta ours':>11s} {'crystal':>9s} "
          f"{'z':>6s} {'d(XH) o':>8s} {'c':>6s} {'>5A':>6s}")
    for z, sig, o, c in rows[:28]:
        far = 100.0 * o["far"] / max(1, o["near"] + o["far"])
        print(f"{sig:16s} {o['n']:8d} {o['delta'][1]:11.1f} {c['delta'][1]:9.1f} "
              f"{z:+6.1f} {o['d'][1]:8.3f} {c['d'][1]:6.3f} {far:5.0f}%")
    big = [r for r in rows if abs(r[0]) > 1.0]
    print(f"\n# {len(big)} of {len(rows)} signatures sit further than one crystal band-width off")
    nb = sum(r[2]["n"] for r in big); nt = sum(r[2]["n"] for r in rows)
    print(f"# they carry {nb} of {nt} X-H bonds ({100.0*nb/max(nt,1):.1f} %)")


def main(argv):
    if len(argv) < 2:
        sys.exit(__doc__)
    jobs = int(argv[argv.index("--jobs") + 1]) if "--jobs" in argv else 8
    ms = int(argv[argv.index("--max-sys") + 1]) if "--max-sys" in argv else 0
    out = argv[argv.index("--out") + 1] if "--out" in argv else None
    if argv[1] == "ours":
        ours(argv[2], jobs, ms, out or "/tmp/h_ours.json")
    elif argv[1] == "cryst":
        n = int(argv[2]) if len(argv) > 2 and not argv[2].startswith("--") else 1500
        cryst(n, jobs, out or "/tmp/h_cryst.json")
    elif argv[1] == "cmp":
        mn = int(argv[argv.index("--min-n") + 1]) if "--min-n" in argv else 40
        cmp_(argv[2], argv[3], mn)
    else:
        sys.exit(__doc__)


if __name__ == "__main__":
    main(sys.argv)
