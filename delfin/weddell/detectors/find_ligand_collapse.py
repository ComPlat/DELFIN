#!/usr/bin/env python3
"""find_ligand_collapse.py — CALIBRATED per-structure collapse detector.

User-found 2026-05-20 (two reference builds): structures with collapsed
ligands (heavy-heavy atom pairs at 0.24-1.2 Å, backbone tangled, non-donor C
on the metal) are "completely destroyed" yet the η-island / %topo / topo_ok
metrics report them INTACT.  The η-island metric counts any C near the metal
as a ring member; the heavy-overlap check used a 0.72·Σcov cutoff too loose to
flag a 1.2 Å C-C.

This detector flags a structure as BROKEN (per frame) when ANY of:
  1. ATOM_OVERLAP: a heavy-heavy pair < 1.20 Å (physically impossible).
  2. BOND_COLLAPSE: a *bonded* heavy-heavy pair shorter than the element-pair
     minimum (C-C<1.25, C-N<1.20, C-O<1.15, etc.) → fused/collapsed.
  3. NONDONOR_C_ON_METAL: a carbon < 2.10 Å of the metal that is NOT part of a
     clean connected η-ring (collapsed backbone carbon in the coord sphere).

Reports per-file worst, plus aggregate broken-frame / broken-file rates.
Graph-free, element-based, universal.  Read-only.
"""
from __future__ import annotations
import argparse, glob, json, os
from typing import List, Tuple
import numpy as np

_METALS = set("Sc Ti V Cr Mn Fe Co Ni Cu Zn Y Zr Nb Mo Tc Ru Rh Pd Ag Cd Hf Ta W Re Os Ir Pt Au Hg La Ce Lu Sn Pb Ge Sb Bi".split())
_COV = {'C':0.76,'N':0.71,'O':0.66,'H':0.31,'S':1.05,'Cl':1.02,'P':1.07,'F':0.57,'Br':1.20,'I':1.39,'B':0.84,'Si':1.11,'Se':1.20}
# minimum plausible *bonded* heavy-heavy distance per (sorted) element pair
def _min_bond(a: str, b: str) -> float:
    # ~0.82 × Σcov is the tightest real (triple-bond) heavy-heavy contact
    return 0.82 * (_COV.get(a, 0.9) + _COV.get(b, 0.9))

def _is_metal(s: str) -> bool:
    return s in _METALS

def _parse_frames(path: str):
    L = open(path).read().splitlines(); i = 0
    while i < len(L):
        try:
            n = int(L[i].split()[0])
        except Exception:
            break
        block = L[i+2:i+2+n]
        syms = []; xyz = []
        for ln in block:
            p = ln.split()
            if len(p) >= 4:
                syms.append(p[0]); xyz.append([float(p[1]), float(p[2]), float(p[3])])
        yield syms, np.array(xyz)
        i += 2 + n

def _eta_ring_atoms(syms, pts, m):
    """Atoms of clean connected 5/6 C-rings each within 2.55 Å of metal m."""
    d = lambda j: float(np.linalg.norm(pts[m]-pts[j]))
    cc = [k for k,s in enumerate(syms) if s=='C' and d(k) < 2.55]
    adj = {c: [] for c in cc}
    for a in cc:
        for b in cc:
            if a < b and np.linalg.norm(pts[a]-pts[b]) < 1.75:
                adj[a].append(b); adj[b].append(a)
    ring_atoms = set()
    seen = set()
    for c in cc:
        if c in seen: continue
        st = [c]; comp = set()
        while st:
            x = st.pop()
            if x in comp: continue
            comp.add(x); seen.add(x); st += [y for y in adj[x] if y not in comp]
        if len(comp) >= 5:   # a real η5/η6 ring
            ring_atoms |= comp
    return ring_atoms

def analyze_frame(syms, pts):
    n = len(syms)
    flags = {"atom_overlap": 0, "bond_collapse": 0, "nondonor_c_on_metal": 0}
    worst_overlap = None
    metals = [k for k,s in enumerate(syms) if _is_metal(s)]
    # pairwise heavy-heavy
    for a in range(n):
        if syms[a] == 'H': continue
        for b in range(a+1, n):
            if syms[b] == 'H': continue
            dd = float(np.linalg.norm(pts[a]-pts[b]))
            if dd < 1.20 and not (_is_metal(syms[a]) or _is_metal(syms[b])):
                flags["atom_overlap"] += 1
                if worst_overlap is None or dd < worst_overlap[0]:
                    worst_overlap = (round(dd,2), syms[a], a, syms[b], b)
            elif dd < _min_bond(syms[a], syms[b]) and dd < 1.40 and not (_is_metal(syms[a]) or _is_metal(syms[b])):
                flags["bond_collapse"] += 1
                if worst_overlap is None or dd < worst_overlap[0]:
                    worst_overlap = (round(dd,2), syms[a], a, syms[b], b)
    # non-donor C on metal
    for m in metals:
        ring = _eta_ring_atoms(syms, pts, m)
        for k in range(n):
            if syms[k] != 'C' or k in ring: continue
            if float(np.linalg.norm(pts[m]-pts[k])) < 2.10:
                flags["nondonor_c_on_metal"] += 1
    broken = (flags["atom_overlap"] > 0 or flags["bond_collapse"] > 0
              or flags["nondonor_c_on_metal"] > 0)
    return broken, flags, worst_overlap

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("archive")
    ap.add_argument("--output")
    ap.add_argument("--limit-files", type=int, default=100000)
    args = ap.parse_args()
    files = sorted(glob.glob(os.path.join(args.archive, "*.xyz")))[:args.limit_files]
    out = open(args.output, "w") if args.output else None
    n_files = n_broken_files = n_frames = n_broken_frames = 0
    for f in files:
        n_files += 1
        fb = False
        for syms, pts in _parse_frames(f):
            if len(syms) < 3: continue
            n_frames += 1
            broken, flags, worst = analyze_frame(syms, pts)
            if broken:
                n_broken_frames += 1; fb = True
            if out:
                out.write(json.dumps({"file": os.path.basename(f),
                                       "broken": broken, "flags": flags,
                                       "worst": worst}) + "\n")
        if fb: n_broken_files += 1
    if out: out.close()
    print(f"files={n_files} broken_files={n_broken_files} ({100*n_broken_files/max(1,n_files):.1f}%)")
    print(f"frames={n_frames} broken_frames={n_broken_frames} ({100*n_broken_frames/max(1,n_frames):.1f}%)")

if __name__ == "__main__":
    main()
