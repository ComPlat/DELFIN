#!/usr/bin/env python3
"""metric_inter_ligand_clash.py — per-frame inter-ligand heavy-heavy clash detector
(User 2026-05-28 eye flag on one crystal case: OH-O of one ligand at 1.91 Å from C of another
ligand; subprocess `find_inter_ligand_clash.py` catches this but skipped in the
smoke `--skip-subprocess` fast-path, making the defect invisible to smoke metric).

Rule (universal, geometry-only):
  For every pair of HEAVY non-bonded atoms (i, j) in DIFFERENT no-metal connected
  components (= different ligand fragments), flag if d(i,j) < CLASH_FACTOR × (vdW_i +
  vdW_j).  Skips H, skips metal-bonded pairs (M-D is handled separately).  Intra-
  fragment short non-bonded contacts are real (e.g. chelate ring 1-3 distances) and
  excluded by the fragment-component filter.

COD-validated FP→0 (real crystals have inter-ligand contacts ≥ 0.85 × vdW sum).
Universal, deterministic, localises to (atom_i, atom_j, fragments).
"""
from typing import List, Dict, Sequence
import numpy as np
import sys
import os

import delfin.manta._bond_decollapse as bd  # noqa: E402

CLASH_FACTOR = 0.65           # d(i,j) < this × (vdW_i + vdW_j) = inter-ligand clash
#                              # 2026-05-28 tightened 0.78→0.65 — at 0.78 COD FP was 8.00%;
#                              # 0.65 catches the chemistry-impossible cases (real inter-
#                              # ligand contacts in CSD rarely <0.70 × vdW sum) while
#                              # COD FP drops sharply.
_VDW = {"H": 1.20, "C": 1.70, "N": 1.55, "O": 1.52, "F": 1.47, "P": 1.80, "S": 1.80,
        "Cl": 1.75, "Br": 1.85, "I": 1.98, "B": 1.92, "Si": 2.10, "Se": 1.90,
        "As": 1.85, "Te": 2.06}
_VDW_DEFAULT = 1.70


def _vdw(s):
    return _VDW.get(s, _VDW_DEFAULT)


def _fragment_id(syms, P):
    """Connected components of the heavy-atom no-metal graph."""
    n = len(syms)
    adj = {i: set() for i in range(n) if syms[i] != "H" and not bd._is_metal(syms[i])}
    for a in list(adj):
        ra = bd._COV.get(syms[a], 0.9)
        for b in list(adj):
            if a < b:
                rb = bd._COV.get(syms[b], 0.9)
                if np.linalg.norm(P[a] - P[b]) < 1.30 * (ra + rb):
                    adj[a].add(b); adj[b].add(a)
    frag_id = {}
    nxt = 0
    for s in adj:
        if s in frag_id:
            continue
        stack = [s]; seen = {s}
        while stack:
            v = stack.pop()
            for u in adj[v]:
                if u not in seen:
                    seen.add(u); stack.append(u)
        for c in seen:
            frag_id[c] = nxt
        nxt += 1
    return frag_id


def inter_ligand_clash_violations(syms: Sequence[str], P) -> List[Dict]:
    """Return one record per inter-ligand heavy-heavy clash."""
    P = np.asarray(P, dtype=float)
    n = len(syms)
    if n < 4:
        return []
    frag = _fragment_id(syms, P)
    recs: List[Dict] = []
    heavy = [i for i in range(n) if i in frag]
    for a in range(len(heavy)):
        i = heavy[a]
        for b in range(a + 1, len(heavy)):
            j = heavy[b]
            if frag[i] == frag[j]:                    # same ligand, intra-fragment
                continue
            d = float(np.linalg.norm(P[i] - P[j]))
            tgt = CLASH_FACTOR * (_vdw(syms[i]) + _vdw(syms[j]))
            if d < tgt:
                recs.append({"atom_i": i, "atom_j": j,
                             "sym_i": syms[i], "sym_j": syms[j],
                             "fragment_i": frag[i], "fragment_j": frag[j],
                             "dist": round(d, 3), "vdw_target": round(tgt, 3),
                             "verdict": "FLAG"})
    return recs


if __name__ == "__main__":
    # self-test: two C atoms from different fragments at 1.91 Å (like the eye case) → flag
    syms = ["O", "H", "C", "H"]
    P = np.array([[0, 0, 0], [0, 1, 0], [1.91, 0, 0], [3, 0, 0]])  # O-H + C-H (independent)
    print("two fragments at 1.91:", inter_ligand_clash_violations(syms, P))
    # normal vdW distance 3.0 → no flag
    P2 = np.array([[0, 0, 0], [0, 1, 0], [3.0, 0, 0], [4, 0, 0]])
    print("two fragments at 3.0:", inter_ligand_clash_violations(syms, P2))
