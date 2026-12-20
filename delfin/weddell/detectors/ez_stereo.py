#!/usr/bin/env python3
"""ez_stereo.py — E/Z DOUBLE-BOND SWAP that stays PLANAR (C=C, C=N, N=N).

GAP this closes.  ``metric_stereo._ez_violations`` fires ONLY on the ~90 deg
half-rotated intermediate and ONLY for C=C (``if syms[i]!="C" or syms[j]!="C":
continue``).  A wrong-but-PLANAR isomer — a double bond built E where the target
is Z (dihedral ~180 vs ~0) — is topology-preserving and passes every existing
detector, and imine C=N / azo N=N double bonds (ubiquitous in salen /
Schiff-base / thiosemicarbazone METAL ligands) are not checked at all.

This detector is UNIVERSAL over X=Y with X,Y in {C,N} and >=1 heavy substituent
per side, and works two ways:

  * SMILES-REFERENCED (the headline).  For every double bond the SMILES DECLARES
    an E/Z on, the declared reference atoms are mapped into the built geometry
    (robust map, ``_stereo_ref``) and the actual substituent dihedral is measured.
    RDKit's convention (verified): STEREOE <-> reference atoms trans (|dih|~180),
    STEREOZ <-> cis (|dih|~0).  A clean side-swap -> ``ez_swapped``; a ~90 deg
    destroyed bond on a declared centre -> ``ez_half_rotated``.  Silent when the
    SMILES declares no bond stereo (crystallographic pool SMILES) or cannot be
    mapped (undecidable) — hence silent on clean crystals (no SMILES at all).

  * REFERENCE-FREE.  ``ez_descriptors`` reports the geometric E/Z descriptor of
    every X=Y double bond as DATA (for a future enumerated-isomer axis).  As a
    hard geometry flag it emits ONLY the chemically-impossible ~90 deg
    half-rotated case, and ONLY for C=N / N=N (C=C is owned by metric_stereo, no
    double count).  A real crystal imine/azo is planar, so this is silent on clean.

Public API:
    ez_descriptors(syms, P) -> list[dict]                       # ref-free DATA
    ez_violations(syms, P, smiles=None) -> list[dict]           # flags
CLI:  python ez_stereo.py <frame.xyz | dir>   (reads optional `smi=...` header)

License-clean: RDKit + numpy + DELFIN covalent table.  Deterministic.
"""
from __future__ import annotations

import os
import sys
from typing import List, Optional

import numpy as np

import delfin.manta._bond_decollapse as bd
from delfin.weddell.detectors import _stereo_ref as sref

# ---- tunables --------------------------------------------------------------
# Double-bond length WINDOWS (A): the lower bound excludes the C#N / N#N / C#C
# TRIPLE bond (sp, linear, no E/Z), the upper bound excludes the partial-double
# amide C-N (~1.33) and every single bond, while spanning real olefin/imine/azo.
XY_DOUBLE_BAND = {("C", "C"): (1.24, 1.40), ("C", "N"): (1.20, 1.32),
                  ("N", "N"): (1.15, 1.29)}
SP2_LINEAR_DEG = 155.0          # terminus angle above this -> sp (triple/cumulene), reject
SP2_PLANAR_TOL = 0.25            # local out-of-plane (frac of largest sv) for sp2
CIS_MAX_DEG = 60.0               # |dih| <= -> cis (Z-like)
TRANS_MIN_DEG = 120.0            # |dih| >= -> trans (E-like); (60,120) = half-rotated
_RING_MAXLEN = 8                 # ring perception depth (excludes aromatic/cyclic C=X)
_EZ_ELEMENTS = {"C", "N"}
_Z = {"H": 1, "B": 5, "C": 6, "N": 7, "O": 8, "F": 9, "Si": 14, "P": 15,
      "S": 16, "Cl": 17, "As": 33, "Se": 34, "Br": 35, "Te": 52, "I": 53}


def _znum(sym: str) -> int:
    return _Z.get(sym, int(round(bd._COV.get(sym, 0.9) * 20)))


# ---- geometry helpers ------------------------------------------------------
def _all_adj(syms, P, bonds):
    adj = [[] for _ in range(len(syms))]
    for i, j in bonds:
        adj[i].append(j)
        adj[j].append(i)
    return adj


def _dihedral(P, a, b, c, d) -> float:
    b1 = P[b] - P[a]
    b2 = P[c] - P[b]
    b3 = P[d] - P[c]
    n1 = np.cross(b1, b2)
    n2 = np.cross(b2, b3)
    m = np.cross(n1, b2 / (np.linalg.norm(b2) + 1e-12))
    return float(np.degrees(np.arctan2(float(np.dot(m, n2)), float(np.dot(n1, n2)))))


def _ring_bonds(adj):
    """Set of (min,max) bonds that lie in a ring (alternate path <= _RING_MAXLEN).
    E/Z is an ACYCLIC double-bond property; excluding ring/aromatic bonds keeps
    the descriptor and the half-rotated flag clean (a salen imine is exocyclic)."""
    ring = set()
    n = len(adj)
    for i in range(n):
        for j in adj[i]:
            if j <= i:
                continue
            # BFS i->j forbidding the direct edge
            seen = {i}
            frontier = [(k, 1) for k in adj[i] if k != j]
            found = False
            while frontier:
                node, depth = frontier.pop()
                if node == j:
                    found = True
                    break
                if node in seen or depth >= _RING_MAXLEN:
                    continue
                seen.add(node)
                frontier.extend((k, depth + 1) for k in adj[node] if k != i)
            if found:
                ring.add((i, j))
    return ring


def _terminus_heavy_subs(c, partner, adj_all, P, syms):
    """If `c` is a valid sp2 double-bond terminus, return its heavy substituents,
    else None.  Accepts 2-coordinate imine/azo N (partner + 1 substituent + lone
    pair) — the case metric_stereo's 3-neighbour gate drops — while REJECTING the
    3-coordinate delocalised N of an amidinate / alpha-diimine (two non-partner
    neighbours), whose substituent 'dihedral' is an inter-ring twist, not a broken
    C=N (this was the sole clean-crystal false positive, an amidinate crystal).  A C terminus is
    sp2 with <=2 sigma neighbours besides the partner and must be locally planar."""
    nb = [k for k in adj_all[c] if k != partner]
    heavy = [k for k in nb if syms[k] != "H"]
    if not heavy:
        return None
    if syms[c] == "N":
        # a genuine imine/azo N is 2-coordinate: exactly one non-partner neighbour
        if len(nb) != 1:
            return None
    elif len(nb) > 2:                        # sp3 carbon -> not a double bond
        return None
    # sp2, not sp: no partner->substituent angle may be near-linear (a linear
    # terminus is a nitrile / isocyanide / cumulene, i.e. a triple/cumulated bond)
    u = P[partner] - P[c]
    nu = np.linalg.norm(u)
    for k in nb:
        w = P[k] - P[c]
        nw = np.linalg.norm(w)
        if nu < 1e-6 or nw < 1e-6:
            return None
        ang = np.degrees(np.arccos(max(-1.0, min(1.0, float(np.dot(u, w) / (nu * nw))))))
        if ang > SP2_LINEAR_DEG:
            return None
    dirs = [u] + [P[k] - P[c] for k in nb]
    if len(dirs) >= 3:                       # partner + 2 sigma -> must be planar
        sv = np.linalg.svd(np.array(dirs), compute_uv=False)
        if sv[2] >= SP2_PLANAR_TOL * max(sv[0], 1e-9):
            return None                      # pyramidal -> sp3, not a double bond
    return heavy


def _priority(subs, syms, adj_all):
    """Highest-CIP-proxy heavy substituent (atomic number, heavy-degree, index)."""
    s = sorted(subs, key=lambda k: (-_znum(syms[k]),
                                    -sum(1 for q in adj_all[k] if syms[q] != "H"), k))
    return s[0]


def _classify(dih_abs: float) -> str:
    if dih_abs <= CIS_MAX_DEG:
        return "Z"          # cis-like
    if dih_abs >= TRANS_MIN_DEG:
        return "E"          # trans-like
    return "half"           # ~90 deg -> destroyed


# ---- reference-free descriptors -------------------------------------------
def ez_descriptors(syms, P) -> List[dict]:
    """Ref-free geometric E/Z of every X=Y (X,Y in {C,N}) double bond.  DATA
    (not a flag): the descriptor + measured dihedral between the highest-priority
    heavy substituents.  Feeds a future enumerated-isomer comparison axis."""
    P = np.asarray(P, dtype=float)
    bonds = bd._geometric_bonds_frame(syms, P)
    adj = _all_adj(syms, P, bonds)
    ringb = _ring_bonds(adj)
    out = []
    for i, j in bonds:
        si, sj = syms[i], syms[j]
        if si not in _EZ_ELEMENTS or sj not in _EZ_ELEMENTS:
            continue
        band = XY_DOUBLE_BAND.get((si, sj)) or XY_DOUBLE_BAND.get((sj, si))
        if band is None:
            continue
        d = float(np.linalg.norm(P[i] - P[j]))
        if not (band[0] <= d <= band[1]):
            continue
        if (min(i, j), max(i, j)) in ringb:      # aromatic / cyclic -> skip
            continue
        hi = _terminus_heavy_subs(i, j, adj, P, syms)
        hj = _terminus_heavy_subs(j, i, adj, P, syms)
        if not hi or not hj:
            continue
        a = _priority(hi, syms, adj)
        b = _priority(hj, syms, adj)
        dih = _dihedral(P, a, i, j, b)
        out.append({"i": int(min(i, j)), "j": int(max(i, j)),
                    "sym_i": si, "sym_j": sj, "sub_i": int(a), "sub_j": int(b),
                    "bond_len": round(d, 3), "dihedral": round(dih, 1),
                    "ez": _classify(abs(dih))})
    out.sort(key=lambda r: (r["i"], r["j"]))
    return out


# ---- flags -----------------------------------------------------------------
def _reffree_half_rotated(syms, P) -> List[dict]:
    """Ref-free HARD flag: a ~90 deg (destroyed) C=N / N=N double bond.  C=C is
    owned by metric_stereo (no double count).  Silent on clean (real imine/azo
    double bonds are planar)."""
    out = []
    for d in ez_descriptors(syms, P):
        if d["ez"] != "half":
            continue
        pair = {d["sym_i"], d["sym_j"]}
        if pair == {"C"}:                 # pure C=C -> metric_stereo owns it
            continue
        out.append({"type": "ez_half_rotated", "atoms": [d["i"], d["j"]],
                    "bond": f"{d['sym_i']}{d['i']}={d['sym_j']}{d['j']}",
                    "dihedral": d["dihedral"], "mode": "reffree",
                    "detail": f"{d['sym_i']}={d['sym_j']} double bond twisted to "
                              f"{abs(d['dihedral']):.0f} deg (E/Z destroyed)"})
    return out


def _smiles_swaps(syms, P, smiles) -> List[dict]:
    """SMILES-referenced: declared E/Z vs the built substituent dihedral."""
    if not sref.have_rdkit():
        return []
    from rdkit import Chem
    mol = sref.defensive_mol(smiles)
    if mol is None:
        return []
    declared = []
    for b in mol.GetBonds():
        st = b.GetStereo()
        if st in (Chem.BondStereo.STEREONONE, Chem.BondStereo.STEREOANY):
            continue
        a1, a2 = b.GetBeginAtom(), b.GetEndAtom()
        if sref.is_metal(a1.GetSymbol()) or sref.is_metal(a2.GetSymbol()):
            continue
        sa = list(b.GetStereoAtoms())
        if len(sa) != 2:
            continue
        declared.append((a1.GetIdx(), a2.GetIdx(), sa, str(st),
                         a1.GetSymbol(), a2.GetSymbol()))
    if not declared:
        return []                                   # nothing declared -> silent
    idx_map, info = sref.map_template_to_geometry(mol, syms, P)
    if idx_map is None:
        return []                                   # untrustworthy map -> silent
    P = np.asarray(P, dtype=float)
    out = []
    for begin, end, sa, desc, sb, se in declared:
        # associate each stereo atom with the double-bond atom it neighbours
        nb_begin = [a.GetIdx() for a in mol.GetAtomWithIdx(begin).GetNeighbors()]
        s_begin = sa[0] if sa[0] in nb_begin else (sa[1] if sa[1] in nb_begin else None)
        s_end = sa[1] if sa[1] != s_begin else sa[0]
        if s_begin is None or s_end is None:
            continue
        try:
            xa, xi, xj, xb = (idx_map[s_begin], idx_map[begin],
                              idx_map[end], idx_map[s_end])
        except KeyError:
            continue
        dih = _dihedral(P, xa, xi, xj, xb)
        built = _classify(abs(dih))
        want = "E" if desc == "STEREOE" else "Z"    # E<->trans(180), Z<->cis(0)
        if built == "half":
            out.append({"type": "ez_half_rotated", "atoms": [int(xi), int(xj)],
                        "bond": f"{sb}{xi}={se}{xj}", "dihedral": round(dih, 1),
                        "mode": "smiles", "declared": want,
                        "detail": f"declared {want} {sb}={se} built twisted to "
                                  f"{abs(dih):.0f} deg (destroyed)"})
        elif built != want:
            out.append({"type": "ez_swapped", "atoms": [int(xi), int(xj)],
                        "bond": f"{sb}{xi}={se}{xj}", "dihedral": round(dih, 1),
                        "mode": "smiles", "declared": want, "built": built,
                        "detail": f"E/Z SWAP on {sb}={se}: declared {want} "
                                  f"but built {built} (planar, dih {abs(dih):.0f} deg)"})
    return out


def ez_violations(syms, P, smiles: Optional[str] = None) -> List[dict]:
    """All E/Z flags: ref-free half-rotated C=N/N=N + SMILES-referenced swaps.
    Deterministic; ordered by first atom index."""
    P = np.asarray(P, dtype=float)
    out = _reffree_half_rotated(syms, P)
    if smiles:
        out += _smiles_swaps(syms, P, smiles)
    # de-duplicate identical (type, atoms)
    seen = set()
    uniq = []
    for r in out:
        key = (r["type"], tuple(sorted(r["atoms"])))
        if key in seen:
            continue
        seen.add(key)
        uniq.append(r)
    uniq.sort(key=lambda r: (min(r["atoms"]) if r["atoms"] else 0, r["type"]))
    return uniq


# ---- CLI -------------------------------------------------------------------
def _load_xyz(path):
    L = open(path).read().splitlines()
    n = int(L[0].split()[0])
    comment = L[1] if len(L) > 1 else ""
    syms, P = [], []
    for ln in L[2:2 + n]:
        p = ln.split()
        if len(p) >= 4:
            syms.append(p[0])
            P.append([float(p[1]), float(p[2]), float(p[3])])
    smi = None
    for tok in comment.replace(";", " ").split():
        if tok.startswith("smi="):
            smi = tok[4:]
    return syms, np.asarray(P, float), smi


def main() -> int:
    import glob
    args = sys.argv[1:]
    target = args[0] if args else "."
    smi_cli = args[1] if len(args) > 1 else None
    files = ([target] if target.endswith(".xyz")
             else sorted(glob.glob(os.path.join(target, "*.xyz"))))
    total = 0
    for f in files:
        try:
            syms, P, smi = _load_xyz(f)
        except Exception as e:
            print(f"{os.path.basename(f)}: PARSE-ERR {e}")
            continue
        smi = smi_cli or smi
        v = ez_violations(syms, P, smi)
        total += len(v)
        desc = ez_descriptors(syms, P)
        tag = f"{len(v)} flags" if v else "clean"
        print(f"{os.path.basename(f)}: {tag}  ({len(desc)} X=Y double bonds; "
              f"smiles={'yes' if smi else 'no'})")
        for r in v:
            print(f"    [{r['type']}] {r.get('bond')} {r['detail']}")
    print(f"TOTAL ez flags over {len(files)} files: {total}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
