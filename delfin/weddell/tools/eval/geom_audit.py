#!/usr/bin/env python3
"""geom_audit.py -- crystal-calibrated local-geometry audit of EVERY frame (29.10.2026).

Independent of the eye.  Chemistry comes from the SMILES graph (hybridisation, aromaticity, rings,
donors), never from the frame's own distance graph; every frame is mapped onto the SMILES graph on
its own (atom order may differ between frames and between versions).

Unit quantities (one value per atom / ring / bond / pair; class key = chemistry of the unit):
  pi  ring_oop      conjugated ring (all ring atoms sp2/aromatic): max |out-of-plane| of the ring atoms (A)
      chel_twist    bond between two conjugated rings that both carry a donor of the same metal:
                    torsion away from planarity, min(|t|, 180-|t|) (deg)
  mpl donor_oop     sp2 donor: angle of the M-D vector out of the donor's local plane (D + its
                    substituents; one-substituent donors: plane of D, X and X's substituents) (deg)
      ring_mdist    conjugated ring that contains a donor: distance of that metal from the ring plane (A)
  dang lp_misdir    angle between M-D and the ideal lone-pair direction (sp2 with 2 substituents:
                    -bisector; sp3 with 3 substituents: -sum of unit vectors) (deg)
      sp_donor      sp donor with one substituent (NCS-N, CN, CO): 180 - angle(M-D-X) (deg)
      mdx_1sub      sp2 donor with one substituent (C=O, N=): angle M-D-X, two-sided (deg)
  hyb sp2_sum       sp2 atom with three substituents (metal excluded): 360 - angle sum (deg)
      sp3_dev       sp3 atom with >= 3 substituents: max |angle - 109.47| (deg)
      sp_lin        sp atom with two substituents: 180 - angle (deg)
  con m_contact     heavy atom not bonded to a metal: d(M,X) / (rcov_M + rcov_X), low side
      nb_clash      heavy pair >= 4 bonds apart (metal bonds included): d / (vdW sum), low side
  bnd bond_len      SMILES bond (non-metal): d / (rcov sum), two-sided
      ml_len        SMILES metal-donor bond: d (A), two-sided
Thresholds: per quantity and class from the paired CRYSTAL FLOOR (the systems' own crystals), mod = p99
(p1), sev = p99.9 (p0.1) of the crystal unit values; fine class if >= MIN_N crystal units, else
coarse class, else the quantity overall.  A frame is defective in a category if any of its units
exceeds the sev threshold.

Modes:
  crystal  --pool P --out U_ccdc_.jsonl [--workers N]          unit values of every crystal
  table    --units U_ccdc_.jsonl --out T_ccdc_.json             thresholds + crystal false-alarm rates
  arm      --arm NAME --archive DIR --pool P --table T --out A_ccdc_.jsonl [--ids F] [--workers N]
"""
import argparse
import gzip
import hashlib
import json
import os
import signal
import sys
import time
from multiprocessing import Pool
from pathlib import Path

import networkx as nx
import numpy as np
from networkx.algorithms import isomorphism as iso
from rdkit import Chem, RDLogger

RDLogger.DisableLog("rdApp.*")
# The audit needs the probe library's SMILES-graph helpers (rw_probe: rw_smiles_graph, rw_frames,
# rw_ligands, rw_metal_map, rw_rcov, rw_vdw, rw_wl_classes, rw_crystal_path, F).  The probe ships
# next to this script; WEDDELL_PROBE_DIR only overrides it with another rw_probe (parity checks
# against an external copy).
_rw_dir = os.environ.get("WEDDELL_PROBE_DIR")
if _rw_dir:
    sys.path.insert(0, _rw_dir)
    import rw_probe as RW  # noqa: E402
else:
    from delfin.weddell.tools.eval import rw_probe as RW  # noqa: E402

F = RW.F
# Private held-out lists are inputs, not code: give them as comma-separated file paths.
_excl = os.environ.get("WEDDELL_EXCLUDE_IDS", "")
EXCL = [Path(p) for p in _excl.split(",") if p.strip()]
MIN_N = 300
CAT = {"ring_oop": "pi", "chel_twist": "pi", "donor_oop": "mpl", "ring_mdist": "mpl", "lp_misdir": "dang",
       "sp_donor": "dang", "mdx_1sub": "dang", "sp2_sum": "hyb", "sp3_dev": "hyb", "sp_lin": "hyb",
       "m_contact": "con", "nb_clash": "con", "bond_len": "bnd", "ml_len": "bnd"}
LOW = {"m_contact", "nb_clash"}            # small = bad
TWO = {"mdx_1sub", "bond_len", "ml_len"}  # both sides


def ga_root(rid):
    return rid[:6]


def ga_excluded_roots():
    out = set()
    for p in EXCL:
        if p.exists():
            for ln in open(p):
                ln = ln.strip()
                if ln and not ln.startswith("#"):
                    out.add(ga_root(ln.replace(";", "|").split("|")[0].split()[0]))
    return out


# ------------------------------------------------------------------------------------ SMILES chemistry
def ga_chem(smi):
    """Per SMILES atom: hyb ('sp','sp2','sp3','x'), aromatic, conjugated-N/O flag, ring info; donors per metal."""
    sg = RW.rw_smiles_graph(smi)
    if sg is None:
        return None
    m = Chem.MolFromSmiles(smi, sanitize=False)
    rw = Chem.RWMol(m)
    met = sg["met"]
    for b in list(m.GetBonds()):
        i, j = b.GetBeginAtomIdx(), b.GetEndAtomIdx()
        if met[i] != met[j]:
            d = j if met[i] else i
            rw.RemoveBond(i, j)
            a = rw.GetAtomWithIdx(d)
            a.SetFormalCharge(a.GetFormalCharge() - 1)
            a.SetNoImplicit(True)
            a.SetNumExplicitHs(sg["nh"][d])
    for a in rw.GetAtoms():
        if not met[a.GetIdx()]:
            a.SetNoImplicit(True)
            a.SetNumExplicitHs(sg["nh"][a.GetIdx()])
    mol = rw.GetMol()
    ok = True
    try:
        Chem.SanitizeMol(mol)
    except Exception:
        ok = False
        mol = rw.GetMol()
        try:
            Chem.SanitizeMol(mol, Chem.SANITIZE_ALL ^ Chem.SANITIZE_PROPERTIES ^ Chem.SANITIZE_KEKULIZE,
                             catchErrors=True)
        except Exception:
            pass
    n = mol.GetNumAtoms()
    hyb, arom = [], []
    HY = Chem.rdchem.HybridizationType
    for a in mol.GetAtoms():
        i = a.GetIdx()
        arom.append(bool(a.GetIsAromatic()))
        if met[i] or sg["el"][i] == "H":
            hyb.append("x")
            continue
        orders = [b.GetBondTypeAsDouble() for b in a.GetBonds()]
        if ok:
            h = a.GetHybridization()
            h = "sp" if h == HY.SP else "sp2" if h == HY.SP2 else "sp3" if h == HY.SP3 else "x"
        else:
            if any(o == 3 for o in orders) or sum(o == 2 for o in orders) >= 2:
                h = "sp"
            elif any(o in (1.5, 2) for o in orders) or a.GetIsAromatic():
                h = "sp2"
            else:
                h = "sp3"
        hyb.append(h)
    multi = [any(b.GetBondTypeAsDouble() > 1.0 or b.GetIsAromatic() for b in a.GetBonds()) for a in mol.GetAtoms()]
    conjx = [hyb[i] == "sp2" and not multi[i] and sg["el"][i] in ("N", "O", "S", "P") for i in range(n)]
    ri = mol.GetRingInfo()
    rings = [tuple(r) for r in ri.AtomRings()] if ri.NumRings() or True else []
    minring = [0] * n
    for r in rings:
        for i in r:
            minring[i] = len(r) if minring[i] == 0 else min(minring[i], len(r))
    conj_rings = [r for r in rings if len(r) <= 8 and all(hyb[i] == "sp2" or arom[i] for i in r)]
    order = {}
    for b in mol.GetBonds():
        i, j = b.GetBeginAtomIdx(), b.GetEndAtomIdx()
        order[(min(i, j), max(i, j))] = 1.5 if b.GetIsAromatic() else b.GetBondTypeAsDouble()
    # full graph (organic + metal bonds) for chelate rings and topological distances
    G = nx.Graph()
    for i, e in enumerate(sg["el"]):
        if e != "H":
            G.add_node(i)
    for i, j, mb, _ in sg["bonds"]:
        if i in G and j in G:
            G.add_edge(i, j)
    donors = {}
    for i, j, mb, _ in sg["bonds"]:
        if mb and sg["el"][i] != "H" and sg["el"][j] != "H":
            for mm, d in ((i, j), (j, i)):
                if met[mm] and not met[d]:
                    donors.setdefault(mm, set()).add(d)
    # smallest chelate ring through each (metal, donor): shortest path donor -> another donor of that
    # metal inside the organic graph, + 2 (metal and the closing bond)
    Go = G.subgraph([i for i in G if not met[i]])
    chel = {}
    for mm, ds in donors.items():
        for d in ds:
            best = 0
            for d2 in ds:
                if d2 == d:
                    continue
                try:
                    L = nx.shortest_path_length(Go, d, d2)
                except Exception:
                    continue
                cand = L + 2
                best = cand if best == 0 else min(best, cand)
            chel[(mm, d)] = best
    return {"sg": sg, "hyb": hyb, "arom": arom, "conjx": conjx, "rings": rings, "minring": minring,
            "conj_rings": conj_rings, "order": order, "G": G, "donors": donors, "chel": chel, "sanit": ok}


# ------------------------------------------------------------------------------------ mapping
class GaTimeout(Exception):
    pass


def ga_alarm(*_):
    raise GaTimeout()


def ga_hparents(el, X):
    n = len(el)
    nm = [i for i in range(n) if el[i] != "H" and not F.is_metal_symbol(el[i])]
    mets = [i for i in range(n) if F.is_metal_symbol(el[i])]
    hp = {}
    if not nm:
        return hp
    Xn = X[nm]
    for h in range(n):
        if el[h] != "H":
            continue
        d = np.linalg.norm(Xn - X[h], axis=1)
        k = int(np.argmin(d))
        if d[k] > 1.6 and mets and min(np.linalg.norm(X[mm] - X[h]) for mm in mets) < d[k]:
            continue
        hp[h] = nm[k]
    return hp


def ga_gs(sg):
    Gs = nx.Graph()
    for i, e in enumerate(sg["el"]):
        if e != "H" and not sg["met"][i]:
            Gs.add_node(i, lab=(e, sg["nh"][i]))
    for i, j, mb, _ in sg["bonds"]:
        if not mb and i in Gs and j in Gs:
            Gs.add_edge(i, j)
    return Gs


def ga_map_frame(Gs, el, X, prev):
    """SMILES non-metal heavy index -> xyz index for one frame. prev mapping reused if all its bonds hold."""
    n = len(el)
    nm = [i for i in range(n) if el[i] != "H" and not F.is_metal_symbol(el[i])]
    if sorted(Gs.nodes[s]["lab"][0] for s in Gs) != sorted(el[i] for i in nm):
        return None, "comp"
    r = np.array([RW.rw_rcov(e) for e in el])
    D = np.linalg.norm(X[:, None] - X[None], axis=2)
    lim = r[:, None] + r[None]
    if prev is not None:
        if all(D[prev[a], prev[b]] < 1.30 * lim[prev[a], prev[b]] for a, b in Gs.edges()):
            return prev, "reuse"
    hp = ga_hparents(el, X)
    nhx = {i: 0 for i in nm}
    for h, p in hp.items():
        nhx[p] += 1
    lab_ok = sorted(nx.get_node_attributes(Gs, "lab").values()) == sorted((el[i], nhx[i]) for i in nm)
    nmatch = (lambda a, b: a["lab"] == b["lab"]) if lab_ok else (lambda a, b: a["lab"][0] == b["lab"][0])
    for mode, fac in (("iso", 1.20), ("mono", 1.30)):
        Gx = nx.Graph()
        for i in nm:
            Gx.add_node(i, lab=(el[i], nhx[i]))
        sub = D[np.ix_(nm, nm)] < fac * lim[np.ix_(nm, nm)]
        for a in range(len(nm)):
            for b in range(a + 1, len(nm)):
                if sub[a, b]:
                    Gx.add_edge(nm[a], nm[b])
        GM = iso.GraphMatcher(Gx, Gs, node_match=nmatch)
        signal.signal(signal.SIGALRM, ga_alarm)
        signal.alarm(10)
        try:
            okm = GM.is_isomorphic() if mode == "iso" else GM.subgraph_is_monomorphic()
            mp = {v: k for k, v in GM.mapping.items()} if okm else None
        except GaTimeout:
            mp = None
        finally:
            signal.alarm(0)
        if mp is not None:
            return mp, mode
    return None, "graph"


# ------------------------------------------------------------------------------------ geometry
def ga_ang(u, v):
    nu, nv = np.linalg.norm(u), np.linalg.norm(v)
    if nu < 1e-6 or nv < 1e-6:
        return None
    return float(np.degrees(np.arccos(np.clip(u @ v / nu / nv, -1, 1))))


def ga_plane(P):
    c = P.mean(axis=0)
    _, _, vt = np.linalg.svd(P - c)
    return c, vt[2]


def ga_dihedral(p0, p1, p2, p3):
    b0, b1, b2 = p0 - p1, p2 - p1, p3 - p2
    b1n = b1 / (np.linalg.norm(b1) + 1e-12)
    v = b0 - (b0 @ b1n) * b1n
    w = b2 - (b2 @ b1n) * b1n
    return float(np.degrees(np.arctan2(np.cross(b1n, v) @ w, v @ w)))


def ga_units(ch, el, X, mp, mm, hp, cls):
    """List of (quantity, fine class, coarse class, value, where) for one mapped frame."""
    sg = ch["sg"]
    hyb, arom, conjx = ch["hyb"], ch["arom"], ch["conjx"]
    out = []
    pos = {s: X[x] for s, x in mp.items()}
    for s, x in mm.items():
        pos[s] = X[x]
    # substituents (non-metal heavy SMILES neighbours + this frame's H on the mapped atom)
    Hof = {}
    inv = {x: s for s, x in mp.items()}
    for h, p in hp.items():
        if p in inv:
            Hof.setdefault(inv[p], []).append(X[h])
    nbr = {s: [t for t in ch["G"].neighbors(s) if not sg["met"][t]] for s in mp}
    subs = {s: [pos[t] for t in nbr[s]] + Hof.get(s, []) for s in mp}
    nh_ok = {s: len(Hof.get(s, [])) == sg["nh"][s] for s in mp}
    # frame donors: per (metal, WL class) the k nearest atoms of that class (automorphism-invariant)
    fdon = {}
    for m, ds in ch["donors"].items():
        if m not in mm:
            continue
        want = {}
        for d in ds:
            want.setdefault(cls.get(d), []).append(d)
        got = []
        for c, lst in want.items():
            pool = [s for s in mp if cls.get(s) == c]
            pool.sort(key=lambda s: np.linalg.norm(pos[s] - pos[m]))
            got += pool[:len(lst)]
        fdon[m] = got
    # map frame donor back to the SMILES donor of the same class for chelate-ring sizes
    chelsz = {}
    for m, got in fdon.items():
        for s in got:
            cands = [d for d in ch["donors"][m] if cls.get(d) == cls.get(s)]
            chelsz[(m, s)] = min(ch["chel"].get((m, d), 0) for d in cands) if cands else 0
    # ---- pi: conjugated rings
    donor_rings = []
    for r in ch["conj_rings"]:
        P = np.array([pos[i] for i in r])
        c, nv = ga_plane(P)
        dev = np.abs((P - c) @ nv)
        ar = all(arom[i] for i in r)
        out.append(("ring_oop", f"{len(r)}{'a' if ar else 'c'}", f"{len(r)}", float(dev.max()),
                    f"ring{r[0]}"))
        for m, got in fdon.items():
            ds = [s for s in got if s in r]
            if ds:
                donor_rings.append((m, r))
                out.append(("ring_mdist", f"{len(r)}{'a' if ar else 'c'}-{sg['el'][ds[0]]}", f"{len(r)}",
                            float(abs((pos[m] - c) @ nv)), f"{sg['el'][m]}{m}-ring{r[0]}"))
    # chelating biaryl torsions
    ringof = {}
    for k, r in enumerate(ch["conj_rings"]):
        for i in r:
            ringof.setdefault(i, set()).add(k)
    seen = set()
    for m, r1 in donor_rings:
        for m2, r2 in donor_rings:
            if m2 != m or r1 == r2:
                continue
            for a in r1:
                for b in nbr.get(a, []):
                    if b in r2 and a not in r2 and b not in r1:
                        key = (min(a, b), max(a, b))
                        if key in seen:
                            continue
                        seen.add(key)
                        pa = [t for t in nbr[a] if t in r1][0]
                        pb = [t for t in nbr[b] if t in r2][0]
                        t = ga_dihedral(pos[pa], pos[a], pos[b], pos[pb])
                        out.append(("chel_twist", "biaryl", "biaryl", min(abs(t), 180 - abs(t)), f"{a}-{b}"))
    # ---- donors
    for m, got in fdon.items():
        me = sg["el"][m]
        for d in got:
            de = sg["el"][d]
            v = pos[m] - pos[d]
            S = subs[d]
            csz = chelsz.get((m, d), 0)
            cz = "mono" if csz == 0 else str(min(csz, 8))
            h = hyb[d]
            if len(S) == 1 and len(nbr[d]) == 1 and hyb[nbr[d][0]] == "sp":
                h = "sp"          # cumulated / triple neighbour: NCS-N, CN, N3 -> linear donor
            ar = "a" if arom[d] else ""
            out.append(("ml_len", f"{me}-{de}{h}", f"{me}-{de}", float(np.linalg.norm(v)), f"{me}{m}-{de}{d}"))
            if not nh_ok[d]:
                continue
            if h == "sp2" and len(S) == 2:
                c, nv = ga_plane(np.array([pos[d]] + S))
                oop = 90 - ga_ang(v, nv) if ga_ang(v, nv) is not None else None
                if oop is not None:
                    out.append(("donor_oop", f"{de}{ar}2-{cz}", f"{de}2", abs(oop), f"{me}{m}-{de}{d}"))
                u = [(p - pos[d]) / np.linalg.norm(p - pos[d]) for p in S]
                lp = -(u[0] + u[1])
                a = ga_ang(v, lp)
                if a is not None:
                    out.append(("lp_misdir", f"{de}{ar}sp2-{cz}", f"{de}sp2", a, f"{me}{m}-{de}{d}"))
            elif h == "sp2" and len(S) == 1:
                x = nbr[d][0] if nbr[d] else None
                if x is not None:
                    a = ga_ang(v, pos[x] - pos[d])
                    if a is not None:
                        out.append(("mdx_1sub", f"{de}={sg['el'][x]}-{cz}", f"{de}1", a, f"{me}{m}-{de}{d}-{sg['el'][x]}{x}"))
                    Sx = subs[x]
                    if len(Sx) == 3:
                        c, nv = ga_plane(np.array(Sx + [pos[x]]))
                        aa = ga_ang(v, nv)
                        if aa is not None:
                            out.append(("donor_oop", f"{de}1-{cz}", f"{de}1", abs(90 - aa), f"{me}{m}-{de}{d}"))
            elif h == "sp3" and len(S) == 3:
                u = [(p - pos[d]) / np.linalg.norm(p - pos[d]) for p in S]
                a = ga_ang(v, -(u[0] + u[1] + u[2]))
                if a is not None:
                    out.append(("lp_misdir", f"{de}sp3-{cz}", f"{de}sp3", a, f"{me}{m}-{de}{d}"))
            elif h == "sp" and len(S) == 1:
                a = ga_ang(v, S[0] - pos[d])
                if a is not None:
                    out.append(("sp_donor", f"{de}sp-{cz}", f"{de}sp", 180 - a, f"{me}{m}-{de}{d}"))
    # ---- hybridisation (metal excluded)
    for s in mp:
        if not nh_ok[s]:
            continue
        S = subs[s]
        e, h = sg["el"][s], hyb[s]
        if h == "sp2" and len(S) == 3:
            u = [p - pos[s] for p in S]
            tot = sum(ga_ang(u[a], u[b]) or 0 for a, b in ((0, 1), (0, 2), (1, 2)))
            kind = "a" if arom[s] else ("j" if conjx[s] else "d")
            out.append(("sp2_sum", f"{e}{kind}", e, 360 - tot, f"{e}{s}"))
        elif h == "sp3" and len(S) >= 3:
            u = [p - pos[s] for p in S]
            dv = max(abs((ga_ang(u[a], u[b]) or 109.47) - 109.47) for a in range(len(u)) for b in range(a + 1, len(u)))
            rr = ch["minring"][s]
            rk = "0" if rr == 0 else str(min(rr, 7))
            out.append(("sp3_dev", f"{e}r{rk}n{len(S)}", f"{e}r{rk}", dv, f"{e}{s}"))
        elif h == "sp" and len(S) == 2:
            a = ga_ang(S[0] - pos[s], S[1] - pos[s])
            if a is not None:
                out.append(("sp_lin", e, "sp", 180 - a, f"{e}{s}"))
    # ---- bonds
    for (i, j), o in ch["order"].items():
        if i in pos and j in pos and not sg["met"][i] and not sg["met"][j] and sg["el"][i] != "H" and sg["el"][j] != "H":
            a, b = sorted((sg["el"][i], sg["el"][j]))
            d = np.linalg.norm(pos[i] - pos[j])
            out.append(("bond_len", f"{a}{b}{o:g}", f"{a}{b}", float(d / (RW.rw_rcov(a) + RW.rw_rcov(b))), f"{a}{i}-{b}{j}"))
    # ---- contacts
    sp = ch["sp"]
    heavy = [s for s in pos if sg["el"][s] != "H"]
    for m in mm:
        don = set(fdon.get(m, [])) | set(ch["donors"].get(m, set()))
        for s in mp:
            if s in don:
                continue
            t = sp.get(m, {}).get(s, 9)
            tk = str(min(t, 4))
            e = sg["el"][s]
            ek = e if e in ("C", "N", "O") else "X"
            d = np.linalg.norm(pos[s] - pos[m])
            out.append(("m_contact", f"t{tk}{ek}", f"t{tk}", float(d / (RW.rw_rcov(sg["el"][m]) + RW.rw_rcov(e))),
                        f"{sg['el'][m]}{m}..{e}{s}"))
    hs = [s for s in heavy if not sg["met"][s]]
    if len(hs) > 1:
        P = np.array([pos[s] for s in hs])
        D = np.linalg.norm(P[:, None] - P[None], axis=2)
        vd = np.array([RW.rw_vdw(sg["el"][s]) for s in hs])
        R = D / (vd[:, None] + vd[None])
        lig = ch["lig"]
        for a in range(len(hs)):
            for b in range(a + 1, len(hs)):
                if R[a, b] > 0.85:
                    continue
                sa, sb = hs[a], hs[b]
                t = sp.get(sa, {}).get(sb, 99)
                if t < 4:
                    continue
                kind = "intra" if lig.get(sa) == lig.get(sb) else "inter"
                out.append(("nb_clash", f"{kind}{'4' if t == 4 else '5'}", kind, float(R[a, b]),
                            f"{sg['el'][sa]}{sa}..{sg['el'][sb]}{sb}"))
    return out


def ga_frame_count_units(units):
    """nb_clash is recorded only for pairs < 0.85 x vdW; the per-frame minimum suffices for thresholds."""
    return units


def ga_prepare(smi):
    ch = ga_chem(smi)
    if ch is None:
        return None
    ch["sp"] = dict(nx.all_pairs_shortest_path_length(ch["G"], cutoff=4))
    lig, _ = RW.rw_ligands(ch["sg"])
    ch["lig"] = lig
    ch["Gs"] = ga_gs(ch["sg"])
    ch["cls"] = RW.rw_wl_classes(ch["sg"])
    return ch


def ga_eval_frame(ch, el, X, prev):
    mp, how = ga_map_frame(ch["Gs"], el, X, prev)
    if mp is None:
        return None, how, None, None
    mm = RW.rw_metal_map(ch["sg"], mp, el, [X])
    if mm is None:
        return mp, "metal", None, None
    hp = ga_hparents(el, X)
    return mp, how, ga_units(ch, el, X, mp, mm, hp, ch["cls"]), mm


# ------------------------------------------------------------------------------------ crystal mode
def ga_crystal_job(item):
    rid, smi = item
    res = {"rid": rid}
    try:
        p = RW.rw_crystal_path(rid)
        if p is None:
            res["st"] = "no_crystal"
            return res
        ch = ga_prepare(smi)
        if ch is None:
            res["st"] = "smiles"
            return res
        fr = RW.rw_frames(p)
        _, el, X = fr[0]
        mp, how, units, _ = ga_eval_frame(ch, el, X, None)
        res["st"] = how
        res["sanit"] = ch["sanit"]
        if units is not None:
            res["u"] = [[q, c, cc, round(v, 4)] for q, c, cc, v, _ in units]
    except Exception as e:
        res["st"] = "err:" + type(e).__name__
    return res


def ga_load_pool(p, excl):
    out = []
    for ln in open(p):
        ln = ln.strip()
        if "|" in ln:
            r, s = ln.split("|", 1)
            if ga_root(r) not in excl:
                out.append((r, s))
    return out


def ga_mode_crystal(a):
    excl = ga_excluded_roots()
    items = ga_load_pool(a.pool, excl)
    if a.limit:
        items = items[:a.limit]
    with Pool(a.workers) as P, gzip.open(a.out, "wt") as fh:
        for k, r in enumerate(P.imap_unordered(ga_crystal_job, items, chunksize=4)):
            fh.write(json.dumps(r) + "\n")
            if k % 500 == 0:
                print(k, time.strftime("%H:%M:%S"), flush=True)


# ------------------------------------------------------------------------------------ table mode
def ga_split(rid):
    return int(hashlib.md5(ga_root(rid).encode()).hexdigest(), 16) % 2


LEVELS = (99.9, 99.95, 99.98, 99.99)   # sev percentile is the first level whose crystal frame-FAR <= FAR_MAX
FAR_MAX = 0.01


def ga_thresholds(vals_by):
    out = {}
    for k, v in vals_by.items():
        v = np.asarray(v)
        out[k] = {"n": len(v), "med": float(np.median(v)), "lo1": float(np.percentile(v, 1)),
                  "hi1": float(np.percentile(v, 99)),
                  "lo": {str(L): float(np.percentile(v, 100 - L)) for L in LEVELS},
                  "hi": {str(L): float(np.percentile(v, L)) for L in LEVELS}}
    return out


def ga_build(recs, level=None):
    fine, coarse, overall = {}, {}, {}
    for r in recs:
        for q, c, cc, v in r.get("u", []):
            fine.setdefault(f"{q}|{c}", []).append(v)
            coarse.setdefault(f"{q}|{cc}", []).append(v)
            overall.setdefault(q, []).append(v)
    T = {"fine": {k: t for k, t in ga_thresholds(fine).items() if t["n"] >= MIN_N},
         "coarse": {k: t for k, t in ga_thresholds(coarse).items() if t["n"] >= MIN_N},
         "all": ga_thresholds(overall), "level": level or {q: str(LEVELS[0]) for q in CAT}}
    return T


def ga_lookup(T, q, c, cc):
    return T["fine"].get(f"{q}|{c}") or T["coarse"].get(f"{q}|{cc}") or T["all"].get(q)


def ga_excess(T, q, c, cc, v):
    """Exceedance e: 0 at the crystal median, 1 at p99 (p1); tier 1 beyond p99 (p1), 2 beyond the sev level."""
    t = ga_lookup(T, q, c, cc)
    if t is None:
        return 0.0, 0
    L = T["level"][q]
    med, lo_m, hi_m, lo_s, hi_s = t["med"], t["lo1"], t["hi1"], t["lo"][L], t["hi"][L]
    up = q not in LOW and (q not in TWO or v >= med)
    if up:
        e = (v - med) / max(hi_m - med, 1e-6)
        tier = 2 if v > hi_s else 1 if v > hi_m else 0
    else:
        e = (med - v) / max(med - lo_m, 1e-6)
        tier = 2 if v < lo_s else 1 if v < lo_m else 0
    return max(e, 0.0), tier


def ga_far(T, recs):
    """Frame-level false-alarm rate on crystals: share of mapped crystals with >= 1 sev unit."""
    n, hit, hitc, anyc = 0, {}, {}, 0
    for r in recs:
        if "u" not in r:
            continue
        n += 1
        qs, cs = set(), set()
        for q, c, cc, v in r["u"]:
            if ga_excess(T, q, c, cc, v)[1] == 2:
                qs.add(q)
                cs.add(CAT[q])
        for q in qs:
            hit[q] = hit.get(q, 0) + 1
        for c in cs:
            hitc[c] = hitc.get(c, 0) + 1
        anyc += bool(cs)
    return (n, {q: hit.get(q, 0) / max(n, 1) for q in CAT},
            {c: hitc.get(c, 0) / max(n, 1) for c in sorted(set(CAT.values()))}, anyc / max(n, 1))


def ga_choose_levels(recs):
    """Per quantity the lowest sev level whose in-sample crystal frame-FAR <= FAR_MAX (data-driven)."""
    T = ga_build(recs)
    level = {}
    for q in CAT:
        level[q] = str(LEVELS[-1])
        for L in LEVELS:
            T["level"] = {qq: str(L) for qq in CAT}
            if ga_far(T, recs)[1][q] <= FAR_MAX:
                level[q] = str(L)
                break
    return level


def ga_mode_table(a):
    recs = [json.loads(l) for l in gzip.open(a.units, "rt")]
    level = ga_choose_levels(recs)
    T = ga_build(recs, level)
    n, fq, fc, fany = ga_far(T, recs)
    halves = [[r for r in recs if ga_split(r["rid"]) == h] for h in (0, 1)]
    cv = []
    for h in (0, 1):
        Th = ga_build(halves[h], ga_choose_levels(halves[h]))
        cv.append(ga_far(Th, halves[1 - h]))
    st = {}
    for r in recs:
        st[r.get("st")] = st.get(r.get("st"), 0) + 1
    T["meta"] = {"n_crystals": len(recs), "mapped": n, "status": st, "min_n": MIN_N, "level": level,
                 "far_in": {"q": fq, "cat": fc, "any": fany},
                 "far_cv": {"q": {q: (cv[0][1][q] + cv[1][1][q]) / 2 for q in CAT},
                            "cat": {c: (cv[0][2][c] + cv[1][2][c]) / 2 for c in fc},
                            "any": (cv[0][3] + cv[1][3]) / 2},
                 "n_classes": {"fine": len(T["fine"]), "coarse": len(T["coarse"])}}
    json.dump(T, open(a.out, "w"), indent=0)
    print(json.dumps(T["meta"], indent=1))


# ------------------------------------------------------------------------------------ arm mode
_T = None




def ga_init(tp):
    global _T
    _T = json.load(open(tp))


def ga_kabsch(P, Q):
    P = P - P.mean(axis=0)
    Q = Q - Q.mean(axis=0)
    U, S, Vt = np.linalg.svd(P.T @ Q)
    d = np.sign(np.linalg.det(U @ Vt))
    S[-1] *= d
    e = max((P ** 2).sum() + (Q ** 2).sum() - 2 * S.sum(), 0.0)
    return float(np.sqrt(e / len(P)))


def ga_family(lab):
    s = lab.lower()
    if "chelate" in s:
        return "fffree_chelate"
    if s.startswith("mer") or s.startswith("fac"):
        return "legacy_merfac"
    if "conf" in s:
        return "legacy_conf"
    if "pucker" in s:
        return "legacy_pucker"
    if not s:
        return "nolabel"
    return "legacy_other"


def ga_arm_job(item):
    rid, smi, path = item
    res = {"rid": rid}
    t0 = time.time()
    try:
        ch = ga_prepare(smi)
        if ch is None:
            res["st"] = "smiles"
            return res
        frames = RW.rw_frames(path)
        res["nf"] = len(frames)
        # crystal: mapped heavy coordinates (SMILES order) + per-class sorted M-D for K2
        cry = None
        cp = RW.rw_crystal_path(rid)
        if cp is not None:
            try:
                _, cel, cX = RW.rw_frames(cp)[0]
                cmp_, _, cu, cmm = ga_eval_frame(ch, cel, cX, None)
                if cmp_ is not None and cmm is not None:
                    cry = {s: cX[x] for s, x in cmp_.items()}
                    for s, x in cmm.items():
                        cry[s] = cX[x]
            except Exception:
                cry = None
        autos = None
        prev = None
        out = []
        coords = []
        for k, (hdr, el, X) in enumerate(frames):
            lab = hdr.split(None, 2)[2] if len(hdr.split()) > 2 else ""
            fr = {"k": k, "lab": lab[:40], "fam": ga_family(lab)}
            if time.time() - t0 > 900:
                fr["st"] = "budget"
                out.append(fr)
                coords.append(None)
                continue
            mp, how, units, mm = ga_eval_frame(ch, el, X, prev)
            fr["st"] = how
            if mp is not None:
                prev = mp
            if units is None:
                out.append(fr)
                coords.append(None)
                continue
            pos = {s: X[x] for s, x in mp.items()}
            for s, x in mm.items():
                pos[s] = X[x]
            coords.append(pos)
            cats = {}
            worst = {}
            score = 0.0
            soft = 0.0
            for q, c, cc, v, wh in units:
                e, tier = ga_excess(_T, q, c, cc, v)
                score += max(e - 1.0, 0.0) ** 2
                soft += e * e
                g = CAT[q]
                if tier == 2:
                    cats[g] = cats.get(g, 0) + 1
                if tier and (q not in worst or e > worst[q][0]):
                    worst[q] = (round(e, 2), round(v, 3), wh, tier)
            fr["sev"] = cats
            fr["worst"] = worst
            fr["score"] = round(score + 0.001 * soft, 4)
            if cry is not None:
                ks = [s for s in pos if s in cry and not ch["sg"]["met"][s]]
                # K2: per (metal, WL class) sorted M-D vs crystal
                dev = []
                for m, ds in ch["donors"].items():
                    if m not in pos or m not in cry:
                        continue
                    byc = {}
                    for d in ds:
                        byc.setdefault(ch["cls"].get(d), 0)
                        byc[ch["cls"].get(d)] += 1
                    for c, kk in byc.items():
                        mem = [s for s in ks if ch["cls"].get(s) == c]
                        a1 = sorted(np.linalg.norm(pos[s] - pos[m]) for s in mem)[:kk]
                        a2 = sorted(np.linalg.norm(cry[s] - cry[m]) for s in mem)[:kk]
                        dev += [abs(x - y) for x, y in zip(a1, a2)]
                fr["k2"] = round(max(dev), 3) if dev else None
                if autos is None:
                    autos = []
                    GM = iso.GraphMatcher(ch["Gs"], ch["Gs"], node_match=lambda a, b: a["lab"] == b["lab"])
                    for n_a, au in enumerate(GM.isomorphisms_iter()):
                        autos.append(au)
                        if n_a >= 63:
                            break
                Ms = [s for s in pos if ch["sg"]["met"][s] and s in cry]
                best = None
                for au in autos:
                    P = np.array([pos[s] for s in ks] + [pos[s] for s in Ms])
                    Q = np.array([cry[au[s]] for s in ks] + [cry[s] for s in Ms])
                    r = ga_kabsch(P, Q)
                    best = r if best is None or r < best else best
                fr["rmsd"] = round(best, 3) if best is not None else None
            out.append(fr)
        # near-duplicates: heavy-atom RMSD (no reflection) between frames under their own mappings
        dup = [None] * len(frames)
        for i in range(len(coords)):
            if coords[i] is None:
                continue
            for j in range(i):
                if coords[j] is None or dup[j] is not None:
                    continue
                ks = [s for s in coords[i] if s in coords[j]]
                if ks and ga_kabsch(np.array([coords[i][s] for s in ks]), np.array([coords[j][s] for s in ks])) < 0.10:
                    dup[i] = j
                    break
        for fr, d in zip(out, dup):
            fr["dup_of"] = d
        res["frames"] = out
        res["st"] = "ok"
        res["cry"] = cry is not None
    except Exception as e:
        res["st"] = "err:" + type(e).__name__ + ":" + str(e)[:80]
    res["t"] = round(time.time() - t0, 1)
    return res


def ga_mode_arm(a):
    excl = ga_excluded_roots()
    items = ga_load_pool(a.pool, excl)
    ids = set(open(a.ids).read().split()) if a.ids else None
    arch = Path(a.archive)
    jobs = []
    for r, s in items:
        if ids is not None and r not in ids:
            continue
        p = arch / f"{r}.xyz"
        if p.exists() and p.stat().st_size > 0:
            jobs.append((r, s, str(p)))
    if a.limit:
        jobs = jobs[:a.limit]
    print(a.arm, len(jobs), "systems", flush=True)
    with Pool(a.workers, initializer=ga_init, initargs=(a.table,)) as P, open(a.out, "w") as fh:
        for k, r in enumerate(P.imap_unordered(ga_arm_job, jobs, chunksize=2)):
            r["arm"] = a.arm
            fh.write(json.dumps(r) + "\n")
            if k % 250 == 0:
                print(a.arm, k, time.strftime("%H:%M:%S"), flush=True)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("mode", choices=["crystal", "table", "arm", "one"])
    ap.add_argument("--pool", default=os.environ.get("WEDDELL_POOL_FILE"))
    ap.add_argument("--out")
    ap.add_argument("--units")
    ap.add_argument("--table")
    ap.add_argument("--arm")
    ap.add_argument("--archive")
    ap.add_argument("--ids")
    ap.add_argument("--rid")
    ap.add_argument("--workers", type=int, default=8)
    ap.add_argument("--limit", type=int, default=0)
    a = ap.parse_args()
    if a.mode == "crystal":
        ga_mode_crystal(a)
    elif a.mode == "table":
        ga_mode_table(a)
    elif a.mode == "arm":
        ga_mode_arm(a)
    else:
        ga_init(a.table)
        smi = dict(ga_load_pool(a.pool, set()))[a.rid]
        r = ga_arm_job((a.rid, smi, str(Path(a.archive) / f"{a.rid}.xyz")))
        for fr in r.get("frames", []):
            print(fr["k"], fr["lab"][:26], fr["st"], "score", fr.get("score"), "k2", fr.get("k2"), "rmsd",
                  fr.get("rmsd"), "dup", fr.get("dup_of"), "sev", fr.get("sev"))
            for q, w in sorted(fr.get("worst", {}).items()):
                if w[3] == 2:
                    print("     ", q, w)


if __name__ == "__main__":
    main()
