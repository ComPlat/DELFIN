#!/usr/bin/env python3
"""inject_lib.py -- deterministic defect injection into crystal structures (referee point M4).

A crystal (cleaned xyz) is put into SMILES (build) atom order with the crystal-floor graph map
(weddell/tools/paired_floor.py _graph_map_order, read-only import), and one defect of one class
is injected per copy.  Hydrogens ride rigidly with their parent heavy atom (nearest heavy
non-metal atom in the crystal); no other atom moves.  Every random choice is seeded by
md5('inject-2026-11-24|' + refcode + '|' + class).  The same site is used for all magnitudes of
a class (paired magnitude series).  All function names carry the prefix dj_ (defect injection).

Classes (frozen definitions in PLAN.md):
  c1 clash     torsion about a rotatable single bridge bond until a heavy atom of the rotated
               branch meets a heavy atom of another fragment at f x (vdW sum), f = .80/.70/.60
  c2 stretch   one heavy-heavy ligand bond (bridge, metal-free side moved rigidly) +.30/+.60/+1.00 A
  c3 short     the same kind of bond compressed -.15/-.25/-.35 A
  c4 pyr       sp2 C/N with three neighbours displaced .15/.30/.50 A along the normal of its
               neighbour plane
  c5 angle     a bond angle at a ligand sp2/sp3 centre bent by 10/20/35 deg (branch rotated
               rigidly about the centre, in the plane of the angle)
  c6 isomer    two inequivalent monodentate ligands exchange donor positions (rigid rotation of
               each ligand about the metal), only when the cis/trans donor-pair signature changes
  c7 poly      OC-6: one closed face rotated 20/40/60 deg (60 = trigonal prism); SP-4 / T-4: one
               closed donor pair twisted 30/60/90 deg about its bisector
  c8 ml        one M-L distance changed by +-.05/.10/.20/.40 A, the ligand moved rigidly
  c0 control   untouched copy; c0 rigid = whole molecule rotated + translated (negative control)
"""
import hashlib
import math
import os
import random
import sys
from itertools import combinations

import numpy as np

_W = os.path.expanduser("~/agent_workspace/MANTA2/weddell")
sys.path.insert(0, os.path.join(_W, "tools"))
import paired_floor as PF  # noqa: E402  (inserts DELFIN + weddell/detectors on sys.path)

PF._init()
import find_isomer_coverage as IC  # noqa: E402
import networkx as nx  # noqa: E402
from rdkit import Chem, RDLogger  # noqa: E402

RDLogger.DisableLog("rdApp.*")
PT = Chem.GetPeriodicTable()
SEED_TAG = "inject-2026-11-24|"
CRYSTAL_DIRS = (os.path.expanduser("~/agent_workspace/quality_framework/CCDC_all/clean_v2"),
                os.path.expanduser("~/agent_workspace/quality_framework/CCDC_all/csd_fetched"))
# Bondi / Mantina vdW radii (A); fallback 2.0
VDW = {"H": 1.10, "B": 1.92, "C": 1.70, "N": 1.55, "O": 1.52, "F": 1.47, "Si": 2.10, "P": 1.80,
       "S": 1.80, "Cl": 1.75, "Ge": 2.11, "As": 1.85, "Se": 1.90, "Br": 1.85, "Sn": 2.17, "Sb": 2.06,
       "Te": 2.06, "I": 1.98, "Al": 1.84, "Ga": 1.87}
CONTACT_FLOOR = 0.75          # collateral contact: a new heavy pair below this x vdW sum

MAGS = {
    "c1_clash": [("080", 0.80), ("070", 0.70), ("060", 0.60)],
    "c2_stretch": [("030", 0.30), ("060", 0.60), ("100", 1.00)],
    "c3_short": [("015", -0.15), ("025", -0.25), ("035", -0.35)],
    "c4_pyr": [("015", 0.15), ("030", 0.30), ("050", 0.50)],
    "c5_angle": [("10", 10.0), ("20", 20.0), ("35", 35.0)],
    "c6_isomer": [("swap", 1.0)],
    "c7_poly": [("1of3", 1 / 3), ("2of3", 2 / 3), ("3of3", 1.0)],
    "c8_ml": [("p005", 0.05), ("m005", -0.05), ("p010", 0.10), ("m010", -0.10),
              ("p020", 0.20), ("m020", -0.20), ("p040", 0.40), ("m040", -0.40)],
}
POLY_FULL = {"OC-6": 60.0, "SP-4": 90.0, "T-4": 90.0}


def dj_seeded(rc, cls):
    return random.Random(int(hashlib.md5((SEED_TAG + rc + "|" + cls).encode()).hexdigest(), 16))


def dj_draw_key(rc):
    return hashlib.md5((SEED_TAG + rc).encode()).hexdigest()


def dj_crystal_path(rc):
    for d in CRYSTAL_DIRS:
        p = os.path.join(d, rc + ".xyz")
        if os.path.exists(p):
            return p
    return None


def dj_rcov(e):
    try:
        return PT.GetRcovalent(PT.GetAtomicNumber(e))
    except Exception:
        return 1.5


def dj_vdw(e):
    return VDW.get(e, 2.0)


def dj_rot(axis, theta):
    a = np.asarray(axis, float)
    a = a / np.linalg.norm(a)
    K = np.array([[0, -a[2], a[1]], [a[2], 0, -a[0]], [-a[1], a[0], 0]])
    return np.eye(3) + math.sin(theta) * K + (1 - math.cos(theta)) * K @ K


def dj_rot_between(u, v):
    u = u / np.linalg.norm(u)
    v = v / np.linalg.norm(v)
    c = float(np.clip(np.dot(u, v), -1, 1))
    ax = np.cross(u, v)
    if np.linalg.norm(ax) < 1e-8:
        if c > 0:
            return np.eye(3)
        perp = np.cross(u, [1, 0, 0]) if abs(u[0]) < 0.9 else np.cross(u, [0, 1, 0])
        return dj_rot(perp, math.pi)
    return dj_rot(ax, math.acos(c))


def dj_angle(a, b, c):
    v1, v2 = a - b, c - b
    cs = float(np.dot(v1, v2) / (np.linalg.norm(v1) * np.linalg.norm(v2)))
    return math.degrees(math.acos(float(np.clip(cs, -1, 1))))


def dj_unit(v):
    return v / np.linalg.norm(v)


class DjComplex:
    """A crystal in SMILES order with the SMILES graph, ligands, donors and H parents."""

    def __init__(self, rc, smi):
        self.rc, self.smi = rc, smi
        self.ok, self.reason = False, None
        cp = dj_crystal_path(rc)
        if cp is None:
            self.reason = "no_crystal"
            return
        self.cpath = cp
        syms, P = PF._read_frame0(cp)
        mol = Chem.MolFromSmiles(smi, sanitize=False)
        if mol is None:
            self.reason = "smiles_parse"
            return
        mol.UpdatePropertyCache(strict=False)
        self.mol = mol
        metals = [a.GetIdx() for a in mol.GetAtoms() if a.GetSymbol() in IC.METALS]
        if len(metals) != 1:
            self.reason = f"metals_{len(metals)}"
            return
        self.m = metals[0]
        self.donors = sorted(n.GetIdx() for n in mol.GetAtomWithIdx(self.m).GetNeighbors())
        if not self.donors:
            self.reason = "no_donor"
            return
        dset = set(self.donors)
        for b in mol.GetBonds():
            if b.GetBeginAtomIdx() in dset and b.GetEndAtomIdx() in dset:
                self.reason = "hapto"
                return
        try:
            order, how, why = PF._graph_map_order(syms, P, smi)
        except Exception as e:
            order, how, why = None, None, f"exc_{type(e).__name__}"
        if order is None:
            self.reason = f"map_{why}"
            return
        self.syms = [syms[i] for i in order]
        self.P = np.asarray(P[order], float)
        self.n_heavy = mol.GetNumAtoms()
        self.map_how = how
        G = nx.Graph()
        G.add_nodes_from(range(self.n_heavy))
        for b in mol.GetBonds():
            G.add_edge(b.GetBeginAtomIdx(), b.GetEndAtomIdx(), order=str(b.GetBondType()))
        self.G = G
        Go = G.copy()
        Go.remove_node(self.m)
        self.lig_of = {}
        self.ligands = []
        for k, comp in enumerate(sorted(nx.connected_components(Go), key=lambda c: min(c))):
            self.ligands.append(sorted(comp))
            for a in comp:
                self.lig_of[a] = k
        self.coord_ligs = sorted({self.lig_of[d] for d in self.donors})
        nonmetal = [i for i in range(self.n_heavy) if i != self.m]
        NP = self.P[nonmetal]
        self.hpar = {}
        for h in range(self.n_heavy, len(self.syms)):
            d = np.linalg.norm(NP - self.P[h], axis=1)
            self.hpar[h] = nonmetal[int(np.argmin(d))]
        self.h_of = {}
        for h, p in self.hpar.items():
            self.h_of.setdefault(p, []).append(h)
        self.spl = dict(nx.all_pairs_shortest_path_length(Go, cutoff=2))
        self.bridges = set(tuple(sorted(e)) for e in nx.bridges(G))
        self.ok = True

    def dj_with_h(self, heavy):
        out = list(heavy)
        for a in heavy:
            out.extend(self.h_of.get(a, ()))
        return sorted(set(out))

    def dj_side_without_metal(self, i, j):
        """Heavy atoms on j's side of bridge (i, j) if that side has no metal, else None."""
        H = self.G.copy()
        H.remove_edge(i, j)
        comp = nx.node_connected_component(H, j)
        if self.m in comp:
            return None
        return sorted(comp)

    def dj_heavy_nonmetal(self):
        return [i for i in range(self.n_heavy) if i != self.m]

    def dj_min_contact(self, Q, movers):
        """Minimum d/(vdW sum) over heavy non-metal pairs (mover, non-mover) that are not 1-2 or
        1-3 neighbours inside one ligand."""
        movers = [i for i in movers if i < self.n_heavy and i != self.m]
        mv = set(movers)
        others = [j for j in self.dj_heavy_nonmetal() if j not in mv]
        best = 9.0
        for i in movers:
            near = self.spl.get(i, {})
            for j in others:
                if j in near:
                    continue
                r = float(np.linalg.norm(Q[i] - Q[j])) / (dj_vdw(self.syms[i]) + dj_vdw(self.syms[j]))
                if r < best:
                    best = r
        return best

    def dj_metal_contact(self, Q, movers):
        """Minimum d(M, X)/(rcov_M + rcov_X) over moved non-donor heavy atoms."""
        best = 9.0
        rm = dj_rcov(self.syms[self.m])
        for i in movers:
            if i >= self.n_heavy or i == self.m or i in self.donors:
                continue
            r = float(np.linalg.norm(Q[i] - Q[self.m])) / (rm + dj_rcov(self.syms[i]))
            best = min(best, r)
        return best

    def dj_collateral(self, Q, movers):
        """True when the injection creates a contact the crystal did not have: a heavy pair below
        CONTACT_FLOOR x vdW (unless the crystal was already that close) or a non-donor heavy atom
        within 1.25 x covalent sum of the metal."""
        c0, c1 = self.dj_min_contact(self.P, movers), self.dj_min_contact(Q, movers)
        m0, m1 = self.dj_metal_contact(self.P, movers), self.dj_metal_contact(Q, movers)
        bad_c = c1 < min(CONTACT_FLOOR, c0 - 1e-6)
        bad_m = m1 < min(1.25, m0 - 1e-6)
        return bool(bad_c or bad_m), round(c1, 3), round(m1, 3)

    def dj_sp2(self, i):
        a = self.mol.GetAtomWithIdx(i)
        if a.GetIsAromatic():
            return True
        return any(str(b.GetBondType()) in ("DOUBLE", "AROMATIC") for b in a.GetBonds())

    def dj_total_degree(self, i):
        a = self.mol.GetAtomWithIdx(i)
        return a.GetDegree() + a.GetTotalNumHs()

    def dj_lig_identity(self, lig_k, donor):
        """Canonical identity of (ligand, donor atom) for isomer signatures."""
        comp = self.ligands[lig_k]
        sm = Chem.MolFragmentToSmiles(self.mol, atomsToUse=comp, canonical=True)
        try:
            ranks = list(Chem.CanonicalRankAtomsInFragment(self.mol, atomsToUse=comp, breakTies=False))
            return f"{sm}#{ranks[donor]}"
        except Exception:
            return f"{sm}#{self.syms[donor]}"


# ============================================================ injections
# each returns ([(tag, Q, info), ...], None) or (None, reason)

def dj_inj_bond(cx, rng, sign):
    cands = []
    for (i, j) in sorted(cx.bridges):
        if cx.m in (i, j):
            continue
        if cx.lig_of.get(i) not in cx.coord_ligs:
            continue
        for a, b in ((i, j), (j, i)):
            side = cx.dj_side_without_metal(a, b)
            if side is not None:
                cands.append((a, b, side))
                break
    if not cands:
        return None, "no_bridge_bond"
    mags = MAGS["c2_stretch"] if sign > 0 else MAGS["c3_short"]
    good, allc = [], []
    for a, b, side in cands:
        mv = cx.dj_with_h(side)
        u = cx.P[b] - cx.P[a]
        d0 = float(np.linalg.norm(u))
        u = u / d0
        outs, coll = [], False
        for tag, dm in mags:
            Q = cx.P.copy()
            Q[mv] += dm * u
            c, cc, mc = cx.dj_collateral(Q, side)
            coll = coll or c
            outs.append((tag, Q, {"bond": [a, b], "elements": cx.syms[a] + "-" + cx.syms[b], "d0": round(d0, 3),
                                  "d1": round(float(np.linalg.norm(Q[b] - Q[a])), 3), "n_moved": len(mv),
                                  "collateral": c, "min_contact": cc, "metal_contact": mc}))
        allc.append(outs)
        if not coll:
            good.append(outs)
    return rng.choice(good if good else allc), None


def dj_inj_pyr(cx, rng):
    cands = []
    for i in cx.dj_heavy_nonmetal():
        if cx.syms[i] not in ("C", "N") or not cx.dj_sp2(i):
            continue
        if cx.m in cx.G[i] or cx.dj_total_degree(i) != 3:
            continue
        nb = list(cx.G[i])
        nbh = nb + list(cx.h_of.get(i, ()))
        if len(nbh) != 3:
            continue
        cands.append((i, nbh, len(nb) == 3))
    if not cands:
        return None, "no_sp2_centre"
    heavy3 = [c for c in cands if c[2]]
    base = heavy3 if heavy3 else cands
    good, allc = [], []
    for i, nbh, _ in base:
        A, B, C = (cx.P[k] for k in nbh)
        n = np.cross(B - A, C - A)
        if np.linalg.norm(n) < 1e-6:
            continue
        n = n / np.linalg.norm(n)
        oop0 = float(np.dot(cx.P[i] - A, n))
        sgn = 1.0 if oop0 >= 0 else -1.0
        mv = [i] + list(cx.h_of.get(i, ()))
        outs, coll = [], False
        for tag, dm in MAGS["c4_pyr"]:
            Q = cx.P.copy()
            Q[mv] += sgn * dm * n
            c, cc, mc = cx.dj_collateral(Q, [i])
            coll = coll or c
            outs.append((tag, Q, {"centre": i, "element": cx.syms[i], "oop0": round(abs(oop0), 3),
                                  "oop1": round(abs(float(np.dot(Q[i] - A, n))), 3), "heavy3": len(cx.G[i]) == 3,
                                  "collateral": c, "min_contact": cc, "metal_contact": mc}))
        allc.append(outs)
        if not coll:
            good.append(outs)
    if not allc:
        return None, "no_sp2_centre"
    return rng.choice(good if good else allc), None


def dj_inj_angle(cx, rng):
    opening = rng.random() < 0.5
    cands = []
    for c0 in cx.dj_heavy_nonmetal():
        if cx.m in cx.G[c0]:
            continue
        if cx.dj_total_degree(c0) not in (3, 4) or len(cx.G[c0]) < 2:
            continue
        for c in sorted(cx.G[c0]):
            if tuple(sorted((c0, c))) not in cx.bridges:
                continue
            side = cx.dj_side_without_metal(c0, c)
            if side is None:
                continue
            for a in sorted(cx.G[c0]):
                if a == c or a in side:
                    continue
                cands.append((c0, c, a, side, "heavy"))
    if not cands:
        # fallback: an X-H branch (H moved alone about its parent centre) at a ligand centre with
        # >= 1 heavy neighbour besides; the angle is then H-X-A
        for c0 in cx.dj_heavy_nonmetal():
            if cx.m in cx.G[c0] or cx.dj_total_degree(c0) not in (3, 4):
                continue
            for h in cx.h_of.get(c0, ()):
                for a in sorted(cx.G[c0]):
                    cands.append((c0, h, a, [], "xh"))
    if not cands:
        return None, "no_bendable_angle"
    good, allc = [], []
    for c0, c, a, side, kind in cands:
        n = np.cross(cx.P[a] - cx.P[c0], cx.P[c] - cx.P[c0])
        if np.linalg.norm(n) < 1e-6:
            continue
        mv = cx.dj_with_h(side) if side else [c]
        th0 = dj_angle(cx.P[a], cx.P[c0], cx.P[c])
        outs, coll = [], False
        for tag, dm in MAGS["c5_angle"]:
            delta = dm if opening else -dm
            R = dj_rot(n, math.radians(delta))     # +t about (a x c) moves c away from a: opens
            Q = cx.P.copy()
            Q[mv] = (cx.P[mv] - cx.P[c0]) @ R.T + cx.P[c0]
            th1 = dj_angle(Q[a], Q[c0], Q[c])
            cl, cc, mc = cx.dj_collateral(Q, side)
            coll = coll or cl
            outs.append((tag, Q, {"centre": c0, "element": cx.syms[c0], "sp2": cx.dj_sp2(c0), "branch": kind,
                                  "angle0": round(th0, 1), "angle1": round(th1, 1), "opening": opening,
                                  "collateral": cl, "min_contact": cc, "metal_contact": mc}))
        allc.append(outs)
        if not coll:
            good.append(outs)
    if not allc:
        return None, "no_bendable_angle"
    return rng.choice(good if good else allc), None


def dj_inj_clash(cx, rng):
    """Torsion about a rotatable single bridge bond (p-q, q-side metal-free, >= 1 heavy atom beyond q)
    until min heavy d/(vdW sum) between the rotated branch and the heavy atoms of the OTHER ligands
    hits f (bisection to 1e-9 rad).  Constraints along the way: contacts inside the branch's own
    ligand (beyond 1-3) stay >= min(0.75, crystal value), no moved heavy atom comes within 1.25 x
    covalent sum of the metal.  Crystal starting ratio must be > 0.85.  Preference: rotors with one
    sp3 end (no conjugation broken)."""
    cands = []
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
            sp3_end = (not cx.dj_sp2(p)) or (not cx.dj_sp2(q))
            cands.append((p, q, beyond, sp3_end, "organic_rotor"))
    # rigid spin of a monodentate ligand about its M-D axis (all M-L distances and L-M-L angles kept)
    for k in cx.coord_ligs:
        ds = [d for d in cx.donors if cx.lig_of[d] == k]
        if len(ds) != 1:
            continue
        beyond = [a for a in cx.ligands[k] if a != ds[0]]
        if beyond:
            cands.append((cx.m, ds[0], beyond, True, "md_spin"))
    if not cands:
        return None, "no_rotor"
    targets = MAGS["c1_clash"]
    valid = []
    for p, q, beyond, sp3_end, kind in cands:
        mv = cx.dj_with_h([q] + beyond)
        lk = cx.lig_of[q]
        other = [k for k in cx.dj_heavy_nonmetal() if cx.lig_of.get(k) != lk]
        if not other:
            continue
        same = [k for k in cx.ligands[lk] if k not in beyond and k != q]
        bh = np.array(beyond)
        axis = cx.P[q] - cx.P[p]
        S = np.array([[dj_vdw(cx.syms[a]) + dj_vdw(cx.syms[b]) for b in other] for a in beyond])
        pairs_intra = [(a, b) for a in beyond for b in same if b not in cx.spl.get(a, {})]
        Si = np.array([dj_vdw(cx.syms[a]) + dj_vdw(cx.syms[b]) for a, b in pairs_intra]) if pairs_intra else None
        ia = np.array([a for a, _ in pairs_intra]) if pairs_intra else None
        ib = np.array([b for _, b in pairs_intra]) if pairs_intra else None

        def dj_torsion_state(theta):
            R = dj_rot(axis, theta)
            Q = cx.P.copy()
            Q[mv] = (cx.P[mv] - cx.P[q]) @ R.T + cx.P[q]
            D = np.linalg.norm(Q[bh][:, None, :] - Q[other][None, :, :], axis=2)
            r_inter = float((D / S).min())
            r_intra = 9.0
            if pairs_intra:
                r_intra = float((np.linalg.norm(Q[ia] - Q[ib], axis=1) / Si).min())
            return Q, r_inter, r_intra

        _, r0, ri0 = dj_torsion_state(0.0)
        if r0 <= 0.85:
            continue
        m0 = cx.dj_metal_contact(cx.P, beyond)
        intra_floor = min(CONTACT_FLOOR, ri0 - 1e-6)
        best = None
        for sgn in (1, -1):
            res = {}
            prev = 0.0
            for deg in range(1, 181):
                th = math.radians(sgn * deg)
                Q, r, ri = dj_torsion_state(th)
                if ri < intra_floor or cx.dj_metal_contact(Q, beyond) < min(1.25, m0 - 1e-6):
                    break
                for tag, f in targets:
                    if tag in res or r > f:
                        continue
                    lo, hi = prev, th          # r(lo) > f >= r(hi)
                    for _ in range(40):
                        mid = 0.5 * (lo + hi)
                        if dj_torsion_state(mid)[1] > f:
                            lo = mid
                        else:
                            hi = mid
                    Qf, rf, rif = dj_torsion_state(hi)
                    if rif < intra_floor:
                        continue
                    res[tag] = (Qf, rf, math.degrees(hi))
                prev = th
                if len(res) == len(targets):
                    break
            if res and (best is None or len(res) > len(best)):
                best = res
        if best is not None:
            valid.append((p, q, sp3_end, best, kind))
    if not valid:
        return None, "no_rotor_reaches_targets"
    # rotors reaching the most magnitudes first (all three when any can), then one sp3 end preferred
    nmax = max(len(v[3]) for v in valid)
    top = [v for v in valid if len(v[3]) == nmax]
    pref = [v for v in top if v[2]] or top
    p, q, sp3_end, best, kind = rng.choice(pref)
    outs = []
    for tag, f in targets:
        if tag not in best:
            continue
        Qf, rf, deg = best[tag]
        outs.append((tag, Qf, {"rotor": [p, q], "kind": kind, "elements": cx.syms[p] + "-" + cx.syms[q],
                               "torsion_deg": round(deg, 2), "ratio": round(rf, 4), "sp3_end": sp3_end,
                               "collateral": False}))
    return outs, None


def dj_donor_signature(cx, Q, ident):
    M = Q[cx.m]
    D = cx.donors
    sig = []
    for x in range(len(D)):
        for y in range(x + 1, len(D)):
            a = dj_angle(Q[D[x]], M, Q[D[y]])
            sig.append(tuple(sorted((ident[D[x]], ident[D[y]]))) + ("trans" if a >= 135 else "cis",))
    return sorted(sig)


def dj_inj_isomer(cx, rng):
    mono = []
    for k in cx.coord_ligs:
        ds = [d for d in cx.donors if cx.lig_of[d] == k]
        if len(ds) == 1:
            mono.append((k, ds[0]))
    if len(mono) < 2:
        return None, "lt2_monodentate"
    ident = {d: cx.dj_lig_identity(cx.lig_of[d], d) for d in cx.donors}
    sig0 = dj_donor_signature(cx, cx.P, ident)
    M = cx.P[cx.m]
    good, allc = [], []
    for x in range(len(mono)):
        for y in range(x + 1, len(mono)):
            (ka, da), (kb, db) = mono[x], mono[y]
            if ident[da] == ident[db]:
                continue
            ua, ub = dj_unit(cx.P[da] - M), dj_unit(cx.P[db] - M)
            Q = cx.P.copy()
            ma = cx.dj_with_h(cx.ligands[ka])
            mb = cx.dj_with_h(cx.ligands[kb])
            Q[ma] = (cx.P[ma] - M) @ dj_rot_between(ua, ub).T + M
            Q[mb] = (cx.P[mb] - M) @ dj_rot_between(ub, ua).T + M
            if dj_donor_signature(cx, Q, ident) == sig0:
                continue
            c, cc, mc = cx.dj_collateral(Q, cx.ligands[ka] + cx.ligands[kb])
            info = {"donors": [da, db], "elements": cx.syms[da] + "/" + cx.syms[db],
                    "angle": round(dj_angle(cx.P[da], M, cx.P[db]), 1), "collateral": c, "min_contact": cc,
                    "metal_contact": mc}
            allc.append([("swap", Q, info)])
            if not c:
                good.append([("swap", Q, info)])
    if not allc:
        return None, "no_diastereomeric_swap"
    return rng.choice(good if good else allc), None


def dj_inj_poly(cx, rng, poly):
    key = poly.split()[0] if poly else ""
    if key not in POLY_FULL:
        return None, f"poly_{key or 'none'}"
    M = cx.P[cx.m]
    D = cx.donors
    cn = {"OC-6": 6, "SP-4": 4, "T-4": 4}[key]
    if len(D) != cn:
        return None, "cn_mismatch"
    U = {d: dj_unit(cx.P[d] - M) for d in D}

    def dj_closed(group):
        ligs = {cx.lig_of[d] for d in group}
        return all(set(dd for dd in D if cx.lig_of[dd] == k) <= set(group) for k in ligs)

    groups = []
    if key == "OC-6":
        for tri in combinations(D, 3):
            if all(dj_angle(cx.P[a], M, cx.P[b]) < 135 for a, b in combinations(tri, 2)) and dj_closed(tri):
                groups.append(tri)
    else:
        for pair in combinations(D, 2):
            if key == "SP-4" and dj_angle(cx.P[pair[0]], M, cx.P[pair[1]]) >= 135:
                continue
            if dj_closed(pair):
                groups.append(pair)
    if not groups:
        return None, "no_closed_group"
    sgn = 1.0 if rng.random() < 0.5 else -1.0
    good, allc = [], []
    for g in groups:
        axis = dj_unit(sum(U[d] for d in g))
        ligs = sorted({cx.lig_of[d] for d in g})
        heavy = [a for k in ligs for a in cx.ligands[k]]
        mv = cx.dj_with_h(heavy)
        outs, coll = [], False
        for tag, frac in MAGS["c7_poly"]:
            th = math.radians(sgn * frac * POLY_FULL[key])
            Q = cx.P.copy()
            Q[mv] = (cx.P[mv] - M) @ dj_rot(axis, th).T + M
            c, cc, mc = cx.dj_collateral(Q, heavy)
            coll = coll or c
            outs.append((tag, Q, {"poly": key, "group": list(g), "twist_deg": round(frac * POLY_FULL[key], 1),
                                  "collateral": c, "min_contact": cc, "metal_contact": mc}))
        allc.append(outs)
        if not coll:
            good.append(outs)
    return rng.choice(good if good else allc), None


def dj_inj_ml(cx, rng):
    mono = [d for d in cx.donors if sum(1 for dd in cx.donors if cx.lig_of[dd] == cx.lig_of[d]) == 1]
    base = mono if mono else list(cx.donors)
    M = cx.P[cx.m]
    good, allc = [], []
    for d in base:
        k = cx.lig_of[d]
        mv = cx.dj_with_h(cx.ligands[k])
        u = dj_unit(cx.P[d] - M)
        d0 = float(np.linalg.norm(cx.P[d] - M))
        outs, coll = [], False
        for tag, dm in MAGS["c8_ml"]:
            Q = cx.P.copy()
            Q[mv] += dm * u
            devs = [abs(float(np.linalg.norm(Q[x] - Q[cx.m]) - np.linalg.norm(cx.P[x] - M))) for x in cx.donors]
            c, cc, mc = cx.dj_collateral(Q, cx.ligands[k])
            coll = coll or (c and abs(dm) <= 0.2)
            outs.append((tag, Q, {"donor": d, "element": cx.syms[cx.m] + "-" + cx.syms[d], "d0": round(d0, 3),
                                  "delta": dm, "max_dml": round(max(devs), 4), "monodentate": d in mono,
                                  "collateral": c, "min_contact": cc, "metal_contact": mc}))
        allc.append(outs)
        if not coll:
            good.append(outs)
    return rng.choice(good if good else allc), None


def dj_inj_rigid(cx, rng):
    ax = np.array([rng.gauss(0, 1) for _ in range(3)])
    R = dj_rot(ax, rng.uniform(0.3, 3.0))
    t = np.array([rng.uniform(-5, 5) for _ in range(3)])
    c = cx.P.mean(axis=0)
    Q = (cx.P - c) @ R.T + c + t
    return [("rigid", Q, {"collateral": False})], None


def dj_variants(cx, poly=None, only=None):
    """All variants of one complex: ([(name_suffix, class, mag_tag, Q, info)], {class: reason})."""
    out, na = [], {}
    jobs = [("c0_control", lambda r: ([("control", cx.P.copy(), {"collateral": False})], None)),
            ("c0_rigid", lambda r: dj_inj_rigid(cx, r)),
            ("c1_clash", lambda r: dj_inj_clash(cx, r)),
            ("c2_stretch", lambda r: dj_inj_bond(cx, r, +1)),
            ("c3_short", lambda r: dj_inj_bond(cx, r, -1)),
            ("c4_pyr", lambda r: dj_inj_pyr(cx, r)),
            ("c5_angle", lambda r: dj_inj_angle(cx, r)),
            ("c6_isomer", lambda r: dj_inj_isomer(cx, r)),
            ("c7_poly", lambda r: dj_inj_poly(cx, r, poly)),
            ("c8_ml", lambda r: dj_inj_ml(cx, r))]
    for cls, fn in jobs:
        if only and cls not in only:
            continue
        rng = dj_seeded(cx.rc, cls)
        try:
            res, why = fn(rng)
        except Exception as e:
            res, why = None, f"exc_{type(e).__name__}: {e}"[:160]
        if res is None:
            na[cls] = why
            continue
        for tag, Q, info in res:
            out.append((f"{cls}_{tag}", cls, tag, Q, info))
    return out, na


def dj_write_xyz(path, syms, Q, comment):
    with open(path, "w") as fh:
        fh.write(f"{len(syms)}\n{comment}\n")
        for s, p in zip(syms, Q):
            fh.write(f"{s:<3s} {p[0]:14.6f} {p[1]:14.6f} {p[2]:14.6f}\n")
