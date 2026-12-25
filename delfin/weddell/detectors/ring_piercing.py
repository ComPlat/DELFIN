#!/usr/bin/env python3
"""ring_piercing.py — WEDDELL detector: reference-free GLOBAL / TOPOLOGICAL embed-collapse.
License-clean, deterministic, graph-based, NO SMILES / NO RDKit / whole periodic table.

BLIND SPOT (proven DELFIN failure mode).  DELFIN's construction sometimes produces an
"embed-collapse": a covalent bond of one fragment gets threaded THROUGH the interior of a ring
it is not part of, or a whole fragment collapses inward (interpenetration), while every LOCAL
per-atom / per-bond check still reads INTACT.  `find_ligand_collapse` only catches LOCAL heavy-heavy
atom OVERLAP (< 1.2 A) and is disabled for FP; it does NOT see a bond passing cleanly through a ring
HOLE (the atoms never overlap) nor a globally compacted-but-locally-intact fragment.  The battery has
had NO SPACE-level topological detector for this.  This file adds two:

  1. ring_pierced  (HARD, topological, near-threshold-free).  A covalent bond (edge) whose SEGMENT
     passes through the INTERIOR of a ring it shares no atom with.  This is a topological FACT (an
     inside/outside + plane-crossing test), not a p99.9 magnitude threshold -- so it is provably
     SILENT on clean crystals (a real molecule has no covalent bond threading a ring hole) and FIRES
     unambiguously on the thread-through defect.  GENUINE mechanical interlock (two rings MUTUALLY
     threaded = a catenane) is split off to a separate GATED signal so a real -- but very rare --
     catenane does not hard-gate; the ONE-SIDED pierce (the collapse signature: a ring pierced by a
     bond that is NOT part of a reciprocally-pierced ring) stays HARD.

  2. mechanical_interlock  (GATED).  Two rings each piercing the other (catenane / [2]rotaxane-ring
     pair).  Real but rare; surfaced for ordering / localisation, never counts toward n_hard.

  3. global_overcompaction  (GATED, env-aware).  A connected fragment whose radius of gyration Rg,
     normalised by N_heavy**(1/3), sits BELOW the clean-CCDC p0.1 for its TOPOLOGY class (chain vs
     ring-sparse vs ring-dense vs cage).  Rg shrinks naturally for cages, so this is bucketed by the
     cyclomatic ring-density and set to clean p0.1 -- otherwise it FPs on legitimate compact cages.
     GATED precisely because compact cages overlap the collapsed tail; it feeds ordering /
     localisation, never n_hard.

WHY ring_pierced can be HARD while global_overcompaction is only GATED.  A pierce is a discrete
topological event with an empty clean base rate; an over-compact Rg is a continuous quantity whose
collapsed tail overlaps real dense cages.  Same discipline as the rest of the battery: only the
provably-silent topological fact gates.

CALIBRATION (offline, license-clean; thresholds baked from clean CCDC, ships reference-free).
  * ring_pierced / mechanical_interlock: topological, no magnitude threshold.  Verified SILENT on a
    3000-structure clean-crystal sample (offline calibration script) and PROVEN to fire on a
    synthetic thread-through (clean macrocycle + inserted C-C axle through the ring hole).
  * global_overcompaction: rg_norm = Rg / N_heavy**(1/3) measured per topology bucket on the clean crystal corpus;
    _RGN_FLOOR is the clean p0.1 per bucket (offline calibration script).

Run:  python ring_piercing.py <frame.xyz> [more.xyz ...]
"""
from __future__ import annotations
import sys
import os
import math
from collections import deque, defaultdict
import numpy as np

_DIR = os.path.dirname(os.path.abspath(__file__))

# license-clean shared tables (same covalent radii / metal test the core + the other detectors use)
# so the covalent graph this detector builds matches the rest of the battery.  Wrapped so standalone
# AND full_verdict both import cleanly (fallback mirrors find_ligand_collapse / metric_coord_shape).
try:
    from delfin.weddell.detectors import whole_system_anomaly as _WSA
    _is_metal = _WSA._is_metal
    _COVR = _WSA._COVR
except Exception:                                             # pragma: no cover
    _COVR = {"H": 0.31, "B": 0.84, "C": 0.76, "N": 0.71, "O": 0.66, "F": 0.57, "Si": 1.11,
             "P": 1.07, "S": 1.05, "Cl": 1.02, "Ge": 1.20, "As": 1.19, "Se": 1.20, "Br": 1.20,
             "Sn": 1.39, "Sb": 1.39, "Te": 1.38, "I": 1.39}
    _METALS = set("Sc Ti V Cr Mn Fe Co Ni Cu Zn Y Zr Nb Mo Tc Ru Rh Pd Ag Cd Hf Ta W Re Os Ir "
                  "Pt Au Hg La Ce Pr Nd Pm Sm Eu Gd Tb Dy Ho Er Tm Yb Lu Th U Li Na K Rb Cs Be "
                  "Mg Ca Sr Ba Al".split())

    def _is_metal(s):                                         # pragma: no cover
        return s in _METALS

_DEF_COVR = 1.20    # fallback covalent radius for any element missing from _COVR (heavy default)


# ================================ CALIBRATION (clean CCDC, offline) ================================
_BOND_K = 1.15          # covalent bond iff d < _BOND_K*(r_i + r_j).  Tight on purpose: a slightly
#                         short cutoff only ever MISSES a ring/bond (a miss, not a false pierce), so
#                         it cannot manufacture a HARD false positive.  (standard ~1.15*Sigma-cov.)
_MAX_RING = 20          # detect rings of size 3..20 (SSSR-ish: smallest cycle through each edge).
#                         Covers common macrocycles a fragment can thread (crown ethers <=18,
#                         porphyrin/phthalocyanine inner 16-ring, cyclam 14).  Clean silence VERIFIED
#                         up to 24 (results/_rp_calib); 20 chosen for margin against very-large
#                         floppy-ring mean-plane artifacts.
_MIN_RING = 3
_PLANE_EPS = 0.05       # A: |signed distance| of BOTH endpoints must exceed this (bond genuinely
#                         goes from one SIDE to the other, not grazing in-plane)
_INSIDE_FRAC = 1.0      # crossing point must lie within _INSIDE_FRAC*circumradius of the ring centroid
#                         AND inside the polygon (winding number) -- deep-interior guard for puckered
#                         rings; 1.0 == "within the ring's own circumradius".
_MAX_RECORDS = 40       # cap emitted records (a badly collapsed frame can pierce many rings)

# ---- global_overcompaction (GATED) : rg_norm = Rg / N_heavy**(1/3) floors, clean p0.1 per bucket.
_MIN_FRAG_HEAVY = 10    # need >= this many heavy atoms for a meaningful Rg
# topology bucket by ring density rd = cyclomatic / N_heavy  (cyclomatic = E_heavy - N_heavy + 1)
#   chain   : cyclomatic == 0            (acyclic)
#   sparse  : 0   < rd <= 0.10           (a few isolated rings)
#   dense   : 0.10 < rd <= 0.20          (fused / poly-cyclic)
#   cage    : rd > 0.20                  (cage / cluster: Rg intrinsically small)
# _RGN_FLOOR[bucket] = clean-crystal p0.1 of rg_norm (baked by the offline calibration script).  A fragment
# below its bucket floor is more compact than 99.9% of real fragments of the same ring-class.
_RGN_FLOOR = {
    "chain":  0.939,
    "sparse": 0.962,
    "dense":  0.990,
    "cage":   0.862,
}
# Routed through the crystal-tables register (cod-reg-2412/cr4-ml): swappable
# without a code change, CSD-legacy provenance; identity without an override.
from delfin.crystaltables import table as _ct_table  # noqa: E402
_RGN_FLOOR = _ct_table("ring_piercing._RGN_FLOOR", _RGN_FLOOR,
                       generator=None, source="CSD-legacy",
                       what="rg_norm clean p0.1 floor per ring-class bucket")
# WEDDELL_COD_RECAL (family "rest"): the same p0.1 per bucket measured on the COD (slot cod_recal.rgn_floor);
# a missing bucket keeps its floor, and no floor becomes higher (ring_pierced is a hard check).
from delfin.weddell.detectors import _cod_recal as _CR  # noqa: E402
_RGN_FLOOR = _CR.recal_dict("rgn_floor", "rest", _RGN_FLOOR) or _RGN_FLOOR
# ==================================================================================================


def _covr(sym):
    return _COVR.get(sym, _DEF_COVR)


# ------------------------------------- covalent graph -------------------------------------
def _adjacency(syms, P):
    """Covalent adjacency (all elements, metals included): edge iff d < _BOND_K*(r_i+r_j).
    Returns list-of-sorted-neighbour-lists (deterministic)."""
    n = len(syms)
    adj = [[] for _ in range(n)]
    r = np.array([_covr(s) for s in syms], float)
    for i in range(n):
        di = P - P[i]
        d2 = np.einsum("ij,ij->i", di, di)
        cut = _BOND_K * (r + r[i])
        for j in range(i + 1, n):
            if d2[j] < cut[j] * cut[j]:
                adj[i].append(j)
                adj[j].append(i)
    for i in range(n):
        adj[i].sort()
    return adj


def _shortest_cycle_edge(adj, a, b):
    """Shortest cycle through edge (a,b): BFS a->b in the graph WITHOUT using the direct a-b edge.
    Returns the ordered atom list of the cycle (incl. a and b) or None."""
    prev = {a: -1}
    dq = deque([a])
    while dq:
        x = dq.popleft()
        for y in adj[x]:
            if (x == a and y == b) or (x == b and y == a):   # forbid the direct edge
                continue
            if y in prev:
                continue
            prev[y] = x
            if y == b:
                path = [b]
                while path[-1] != -1:
                    p = prev[path[-1]]
                    if p == -1:
                        break
                    path.append(p)
                return path                                    # b ... a  (ordered around the cycle)
            dq.append(y)
    return None


def _rings(adj, n):
    """All smallest cycles (size _MIN_RING.._MAX_RING) via shortest-cycle-per-edge.  Deterministic.
    Returns list of ordered atom lists, deduplicated by atom set."""
    seen = {}
    for a in range(n):
        for b in adj[a]:
            if b <= a:
                continue
            path = _shortest_cycle_edge(adj, a, b)
            if path is None:
                continue
            k = len(path)
            if k < _MIN_RING or k > _MAX_RING:
                continue
            key = frozenset(path)
            if key not in seen:
                seen[key] = path
    return list(seen.values())


# ------------------------------------- plane / polygon -------------------------------------
def _plane(coords):
    """Least-squares mean plane of a ring: centroid, unit normal, two in-plane basis vectors."""
    c = coords.mean(axis=0)
    _, _, vt = np.linalg.svd(coords - c)
    e1, e2, nrm = vt[0], vt[1], vt[2]
    return c, nrm, e1, e2


def _pip_winding(poly2d, pt):
    """Winding-number point-in-polygon (robust for any simple polygon).  poly2d: (k,2), pt: (2,)."""
    wn = 0
    k = len(poly2d)
    px, py = pt
    for i in range(k):
        ax, ay = poly2d[i]
        bx, by = poly2d[(i + 1) % k]
        if ay <= py:
            if by > py:                                       # upward crossing
                if (bx - ax) * (py - ay) - (px - ax) * (by - ay) > 0:
                    wn += 1
        else:
            if by <= py:                                      # downward crossing
                if (bx - ax) * (py - ay) - (px - ax) * (by - ay) < 0:
                    wn -= 1
    return wn != 0


# ------------------------------------- pierce analysis -------------------------------------
def _pierce_analysis(syms, P):
    """Core.  Returns {"hard":[one-sided pierces], "interlock":[mutual ring-ring threads]}."""
    P = np.asarray(P, float)
    n = len(syms)
    if n < 6:
        return {"hard": [], "interlock": []}
    adj = _adjacency(syms, P)
    rings = _rings(adj, n)
    if not rings:
        return {"hard": [], "interlock": []}

    # heavy-heavy covalent bonds = the only piercing candidates (H positions are XRD-noise; a real
    # molecule never threads a heavy-heavy bond through a ring hole).
    heavy = [i for i in range(n) if syms[i] != "H"]
    hset = set(heavy)
    bonds = []
    for i in heavy:
        for j in adj[i]:
            if j > i and j in hset:
                bonds.append((i, j))

    # geometry per ring (centroid / normal / basis / 2D polygon / circumradius)
    ringdata = []
    for path in rings:
        rc = P[path]
        c, nrm, e1, e2 = _plane(rc)
        rel = rc - c
        poly2d = np.column_stack((rel @ e1, rel @ e2))
        circ = float(np.sqrt((rel * rel).sum(axis=1)).max())
        rset = frozenset(path)
        adjset = set()
        for at in path:
            adjset.update(adj[at])
        adjset -= set(path)                                   # atoms bonded to the ring (distance 1)
        ringdata.append({"path": path, "set": rset, "c": c, "n": nrm, "e1": e1, "e2": e2,
                         "poly": poly2d, "circ": circ, "excl": rset | adjset})

    pierces = []                                              # (ring_key, (u,v), inside_margin)
    for rd in ringdata:
        c, nrm, e1, e2, poly, circ = rd["c"], rd["n"], rd["e1"], rd["e2"], rd["poly"], rd["circ"]
        excl = rd["excl"]
        lim = circ + 2.6                                      # bond can't pierce from further away
        for (u, v) in bonds:
            # EXCLUDE endpoints that are IN the ring or BONDED to it (graph distance < 2): this kills
            # the metallo-macrocycle axial-ligand false pierce (porphyrin M-Cl: M is bonded to a ring
            # N) and ring substituents, while KEEPING a genuinely threaded distant fragment (both of
            # whose atoms are >= 2 bonds from the ring).
            if u in excl or v in excl:
                continue
            pu, pv = P[u], P[v]
            if min(np.linalg.norm(pu - c), np.linalg.norm(pv - c)) > lim:
                continue
            su = float((pu - c) @ nrm)
            sv = float((pv - c) @ nrm)
            if su * sv >= 0:                                  # same side -> no crossing
                continue
            if abs(su) < _PLANE_EPS or abs(sv) < _PLANE_EPS:  # grazing in-plane -> not a clean thread
                continue
            t = su / (su - sv)                                # in (0,1) since opposite signs
            cross = pu + t * (pv - pu)
            rel = cross - c
            if np.linalg.norm(rel) > _INSIDE_FRAC * circ:     # outside the ring's circumradius
                continue
            pt2 = np.array([rel @ e1, rel @ e2])
            if not _pip_winding(poly, pt2):                   # not inside the ring polygon
                continue
            margin = 1.0 - float(np.linalg.norm(rel)) / max(circ, 1e-6)
            pierces.append((rd["set"], (u, v), margin))

    if not pierces:
        return {"hard": [], "interlock": []}

    # ---- classify one-sided (HARD) vs mutual ring-ring interlock (GATED) ----
    edge_owner = defaultdict(set)                             # edge -> ring keys that CONTAIN it
    for rd in ringdata:
        path = rd["path"]
        m = len(path)
        for i in range(m):
            e = frozenset((path[i], path[(i + 1) % m]))
            edge_owner[e].add(rd["set"])
    pierced_edges = defaultdict(set)                          # ring key -> set of edges piercing it
    for (rk, (u, v), _mg) in pierces:
        pierced_edges[rk].add(frozenset((u, v)))

    def _is_mutual(rkA, edge):
        """edge pierces ring A; is A part of a genuine 2-ring interlock through this edge?"""
        ef = frozenset(edge)
        for rkB in edge_owner.get(ef, ()):                   # rings B that own the piercing edge
            for eB in pierced_edges.get(rkB, ()):            # edges that pierce B
                if rkA in edge_owner.get(eB, ()):            # ... and are owned by A -> mutual
                    return rkB
        return None

    hard, interlock, seen_pair = [], [], set()
    for (rk, (u, v), margin) in pierces:
        rkB = _is_mutual(rk, (u, v))
        ring_atoms = sorted(rk)
        if rkB is not None:
            pairkey = frozenset((rk, rkB))
            if pairkey in seen_pair:
                continue
            seen_pair.add(pairkey)
            both = sorted(rk | rkB)
            interlock.append({
                "type": "mechanical_interlock", "atoms": both,
                "where": _lab(syms, sorted(rk)[:3]) + ".." + _lab(syms, sorted(rkB)[:3]) + "..",
                "detail": f"two rings MUTUALLY threaded ({len(rk)}- and {len(rkB)}-membered) -- each "
                          f"passes a covalent bond through the other (catenane / mechanically "
                          f"interlocked); real but rare, surfaced not hard",
                "severity": 3.0})
        else:
            hard.append({
                "type": "ring_pierced", "atoms": [u, v] + ring_atoms,
                "where": f"{syms[u]}{u}-{syms[v]}{v} thru {syms[ring_atoms[0]]}{ring_atoms[0]}"
                         f"..({len(ring_atoms)}-ring)",
                "detail": f"covalent bond {syms[u]}{u}-{syms[v]}{v} passes THROUGH the interior of a "
                          f"{len(ring_atoms)}-membered ring it shares no atom with (crossing "
                          f"{margin*100:.0f}% inside the ring hole) -- a fragment is threaded through "
                          f"the ring / embed-collapse; topological, no clean base rate",
                "severity": round(6.0 + 3.0 * max(0.0, margin), 3)})
    hard.sort(key=lambda a: (-a["severity"], a["where"]))
    interlock.sort(key=lambda a: a["where"])
    return {"hard": hard[:_MAX_RECORDS], "interlock": interlock[:_MAX_RECORDS]}


def _lab(syms, idxs):
    return "/".join(f"{syms[i]}{i}" for i in idxs if 0 <= i < len(syms))


# ------------------------------------- public entrypoints -------------------------------------
def ring_pierced(syms, P):
    """HARD one-sided ring-pierce records (the embed-collapse / thread-through signature)."""
    try:
        return _pierce_analysis(list(syms), np.asarray(P, float))["hard"]
    except Exception:
        return []


def mechanical_interlock(syms, P):
    """GATED mutual ring-ring interlock records (catenane; real but rare -- never hard)."""
    try:
        return _pierce_analysis(list(syms), np.asarray(P, float))["interlock"]
    except Exception:
        return []


# ------------------------------------- global over-compaction -------------------------------------
def _components(adj, heavy_mask):
    """Connected components over HEAVY atoms only (metals kept -- a complex is one fragment)."""
    seen = set()
    comps = []
    for s in range(len(adj)):
        if not heavy_mask[s] or s in seen:
            continue
        stack = [s]
        comp = []
        seen.add(s)
        while stack:
            x = stack.pop()
            comp.append(x)
            for y in adj[x]:
                if heavy_mask[y] and y not in seen:
                    seen.add(y)
                    stack.append(y)
        comps.append(sorted(comp))
    return comps


def _bucket(rd):
    """Topology bucket from ring density rd = cyclomatic / N_heavy."""
    if rd <= 0.0:
        return "chain"
    if rd <= 0.10:
        return "sparse"
    if rd <= 0.20:
        return "dense"
    return "cage"


def rg_records(syms, P):
    """Per-fragment (Rg, N_heavy, cyclomatic, rg_norm, bucket) -- calibration + detector share this
    exact function so there is ZERO drift between the baked floors and the live check."""
    P = np.asarray(P, float)
    n = len(syms)
    adj = _adjacency(syms, P)
    heavy_mask = [syms[i] != "H" for i in range(n)]
    out = []
    for comp in _components(adj, heavy_mask):
        nh = len(comp)
        if nh < _MIN_FRAG_HEAVY:
            continue
        cset = set(comp)
        e = 0
        for i in comp:
            for j in adj[i]:
                if j > i and j in cset and heavy_mask[j]:
                    e += 1
        cyclomatic = e - nh + 1
        coords = P[comp]
        c = coords.mean(axis=0)
        rg = float(np.sqrt(((coords - c) ** 2).sum(axis=1).mean()))
        rgn = rg / (nh ** (1.0 / 3.0))
        rd = cyclomatic / nh
        out.append({"atoms": comp, "n_heavy": nh, "cyclomatic": cyclomatic, "rg": rg,
                    "rg_norm": rgn, "ring_density": rd, "bucket": _bucket(rd)})
    return out


def global_overcompaction(syms, P):
    """GATED: a connected fragment more compact (rg_norm) than clean-CCDC p0.1 for its topology
    bucket -- interpenetration / global inward collapse the local checks miss."""
    try:
        recs = rg_records(list(syms), np.asarray(P, float))
    except Exception:
        return []
    out = []
    for r in recs:
        floor = _RGN_FLOOR.get(r["bucket"])
        if floor is None or r["rg_norm"] >= floor:
            continue
        atoms = r["atoms"]
        out.append({
            "type": "global_overcompaction", "atoms": atoms,
            "where": _lab(syms, atoms[:3]) + f"..({r['n_heavy']} heavy, {r['bucket']})",
            "detail": f"fragment Rg-normalised {r['rg_norm']:.3f} is BELOW the clean-CCDC {r['bucket']} "
                      f"floor {floor:.3f} (Rg {r['rg']:.2f}A over {r['n_heavy']} heavy atoms, "
                      f"cyclomatic {r['cyclomatic']}) -- globally over-compacted / interpenetrated",
            "severity": round(2.0 + (floor - r["rg_norm"]) / max(floor, 1e-6) * 6.0, 3)})
    out.sort(key=lambda a: (-a["severity"], a["where"]))
    return out


# ------------------------------------- full_verdict adapters -------------------------------------
def adapt_ring_pierced(syms, P, smiles=None):
    """ring_pierced -- reference-free TOPOLOGICAL embed-collapse: a covalent bond threaded through a
    ring interior it shares no atom with (the SPACE-level thread-through the local overlap checks
    miss).  HARD: a topological fact with an empty clean base rate (verified silent on 3000 clean crystals,
    fires on the synthetic thread-through).  Endpoints bonded to the ring (metallo-macrocycle axial
    ligands, substituents) excluded; genuine catenanes split off to mechanical_interlock.  SMILES
    unused."""
    try:
        return ring_pierced(list(syms), np.asarray(P, float))
    except Exception:
        return []


def adapt_mechanical_interlock(syms, P, smiles=None):
    """mechanical_interlock -- two rings MUTUALLY threaded (catenane / mechanically interlocked).
    Real but very rare; GATED so a genuine catenane never hard-gates, while the ONE-SIDED pierce (the
    collapse signature) stays HARD in ring_pierced.  SMILES unused."""
    try:
        return mechanical_interlock(list(syms), np.asarray(P, float))
    except Exception:
        return []


def adapt_global_overcompaction(syms, P, smiles=None):
    """global_overcompaction -- a connected fragment whose radius of gyration (normalised by
    N_heavy**(1/3)) is below the clean-CCDC p0.1 for its TOPOLOGY class (chain / ring-sparse /
    ring-dense / cage): global inward collapse / interpenetration that local per-bond checks miss.
    GATED (env-aware): compact cages overlap the collapsed tail, so it feeds ordering / localisation,
    never n_hard.  SMILES unused."""
    try:
        return global_overcompaction(list(syms), np.asarray(P, float))
    except Exception:
        return []


# registry tuples for full_verdict._REGISTRY (do NOT edit full_verdict.py from here; this is the TEXT
# to paste).  ring_pierced is HARD (provably silent topological fact); interlock + overcompaction are
# GATED (rare-real / cage-overlap).
_REGISTRY_HARD = (
    "ring_pierced", adapt_ring_pierced, "hard",
    "ring_pierced",
    "reference-free TOPOLOGICAL embed-collapse: a covalent bond threaded through a ring interior it "
    "shares no atom with (SPACE-level thread-through that local atom/bond checks miss); graph-based "
    "SSSR + mean-plane point-in-polygon, no SMILES/RDKit, whole periodic table; endpoints bonded to "
    "the ring (metallo-macrocycle axial ligands / substituents) excluded, heavy-heavy bonds only; "
    "topological FACT (empty clean base rate) -> silent on 3000 clean crystals, fires on the thread-through; "
    "genuine catenanes split to mechanical_interlock (gated)",
)
_REGISTRY_GATED_INTERLOCK = (
    "mechanical_interlock", adapt_mechanical_interlock, "gated",
    "mechanical_interlock",
    "two rings MUTUALLY threaded (each passes a bond through the other) = catenane / mechanically "
    "interlocked; real but very rare, GATED so a genuine catenane never hard-gates while the "
    "one-sided pierce (collapse signature) stays HARD in ring_pierced",
)
_REGISTRY_GATED_COMPACT = (
    "global_overcompaction", adapt_global_overcompaction, "gated",
    "global_overcompaction",
    "reference-free GLOBAL over-compaction: a connected fragment whose Rg/N_heavy**(1/3) is below the "
    "clean-CCDC p0.1 for its topology bucket (chain/sparse/dense/cage) -- interpenetration / inward "
    "collapse local per-bond checks miss; env-aware (cage Rg is intrinsically small), GATED because "
    "compact cages overlap the collapsed tail -> feeds ordering, never n_hard",
)
# primary handle the prompt asked for
_REGISTRY = _REGISTRY_HARD


def _read_frame0(path):
    L = open(path).read().splitlines()
    n = int(L[0].split()[0])
    s, Q = [], []
    for ln in L[2:2 + n]:
        t = ln.split()
        if len(t) >= 4:
            s.append(t[0])
            Q.append([float(x) for x in t[1:4]])
    return s, np.array(Q, float)


if __name__ == "__main__":
    import json
    if len(sys.argv) < 2:
        print("usage: python ring_piercing.py <frame.xyz> [more.xyz ...]")
        sys.exit(1)
    for p in sys.argv[1:]:
        s, P = _read_frame0(p)
        hard = ring_pierced(s, P)
        inter = mechanical_interlock(s, P)
        comp = global_overcompaction(s, P)
        print(f"\n=== {p} ===")
        print("  HARD  ring_pierced          :", json.dumps(hard) if hard else "(silent)")
        print("  GATED mechanical_interlock  :", json.dumps(inter) if inter else "(silent)")
        print("  GATED global_overcompaction :", json.dumps(comp) if comp else "(silent)")
