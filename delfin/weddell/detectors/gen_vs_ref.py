"""Localized GENERATED-vs-CCDC difference — the headline eye metric (2026-07-02).

Given a generated build + its crystal reference (same compound), pinpoint EXACTLY where
they differ: which coordination donors were lost, which bonds changed (element-pair
topology signature), the coordination-angle (planarity) change, and the worst M-D length
delta.  Calibration-FREE: it compares the build directly to the measured crystal, so it
never false-positives on ground truth (build==crystal -> all zero).

Robust + order-free where it matters (the agent-validated design): the coordination-donor
diff and the element-pair bond multiset delta need NO atom mapping (they nailed the
exploded Ir-Se build where per-atom methods fail).  Heavy-atom only (CCDC C-H 0.95 A vs
normalised gen 1.11 A is an artifact that would flood the diff).

Validated: an Ir-Se detach (4 Ir-Se donors lost), a Pd pucker (trans N-Pd-N 180->130),
a strained build (M-D shift); the good build of the Pd system passes clean.
"""
import numpy as np
from collections import Counter

TM = set("Sc Ti V Cr Mn Fe Co Ni Cu Zn Y Zr Nb Mo Tc Ru Rh Pd Ag Cd Hf Ta W Re Os Ir Pt Au Hg La".split())
COV = {"H":0.31,"C":0.76,"N":0.71,"O":0.66,"F":0.57,"P":1.07,"S":1.05,"Cl":1.02,"Br":1.2,"I":1.39,
       "B":0.84,"Si":1.11,"Se":1.2,"Fe":1.3,"Co":1.3,"Ni":1.24,"Cu":1.32,"Zn":1.2,"Mn":1.4,"Ru":1.3,
       "Rh":1.3,"Pd":1.39,"Pt":1.36,"Ir":1.41,"Cd":1.44,"Mo":1.4,"W":1.4,"Cr":1.3,"V":1.3,"Au":1.36,
       "Ag":1.45,"Hg":1.32,"Sn":1.39,"Pb":1.46}


def read_first_frame(p):
    L = open(p).read().splitlines(); n = int(L[0].split()[0]); s = []; P = []
    for l in L[2:2 + n]:
        t = l.split(); s.append(t[0]); P.append([float(x) for x in t[1:4]])
    return s, np.array(P)


def _metal(s):
    return next((i for i, x in enumerate(s) if x in TM), None)


def _heavy_bond_eltpairs(s, P):
    n = len(s); c = Counter()
    for i in range(n):
        if s[i] == "H":
            continue
        ri = COV.get(s[i], 0.9)
        for j in range(i + 1, n):
            if s[j] == "H":
                continue
            if float(np.linalg.norm(P[i] - P[j])) < 1.25 * (ri + COV.get(s[j], 0.9)):
                c["-".join(sorted((s[i], s[j])))] += 1
    return c


def _donors(s, P, mi, cut=2.7):
    return [i for i in range(len(s)) if i != mi and s[i] in ("N", "O", "C", "S", "P", "Cl", "Br", "I", "Se", "As")
            and float(np.linalg.norm(P[i] - P[mi])) < cut]


def _dmd_angles(P, mi, don):
    out = []
    for a in range(len(don)):
        for b in range(a + 1, len(don)):
            v1 = P[don[a]] - P[mi]; v2 = P[don[b]] - P[mi]
            nn = np.linalg.norm(v1) * np.linalg.norm(v2)
            if nn > 1e-9:
                out.append(float(np.degrees(np.arccos(np.clip(np.dot(v1, v2) / nn, -1, 1)))))
    return sorted(out)


def _heavy_bondlen_by_eltpair(s, P):
    """{element-pair -> sorted list of heavy-heavy bond lengths}.  Rank-sorted per pair so
    gen vs ref can be compared with NO atom mapping (isomorphic -> equal counts per pair)."""
    n = len(s); out = {}
    for i in range(n):
        if s[i] == "H":
            continue
        ri = COV.get(s[i], 0.9)
        for j in range(i + 1, n):
            if s[j] == "H":
                continue
            d = float(np.linalg.norm(P[i] - P[j]))
            if d < 1.25 * (ri + COV.get(s[j], 0.9)):
                out.setdefault("-".join(sorted((s[i], s[j]))), []).append(d)
    for k in out:
        out[k].sort()
    return out


def _ring_internal_angles(s, P):
    """Internal angles of heavy-atom rings (the pi/aromatic-system geometry the coordination
    D-M-D angle can't see).  networkx minimum cycle basis over the heavy-atom bond graph;
    rank-sorted so gen vs ref compare mapping-free."""
    try:
        import networkx as nx
    except Exception:
        return []
    heavy = [i for i in range(len(s)) if s[i] != "H" and s[i] not in TM]
    idx = {i: k for k, i in enumerate(heavy)}
    G = nx.Graph()
    G.add_nodes_from(heavy)
    for a in range(len(heavy)):
        for b in range(a + 1, len(heavy)):
            i, j = heavy[a], heavy[b]
            if float(np.linalg.norm(P[i] - P[j])) < 1.25 * (COV.get(s[i], 0.9) + COV.get(s[j], 0.9)):
                G.add_edge(i, j)
    angs = []
    for ring in nx.minimum_cycle_basis(G):
        if not (4 <= len(ring) <= 8):
            continue
        r = list(ring)
        # order the ring by connectivity
        order = [r[0]]; used = {r[0]}
        while len(order) < len(r):
            nxt = next((w for w in G.neighbors(order[-1]) if w in set(r) and w not in used), None)
            if nxt is None:
                break
            order.append(nxt); used.add(nxt)
        if len(order) != len(r):
            continue
        m = len(order)
        for k in range(m):
            a, b, c = order[(k - 1) % m], order[k], order[(k + 1) % m]
            v1 = P[a] - P[b]; v2 = P[c] - P[b]
            nn = np.linalg.norm(v1) * np.linalg.norm(v2)
            if nn > 1e-9:
                angs.append(float(np.degrees(np.arccos(np.clip(np.dot(v1, v2) / nn, -1, 1)))))
    return sorted(angs)


def _geom_diff_vs_ref(gs, gP, rs, rP):
    """Per-element-pair BOND-LENGTH delta + ring(pi)-ANGLE delta between build and crystal,
    beyond the coordination sphere — so the eye SEES exactly which ligand/pi-system geometry
    differs (user 2026-07-02: 'compare the bond lengths/angles per system, ah there the
    pi-system is different').  Rank-sorted per bucket -> mapping-free.  Only meaningful when the
    topology matches (equal per-pair counts); reported per pair only where counts agree."""
    gbl, rbl = _heavy_bondlen_by_eltpair(gs, gP), _heavy_bondlen_by_eltpair(rs, rP)
    by_pair = {}; worst = (0.0, None)
    for pair in set(gbl) & set(rbl):
        g, r = gbl[pair], rbl[pair]
        if len(g) != len(r):
            continue                              # count mismatch = topology diff (already flagged)
        deltas = [abs(a - b) for a, b in zip(g, r)]
        if not deltas:
            continue
        mx = max(deltas)
        by_pair[pair] = {"mean": round(sum(deltas) / len(deltas), 3),
                         "max": round(mx, 3), "n": len(deltas)}
        if mx > worst[0]:
            worst = (mx, pair)
    # ring/pi internal-angle delta (rank-sorted)
    ga, ra = _ring_internal_angles(gs, gP), _ring_internal_angles(rs, rP)
    ring_ang = None
    if ga and ra and len(ga) == len(ra):
        d = [abs(a - b) for a, b in zip(ga, ra)]
        ring_ang = {"max": round(max(d), 1), "mean": round(sum(d) / len(d), 1), "n_ring_angles": len(d)}
    return {
        "gvr_bondlen_delta_by_eltpair": by_pair or None,
        "gvr_worst_bondlen_pair": worst[1],
        "gvr_worst_bondlen_delta": round(worst[0], 3),
        "gvr_ring_angle_delta": ring_ang,
    }


def localize(gen_xyz, ref_xyz):
    """Return the localized diff dict, or None on failure."""
    try:
        gs, gP = read_first_frame(gen_xyz)
        rs, rP = read_first_frame(ref_xyz)
    except Exception:
        return None
    gmi, rmi = _metal(gs), _metal(rs)
    if gmi is None or rmi is None:
        return None
    gdon, rdon = _donors(gs, gP, gmi), _donors(rs, rP, rmi)
    gde, rde = Counter(gs[i] for i in gdon), Counter(rs[i] for i in rdon)
    missing = rde - gde                       # donor elements in crystal but not in build
    extra = gde - rde
    # element-pair heavy-bond multiset delta (ref - gen): topology signature (order-free)
    gb, rb = _heavy_bond_eltpairs(gs, gP), _heavy_bond_eltpairs(rs, rP)
    bond_delta = {k: rb.get(k, 0) - gb.get(k, 0)
                  for k in set(gb) | set(rb) if rb.get(k, 0) - gb.get(k, 0) != 0}
    n_bonds_missing = sum(v for v in bond_delta.values() if v > 0)
    n_bonds_extra = sum(-v for v in bond_delta.values() if v < 0)
    # coordination-angle (planarity) change: compare rank-sorted D-M-D angle sets
    ga, ra = _dmd_angles(gP, gmi, gdon), _dmd_angles(rP, rmi, rdon)
    max_ang_delta = 0.0
    if len(ga) == len(ra) and ga:
        max_ang_delta = max(abs(a - b) for a, b in zip(ga, ra))
    # worst M-D length delta (rank-sorted M-donor distances)
    gmd = sorted(float(np.linalg.norm(gP[i] - gP[gmi])) for i in gdon)
    rmd = sorted(float(np.linalg.norm(rP[i] - rP[rmi])) for i in rdon)
    worst_md = 0.0
    if gmd and rmd:
        k = min(len(gmd), len(rmd))
        worst_md = max(abs(gmd[i] - rmd[i]) for i in range(k))
    # symmetry-corrected RMSD vs the EXACT crystal (spyrmsd, own covalent adjacency so it
    # is metal-tolerant).  Only defined when the graphs are isomorphic (same topology);
    # a topology change is already reported by the donor/bond deltas above.
    symm_rmsd = _symm_rmsd_vs_ref(gs, gP, rs, rP)
    out = {
        "gvr_n_donor_missing": int(sum(missing.values())),
        "gvr_donor_missing_elems": dict(missing) or None,
        "gvr_n_donor_extra": int(sum(extra.values())),
        "gvr_n_bonds_missing": int(n_bonds_missing),
        "gvr_n_bonds_extra": int(n_bonds_extra),
        "gvr_bond_delta_by_eltpair": bond_delta or None,
        "gvr_max_donor_metal_donor_angle_delta": round(max_ang_delta, 1),
        "gvr_worst_MD_len_delta": round(worst_md, 3),
        "gvr_nCN_gen": len(gdon), "gvr_nCN_ref": len(rdon),
        "gvr_symm_rmsd_vs_ccdc": symm_rmsd,
    }
    # per-element-pair bond-length delta + ring(pi)-angle delta vs the crystal (the ligand /
    # pi-system geometry that RMSD + coordination-angle can't localize).
    out.update(_geom_diff_vs_ref(gs, gP, rs, rP))
    return out


_PT = {"H":1,"B":5,"C":6,"N":7,"O":8,"F":9,"Si":14,"P":15,"S":16,"Cl":17,"Se":34,"Br":35,"I":53,
       "Sc":21,"Ti":22,"V":23,"Cr":24,"Mn":25,"Fe":26,"Co":27,"Ni":28,"Cu":29,"Zn":30,"Y":39,
       "Zr":40,"Nb":41,"Mo":42,"Ru":44,"Rh":45,"Pd":46,"Ag":47,"Cd":48,"Hf":72,"Ta":73,"W":74,
       "Re":75,"Os":76,"Ir":77,"Pt":78,"Au":79,"Hg":80,"As":33,"Sn":50,"Pb":82}


def _adj(s, P):
    n = len(s); A = np.zeros((n, n), int)
    for i in range(n):
        ri = COV.get(s[i], 0.9)
        for j in range(i + 1, n):
            if float(np.linalg.norm(P[i] - P[j])) < 1.25 * (ri + COV.get(s[j], 0.9)):
                A[i, j] = A[j, i] = 1
    return A


def _symm_rmsd_vs_ref(gs, gP, rs, rP):
    """Symmetry-/permutation-corrected RMSD (spyrmsd) of gen vs the exact crystal, using our
    own covalent adjacency (metal-tolerant).  None when spyrmsd is absent or the graphs are
    not isomorphic (= a topology change, already flagged by the donor/bond deltas)."""
    try:
        from spyrmsd import rmsd as _sr
    except Exception:
        return None
    try:
        if len(gs) != len(rs):
            return None
        zg = np.array([_PT.get(x, 0) for x in gs]); zr = np.array([_PT.get(x, 0) for x in rs])
        r = _sr.symmrmsd(rP, gP, zr, zg, _adj(rs, rP), _adj(gs, gP), minimize=True)
        return round(float(r), 3)
    except Exception:
        return None


if __name__ == "__main__":
    import sys
    print(localize(sys.argv[1], sys.argv[2]))
