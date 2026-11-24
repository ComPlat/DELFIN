#!/usr/bin/env python3
"""find_arrangement.py -- COORDINATION ARRANGEMENT / group-theory completeness axis
(dual ground truth, BIDIRECTIONAL).  Axis 2 of the eye-omniscience roadmap.

THE GAP this closes.  The eye judges coordination-isomer completeness via MolBar dedup, which
COLLAPSES cis/trans (and fac/mer, and the element-labelled TRANS-PATTERN coarse axis is a
correspondence-free SUBSET check that can be masked).  So the eye reports a manifold "complete"
(isomer gap 0) even when the build realises the WRONG arrangement -- a donor sits 90-118 deg off the
crystal's geometry.  Confirmed smoking gun, a Ta complex with a dative phosphine: the N-Ta-P angle is
~177 deg in our build (TRANS) but ~60 deg in the crystal (CIS); the eye currently says gap 0 "complete".

TWO PARTS (dual ground truth = CCDC crystal is the authority):

  (a) ARRANGEMENT vs crystal (ATOM-CORRESPONDENCE, the sharp detector for the Ta case).
      Map the build's coordination sphere to the crystal's SAME atoms (build == identity heavy map;
      crystal == the reused graph-isomorphism map from the M-L axis, which is TOPOLOGY-based and thus
      ARRANGEMENT-INDEPENDENT -- it maps "this donor atom by connectivity" to "that donor atom",
      regardless of where either sits geometrically).  Donors are identified GEOMETRICALLY from the
      CRYSTAL coordination sphere (NOT from the SMILES bonds!) -- the Ta case's dative Ta-P is coordinated
      but is NOT a written SMILES bond, so an M-L-bond-only donor set would MISS it.  For every donor
      pair we compute the donor-metal-donor ANGLE in the build and in the crystal and flag a
      cis<->trans SWAP (one side clearly cis ~90 deg, the other clearly trans ~180 deg): a genuine
      arrangement change, NOT mere distortion (a real crystal's 85 deg/95 deg octahedron is silent --
      both cis, no swap).  Severity = angle deviation; biggest-first.

  (b) GROUP-THEORETIC completeness (Polya/Burnside is the AUTHORITY, not MolBar).
      For the (coordination-number, donor-element multiset) at each centre we take the Polya count of
      distinct arrangements (`_polya_isomer_count.count_isomers`, the proper-rotation Burnside count --
      the SAME PROVABLE reference the completeness detector uses).  We fingerprint each build frame's
      realised arrangement group-theoretically (`find_isomer_coverage_named.classify_polyhedron` +
      `_build_canonical_form`) and report MISSING arrangements (manifold lacks the crystal's cis isomer)
      and OVER-count -- bidirectional -- WITHOUT MolBar's cis/trans collapse.

DIVERSITY-SAFE (the crux vs the M-L LENGTH axis).  A manifold legitimately holds DIFFERENT isomers on
different frames, so a per-frame-worst arrangement metric would fire on the perfectly-legal OTHER
isomers.  The gate-relevant signal is therefore BEST-OF: `arrangement_worst_dev` = the SMALLEST (over
frames) worst-swap-vs-crystal -- 0 iff SOME frame reproduces the crystal's arrangement.  The Ta case: every
frame is trans -> every frame has the N-P swap -> best-of = 117 deg, fires.  A manifold that includes
the crystal's cis isomer -> that frame has no swap -> best-of = 0, silent.

XRD-silent BY CONSTRUCTION (build := crystal -> every angle equal -> no swap).  License-clean (the
SMILES is the INPUT; CCDC only anchors the per-atom correspondence + the coordination sphere).
READ-ONLY / informational (exactly like the M-L axis): NOT folded into the manifold gate, NOT a
never-worse floor -- the gate-readiness is assessed AFTER the human calibration round.
"""
from __future__ import annotations

import math
import os
import sys
from collections import Counter, defaultdict

import numpy as np

_HERE = os.path.dirname(os.path.abspath(__file__))

try:
    from rdkit import Chem
    from rdkit import RDLogger
    RDLogger.DisableLog("rdApp.*")
except Exception:                                                 # pragma: no cover
    Chem = None

# Reuse the M-L axis machinery verbatim -- the SAME dual-ground-truth correspondence, so build<->crystal
# atom mapping is byte-consistent across the eye's crystal-anchored axes.
from delfin.weddell.detectors.find_ml_bond_length import (                                 # noqa: E402
    ml_bonds_from_smiles, _structure_mapping, _full_graph_mapping, _ligand_map_plus_metal,
    _build_anchored_mapping, extract_crystal_fragment, _center_elems, _dist,
)
from delfin.weddell.detectors.csd_rmsd_best_isomer import COV_R as _COV                    # noqa: E402

# Donor elements that can occupy a coordination site (broad: pnictogen / chalcogen / halide / carbon
# donors incl. the heavy sigma donors Sb/Sn/Bi/Te).  The metal(s) themselves are excluded per-structure.
_DONOR_ELEMS = frozenset(
    "N O S P C F Cl Br I Se As Sb Te B Si Ge Sn Pb Bi".split())

# ---- cis/trans classification + swap thresholds (calibrated: fire on a genuine cis<->trans swap,
# silent on a distorted-but-same-arrangement crystal -- NORMAL band, not max) ------------------------
_TRANS_MIN = 150.0      # donor-M-donor angle clearly TRANS (linear) at / above this (deg)
_CIS_MAX = 125.0        # donor-M-donor angle clearly CIS (bent) at / below this (deg)
# 125..150 = the ambiguous band -> NOT classified, NOT fired (a 135 deg pair is neither cleanly cis nor
# trans, so a build/crystal pair straddling it is not a categorical arrangement change).
_SWAP_DEV_MIN = 20.0    # a swap must move the angle at least this far (a clean cis<->trans is >= 25 deg;
#                         this floor drops boundary jitter where both sit within a few deg of 137 deg).
_SEV_SCALE = 30.0       # severity = deviation / this  (90 deg -> 3.0, 117 deg -> 3.9), comparable to M-L.

# ---- coordination-sphere cutoff (metal-aware covalent, generous for heavy donors) ------------------
_COORD_TOL = 1.40       # donor iff d(M,X) <= _COORD_TOL * (r_M + r_X)  (Ta-P 2.5 vs 1.40*2.77=3.88)
_COORD_CAP = 3.30       # ... AND <= this absolute cap (drops 2nd-sphere atoms a loose tol would grab)

# classify_polyhedron mean-sq-err ceiling above which the geometry fit is too poor to trust the
# arrangement fingerprint (part b only; part a never needs a polyhedron fit).
_FIT_ERR_MAX = 0.28


# ===================================================================================================
# geometry helpers
# ===================================================================================================
def _angle(pi, pm, pj):
    """donor-i -- metal -- donor-j angle (deg), or None if a leg is degenerate."""
    v1 = np.asarray(pi, float) - np.asarray(pm, float)
    v2 = np.asarray(pj, float) - np.asarray(pm, float)
    n1 = float(np.linalg.norm(v1)); n2 = float(np.linalg.norm(v2))
    if n1 < 1e-6 or n2 < 1e-6:
        return None
    c = float(np.dot(v1, v2)) / (n1 * n2)
    return math.degrees(math.acos(max(-1.0, min(1.0, c))))


def _cls(ang):
    """cis / trans / None(ambiguous) for a donor-M-donor angle."""
    if ang >= _TRANS_MIN:
        return "trans"
    if ang <= _CIS_MAX:
        return "cis"
    return None


# ===================================================================================================
# correspondence: rdkit atom idx -> (build xyz idx, crystal xyz idx)
# ===================================================================================================
def crystal_atom_mapping(smi, ccdc_syms, ccdc_P, build_heavy_syms=None, build_heavy_P=None):
    """rdkit atom idx -> crystal xyz idx for ALL heavy atoms (incl. the metal AND non-bonded dative
    donors like the Ta case's Ta-P, which are in the SMILES GRAPH even though no M-donor bond is drawn).

    PRIMARY = the reused full-heavy-graph isomorphism (TOPOLOGY-based -> ARRANGEMENT-INDEPENDENT: it
    identifies the same donor atom in build and crystal by connectivity, so a trans-where-crystal-is-cis
    donor is still correctly paired and its 117 deg discrepancy revealed).  Its one weakness is ligand
    SYMMETRY (a valid but geometrically-wrong automorphism); when the graph map is unavailable the
    BUILD-anchored geometric correspondence (find_csd_vs_delfin_diff) is the fallback.  For a SYMMETRIC
    ligand the two graph-equivalent donors are chemically interchangeable, so either choice gives the
    SAME cis/trans classification -- the ambiguity is harmless for arrangement.  {} on failure."""
    if Chem is None or not ccdc_syms:
        return {}
    ccdc_P = np.asarray(ccdc_P, float)
    gmp = _full_graph_mapping(smi, ccdc_syms, ccdc_P)
    if not gmp:
        gmp = _ligand_map_plus_metal(smi, list(ccdc_syms), ccdc_P, ml_bonds_from_smiles(smi))
    if gmp:
        return gmp
    if build_heavy_syms is not None and build_heavy_P is not None:
        bmp = _build_anchored_mapping(ml_bonds_from_smiles(smi), ccdc_syms, ccdc_P,
                                      build_heavy_syms, build_heavy_P)
        if bmp:
            return bmp
    return {}


def _rdkit_heavy_adj(smi):
    """{rdkit_idx: set(heavy-neighbour rdkit_idx)} for the SMILES molecular graph (the ligand backbone
    topology -- used by the APEX rule to reject second-sphere atoms)."""
    if Chem is None:
        return {}
    m = Chem.MolFromSmiles(smi)
    if m is None:
        return {}
    adj = defaultdict(set)
    for b in m.GetBonds():
        a1, a2 = b.GetBeginAtom(), b.GetEndAtom()
        if a1.GetSymbol() != "H" and a2.GetSymbol() != "H":
            adj[a1.GetIdx()].add(a2.GetIdx()); adj[a2.GetIdx()].add(a1.GetIdx())
    return adj


def _metal_rdkit_idxs(smi):
    """rdkit atom indices of the coordination centres (strictly d/f-block, else main-group fallback --
    the SAME _center_elems policy the M-L axis uses, so Sn/Sb/Bi are DONORS not centres)."""
    if Chem is None:
        return []
    m = Chem.MolFromSmiles(smi)
    if m is None:
        return []
    cen = _center_elems([a.GetSymbol() for a in m.GetAtoms()])
    return [a.GetIdx() for a in m.GetAtoms() if a.GetSymbol() in cen]


_APEX_TOL = 0.35        # X is a ligand apex (real donor) unless a bonded non-metal neighbour is this many
#                         A CLOSER to the metal (rejects 2nd-sphere: a phenyl C behind its donor N).


def _coord_donors_from_crystal(metal_rdkit, cmap, ccdc_syms, ccdc_P, imap_build=None, smi=None):
    """Per metal, the coordinating donor rdkit indices, from the CRYSTAL sphere (ground truth).

    A donor candidate is (i) any atom the SMILES draws an M-L bond to (carbene / cyclometalated C, and
    explicit M-N/M-O) UNION (ii) any HETEROATOM within the metal-aware coordination cutoff (this is how
    the DATIVE Ta-P of the Ta case -- coordinated but NOT a written SMILES bond -- is admitted).  Carbon is
    NOT admitted geometrically (a phenyl ring pendant on a donor N sits inside the generous cutoff of a
    big metal); only an EXPLICIT M-C SMILES bond makes a carbon a donor.  Every candidate then passes the
    APEX rule: it is kept only if NO bonded non-metal neighbour is clearly CLOSER to the metal -- so the
    ligand's coordinating apex is kept and the atom behind it (its ring / backbone) is dropped.  Only
    donors that map into BOTH crystal and (when given) build are returned so the SAME set is compared.
    Returns {metal_rdkit: [donor_rdkit, ...]}."""
    ccdc_P = np.asarray(ccdc_P, float)
    inv = {}                                                     # crystal xyz idx -> rdkit idx
    for r, c in cmap.items():
        inv.setdefault(c, r)
    adj = _rdkit_heavy_adj(smi) if smi else {}
    ml_don = defaultdict(set)                                    # metal_rdkit -> {explicit SMILES M-L donor rdkit}
    if smi:
        for b in ml_bonds_from_smiles(smi):
            ml_don[b["m"]].add(b["l"])
    out = {}
    for mr in metal_rdkit:
        if mr not in cmap:
            continue
        cm = cmap[mr]
        rM = _COV.get(ccdc_syms[cm], 1.5)

        def _dm(rd):                                            # distance metal<->rdkit atom in the crystal
            return _dist(ccdc_P[cm], ccdc_P[cmap[rd]]) if rd in cmap else 1e9
        cand = set()
        for ci in range(len(ccdc_syms)):
            if ci == cm or ci not in inv:
                continue
            dr = inv[ci]
            if dr == mr:
                continue
            s = ccdc_syms[ci]
            hetero = s in _DONOR_ELEMS and s != "C"
            if not (hetero or dr in ml_don.get(mr, ())):
                continue
            d = _dist(ccdc_P[cm], ccdc_P[ci])
            if not (0.5 < d <= min(_COORD_CAP, _COORD_TOL * (rM + _COV.get(s, 0.9)))):
                continue
            cand.add(dr)
        dons = []
        for dr in cand:
            if imap_build is not None and dr not in imap_build:
                continue
            # APEX: keep unless a bonded non-metal neighbour is clearly closer to the metal (2nd-sphere).
            behind = any(nb != mr and _dm(nb) < _dm(dr) - _APEX_TOL for nb in adj.get(dr, ()))
            if not behind:
                dons.append(dr)
        if len(dons) >= 2:
            out[mr] = sorted(dons)
    return out

# ===================================================================================================
# 2026-09-24: ARRANGEMENT UP TO GRAPH AUTOMORPHISM.  The build map (rdkit -> build xyz) and the
# crystal map (rdkit -> crystal xyz) are INDEPENDENT graph isomorphisms; on a symmetric ligand set
# (a MoBr4(py)2 crystal: four equivalent Br) each picks its OWN automorphism, so rdkit "Br3" is one
# physical bromide in the build and ANOTHER in the crystal -- and the Br-Mo-N pair reads as a 90-deg
# cis<->trans "swap" although the crystal's cis isomer IS built (ccdc_isomer_realized True,
# arrangement_realized False).  The docstring claim "either choice gives the SAME classification" is
# false as soon as the equivalent donors sit in DIFFERENT positions relative to a third donor.
# Cure (universal, no per-ligand knowledge): a frame reproduces the crystal arrangement iff SOME
# automorphism of the SMILES heavy-atom graph maps the build's donor pattern onto the crystal's.  The
# automorphisms are enumerated on the graph REDUCED to the atoms that lie on paths between terminals
# (metals + donors): every terminal-free side of a cut vertex (pendant phenyls, methyls, a monodentate
# pyridine's ring) is dropped, so the group is the DONOR-PERMUTATION group (chelate constraints kept:
# a bipy can only flip as a whole).  Per frame the swap list is taken for the automorphism with the
# smallest worst deviation (fewest swaps as tie-break).  Env-gated DELFIN_EYE_ARR_AUTOMORPHISM (0 =
# byte-identical to before).  Cap on distinct terminal permutations + wall clock so a 12-halide
# cluster cannot stall the eye.
# ===================================================================================================
_ARR_AUTO_CAP = int(os.environ.get("DELFIN_EYE_ARR_AUTOMORPHISM_CAP", "4000"))
_ARR_AUTO_SECONDS = float(os.environ.get("DELFIN_EYE_ARR_AUTOMORPHISM_SECONDS", "3.0"))


def _arr_automorphism_on():
    return os.environ.get("DELFIN_EYE_ARR_AUTOMORPHISM", "0") == "1"


def _reduce_to_terminal_paths(adj, terminals):
    """Atoms kept = terminals + every atom that lies on some path between two terminals.  An atom is
    dropped iff it sits in a terminal-free connected component of G - c for some cut vertex c (or in a
    terminal-free component of G itself).  O(V * (V + E)); molecules are small."""
    nodes = set(adj)
    for t in terminals:
        nodes.add(t)
    if not nodes:
        return set()
    drop = set()
    # terminal-free components of G itself
    seen = set()
    for s in nodes:
        if s in seen:
            continue
        comp = {s}; stack = [s]; seen.add(s)
        while stack:
            u = stack.pop()
            for w in adj.get(u, ()):
                if w not in seen:
                    seen.add(w); comp.add(w); stack.append(w)
        if not (comp & terminals):
            drop |= comp
    live = nodes - drop
    for c in sorted(live):                                       # candidate cut vertex
        rest = live - {c}
        seen = set()
        for s in rest:
            if s in seen:
                continue
            comp = {s}; stack = [s]; seen.add(s)
            while stack:
                u = stack.pop()
                for w in adj.get(u, ()):
                    if w in rest and w not in seen:
                        seen.add(w); comp.add(w); stack.append(w)
            if not (comp & terminals):
                drop |= comp
    return live - drop


def donor_automorphisms(smi, metal_donors):
    """Distinct permutations of the TERMINAL atoms (metal rdkit idxs + their donor rdkit idxs) induced by
    automorphisms of the SMILES heavy-atom graph (elements matched, bond orders ignored -- arrangement
    is a topological notion; a Kekule choice must not break a symmetry).  Identity first.  [] when the
    graph cannot be built (callers then fall back to the identity = the old behaviour)."""
    if Chem is None or not smi or not metal_donors:
        return []
    try:
        import networkx as nx
        from networkx.algorithms import isomorphism as _nxiso
        import time as _time
    except Exception:
        return []
    m = Chem.MolFromSmiles(smi)
    if m is None:
        return []
    terminals = set(int(k) for k in metal_donors)
    for ds in metal_donors.values():
        terminals |= set(int(d) for d in ds)
    adj = _rdkit_heavy_adj(smi)
    keep = _reduce_to_terminal_paths(adj, terminals)
    if not keep:
        return []
    elem = {a.GetIdx(): a.GetSymbol() for a in m.GetAtoms()}
    G = nx.Graph()
    for a in keep:
        G.add_node(a, e=elem.get(a, "?"), t=(a in terminals))
    for a in keep:
        for b in adj.get(a, ()):
            if b in keep and a < b:
                G.add_edge(a, b)
    ident = {t: t for t in terminals}
    out = [ident]
    seen = {tuple(sorted(ident.items()))}
    GM = _nxiso.GraphMatcher(G, G, node_match=lambda x, y: x["e"] == y["e"] and x["t"] == y["t"])
    t0 = _time.time()
    try:
        for iso in GM.isomorphisms_iter():
            sig = {t: int(iso[t]) for t in terminals}
            key = tuple(sorted(sig.items()))
            if key not in seen:
                seen.add(key)
                out.append(sig)
                if len(out) >= _ARR_AUTO_CAP:
                    break
            if _time.time() - t0 > _ARR_AUTO_SECONDS:
                break
    except Exception:
        pass
    return out



# ===================================================================================================
# part (a): arrangement vs crystal -- one build frame
# ===================================================================================================
def check_arrangement(build_syms, build_P, smi, crystal_syms, crystal_P,
                      metal_donors=None, cmap=None, perms=None):
    """cis<->trans SWAPS between this build frame and the crystal, biggest-first.  Reuses a precomputed
    (metal_donors, cmap) when supplied (they are crystal-only -> constant across frames).  Returns an
    anomaly list [{type, where, detail, severity, dev, direction, m, l1, l2, build_ang, crystal_ang}].
    None when the SMILES cannot be placed on this build frame (not a DELFIN build).
    perms: terminal permutations from `donor_automorphisms`; the swap list of the automorphism
    with the smallest worst deviation (fewest swaps as tie-break) is returned.  None = identity only
    unless DELFIN_EYE_ARR_AUTOMORPHISM=1 (then computed here); [] = identity only."""
    if Chem is None:
        return []
    m = Chem.MolFromSmiles(smi)
    if m is None:
        return []
    build_P = np.asarray(build_P, float)
    crystal_P = np.asarray(crystal_P, float)
    imap = _structure_mapping(list(build_syms), build_P, smi, m)     # rdkit -> build xyz
    if imap is None:
        return None
    if cmap is None:
        bh = [(build_syms[i], build_P[i]) for i in range(len(build_syms)) if build_syms[i] != "H"]
        cmap = crystal_atom_mapping(smi, list(crystal_syms), crystal_P,
                                    [s for s, _ in bh], [p for _, p in bh])
    if not cmap:
        return []
    if metal_donors is None:
        metal_donors = _coord_donors_from_crystal(_metal_rdkit_idxs(smi), cmap,
                                                   list(crystal_syms), crystal_P, imap, smi=smi)
    if perms is None and _arr_automorphism_on():
        perms = donor_automorphisms(smi, metal_donors)
    if not perms:
        perms = [None]

    def _swaps_under(sig):
        cr = (lambda r: sig.get(r, r)) if sig else (lambda r: r)   # crystal-side atom under the automorphism
        anoms = []
        for mr, dons in metal_donors.items():
            if mr not in imap or cr(mr) not in cmap:
                continue
            for a in range(len(dons)):
                for b in range(a + 1, len(dons)):
                    l1, l2 = dons[a], dons[b]
                    if l1 not in imap or l2 not in imap or cr(l1) not in cmap or cr(l2) not in cmap:
                        continue
                    ba = _angle(build_P[imap[l1]], build_P[imap[mr]], build_P[imap[l2]])
                    ca = _angle(crystal_P[cmap[cr(l1)]], crystal_P[cmap[cr(mr)]], crystal_P[cmap[cr(l2)]])
                    if ba is None or ca is None:
                        continue
                    bc, cc = _cls(ba), _cls(ca)
                    if not (bc and cc) or bc == cc:
                        continue                                        # not a categorical cis<->trans swap
                    dev = abs(ba - ca)
                    if dev < _SWAP_DEV_MIN:
                        continue
                    s1 = build_syms[imap[l1]]; s2 = build_syms[imap[l2]]; ms = build_syms[imap[mr]]
                    anoms.append({
                        "type": "arrangement-swap",
                        "where": f"{ms}{imap[mr]}-{s1}{imap[l1]}/{s2}{imap[l2]}",
                        "detail": (f"{s1}-{ms}-{s2} is {bc} in the build ({ba:.0f} deg) but {cc} in the "
                                   f"crystal ({ca:.0f} deg) -- donor pair {dev:.0f} deg off (arrangement "
                                   f"{'trans-where-crystal-cis' if bc == 'trans' else 'cis-where-crystal-trans'})"),
                        "severity": round(dev / _SEV_SCALE, 2), "dev": round(dev, 1),
                        "direction": f"build-{bc}/crystal-{cc}",
                        "m": imap[mr], "l1": imap[l1], "l2": imap[l2],
                        "build_ang": round(ba, 1), "crystal_ang": round(ca, 1)})
        anoms.sort(key=lambda a: -a["dev"])
        return anoms

    best = None
    for sig in perms:
        an = _swaps_under(sig)
        key = (an[0]["dev"] if an else 0.0, len(an))
        if best is None or key < best[0]:
            best = (key, an)
        if key == (0.0, 0):
            break
    return best[1]


# ===================================================================================================
# part (b): group-theoretic completeness -- per metal, over the manifold
# ===================================================================================================
def _theory_count(geomcode, donor_labels, chelate_pairs):
    """The group-theoretic AUTHORITY: distinct arrangements of (geom, donor multiset) under the FULL
    point group (achiral -- Lambda/Delta merged; helicity is a SEPARATE axis) WITH the chelate cis-
    constraint applied (a chelate ring's two donors must stay cis, which REDUCES the count).  Reuses
    _polya_theory.count_isomers -- the SAME Burnside authority find_polya_completeness uses -- so the
    number is chelate-CORRECT, not the inflated chelate-free upper bound.  None on failure."""
    try:
        from delfin.weddell.detectors._polya_theory import count_isomers as _ci
        n_iso, _ = _ci(geomcode, list(donor_labels), list(chelate_pairs), achiral=True)
        return int(n_iso)
    except Exception:
        return None


def _chelate_pairs_for_donors(smi, metal_rdkit, dons):
    """frozensets of donor-LIST indices (into `dons`) that belong to the SAME ligand -- i.e. connected
    in the SMILES graph WITHOUT passing through the metal -> the cis chelate constraint for the Polya
    count.  A monodentate donor is its own group (no constraint)."""
    if not smi:
        return []
    adj = _rdkit_heavy_adj(smi)
    pos = {d: i for i, d in enumerate(dons)}
    comp = {}
    cid = 0
    for d in dons:
        if d in comp:
            continue
        stack = [d]; comp[d] = cid
        while stack:
            u = stack.pop()
            for w in adj.get(u, ()):
                if w == metal_rdkit or w in comp:
                    continue
                comp[w] = cid
                stack.append(w)
        cid += 1
    groups = defaultdict(list)
    for d in dons:
        groups[comp[d]].append(pos[d])
    pairs = []
    for g in groups.values():
        for a in range(len(g)):
            for b in range(a + 1, len(g)):
                pairs.append(frozenset((g[a], g[b])))
    return pairs


def _arrangement_fingerprint(donor_xyz, metal_xyz, donor_elems, fixed_geom=None, err_max=_FIT_ERR_MAX):
    """Group-theoretic canonical arrangement fingerprint from real 3D donor coords: read the donor
    ELEMENTS at the polyhedron's canonical vertices and canonicalise under its symmetry (does NOT
    collapse cis/trans -- an OH trans pair vs a cis pair give different canonical forms).  When
    `fixed_geom` is given the donors are aligned to THAT polyhedron (the crystal's), so every frame is
    fingerprinted in the SAME geometry -- this removes the cross-geometry over-count artifact (a
    homoleptic ML6 that classify_polyhedron flip-flops OH<->TPR across frames would otherwise read as 2
    'arrangements' when there is only 1).  Returns (geomcode, fingerprint_tuple_or_None, fit_err)."""
    try:
        from delfin.weddell.detectors.find_isomer_coverage_named import (classify_polyhedron, _build_canonical_form,
                                                GEOM_UNIT, _refine_alignment)
    except Exception:
        return None, None, None
    donor_xyz = np.asarray(donor_xyz, float)
    if len(donor_xyz) < 2:
        return None, None, None
    if fixed_geom is not None:
        if fixed_geom not in GEOM_UNIT or len(GEOM_UNIT[fixed_geom]) != len(donor_xyz):
            return fixed_geom, None, None
        centred = donor_xyz - np.asarray(metal_xyz, float)
        nn = np.linalg.norm(centred, axis=1, keepdims=True); nn[nn < 1e-9] = 1.0
        try:
            err, perm = _refine_alignment(centred / nn, GEOM_UNIT[fixed_geom])
        except Exception:
            return fixed_geom, None, None
        geom = fixed_geom
    else:
        try:
            geom, err, perm = classify_polyhedron(donor_xyz, np.asarray(metal_xyz, float),
                                                  cn_hint=len(donor_xyz))
        except Exception:
            return None, None, None
    err = float(err)
    if geom not in GEOM_UNIT or len(GEOM_UNIT[geom]) != len(donor_xyz) or err > err_max:
        return geom, None, round(err, 3)
    types = [donor_elems[int(perm[i])] for i in range(len(donor_xyz))]
    try:
        cf = _build_canonical_form(geom, types)
    except Exception:
        return geom, None, round(err, 3)
    return geom, cf, round(err, 3)


def _frame_donor_geometry(frame_syms, frame_P, mr, dons, imap):
    """(donor_xyz, metal_xyz, donor_elems) for one metal in one frame, using the crystal-defined donor
    set mapped onto this frame.  None if the metal / any donor is unmapped."""
    if mr not in imap or any(d not in imap for d in dons):
        return None
    frame_P = np.asarray(frame_P, float)
    dxyz = np.array([frame_P[imap[d]] for d in dons])
    mxyz = frame_P[imap[mr]]
    delems = [frame_syms[imap[d]] for d in dons]
    return dxyz, mxyz, delems


# ===================================================================================================
# manifold aggregation (validate row)
# ===================================================================================================
def manifold_arrangement(frames, smi, ccdc_syms=None, ccdc_P=None):
    """Manifold-wide arrangement verdict (validate columns).

    frames: list of (syms, P) per build frame.  ccdc_*: the crystal metal fragment (anchors truth).

    DIVERSITY-SAFE: `arrangement_worst_dev` is BEST-of (min over frames) of the frame's worst
    cis<->trans-swap-vs-crystal deviation -- 0 iff SOME frame reproduces the crystal's arrangement, so
    legitimate alternative isomers on other frames do NOT inflate it.  Completeness (n_theory /
    n_realized / missing / overcount) is group-theoretic (Polya authority + canonical fingerprints)."""
    empty = {
        "arrangement_worst_dev": None, "arrangement_worst_where": None,
        "arrangement_worst_dir": None, "arrangement_realized": None,
        "arrangement_n_theory": None, "arrangement_n_realized": None,
        "arrangement_missing": None, "arrangement_overcount": None,
        "arrangement_complete": None, "arrangement_n_donor_pairs": 0,
    }
    if Chem is None or ccdc_syms is None or ccdc_P is None or not frames:
        return empty
    ccdc_P = np.asarray(ccdc_P, float)
    # crystal-only precompute (constant across frames): correspondence + coordination sphere.
    bs, bP = frames[0]
    bh = [(bs[i], np.asarray(bP)[i]) for i in range(len(bs)) if bs[i] != "H"]
    cmap = crystal_atom_mapping(smi, list(ccdc_syms), ccdc_P,
                                [s for s, _ in bh], [p for _, p in bh])
    if not cmap:
        return empty
    m0 = Chem.MolFromSmiles(smi)
    imap0 = _structure_mapping(list(bs), np.asarray(bP, float), smi, m0) if m0 is not None else None
    metal_donors = _coord_donors_from_crystal(_metal_rdkit_idxs(smi), cmap, list(ccdc_syms), ccdc_P,
                                              imap0, smi=smi)
    if not metal_donors:
        return empty
    n_pairs = sum(len(d) * (len(d) - 1) // 2 for d in metal_donors.values())
    _perms = donor_automorphisms(smi, metal_donors) if _arr_automorphism_on() else None   # automorphism switch

    # ---- part (a): best-of worst cis<->trans swap vs crystal --------------------------------------
    best = None                                                  # (worst_dev, where, dir) minimised over frames
    n_frames_with_swap = 0
    for syms, P in frames:
        an = check_arrangement(list(syms), np.asarray(P, float), smi, list(ccdc_syms), ccdc_P,
                               metal_donors=metal_donors, cmap=cmap, perms=_perms)
        if an is None:
            continue
        if an:
            n_frames_with_swap += 1
            top = an[0]
            cand = (top["dev"], top["where"], top["direction"])
        else:
            cand = (0.0, None, None)                             # this frame matches the crystal arrangement
        if best is None or cand[0] < best[0]:
            best = cand
        if best[0] == 0.0:
            break                                               # some frame already reproduces it -> best possible

    # ---- part (b): group-theoretic completeness (crystal geometry fixed; chelate-aware Polya) ------
    # The CRYSTAL classifies the reference geometry per metal; N_theory = chelate-constrained Burnside
    # count for THAT geometry; every frame is fingerprinted in the SAME geometry (no cross-geometry
    # over-count).  Arrangement completeness is WITHIN the crystal's polyhedron (OH-vs-TPR geometry
    # isomerism is a DIFFERENT axis).
    n_theory = 0
    theory_ok = False
    crystal_geom = {}                                          # metal_rdkit -> geom code (crystal fit)
    crystal_fp = {}                                           # metal_rdkit -> crystal canonical arrangement
    fps_by_metal = defaultdict(set)                            # metal_rdkit -> {realised arrangements}
    cmap_pos = {r: c for r, c in cmap.items()}
    for mr, dons in metal_donors.items():
        cg = _frame_donor_geometry(list(ccdc_syms), ccdc_P, mr, dons, cmap_pos)
        if cg is None:
            continue
        geomc, cf, _err = _arrangement_fingerprint(*cg)         # free classification of the crystal
        if geomc is None:
            continue
        crystal_geom[mr] = geomc
        if cf is not None:
            crystal_fp[mr] = cf
        chel = _chelate_pairs_for_donors(smi, mr, dons)
        nt = _theory_count(geomc, cg[2], chel)
        if nt is not None and nt > 0:
            n_theory += nt
            theory_ok = True
    for syms, P in frames:
        mo = Chem.MolFromSmiles(smi)
        im = _structure_mapping(list(syms), np.asarray(P, float), smi, mo) if mo is not None else None
        if im is None:
            continue
        for mr, dons in metal_donors.items():
            if mr not in crystal_geom:
                continue
            fg = _frame_donor_geometry(list(syms), np.asarray(P, float), mr, dons, im)
            if fg is None:
                continue
            _g, cf, _e = _arrangement_fingerprint(*fg, fixed_geom=crystal_geom[mr])
            if cf is not None:
                fps_by_metal[mr].add(cf)
    n_realized = sum(len(v) for v in fps_by_metal.values()) if fps_by_metal else None
    # crystal arrangement realised (fingerprint cross-check to part (a)'s swap signal)
    xtal_fp_realized = None
    if crystal_fp:
        xtal_fp_realized = all(crystal_fp.get(mr) in fps_by_metal.get(mr, set()) for mr in crystal_fp)

    worst_dev = best[0] if best is not None else None
    realized = (worst_dev is not None and worst_dev < _SWAP_DEV_MIN)
    missing = overcount = complete = None
    if theory_ok and n_realized is not None:
        missing = max(0, n_theory - n_realized)
        overcount = max(0, n_realized - n_theory)
        complete = bool(missing == 0 and realized)
    elif worst_dev is not None:
        # ⚠ 2026-08-08 CORRECTED.  This used to read `missing = 0 if realized else 1` and
        # `complete = bool(realized)` -- "anchor missing to the crystal deficit".  That reinterprets
        # "the CRYSTAL's arrangement is present" as "the manifold is COMPLETE".
        # Two different statements, and the second cannot be made without a Polya target value.
        #
        # MEASURED, a historical run over 970 systems: 119 without a target value, 77 of them with
        # arrangement_complete=TRUE.  In the champion of that day 28 of 316 scored.  Roughly 8 %
        # were acquitted without a reference.  Noticed on a Mn Schiff-base crystal
        # (O2N4, CN6): arrangement_missing=0 and complete=true, while the CCDC-anchored
        # measure said n_isomers_missing=2 -- BOTH isomers were missing.
        #
        # The field is documented in the eye itself as "group-theoretic arrangements the manifold LACKS".
        # Without a group count the right answer is UNKNOWN, not zero --
        # exactly the rule the optimisation loop already applies to its axes: "Absence of a
        # measurement is not evidence of no regression."
        #
        # The crystal signal is not lost: it stands unchanged in
        # `arrangement_realized` and in the ccdc_* fields, which the gate reads anyway.
        missing = None
        complete = None          # without a target value completeness is UNKNOWN, not true
    return {
        "arrangement_worst_dev": (round(worst_dev, 1) if worst_dev is not None else None),
        "arrangement_worst_where": (best[1] if best is not None else None),
        "arrangement_worst_dir": (best[2] if best is not None else None),
        "arrangement_realized": (bool(realized) if worst_dev is not None else None),
        "arrangement_n_theory": (n_theory if theory_ok else None),
        "arrangement_n_realized": n_realized,
        "arrangement_missing": missing,
        "arrangement_overcount": overcount,
        "arrangement_complete": complete,
        "arrangement_n_donor_pairs": n_pairs,
        **({"arrangement_n_perms": len(_perms)} if _perms is not None else {}),   # only when the switch is on
        "arrangement_xtal_fp_realized": xtal_fp_realized,
        "arrangement_n_frames_swapped": n_frames_with_swap,
    }


# ===================================================================================================
# inspect (frame 0)
# ===================================================================================================
def inspect_arrangement(build_syms, build_P, smi, ccdc_full_syms=None, ccdc_full_P=None):
    """The ARRANGEMENT verdict for inspect (frame 0): biggest-first swap list + header.  Anchors to the
    crystal metal fragment when supplied.  Returns {anoms, n_pairs, have_crystal}."""
    if ccdc_full_syms is None or ccdc_full_P is None:
        return {"anoms": [], "n_pairs": 0, "have_crystal": False}
    fs, fp = extract_crystal_fragment(ccdc_full_syms, ccdc_full_P, build_syms)
    if fs is None:
        return {"anoms": [], "n_pairs": 0, "have_crystal": False}
    fp = np.asarray(fp, float)
    bh = [(build_syms[i], np.asarray(build_P, float)[i]) for i in range(len(build_syms))
          if build_syms[i] != "H"]
    cmap = crystal_atom_mapping(smi, fs, fp, [s for s, _ in bh], [p for _, p in bh])
    md = _coord_donors_from_crystal(_metal_rdkit_idxs(smi), cmap, fs, fp,
                                    _structure_mapping(list(build_syms), np.asarray(build_P, float),
                                                       smi, Chem.MolFromSmiles(smi)) if Chem else None,
                                    smi=smi)
    n_pairs = sum(len(d) * (len(d) - 1) // 2 for d in md.values())
    an = check_arrangement(list(build_syms), np.asarray(build_P, float), smi, fs, fp,
                           metal_donors=md, cmap=cmap)
    return {"anoms": an or [], "n_pairs": n_pairs, "have_crystal": True}


# ===================================================================================================
# CLI -- two-sided verification (dev / evidence; the eye verdict travels via eye.py)
# ===================================================================================================
def _read_xyz_single(path):
    from delfin.weddell.detectors.csd_rmsd_best_isomer import parse_xyz_single
    from pathlib import Path
    at = parse_xyz_single(Path(path))
    return [s for s, _ in at], np.array([p for _, p in at])


def _read_frames(path):
    from delfin.weddell.detectors.csd_rmsd_best_isomer import parse_xyz_multiframe
    out = []
    for _lbl, at in parse_xyz_multiframe(path):
        out.append(([s for s, _ in at], np.array([p for _, p in at])))
    return out


def _crystal_fragment(ccdc_path, build_syms):
    from delfin.weddell.detectors.csd_rmsd_best_isomer import parse_xyz_single, extract_metal_fragment, heavy_only
    from collections import Counter as _C
    from pathlib import Path
    csd = parse_xyz_single(Path(ccdc_path))
    frag = heavy_only(extract_metal_fragment(csd, _C(s for s in build_syms if s != "H")))
    return [s for s, _ in frag], np.array([p for _, p in frag])


if __name__ == "__main__":
    from delfin.weddell import _config
    _BATCH = _config.smiles_pool()          # <id>|<SMILES> (or <id>;<SMILES>) pool file, may be None

    def _smiles_of(rid):
        if not _BATCH:
            sys.exit("no SMILES pool configured: set WEDDELL_SMILES_POOL to an <id>|<SMILES> file")
        return _config.smiles_for(rid, _BATCH)

    cmd = sys.argv[1] if len(sys.argv) > 1 else "help"

    if cmd == "check":
        # check <build_xyz> <rid> <ccdc_dir> [--dump]
        build_xyz, rid, ccdc_dir = sys.argv[2], sys.argv[3], sys.argv[4]
        smi = _smiles_of(rid)
        frames = _read_frames(build_xyz)
        cpath = os.path.join(ccdc_dir, rid + ".xyz")
        cs = cP = None
        if os.path.exists(cpath):
            cs, cP = _crystal_fragment(cpath, frames[0][0])
        res = manifold_arrangement(frames, smi, cs, cP)
        print(f"{rid}: {res}")
        if "--dump" in sys.argv and cs is not None:
            ins = inspect_arrangement(frames[0][0], frames[0][1], smi, *_read_xyz_single(cpath))
            print(f"  frame-0 donor-pairs={ins['n_pairs']} swaps={len(ins['anoms'])}")
            for a in ins["anoms"]:
                print(f"    [{a['type']}] {a['where']:26} dev={a['dev']:.0f} sev={a['severity']:.2f}  "
                      f"{a['detail']}")
        if "--angles" in sys.argv and cs is not None:
            # EVERY donor-pair angle (build vs crystal), all frames -- verification transparency.
            fs, fp = extract_crystal_fragment(*_read_xyz_single(cpath), cs)
            cmap = crystal_atom_mapping(smi, fs, fp, *zip(*[(frames[0][0][i], frames[0][1][i])
                                        for i in range(len(frames[0][0])) if frames[0][0][i] != "H"]))
            md = _coord_donors_from_crystal(_metal_rdkit_idxs(smi), cmap, fs, fp, smi=smi)
            for fi, (syms, P) in enumerate(frames):
                im = _structure_mapping(list(syms), np.asarray(P, float), smi, Chem.MolFromSmiles(smi))
                print(f"  --- frame {fi} ---")
                for mr, dons in md.items():
                    for a in range(len(dons)):
                        for b in range(a + 1, len(dons)):
                            l1, l2 = dons[a], dons[b]
                            if any(x not in im or x not in cmap for x in (mr, l1, l2)):
                                continue
                            ba = _angle(P[im[l1]], P[im[mr]], P[im[l2]])
                            ca = _angle(fp[cmap[l1]], fp[cmap[mr]], fp[cmap[l2]])
                            tag = " <== SWAP" if (_cls(ba) and _cls(ca) and _cls(ba) != _cls(ca)) else ""
                            print(f"    {syms[im[l1]]}{im[l1]}-{syms[im[mr]]}{im[mr]}-{syms[im[l2]]}{im[l2]}"
                                  f"  build={ba:6.1f} ({_cls(ba)})  crystal={ca:6.1f} ({_cls(ca)}){tag}")

    elif cmd == "crystal":
        # crystal <rid> <ccdc_dir> -- the crystal's OWN coordination sphere + arrangement fingerprint
        rid, ccdc_dir = sys.argv[2], sys.argv[3]
        smi = _smiles_of(rid)
        cs, cP = _read_xyz_single(os.path.join(ccdc_dir, rid + ".xyz"))
        fs, fp = extract_crystal_fragment(cs, cP, cs)
        cmap = crystal_atom_mapping(smi, fs, fp)
        md = _coord_donors_from_crystal(_metal_rdkit_idxs(smi), cmap, fs, fp, smi=smi)
        print(f"{rid}  n_metals={len(md)}  smi={smi}")
        for mr, dons in md.items():
            cg = _frame_donor_geometry(fs, fp, mr, dons, {r: c for r, c in cmap.items()})
            geomc, cf, err = _arrangement_fingerprint(*cg) if cg else (None, None, None)
            delems = cg[2] if cg else []
            chel = _chelate_pairs_for_donors(smi, mr, dons)
            nt = _theory_count(geomc, delems, chel) if geomc else None
            print(f"  metal rdkit#{mr}  CN={len(dons)}  donors={Counter(delems)}  geom={geomc} "
                  f"(fit_err={err})  n_chelate_pairs={len(chel)}  n_theory(Polya,chelate-aware)={nt}  "
                  f"fp={cf}")

    elif cmd == "verify":
        # TWO-SIDED evidence.
        #   --fire   <rids>  builds/<rid>.xyz vs crystal -> count systems whose manifold NEVER
        #                    reproduces the crystal arrangement (a real arrangement miss), biggest-first.
        #   --silent <rids>  the crystal's OWN structure as the "build" -> must have NO swap (build:=crystal
        #                    -> 0 deviation); counts FALSE fires (target 0).
        builds = sys.argv[sys.argv.index("--builds") + 1]
        ccdc = sys.argv[sys.argv.index("--ccdc") + 1]
        if "--fire" in sys.argv:
            rids = [l.strip() for l in open(sys.argv[sys.argv.index("--fire") + 1]) if l.strip()]
            swaps = []; deficits = []; overs = []
            n_ok = n_skip = n_err = 0
            for rid in rids:
                smi = _smiles_of(rid)
                bx = os.path.join(builds, rid + ".xyz")
                cx = os.path.join(ccdc, rid + ".xyz")
                if not (smi and os.path.exists(bx) and os.path.exists(cx)):
                    n_skip += 1
                    continue
                frames = _read_frames(bx)
                cs, cP = _crystal_fragment(cx, frames[0][0])
                try:
                    res = manifold_arrangement(frames, smi, cs, cP)
                except Exception as e:
                    n_err += 1
                    print(f"  [err] {rid}: {e}")
                    continue
                if res["arrangement_worst_dev"] is None:
                    n_skip += 1
                    continue
                n_ok += 1
                # (1) ARRANGEMENT SWAP: no frame reproduces the crystal arrangement (a wrong arrangement).
                if res["arrangement_realized"] is False and res["arrangement_worst_dev"] >= _SWAP_DEV_MIN:
                    swaps.append((res["arrangement_worst_dev"], rid, res))
                # (2) COMPLETENESS DEFICIT: crystal arrangement realised but a group-theoretic isomer missing.
                elif (res["arrangement_missing"] or 0) > 0:
                    deficits.append(((res["arrangement_missing"], res["arrangement_n_theory"] or 0), rid, res))
                # (3) OVER-COUNT: manifold made MORE distinct arrangements than group theory allows.
                if (res["arrangement_overcount"] or 0) > 0:
                    overs.append((res["arrangement_overcount"], rid, res))
            swaps.sort(reverse=True); deficits.sort(reverse=True); overs.sort(reverse=True)
            print(f"=== FIRE side ({n_ok} scored, {n_skip} unscorable, {n_err} err) ===")
            print(f"(1) ARRANGEMENT SWAP (no frame reproduces the crystal arrangement): {len(swaps)}")
            for dev, rid, r in swaps:
                print(f"    {rid:9} worst_dev={dev:5.0f} deg  {str(r['arrangement_worst_where']):26} "
                      f"[{r['arrangement_worst_dir']}]  n_theory={r['arrangement_n_theory']} "
                      f"n_realized={r['arrangement_n_realized']} missing={r['arrangement_missing']}")
            print(f"(2) COMPLETENESS DEFICIT (crystal arrangement realised, a Polya isomer missing): "
                  f"{len(deficits)}  (biggest-first)")
            for (miss, nth), rid, r in deficits[:40]:
                print(f"    {rid:9} missing={miss} of n_theory={nth}  n_realized={r['arrangement_n_realized']}"
                      f"  geom_pairs={r['arrangement_n_donor_pairs']}")
            print(f"(3) OVER-COUNT (build made > group-theoretic # arrangements): {len(overs)}")
            for ov, rid, r in overs[:20]:
                print(f"    {rid:9} overcount={ov}  n_realized={r['arrangement_n_realized']} "
                      f"n_theory={r['arrangement_n_theory']}")
        if "--silent" in sys.argv:
            rids = [l.strip() for l in open(sys.argv[sys.argv.index("--silent") + 1]) if l.strip()]
            n_ok = n_fire = 0
            offenders = []
            for rid in rids:
                smi = _smiles_of(rid)
                cx = os.path.join(ccdc, rid + ".xyz")
                if not (smi and os.path.exists(cx)):
                    continue
                cs, cP = _read_xyz_single(cx)
                fs, fp = extract_crystal_fragment(cs, cP, cs)
                if fs is None:
                    continue
                # crystal-as-build: one "frame" == the crystal fragment itself -> must be swap-free.
                res = manifold_arrangement([(list(fs), np.asarray(fp, float))], smi, fs, fp)
                if res["arrangement_worst_dev"] is None:
                    continue
                n_ok += 1
                if res["arrangement_worst_dev"] >= _SWAP_DEV_MIN:
                    n_fire += 1
                    offenders.append((rid, res["arrangement_worst_dev"], res["arrangement_worst_where"]))
            print(f"=== SILENT side (crystal-vs-itself): {n_fire}/{n_ok} crystals false-fire "
                  f"(target 0) ===")
            for rid, dev, where in offenders[:40]:
                print(f"  FALSE-FIRE {rid}: worst_dev={dev:.0f} deg at {where}")

    else:
        print("usage: find_arrangement.py {check <build_xyz> <rid> <ccdc_dir> [--dump] | "
              "crystal <rid> <ccdc_dir> | verify --builds D --ccdc D [--fire f] [--silent f]}")
