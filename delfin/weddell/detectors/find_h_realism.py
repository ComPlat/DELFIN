#!/usr/bin/env python3
"""find_h_realism.py -- H-REALISM axis (SMILES-anchored per-hydrogen parent identity, BIDIRECTIONAL).

THE GAP (chemist 2026-07-16): DELFIN builds "oft unrealistische Hs, teils dissoziiert" -- an organic
H (C-H / N-H / O-H) torn off its parent, sitting at an unrealistic distance, or bonded to the WRONG
parent.  The landed `torn_ligand_bonds` (tools/eye_integrity.py) SKIPS hydrides and runs on the
HEAVY-atom graph only (no AddHs), and every geometry H-detector (find_xh_integrity `orphan`,
find_h_anomaly `ORPHAN_H`, eye_integrity `flying_h`) RE-HOMES each H to its NEAREST heavy atom -- so a
C-H torn off its true parent and re-attached (or flown) near a DIFFERENT heavy atom looks valid.
`proton_state.py` is the only SMILES-H-count check but is scoped to `_HETERO = {N,O,S}` -- CARBON is
excluded.  Consequently three organic-H defects go UNSEEN:
  * DISSOCIATED   -- an H present in the file but beyond covalent range of EVERY non-metal heavy atom
                     (a flying / torn C-H/N-H/O-H).  Its true parent is left one H short.
  * MISSING/EXTRA -- the SMILES prescribes N hydrogens on a parent (RDKit GetTotalNumHs, incl. carbon)
                     but the build realises fewer (missing) or more (extra/over-hydrogenated).
  * MIS-PARENTED  -- an H bonded (within range) to a heavy atom the SMILES says has ZERO H, or an H
                     that migrated from a deficit parent to a surplus one (wrong parent).

DUAL GROUND TRUTH:
  (a) the SMILES defines HOW MANY H sit on WHICH parent -- the TOPOLOGY truth (RDKit `GetTotalNumHs`
      per heavy atom; identity heavy map -> graph-iso fallback ties each RDKit atom to its build
      atom).  This is authoritative and license-clean (the SMILES is the build INPUT).
  (b) the CCDC crystal is a SOFT cross-check ONLY -- X-ray H positions are poorly determined
      ("XRD-H-Grenze"): a real crystal's C-H refines to ~0.95-1.10 A (electron-density shortened).
      So the band TOLERATES ground-truth H uncertainty -- a normal 0.1-0.3 A thermal / placement
      difference NEVER fires; only GROSS defects do (a flying H beyond ~1.45x the covalent-radii sum,
      a wrong parent, a missing / extra H).  Calibrated on clean CCDC so a good crystal is SILENT.

BIDIRECTIONAL / severity-ranked (biggest dissociation first): the four directions
{dissociated, missing, extra, mis-parented} are distinct -- not a one-sided never-firing metric.
Metal hydride / agostic H (nearest heavy is a metal within the hydride band) are CEDED to the
metal-sphere axes, exactly as `torn_ligand_bonds` does -- this axis is ORGANIC-H only.

READ-ONLY / informational (like the M-L bond-length axis): env-gated DELFIN_EYE_H_REALISM -> byte-
identical when off; NOT folded into the gate.
"""
from __future__ import annotations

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

# Reuse the SAME covalent-radii table + metal set the RMSD scorer / M-L axis use, so bond perception
# is byte-identical across the eye.  Reuse the M-L axis's heavy-atom mapping (identity -> graph iso) so
# the SMILES<->build atom correspondence is IDENTICAL to the landed axis (no drift).
from delfin.weddell.detectors.csd_rmsd_best_isomer import COV_R as _COV, METALS as _MET   # noqa: E402
from delfin.weddell.detectors.find_ml_bond_length import _identity_heavy_map, _full_graph_mapping  # noqa: E402
from delfin.crystaltables import table  # noqa: E402

# ---- thresholds (calibrated XRD-silent on clean CCDC; fire only on GROSS organic-H defects) --------
# An H whose nearest non-metal heavy is beyond FLY_FAC x (r_parent + r_H) (and the absolute floor) has
# FLOWN off its parent.  For C-H (sum 1.07) -> 1.55 A, N-H (1.02) -> 1.48, O-H (0.97) -> 1.45.  Well
# above the X-ray soft band (0.95-1.10) and a merely stretched X-H (~1.3) -- only a torn / dissociated
# H fires (aligns with eye_integrity `_FLYING_H_FAC` 1.35 + find_xh_integrity `ORPHAN_PARENT_MAX` 1.6,
# but a touch tighter-by-element and SMILES-parent-aware).
_FLY_FAC = 1.45
_FLY_ABS = 1.45             # AND absolute (A): a soft ~1.0-1.15 X-ray / build X-H can NEVER fly
# An H within HYDRIDE_FAC x (r_M + r_H) of a metal is a plausible hydride / agostic -> CEDE to the
# metal-sphere axes (this axis is organic-H only), mirroring eye_integrity `_HYDRIDE_FAC`.
_HYDRIDE_FAC = 1.30

# --- GEOMETRIC FLOORS, measured 2026-07-29 on 296952 H-complete CCDC crystals (10.07 M hydrogens).
# Each is the ZERO-FALSE-FIRE line: no crystal hydrogen in the whole set lies past it.  Deliberately
# NOT the p0.1 band edge -- these are the "cannot exist" floors, so they can gate without a single
# false alarm.  The graded p0.1/p99.9 bands per signature bin are a separate, later step.
_H_MIN_BOND = table("find_h_realism._H_MIN_BOND", default=0.70,
                    generator={"cod": "delfin.weddell.detectors.find_h_realism",
                               "csd": None},
                    source="CSD-legacy",
                    what="X-H floor below which no crystal hydrogen lies (A; 296952 H-complete CCDC crystals)")
_H_MIN_CLEAR_DEF = table("find_h_realism._H_MIN_CLEAR_DEF", default=0.42,
                         generator={"cod": "delfin.weddell.detectors.find_h_realism",
                                    "csd": None},
                         source="CSD-legacy",
                         what="unlisted parent element -> the most permissive measured clearance floor (d/(vdW+vdW))")
_H_MIN_HXH = {"C": 13.8, "N": 49.3, "O": 83.3}          # deg, H-X-H
_H_MIN_HXY = {"C": 2.3, "N": 1.8, "O": 3.8}             # deg, H-X-Y (Y = heavy neighbour of X)
_H_MIN_CLEAR = {"C": 0.48, "N": 0.47, "O": 0.44, "B": 0.42}   # d / (vdW + vdW), non-bonded
_H_MIN_CLEAR_DEF = 0.42     # unlisted parent element -> the most permissive measured floor


def _vdw(sym):
    """van-der-Waals radius (A).  Shared with the clash axis so both speak the same units."""
    try:
        from .find_inter_ligand_clash import _VDW_RADII       # type: ignore
    except Exception:
        try:
            from delfin.weddell.detectors.find_inter_ligand_clash import _VDW_RADII    # type: ignore
        except Exception:
            _VDW_RADII = {}
    return _VDW_RADII.get(sym, 1.7)


def _covsum2(a, b):
    """Covalent-radius sum for a heteroatomic pair (the module's _covsum is X-H only)."""
    return _COV.get(a, 0.76) + _COV.get(b, 0.76)


def _angle_deg(p_a, p_b, p_c):
    """Angle A-B-C in degrees, or None if a leg is degenerate."""
    v1 = np.asarray(p_a, float) - np.asarray(p_b, float)
    v2 = np.asarray(p_c, float) - np.asarray(p_b, float)
    n1 = float(np.linalg.norm(v1)); n2 = float(np.linalg.norm(v2))
    if n1 < 1e-6 or n2 < 1e-6:
        return None
    return float(np.degrees(np.arccos(max(-1.0, min(1.0, float(np.dot(v1, v2)) / (n1 * n2))))))
# severity scales
_SEV_FLY = 0.45            # dissociation severity = (d_nearest - covalent_sum) / this  (2.4 A C-H -> ~3.0)
_SEV_MISSING = 2.6         # a whole organic C-H absent (H otherwise fully modelled) -- unambiguous
_SEV_IMPOSSIBLE = 3.0      # an over-valence crammed atom (C >4 H): physically impossible -- the crush
_SEV_MISPARENT = 2.4       # a TRACED migrated H (sits on a wrong parent whose slot is full, with its
                           # true parent -- a deficit atom -- right next to it)
_MISS_GATE = 0.95          # fire a standalone carbon-missing ONLY when >= this fraction of the SMILES-
                           # implied organic H are present (a build has ~1.0; an XRD crystal that omits
                           # O-H / disordered H falls below -> the missing check stays SILENT there)
_MAX_EMIT = 40             # cap the per-frame anomaly list (severity-sorted, biggest-first)

# Physical H valence ceiling per element -- got > this is IMPOSSIBLE (a crushed / fused ring piling
# H onto one atom), never a SMILES-perception artifact, so XRD-silent by construction.
_VALENCE_MAX = {"C": 4, "N": 4, "O": 3, "S": 4, "P": 5, "B": 4, "Si": 4, "Se": 3, "As": 4,
                "F": 1, "Cl": 1, "Br": 1, "I": 1}


# ===================================================================================================
# geometry helpers
# ===================================================================================================
def _dist(a, b):
    return float(np.linalg.norm(np.asarray(a, float) - np.asarray(b, float)))


def _covsum(el):
    return _COV.get(el, 0.9) + _COV["H"]


def _fly_threshold(el):
    return max(_FLY_FAC * _covsum(el), _FLY_ABS)


# ===================================================================================================
# SMILES ground truth (part a): how many H on which parent
# ===================================================================================================
def expected_h_from_smiles(smi):
    """(mol, {rdkit_idx: n_h}, {rdkit_idx: element}) -- the SMILES-implied H count per heavy atom
    (RDKit `GetTotalNumHs`, implicit + explicit, incl. CARBON).  (None, None, None) if the SMILES
    cannot be parsed."""
    if Chem is None:
        return None, None, None
    m = Chem.MolFromSmiles(smi)
    if m is None:
        return None, None, None
    exp, sym = {}, {}
    for a in m.GetAtoms():
        i = a.GetIdx()
        sym[i] = a.GetSymbol()
        try:
            exp[i] = int(a.GetTotalNumHs(includeNeighbors=True))
        except Exception:
            exp[i] = int(a.GetTotalNumHs())
    return m, exp, sym


def _heavy_map(syms, P, smi, mol):
    """rdkit atom idx -> xyz heavy-atom index for THIS structure (build or crystal fragment): identity
    fast-path (heavy element order == RDKit, the DELFIN build norm) -> full heavy graph isomorphism
    (robust to reordering / metal-first builds).  None if neither maps.  Reuses the M-L axis helpers so
    the correspondence is identical across the eye."""
    im = _identity_heavy_map(list(syms), mol)
    if im is not None:
        return im
    return _full_graph_mapping(smi, list(syms), np.asarray(P, float))


# ===================================================================================================
# THE CHECK -- per structure (one frame)
# ===================================================================================================
def check_h_realism(syms, P, smi):
    """Per SMILES-implied hydrogen, is it REALISED on its CORRECT parent within covalent range?
    Returns a severity-sorted (biggest-first) anomaly list; None only when the SMILES cannot be placed
    on this structure (not a DELFIN build & no matching fragment).  Empty list = every H realised.

    Anomaly schema (bidirectional -- `direction` in {dissociated, missing, extra, mis-parented}):
      {type, where, detail, severity, direction, h_idx, parent, d}.
    """
    if Chem is None:
        return []
    mol, exp_h, rd_sym = expected_h_from_smiles(smi)
    if mol is None:
        return []
    syms = list(syms)
    P = np.asarray(P, float)
    hmap = _heavy_map(syms, P, smi, mol)                 # rdkit idx -> xyz heavy idx
    if hmap is None:
        return None                                      # cannot place the SMILES on this structure

    # expected H per BUILD heavy xyz index, ORGANIC only (skip metal parents -> hydrides ceded)
    exp_by_xyz, el_by_xyz = {}, {}
    for ridx, xidx in hmap.items():
        el = rd_sym[ridx]
        if el in _MET:
            continue
        exp_by_xyz[xidx] = exp_h.get(ridx, 0)
        el_by_xyz[xidx] = el

    heavy_idx = [i for i in range(len(syms)) if syms[i] != "H"]
    h_idx = [i for i in range(len(syms)) if syms[i] == "H"]
    total_present = len(h_idx)
    total_exp = sum(exp_by_xyz.values())
    if total_present == 0:
        return []                                        # heavy-only refinement -- cannot judge H

    hpos = np.array([P[i] for i in heavy_idx]) if heavy_idx else np.zeros((0, 3))
    nonmetal_k = [k for k, gi in enumerate(heavy_idx) if syms[gi] not in _MET]
    got = defaultdict(int)                               # build heavy xyz idx -> #H assigned (in range)
    flying = []                                          # (h_idx, parent_xyz_idx, d, parent_el)
    on_atom = defaultdict(list)                          # parent_xyz_idx -> [(d_parent, h, 2nd_idx, d_2nd)]
    n_org_h = 0                                          # organic H (not metal hydrides) -- the denominator
    for h in h_idx:
        if not nonmetal_k:
            break
        dists = np.linalg.norm(hpos - P[h], axis=1)
        # overall nearest heavy (incl. metals) -> hydride / agostic test (cede to metal sphere)
        k_all = int(np.argmin(dists))
        if syms[heavy_idx[k_all]] in _MET and dists[k_all] <= _HYDRIDE_FAC * _covsum(syms[heavy_idx[k_all]]):
            continue                                     # metal hydride / agostic H -- not an organic H
        n_org_h += 1
        # organic parent = nearest NON-METAL heavy; keep the 2nd-nearest too (migration tracing)
        order = sorted(nonmetal_k, key=lambda k: dists[k])
        i0 = heavy_idx[order[0]]; d0 = float(dists[order[0]])
        i1 = heavy_idx[order[1]] if len(order) > 1 else None
        d1 = float(dists[order[1]]) if len(order) > 1 else None
        if d0 > _fly_threshold(syms[i0]):
            flying.append((h, i0, d0, syms[i0]))
        else:
            got[i0] += 1
            on_atom[i0].append((d0, h, i1, d1))
    h_complete = n_org_h / max(1, total_exp)             # build ~1.0; XRD H-omission < 1.0

    deficit = {x: exp_by_xyz[x] - got.get(x, 0) for x in exp_by_xyz if got.get(x, 0) < exp_by_xyz[x]}
    surplus = {x: got.get(x, 0) - exp_by_xyz[x] for x in exp_by_xyz if got.get(x, 0) > exp_by_xyz[x]}
    anoms = []

    # --- 1) DISSOCIATED (flying) H -- the headline: a present H torn beyond covalent range -------
    # A real crystal NEVER has a flying organic H -> XRD-silent by construction (proven: 0 false fire).
    for (h, pidx, d, el) in flying:
        sev = max(0.3, (d - _covsum(el)) / _SEV_FLY)
        anoms.append({
            "type": "h-dissociated", "where": f"H{h}..{el}{pidx}",
            "detail": (f"H{h} at {d:.2f}A from its nearest non-metal heavy {el}{pidx} "
                       f"(> {_fly_threshold(el):.2f}A covalent range) -- dissociated / flown off"),
            "severity": round(min(6.0, sev), 2), "direction": "dissociated",
            "h_idx": h, "parent": pidx, "d": round(d, 3)})

    # --- 1b) GEOMETRY (2026-07-29, env, default OFF) ------------------------------------------
    # This axis had no geometric term at all: it checked only MEMBERSHIP (dissociated / missing /
    # extra / mis-parented) against the SMILES.  No lower bound on X-H, no angle, no clash.  So
    # one archived build ships C-H bonds of 0.327 / 0.659 / 0.668 A with an H-C-H of 16.4 deg and is reported
    # h_realism_n_bad = 0, broken_frac = 0.0 -- completely clean.  Another has two H 0.956 A apart,
    # a third two methyl H at 0.909 A; both equally silent.
    #
    # Every threshold below is the ZERO-FALSE-FIRE line measured on 297k crystal structures
    # (10.07 M hydrogens): not one crystal H in the whole CSD lies past it.  Something that never
    # happens in 297000 real structures cannot be a false alarm -- by construction, under any eye.
    if os.environ.get("DELFIN_EYE_H_GEOMETRY", "0") == "1":
        for x, hlist in on_atom.items():
            el = syms[x]
            # (a) X-H far below any real bond.  0.70 A holds for C, N and O alike.
            for (d0, h, _i1, _d1) in hlist:
                if d0 < _H_MIN_BOND:
                    anoms.append({
                        "type": "h-bond-impossible", "where": f"H{h}-{el}{x}",
                        "detail": (f"{el}{x}-H{h} at {d0:.3f}A -- below {_H_MIN_BOND:.2f}A, a length "
                                   f"that occurs in NONE of 10.07 M crystal hydrogens"),
                        "severity": round(min(6.0, 1.0 + (_H_MIN_BOND - d0) / 0.10), 2),
                        "direction": "impossible", "h_idx": h, "parent": x, "d": round(d0, 3)})
            # (b) H-X-H crushed together (the 16.4 deg H-C-H build above).
            _thr_hh = _H_MIN_HXH.get(el)
            if _thr_hh is not None and len(hlist) > 1:
                for _a in range(len(hlist)):
                    for _b in range(_a + 1, len(hlist)):
                        ha, hb = hlist[_a][1], hlist[_b][1]
                        ang = _angle_deg(P[ha], P[x], P[hb])
                        if ang is not None and ang < _thr_hh:
                            anoms.append({
                                "type": "h-angle-crushed", "where": f"H{ha}-{el}{x}-H{hb}",
                                "detail": (f"H-{el}-H {ang:.1f} deg -- below {_thr_hh:.1f} deg, "
                                           f"unseen in 297k crystals"),
                                "severity": round(min(6.0, 1.0 + (_thr_hh - ang) / 5.0), 2),
                                "direction": "impossible", "h_idx": ha, "parent": x})
            # (c) H folded onto a heavy neighbour of its own parent.
            _thr_hxy = _H_MIN_HXY.get(el)
            if _thr_hxy is not None:
                for y in heavy_idx:
                    if y == x:
                        continue
                    if float(np.linalg.norm(P[y] - P[x])) > 1.30 * _covsum2(syms[y], el):
                        continue                      # not a neighbour of the parent
                    for (_d0, h, _i1, _d1) in hlist:
                        ang = _angle_deg(P[h], P[x], P[y])
                        if ang is not None and ang < _thr_hxy:
                            anoms.append({
                                "type": "h-angle-collapsed", "where": f"H{h}-{el}{x}-{syms[y]}{y}",
                                "detail": (f"H-{el}-{syms[y]} {ang:.1f} deg -- below {_thr_hxy:.1f} "
                                           f"deg, the H lies on top of a heavy neighbour"),
                                "severity": round(min(6.0, 2.0 + (_thr_hxy - ang)), 2),
                                "direction": "impossible", "h_idx": h, "parent": x})
        # (d) H pressed into a non-bonded partner (the 0.956 A and 0.909 A builds above).
        _hset = {h for hl in on_atom.values() for (_d, h, _i, _dd) in hl}
        _parent_of = {h: x for x, hl in on_atom.items() for (_d, h, _i, _dd) in hl}
        _all = list(_hset) + list(heavy_idx)
        for h in _hset:
            px = _parent_of[h]
            for j in _all:
                if j == h or j == px:
                    continue
                if j in _hset and _parent_of.get(j) == px:
                    continue                          # geminal pair -- covered by (b)
                if j in _hset and j < h:
                    continue                          # H..H is ONE contact, report it once
                d = float(np.linalg.norm(P[j] - P[h]))
                clr = d / (_vdw(syms[h]) + _vdw(syms[j]))
                thr = _H_MIN_CLEAR.get(syms[px], _H_MIN_CLEAR_DEF)
                if j in _hset:
                    # both ends are H and may hang off different elements -- the pair has to clear
                    # the STRICTER of the two floors, otherwise the laxer parent would excuse it.
                    thr = max(thr, _H_MIN_CLEAR.get(syms[_parent_of[j]], _H_MIN_CLEAR_DEF))
                if clr < thr:
                    anoms.append({
                        "type": "h-nonbonded-crush", "where": f"H{h}..{syms[j]}{j}",
                        "detail": (f"H{h} sits {d:.3f}A from {syms[j]}{j} (vdW clearance {clr:.3f} "
                                   f"< {thr:.2f}) -- unseen in 297k crystals"),
                        "severity": round(min(6.0, 2.0 + (thr - clr) * 20.0), 2),
                        "direction": "impossible", "h_idx": h, "parent": px, "d": round(d, 3)})

    # --- 2) MIS-PARENTED (TRACED migration): a surplus atom B holds an H whose 2nd-nearest heavy A is
    #        a DEFICIT atom the H can bond to -> that H demonstrably migrated A->B (wrong parent).  This
    #        is geometrically grounded, so a real crystal's CH2 that the SMILES mis-perceives as 0-H
    #        (its H sit on their true parent with NO nearby deficit) does NOT fire -> XRD-silent.
    for x in sorted(surplus, key=lambda k: -surplus[k]):
        interlopers = sorted(on_atom.get(x, ()), reverse=True)[:surplus[x]]  # farthest = most likely wrong
        for (d0, h, i1, d1) in interlopers:
            if i1 is not None and deficit.get(i1, 0) > 0 and d1 is not None \
                    and d1 <= _fly_threshold(syms[i1]):
                deficit[i1] -= 1                          # this deficit is EXPLAINED by the migration
                el_b, el_a = el_by_xyz[x], syms[i1]
                anoms.append({
                    "type": "h-misparented", "where": f"H{h}..{el_b}{x}",
                    "detail": (f"H{h} sits on {el_b}{x} ({d0:.2f}A) whose SMILES H-slots are full, "
                               f"but its true parent {el_a}{i1} ({d1:.2f}A) is one H short "
                               f"-- migrated to the wrong parent"),
                    "severity": _SEV_MISPARENT, "direction": "mis-parented",
                    "h_idx": h, "parent": x, "d": round(d0, 3)})

    # --- 3) IMPOSSIBLE crammed atom: got > the element's H valence ceiling (C>4, ...) -- a crushed /
    #        fused ring piling H onto one atom.  Never a SMILES artifact -> XRD-silent by construction.
    for x in sorted(surplus, key=lambda k: -got.get(k, 0)):
        vmax = _VALENCE_MAX.get(el_by_xyz[x], 4)
        if got.get(x, 0) > vmax:
            el = el_by_xyz[x]
            anoms.append({
                "type": "h-impossible", "where": f"{el}{x}",
                "detail": (f"{el}{x} carries {got.get(x, 0)} H -- exceeds the {el} valence ceiling "
                           f"({vmax}); a crushed / fused ring piled H onto one atom"),
                "severity": round(_SEV_IMPOSSIBLE + 0.4 * (got.get(x, 0) - vmax), 2),
                "direction": "extra", "h_idx": None, "parent": x, "d": None})

    # --- 4) MISSING organic C-H, geometrically grounded: a CARBON left short AFTER crediting flying +
    #        migrated H, and ONLY when the H are essentially fully modelled (h_complete >= gate) so a
    #        build's genuinely-absent C-H fires while an XRD crystal that omits O-H / disordered H (and
    #        so falls below the gate) stays SILENT.  Heteroatom (O/N/S) deficits = XRD H-omission ->
    #        tolerated (never fired).
    if h_complete >= _MISS_GATE:
        credit = len(flying)                             # a flown H already left its parent one short
        for x in sorted(deficit, key=lambda k: -deficit[k]):
            if el_by_xyz[x] != "C":
                continue
            short = deficit[x]
            take = credit_used = min(short, credit)
            credit -= credit_used
            short -= take
            if short <= 0:
                continue
            anoms.append({
                "type": "h-missing", "where": f"C{x}",
                "detail": (f"C{x} carries {got.get(x, 0)} H but the SMILES implies {exp_by_xyz[x]} "
                           f"-- {short} organic C-H missing (H otherwise fully modelled, not flying)"),
                "severity": round(_SEV_MISSING + 0.3 * (short - 1), 2), "direction": "missing",
                "h_idx": None, "parent": x, "d": None})

    anoms.sort(key=lambda a: -a["severity"])
    return anoms[:_MAX_EMIT]


# ===================================================================================================
# manifold aggregation (for the validate() row) -- PER-FRAME worst (not best-of)
# ===================================================================================================
def manifold_worst_h(frames, smi):
    """Per-frame worst H-realism defect over the WHOLE build manifold (the loop must SEE a frame-0
    defect the best-of would hide).  frames: list of (syms, P) heavy+H per build frame.  Returns the
    read-only validate columns."""
    worst_sev = 0.0
    worst_n = 0
    worst_where = None
    worst_kind = None
    best_clean = None                                   # best-of: min #anomalies over frames
    n_expected = None
    for syms, P in frames:
        an = check_h_realism(list(syms), np.asarray(P, float), smi)
        if an is None:
            continue
        if n_expected is None:
            _, exp_h, rd_sym = expected_h_from_smiles(smi)
            if exp_h is not None:
                n_expected = sum(v for k, v in exp_h.items() if rd_sym.get(k) not in _MET)
        best_clean = len(an) if best_clean is None else min(best_clean, len(an))
        if an and an[0]["severity"] > worst_sev:
            worst_sev = an[0]["severity"]
            worst_n = len(an)
            worst_where = an[0]["where"]
            worst_kind = an[0]["direction"]
    return {
        "h_realism_worst_sev": round(worst_sev, 2),      # PER-FRAME worst H-realism defect severity
        "h_realism_n_bad": worst_n,                      # #bad H on that worst frame
        "h_realism_worst_where": worst_where,            # which H / parent (diagnosis)
        "h_realism_worst_kind": worst_kind,              # dissociated | missing | extra | mis-parented
        "h_realism_realized": (best_clean == 0) if best_clean is not None else None,  # some frame clean?
        "h_realism_n_expected": n_expected,              # #SMILES-implied organic H (denominator)
    }


def inspect_h(build_syms, build_P, smi):
    """The H-REALISM verdict for inspect (frame 0): biggest-first anomaly list + a header summary."""
    _, exp_h, rd_sym = expected_h_from_smiles(smi)
    n_exp = sum(v for k, v in exp_h.items() if rd_sym.get(k) not in _MET) if exp_h else 0
    an = check_h_realism(list(build_syms), np.asarray(build_P, float), smi)
    return {"anoms": an or [], "n_expected": n_exp,
            "unplaceable": an is None}


# ===================================================================================================
# clean-fragment-with-H extraction (silent sweep on multi-component crystals)
# ===================================================================================================
def _heavy_components(syms, P):
    """Connected components of the HEAVY-atom covalent graph -- list of sets of xyz indices.  Vectorised
    pairwise-distance + covalent-radius ceiling (metal-aware tolerance), then union-find over the edges."""
    heavy = [i for i in range(len(syms)) if syms[i] != "H"]
    if not heavy:
        return []
    hp = np.array([P[i] for i in heavy], float)
    r = np.array([_COV.get(syms[i], 1.5) for i in heavy])
    ismet = np.array([syms[i] in _MET for i in heavy])
    D = np.linalg.norm(hp[:, None, :] - hp[None, :, :], axis=2)
    rs = r[:, None] + r[None, :]
    tol = np.where(ismet[:, None] | ismet[None, :], 1.30, 1.18)
    adj = (D > 0.4) & (D <= rs * tol)
    parent = list(range(len(heavy)))

    def find(a):
        while parent[a] != a:
            parent[a] = parent[parent[a]]
            a = parent[a]
        return a

    ii, jj = np.where(np.triu(adj, 1))
    for a, b in zip(ii.tolist(), jj.tolist()):
        parent[find(a)] = find(b)
    comps = defaultdict(set)
    for k in range(len(heavy)):
        comps[find(k)].add(heavy[k])
    return list(comps.values())


def fragment_with_h(syms, P, smi):
    """The crystal's single connected component whose HEAVY formula matches the SMILES, WITH the H
    that ride on it -- so the silent sweep can check H on a solvated / counter-ioned crystal.  Returns
    (frag_syms, frag_P) or (None, None) when no component matches (skip)."""
    if Chem is None:
        return None, None
    m = Chem.MolFromSmiles(smi)
    if m is None:
        return None, None
    want = Counter(a.GetSymbol() for a in m.GetAtoms())
    P = np.asarray(P, float)
    comps = _heavy_components(syms, P)
    pick = None
    for c in comps:
        if Counter(syms[i] for i in c) == want:
            pick = c
            break
    if pick is None:
        return None, None
    heavy = sorted(pick)
    hpos = np.array([P[i] for i in heavy])
    frag = list(heavy)
    for i in range(len(syms)):
        if syms[i] != "H":
            continue
        k = int(np.argmin(np.linalg.norm(hpos - P[i], axis=1)))
        if heavy[k] in pick:
            frag.append(i)
    frag.sort()
    return [syms[i] for i in frag], np.array([P[i] for i in frag])


# ===================================================================================================
# CLI -- verification (mirrors the M-L axis `check` / `verify --fire/--silent`)
# ===================================================================================================
def _read_frames(path):
    from delfin.weddell.detectors.csd_rmsd_best_isomer import parse_xyz_multiframe
    out = []
    for _lbl, at in parse_xyz_multiframe(path):
        out.append(([s for s, _ in at], np.array([p for _, p in at])))
    return out


def _read_single(path):
    from delfin.weddell.detectors.csd_rmsd_best_isomer import parse_xyz_single
    from pathlib import Path
    at = parse_xyz_single(Path(path))
    return [s for s, _ in at], np.array([p for _, p in at])


def _cli_check(build_xyz, rid, smiles_of):
    smi = smiles_of(rid)
    if not smi:
        print(f"{rid}: no SMILES")
        return
    frames = _read_frames(build_xyz)
    res = manifold_worst_h(frames, smi)
    print(f"{rid}: {res}")
    an = check_h_realism(frames[0][0], frames[0][1], smi) or []
    print(f"  frame-0: {len(an)} bad H (of {res['h_realism_n_expected']} SMILES-implied organic H)")
    for a in an:
        print(f"    [{a['type']:14}] {a['where']:16} sev {a['severity']:.2f}  {a['detail']}")


def _cli_fire(builds, ccdc, rids, smiles_of):
    fires = []
    for rid in rids:
        smi = smiles_of(rid)
        bx = os.path.join(builds, rid + ".xyz")
        if not (smi and os.path.exists(bx)):
            continue
        try:
            frames = _read_frames(bx)
            res = manifold_worst_h(frames, smi)
        except Exception:
            continue
        if res["h_realism_worst_sev"] > 0:
            fires.append((res["h_realism_worst_sev"], rid, res))
    fires.sort(reverse=True)
    print(f"=== FIRE side: {len(fires)}/{len(rids)} systems fire (biggest-first) ===")
    for sev, rid, r in fires:
        print(f"  {rid:9} {str(r['h_realism_worst_where']):18} kind={str(r['h_realism_worst_kind']):12} "
              f"sev={sev:.2f} n_bad={r['h_realism_n_bad']}/{r['h_realism_n_expected']}")


def _cli_silent(ccdc, rids, smiles_of):
    n_ok = n_fire = 0
    by_dir = Counter()
    offenders = []
    for rid in rids:
        smi = smiles_of(rid)
        cx = os.path.join(ccdc, rid + ".xyz")
        if not (smi and os.path.exists(cx)):
            continue
        try:
            csyms, cP = _read_single(cx)
            fs, fp = fragment_with_h(csyms, cP, smi)
            if fs is None:
                continue
            an = check_h_realism(fs, fp, smi)
        except Exception:
            continue
        if an is None:
            continue
        n_ok += 1
        if an:
            n_fire += 1
            for a in an:
                by_dir[a["direction"]] += 1
            offenders.append((an[0]["severity"], rid, an))
    offenders.sort(reverse=True)
    print(f"=== SILENT side (clean-CCDC crystal H vs its SMILES): {n_fire}/{n_ok} crystals false-fire "
          f"(target ~0) ===")
    print(f"    false-fire by direction: {dict(by_dir)}")
    for sev, rid, an in offenders[:25]:
        print(f"  FALSE-FIRE {rid}: [{an[0]['type']}] {an[0]['where']} sev {sev:.2f}  {an[0]['detail']}")


def _cli_calibrate(ccdc_dir, rids, smiles_of, cap=100000):
    """Evidence: the nearest-heavy X-H distance distribution on clean CCDC (justifies the fly band)."""
    xh = defaultdict(list)
    n = 0
    for rid in rids[:cap]:
        smi = smiles_of(rid)
        cx = os.path.join(ccdc_dir, rid + ".xyz")
        if not (smi and os.path.exists(cx)):
            continue
        try:
            csyms, cP = _read_single(cx)
            fs, fp = fragment_with_h(csyms, cP, smi)
        except Exception:
            continue
        if fs is None:
            continue
        heavy = [i for i in range(len(fs)) if fs[i] != "H" and fs[i] not in _MET]
        if not heavy:
            continue
        hp = np.array([fp[i] for i in heavy])
        for i in range(len(fs)):
            if fs[i] != "H":
                continue
            k = int(np.argmin(np.linalg.norm(hp - fp[i], axis=1)))
            xh[fs[heavy[k]]].append(float(np.linalg.norm(fp[heavy[k]] - fp[i])))
        n += 1
    print(f"[calibrate] clean-CCDC crystals scanned={n}")
    print(f"    element  n      p1     p50    p99    p99.9   fly_threshold")
    for el in ("C", "N", "O", "S"):
        v = sorted(xh.get(el, []))
        if not v:
            continue
        m = len(v)
        def q(p):
            return v[min(m - 1, max(0, int(p * m)))]
        print(f"    {el:6}  {m:6} {q(0.01):5.2f}  {q(0.50):5.2f}  {q(0.99):5.2f}  {q(0.999):5.2f}   "
              f"{_fly_threshold(el):.2f}")


if __name__ == "__main__":
    from delfin.weddell import _config
    _BATCH = _config.smiles_pool()      # the `<id>;<SMILES>` pool file (WEDDELL_SMILES_POOL); None = not configured

    def _smiles_of(rid):
        if not _BATCH or not os.path.isfile(_BATCH):
            sys.exit("no SMILES pool file configured: set WEDDELL_SMILES_POOL to a <id>;<SMILES> file")
        try:
            for l in open(_BATCH):
                if l.startswith(rid + ";"):
                    return l.rstrip().split(";", 1)[1]
        except Exception:
            return None
        return None

    cmd = sys.argv[1] if len(sys.argv) > 1 else "help"
    if cmd == "check":
        _cli_check(sys.argv[2], sys.argv[3], _smiles_of)
    elif cmd == "verify":
        ccdc = sys.argv[sys.argv.index("--ccdc") + 1] if "--ccdc" in sys.argv else ""
        builds = sys.argv[sys.argv.index("--builds") + 1] if "--builds" in sys.argv else ""
        if "--fire" in sys.argv:
            rids = [l.strip() for l in open(sys.argv[sys.argv.index("--fire") + 1]) if l.strip()]
            _cli_fire(builds, ccdc, rids, _smiles_of)
        if "--silent" in sys.argv:
            rids = [l.strip() for l in open(sys.argv[sys.argv.index("--silent") + 1]) if l.strip()]
            _cli_silent(ccdc, rids, _smiles_of)
    elif cmd == "calibrate":
        ccdc_dir = sys.argv[2]
        rids = [l.strip() for l in open(sys.argv[sys.argv.index("--rids") + 1])] \
            if "--rids" in sys.argv else \
            sorted(os.path.splitext(f)[0] for f in os.listdir(ccdc_dir) if f.endswith(".xyz"))
        _cli_calibrate(ccdc_dir, rids, _smiles_of)
    else:
        print("usage: find_h_realism.py {check <build_xyz> <rid> | "
              "verify --builds D --ccdc D [--fire rids] [--silent rids] | "
              "calibrate <ccdc_dir> [--rids f]}")
