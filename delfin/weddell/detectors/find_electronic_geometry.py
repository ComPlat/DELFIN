#!/usr/bin/env python3
"""find_electronic_geometry.py -- ELECTRONIC-STATE / SPIN / JAHN-TELLER geometry-expectation axis.

Axis 8 (final roadmap axis).  A metal's coordination geometry is not free: its d-electron count
(derivable from element group + oxidation state) DICTATES an expected electronic distortion that the
crystal HAS and a faithful build must REPRODUCE.  This axis is DUAL-NATURED:

  * PRECISION GUARD (the primary value).  A legitimately J-T-elongated axial bond (2 long trans M-L
    in a d9 Cu(II) / high-spin d4 Mn(III) octahedron) or a trans-influence-lengthened bond (the M-L
    trans to a strong sigma-donor H-/CO/aryl/silyl) is CORRECT chemistry, not a defect.  The M-L
    length axis' chemistry-PRIOR path (no-crystal, constructing new space) calibrates on ALL M-L of a
    given (metal,donor) and would call such a long axial bond "too-long".  This axis DERIVES the
    electronically-expected elongation from first principles and EMITS a WHITELIST of the expected-long
    (m,l) bonds so the M-L axis SUPPRESSES its "too-long" flag there -- the two axes never double-report.

  * RECALL (fires meaningfully but rarely).  The build is WRONG when it makes a J-T ion PERFECTLY
    REGULAR where the crystal is elongated (a symmetric Cu(II) octahedron, all six M-L equal, when the
    crystal has 2 long axial + 4 short equatorial).  The crystal's axial elongation is the ground truth;
    fire "too-regular" when the build reproduces < ~45% of it.  The signed direction distinguishes
    too-regular (build ignores the distortion) from the rare over-distorted.

UNIVERSALITY (the user's core steer).  The d-count is NOT a hardcoded per-metal table (find_metal_
specific.py's _METAL_D_COUNT freezes each metal at its "dominant" state and MISSES d7-LS).  Here:

      d_count = group_number(element)  -  oxidation_state(from the SMILES formal charges)

so ANY transition metal in a J-T-active configuration (d9 always; d4 high-spin; d7 low-spin) is
covered by ONE rule.  Group number is a periodic-table fact; the oxidation state is reconstructed from
the SMILES charges (below).  f-block (Ln/Ac) and spin-crossover are OUT OF SCOPE (noted, never fired).

OXIDATION STATE FROM THE DELFIN SMILES (the crux).  DELFIN writes coordinate bonds charge-separated:
a dative donor L->M is drawn L(+)-M(-), so a metal carries a large NEGATIVE formal charge that tracks
its coordination number, NOT its oxidation state ([Zn-4] is a 6-coordinate Zn(II), not Zn(-4)); an
X-type anionic ligand (halide/alkoxide/aryl) is drawn as a neutral covalent bond.  GetFormalCharge()
is therefore the WRONG oxidation-state proxy (bvs_check.py's bug).  The physically-invariant recovery,
per metal, is charge conservation applied to its own coordination sphere:

      ox(M) = q_M(SMILES formal charge)  +  SUM over its M-L bonds of ( q_donor_as_drawn - q_donor_free )

  where q_donor_free is the donor's charge as a FREE closed-shell ligand:
      L-type dative  (donor drawn q>0):   term = +1   (drawn +1, free 0)
      neutral X-type (donor drawn q=0):   term = +1   (drawn  0, free -1 : halide/alkyl/aryl/amide)
      anionic X-type (donor drawn q<0, non-terminal): term = 0 (drawn q, free q : carboxylate/alkoxide)
      terminal oxo/sulfido O/S (q<0, only heavy nbr = M, no H): free -2  -> term = q_drawn - (-2)
      terminal nitrido/carbyne N/C (q<0, terminal):             free -3  -> term = q_drawn - (-3)

This is DRAWING-INVARIANT (moving charge between q_M and a donor leaves ox unchanged) and PER-METAL
(uses q_M, so counter-ions in separate fragments and multi-metal complexes are handled).  Verified by
hand: [ZnCl4]2- -> Zn(II); charge-separated [Cu-2/-3] amine/phenolate/nitrate -> Cu(II); VO(salen) ->
V(IV).  A confidence is attached; the RECALL side only fires when confident, the WHITELIST side is more
lenient (whitelisting a real long bond is precision-safe).

XRD-silent by construction on clean crystals INCLUDING legitimately-distorted ones (a real J-T crystal
either has no build to compare or is reproduced by the build -> elong_build ~ elong_crystal -> silent).
Crystallographic DISORDER / partial occupancy and X-ray H uncertainty are tolerated (elongation is a
heavy-atom, trans-pair-averaged quantity, robust to single-atom noise).  License-clean (SMILES is the
INPUT; the crystal only anchors the per-bond reference, reusing the M-L axis' mapping stack).
"""
from __future__ import annotations

import math
import os
import sys

import numpy as np

_HERE = os.path.dirname(os.path.abspath(__file__))

try:
    from rdkit import Chem
    from rdkit import RDLogger
    RDLogger.DisableLog("rdApp.*")
except Exception:                                                 # pragma: no cover
    Chem = None

# Reuse the M-L axis' mapping stack + metal detection VERBATIM so bond perception / SMILES<->crystal
# correspondence is byte-identical across the eye (no second, drifting implementation).
from delfin.weddell.detectors.csd_rmsd_best_isomer import COV_R as _COV                    # noqa: E402
from delfin.weddell.detectors import find_ml_bond_length as _ML  # noqa: E402
from delfin.weddell.detectors.find_ml_bond_length import (                                 # noqa: E402
    ml_bonds_from_smiles, _structure_mapping, crystal_ml_reference,
    _center_elems, _dist, extract_crystal_fragment,
)

# ===================================================================================================
# FIRST-PRINCIPLES periodic-table constants (facts, NOT per-metal geometry tuning)
# ===================================================================================================
# d-block group number (3..12) -> valence d-electrons of the NEUTRAL atom.  d_count = group - ox.
_GROUP = {
    "Sc": 3, "Ti": 4, "V": 5, "Cr": 6, "Mn": 7, "Fe": 8, "Co": 9, "Ni": 10, "Cu": 11, "Zn": 12,
    "Y": 3, "Zr": 4, "Nb": 5, "Mo": 6, "Tc": 7, "Ru": 8, "Rh": 9, "Pd": 10, "Ag": 11, "Cd": 12,
    "Hf": 4, "Ta": 5, "W": 6, "Re": 7, "Os": 8, "Ir": 9, "Pt": 10, "Au": 11, "Hg": 12,
}
# transition-series row -> default spin regime.  3d = weak field -> HIGH spin default (d4-HS is J-T,
# d7-HS is not).  4d/5d = strong field -> LOW spin default (d7-LS is J-T, d4-LS is not).
_ROW = {}
for _m in "Sc Ti V Cr Mn Fe Co Ni Cu Zn".split():
    _ROW[_m] = 3
for _m in "Y Zr Nb Mo Tc Ru Rh Pd Ag Cd".split():
    _ROW[_m] = 4
for _m in "Hf Ta W Re Os Ir Pt Au Hg".split():
    _ROW[_m] = 5

# f-block (+ La/Ac group-3 f-precursors treated as f-block for J-T scope) -> OUT OF SCOPE.
_FBLOCK = frozenset(
    "La Ce Pr Nd Pm Sm Eu Gd Tb Dy Ho Er Tm Yb Lu Ac Th Pa U Np Pu Am Cm".split())

# GENEROUS textbook MAXIMUM oxidation state by group (the periodic max-ox TREND -- a chemical fact,
# like the group number, NOT a geometry-tuned per-metal table).  Used ONLY to gate CONFIDENCE: an ox
# beyond this envelope means the ionic count over-assigned anionic ligands (the classic pyridine-vs-
# pyrrole ambiguity -- a neutral aromatic N drawn without a '+' can be dative-L OR anionic-X, and my
# per-atom rule cannot tell, so e.g. bis(dipyrrinato)Ni comes out as an absurd Ni(VI) d^4).  Late
# groups fall off hard (no molecular Ni(VI)/Cu(V); max ever observed is +8 at Os/Ru).  Kept generous
# so no LEGITIMATE state is downgraded -- it only trips on the mis-counts.
_MAX_OX = {3: 4, 4: 5, 5: 6, 6: 6, 7: 7, 8: 8, 9: 6, 10: 5, 11: 5, 12: 3}

# Strong sigma-donor donor elements -> LENGTHEN the bond TRANS to them (trans-influence).  Recognised
# structurally by the coordinating-atom element: carbanion / aryl / alkyl / carbene / CO-carbon (C),
# silyl (Si), hydride (H), boryl (B); phosphine (P) is medium.  (H donors are found geometrically.)
_STRONG_TRANS = frozenset({"C", "Si", "B", "H"})
_MED_TRANS = frozenset({"P"})

# ---- thresholds (calibrated so it stays SILENT on clean/faithful builds, fires on a too-regular one)
_JT_MIN_ELONG = 0.15        # crystal axial-vs-equatorial elongation (A) to call a center "J-T distorted"
_REGULAR_FRAC = 0.45        # build reproduces < this fraction of the crystal elongation -> too-regular
_OVERDIST_MARGIN = 0.22     # build elongation exceeds the crystal's by this (A) -> (rare) over-distorted
_TRANS_ANGLE = 150.0        # min donor-M-donor angle (deg) for a pair to count as a trans axis
_MIN_CN = 4                 # need an octahedron-ish / square-planar-ish sphere to define an axis
_SEV_SCALE = 0.15           # severity = |elong_crystal - elong_build| / this
_REPORT_ELONG = 0.10        # inspect surfaces smaller crystal elongations too (informational)


# ===================================================================================================
# 1) OXIDATION STATE + d-COUNT from the SMILES (first principles, drawing-invariant)
# ===================================================================================================
def _free_ligand_term(atom, cen):
    """(q_donor_as_drawn - q_donor_free) for one M-bonded donor atom -- the amount this ligand ADDS to
    the metal oxidation state under ionic counting.  See the module docstring for the derivation."""
    q = atom.GetFormalCharge()
    if q > 0:
        return 1                                          # L-type dative: drawn +1, free 0
    if q == 0:
        return 1                                          # neutral X-type (halide/alkyl/aryl/amide): free -1
    # anionic donor (q < 0): terminal multiply-bonded oxo/nitrido/carbyne have a MORE negative free charge
    heavy_nb = [n for n in atom.GetNeighbors()
                if n.GetSymbol() != "H" and n.GetSymbol() not in cen]
    try:
        nH = atom.GetTotalNumHs()
    except Exception:
        nH = 0
    terminal = (len(heavy_nb) == 0 and nH == 0)
    el = atom.GetSymbol()
    if terminal and el in ("O", "S"):
        free = -2                                         # oxo / sulfido
    elif terminal and el in ("N", "C"):
        free = -3                                         # nitrido / carbyne
    else:
        free = q                                          # anionic non-terminal (carboxylate/alkoxide): term 0
    return q - free


def metal_oxidation_states(smi):
    """Per transition-metal rdkit-idx -> {metal, ox, d_count, q_M, cn, confidence, note}.
    ox = q_M + SUM_donors( as_drawn - free ).  d_count = group - ox.  confidence in {"ok","low"}."""
    if Chem is None:
        return {}
    m = Chem.MolFromSmiles(smi)
    if m is None:
        return {}
    syms = [a.GetSymbol() for a in m.GetAtoms()]
    cen = _center_elems(syms)
    out = {}
    for a in m.GetAtoms():
        el = a.GetSymbol()
        if el not in cen:
            continue
        q_M = a.GetFormalCharge()
        ox = q_M
        cn = 0
        n_mm = 0                                           # metal-metal bonds (ambiguous ox partition)
        n_hapto_c = 0                                      # neutral-C donors (Cp/arene/pi -> ionic-count fuzzy)
        for nb in a.GetNeighbors():
            if nb.GetSymbol() in cen:
                n_mm += 1
                continue
            cn += 1
            ox += _free_ligand_term(nb, cen)
            if nb.GetSymbol() == "C" and nb.GetFormalCharge() == 0 and nb.GetIsAromatic():
                n_hapto_c += 1
        grp = _GROUP.get(el)
        d_count = (grp - ox) if grp is not None else None
        conf = "ok"
        note = ""
        if el in _FBLOCK or grp is None:
            conf, note = "low", "f-block / no d-count rule (out of scope)"
        elif d_count is None or not (0 <= d_count <= 10):
            conf, note = "low", f"implausible d^{d_count} (ox {ox:+d}) -- ionic count unreliable"
        elif ox < 0 or ox > _MAX_OX.get(grp, 8):
            conf, note = "low", (f"ox {ox:+d} beyond the group-{grp} envelope [0,{_MAX_OX.get(grp, 8)}] "
                                 f"-- over-counted anionic donors (e.g. neutral aromatic N)")
        elif n_mm:
            conf, note = "low", f"{n_mm} metal-metal bond(s) -- ox partition ambiguous"
        elif n_hapto_c >= 2:
            conf, note = "low", f"{n_hapto_c} aromatic-C donors (Cp/arene) -- ionic count fuzzy"
        out[a.GetIdx()] = {"metal": el, "ox": ox, "d_count": d_count, "q_M": q_M,
                           "cn": cn, "confidence": conf, "note": note}
    return out


def jt_expectation(metal, ox):
    """The EXPECTED electronic distortion class for (metal, oxidation state), from the d-count RULE.
    Returns {applicable, d_count, jt, spin, reason}.  jt in {"strong","conditional","weak","none"}:
      strong      : geometrically-resolvable octahedral elongation EXPECTED (d9 any spin; d4 3d-HS).
      conditional : J-T only in one spin state we cannot prove from the graph (d7-LS; 4d/5d d4-LS) --
                    used for the WHITELIST / silent side, and to LABEL a crystal elongation, never to
                    fire "too-regular" on its own.
      weak        : t2g-only asymmetry (d1,d2,d6-HS) -- too small to resolve; informational.
      none        : symmetric occupation (d0,d3,d5,d6-LS,d8,d10) -- no J-T expected."""
    grp = _GROUP.get(metal)
    if metal in _FBLOCK or grp is None:
        return {"applicable": False, "d_count": None, "jt": "none",
                "spin": None, "reason": "f-block / main-group -- out of scope"}
    d = grp - ox
    if not (0 <= d <= 10):
        return {"applicable": False, "d_count": d, "jt": "none",
                "spin": None, "reason": f"implausible d^{d}"}
    row = _ROW.get(metal, 3)
    if d == 9:
        return {"applicable": True, "d_count": 9, "jt": "strong", "spin": "any",
                "reason": "d9: one eg hole -> strong octahedral elongation (e.g. Cu(II), Ag(II))"}
    if d == 4:
        if row == 3:
            return {"applicable": True, "d_count": 4, "jt": "strong", "spin": "high (3d default)",
                    "reason": "d4 high-spin: t2g^3 eg^1 -> strong elongation (e.g. Mn(III), Cr(II))"}
        return {"applicable": True, "d_count": 4, "jt": "conditional", "spin": "low (4d/5d default)",
                "reason": "d4: J-T only if high-spin (uncertain for 4d/5d)"}
    if d == 7:
        return {"applicable": True, "d_count": 7, "jt": "conditional", "spin": "spin-dependent",
                "reason": "d7: strong elongation only if LOW-spin (t2g^6 eg^1; e.g. Ni(III), LS Co(II))"}
    if d in (1, 2, 6):
        return {"applicable": True, "d_count": d, "jt": "weak", "spin": None,
                "reason": f"d{d}: t2g-only asymmetry -- too small to resolve geometrically"}
    return {"applicable": True, "d_count": d, "jt": "none", "spin": None,
            "reason": f"d{d}: symmetric occupation -- no J-T expected"}


# ===================================================================================================
# 2) geometry -- the axial elongation of a coordination sphere
# ===================================================================================================
def _angle_at(mpos, a, b):
    va = np.asarray(a, float) - mpos
    vb = np.asarray(b, float) - mpos
    na = np.linalg.norm(va)
    nb = np.linalg.norm(vb)
    if na < 1e-6 or nb < 1e-6:
        return None
    c = float(np.dot(va, vb) / (na * nb))
    c = max(-1.0, min(1.0, c))
    return math.degrees(math.acos(c))


def _axial_elongation(mpos, donors):
    """donors: list of (l_rdkit, xyz_pos, dist).  Find the TRANS donor pair (angle > _TRANS_ANGLE) that
    is most elongated relative to the rest -> {elong, axial(l pair), eq(l list), axial_d, eq_mean,
    angle}.  elong = mean(axial pair) - mean(equatorial); J-T elongates BOTH trans bonds, so the mean
    of the pair (not just the max) is the robust radial signature.  None if no trans axis / CN too low."""
    n = len(donors)
    if n < _MIN_CN:
        return None
    best = None
    for i in range(n):
        for j in range(i + 1, n):
            ang = _angle_at(mpos, donors[i][1], donors[j][1])
            if ang is None or ang < _TRANS_ANGLE:
                continue
            pair_mean = 0.5 * (donors[i][2] + donors[j][2])
            rest = [donors[k][2] for k in range(n) if k not in (i, j)]
            if not rest:
                continue
            eq_mean = float(np.mean(rest))
            elong = pair_mean - eq_mean
            if best is None or elong > best["elong"]:
                best = {"elong": elong, "i": i, "j": j, "axial_d": [donors[i][2], donors[j][2]],
                        "eq_mean": eq_mean, "angle": ang,
                        "axial_l": (donors[i][0], donors[j][0]),
                        "eq_l": [donors[k][0] for k in range(n) if k not in (i, j)]}
    return best


def _donors_geom(mi, bonds, imap, P):
    """(m_pos, [(l_rdkit, pos, dist), ...]) for metal rdkit-idx `mi` using mapping imap onto coords P.
    None if the metal or any donor is unmapped (cannot measure the sphere)."""
    if mi not in imap:
        return None
    mpos = np.asarray(P[imap[mi]], float)
    ds = []
    for b in bonds:
        if b["m"] != mi or b["l"] not in imap:
            continue
        pos = np.asarray(P[imap[b["l"]]], float)
        ds.append((b["l"], pos, _dist(mpos, pos)))
    return mpos, ds


def _trans_whitelist(mi, bonds, imap, P, syms):
    """(m,l) bonds that are electronically-expected LONG for metal `mi` from TRANS-INFLUENCE: the M-L
    directly trans (angle > _TRANS_ANGLE at the metal) to a strong/medium sigma-donor.  Also the M-H
    hydride bonds themselves (a hydride's OWN M-H is long+weak-scattering)."""
    g = _donors_geom(mi, bonds, imap, P)
    wl = set()
    if g is None:
        return wl
    mpos, ds = g
    strong = [d for d in ds if syms[imap[d[0]]] in (_STRONG_TRANS | _MED_TRANS)]
    for sdon in strong:
        for other in ds:
            if other[0] == sdon[0]:
                continue
            ang = _angle_at(mpos, sdon[1], other[1])
            if ang is not None and ang > _TRANS_ANGLE:
                wl.add((mi, other[0]))                     # the bond trans to the strong donor -> long
    return wl


# ===================================================================================================
# 3) THE CHECK -- per structure (one frame), dual ground truth (crystal + electronic expectation)
# ===================================================================================================
def check_electronic(build_syms, build_P, smi, crystal_ref=None, crystal_donor=None):
    """Per J-T-active metal: is the build too REGULAR where the electronic model + the crystal expect an
    axial elongation?  crystal_ref = {(m,l): crystal_distance} (from crystal_ml_reference); crystal_donor
    = {mi: _axial_elongation(...)} precomputed on the crystal (authoritative distortion axis).

    Returns {anoms, whitelist, metals}:
      anoms     : severity-sorted list of electronic-geometry violations (schema like the M-L axis).
      whitelist : set of (m_rdkit, l_rdkit) bonds that are electronically-expected LONG (J-T axial +
                  trans-influence) -> the M-L axis SUPPRESSES its "too-long" flag on these.
      metals    : per-metal diagnostic dicts (ox, d_count, jt, elong_build, elong_crystal)."""
    if Chem is None:
        return {"anoms": [], "whitelist": set(), "metals": []}
    m = Chem.MolFromSmiles(smi)
    if m is None:
        return {"anoms": [], "whitelist": set(), "metals": []}
    bonds = ml_bonds_from_smiles(smi)
    if not bonds:
        return {"anoms": [], "whitelist": set(), "metals": []}
    P = np.asarray(build_P, float)
    imap = _structure_mapping(list(build_syms), P, smi, m)
    if imap is None:
        return {"anoms": [], "whitelist": set(), "metals": []}
    oxmap = metal_oxidation_states(smi)
    anoms, whitelist, metals = [], set(), []
    for mi, info in oxmap.items():
        jt = jt_expectation(info["metal"], info["ox"])
        g = _donors_geom(mi, bonds, imap, P)
        build_ax = _axial_elongation(g[0], g[1]) if g else None
        # --- crystal side (authoritative distortion axis) ---
        cryst_ax = crystal_donor.get(mi) if crystal_donor else None
        elong_c = cryst_ax["elong"] if cryst_ax else None
        # build elongation measured ON THE CRYSTAL'S axial pair (dual ground truth) when available,
        # else on the build's own worst trans axis.
        elong_b = None
        if cryst_ax and g:
            mpos, ds = g
            dd = {l: dist for l, _, dist in ds}
            al = [l for l in cryst_ax["axial_l"] if l in dd]
            el = [l for l in cryst_ax["eq_l"] if l in dd]
            if len(al) == 2 and el:
                elong_b = 0.5 * (dd[al[0]] + dd[al[1]]) - float(np.mean([dd[l] for l in el]))
        if elong_b is None and build_ax:
            elong_b = build_ax["elong"]
        rec = {"m": mi, "metal": info["metal"], "ox": info["ox"], "d_count": info["d_count"],
               "jt": jt["jt"], "spin": jt["spin"], "confidence": info["confidence"], "cn": info["cn"],
               "elong_build": None if elong_b is None else round(elong_b, 3),
               "elong_crystal": None if elong_c is None else round(elong_c, 3), "note": info["note"]}
        metals.append(rec)

        # --- WHITELIST (precision guard): expected-long bonds for the M-L axis -------------------------
        # J-T-active metal (strong OR conditional): its axial pair is electronically-expected long.  Only
        # when the d-count is CONFIDENT -- a low-confidence ionic count (e.g. the neutral-aromatic-N
        # over-count) must NOT whitelist bonds off a wrong d-count and hide a real M-L defect.
        if jt["jt"] in ("strong", "conditional") and info["confidence"] == "ok":
            src_ax = cryst_ax or build_ax                 # crystal axis authoritative, else the build's
            if src_ax:
                for l in src_ax["axial_l"]:
                    whitelist.add((mi, l))
        # trans-influence: the bond trans to a strong sigma-donor is expected long.  Purely donor-element
        # based (independent of the oxidation state), so it holds at any d-count / confidence.
        whitelist |= _trans_whitelist(mi, bonds, imap, P, list(build_syms))

        # --- RECALL: fire "too-regular" only for a STRONG-J-T metal with a clearly-distorted crystal ---
        if info["confidence"] != "ok" or jt["jt"] != "strong":
            continue
        if elong_c is None or elong_c < _JT_MIN_ELONG:
            continue                                       # no crystal, or crystal itself is regular
        if elong_b is None:
            continue
        if elong_b < _REGULAR_FRAC * elong_c:
            delta = elong_c - elong_b                      # positive = build too regular
            sev = delta / _SEV_SCALE
            axl = cryst_ax["axial_l"]
            where = (f"{info['metal']}{imap[mi]}-"
                     f"{build_syms[imap[axl[0]]]}{imap[axl[0]]}/{build_syms[imap[axl[1]]]}{imap[axl[1]]}")
            anoms.append({
                "type": "jt-too-regular",
                "where": where,
                "detail": (f"{info['metal']}(d{info['d_count']}, ox {info['ox']:+d}, {jt['spin']}) J-T axis "
                           f"elongated {elong_c:.2f}A in the crystal but only {elong_b:.2f}A in the build "
                           f"(delta {delta:+.2f}A) -- build ignores the electronically-expected distortion"),
                "severity": round(sev, 2), "delta": round(delta, 3), "direction": "too-regular",
                "m": mi, "metal": info["metal"], "d_count": info["d_count"], "ox": info["ox"],
                "elong_build": round(elong_b, 3), "elong_crystal": round(elong_c, 3)})
        elif elong_b > elong_c + _OVERDIST_MARGIN:
            delta = elong_c - elong_b                      # negative = build over-distorted (rare)
            anoms.append({
                "type": "jt-over-distorted",
                "where": f"{info['metal']}{imap[mi]}",
                "detail": (f"{info['metal']}(d{info['d_count']}) build elongation {elong_b:.2f}A EXCEEDS the "
                           f"crystal's {elong_c:.2f}A (delta {delta:+.2f}A) -- over-distorted"),
                "severity": round(abs(delta) / _SEV_SCALE, 2), "delta": round(delta, 3),
                "direction": "over-distorted", "m": mi, "metal": info["metal"],
                "d_count": info["d_count"], "ox": info["ox"],
                "elong_build": round(elong_b, 3), "elong_crystal": round(elong_c, 3)})
    anoms.sort(key=lambda a: -a["severity"])
    return {"anoms": anoms, "whitelist": whitelist, "metals": metals}


def _crystal_donor_axes(smi, ccdc_syms, ccdc_P, build_heavy_syms=None, build_heavy_P=None):
    """{mi: _axial_elongation(...)} measured on the CRYSTAL -- the authoritative distortion axis per
    metal.  Reuses crystal_ml_reference for the SMILES<->crystal map (so the SAME bonds are compared)."""
    ref = crystal_ml_reference(smi, list(ccdc_syms), np.asarray(ccdc_P, float),
                               build_heavy_syms, build_heavy_P)
    if not ref:
        return {}, ref
    # rebuild the crystal mapping to place donor coordinates (crystal_ml_reference returns only lengths)
    m = Chem.MolFromSmiles(smi)
    cmap = _structure_mapping(list(ccdc_syms), np.asarray(ccdc_P, float), smi, m)
    if cmap is None:
        return {}, ref
    bonds = ml_bonds_from_smiles(smi)
    P = np.asarray(ccdc_P, float)
    axes = {}
    by_metal = {}
    for b in bonds:
        if (b["m"], b["l"]) in ref and b["m"] in cmap and b["l"] in cmap:
            by_metal.setdefault(b["m"], []).append(
                (b["l"], np.asarray(P[cmap[b["l"]]], float), ref[(b["m"], b["l"])]))
    for mi, ds in by_metal.items():
        if mi in cmap:
            ax = _axial_elongation(np.asarray(P[cmap[mi]], float), ds)
            if ax:
                axes[mi] = ax
    return axes, ref


# ===================================================================================================
# 4) WHITELIST accessor for the M-L axis (the "signal it can consume")
# ===================================================================================================
def electronic_whitelist(build_syms, build_P, smi, ccdc_syms=None, ccdc_P=None):
    """The set of (m_rdkit, l_rdkit) M-L bonds that are ELECTRONICALLY-EXPECTED LONG (J-T axial +
    trans-influence).  The M-L length axis passes this to check_ml_lengths(whitelist=...) so it does
    NOT flag those bonds "too-long" (they are correct chemistry, not defects).  Uses the crystal axis
    when a crystal is supplied, else the build geometry.  Empty set on any parse/map failure."""
    cd = None
    if ccdc_syms is not None and ccdc_P is not None:
        try:
            bh = [(build_syms[i], np.asarray(build_P[i], float))
                  for i in range(len(build_syms)) if build_syms[i] != "H"]
            cd, _ = _crystal_donor_axes(smi, ccdc_syms, ccdc_P,
                                        [s for s, _ in bh], [p for _, p in bh])
        except Exception:
            cd = None
    try:
        return check_electronic(list(build_syms), np.asarray(build_P, float), smi,
                                crystal_donor=cd)["whitelist"]
    except Exception:
        return set()


# ===================================================================================================
# 5) manifold aggregation (for the validate() row) -- PER-FRAME worst, best-of realised
# ===================================================================================================
def manifold_electronic(frames, smi, ccdc_syms=None, ccdc_P=None):
    """PER-FRAME worst electronic-geometry verdict over the WHOLE build manifold (the loop must see a
    frame-0 too-regular J-T center the best-of would hide).  frames: [(syms, P) incl. H].  ccdc_*: the
    crystal fragment (anchors the authoritative distortion axis).  Returns the validate columns."""
    cryst_axes = {}
    if ccdc_syms is not None and ccdc_P is not None and frames:
        try:
            bs, bP = frames[0]
            bh = [(bs[i], bP[i]) for i in range(len(bs)) if bs[i] != "H"]
            cryst_axes, _ = _crystal_donor_axes(smi, list(ccdc_syms), np.asarray(ccdc_P, float),
                                                [s for s, _ in bh], [p for _, p in bh])
        except Exception:
            cryst_axes = {}
    worst_sev = 0.0
    worst = None
    n_jt = 0                                               # #strong-J-T (confident) centers the crystal distorts
    n_wl = 0                                               # #electronically-expected-long bonds (frame 0)
    best_clean = None                                      # best-of: min #too-regular over frames
    metals_seen = set()
    dcount_seen = set()
    for fi, (syms, P) in enumerate(frames):
        res = check_electronic(list(syms), np.asarray(P, float), smi, crystal_donor=cryst_axes)
        if fi == 0:
            n_wl = len(res["whitelist"])
            # a "recall opportunity" = a CONFIDENT STRONG-J-T center the crystal actually shows distorted;
            # only these can fire "too-regular", so elec_realized is meaningful ONLY when one exists.
            for r in res["metals"]:
                if (r["jt"] == "strong" and r["confidence"] == "ok"
                        and r["elong_crystal"] is not None and r["elong_crystal"] >= _JT_MIN_ELONG):
                    n_jt += 1
        for r in res["metals"]:
            metals_seen.add(r["metal"])
            if r["d_count"] is not None:
                dcount_seen.add(r["d_count"])
        fires = [a for a in res["anoms"] if a["type"] == "jt-too-regular"]
        best_clean = len(fires) if best_clean is None else min(best_clean, len(fires))
        for a in res["anoms"]:
            if a["severity"] > worst_sev:
                worst_sev = a["severity"]
                worst = a
    # elec_realized is N/A (None) when there was no recall opportunity (no confident strong-J-T distorted
    # center) -- do NOT report "realized=True" when nothing was checkable (e.g. an unmappable build).
    elec_realized = (best_clean == 0) if (n_jt > 0 and best_clean is not None) else None
    return {
        "elec_worst_sev": round(worst_sev, 2),                          # PER-FRAME worst violation severity
        "elec_worst_type": worst["type"] if worst else None,           # jt-too-regular | jt-over-distorted
        "elec_worst_delta": worst["delta"] if worst else None,         # signed A (crystal - build elongation)
        "elec_worst_dir": worst["direction"] if worst else None,       # too-regular | over-distorted
        "elec_worst_where": worst["where"] if worst else None,
        "elec_worst_metal": worst["metal"] if worst else None,
        "elec_worst_dcount": worst["d_count"] if worst else None,
        "elec_realized": elec_realized,                                # some frame reproduces the J-T elongation (N/A if no strong-J-T center)
        "elec_n_jt_centers": n_jt,                                      # #confident strong-J-T centers the crystal distorts
        "elec_n_whitelist": n_wl,                                       # #expected-long bonds emitted
        "elec_metals": "".join(sorted(metals_seen)) or None,
        "elec_dcounts": ",".join(str(d) for d in sorted(dcount_seen)) or None,
    }


def inspect_electronic(build_syms, build_P, smi, ccdc_full_syms=None, ccdc_full_P=None):
    """The ELECTRONIC-GEOMETRY verdict for inspect (frame 0): per-metal ox/d-count/J-T diagnostic +
    biggest-first violations + the whitelist size.  Anchors to the crystal metal fragment when supplied."""
    cryst_axes = {}
    if ccdc_full_syms is not None and ccdc_full_P is not None:
        fs, fp = extract_crystal_fragment(ccdc_full_syms, ccdc_full_P, build_syms)
        if fs is not None:
            try:
                bh = [(build_syms[i], np.asarray(build_P[i], float))
                      for i in range(len(build_syms)) if build_syms[i] != "H"]
                cryst_axes, _ = _crystal_donor_axes(smi, fs, fp, [s for s, _ in bh], [p for _, p in bh])
            except Exception:
                cryst_axes = {}
    res = check_electronic(list(build_syms), np.asarray(build_P, float), smi, crystal_donor=cryst_axes)
    return {"anoms": res["anoms"], "metals": res["metals"], "n_whitelist": len(res["whitelist"]),
            "whitelist": res["whitelist"], "source": "crystal" if cryst_axes else "build-only"}


# ===================================================================================================
# CLI -- oxidation-state validation + two-sided verification (dev / evidence; verdict travels via eye.py)
# ===================================================================================================
def _read_frames(path):
    from delfin.weddell.detectors.csd_rmsd_best_isomer import parse_xyz_multiframe
    out = []
    for _lbl, at in parse_xyz_multiframe(path):
        out.append(([s for s, _ in at], np.array([p for _, p in at])))
    return out


def _read_xyz_single(path):
    from delfin.weddell.detectors.csd_rmsd_best_isomer import parse_xyz_single
    from pathlib import Path
    at = parse_xyz_single(Path(path))
    return [s for s, _ in at], [p for _, p in at]


def _crystal_fragment(ccdc_path, build_syms):
    from delfin.weddell.detectors.csd_rmsd_best_isomer import parse_xyz_single, extract_metal_fragment, heavy_only
    from collections import Counter
    from pathlib import Path
    csd = parse_xyz_single(Path(ccdc_path))
    bh = [s for s in build_syms if s != "H"]
    frag = heavy_only(extract_metal_fragment(csd, Counter(bh)))
    return [s for s, _ in frag], [p for _, p in frag]


if __name__ == "__main__":
    from delfin.weddell import _config
    _BATCH = _config.smiles_pool()

    def _smiles_of(rid):
        if not _BATCH:
            sys.exit("ERROR: no SMILES pool: set WEDDELL_SMILES_POOL to the <id>;<SMILES> file")
        for l in open(_BATCH):
            if l.startswith(rid + ";"):
                return l.rstrip().split(";", 1)[1]
        return None

    cmd = sys.argv[1] if len(sys.argv) > 1 else "help"
    if cmd == "ox":
        # OXIDATION-STATE + d-count + J-T class per RID (the first-principles extraction, my validator)
        rids = [l.strip() for l in open(sys.argv[sys.argv.index("--rids") + 1]) if l.strip()] \
            if "--rids" in sys.argv else sys.argv[2:]
        for rid in rids:
            smi = _smiles_of(rid) if not any(c in rid for c in "=#()[]") else rid
            if not smi:
                print(f"{rid}: (no SMILES)")
                continue
            ox = metal_oxidation_states(smi)
            if not ox:
                print(f"{rid}: (no transition metal)")
                continue
            for mi, info in ox.items():
                jt = jt_expectation(info["metal"], info["ox"])
                print(f"{rid:10} {info['metal']:2} q_M={info['q_M']:+d} ox={info['ox']:+d} "
                      f"d^{info['d_count']} CN={info['cn']} [{info['confidence']:3}] "
                      f"J-T={jt['jt']:11} spin={jt['spin']}  {jt['reason']}"
                      f"{('  ** ' + info['note']) if info['note'] else ''}")
    elif cmd == "check":
        # per-build electronic verdict vs the crystal:  check <build_xyz> <rid> <ccdc_dir>
        build_xyz, rid, ccdc_dir = sys.argv[2], sys.argv[3], sys.argv[4]
        smi = _smiles_of(rid)
        frames = _read_frames(build_xyz)
        cpath = os.path.join(ccdc_dir, rid + ".xyz")
        csyms = cP = None
        if os.path.exists(cpath):
            csyms, cP = _crystal_fragment(cpath, frames[0][0])
        res = manifold_electronic(frames, smi, csyms, cP)
        print(f"{rid}: {res}")
        insp = inspect_electronic(frames[0][0], frames[0][1], smi,
                                  *( _read_xyz_single(cpath) if os.path.exists(cpath) else (None, None)))
        for r in insp["metals"]:
            print(f"    {r['metal']}{r['m']} ox={r['ox']:+d} d^{r['d_count']} J-T={r['jt']:11} "
                  f"[{r['confidence']}] elong build={r['elong_build']} crystal={r['elong_crystal']}")
        for a in insp["anoms"]:
            print(f"  [{a['type']:16}] {a['where']:22} sev {a['severity']:.2f}  {a['detail']}")
        print(f"  whitelist (expected-long bonds): {sorted(insp['whitelist'])}")
    elif cmd == "verify":
        # TWO-SIDED harness:
        #   --fire   <rids>  builds/<rid>.xyz vs crystal -> count too-regular fires (biggest-first)
        #   --silent <rids>  the crystal's OWN geometry -> the axis must be SILENT (target 0 false fires)
        builds = sys.argv[sys.argv.index("--builds") + 1] if "--builds" in sys.argv else None
        ccdc = sys.argv[sys.argv.index("--ccdc") + 1]
        if "--fire" in sys.argv:
            rids = [l.strip() for l in open(sys.argv[sys.argv.index("--fire") + 1]) if l.strip()]
            fires = []
            n_ok = 0
            for rid in rids:
                smi = _smiles_of(rid)
                bx = os.path.join(builds, rid + ".xyz")
                cx = os.path.join(ccdc, rid + ".xyz")
                if not (smi and os.path.exists(bx) and os.path.exists(cx)):
                    continue
                n_ok += 1
                frames = _read_frames(bx)
                csyms, cP = _crystal_fragment(cx, frames[0][0])
                res = manifold_electronic(frames, smi, csyms, cP)
                if res["elec_worst_sev"] > 0 and res["elec_worst_type"] == "jt-too-regular":
                    fires.append((res["elec_worst_delta"] or 0, rid, res))
            fires.sort(reverse=True)
            print(f"=== FIRE side: {len(fires)}/{n_ok} builds fire jt-too-regular (biggest-first) ===")
            for d, rid, r in fires:
                print(f"  {rid:9} {r['elec_worst_where']:22} {r['elec_worst_metal']}(d{r['elec_worst_dcount']}) "
                      f"delta={r['elec_worst_delta']:+.2f}A sev={r['elec_worst_sev']:.2f} "
                      f"jt_centers={r['elec_n_jt_centers']}")
        if "--silent" in sys.argv:
            rids = [l.strip() for l in open(sys.argv[sys.argv.index("--silent") + 1]) if l.strip()]
            n_ok = n_fire = 0
            offenders = []
            for rid in rids:
                smi = _smiles_of(rid)
                cx = os.path.join(ccdc, rid + ".xyz")
                if not (smi and os.path.exists(cx)):
                    continue
                csyms, cP = _read_xyz_single(cx)
                fs, fp = extract_crystal_fragment(csyms, cP, csyms)
                if fs is None:
                    continue
                # the crystal IS its own build here -> a faithful axis must be SILENT (no too-regular)
                frames = [(list(csyms), np.asarray(cP, float))]
                res = manifold_electronic(frames, smi, fs, fp)
                n_ok += 1
                if res["elec_worst_sev"] > 0 and res["elec_worst_type"] == "jt-too-regular":
                    n_fire += 1
                    offenders.append((rid, res["elec_worst_where"], res["elec_worst_delta"]))
            print(f"=== SILENT side (crystal vs itself): {n_fire}/{n_ok} crystals FALSE-fire (target 0) ===")
            for rid, where, d in offenders[:25]:
                print(f"  FALSE-FIRE {rid}: {where} delta={d}")
    elif cmd == "wl-audit":
        # HONEST double-report audit on the M-L PRIOR path (crystal_ref=None) -- the real 185k no-crystal
        # construction scenario the whitelist protects: how many M-L "too-long" fires land on an
        # electronically-expected-long bond (i.e. are REMOVED once the M-L axis consumes the whitelist)?
        # The crystal here supplies ONLY the electronic distortion axis (which donors are axial), never
        # the M-L reference.   wl-audit --rids f --builds <dir> --ccdc <dir>
        rids = [l.strip() for l in open(sys.argv[sys.argv.index("--rids") + 1]) if l.strip()]
        builds = sys.argv[sys.argv.index("--builds") + 1]
        ccdc = sys.argv[sys.argv.index("--ccdc") + 1]
        n_ok = n_tl = n_supp = 0
        examples = []
        for rid in rids:
            smi = _smiles_of(rid)
            bx = os.path.join(builds, rid + ".xyz")
            cx = os.path.join(ccdc, rid + ".xyz")
            if not (smi and os.path.exists(bx) and os.path.exists(cx)):
                continue
            frames = _read_frames(bx)
            fcsyms, fcP = _read_xyz_single(cx)
            wl = electronic_whitelist(frames[0][0], frames[0][1], smi, fcsyms, fcP)
            n_ok += 1
            for syms, P in frames:
                # PRIOR path (crystal_ref=None) -- the no-crystal construction case
                base = _ML._hard(_ML.check_ml_lengths(list(syms), np.asarray(P, float), smi) or [])
                filt = _ML._hard(_ML.check_ml_lengths(list(syms), np.asarray(P, float), smi,
                                                      whitelist=wl) or [])
                tlb = [a for a in base if a["type"] == "ml-too-long"]
                tlf = [a for a in filt if a["type"] == "ml-too-long"]
                n_tl += len(tlb)
                supp = [a for a in tlb if a not in tlf]
                if supp:
                    n_supp += len(supp)
                    examples.append((rid, [a["where"] for a in supp]))
                break                                     # frame-0 (the loop's per-frame verdict anchor)
        print(f"=== WHITELIST audit (M-L PRIOR path): {n_supp} too-long fires suppressed as electronic "
              f"(of {n_tl} total prior too-long, over {n_ok} builds) ===")
        seen = set()
        for rid, ws in examples:
            if rid in seen:
                continue
            seen.add(rid)
            print(f"  {rid:9} suppressed too-long on expected-long bond(s): {ws}")
    else:
        print("usage: find_electronic_geometry.py {ox <rid...>|--rids f | check <build_xyz> <rid> <ccdc_dir>"
              " | verify --fire <rids> --builds <dir> --ccdc <dir> | verify --silent <rids> --ccdc <dir>"
              " | wl-audit --rids <f> --builds <dir> --ccdc <dir>}")
