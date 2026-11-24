#!/usr/bin/env python3
"""find_donor_angle.py -- DONOR-ATOM ANGLE axis (Axis 12, dual ground truth, BIDIRECTIONAL).

THE last solid entry on the eye-silent b-list (11-axis re-sweep 2026-07-16, gap shrunk to ~0.1%).  The
COORDINATION-ANGLE axis (Axis 9, find_coord_angle) is METAL-centered: it scores the donor-METAL-donor
angle (vertex = the metal) and STRUCTURALLY cannot see the angle AT the donor atom.  So a build that
places a coordinating donor LINEARLY -- metal, donor, and the donor's own substituent collinear (M-E-X
~180 deg) where the crystal is BENT (~100-125 deg) -- passes every one of the 11 axes:
  * M-L LENGTH (Axis 1) is silent -- the M-E bond LENGTH is right, only the angle AT E is wrong,
  * COORDINATION ANGLE (Axis 9) is silent -- the donor-M-donor angles can be perfect while each donor
    is individually splayed straight,
  * ARRANGEMENT (Axis 2) is silent -- no cis<->trans SWAP,
  * GRAPH / PER-ATOM geometry is silent -- a 2-coordinate donor at 180 deg is not pyramidalised, it is
    the sp-linear extreme, inside the per-element band,
  * H-realism / torsion / electronic / hapto ... all silent.
The confirmed sole-defect survivor is a bis(selenourea)ZnCl2 crystal (...C=[Se+][Zn-2](Cl)(Cl)[Se+]=C...):
both selenourea Se donors are built with C=Se-Zn ~180 deg where the crystal is ~100-104 deg; the bonds
are pristine (0.06 A) and all 11 axes are silent -- a PURE donor-atom-angle defect.  36 systems show this
"build-linearised-to-180" pattern (S/Se/Te/O/N/P donors on Zn/Cu/Pt/Ni/Cd/Co/Re/Tc...); the eye catches
35 via COLLATERAL flags and the selenourea system is the lone survivor.  This axis is the angle AT the donor.

DUAL GROUND TRUTH (CCDC authority), exactly like the M-L LENGTH and COORDINATION-ANGLE axes:
  for a coordinating heteroatom donor E (S/Se/Te/O/N/P) that is 2- or 3-coordinate (bonded to the metal
  M plus 1-2 other heavy atoms X), the ideal for the metal-donor-substituent angle M-E-X is the
  CRYSTAL's OWN M-E-X angle for that same donor, mapped SMILES<->crystal by the SAME BUILD-ANCHORED
  geometric correspondence the M-L / coordination-angle axes use (element-aware Hungarian-Kabsch, so
  build and crystal trace the SAME physical atoms -- a continuous angle is automorphism-SENSITIVE and an
  independent topology graph-iso on each side would pick different automorphisms on a symmetric donor,
  fabricating spurious angles), with the topology graph-iso as the fallback.  AUTHORITATIVE and UNIVERSAL:
  no hardcoded per-element hybridisation-angle table -- an sp donor the crystal genuinely draws LINEAR
  (a nitrile M-N#C, an isocyanide) reads its own ~180 deg in the crystal, so build ~180 -> delta 0 ->
  SILENT; only a build that DEPARTS from the crystal's own donor angle fires.

DONORS are identified GEOMETRICALLY from the CRYSTAL coordination sphere (reused
find_arrangement._coord_donors_from_crystal, apex rule), then filtered to the heteroatom donors that are
2- or 3-coordinate; the substituent(s) X are the donor's heavy neighbours in the SMILES graph that are
NOT the coordination centre.  A terminal M=E oxo/nitrido (0 substituents) has no bend to measure and is
skipped; an over-coordinated donor (>=3 substituents) is skipped (its many M-E-X angles are not the
linearisation pattern and the M-L axis owns a decoordination).

DE-DUP with the COORDINATION-ANGLE axis (Axis 9) is STRUCTURAL and automatic: Axis 9's angle triple is
(donor, METAL, donor) with the vertex at the metal; this axis's triple is (metal, DONOR, substituent)
with the vertex at the donor.  The vertex atom differs, so the two axes NEVER measure the same physical
angle -- they are complementary, never double-counting.

BIDIRECTIONAL (signed delta build-crystal: opened/straightened toward 180 vs compressed/pinched),
biggest-first.  DIVERSITY-SAFE: the gate-relevant signal is BEST-OF (`donor_angle_realized` = SOME frame
reproduces the crystal's donor angles); the PER-FRAME worst is ALSO reported so the loop sees a frame-0
linearisation the best-of would hide (the M-L / coord-angle axes pair the two the same way).

XRD-silent BY CONSTRUCTION (build := crystal -> every angle equal -> delta 0).  License-clean (the SMILES
is the INPUT; CCDC only anchors the per-donor reference + the coordination sphere).  READ-ONLY /
informational: NOT folded into the manifold gate, NOT a never-worse floor -- gate-readiness is assessed
AFTER the human eich round on the two-sided evidence.
"""
from __future__ import annotations

import os
import sys
from collections import defaultdict

import numpy as np

_HERE = os.path.dirname(os.path.abspath(__file__))

try:
    from rdkit import Chem
    from rdkit import RDLogger
    RDLogger.DisableLog("rdApp.*")
except Exception:                                                 # pragma: no cover
    Chem = None

# Reuse the crystal-anchored eye machinery VERBATIM so the DONOR set, the build<->crystal correspondence
# and the build-coordination sanity are byte-consistent with the M-L LENGTH and COORDINATION-ANGLE axes.
from delfin.weddell.detectors.find_ml_bond_length import (                                 # noqa: E402
    _structure_mapping, extract_crystal_fragment, _dist,
)
from delfin.weddell.detectors.find_arrangement import (                                    # noqa: E402
    _coord_donors_from_crystal, _metal_rdkit_idxs, _rdkit_heavy_adj, _angle, _center_elems,
)
# The build-anchored SMILES<->crystal correspondence + the build-coordination filter of the
# COORDINATION-ANGLE axis are reused DIRECTLY, so the two angular axes share one map and one donor filter.
from delfin.weddell.detectors.find_coord_angle import _consistent_cmap, _build_coord_ok    # noqa: E402
from delfin.weddell.detectors.csd_rmsd_best_isomer import COV_R as _COV, METALS as _MET    # noqa: E402


def _local_heavy_neighbors(syms, P, ci, tol=1.25):
    """Heavy NON-METAL neighbours of atom ci by covalent-radius sum (the substituent atoms X of a donor).
    LOCAL to one structure -- so the M-E-X substituent is identified on each side (build, crystal) from
    that side's OWN geometry, and only the DONOR E and the METAL M are cross-mapped build<->crystal.  This
    is the crux of the axis's robustness: a ligand-internal substituent is automorphism-FRAGILE to cross-map
    (the build-anchored correspondence pairs it to a wrong / swapped crystal atom when the build differs
    from the crystal -- exactly when there is a defect to measure -- fabricating 12 deg / 174 deg phantom
    'donor angles'), whereas E and M sit in the coordination sphere and map reliably.  Metals are excluded
    (the metal is the M of M-E-X, not a substituent), so a bridging donor's second metal is not an X."""
    P = np.asarray(P, float)
    ri = _COV.get(syms[ci], 1.5)
    out = []
    for j in range(len(syms)):
        if j == ci or syms[j] == "H" or syms[j] in _MET:
            continue
        d = _dist(P[ci], P[j])
        if 0.4 < d <= (ri + _COV.get(syms[j], 0.9)) * tol:
            out.append(j)
    return out

# ---- thresholds (calibrated to fire on the build-linearised-to-180 donor defect, silent on clean CCDC
# crystal-vs-itself + a donor the crystal genuinely draws at that angle) --------------------------------
# CRYSTAL-ANCHORED: the crystal IS the exact truth for this donor's M-E-X angle, so the only tolerance is
# the LEGITIMATE build-vs-crystal difference (thermal + gas-phase-vs-packing + soft libration).  The M-E-X
# angle is a DONOR-HYBRIDISATION angle (sp/sp2/sp3 at E) -- STIFFER than the donor-M-donor coordination
# angle Axis 9 scores, so its legitimate build-vs-crystal spread is TIGHTER.  Calibrated CONSERVATIVELY
# (silent on clean crystals -- crystal-vs-itself = 0 -- AND above the champion clean-build p99.9 normal
# band, NOT the median blind-spot; see `calibrate`).  On the 36-system linearised-donor family this band
# SEPARATES the gross 180-vs-100 linearisations (delta 55-80 deg, e.g. the selenourea C-Se-Zn) from correctly
# built donors.
_TOL_ANGLE = 25.0        # flag |build - crystal| beyond this (deg)
_REPORT_ANGLE = 15.0     # inspect surfaces smaller deltas too (informational, below the hard flag)
_SEV_SCALE = 20.0        # severity = |delta| / this  (40 deg -> 2.0, 80 deg -> 4.0)

# Electronic-whitelist suppression CAP (deg): the most an M-E-X angle on a J-T-axial / trans-influence
# M-E bond may deviate from the crystal and STILL be plausibly the electronic geometry.  J-T is a LENGTH
# distortion (the M-E axial bond elongates) that barely moves the donor's OWN hybridisation angle, so an
# electronically-expected shift here is small; a whitelisted-bond donor distorted MORE than this is a
# genuine linearisation and MUST still fire -- the whitelist suppresses only modest relaxation, never a
# gross swing (the selenourea case's 80 deg is far past it, and Zn(d10) is not even whitelisted).
_WL_ANGLE_CAP = 30.0

# The heteroatom donors whose M-E-X bend this axis scores.  Carbon (only an explicit M-C carbene/aryl) and
# the terminal halides are excluded: a carbene's M-C-R bend is owned by the organic-geometry axes, and a
# terminal halide (F/Cl/Br/I) is monodentate (0 substituents -> no bend).
_DONOR_ANGLE_ELEMS = frozenset("O N S P Se Te".split())

# ---- STRUCTURAL LOCKS, env-liftable (2026-07-29, default = today's behaviour, byte-identical off) ----
# Two locks make this axis structurally blind to whole classes of donor, and neither is a measurement
# decision -- both were scoping choices:
#   * `_DONOR_ANGLE_ELEMS` has NO CARBON, so every M-C carbene / aryl / alkyl donor (~3000 systems)
#     has no M-C-X angle observed anywhere in the eye.  The comment above cedes it to "the organic
#     geometry axes", but those are metal-blind: they score C-C-C and C-N-C, never M-C-X.  Nothing
#     measures the angle AT a carbon donor.  Boron, silicon, arsenic, antimony, bismuth, germanium and
#     tin donors are missing for the same reason -- the set is a list, not a principle.
#   * the `1 <= n_sub <= 2` gate skips every donor with >= 3 substituents, i.e. ALL phosphines, ALL
#     tertiary amines, ALL arsines/stibines -- by far the most common neutral donors in the CSD.  The
#     rationale ("the linearisation pattern does not apply") is about the ORIGINAL motivating defect,
#     not about whether the angle is measurable: a PR3 donor has three perfectly well-defined M-P-C
#     angles and the crystal states all three.
# DELFIN_EYE_DONOR_ANGLE_OPEN=1 lifts both (crystal-anchored, so the reference stays the crystal's own
# angle -- a donor the crystal draws at 180 deg still reads delta 0 and stays silent).  The maximum
# substituent count is capped so a hyper-coordinate perception artefact cannot flood the list.
_DONOR_ANGLE_OPEN = os.environ.get("DELFIN_EYE_DONOR_ANGLE_OPEN", "0") == "1"
# Universal donor set when open: everything that is not a metal, not hydrogen and not a noble gas.  A
# terminal halide still has 0 substituents and is skipped by the substituent count, not by its element.
_DONOR_ANGLE_ELEMS_OPEN = frozenset(
    "B C N O F Si P S Cl Ge As Se Br Sn Sb Te I Pb Bi Po At".split())
_N_SUB_MAX_OPEN = int(os.environ.get("DELFIN_EYE_DONOR_ANGLE_NSUB_MAX", "4"))


# ===================================================================================================
# crystal reference: precompute the crystal's OWN metal-donor-substituent angle SET ONCE per crystal
# ===================================================================================================
def crystal_donor_angle_reference(smi, ccdc_syms, ccdc_P, build_syms=None, build_P=None):
    """Precompute (ref, cmap) ONCE per crystal (reused across all build frames -- the crystal is constant).
    `build_syms`/`build_P` = the FULL frame-0 build (heavy+H); it anchors the correspondence so the metal M
    and donor E are cross-mapped against the SAME physical atoms the per-frame build angle uses.

      ref  : {(metal_rdkit, donor_rdkit): {"m": metal_elem, "e": donor_elem,
                                           "ca": [crystal M-E-X angles, sorted DESCENDING]}}
      cmap : {rdkit_idx: crystal_xyz_idx}   (build-anchored composition, graph-iso fallback)

    The substituents X are read LOCALLY from the CRYSTAL geometry (E's own covalent neighbours), NOT by
    cross-mapping each rdkit substituent (cmap[x] mis-maps a ligand-internal atom to a wrong / swapped
    crystal atom when the build differs from the crystal, fabricating 12 deg / 174 deg phantom angles); the
    2-/3-coordinate GATE uses the element-robust SMILES graph.  Only M and E are cross-mapped.

    ({}, {}) when no reliable correspondence / coordination sphere / qualifying donor exists."""
    if Chem is None or not ccdc_syms:
        return {}, {}
    ccdc_P = np.asarray(ccdc_P, float)
    m = Chem.MolFromSmiles(smi)
    if m is None:
        return {}, {}
    imap0 = _structure_mapping(list(build_syms), np.asarray(build_P, float), smi, m) \
        if (build_syms is not None and build_P is not None) else None
    cmap = _consistent_cmap(smi, m, list(ccdc_syms), ccdc_P, build_syms, build_P)
    if not cmap:
        return {}, {}
    metal_donors = _coord_donors_from_crystal(_metal_rdkit_idxs(smi), cmap, list(ccdc_syms), ccdc_P,
                                              imap0, smi=smi)
    if not metal_donors:
        return {}, cmap
    smi_syms = {a.GetIdx(): a.GetSymbol() for a in m.GetAtoms()}
    centre = _center_elems([a.GetSymbol() for a in m.GetAtoms()])
    smi_adj = _rdkit_heavy_adj(smi)
    ref = {}
    _elems = _DONOR_ANGLE_ELEMS_OPEN if _DONOR_ANGLE_OPEN else _DONOR_ANGLE_ELEMS
    _nsub_hi = _N_SUB_MAX_OPEN if _DONOR_ANGLE_OPEN else 2
    for mr, dons in metal_donors.items():
        if mr not in cmap:
            continue
        cm = cmap[mr]
        for e in dons:
            if smi_syms.get(e) not in _elems or e not in cmap:
                continue
            # 2- or 3-coordinate GATE (element-robust SMILES graph): 1-2 heavy substituents beside the
            # coordination centre(s).  0 = terminal M=E (no bend); >=3 = over-coordinated (the linearisation
            # pattern does not apply; a decoordination is the M-L axis's).
            # With DELFIN_EYE_DONOR_ANGLE_OPEN the upper bound rises to _N_SUB_MAX_OPEN so phosphines,
            # tertiary amines and arsines are scored too; 0 substituents still means "no bend to measure".
            n_sub_graph = sum(1 for nb in smi_adj.get(e, ()) if smi_syms.get(nb) not in centre)
            if not (1 <= n_sub_graph <= _nsub_hi):
                continue
            ce = cmap[e]
            cang = sorted((a for a in (_angle(ccdc_P[cm], ccdc_P[ce], ccdc_P[j])   # vertex at the donor E
                                       for j in _local_heavy_neighbors(ccdc_syms, ccdc_P, ce))
                           if a is not None), reverse=True)
            if cang:
                ref[(mr, e)] = {"m": smi_syms[mr], "e": smi_syms[e], "ca": cang}
    return ref, cmap


# ===================================================================================================
# THE CHECK -- per structure (one build frame)
# ===================================================================================================
def check_donor_angles(syms, P, smi, ref, whitelist=None, report=_REPORT_ANGLE):
    """Per coordinating heteroatom donor E: the build's SET of M-E-X angles (vertex at E, X = E's own
    covalent substituents read LOCALLY from the build geometry) vs the crystal's SET (from the crystal
    geometry).  The two sorted-DESCENDING sets are RANK-MATCHED -- the build's straightest substituent
    angle vs the crystal's straightest, its second vs the crystal's second, ... -- and the worst signed
    rank deviation is the donor's defect.  Sorting makes the comparison SWAP-INVARIANT: the two
    graph-equivalent carbons flanking an imine/pyridine N cannot fabricate a defect by exchanging labels
    (the automorphism that a cross-mapped M-E-X would mis-read).  BIDIRECTIONAL (signed delta = build -
    crystal: positive = opened / straightened toward linear, negative = compressed / over-pinched).

    WHITELIST (optional, find_electronic_geometry.electronic_whitelist): (m_rdkit, l_rdkit) bonds
    electronically-expected LONG (J-T axial / trans-influence).  A donor whose M-E bond is whitelisted is
    suppressed only for a MODEST deviation (<= _WL_ANGLE_CAP); a gross linearisation still fires.  None =>
    byte-identical to the pre-whitelist path.

    Returns a severity-sorted anomaly list {type, where, detail, severity, delta, direction, m, e,
    build_ang, crystal_ang, hard}.  None only when the SMILES cannot be placed on this build frame."""
    if Chem is None or not ref:
        return []
    m = Chem.MolFromSmiles(smi)
    if m is None:
        return []
    P = np.asarray(P, float)
    imap = _structure_mapping(list(syms), P, smi, m)
    if imap is None:
        return None
    wl = whitelist or set()
    anoms = []
    for (mr, e), info in ref.items():
        if mr not in imap or e not in imap:
            continue
        bm, be = imap[mr], imap[e]
        ms = syms[bm]
        # build-coordination sanity: skip when the donor is not actually coordinated in the build
        # (decoordinated -> the M-L LENGTH axis owns it) -- its M-E-X angle is meaningless.
        if not _build_coord_ok(_dist(P[bm], P[be]), ms, syms[be]):
            continue
        # LOCAL build substituents of E (the SAME local rule as the crystal side -> each side reads the
        # donor's OWN substituents; only E and M are cross-mapped).
        bang = sorted((a for a in (_angle(P[bm], P[be], P[j])
                                   for j in _local_heavy_neighbors(syms, P, be))
                       if a is not None), reverse=True)
        ca = info["ca"]
        k = min(len(bang), len(ca))
        if k == 0:
            continue
        worst = 0.0
        wb = wc = None
        for i in range(k):
            d = bang[i] - ca[i]
            if abs(d) > abs(worst):
                worst = d; wb = bang[i]; wc = ca[i]
        adelta = abs(worst)
        if ((mr, e) in wl) and adelta <= _WL_ANGLE_CAP:
            continue
        if adelta <= report:
            continue
        es = syms[be]
        direction = "opened" if worst > 0 else "compressed"
        hard = adelta > _TOL_ANGLE
        what = ("the donor is straightened toward linear at the coordinating atom (build-linearised)"
                if direction == "opened" else
                "the donor is over-pinched at the coordinating atom vs the crystal")
        anoms.append({
            "type": "donor-angle-off",
            "where": f"{ms}{bm}-{es}{be}",
            "detail": (f"{ms}-{es}-X donor angle {wb:.0f} deg in the build vs crystal {wc:.0f} deg "
                       f"(delta {worst:+.0f} deg, {direction}) -- {what}"),
            "severity": round(adelta / _SEV_SCALE, 2), "delta": round(worst, 1), "direction": direction,
            "m": bm, "e": be,
            "build_ang": round(wb, 1), "crystal_ang": round(wc, 1), "hard": bool(hard)})
    anoms.sort(key=lambda a: -a["severity"])
    return anoms


def _hard(anoms):
    """Subset past the HARD flag threshold."""
    return [a for a in (anoms or []) if a.get("hard")]


# ===================================================================================================
# manifold aggregation (validate row)
# ===================================================================================================
_REFFREE = os.environ.get("DELFIN_EYE_DONOR_ANGLE_REFFREE", "0") == "1"
_REFFREE_EMPTY = {"donor_angle_reffree_dev": None, "donor_angle_reffree_dev_f0": None,
                  "donor_angle_reffree_n_hard": None, "donor_angle_reffree_n_soft": None,
                  "donor_angle_reffree_n_donors": None, "donor_angle_reffree_where": None}


def _reffree_donor_angle(frames):
    """THE MISSING REFERENCE-FREE BRANCH (env DELFIN_EYE_DONOR_ANGLE_REFFREE, default OFF).

    This axis is crystal-anchored end to end, so 46.7 % of its rows are null -- every system whose
    crystal fragment does not map, plus the 27.6 % that have no crystal at all.  Where the crystal is
    silent the axis has nothing, even though the donor angle is perfectly measurable from first
    principles: a pyramidal donor's X-D-X angle follows the PERIOD RULE (109.25 N / 103.75 P / 102.50
    As / 99.75 Sb -- the s-p hybridisation defect down a group) and the M-D-X angle opens by the same
    budget, phi = 109.5 - 0.87*(theta - 109.5).  `find_angle_realism` measures exactly that, over the
    WHOLE periodic table and including carbon, so the branch is a delegation, not a second copy.

    ADDITIVE: separate `donor_angle_reffree_*` keys, no existing key touched, all-None when off."""
    if not _REFFREE or not frames:
        return dict(_REFFREE_EMPTY)
    try:
        from delfin.weddell.detectors import find_angle_realism as _AR
    except Exception:
        return dict(_REFFREE_EMPTY)
    per, hard, soft, where = [], [], [], []
    n_don = 0
    for syms, P in frames:
        at = [(s, float(p[0]), float(p[1]), float(p[2])) for s, p in zip(list(syms), np.asarray(P))]
        try:
            rec = _AR.pyramidal_donor_defects(at)
        except Exception:
            rec = []
        n_don = max(n_don, len(rec))
        per.append(max((r["dev"] for r in rec), default=0.0))
        hard.append(sum(1 for r in rec if r["dev"] > _AR._cut(_AR._PYR_CUT, r["elem"])))
        soft.append(sum(1 for r in rec if r["dev"] > _AR._cut(_AR._PYR_CUT, r["elem"], hard=False)))
        w = max(rec, key=lambda r: r["dev"], default=None)
        where.append(None if w is None else f"{w['elem']}{w['idx']} dev={w['dev']}")
    if not per:
        return dict(_REFFREE_EMPTY)
    return {"donor_angle_reffree_dev": round(max(per), 2),
            "donor_angle_reffree_dev_f0": round(per[0], 2),
            "donor_angle_reffree_n_hard": max(hard), "donor_angle_reffree_n_soft": max(soft),
            "donor_angle_reffree_n_donors": n_don,
            "donor_angle_reffree_where": where[int(np.argmax(per))]}


def manifold_worst_donor_angle(frames, smi, ccdc_syms=None, ccdc_P=None, whitelist=None):
    """Per-frame worst donor-atom-angle distortion over the WHOLE manifold AND the diversity-safe best-of.

    frames: list of (syms, P) heavy+H per build frame.  ccdc_*: the crystal metal fragment (anchors the
    reference).  whitelist: optional (m_rdkit,l_rdkit) electronic set (see check_donor_angles).

      donor_angle_worst_sev     : PER-FRAME worst hard distortion severity (loop sees a frame-0 defect)
      donor_angle_worst_delta   : signed deg of that worst triple (direction-carrying)
      donor_angle_worst_dir     : opened / compressed
      donor_angle_worst_where   : which metal-donor-substituent (diagnosis)
      donor_angle_worst_n       : how many hard triples on that worst frame
      donor_angle_realized      : BEST-OF -- some frame reproduces the crystal's donor angles (0 hard)?
      donor_angle_best_maxdev   : BEST-OF -- the smallest (over frames) worst-triple |delta| (deg)
      donor_angle_perframe_maxdev : per-frame worst |delta| over all frames (raw, deg)
      donor_angle_n_angles      : #M-E-X triples anchored to the crystal
    """
    empty = {
        "donor_angle_worst_sev": 0.0, "donor_angle_worst_delta": None, "donor_angle_worst_dir": None,
        "donor_angle_worst_where": None, "donor_angle_worst_n": 0, "donor_angle_realized": None,
        "donor_angle_best_maxdev": None, "donor_angle_perframe_maxdev": 0.0, "donor_angle_n_angles": 0,
    }
    empty.update(_reffree_donor_angle(frames))
    if Chem is None or ccdc_syms is None or ccdc_P is None or not frames:
        return empty
    ref = {}
    try:
        bs, bP = frames[0]
        ref, _cmap = crystal_donor_angle_reference(               # frame-0 FULL build anchors the map
            smi, list(ccdc_syms), np.asarray(ccdc_P, float), list(bs), np.asarray(bP, float))
    except Exception:
        ref = {}
    if not ref:
        return empty
    n_angles = sum(len(v["ca"]) for v in ref.values())
    worst_sev = 0.0
    worst_n = 0
    worst_where = worst_delta = worst_dir = None
    best_clean = None            # best-of: min hard-count over frames
    best_maxdev = None           # best-of: min over frames of the frame's worst |delta|
    pf_maxdev = 0.0              # per-frame worst: MAX over frames of the frame's worst |delta| (raw)
    for syms, P in frames:
        an = check_donor_angles(list(syms), np.asarray(P, float), smi, ref, whitelist=whitelist,
                                report=0.0)
        if an is None:
            continue
        hard = _hard(an)
        best_clean = len(hard) if best_clean is None else min(best_clean, len(hard))
        frame_maxdev = max((abs(a["delta"]) for a in an), default=0.0)
        best_maxdev = frame_maxdev if best_maxdev is None else min(best_maxdev, frame_maxdev)
        pf_maxdev = max(pf_maxdev, frame_maxdev)
        if hard and hard[0]["severity"] > worst_sev:
            worst_sev = hard[0]["severity"]
            worst_n = len(hard)
            worst_where = hard[0]["where"]
            worst_delta = hard[0]["delta"]
            worst_dir = hard[0]["direction"]
    out = dict(empty)                       # carries the reference-free keys computed above
    out.update({
        "donor_angle_worst_sev": round(worst_sev, 2),
        "donor_angle_worst_delta": worst_delta,
        "donor_angle_worst_dir": worst_dir,
        "donor_angle_worst_where": worst_where,
        "donor_angle_worst_n": worst_n,
        "donor_angle_realized": (best_clean == 0) if best_clean is not None else None,
        "donor_angle_best_maxdev": (round(best_maxdev, 1) if best_maxdev is not None else None),
        "donor_angle_perframe_maxdev": round(pf_maxdev, 1),
        "donor_angle_n_angles": n_angles,
    })
    return out


# ===================================================================================================
# inspect (frame 0)
# ===================================================================================================
def inspect_donor_angle(build_syms, build_P, smi, ccdc_full_syms=None, ccdc_full_P=None, whitelist=None):
    """The DONOR-ANGLE verdict for inspect (frame 0): biggest-first distortion list + a header summary.
    Anchors to the crystal metal fragment when supplied.  Returns {anoms, n_angles, source}."""
    ref = {}
    if ccdc_full_syms is not None and ccdc_full_P is not None:
        fs, fp = extract_crystal_fragment(ccdc_full_syms, ccdc_full_P, build_syms)
        if fs is not None:
            try:
                ref, _cmap = crystal_donor_angle_reference(        # frame-0 FULL build anchors the map
                    smi, fs, fp, list(build_syms), np.asarray(build_P, float))
            except Exception:
                ref = {}
    an = check_donor_angles(list(build_syms), np.asarray(build_P, float), smi, ref, whitelist=whitelist)
    n_ang = sum(len(v["ca"]) for v in ref.values()) if ref else 0
    return {"anoms": an or [], "n_angles": n_ang, "n_donors": len(ref),
            "source": "crystal" if ref else "no-crystal"}


# ===================================================================================================
# CLI -- calibration + two-sided verification (dev / evidence; the eye verdict travels via eye.py)
# ===================================================================================================
def _read_xyz_single(path):
    from delfin.weddell.detectors.csd_rmsd_best_isomer import parse_xyz_single
    from pathlib import Path
    at = parse_xyz_single(Path(path))
    return [s for s, _ in at], np.array([p for _, p in at])


def _read_frames(path):
    """The MANTA build frames only (drop the appended CCDC crystal frame the v1000 eval files carry)."""
    from delfin.weddell.detectors.csd_rmsd_best_isomer import parse_xyz_multiframe
    out = []
    for lbl, at in parse_xyz_multiframe(path):
        if "CCDC crystal" in (lbl or ""):
            continue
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
    _BATCH = _config.smiles_pool()      # the `<id>;<SMILES>` pool file (WEDDELL_SMILES_POOL); None = not configured

    def _smiles_of(rid):
        if not _BATCH or not os.path.isfile(_BATCH):
            sys.exit("no SMILES pool file configured: set WEDDELL_SMILES_POOL to a <id>;<SMILES> file")
        try:
            for l in open(_BATCH):
                if l.startswith(rid + ";"):
                    return l.rstrip().split(";", 1)[1]
        except Exception:
            pass
        return None

    cmd = sys.argv[1] if len(sys.argv) > 1 else "help"

    if cmd == "crystal":
        # crystal <rid> <ccdc_dir> -- the crystal's OWN metal-donor-substituent angles (the reference)
        rid, ccdc_dir = sys.argv[2], sys.argv[3]
        smi = _smiles_of(rid)
        cs, cP = _read_xyz_single(os.path.join(ccdc_dir, rid + ".xyz"))
        fs, fp = extract_crystal_fragment(cs, cP, cs)
        ref, cmap = crystal_donor_angle_reference(smi, fs, fp)
        n_ang = sum(len(v["ca"]) for v in ref.values())
        print(f"{rid}  n_donors={len(ref)}  n_angles={n_ang}  smi={smi}")
        for (mr, e), info in sorted(ref.items()):
            angs = "  ".join(f"{a:.1f}" for a in info["ca"])
            print(f"  rdkit M{mr}-{info['m']} E{e}-{info['e']}  crystal M-E-X = [{angs}] deg")

    elif cmd == "check":
        # check <build_xyz> <rid> <ccdc_dir> [--dump]
        build_xyz, rid, ccdc_dir = sys.argv[2], sys.argv[3], sys.argv[4]
        smi = _smiles_of(rid)
        frames = _read_frames(build_xyz)
        cpath = os.path.join(ccdc_dir, rid + ".xyz")
        cs = cP = None
        if os.path.exists(cpath):
            cs, cP = _crystal_fragment(cpath, frames[0][0])
        res = manifold_worst_donor_angle(frames, smi, cs, cP)
        print(f"{rid}: {res}")
        if "--dump" in sys.argv and cs is not None:
            ref, _cmap = crystal_donor_angle_reference(
                smi, cs, cP, list(frames[0][0]), np.asarray(frames[0][1], float))
            for fi, (syms, P) in enumerate(frames):
                an = check_donor_angles(list(syms), np.asarray(P, float), smi, ref)
                print(f"  --- frame {fi}: {len(_hard(an or []))} hard / {len(an or [])} reported ---")
                for a in (an or []):
                    tag = " <== HARD" if a.get("hard") else ""
                    print(f"    [{a['type']}] {a['where']:24} build={a['build_ang']:6.1f} "
                          f"crystal={a['crystal_ang']:6.1f} delta={a['delta']:+6.1f} "
                          f"sev={a['severity']:.2f}{tag}")

    elif cmd == "verify":
        # TWO-SIDED evidence.
        #   --fire   <rids>  builds/<rid>.xyz vs crystal -> systems whose manifold NEVER reproduces the
        #                    crystal donor angles (per-frame worst hard distortion), biggest-first.
        #   --silent <rids>  the crystal's OWN structure as the "build" -> must have NO distortion
        #                    (build:=crystal -> delta 0).  Counts FALSE fires (target 0).
        builds = sys.argv[sys.argv.index("--builds") + 1]
        ccdc = sys.argv[sys.argv.index("--ccdc") + 1]
        if "--fire" in sys.argv:
            rids = [l.strip() for l in open(sys.argv[sys.argv.index("--fire") + 1]) if l.strip()]
            fires = []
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
                    res = manifold_worst_donor_angle(frames, smi, cs, cP)
                except Exception as e:
                    n_err += 1
                    print(f"  [err] {rid}: {e}")
                    continue
                if res["donor_angle_n_angles"] == 0:
                    n_skip += 1
                    continue
                n_ok += 1
                if res["donor_angle_worst_sev"] > 0:
                    fires.append((abs(res["donor_angle_worst_delta"] or 0), rid, res))
            fires.sort(reverse=True)
            print(f"=== FIRE side ({n_ok} scored, {n_skip} unscorable, {n_err} err): "
                  f"{len(fires)} fire (per-frame worst, biggest-first) ===")
            for ad, rid, r in fires:
                print(f"  {rid:9} {str(r['donor_angle_worst_where']):26} delta={r['donor_angle_worst_delta']:+6.0f} "
                      f"deg ({r['donor_angle_worst_dir']:10}) sev={r['donor_angle_worst_sev']:.2f} "
                      f"nbad={r['donor_angle_worst_n']} realized={r['donor_angle_realized']} "
                      f"best_maxdev={r['donor_angle_best_maxdev']} angles={r['donor_angle_n_angles']}")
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
                res = manifold_worst_donor_angle([(list(fs), np.asarray(fp, float))], smi, fs, fp)
                if res["donor_angle_n_angles"] == 0:
                    continue
                n_ok += 1
                if res["donor_angle_worst_sev"] > 0:
                    n_fire += 1
                    offenders.append((rid, res["donor_angle_worst_delta"], res["donor_angle_worst_where"]))
            print(f"=== SILENT side (crystal-vs-itself): {n_fire}/{n_ok} crystals false-fire "
                  f"(target 0) ===")
            for rid, dev, where in offenders[:40]:
                print(f"  FALSE-FIRE {rid}: delta={dev:+.0f} deg at {where}")

    elif cmd == "calibrate":
        # calibrate --builds D --ccdc D --rids F  -- the BEST-OF worst-triple |delta| distribution across a
        # champion build set (build-vs-crystal): the correctly-built bulk defines the NORMAL band, the
        # linearised donors are the upper tail.  Prints percentiles so the band is data-anchored (p99.9).
        builds = sys.argv[sys.argv.index("--builds") + 1]
        ccdc = sys.argv[sys.argv.index("--ccdc") + 1]
        rids = [l.strip() for l in open(sys.argv[sys.argv.index("--rids") + 1]) if l.strip()] \
            if "--rids" in sys.argv else \
            sorted(os.path.splitext(f)[0] for f in os.listdir(builds) if f.endswith(".xyz"))
        cap = int(sys.argv[sys.argv.index("--cap") + 1]) if "--cap" in sys.argv else 100000
        best_devs = []       # best-of worst-triple |delta| per system (diversity-safe)
        pf_devs = []         # per-frame worst |delta| per system
        n_ok = 0
        for rid in rids[:cap]:
            smi = _smiles_of(rid)
            bx = os.path.join(builds, rid + ".xyz")
            cx = os.path.join(ccdc, rid + ".xyz")
            if not (smi and os.path.exists(bx) and os.path.exists(cx)):
                continue
            try:
                frames = _read_frames(bx)
                cs, cP = _crystal_fragment(cx, frames[0][0])
                res = manifold_worst_donor_angle(frames, smi, cs, cP)
            except Exception:
                continue
            if res["donor_angle_n_angles"] == 0 or res["donor_angle_best_maxdev"] is None:
                continue
            n_ok += 1
            best_devs.append(res["donor_angle_best_maxdev"])
            pf_devs.append(res["donor_angle_perframe_maxdev"])

        def _pct(v, q):
            if not v:
                return None
            s = sorted(v)
            return round(s[min(len(s) - 1, int(q * len(s)))], 1)
        print(f"[calibrate] scored={n_ok}")
        for name, v in (("best_of_worsttriple_dev", best_devs), ("perframe_worsttriple_dev", pf_devs)):
            print(f"  {name:26} n={len(v)}  p50={_pct(v,0.50)}  p90={_pct(v,0.90)}  "
                  f"p95={_pct(v,0.95)}  p99={_pct(v,0.99)}  p99.9={_pct(v,0.999)}  "
                  f"max={round(max(v),1) if v else None}")

    else:
        print("usage: find_donor_angle.py {crystal <rid> <ccdc_dir> | check <build_xyz> <rid> <ccdc_dir> "
              "[--dump] | verify --builds D --ccdc D [--fire f] [--silent f] | "
              "calibrate --builds D --ccdc D [--rids f] [--cap N]}")
