#!/usr/bin/env python3
"""find_coord_angle.py -- COORDINATION-ANGLE axis (Axis 9, dual ground truth, BIDIRECTIONAL).

THE angular twin of the M-L LENGTH axis, and the #1 remaining eye blind spot (universality audit
2026-07-16).  On 981 champion builds the eye catches 97% of genuinely-differing systems, but the b-list
(build != crystal, all 8 axes silent) is dominated by ANGULAR misses: the donor-metal-donor COORDINATION
ANGLES are distorted vs the crystal (a Cl-Co-Se angle opened 77->137 deg, an azacage N-V-N angle
128->74 deg) while the bond LENGTHS are correct.  So:
  * the M-L LENGTH axis is silent (lengths right),
  * the graph-geometry / per-atom axis is silent (each atom's LOCAL environment is fine),
  * the ARRANGEMENT axis (Axis 2) is silent -- it fires ONLY on a categorical cis<->trans MolBar-distinct
    SWAP, so a donor pair distorted from 77 to 137 deg (BOTH cis) or 99 to 148 deg (cis -> ambiguous) is
    a CONTINUOUS deviation that is NOT a clean swap, and Axis 2 never sees it.
The eye anchors LENGTHS (M-L axis) and DIHEDRALS (torsion axis) to the crystal but had NO
crystal-anchored coordination-ANGLE axis.  This is it.  (NB: the audit's PER-SYSTEM sweep OVER-reported
several b-list angles via a topology-map automorphism / pendant-atom mis-pairing -- e.g. it read
64, 70 and 90 deg on three systems where the CONSISTENT map here reads a real 11, 5, 0 (good builds).  This
axis therefore uses the build-anchored consistent map + a build-coordination filter to fire ONLY on the
genuine distortions, never on those artifacts.)

DUAL GROUND TRUTH (CCDC authority), exactly like the M-L LENGTH axis:
  the ideal for a donor-metal-donor angle is the CRYSTAL's OWN angle for that same donor pair, mapped
  SMILES<->crystal by a BUILD-ANCHORED geometric correspondence (element-aware Hungarian-Kabsch, so build
  and crystal use the SAME physical atoms -- a CONTINUOUS angle is automorphism-SENSITIVE and an
  independent topology graph-iso on each side picks different automorphisms on a symmetric sphere,
  fabricating spurious angles), with the topology graph-iso as the fallback.  AUTHORITATIVE and UNIVERSAL:
  no hardcoded per-polyhedron / per-metal ideal-angle table -- any metal, any coordination number, any
  block (s/p/d/f) is handled by ONE rule, the crystal's own angle.  The audit flagged high-CN lanthanides
  as the worst hit precisely because a fixed-polyhedron ideal cannot describe an irregular CN-9/CN-10
  sphere, but the crystal's own angle can.

DONORS are identified GEOMETRICALLY from the CRYSTAL coordination sphere (reused
find_arrangement._coord_donors_from_crystal, apex rule) -- NOT from the SMILES bonds -- so a dative /
apical donor that is coordinated but not a written M-L bond is still seen.

DE-DUP with the ARRANGEMENT axis (Axis 2): a donor pair that is a clean categorical cis<->trans SWAP is
OWNED by Axis 2 and SKIPPED here, so a true swap is never double-counted.  Axis 9 fires on the
CONTINUOUS angular deviation that is NOT a clean swap (they complement).

CONSUMES the ELECTRONIC axis (Axis 8) whitelist: an angle that involves a Jahn-Teller-axial /
trans-influence bond the electronic axis already owns is electronically-EXPECTED to be distorted, so it
is not double-reported here.

BIDIRECTIONAL (signed delta build-crystal: compressed vs opened), biggest-first.  DIVERSITY-SAFE: a
manifold legitimately holds different isomers/conformers on different frames, so the gate-relevant
signal is BEST-OF (`coord_angle_realized` = SOME frame reproduces the crystal's angles); the PER-FRAME
worst is ALSO reported so the loop sees a frame-0 distortion the best-of would hide (the M-L axis pairs
the two the same way).

XRD-silent BY CONSTRUCTION (build := crystal -> every angle equal -> delta 0).  License-clean (the SMILES
is the INPUT; CCDC only anchors the per-pair reference + the coordination sphere).  READ-ONLY /
informational: NOT folded into the manifold gate, NOT a never-worse floor -- gate-readiness is assessed
AFTER the human calibration round on the two-sided evidence.
"""
from __future__ import annotations

import math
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

# Reuse the M-L axis machinery + the arrangement axis donor detection VERBATIM -- the SAME
# dual-ground-truth correspondence and the SAME geometric coordination sphere, so build<->crystal atom
# mapping and the donor set are byte-consistent across the eye's crystal-anchored axes.
from delfin.weddell.detectors.find_ml_bond_length import (                                 # noqa: E402
    _structure_mapping, extract_crystal_fragment, _dist, ml_bonds_from_smiles,
)
from delfin.weddell.detectors.find_arrangement import (                                    # noqa: E402
    crystal_atom_mapping, _coord_donors_from_crystal, _metal_rdkit_idxs, _angle, _cls,
    _TRANS_MIN, _CIS_MAX, _SWAP_DEV_MIN,
)
# NB: the coordination-CENTRE policy (_center_elems) and the symmetry-robust build<->crystal
# correspondence (_atom_correspondence) of the M-L axis are BOTH reused -- transitively via
# _metal_rdkit_idxs (which calls _center_elems) and directly in _build_xyz_to_crystal.
from delfin.weddell.detectors.csd_rmsd_best_isomer import COV_R as _COV                    # noqa: E402

# ---- thresholds (calibrated to fire on the b-list angular distortions, silent on clean CCDC
# crystal-vs-itself + a real distorted-but-legitimate crystal) --------------------------------------
# CRYSTAL-ANCHORED: the crystal IS the exact truth for this donor pair's angle, so the only tolerance is
# the LEGITIMATE build-vs-crystal difference (thermal + gas-phase-vs-packing + soft-conformer).  A
# coordination angle is SOFT (bends cheaply), so its legitimate build-vs-crystal spread is WIDER than the
# M-L LENGTH tolerance.  Calibrated CONSERVATIVELY (silent on clean crystals -- crystal-vs-itself = 0 on
# 967/967 -- AND under the natural within-category variation the ARRANGEMENT axis already tolerates: its
# cis band runs to 125 deg and trans from 150 deg, i.e. an angle may drift ~25-35 deg and still be the
# SAME arrangement, so Axis 9 fires only BEYOND that).  On the 14-entry b-list this band SEPARATES the
# 5 genuine distortions (60, 55, 51, 45, 35 deg) from the good builds
# the AUDIT SWEEP had OVER-reported via a topology-map automorphism / pendant-atom mis-pairing (with the
# BUILD-ANCHORED consistent map + build-coordination filter below, the three systems read a real 11, 5
# and 0 deg instead of the sweep's 64, 70 and 90; three more read 11, 8 and 19) -- so a LOWER band would
# REINTRODUCE the sweep's false fires.  READ-ONLY + calibratable by a human calibration round: the champion build-vs-crystal
# distribution is p50~22 / p90~60 / p99~100 deg (see `calibrate`) -- the median is the BLIND SPOT itself
# (the eye never scored angles), NOT a normal band, so the band is anchored to clean crystals +
# arrangement-category width, never to that median.
_TOL_ANGLE = 25.0        # flag |build - crystal| beyond this (deg)
_REPORT_ANGLE = 15.0     # inspect surfaces smaller deltas too (informational, below the hard flag)
_SEV_SCALE = 20.0        # severity = |delta| / this  (30 deg -> 1.5, 55 deg -> 2.75, 92 deg -> 4.6)

# A pair whose crystal angle is itself in the cis/trans ambiguous band (125..150) is a soft hinge the
# crystal packing already bends a lot; require a LARGER delta there before flagging (avoid firing on a
# genuinely floppy hinge).  Below/above the band the crystal angle is a well-defined cis (<125) or trans
# (>150) target, so the base tolerance applies.
_TOL_AMBIG_EXTRA = 8.0   # extra deg of tolerance when the crystal angle is 125..150 (soft hinge)

# Electronic-whitelist suppression CAP (deg): the most a J-T-axial / trans-influence angle may deviate
# from the crystal and STILL be plausibly the electronic geometry rather than a defect.  J-T is a
# tetragonal LENGTH distortion (axial bonds elongate) that leaves the axial/equatorial ANGLES near 90 deg,
# so an electronically-expected angular shift is small; a whitelisted-bond pair distorted MORE than this
# is a genuine coordination defect (a donor swung off its site) and MUST still fire -- the whitelist
# suppresses modest electronic angular relaxation, never a gross swing.
_WL_ANGLE_CAP = 30.0

# BUILD-coordination sanity: Axis 9 compares the angles of donors that are ACTUALLY COORDINATED in the
# build.  A donor coordinated in the crystal but sitting far from the metal in the build is either
# DECOORDINATED (a length defect the M-L axis owns) or a symmetric-ligand MIS-PAIRING (a pendant
# graph-equivalent arm the geometric correspondence mis-assigned -- one build's pendant N at 4.22 A was
# paired to a crystal donor and manufactured a spurious 75 deg "distortion").  Either way its ANGLE is
# meaningless, so a pair is skipped when a donor's BUILD metal distance exceeds this metal-aware cutoff.
def _build_coord_ok(m_dist, metal, donor):
    return m_dist <= max(3.4, 1.5 * (_COV.get(metal, 1.5) + _COV.get(donor, 0.9)))


def _crystal_ambiguous(ca):
    return _CIS_MAX < ca < _TRANS_MIN


def _build_xyz_to_crystal(build_syms, build_P, ccdc_syms, ccdc_P):
    """{build_xyz_idx -> crystal_xyz_idx} for the HEAVY atoms, via the proven symmetry-robust
    element-aware Hungarian-Kabsch correspondence (find_csd_vs_delfin_diff._atom_correspondence): it
    aligns the build's heavy skeleton onto the crystal and pairs each build atom with its
    geometrically-nearest crystal atom of the same element.  {} on failure."""
    try:
        from delfin.weddell.detectors.find_csd_vs_delfin_diff import _atom_correspondence
    except Exception:
        return {}
    build_P = np.asarray(build_P, float)
    ccdc_P = np.asarray(ccdc_P, float)
    bh_xyz = [i for i in range(len(build_syms)) if build_syms[i] != "H"]
    bh = [(build_syms[i], build_P[i]) for i in bh_xyz]
    csd = [(ccdc_syms[i], ccdc_P[i]) for i in range(len(ccdc_syms))]
    if len(bh) < 3 or len(csd) < 3:
        return {}
    try:
        corr = _atom_correspondence(csd, bh)
    except Exception:
        corr = None
    if not corr:
        return {}
    return {bh_xyz[bi]: ci for ci, bi in corr["pairs"]}          # build_xyz_idx -> crystal_xyz_idx


def _consistent_cmap(smi, m, ccdc_syms, ccdc_P, build_syms, build_P):
    """rdkit atom idx -> crystal xyz idx, GEOMETRICALLY CONSISTENT with the build's OWN per-frame map.

    UNLIKE the M-L LENGTH / ARRANGEMENT axes -- which prefer the TOPOLOGY graph-isomorphism -- a
    CONTINUOUS angle comparison is AUTOMORPHISM-SENSITIVE: on a symmetric coordination sphere (a
    homoleptic HfI8, an M(PR3)n) the graph iso legitimately admits MANY automorphisms, and an
    independent build map and crystal map can pick DIFFERENT ones -- so rdkit index k lands on physical
    iodide A in the build but iodide B in the crystal and the "angle" is between unrelated sites (a homoleptic
    HfI8 crystal read I-Hf-I 14 deg from exactly this mismatch; the crystal-vs-itself silent test false-fired on 174
    of 254).  The cure is to COMPOSE through the build's own map: rdkit --(_structure_mapping)-->
    build_xyz --(element-aware Hungarian-Kabsch)--> crystal_xyz.  Because check_coord_angles measures the
    build angle with the SAME _structure_mapping, both sides trace to the SAME physical build atom -- the
    residual is the TRUE angular distortion, and a correctly-built (or symmetric) sphere reads 0.
    FALLBACK (no build frame, e.g. the `crystal` informational CLI) = the topology map."""
    if build_syms is not None and build_P is not None and m is not None:
        imap0 = _structure_mapping(list(build_syms), np.asarray(build_P, float), smi, m)  # rdkit->build_xyz
        b2c = _build_xyz_to_crystal(build_syms, build_P, ccdc_syms, ccdc_P)              # build_xyz->crystal
        if imap0 and b2c:
            cmap = {r: b2c[bx] for r, bx in imap0.items() if bx in b2c}
            if cmap:
                return cmap
    bh = None
    if build_syms is not None:
        bh = ([s for s in build_syms if s != "H"],
              [np.asarray(build_P, float)[i] for i in range(len(build_syms)) if build_syms[i] != "H"])
    return crystal_atom_mapping(smi, list(ccdc_syms), ccdc_P,
                                bh[0] if bh else None, bh[1] if bh else None)


# ===================================================================================================
# crystal reference: precompute the crystal's OWN donor-metal-donor angles ONCE per crystal
# ===================================================================================================
def crystal_coord_angle_reference(smi, ccdc_syms, ccdc_P, build_syms=None, build_P=None):
    """Precompute (metal_donors, cmap, ref_angles) ONCE per crystal (reused across all build frames --
    the crystal is constant).  `build_syms`/`build_P` = the FULL frame-0 build (heavy+H); it anchors the
    correspondence so the crystal reference is measured against the SAME physical atoms the per-frame
    build angle uses.

      metal_donors : {metal_rdkit: [donor_rdkit, ...]}  (GEOMETRIC crystal coordination sphere, apex rule)
      cmap         : {rdkit_idx: crystal_xyz_idx}       (build-anchored composition, graph-iso fallback)
      ref_angles   : {(metal_rdkit, l1_rdkit, l2_rdkit): crystal_angle_deg}  (l1 < l2)

    ({}, {}, {}) when no reliable correspondence / coordination sphere exists."""
    if Chem is None or not ccdc_syms:
        return {}, {}, {}
    ccdc_P = np.asarray(ccdc_P, float)
    m = Chem.MolFromSmiles(smi)
    if m is None:
        return {}, {}, {}
    imap0 = _structure_mapping(list(build_syms), np.asarray(build_P, float), smi, m) \
        if (build_syms is not None and build_P is not None) else None
    cmap = _consistent_cmap(smi, m, list(ccdc_syms), ccdc_P, build_syms, build_P)
    if not cmap:
        return {}, {}, {}
    metal_donors = _coord_donors_from_crystal(_metal_rdkit_idxs(smi), cmap, list(ccdc_syms), ccdc_P,
                                              imap0, smi=smi)
    if not metal_donors:
        return {}, cmap, {}
    ref = {}
    for mr, dons in metal_donors.items():
        if mr not in cmap:
            continue
        for a in range(len(dons)):
            for b in range(a + 1, len(dons)):
                l1, l2 = dons[a], dons[b]
                if l1 not in cmap or l2 not in cmap:
                    continue
                ca = _angle(ccdc_P[cmap[l1]], ccdc_P[cmap[mr]], ccdc_P[cmap[l2]])
                if ca is not None:
                    ref[(mr, l1, l2)] = ca
    return metal_donors, cmap, ref


# ===================================================================================================
# THE CHECK -- per structure (one build frame)
# ===================================================================================================
def check_coord_angles(syms, P, smi, ref_angles, whitelist=None, report=_REPORT_ANGLE):
    """Per donor-metal-donor pair: build angle vs the CRYSTAL's OWN angle for that same pair.  Flag
    |build - crystal| beyond the calibrated band.  BIDIRECTIONAL (signed delta = build - crystal:
    negative = compressed / pinched, positive = opened / straightened).

    DE-DUP: a pair that is a clean categorical cis<->trans SWAP (both sides cleanly classified and
    opposite, delta >= the arrangement swap floor) is OWNED by the ARRANGEMENT axis and skipped here.

    WHITELIST (optional, from find_electronic_geometry.electronic_whitelist): (m_rdkit, l_rdkit) bonds
    that are electronically-expected LONG (Jahn-Teller axial / trans-influence).  A pair that involves
    such a bond is electronically-expected to be angularly distorted, so it is suppressed (the ELECTRONIC
    axis owns it; the two axes never double-report).  None => byte-identical to the pre-whitelist path.

    Returns a severity-sorted anomaly list
    {type, where, detail, severity, delta, direction, m, l1, l2, build_ang, crystal_ang}.  None only when
    the SMILES cannot be placed on this build frame (not a DELFIN build)."""
    if Chem is None or not ref_angles:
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
    for (mr, l1, l2), ca in ref_angles.items():
        if mr not in imap or l1 not in imap or l2 not in imap:
            continue
        # build-coordination sanity: skip a pair when either donor is not actually coordinated in the
        # build (decoordinated -> M-L LENGTH axis; or a symmetric-ligand pendant mis-pairing) -- its
        # angle is meaningless.
        ms = syms[imap[mr]]
        d1 = _dist(P[imap[mr]], P[imap[l1]]); d2 = _dist(P[imap[mr]], P[imap[l2]])
        if not (_build_coord_ok(d1, ms, syms[imap[l1]]) and _build_coord_ok(d2, ms, syms[imap[l2]])):
            continue
        ba = _angle(P[imap[l1]], P[imap[mr]], P[imap[l2]])
        if ba is None:
            continue
        delta = ba - ca
        adelta = abs(delta)
        # de-dup: a clean cis<->trans swap belongs to the ARRANGEMENT axis (Axis 2).
        bc, cc = _cls(ba), _cls(ca)
        if bc and cc and bc != cc and adelta >= _SWAP_DEV_MIN:
            continue
        # electronic whitelist: a MODEST angular deviation on a J-T-axial / trans-influence bond is
        # electronically expected -> suppress (the ELECTRONIC axis owns it); a GROSS swing still fires.
        if ((mr, l1) in wl or (mr, l2) in wl) and adelta <= _WL_ANGLE_CAP:
            continue
        tol = _TOL_ANGLE + (_TOL_AMBIG_EXTRA if _crystal_ambiguous(ca) else 0.0)
        if adelta <= report:
            continue
        s1 = syms[imap[l1]]; s2 = syms[imap[l2]]
        direction = "opened" if delta > 0 else "compressed"
        hard = adelta > tol
        anoms.append({
            "type": "coord-angle-off",
            "where": f"{ms}{imap[mr]}-{s1}{imap[l1]}/{s2}{imap[l2]}",
            "detail": (f"{s1}-{ms}-{s2} donor angle {ba:.0f} deg in the build vs crystal {ca:.0f} deg "
                       f"(delta {delta:+.0f} deg, {direction}) -- coordination polyhedron distorted vs "
                       f"the crystal"),
            "severity": round(adelta / _SEV_SCALE, 2), "delta": round(delta, 1), "direction": direction,
            "m": imap[mr], "l1": imap[l1], "l2": imap[l2],
            "build_ang": round(ba, 1), "crystal_ang": round(ca, 1), "hard": bool(hard)})
    anoms.sort(key=lambda a: -a["severity"])
    return anoms


def _hard(anoms):
    """Subset past the HARD flag threshold (crystal-anchored: the ambiguous-band extra tolerance is
    already baked into each anomaly's `hard` flag)."""
    return [a for a in (anoms or []) if a.get("hard")]


# ===================================================================================================
# manifold aggregation (validate row)
# ===================================================================================================
def manifold_worst_coord_angle(frames, smi, ccdc_syms=None, ccdc_P=None, whitelist=None):
    """Per-frame worst coordination-angle distortion over the WHOLE manifold AND the diversity-safe
    best-of.  Returns the validate columns.

    frames: list of (syms, P) heavy+H per build frame.  ccdc_*: the crystal metal fragment (anchors the
    reference).  whitelist: optional (m_rdkit,l_rdkit) electronic set (see check_coord_angles).

      coord_angle_worst_sev   : PER-FRAME worst hard distortion severity (loop sees a frame-0 defect)
      coord_angle_worst_delta : signed deg of that worst pair (direction-carrying)
      coord_angle_worst_dir   : opened / compressed
      coord_angle_worst_where : which donor pair (diagnosis)
      coord_angle_worst_n     : how many hard pairs on that worst frame
      coord_angle_realized    : BEST-OF -- some frame reproduces the crystal's angles (0 hard) ? (diversity-safe)
      coord_angle_best_maxdev : BEST-OF -- the smallest (over frames) worst-pair |delta| (deg)
      coord_angle_n_pairs     : #donor pairs anchored to the crystal
    """
    empty = {
        "coord_angle_worst_sev": 0.0, "coord_angle_worst_delta": None, "coord_angle_worst_dir": None,
        "coord_angle_worst_where": None, "coord_angle_worst_n": 0, "coord_angle_realized": None,
        "coord_angle_best_maxdev": None, "coord_angle_perframe_maxdev": 0.0, "coord_angle_n_pairs": 0,
    }
    if Chem is None or ccdc_syms is None or ccdc_P is None or not frames:
        return empty
    ref = {}
    try:
        bs, bP = frames[0]
        _md, _cmap, ref = crystal_coord_angle_reference(          # frame-0 FULL build anchors the map
            smi, list(ccdc_syms), np.asarray(ccdc_P, float), list(bs), np.asarray(bP, float))
    except Exception:
        ref = {}
    if not ref:
        return empty
    n_pairs = len(ref)
    worst_sev = 0.0
    worst_n = 0
    worst_where = worst_delta = worst_dir = None
    best_clean = None            # best-of: min hard-count over frames
    best_maxdev = None           # best-of: min over frames of the frame's worst |delta|
    pf_maxdev = 0.0              # per-frame worst: MAX over frames of the frame's worst |delta| (raw)
    for syms, P in frames:
        # report=0 -> the returned list carries EVERY non-swap non-whitelisted pair (so best_maxdev /
        # pf_maxdev are the true worst deviation, not gated by the inspect report threshold); _hard
        # filters to > tol.
        an = check_coord_angles(list(syms), np.asarray(P, float), smi, ref, whitelist=whitelist,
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
    return {
        "coord_angle_worst_sev": round(worst_sev, 2),
        "coord_angle_worst_delta": worst_delta,
        "coord_angle_worst_dir": worst_dir,
        "coord_angle_worst_where": worst_where,
        "coord_angle_worst_n": worst_n,
        "coord_angle_realized": (best_clean == 0) if best_clean is not None else None,
        "coord_angle_best_maxdev": (round(best_maxdev, 1) if best_maxdev is not None else None),
        "coord_angle_perframe_maxdev": round(pf_maxdev, 1),
        "coord_angle_n_pairs": n_pairs,
    }


# ===================================================================================================
# inspect (frame 0)
# ===================================================================================================
def inspect_coord_angle(build_syms, build_P, smi, ccdc_full_syms=None, ccdc_full_P=None, whitelist=None):
    """The COORDINATION-ANGLE verdict for inspect (frame 0): biggest-first distortion list + a header
    summary.  Anchors to the crystal metal fragment when supplied.  `whitelist` (optional) suppresses
    angles that involve an electronically-expected-long bond (see check_coord_angles).
    Returns {anoms, n_pairs, source}."""
    ref = {}
    if ccdc_full_syms is not None and ccdc_full_P is not None:
        fs, fp = extract_crystal_fragment(ccdc_full_syms, ccdc_full_P, build_syms)
        if fs is not None:
            try:
                _md, _cmap, ref = crystal_coord_angle_reference(   # frame-0 FULL build anchors the map
                    smi, fs, fp, list(build_syms), np.asarray(build_P, float))
            except Exception:
                ref = {}
    an = check_coord_angles(list(build_syms), np.asarray(build_P, float), smi, ref, whitelist=whitelist)
    return {"anoms": an or [], "n_pairs": len(ref), "source": "crystal" if ref else "no-crystal"}


# ===================================================================================================
# CLI -- calibration + two-sided verification (dev / evidence; the eye verdict travels via eye.py)
# ===================================================================================================
def _read_xyz_single(path):
    from delfin.weddell.detectors.csd_rmsd_best_isomer import parse_xyz_single
    from pathlib import Path
    at = parse_xyz_single(Path(path))
    return [s for s, _ in at], np.array([p for _, p in at])


def _read_frames(path):
    """The MANTA build frames only.  The v1000 eval files APPEND the CCDC crystal as a final frame
    ("... CCDC crystal (GROUND TRUTH)") in the crystal's OWN atom order -- that appended frame is the
    REFERENCE, not a build manifold frame, and its different ordering would pollute the best-of, so it
    is dropped here.  (A production manifold has no such frame -- eye.py hands manifold_worst_coord_angle
    the real build frames directly.)"""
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
    _BATCH = _config.smiles_pool()          # <id>|<SMILES> (or <id>;<SMILES>) pool file, may be None

    def _smiles_of(rid):
        if not _BATCH:
            sys.exit("no SMILES pool configured: set WEDDELL_SMILES_POOL to an <id>|<SMILES> file")
        return _config.smiles_for(rid, _BATCH)

    cmd = sys.argv[1] if len(sys.argv) > 1 else "help"

    if cmd == "crystal":
        # crystal <rid> <ccdc_dir> -- the crystal's OWN donor-metal-donor angles (the reference)
        rid, ccdc_dir = sys.argv[2], sys.argv[3]
        smi = _smiles_of(rid)
        cs, cP = _read_xyz_single(os.path.join(ccdc_dir, rid + ".xyz"))
        fs, fp = extract_crystal_fragment(cs, cP, cs)
        md, cmap, ref = crystal_coord_angle_reference(smi, fs, fp)
        print(f"{rid}  n_metals={len(md)}  n_donor_pairs={len(ref)}  smi={smi}")
        for (mr, l1, l2), ca in sorted(ref.items()):
            print(f"  rdkit {mr}-{l1}/{l2}  crystal={ca:6.1f}  ({_cls(ca)})")

    elif cmd == "check":
        # check <build_xyz> <rid> <ccdc_dir> [--dump]
        build_xyz, rid, ccdc_dir = sys.argv[2], sys.argv[3], sys.argv[4]
        smi = _smiles_of(rid)
        frames = _read_frames(build_xyz)
        cpath = os.path.join(ccdc_dir, rid + ".xyz")
        cs = cP = None
        if os.path.exists(cpath):
            cs, cP = _crystal_fragment(cpath, frames[0][0])
        res = manifold_worst_coord_angle(frames, smi, cs, cP)
        print(f"{rid}: {res}")
        if "--dump" in sys.argv and cs is not None:
            _md, _cmap, ref = crystal_coord_angle_reference(
                smi, cs, cP, list(frames[0][0]), np.asarray(frames[0][1], float))
            for fi, (syms, P) in enumerate(frames):
                an = check_coord_angles(list(syms), np.asarray(P, float), smi, ref)
                print(f"  --- frame {fi}: {len(_hard(an or []))} hard / {len(an or [])} reported ---")
                for a in (an or []):
                    tag = " <== HARD" if a.get("hard") else ""
                    print(f"    [{a['type']}] {a['where']:22} build={a['build_ang']:6.1f} "
                          f"crystal={a['crystal_ang']:6.1f} delta={a['delta']:+6.1f} "
                          f"sev={a['severity']:.2f}{tag}")

    elif cmd == "verify":
        # TWO-SIDED evidence.
        #   --fire   <rids>  builds/<rid>.xyz vs crystal  -> systems whose manifold NEVER reproduces the
        #                    crystal angles (per-frame worst hard distortion), biggest-first.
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
                    res = manifold_worst_coord_angle(frames, smi, cs, cP)
                except Exception as e:
                    n_err += 1
                    print(f"  [err] {rid}: {e}")
                    continue
                if res["coord_angle_n_pairs"] == 0:
                    n_skip += 1
                    continue
                n_ok += 1
                if res["coord_angle_worst_sev"] > 0:
                    fires.append((abs(res["coord_angle_worst_delta"] or 0), rid, res))
            fires.sort(reverse=True)
            print(f"=== FIRE side ({n_ok} scored, {n_skip} unscorable, {n_err} err): "
                  f"{len(fires)} fire (per-frame worst, biggest-first) ===")
            for ad, rid, r in fires:
                print(f"  {rid:9} {str(r['coord_angle_worst_where']):24} delta={r['coord_angle_worst_delta']:+6.0f} "
                      f"deg ({r['coord_angle_worst_dir']:10}) sev={r['coord_angle_worst_sev']:.2f} "
                      f"nbad={r['coord_angle_worst_n']} realized={r['coord_angle_realized']} "
                      f"best_maxdev={r['coord_angle_best_maxdev']} pairs={r['coord_angle_n_pairs']}")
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
                # crystal-as-build: one "frame" == the crystal fragment itself -> must be distortion-free.
                res = manifold_worst_coord_angle([(list(fs), np.asarray(fp, float))], smi, fs, fp)
                if res["coord_angle_n_pairs"] == 0:
                    continue
                n_ok += 1
                if res["coord_angle_worst_sev"] > 0:
                    n_fire += 1
                    offenders.append((rid, res["coord_angle_worst_delta"], res["coord_angle_worst_where"]))
            print(f"=== SILENT side (crystal-vs-itself): {n_fire}/{n_ok} crystals false-fire "
                  f"(target 0) ===")
            for rid, dev, where in offenders[:40]:
                print(f"  FALSE-FIRE {rid}: delta={dev:+.0f} deg at {where}")

    elif cmd == "calibrate":
        # calibrate --builds D --ccdc D --rids F  -- the BEST-OF worst-pair |delta| distribution across a
        # champion build set (build-vs-crystal): the correctly-built bulk defines the NORMAL band, the
        # audit's angular defects are the upper tail.  Prints percentiles so the band is data-anchored.
        builds = sys.argv[sys.argv.index("--builds") + 1]
        ccdc = sys.argv[sys.argv.index("--ccdc") + 1]
        rids = [l.strip() for l in open(sys.argv[sys.argv.index("--rids") + 1]) if l.strip()] \
            if "--rids" in sys.argv else \
            sorted(os.path.splitext(f)[0] for f in os.listdir(builds) if f.endswith(".xyz"))
        cap = int(sys.argv[sys.argv.index("--cap") + 1]) if "--cap" in sys.argv else 100000
        best_devs = []       # best-of worst-pair |delta| per system (diversity-safe)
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
                res = manifold_worst_coord_angle(frames, smi, cs, cP)
            except Exception:
                continue
            if res["coord_angle_n_pairs"] == 0 or res["coord_angle_best_maxdev"] is None:
                continue
            n_ok += 1
            best_devs.append(res["coord_angle_best_maxdev"])
            pf_devs.append(res["coord_angle_perframe_maxdev"])

        def _pct(v, q):
            if not v:
                return None
            s = sorted(v)
            return round(s[min(len(s) - 1, int(q * len(s)))], 1)
        print(f"[calibrate] scored={n_ok}")
        for name, v in (("best_of_worstpair_dev", best_devs), ("perframe_worstpair_dev", pf_devs)):
            print(f"  {name:24} n={len(v)}  p50={_pct(v,0.50)}  p90={_pct(v,0.90)}  "
                  f"p95={_pct(v,0.95)}  p99={_pct(v,0.99)}  max={round(max(v),1) if v else None}")

    else:
        print("usage: find_coord_angle.py {crystal <rid> <ccdc_dir> | check <build_xyz> <rid> <ccdc_dir> "
              "[--dump] | verify --builds D --ccdc D [--fire f] [--silent f] | "
              "calibrate --builds D --ccdc D [--rids f] [--cap N]}")
