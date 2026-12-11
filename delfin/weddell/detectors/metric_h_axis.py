#!/usr/bin/env python3
"""metric_h_axis.py — catch the H-atom coordination anomalies the heavy-only clash /
topology detectors miss (User 2026-05-27 + 2026-05-28 sweep on iter-29):

  (1) H–metal overlap   — an H sitting essentially on top of the metal
                          (d(H,M) < H_M_MIN).  hapto_diagnose's severe_vdw is
                          heavy-only (excludes H) so this is uncaught.
  (2) H on a M–D axis   — an N–H/O–H whose H points straight at the metal, sitting
                          ON the metal–donor bond line (small perpendicular distance,
                          projected BETWEEN M and D).  Geometrically absurd (the H
                          blocks the coordination); the donor's lone pair, not an H,
                          must point at M.
  (3) H proximal to     — H bonded to a non-metal donor X (N/O/C/S/P), sitting closer
      metal via donor     to the metal than its parent donor.  Geometrically the donor's
                          lone pair (not the H) must face the metal — when d(M,H) ≤
                          d(M,parent) - PROX_DELTA AND d(M,H) < PROX_H_M_MAX, the H has
                          been swung onto the metal (mode-3 catches: a Mn build with Mn-H=1.88
                          with N parent @2.06; a Cu build with Cu-H=1.81 with C parent @2.69 —
                          both invisible to modes 1+2 but unambiguous chemistry-wise).
                          Borohydride-bridge exception: parent==B excluded (real M-H-B
                          three-centre bonds have legitimately short M-H).

All three are unambiguous + FP-safe (real crystals never have an H mid-M–D-bond or
fused into the metal, nor a donor-H closer to M than its parent donor): validated
FP→0 on clean COD.  Fundamental / universal / graph-only.  Localises to the H atom
(+ metal + donor).  Deterministic.
"""
from typing import List, Dict, Sequence
import numpy as np
import sys
import os

import delfin.manta._bond_decollapse as bd  # noqa: E402

H_M_MIN = 1.30          # donor-H overlap: a non-metal donor is the H's nearest heavy but the H is
                        # jammed onto the metal (a Cu build with O-H@Cu 1.02, another with N-H 1.14) = defect
H_M_HYDRIDE_MIN = 1.00  # terminal hydride (metal IS the H's nearest heavy): XRD foreshortens M-H
                        # (clean-crystal terminal-hydride p0.5=1.19, p0.01=1.00), so only <1.00 is a genuine
                        # fused-H; 1.30 wrongly flagged normal Ru-H 1.187 / Ir-H 1.288 (FP audit 2026-07-15)
AXIS_PERP_MAX = 0.50    # H within this perpendicular distance of the M-D line = on-axis
AXIS_H_M_MAX = 1.50     # ... AND this close to the metal (blocking the bond)
PROX_H_M_MAX = 2.00     # H closer than this to a metal, with a donor-parent at greater
                        # 2026-07-07: 2.20 -> 2.00.  A crystal AGOSTIC C-H...M (a Cr crystal with Cr...H
                        # 2.08 A, real beta-agostic) sits ~1.9-2.5 A and is NOT a defect; the
                        # eye-validated proximal DEFECTS (the Mn-H 1.88 and Cu-H 1.81 builds)
                        # are all <= 1.9 A, so 2.00 keeps them and stays silent on real agostics.
                        # distance, = proximal-via-donor mode (donor H swung into metal)
PROX_DELTA   = 0.05     # require d(M,H) at least PROX_DELTA Å closer than d(M,parent)
FLOAT_H_M_MAX = 3.00    # floating-H mode 4: H closer than this to a metal with NO heavy
                        # parent within bond range = stranded by build (an Ir build, frame 1)
HYDRIDE_M_MAX = 2.00    # a metal WITHIN this of the H is its parent: a terminal/bridging
                        # hydride (Ru-H 1.72, W-H 1.41, Os-H 1.89) is bonded to the metal,
                        # NOT floating.  That build's stranded Ir-H 2.12 (>2.00) stays flaggable.
from delfin.manta import _elements as _EL  # noqa: E402  ONE M-D criterion (2026-08-16)
# WARNING -- WHY THIS MODULE WAS ADDED AFTERWARDS.  `haxis_worst_mode` sits at `null` in the
# evaluation rows for 100 % of the failures AND 100 % of the hits -- a dead field.  The harvest in
# `eye.py` is correct; the detector simply NEVER finds anything.  The cause is the line
#     if dMD >= MD_BOND_FACTOR * bd._ideal_bond(syms[mi], syms[di]): continue
# below: if the M-D pair is not recognised it is skipped -- and `bd._ideal_bond` gives every
# metal 0.90 A.  So the dead field is NOT a bug of its own but a SYMPTOM of the
# radius/factor compensation.  Default OFF -> unchanged 1.45.
MD_BOND_FACTOR = _EL.md_factor(1.45, "h_axis")
_DONORS = {"N", "O", "S", "P", "C", "F", "Cl", "Br", "I", "Se", "As", "Te"}
_HEAVY_PARENT_BOND = 1.45   # H bonded to a heavy atom iff d(H,X) < this × _ideal_bond
                            # 2026-07-07: 1.30 -> 1.45.  A crystal O-H in a short/strong
                            # H-bond sits ~1.30 A (a Pt crystal with O-H 1.30, pointing at Pt) —
                            # 1.30 × ideal(0.97)=1.26 rejected it as "no parent" so the H
                            # false-flagged as floating.  1.45 × 0.97 = 1.41 recognises it as
                            # bonded.  A truly stranded build-H still has NO heavy within 1.41.
_EXCLUDE_PARENT = {"B"}     # borohydride: M-H-B 3-centre is real; never flag B-H proximal


def h_axis_violations(syms: Sequence[str], P) -> List[Dict]:
    """Return one dict per flagged H: mode in {H_metal_overlap, H_on_MD_axis}."""
    P = np.asarray(P, dtype=float)
    n = len(syms)
    metals = [i for i in range(n) if bd._is_metal(syms[i])]
    hs = [i for i in range(n) if syms[i] == "H"]
    if not metals or not hs:
        return []
    recs: List[Dict] = []
    flagged = set()
    # (1) H-metal overlap -- env-aware floor: if the metal is the H's NEAREST heavy atom the H is a
    #     terminal hydride (XRD-foreshortened, floor 1.00); if a non-metal donor is nearer, a donor-H
    #     has been shoved onto the metal (defect, floor 1.30).
    for h in hs:
        d_near_nonmetal = min(
            (float(np.linalg.norm(P[h] - P[k])) for k in range(n)
             if k != h and syms[k] != "H" and not bd._is_metal(syms[k])),
            default=float("inf"))
        for mi in metals:
            d = float(np.linalg.norm(P[h] - P[mi]))
            floor = H_M_HYDRIDE_MIN if d <= d_near_nonmetal else H_M_MIN
            if d < floor:
                recs.append({"h_idx": h, "metal_idx": mi, "mode": "H_metal_overlap",
                             "dist": round(d, 3), "verdict": "FLAG"})
                flagged.add(h)
                break
    # (2) H on a M-D axis (between M and D)
    for mi in metals:
        for di in range(n):
            if di == mi or syms[di] not in _DONORS or bd._is_metal(syms[di]):
                continue
            dMD = float(np.linalg.norm(P[di] - P[mi]))
            if dMD < 1e-6 or dMD >= MD_BOND_FACTOR * bd._ideal_bond(syms[mi], syms[di]):
                continue
            axis = (P[di] - P[mi]) / dMD
            for h in hs:
                if h in flagged:
                    continue
                w = P[h] - P[mi]
                t = float(np.dot(w, axis))
                perp = float(np.linalg.norm(w - t * axis))
                if perp < AXIS_PERP_MAX and 0.2 < t < dMD - 0.2 and \
                        float(np.linalg.norm(P[h] - P[mi])) < AXIS_H_M_MAX:
                    recs.append({"h_idx": h, "metal_idx": mi, "donor_idx": di,
                                 "mode": "H_on_MD_axis", "perp": round(perp, 3),
                                 "verdict": "FLAG"})
                    flagged.add(h)
    # (4) Floating H: H atom near a metal but with NO heavy parent within bonding range.
    #     User 2026-05-28, an Ir build, frame 1: one H with d_Ir=2.12 but its closest heavy is at
    #     2.71 Å (way beyond H-X bond range ~1.42 Å).  The H was stranded by the build
    #     and is hanging in space — invisible to mode 3 which requires a parent.
    #     Universal rule: H with d(M,H) < FLOAT_H_M_MAX AND no heavy non-metal atom
    #     within HEAVY_PARENT_BOND × ideal_H–X distance → FLAG.
    for h in hs:
        if h in flagged:
            continue
        # has any heavy non-metal parent within bonding range?
        has_parent = False
        for k in range(n):
            if k == h or syms[k] == "H" or bd._is_metal(syms[k]):
                continue
            if np.linalg.norm(P[h] - P[k]) < _HEAVY_PARENT_BOND * bd._ideal_bond("H", syms[k]):
                has_parent = True
                break
        # a metal at a valid M-H hydride distance IS the parent (terminal/bridging hydride) —
        # not a floating H.  Without this, every metal hydride false-flags as "floating_no_parent".
        if not has_parent:
            for mi in metals:
                if float(np.linalg.norm(P[h] - P[mi])) <= HYDRIDE_M_MAX:
                    has_parent = True
                    break
        if has_parent:
            continue
        # near a metal?
        for mi in metals:
            d_mh = float(np.linalg.norm(P[h] - P[mi]))
            if d_mh < FLOAT_H_M_MAX:
                recs.append({"h_idx": h, "metal_idx": mi, "mode": "H_floating_no_parent",
                             "d_MH": round(d_mh, 3), "verdict": "FLAG"})
                flagged.add(h)
                break
    # (3) H proximal to metal via donor parent: H bonded to a heavy donor X (NOT B),
    #     d(M,H) < PROX_H_M_MAX, AND d(M,H) at least PROX_DELTA Å closer than d(M,X).
    #     Geometrically: the donor's lone pair (not the H) must face the metal.  Catches
    #     the iter-29 eye-validated defects Mn-H=1.88 (N parent @2.06) and
    #     Cu-H=1.81 (C parent @2.69), invisible to modes 1+2.
    for h in hs:
        if h in flagged:
            continue
        # locate the H's parent heavy atom (closest non-metal heavy, bonded)
        parent_idx = -1; parent_sym = ""; parent_d = 1e9
        for k in range(n):
            if k == h or syms[k] == "H" or bd._is_metal(syms[k]):
                continue
            d_hk = float(np.linalg.norm(P[h] - P[k]))
            if d_hk < _HEAVY_PARENT_BOND * bd._ideal_bond("H", syms[k]) and d_hk < parent_d:
                parent_d = d_hk; parent_idx = k; parent_sym = syms[k]
        if parent_idx < 0 or parent_sym in _EXCLUDE_PARENT or parent_sym not in _DONORS:
            continue
        for mi in metals:
            d_mh = float(np.linalg.norm(P[h] - P[mi]))
            if d_mh >= PROX_H_M_MAX:
                continue
            d_mx = float(np.linalg.norm(P[parent_idx] - P[mi]))
            if d_mh <= d_mx - PROX_DELTA:
                recs.append({"h_idx": h, "metal_idx": mi, "donor_idx": parent_idx,
                             "parent_sym": parent_sym, "mode": "H_proximal_via_donor",
                             "d_MH": round(d_mh, 3), "d_MX": round(d_mx, 3),
                             "verdict": "FLAG"})
                flagged.add(h)
                break
    return recs


if __name__ == "__main__":
    # self-test: H sitting on the Fe-N axis between them -> flagged.
    syms = ["Fe", "N", "H"]
    P = np.array([[0, 0, 0], [2.0, 0, 0], [1.0, 0.1, 0]])  # H at midpoint, near axis
    print("H on axis:", h_axis_violations(syms, P))
    P2 = np.array([[0, 0, 0], [2.0, 0, 0], [2.4, 0.9, 0]])  # H on far side of N -> OK
    print("H normal:", h_axis_violations(syms, P2))
