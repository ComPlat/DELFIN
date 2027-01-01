#!/usr/bin/env python3
"""metric_md_direction.py — CCDC-calibrated METAL-DONOR DIRECTIONALITY metric.

Question this metric answers
----------------------------
A metal-donor bond can have a perfect bond LENGTH and a perfect L-M-L ANGLE
yet still be physically wrong: the metal sits over the *pi-face* (ring normal)
of an aromatic / sp2 donor instead of in the in-plane lone-pair direction, or
the metal sits on the same side as an sp3 donor's substituents rather than
anti to them (where the lone pair points).

This is the documented "aromatic-N face-on attack" failure
(one reference crystal with an aromatic N donor: built ring-normal vs M-N =
0.8 deg instead of 90 deg; pipeline orientation-constraint missing).
Length/angle metrics pass it; orientation is unphysical. No existing detector
flags it, so this is a NEW orthogonal, geometry-only, graph-only metric.

Definition (per metal-donor bond, fully localized)
---------------------------------------------------
For each M-D pair (D in {N,O,P,S}, bonded to a metal):

  AROMATIC / sp2 donor  (donor has exactly 3 in-plane heavy/H neighbours that
  are themselves coplanar with the donor -> sp2 / aromatic ring atom):
      n_hat = unit ring normal (SVD of neighbour vectors, smallest singular
              direction).
      theta = angle( M->D vector , n_hat ), folded into [0, 90].
      CORRECT  : theta ~ 90 deg   (M in the donor plane = sigma / lone-pair
                                    coordination).
      WRONG    : theta small      (M over the pi-face).
      FLAG iff theta < FACE_TOL_DEG.

  sp3 donor (3 or 4 substituents, pyramidal/tetrahedral):
      c = centroid of the donor's NON-metal substituents.
      phi = angle( M->D vector , D->c vector ).
      The lone pair points anti to the substituent centroid, so the metal
      should sit opposite the substituents: phi ~ 180 deg.
      FLAG iff phi < SP3_ANTI_TOL_DEG  (metal on the wrong / substituent side).

  Two-substituent sp3 donor (e.g. ether O, thioether S, bridging) and any
  donor with <2 or >4 substituents are NOT flagged (the lone-pair axis is not
  well defined from substituents alone -> would be a false positive source).

Calibration (see iters/METRIC_MD_DIRECTION_CALIBRATION_2026_05_21.md)
  (a) FALSE-POSITIVE ~0 on the valid CCDC ground-truth set (real coordination
      is lone-pair-directed) — tolerances chosen from the measured angle
      distribution on those structures.
  (b) FALSE-NEGATIVE: deterministic mutation (rotate a metal onto an aromatic
      donor pi-face) is generated in CCDC_mutated_dir/ and MUST be caught.

Public API
----------
    md_direction_violations(syms, P) -> list[dict]
        syms : list[str]   element symbols
        P    : (N,3) array-like coordinates (Angstrom)
    returns one record per *flagged* M-D bond:
        {metal_idx, donor_idx, donor_sym, mode, angle, verdict}

Deterministic, graph-only (covalent-radius bond inference), no SMILES,
no refcode / element shortcuts beyond the universal metal set + donor set.
"""
from __future__ import annotations

import sys
from typing import List, Dict

import numpy as np

import delfin.manta._bond_decollapse as bd
from delfin.crystaltables import table  # _is_metal, _ideal_bond, _COV

# ---- Tolerances (calibrated on valid CCDC set; see report) ------------------
# Aromatic/sp2: theta = angle(M->D, ring-normal), folded to [0,90].
#   correct ~ 90 (in plane); flag when M is too close to the pi-face axis.
# COD-CORPUS RECALIBRATION 2026-05-21 (N=4000): aromatic_face ran at 2.38%
# file-FP; flagged-theta p50=33.5 deg (i.e. donors only ~56 deg off-plane —
# legitimately slipped/tilted sigma coordination, NOT true pi-face attack).
# True face-on attack is theta ~ 0 (M on the ring normal).  Tighten 50->35
# (flag only > 55 deg off plane) -> ~0.4% file-FP, keeps the gross blind-spot.
FACE_TOL_DEG = table("md_face_tol_deg", default=35.0, source="COD",
                     what="pi-face attack theta tolerance, COD-recalibration 2026-05-21 (metric_md_direction)")          # flag if theta < 35 deg  (i.e. > 55 deg off plane)
# sp3: phi = angle(M->D, D->substituent-centroid); correct ~ 180 (anti).
SP3_ANTI_TOL_DEG = table("md_sp3_anti_tol_deg", default=90.0, source="COD",
                         what="sp3 anti phi tolerance (metric_md_direction)")      # flag if phi < 90 deg (metal on substituent side)
# Donor-angle guard 2026-05-27: extend sp3-anti to 2-substituent bent sigma-donors
# (R-OH / ether R-O-R / R-SH / thioether — nbrs=2, non-planar) AND catch donor
# LINEARIZATION (M-D-substituent ~180 = sp instead of sp3 = "coordination angle
# wrong").  Real sp3 sigma-donors keep every M-D-X angle well below 180; >160 = a
# linearized donor.  FP-validated on clean COD (must stay ~0).
LINEAR_TOL_DEG = table("md_linear_tol_deg", default=168.0, source="COD",
                       what="donor linearization tolerance, COD-refit 2026-05-27 (metric_md_direction)")       # flag if max(M-D-substituent angle) > this (linearized).
#                              COD-refit: 160 gave 15/700 file-FP (terminal aryloxide
#                              M-O-C can reach ~160); 168 keeps the M-O-C~178 catch
#                              (one crystal with a linear M-O-C) while ~halving the FP.
# Geometry helpers
COPLANAR_TOL = table("md_coplanar_tol", default=0.25, source="COD",
                     what="sp2 coplanar SVD ratio tolerance (metric_md_direction)")          # sp2 if smallest/largest SVD ratio < this
from delfin.manta import _elements as _EL  # noqa: E402  EIN M-D-Kriterium (16.08.2026)
# 1.40 was a COMPENSATION for the missing metal radius in bd._COV.  Four modules
# answer the same question with 1.65 / 1.65 / 1.45 / 1.40 -- for Ir-N those are
# thresholds from 2.25 to 2.66 A.  With real radii this becomes ONE factor.  Default OFF.
MD_BOND_FACTOR = _EL.md_factor(1.40, "md_direction")  # M-D bond iff d < factor * (r_M + r_D)

_DONORS = {"N", "O", "P", "S"}


def _md_bonds(syms, P):
    """Return list of (metal_idx, donor_idx) M-D pairs (universal cov-radius)."""
    n = len(syms)
    out = []
    for mi in range(n):
        if not bd._is_metal(syms[mi]):
            continue
        for di in range(n):
            if di == mi or syms[di] not in _DONORS:
                continue
            d = float(np.linalg.norm(P[mi] - P[di]))
            if d < MD_BOND_FACTOR * bd._ideal_bond(syms[mi], syms[di]):
                out.append((mi, di))
    return out


def _heavy_h_neighbors(syms, P, di, exclude_metals=True):
    """Non-metal covalent neighbours of donor `di` (incl. H) via cov radius."""
    n = len(syms)
    rd = bd._COV.get(syms[di], 0.9)
    nbrs = []
    for j in range(n):
        if j == di:
            continue
        if exclude_metals and bd._is_metal(syms[j]):
            continue
        rj = bd._COV.get(syms[j], 0.9)
        d = float(np.linalg.norm(P[di] - P[j]))
        if d < 1.30 * (rd + rj):
            nbrs.append(j)
    return nbrs


def _ring_plane_pts(syms, P, di, nbrs):
    """Collect local-plane atoms for a planar/aromatic donor `di`.

    A 3-substituent sp2 atom (e.g. trigonal-planar N, amide N) supplies its
    plane directly from its own neighbours.  A 2-substituent aromatic ring
    donor (pyridine-type N, furan/phenoxide-type O) only has 2 in-plane
    neighbours, so we expand to the 2nd ring shell (heavy neighbours of the
    neighbours) to recover >= 3 coplanar points and a well-defined normal.
    Returns the list of atom indices used to fit the plane (excluding `di`)."""
    pts = set(j for j in nbrs if syms[j] != "H")
    if len(pts) < 3:                       # 2-neighbour aromatic ring donor
        for j in nbrs:
            for k in _heavy_h_neighbors(syms, P, j):
                if syms[k] != "H" and k != di:
                    pts.add(k)
    pts.discard(di)
    return sorted(pts)


def _is_planar(syms, P, di, nbrs):
    """sp2 / aromatic donor => coplanar local ring. Returns (bool, n_hat).

    Handles both the 3-substituent (trigonal-planar) and the 2-substituent
    aromatic-ring case (normal recovered from the local ring plane)."""
    if len(nbrs) not in (2, 3):
        return False, None
    pts = _ring_plane_pts(syms, P, di, nbrs)
    if len(pts) < 3:
        return False, None
    V = np.array([P[j] - P[di] for j in pts], dtype=float)
    # plane normal via SVD: smallest right-singular vector
    try:
        u, s, vt = np.linalg.svd(V)
    except np.linalg.LinAlgError:
        return False, None
    if len(s) < 3 or s[0] < 1e-9:
        return False, None
    planar = (s[2] / s[0]) < COPLANAR_TOL
    n_hat = vt[2]
    nn = np.linalg.norm(n_hat)
    if nn < 1e-9:
        return False, None
    return planar, n_hat / nn


def md_direction_violations(syms, P) -> List[Dict]:
    """Per-M-D-bond metal-donor directionality check. See module docstring.

    Returns one dict per FLAGGED bond:
        {metal_idx, donor_idx, donor_sym, mode, angle, verdict}
    mode in {"aromatic_face", "sp3_anti"}; verdict == "FLAG".
    Deterministic, graph-only.
    """
    P = np.asarray(P, dtype=float)
    recs: List[Dict] = []
    for mi, di in _md_bonds(syms, P):
        v_md = P[mi] - P[di]
        nv = np.linalg.norm(v_md)
        if nv < 1e-6:
            continue
        v_md = v_md / nv
        nbrs = _heavy_h_neighbors(syms, P, di)
        planar, n_hat = _is_planar(syms, P, di, nbrs)
        if planar:
            # angle between M->D and ring normal, folded into [0, 90]
            cosv = float(np.clip(abs(np.dot(v_md, n_hat)), 0.0, 1.0))
            theta = np.degrees(np.arccos(cosv))  # 0 = over face, 90 = in plane
            if theta < FACE_TOL_DEG:
                recs.append({
                    "metal_idx": mi, "donor_idx": di,
                    "donor_sym": syms[di], "mode": "aromatic_face",
                    "angle": round(float(theta), 2), "verdict": "FLAG",
                })
        elif 1 <= len(nbrs) <= 4:
            # bent/pyramidal sigma-donor: (a) for 2-4 substituents M must sit on the
            # lone-pair side = anti to the substituent centroid (phi > 90); (b) for
            # ANY 1-4 substituents the donor must not be LINEARIZED (M-D-substituent
            # angle near 180 = sp not sp3 — user-found crystal case: M-O-C linear; a terminal
            # R-O-/R-S- donor with 1 substituent must stay bent ~109-140).
            # max M-D-substituent angle over SINGLE-bonded substituents only
            # (linearization probe).  A multiply-bonded substituent (nitrile M-N#C-R,
            # imido M=N) is legitimately LINEAR (sp donor) -> must NOT be flagged, so
            # only single bonds (length > 0.90x ideal) contribute to the probe.
            max_mdx = 0.0
            for j in nbrs:
                u = P[j] - P[di]
                un = np.linalg.norm(u)
                if un < 1e-6:
                    continue
                if un < 0.90 * bd._ideal_bond(syms[di], syms[j]):
                    continue                 # multiple bond -> linear is correct
                a = np.degrees(np.arccos(float(np.clip(np.dot(v_md, u / un), -1.0, 1.0))))
                if a > max_mdx:
                    max_mdx = a
            phi = None
            if len(nbrs) >= 2:               # anti-to-centroid only defined for >=2
                c = np.mean([P[j] for j in nbrs], axis=0)
                v_sub = c - P[di]
                ns = np.linalg.norm(v_sub)
                if ns >= 1e-6:
                    phi = np.degrees(np.arccos(float(np.clip(
                        np.dot(v_md, v_sub / ns), -1.0, 1.0))))
            if phi is not None and phi < SP3_ANTI_TOL_DEG:
                recs.append({
                    "metal_idx": mi, "donor_idx": di,
                    "donor_sym": syms[di], "mode": "sp3_anti",
                    "angle": round(float(phi), 2), "verdict": "FLAG",
                })
            elif max_mdx > LINEAR_TOL_DEG:
                recs.append({
                    "metal_idx": mi, "donor_idx": di,
                    "donor_sym": syms[di], "mode": "donor_linearized",
                    "angle": round(float(max_mdx), 2), "verdict": "FLAG",
                })
    return recs


# --------------------------------------------------------------------------- #
# CLI: run on a directory of XYZ or on the smoke compare set.
# --------------------------------------------------------------------------- #
def _load_xyz(path):
    lines = open(path).read().splitlines()
    n = int(lines[0])
    syms, P = [], []
    for ln in lines[2:2 + n]:
        p = ln.split()
        if len(p) < 4:
            continue
        syms.append(p[0])
        P.append([float(p[1]), float(p[2]), float(p[3])])
    return syms, np.array(P, dtype=float)


if __name__ == "__main__":
    import glob
    import os
    args = sys.argv[1:]
    if not args:
        print("usage: metric_md_direction.py <file.xyz | folder of .xyz>")
        sys.exit(2)
    target = args[0]
    files = ([target] if target.endswith(".xyz")
             else sorted(glob.glob(os.path.join(target, "*.xyz"))))
    total = 0
    for f in files:
        try:
            syms, P = _load_xyz(f)
        except Exception as e:  # noqa
            print(f"{os.path.basename(f)}: PARSE-ERR {e}")
            continue
        recs = md_direction_violations(syms, P)
        total += len(recs)
        tag = f"{len(recs)} flags" if recs else "clean"
        print(f"{os.path.basename(f)}: {tag}")
        for r in recs:
            print(f"    M{r['metal_idx']}-{r['donor_sym']}{r['donor_idx']} "
                  f"{r['mode']} angle={r['angle']} {r['verdict']}")
    print(f"TOTAL flags over {len(files)} files: {total}")
