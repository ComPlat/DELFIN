#!/usr/bin/env python3
"""find_angle_realism.py -- REFERENCE-FREE, ATOM-SPECIFIC ANGLE REALISM (the angle blind spot).

Measured against 53.5 M crystal angles (307369 clean reference structures) vs 3.05 M build angles, the eye is
blind to THREE things.  This axis closes them, reference-free (no CCDC needed -> it also reaches the
27.6 % of systems that have no crystal reference at all) and universal over the periodic table.

  (A) THE SPREAD AT SUM 360 -- the single biggest finding, 53 % of the systems.
      A 3-coordinate centre can carry an angle SUM of exactly 360 deg and still be geometrically
      destroyed.  Population "planar by the sum" (|sum-360| <= 5), bin N|aaM|0|r6|1:
                       single-angle spread p50 | p90    metal elevation p50 | p90
        CRYSTAL          8.0 | 16.5                       3.5 | 10.0
        BUILD           20.5 | 37.5                       7.0 | 19.5
      The worst census build (frame 1) is the caricature: sum = 360.00 deg at single angles 57.96 / 179.77.  The eye's
      answer to those systems today is NOTHING: `sp2_donor_metal_oop > 0.40 A` fires on 7.57 % of them
      against a 7.73 % base rate, `pyramid_over` 13.5 % vs 14.1 % -- BOTH BELOW the base rate.  No
      column anywhere measures the single-angle spread at a centre whose SUM is right, because every
      planarity axis in the eye is a SUM / out-of-plane axis and a sum is invariant to the spread.

      THE IDEAL IS PURE GEOMETRY, NOT A FITTED CONSTANT.  At a planar 3-coordinate centre the three
      angles must add to 360 by construction; what fixes them INDIVIDUALLY is the ring the centre sits
      in: an angle that CLOSES a ring of size n is the regular-polygon interior angle 180 - 360/n, and
      the remaining angles share the rest EQUALLY.  6-ring pyridine N -> 120 / 120 / 120; 5-ring
      pyrazole N -> 108 / 126 / 126.  The crystal says 118.0 / 120.75 and 106.0 / 126.5 -- the regular
      polygon to ~2 deg, on 355 k measured crystal angles.  Acyclic planar centre -> 120 / 120 / 120.
      Nothing is fitted, nothing is per-element, nothing is per-pattern.

  (B) THE METAL ELEVATION over the donor's own pi-plane, as an ANGLE and with an SVD-fitted normal.
      `find_ligand_quality.sp2_donor_metal_oop` measures it in ANGSTROM (so it scales with the M-D bond
      length -- the same tilt reads 0.30 A on a 2.0 A Ni-N and 0.42 A on a 2.8 A Ba-O), takes the normal
      from EXACTLY TWO neighbours (so a 0.05 A ring pucker rotates it), and is locked to N/O.  Here the
      normal is an SVD fit over the WHOLE ring, the metric is the elevation ANGLE, and every element is
      allowed in -- with an ELEMENT-DEPENDENT band, because the crystal says the allowed elevation is
      elementary chemistry: N p90 11.4 deg but S p50 65.3 deg (a thioether MUST stand 65-70 deg off its
      C-S-C plane; a naive gate would report every thioether in the CSD as broken).

  (C) THE PYRAMIDAL DONOR has no reference-free axis at all.  `find_donor_angle` skips every donor with
      >= 3 substituents (i.e. ALL phosphines, amines, arsines) and its element set has no CARBON
      (~3000 systems whose M-C-X angles are completely unobserved); it is also crystal-anchored, so it
      is silent on 46.7 % of its own rows.  Here the ideal is the PERIOD RULE, independently replicated
      on the crystal set: theta(X-D-X) = 109.25 (N) / 103.75 (P) / 102.50 (As) / 99.75 (Sb), i.e. the
      s-p hybridisation defect down a group, and phi(M-D-X) = 109.5 - 0.87*(theta - 109.5).  Carbon and
      every other donor element are in.

THRESHOLDS ARE MEASURED, NOT ROUNDED.  70 % of our angle error sits between 8 and 28 deg -- BELOW every
threshold the eye owns today (`_ANG_CRYST` 28.0, `_ANG_TET` 30.0, `_TOL_ANGLE` 25.0).  The cuts here are
the p99 / p99.9 of the CRYSTAL band measured with THIS code (see `calibrate`), per element, not rounded
numbers inherited from another detector.

PERCEPTION is ported from the census script that produced the calibration (Cordero radii + 0.45 A
tolerance, H keeps only its nearest partner, metals = s/d/f-block + Al/Ga/In/Tl so the p-block heavies
Ge/Sn/Pb/As/Sb/Bi/Se/Te stay DONORS), so a band measured on the census transfers to this detector
atom for atom.

ADDITIVE / NEVER-WORSE BY CONSTRUCTION: this axis only ADDS columns, changes no existing one, and is
env-gated (DELFIN_EYE_ANGLE_REALISM, default OFF) -> byte-identical without the flag.
License-clean: the geometry is the input, the CCDC only calibrated the band.

TWO-SIDED EVIDENCE (2026-07-29, all measured with THIS file's CLI):
  PERCEPTION IDENTITY -- the awk census script that produced the calibration reports for the worst
  census build (frame 0)  sum 358.68 / spread 9.80 /
  elevation 17.71 / min 113.04 / max 122.84; this file reports angles [122.8, 113.04, 122.84] and
  elevation 17.67.  Same atoms, same numbers -- the inherited band is measuring the same thing.

  SILENT SIDE (clean reference crystals as the "build"; every reference id also has a SMILES):
    2000 crystals HELD OUT of the 20000-crystal calibration set (zero overlap):
        branch A 0.25 %   branch B 0.25 %   branch C 0.20 %   ANY 0.65 % hard false-fire
    500 further crystals: A 0.60 %, B 0.20 %, C 0.00 %, ANY 0.80 %.
  FIRE SIDE (20024 champion builds of one 20000-system census, whole manifold):
        branch A 21.9 % hard / 69.1 % soft-band, branch B 24.5 %, branch C 16.3 %, ANY 42.7 %.
  So the axis separates crystal from build by a factor of ~65 on the hard cut (0.65 % vs 42.7 %).

  The seven named census extremes all fire: 62.0 (hard), 78.8 (2 hard), 69.4 (hard),
  61.6 (2 hard), 44.1 (hard), 58.2 and 28.3 (soft band).
"""
from __future__ import annotations

import os
import sys
from collections import deque

import numpy as np

from delfin.crystaltables import table

# ---------------------------------------------------------------------------------------------------
# PERCEPTION (ported from the census script so the measured bands transfer atom for atom)
# ---------------------------------------------------------------------------------------------------
_COV_TXT = (
    "H .31 He .28 Li 1.28 Be .96 B .84 C .76 N .71 O .66 F .57 Ne .58 Na 1.66 Mg 1.41 Al 1.21 Si 1.11 "
    "P 1.07 S 1.05 Cl 1.02 Ar 1.06 K 2.03 Ca 1.76 Sc 1.70 Ti 1.60 V 1.53 Cr 1.39 Mn 1.55 Fe 1.52 "
    "Co 1.50 Ni 1.30 Cu 1.35 Zn 1.22 Ga 1.22 Ge 1.20 As 1.19 Se 1.20 Br 1.20 Kr 1.16 Rb 2.20 Sr 1.95 "
    "Y 1.90 Zr 1.75 Nb 1.64 Mo 1.54 Tc 1.47 Ru 1.46 Rh 1.42 Pd 1.39 Ag 1.45 Cd 1.44 In 1.42 Sn 1.39 "
    "Sb 1.39 Te 1.38 I 1.39 Xe 1.40 Cs 2.44 Ba 2.15 La 2.07 Ce 2.04 Pr 2.03 Nd 2.01 Pm 1.99 Sm 1.98 "
    "Eu 1.98 Gd 1.96 Tb 1.94 Dy 1.92 Ho 1.92 Er 1.89 Tm 1.90 Yb 1.87 Lu 1.87 Hf 1.75 Ta 1.70 W 1.62 "
    "Re 1.51 Os 1.44 Ir 1.41 Pt 1.36 Au 1.36 Hg 1.32 Tl 1.45 Pb 1.46 Bi 1.48 Po 1.40 At 1.50 Rn 1.50 "
    "Fr 2.60 Ra 2.21 Ac 2.15 Th 2.06 Pa 2.00 U 1.96 Np 1.90 Pu 1.87 Am 1.80 Cm 1.69 Bk 1.68 Cf 1.68 "
    "Es 1.65 Fm 1.67 Md 1.73 No 1.76 Lr 1.61").split()
_COV = {_COV_TXT[i]: float(_COV_TXT[i + 1]) for i in range(0, len(_COV_TXT) - 1, 2)}

# METALS: s-block, d-block, f-block + Al/Ga/In/Tl.  The p-block heavies (Ge/Sn/Pb/As/Sb/Bi/Se/Te) are
# DONORS here, not metals -- that is what the crystal census measured and what the chemistry says.
_MET = frozenset(
    "Li Be Na Mg Al K Ca Sc Ti V Cr Mn Fe Co Ni Cu Zn Ga Rb Sr Y Zr Nb Mo Tc Ru Rh Pd Ag Cd In Cs Ba "
    "La Ce Pr Nd Pm Sm Eu Gd Tb Dy Ho Er Tm Yb Lu Hf Ta W Re Os Ir Pt Au Hg Tl Fr Ra Ac Th Pa U Np Pu "
    "Am Cm Bk Cf Es Fm Md No Lr".split())

_PERIOD = {}
for _p, _els in ((1, "H He"), (2, "Li Be B C N O F Ne"), (3, "Na Mg Al Si P S Cl Ar"),
                 (4, "K Ca Sc Ti V Cr Mn Fe Co Ni Cu Zn Ga Ge As Se Br Kr"),
                 (5, "Rb Sr Y Zr Nb Mo Tc Ru Rh Pd Ag Cd In Sn Sb Te I Xe"),
                 (6, "Cs Ba La Ce Pr Nd Pm Sm Eu Gd Tb Dy Ho Er Tm Yb Lu Hf Ta W Re Os Ir Pt Au Hg Tl "
                     "Pb Bi Po At Rn"),
                 (7, "Fr Ra Ac Th Pa U Np Pu Am Cm Bk Cf Es Fm Md No Lr")):
    for _e in _els.split():
        _PERIOD[_e] = _p
del _p, _els, _e

_BOND_TOL = 0.45          # census bond tolerance: d < r_i + r_j + 0.45
_PI_FRAC = 0.955          # d < 0.955*(r_i+r_j) -> double / aromatic length class (census GDS cut).
                          # UNIVERSAL sp2 proxy: element-agnostic because it is relative to the two
                          # atoms' own covalent radii, unlike a fixed 1.24-1.44 A window (which is a
                          # C/N/O window and by construction excludes every S, P, Se or Te donor).
_RING_MAX = 8             # largest ring whose regular-polygon interior angle we trust as an ideal
_RING_FLAT_A = 0.15       # a ring is a PLANE only if no ring atom is further off the SVD fit than this


def _atoms_to_arrays(atoms):
    """(sym,x,y,z) tuples -> ([sym], Nx3).  Also accepts (sym, xyz-vector) pairs."""
    syms, pts = [], []
    for a in atoms:
        if len(a) == 4:
            syms.append(a[0]); pts.append((float(a[1]), float(a[2]), float(a[3])))
        else:
            syms.append(a[0]); pts.append(tuple(float(x) for x in a[1]))
    return syms, np.asarray(pts, float)


def adjacency(syms, P, tol=_BOND_TOL):
    """Covalent adjacency, census-identical: d < r_i+r_j+tol, no H-H, and every H keeps ONLY its nearest
    partner (an H bridging two heavy atoms by radius alone is a perception artefact, not a bond)."""
    n = len(syms)
    P = np.asarray(P, float)
    R = np.array([_COV.get(s, 1.5) for s in syms])
    D = np.linalg.norm(P[:, None, :] - P[None, :, :], axis=2)
    A = (D < (R[:, None] + R[None, :] + tol)) & (D > 0.5)
    isH = np.array([s == "H" for s in syms])
    A &= ~(isH[:, None] & isH[None, :])
    np.fill_diagonal(A, False)
    for i in np.flatnonzero(isH):
        nb = np.flatnonzero(A[i])
        if len(nb) > 1:
            keep = int(nb[int(np.argmin(D[i, nb]))])
            A[i, :] = False
            A[:, i] = False
            A[i, keep] = True
            A[keep, i] = True
    return [np.flatnonzero(A[i]).tolist() for i in range(n)], D


def _ring_through(adj, ismet, a, i, b, cap=_RING_MAX):
    """Smallest ring CLOSING the angle a-i-b: shortest metal-free path a->b that avoids i.
    Returns (ring_size, [ring atom indices]) or (None, None).  Metal-free by design, INCLUDING the two
    end points: a chelate metallacycle is not a pi ring, its interior angle is not a regular-polygon
    angle, and the CSD census that calibrated this axis measured the ring on the metal-free subgraph
    too.  Without the end-point guard the search starts ON the metal and walks out through its OTHER
    donors into the rest of the complex, fabricating a ring for an M-D-X angle (one census case: a pyridine
    N reported as a 5-ring, ideal 108 instead of 120 -- which HID a 39 deg spread defect)."""
    if ismet[a] or ismet[b]:
        return None, None
    if b in adj[a]:
        return 3, [a, i, b]
    par = {a: -1}
    q = deque([(a, 0)])
    while q:
        u, du = q.popleft()
        if du + 3 >= cap + 1:
            continue
        for v in adj[u]:
            if v == i or ismet[v] or v in par:
                continue
            if v == b:
                path = [b]
                w = u
                while w != -1:
                    path.append(w)
                    w = par[w]
                return du + 3, path + [i]
            par[v] = u
            q.append((v, du + 1))
    return None, None


def hapto_contacts(adj, syms, ismet, D=None):
    """The (metal, donor) contacts that are MULTI-HAPTO (eta>=2), AGOSTIC or HYDRIDE-BRIDGED, found
    universally and topologically: the metal is bonded to the donor AND to one of the donor's own
    neighbours (heavy OR hydrogen), so it caps a bond, a face or an M...H-D bridge instead of pointing
    along a lone pair.  Including hydrogen matters: a mu-borohydride M...H-B reads a 61 deg MEDIAN
    M-B-H "donor angle" in the crystal set, which would push boron's band to 91 deg and make the whole
    element useless -- while the contact belongs to the hydride axis, not here.

    Every lone-pair angle this file measures (the pi-plane elevation of (B), the period-rule M-D-X of
    (C)) is MEANINGLESS on such a contact -- an eta5-Cp carbon has its metal 50 deg out of the ring
    plane BY DESIGN, and without this guard the crystal band for carbon reads p50 = 48 deg and the
    element cut degenerates to "never fires".  Hapticity is the hapto axis's, not the angle axis's.
    No pattern, no ligand list: a purely topological eta>=2 criterion.

    `D` (the distance matrix) is needed for the hydrogen leg only: the H-cleanup in `adjacency` gives
    every H to its NEAREST partner, so a bridging M...H-B/C keeps the H on B/C and DROPS the M-H edge.
    The bridge is therefore tested on the raw covalent criterion, not on the cleaned adjacency."""
    out = set()
    for m in range(len(syms)):
        if not ismet[m]:
            continue
        nb = set(adj[m])
        rm = _COV.get(syms[m], 1.5)
        for d in adj[m]:
            if ismet[d] or syms[d] == "H":
                continue
            for x in adj[d]:
                if x == m:
                    continue
                if x in nb or (D is not None and syms[x] == "H"
                               and D[m, x] < rm + _COV["H"] + _BOND_TOL):
                    out.add((m, d))
                    break
    return out


def _angle(P, a, i, b):
    u = P[a] - P[i]
    v = P[b] - P[i]
    nu = float(np.linalg.norm(u)); nv = float(np.linalg.norm(v))
    if nu < 1e-9 or nv < 1e-9:
        return None
    return float(np.degrees(np.arccos(max(-1.0, min(1.0, float(u @ v) / (nu * nv))))))


def _svd_plane(pts):
    """SVD-fitted best plane through >=3 points -> (centroid, unit normal, max |deviation|)."""
    Q = np.asarray(pts, float)
    if len(Q) < 3:
        return None, None, None
    c = Q.mean(axis=0)
    try:
        nrm = np.linalg.svd(Q - c)[2][2]
    except Exception:
        return None, None, None
    dev = np.abs((Q - c) @ nrm)
    return c, nrm, float(dev.max())


# ---------------------------------------------------------------------------------------------------
# (A) PLANAR-BY-SUM 3-COORDINATE CENTRE: the single-angle spread the sum cannot see
# ---------------------------------------------------------------------------------------------------
_PLANAR_SUM_TOL = 5.0     # |sum - 360| <= this = "planar by the sum" (the calibrated population)


def planar3_angle_defects(atoms, sum_tol=_PLANAR_SUM_TOL):
    """Every 3-coordinate non-metal centre whose three angles SUM to 360 (within `sum_tol`), scored
    against the regular-polygon ideal.

    Returns a list of dicts:
      idx, elem, n_ring, has_metal, ang [3 observed], ideal [3 ideal], excess (max |obs-ideal|, deg),
      spread (max-min observed, deg), spread_ideal, sum.

    An angle that CLOSES a ring of size n (<= 8, metal-free) gets the regular-polygon interior angle
    180-360/n; the remaining angles share (360 - sum of the ring ideals) EQUALLY.  A centre whose ring
    ideals alone already miss 360 (a strained fused polycycle whose interior angles are not free) is
    SKIPPED rather than guessed -- silence over a fabricated ideal."""
    syms, P = _atoms_to_arrays(atoms)
    if len(syms) < 4:
        return []
    adj, D = adjacency(syms, P)
    ismet = [s in _MET for s in syms]
    hapto = hapto_contacts(adj, syms, ismet, D)
    out = []
    for i in range(len(syms)):
        if syms[i] == "H" or ismet[i] or len(adj[i]) != 3:
            continue
        # eta-flagged centres are FLAGGED, not dropped.  A metal that sits inside a neighbouring atom's
        # bonding radius is a different geometric class with its own (much wider) crystal band, and it
        # must not be pooled with an ordinary sigma donor -- but it must not be silenced either: the worst
        # census build (frame 1) collapses a pyridine N onto the metal (sum 360.00 at 57.96 / 179.77 deg, metal 0.46 deg
        # out of the ring plane -- a PLANAR collapse, not hapticity) and that drags the metal inside the
        # neighbouring carbon's radius, so a topological eta test would hide the single worst case in
        # the census.  Two populations, two measured bands, nothing thrown away.
        if sum(1 for j in adj[i] if ismet[j]) > 1:
            continue                                   # mu-bridging: 3-centre, the bridging axis owns it
        a, b, c = adj[i]
        pairs = ((a, b), (a, c), (b, c))
        ang = [_angle(P, x, i, y) for x, y in pairs]
        if any(v is None for v in ang):
            continue
        tot = sum(ang)
        if abs(tot - 360.0) > sum_tol:
            continue
        ideal = [None, None, None]
        ring_sz = [None, None, None]
        ring_n = None
        for k, (x, y) in enumerate(pairs):
            n_ring, _atoms_r = _ring_through(adj, ismet, x, i, y)
            if n_ring is not None and 3 <= n_ring <= _RING_MAX:
                ideal[k] = 180.0 - 360.0 / n_ring
                ring_sz[k] = n_ring
                if ring_n is None or n_ring < ring_n:
                    ring_n = n_ring
        fixed = sum(v for v in ideal if v is not None)
        n_open = sum(1 for v in ideal if v is None)
        if n_open:
            rest = (360.0 - fixed) / n_open
            if not (40.0 <= rest <= 180.0):
                continue
            ideal = [rest if v is None else v for v in ideal]
        elif abs(fixed - 360.0) > 2.0:
            continue                                   # strained polycycle: no free ideal -> stay silent
        excess = max(abs(ang[k] - ideal[k]) for k in range(3))
        out.append({
            "idx": i, "elem": syms[i], "n_ring": ring_n,
            "nb": [f"{syms[j]}{j}" for j in adj[i]], "pair_ring": ring_sz,
            "has_metal": bool(any(ismet[j] for j in adj[i])),
            "eta": bool(any((j, i) in hapto for j in adj[i] if ismet[j])),
            "ang": [round(v, 2) for v in ang], "ideal": [round(v, 2) for v in ideal],
            "excess": round(excess, 2), "spread": round(max(ang) - min(ang), 2),
            "spread_ideal": round(max(ideal) - min(ideal), 2), "sum": round(tot, 2),
        })
    return out


# ---------------------------------------------------------------------------------------------------
# (B) METAL ELEVATION over the donor's own pi-plane -- ANGLE, SVD normal, every element, element band
# ---------------------------------------------------------------------------------------------------
def pi_donor_metal_elevation(atoms):
    """For every donor D that is part of a FLAT ring (SVD fit, no atom more than 0.15 A off) and carries
    a metal M: the elevation ANGLE of the M-D bond above that ring plane (0 = the metal lies in the
    donor's pi-plane, which is where an in-plane lone pair points).

    ANGLE, not Angstrom: the same tilt is 0.30 A on a 2.0 A Ni-N and 0.42 A on a 2.8 A Ba-O, so the
    Angstrom metric silently gates on the metal's radius.  Normal from an SVD fit over the WHOLE ring,
    not two neighbours (two neighbours make the normal rotate with a 0.05 A pucker).  Every element is
    admitted -- the ELEMENT band (not an element lock) is what keeps a 65 deg thioether silent.

    Returns [{idx, elem, metal, elev_deg, n_ring, ml_A}]."""
    syms, P = _atoms_to_arrays(atoms)
    if len(syms) < 4:
        return []
    adj, D = adjacency(syms, P)
    ismet = [s in _MET for s in syms]
    hapto = hapto_contacts(adj, syms, ismet, D)
    out = []
    for i in range(len(syms)):
        if syms[i] == "H" or ismet[i]:
            continue
        mets = [j for j in adj[i] if ismet[j]]
        if len(mets) != 1 or (mets[0], i) in hapto:
            continue                                   # eta>=2 / agostic: not a lone-pair geometry
        heavies = [j for j in adj[i] if not ismet[j] and syms[j] != "H"]
        if len(heavies) < 2:
            continue
        best = None
        for x in range(len(heavies)):
            for y in range(x + 1, len(heavies)):
                n_ring, ratoms = _ring_through(adj, ismet, heavies[x], i, heavies[y])
                if n_ring is not None and (best is None or n_ring < best[0]):
                    best = (n_ring, ratoms)
        if best is not None and 4 <= best[0] <= _RING_MAX:
            plane_atoms, n_ring_out = best[1], best[0]
        else:
            # ACYCLIC sp2 donor (an imine, an amidinate, a phosphaalkene): no ring, but still a pi
            # plane.  Admitted when at least one neighbour sits in the double/aromatic LENGTH class
            # relative to the two atoms' OWN radii -- an element-agnostic sp2 proxy, where the legacy
            # 1.24-1.44 A window is a C/N/O window that structurally excludes S, P, Se and Te.  The
            # plane is then the donor plus its heavy neighbours.
            ri = _COV.get(syms[i], 1.5)
            if not any(D[i, j] < _PI_FRAC * (ri + _COV.get(syms[j], 1.5)) for j in heavies):
                continue
            plane_atoms, n_ring_out = [i] + heavies, None
        cen, nrm, dev = _svd_plane(P[plane_atoms])
        if nrm is None or dev is None or dev > _RING_FLAT_A:
            continue
        m = mets[0]
        v = P[m] - P[i]
        nv = float(np.linalg.norm(v))
        if nv < 1e-6:
            continue
        # SECOND, purely GEOMETRIC eta guard (the topological one above needs the neighbouring ring
        # atom to fall inside the covalent cutoff, which an eta5/eta6 ring at 2.2-2.5 A does not always
        # do): a metal that CAPS a ring is closer to the ring CENTROID than to the donor atom, a metal
        # bound through a lone pair is much further from the centroid than from the donor.  Exact for
        # any ring size and any metal radius -- no threshold, just the two distances.
        if float(np.linalg.norm(P[m] - cen)) < nv:
            continue
        elev = abs(90.0 - float(np.degrees(np.arccos(max(-1.0, min(1.0, abs(float(v @ nrm)) / nv))))))
        out.append({"idx": i, "elem": syms[i], "metal": syms[m], "elev_deg": round(elev, 2),
                    "n_ring": n_ring_out, "ml_A": round(nv, 3)})
    return out


# ---------------------------------------------------------------------------------------------------
# (C) PYRAMIDAL DONOR -- the reference-free branch find_donor_angle has never had
# ---------------------------------------------------------------------------------------------------
# PERIOD RULE (independently replicated on the crystal set): the X-D-X angle at a pyramidal donor
# collapses toward 90 deg down a group (the s-p hybridisation defect -- heavier donors bond with ever
# purer p), and the M-D-X angle opens by the SAME budget with slope -0.87.  Atom-specific by PERIOD,
# not by pattern; every element of a period inherits its period's value, so a Bi or a Po donor is
# scored the same way an N is.
_THETA_BY_PERIOD = table("find_angle_realism._THETA_BY_PERIOD",
                         default={2: 109.25, 3: 103.75, 4: 102.50, 5: 99.75, 6: 99.00, 7: 99.00},
                         generator={"cod": "delfin.weddell.detectors.find_angle_realism",
                                    "csd": None},
                         source="CSD-legacy",
                         what="pyramidal donor X-D-X ideal per period (find_angle_realism)")
_PHI_SLOPE = table("find_angle_realism._PHI_SLOPE", default=0.87,
                   generator={"cod": "delfin.weddell.detectors.find_angle_realism",
                              "csd": None},
                   source="CSD-legacy",
                   what="M-D-X opening budget per X-D-X drop (find_angle_realism)")


def _period_ideal(elem):
    """(theta_ideal X-D-X, phi_ideal M-D-X) for a pyramidal donor of this element."""
    th = _THETA_BY_PERIOD.get(_PERIOD.get(elem, 3), 103.75)
    return th, 109.5 - _PHI_SLOPE * (th - 109.5)


def pyramidal_donor_defects(atoms):
    """Every donor D with >= 2 substituents AND >= 1 metal whose centre is NOT planar-by-sum, scored
    against the period rule.  This is the population `find_donor_angle` structurally cannot see: it
    skips >= 3 substituents (all phosphines / amines / arsines) and has no carbon in its element set.

    Returns [{idx, elem, n_sub, n_met, theta_dev, phi_dev, dev, theta_ideal, phi_ideal}] where
    theta_dev / phi_dev are the worst signed deviations of the X-D-X / M-D-X angles from the period
    ideal and `dev` the worst absolute of the two."""
    syms, P = _atoms_to_arrays(atoms)
    if len(syms) < 4:
        return []
    adj, D = adjacency(syms, P)
    ismet = [s in _MET for s in syms]
    hapto = hapto_contacts(adj, syms, ismet, D)
    out = []
    for i in range(len(syms)):
        if syms[i] == "H" or ismet[i]:
            continue
        nbr = adj[i]
        mets = [j for j in nbr if ismet[j]]
        subs = [j for j in nbr if not ismet[j]]
        if not mets or len(subs) < 2:
            continue
        if any((m, i) in hapto for m in mets):
            continue                                   # eta>=2 / agostic -> no lone-pair direction
        # PLANAR-sp2 centre carrying an AXIAL metal (an sp2 N/C that a metal caps from above): its
        # X-D-X angles are trigonal (120), not tetrahedral, so the period rule does not apply and the
        # planar branch (A) does not own it either (it is 4-coordinate).  Stay silent rather than
        # score a pyramidal ideal against a planar centre.
        if len(subs) == 3:
            ssum = 0.0
            for x in range(3):
                for y in range(x + 1, 3):
                    v = _angle(P, subs[x], i, subs[y])
                    if v is not None:
                        ssum += v
            if abs(ssum - 360.0) <= _PLANAR_SUM_TOL:
                continue
        angs = []
        for x in range(len(nbr)):
            for y in range(x + 1, len(nbr)):
                if ismet[nbr[x]] and ismet[nbr[y]]:
                    continue          # M-D-M is a 3-centre bridge, not a lone-pair angle (bridging axis)
                v = _angle(P, nbr[x], i, nbr[y])
                if v is not None:
                    angs.append((v, ismet[nbr[x]] or ismet[nbr[y]]))
        if not angs:
            continue
        if len(nbr) == 3 and abs(sum(a for a, _ in angs) - 360.0) <= _PLANAR_SUM_TOL:
            continue                                   # planar by the sum -> branch (A) owns it
        th_id, ph_id = _period_ideal(syms[i])
        th_dev = max((a - th_id for a, ism in angs if not ism), key=abs, default=None)
        ph_dev = max((a - ph_id for a, ism in angs if ism), key=abs, default=None)
        dev = max(abs(v) for v in (th_dev, ph_dev) if v is not None)
        out.append({"idx": i, "elem": syms[i], "n_sub": len(subs), "n_met": len(mets),
                    "theta_dev": (round(th_dev, 2) if th_dev is not None else None),
                    "phi_dev": (round(ph_dev, 2) if ph_dev is not None else None),
                    "dev": round(dev, 2), "theta_ideal": th_id, "phi_ideal": round(ph_id, 2)})
    return out


# ---------------------------------------------------------------------------------------------------
# CUTS -- the p99.9 of the CRYSTAL band measured with THIS code (see `calibrate`), NOT rounded numbers
# ---------------------------------------------------------------------------------------------------
# EVERY number below is (crystal p90, crystal p99.9) of THIS code's own output on 20000 clean reference
# crystals drawn at random from the systems that also have a SMILES (`calibrate --cap 20000`).  TWO levels on
# purpose:
#   SOFT = the crystal p90.  70 % of our angle error sits between 8 and 28 deg, i.e. BELOW every
#          threshold the eye owns today -- a single hard cut would leave exactly that mass invisible
#          again.  The soft count is where the mass is; it is a COUNT, never a gate.
#   HARD = the crystal p99.9 (the project's normal-band doctrine: p99.9, never the max), so a crystal
#          angle practically never trips it (measured false-fire below).
# An element absent from a table falls back to "*" -- so a Bi, a Po or an At donor is scored, never
# skipped, which is what "universal over the periodic table" has to mean.
#
# (A) planar-3 single-angle excess vs the regular-polygon ideal (deg).
_P3_CUT = table("find_angle_realism._P3_CUT",
                default={"N": (11.6, 28.0), "C": (12.2, 25.0), "O": (14.2, 33.5), "P": (26.7, 35.6),
                "B": (7.4, 14.3), "*": (11.8, 28.5)},
                generator={"cod": "delfin.weddell.detectors.find_angle_realism",
                           "csd": None},
                source="CSD-legacy",
                what="planar-3 excess soft/hard cut per element (find_angle_realism)")
# (A') the SAME measurement on the eta-flagged population (the metal inside a neighbouring atom's
#      bonding radius).  A separate, much wider band because it is a separate geometric class:
#      crystal p50 24.7 deg here against 5.9 deg for a sigma donor, on 955 vs 35303 measured angles.
#      Pooling the two would blunt the sigma cut; dropping the eta ones would hide the census's single
#      worst build defect (62 deg on frame 1 of the worst census build).
_P3_ETA_CUT = table("find_angle_realism._P3_ETA_CUT",
                    default={"N": (30.8, 56.7), "C": (49.4, 76.4), "*": (34.3, 76.4)},
                    generator={"cod": "delfin.weddell.detectors.find_angle_realism",
                               "csd": None},
                    source="CSD-legacy",
                    what="planar-3 excess eta-population cut per element (find_angle_realism)")

# (B) metal elevation over the donor pi-plane (deg).  ELEMENT-DEPENDENT BY NECESSITY -- this is the
#     table that keeps real chemistry alive: the crystal lets a P-donor pi-ring stand 57 deg off its
#     own plane (p90) where an N may not pass 11 deg, and a thioether S is 65-70 deg off its C-S-C
#     plane by nature.  A single element-blind cut would report a large part of the CSD as broken.
_ELEV_CUT = table("find_angle_realism._ELEV_CUT",
                  default={"N": (11.2, 43.2), "C": (7.2, 82.5), "P": (56.7, 63.5), "O": (32.7, 47.5),
                  "B": (8.1, 10.3), "*": (10.7, 67.4)},
                  generator={"cod": "delfin.weddell.detectors.find_angle_realism",
                             "csd": None},
                  source="CSD-legacy",
                  what="metal elevation over donor pi-plane cut per element (find_angle_realism)")

# (C) pyramidal-donor deviation from the period ideal (deg).
_PYR_CUT = table("find_angle_realism._PYR_CUT",
                 default={"P": (14.7, 62.5), "N": (12.6, 49.2), "C": (13.6, 49.8), "S": (19.6, 55.9),
                 "O": (19.3, 42.9), "Si": (15.1, 63.5), "As": (13.7, 71.5), "Se": (24.1, 34.8),
                 "Sb": (20.6, 59.8), "Te": (30.4, 73.3), "*": (15.5, 60.3)},
                 generator={"cod": "delfin.weddell.detectors.find_angle_realism",
                            "csd": None},
                 source="CSD-legacy",
                 what="pyramidal-donor deviation cut per element (find_angle_realism)")


def _cut(table, elem, hard=True):
    return table.get(elem, table["*"])[1 if hard else 0]


# ---------------------------------------------------------------------------------------------------
# MANIFOLD AGGREGATION -- the eye row
# ---------------------------------------------------------------------------------------------------
def _worst_over(frame_vals):
    """(worst over frames, best over frames, frame-0 value) of a per-frame scalar."""
    if not frame_vals:
        return 0.0, 0.0, 0.0
    return max(frame_vals), min(frame_vals), frame_vals[0]


def manifold_angle_realism(build_frames, donors_only=True):
    """Reference-free angle realism over the whole manifold.

    build_frames: list of [(sym,x,y,z), ...] -- frame 0 FIRST (the delivered frame).

    Reported THREE ways on purpose, because the aggregation is where the eye lost the signal before:
      *_f0    the DELIVERED frame (what actually ships),
      *_worst the worst frame (what the loop must not make worse),
      *_best  best-of (diversity-safe: some frame got it right).

    `donors_only` scopes branch (A) to metal-bound centres (the coordination sphere); the organic
    planar centres are reported separately as p3_org_*."""
    empty = {
        "p3_excess_f0": None, "p3_excess_worst": None, "p3_excess_best": None,
        "p3_n_hard_f0": None, "p3_n_hard_worst": None, "p3_n_soft_f0": None, "p3_n_soft_worst": None,
        "p3_n_centres": 0, "p3_worst_where": None,
        "p3_org_excess_worst": None, "p3_org_n_hard_worst": None, "p3_org_n_soft_worst": None,
        "elev_f0": None, "elev_worst": None, "elev_best": None,
        "elev_n_hard_f0": None, "elev_n_hard_worst": None, "elev_n_soft_worst": None,
        "elev_n_donors": 0, "elev_worst_where": None,
        "pyr_dev_f0": None, "pyr_dev_worst": None, "pyr_dev_best": None,
        "pyr_n_hard_worst": None, "pyr_n_soft_worst": None, "pyr_n_donors": 0, "pyr_worst_where": None,
    }
    if not build_frames:
        return empty
    p3_f, p3h_f, p3s_f, p3w = [], [], [], []
    org_f, orgh_f, orgs_f = [], [], []
    el_f, elh_f, els_f, elw = [], [], [], []
    py_f, pyh_f, pys_f, pyw = [], [], [], []
    n_p3 = n_el = n_py = 0
    for fr in build_frames:
        try:
            rec = planar3_angle_defects(fr)
        except Exception:
            rec = []
        don = [r for r in rec if r["has_metal"]] if donors_only else rec
        org = [r for r in rec if not r["has_metal"]]
        n_p3 = max(n_p3, len(don))
        # each centre against the band of ITS OWN population (sigma donor vs eta-flagged), so the
        # per-frame maximum is a comparable "how far past the crystal" number in both classes
        def _tab(r):
            return _P3_ETA_CUT if r["eta"] else _P3_CUT
        p3_f.append(max((r["excess"] for r in don), default=0.0))
        p3h_f.append(sum(1 for r in don if r["excess"] > _cut(_tab(r), r["elem"])))
        p3s_f.append(sum(1 for r in don if r["excess"] > _cut(_tab(r), r["elem"], hard=False)))
        w = max(don, key=lambda r: r["excess"], default=None)
        p3w.append(None if w is None else
                   f"{w['elem']}{w['idx']}(r{w['n_ring']}{',eta' if w['eta'] else ''}) "
                   f"{w['ang']} vs {w['ideal']}")
        org_f.append(max((r["excess"] for r in org), default=0.0))
        orgh_f.append(sum(1 for r in org if r["excess"] > _cut(_P3_CUT, r["elem"])))
        orgs_f.append(sum(1 for r in org if r["excess"] > _cut(_P3_CUT, r["elem"], hard=False)))
        try:
            ev = pi_donor_metal_elevation(fr)
        except Exception:
            ev = []
        n_el = max(n_el, len(ev))
        # element-NORMALISED: how far PAST that element's own crystal band the elevation stands, so a
        # 65 deg thioether and a 12 deg pyridine are on ONE comparable scale (<=0 = inside the band).
        exc = [(e["elev_deg"] - _cut(_ELEV_CUT, e["elem"]), e) for e in ev]
        el_f.append(round(max((x for x, _ in exc), default=0.0), 2))
        elh_f.append(sum(1 for x, _ in exc if x > 0))
        els_f.append(sum(1 for e in ev if e["elev_deg"] > _cut(_ELEV_CUT, e["elem"], hard=False)))
        we = max(exc, key=lambda t: t[0], default=None)
        elw.append(None if we is None else
                   f"{we[1]['elem']}{we[1]['idx']}-{we[1]['metal']} {we[1]['elev_deg']}deg")
        try:
            py = pyramidal_donor_defects(fr)
        except Exception:
            py = []
        n_py = max(n_py, len(py))
        py_f.append(max((r["dev"] for r in py), default=0.0))
        pyh_f.append(sum(1 for r in py if r["dev"] > _cut(_PYR_CUT, r["elem"])))
        pys_f.append(sum(1 for r in py if r["dev"] > _cut(_PYR_CUT, r["elem"], hard=False)))
        wp = max(py, key=lambda r: r["dev"], default=None)
        pyw.append(None if wp is None else
                   f"{wp['elem']}{wp['idx']} th{wp['theta_dev']} ph{wp['phi_dev']}")
    p3_worst, p3_best, p3_f0 = _worst_over(p3_f)
    el_worst, el_best, el_f0 = _worst_over(el_f)
    py_worst, py_best, py_f0 = _worst_over(py_f)
    iw = int(np.argmax(p3_f)) if p3_f else 0
    ie = int(np.argmax(el_f)) if el_f else 0
    ip = int(np.argmax(py_f)) if py_f else 0
    return {
        "p3_excess_f0": round(p3_f0, 2), "p3_excess_worst": round(p3_worst, 2),
        "p3_excess_best": round(p3_best, 2),
        "p3_n_hard_f0": p3h_f[0], "p3_n_hard_worst": max(p3h_f),
        "p3_n_soft_f0": p3s_f[0], "p3_n_soft_worst": max(p3s_f),
        "p3_n_centres": n_p3, "p3_worst_where": p3w[iw],
        "p3_org_excess_worst": round(max(org_f), 2), "p3_org_n_hard_worst": max(orgh_f),
        "p3_org_n_soft_worst": max(orgs_f),
        "elev_f0": round(el_f0, 2), "elev_worst": round(el_worst, 2), "elev_best": round(el_best, 2),
        "elev_n_hard_f0": elh_f[0], "elev_n_hard_worst": max(elh_f), "elev_n_soft_worst": max(els_f),
        "elev_n_donors": n_el, "elev_worst_where": elw[ie],
        "pyr_dev_f0": round(py_f0, 2), "pyr_dev_worst": round(py_worst, 2),
        "pyr_dev_best": round(py_best, 2),
        "pyr_n_hard_worst": max(pyh_f), "pyr_n_soft_worst": max(pys_f),
        "pyr_n_donors": n_py, "pyr_worst_where": pyw[ip],
    }


# ---------------------------------------------------------------------------------------------------
# CLI -- calibration (crystal band) + two-sided verification
# ---------------------------------------------------------------------------------------------------
def _read_xyz_frames(path, drop_ccdc=True):
    """All frames of a (multi-frame) xyz as [(sym,x,y,z), ...] lists, frame 0 first."""
    out = []
    with open(path) as fh:
        lines = fh.read().splitlines()
    i = 0
    while i < len(lines):
        try:
            nat = int(lines[i].split()[0])
        except Exception:
            break
        lbl = lines[i + 1] if i + 1 < len(lines) else ""
        at = []
        for ln in lines[i + 2:i + 2 + nat]:
            p = ln.split()
            if len(p) >= 4:
                at.append((p[0], float(p[1]), float(p[2]), float(p[3])))
        if at and not (drop_ccdc and "CCDC" in lbl and out):
            out.append(at)
        i += 2 + nat
    return out


def _pct(v, q):
    if not v:
        return None
    s = sorted(v)
    return round(s[min(len(s) - 1, int(q * len(s)))], 2)


def _slot_files_from_calibration(tables, source, generator, min_n=30):
    """``{file name: text}`` of the override files a ``calibrate`` run measured.

    ``tables``: ``{"_P3_CUT": {elem: [values]}, ...}``; each element with at
    least ``min_n`` values gives its row ``elem<TAB>p90<TAB>p99.9`` (the
    (soft, hard) pair the cuts hold). Only measured rows are written, under
    ``# mode: extend``, so an element the corpus lacks keeps its default; a
    table with no measured row writes no file.
    """
    out = {}
    for slot, tab in tables.items():
        rows = [f"{el}\t{_pct(v, .90)}\t{_pct(v, .999)}\n"
                for el, v in sorted(tab.items()) if len(v) >= min_n]
        if not rows:
            continue
        out[f"find_angle_realism.{slot}.tsv"] = (
            f"# source: {source}\n# generator: {generator}\n# mode: extend\n" + "".join(rows))
    return out


if __name__ == "__main__":
    cmd = sys.argv[1] if len(sys.argv) > 1 else "help"

    if cmd == "show":
        # show <xyz> [frame]  -- every branch on one structure (diagnosis)
        frames = _read_xyz_frames(sys.argv[2])
        sel = [int(sys.argv[3])] if len(sys.argv) > 3 else range(len(frames))
        for fi in sel:
            fr = frames[fi]
            print(f"--- frame {fi} ({len(fr)} atoms) ---")
            for r in sorted(planar3_angle_defects(fr), key=lambda r: -r["excess"])[:8]:
                tag = "M" if r["has_metal"] else "-"
                print(f"  [A {tag}] {r['elem']}{r['idx']:<4} nb={r['nb']} pair_ring={r['pair_ring']} "
                      f"sum={r['sum']:7.2f} ang={r['ang']} ideal={r['ideal']} "
                      f"excess={r['excess']:6.2f} spread={r['spread']:6.2f}")
            for r in sorted(pi_donor_metal_elevation(fr), key=lambda r: -r["elev_deg"])[:5]:
                print(f"  [B  ] {r['elem']}{r['idx']:<4} -{r['metal']} elev={r['elev_deg']:6.2f} deg "
                      f"ring={r['n_ring']} M-D={r['ml_A']}")
            for r in sorted(pyramidal_donor_defects(fr), key=lambda r: -r["dev"])[:5]:
                print(f"  [C  ] {r['elem']}{r['idx']:<4} nsub={r['n_sub']} th_dev={r['theta_dev']} "
                      f"ph_dev={r['phi_dev']} dev={r['dev']:6.2f}")

    elif cmd == "manifold":
        # manifold <build_xyz>
        print(manifold_angle_realism(_read_xyz_frames(sys.argv[2])))

    elif cmd == "calibrate":
        # calibrate --ccdc DIR [--rids F] [--cap N] [--tsv-out DIR [--source-label L]]  -- the CRYSTAL band
        # of every branch, per element.
        # The cuts in this file are the p99 / p99.9 of THIS output, so a threshold is never inherited.
        ccdc = sys.argv[sys.argv.index("--ccdc") + 1]
        cap = int(sys.argv[sys.argv.index("--cap") + 1]) if "--cap" in sys.argv else 2000
        if "--rids" in sys.argv:
            rids = [l.strip() for l in open(sys.argv[sys.argv.index("--rids") + 1]) if l.strip()]
        else:
            rids = sorted(os.path.splitext(f)[0] for f in os.listdir(ccdc) if f.endswith(".xyz"))
        p3 = {}; eta = {}; ev = {}; py = {}
        n = 0
        for rid in rids[:cap]:
            path = os.path.join(ccdc, rid + ".xyz")
            if not os.path.exists(path):
                continue
            try:
                fr = _read_xyz_frames(path)[0]
            except Exception:
                continue
            n += 1
            for r in planar3_angle_defects(fr):
                if r["has_metal"]:
                    tab = eta if r["eta"] else p3
                    tab.setdefault(r["elem"], []).append(r["excess"])
                    tab.setdefault("*", []).append(r["excess"])
            for r in pi_donor_metal_elevation(fr):
                ev.setdefault(r["elem"], []).append(r["elev_deg"])
                ev.setdefault("*", []).append(r["elev_deg"])
            for r in pyramidal_donor_defects(fr):
                py.setdefault(r["elem"], []).append(r["dev"])
                py.setdefault("*", []).append(r["dev"])
        print(f"[calibrate] crystals={n}")
        for name, tab in (("A planar3_excess (sigma)", p3), ("A' planar3_excess (eta-flagged)", eta),
                          ("B pi_donor_elevation", ev), ("C pyramidal_dev", py)):
            print(f"== {name} ==")
            for el, v in sorted(tab.items(), key=lambda kv: -len(kv[1])):
                if len(v) < 30:
                    continue
                print(f"  {el:3} n={len(v):8} p50={_pct(v,.50):7} p90={_pct(v,.90):7} "
                      f"p99={_pct(v,.99):7} p99.9={_pct(v,.999):7} max={round(max(v),2)}")
        # --tsv-out DIR [--source-label L]: write the four routed cut tables
        # as override files, from THIS run's measurement only (crystal p90,
        # crystal p99.9 per element with n >= 30, the same rows printed above).
        # Mode extend: an element this corpus did not measure keeps its default.
        if "--tsv-out" in sys.argv:
            out_dir = sys.argv[sys.argv.index("--tsv-out") + 1]
            label = (sys.argv[sys.argv.index("--source-label") + 1]
                     if "--source-label" in sys.argv else f"measured on {n} crystals")
            os.makedirs(out_dir, exist_ok=True)
            for fname, text in _slot_files_from_calibration(
                    {"_P3_CUT": p3, "_P3_ETA_CUT": eta, "_ELEV_CUT": ev, "_PYR_CUT": py},
                    label, f"find_angle_realism calibrate --cap {cap} ({n} crystals)").items():
                p = os.path.join(out_dir, fname)
                with open(p, "w", encoding="utf-8") as fh:
                    fh.write(text)
                print(f"  slot TSV written: {p}")

    elif cmd == "weights":
        # weights --dir D --rids F [--cap N] [--suffix S]  -- WHERE THE SPACE HANGS, weighted by the
        # CCDC's own distribution: which donor ELEMENT, which METAL COORDINATION NUMBER and which RING
        # SIZE carry the most centres past their band.  Prints exposure (how many centres exist) next
        # to the hit rate, so a rare-but-bad class cannot masquerade as the main problem.
        d = sys.argv[sys.argv.index("--dir") + 1]
        suffix = sys.argv[sys.argv.index("--suffix") + 1] if "--suffix" in sys.argv else ""
        cap = int(sys.argv[sys.argv.index("--cap") + 1]) if "--cap" in sys.argv else 100000
        rids = [l.strip() for l in open(sys.argv[sys.argv.index("--rids") + 1]) if l.strip()]
        f0only = "--f0" in sys.argv
        tot = {}   # key -> [n_centres, n_soft, n_hard]
        nsys = 0
        for rid in rids[:cap]:
            path = os.path.join(d, rid + suffix + ".xyz")
            if not os.path.exists(path):
                continue
            try:
                frames = _read_xyz_frames(path)
            except Exception:
                continue
            if f0only:
                frames = frames[:1]
            nsys += 1
            for fr in frames:
                syms, P = _atoms_to_arrays(fr)
                adj, D = adjacency(syms, P)
                ismet = [s in _MET for s in syms]
                cn = {i: sum(1 for j in adj[i] if syms[j] != "H") for i in range(len(syms)) if ismet[i]}
                for r in planar3_angle_defects(fr):
                    if not r["has_metal"]:
                        continue
                    tab = _P3_ETA_CUT if r["eta"] else _P3_CUT
                    s = r["excess"] > _cut(tab, r["elem"], hard=False)
                    h = r["excess"] > _cut(tab, r["elem"])
                    mcn = max((cn[j] for j in adj[r["idx"]] if ismet[j]), default=0)
                    for key in (f"elem:{r['elem']}", f"CN:{mcn}",
                                f"ring:{r['n_ring'] if r['n_ring'] else 'acyclic'}"):
                        v = tot.setdefault(key, [0, 0, 0])
                        v[0] += 1; v[1] += s; v[2] += h
        print(f"[weights] systems={nsys}  (frame0 only={f0only})")
        for grp in ("elem:", "CN:", "ring:"):
            print(f"== {grp} ==")
            rows = [(v[1], k, v) for k, v in tot.items() if k.startswith(grp)]
            rows.sort(reverse=True)
            for _s, k, v in rows[:12]:
                print(f"  {k:14} centres={v[0]:8}  soft={v[1]:7} ({100.0*v[1]/max(v[0],1):5.1f} %)"
                      f"  hard={v[2]:6} ({100.0*v[2]/max(v[0],1):4.1f} %)")

    elif cmd == "verify":
        # verify --ccdc DIR --rids F [--cap N]              -> SILENT side: crystals must not fire
        #        --builds DIR --rids F [--cap N] [--fire]   -> FIRE side: builds that fire, biggest-first
        cap = int(sys.argv[sys.argv.index("--cap") + 1]) if "--cap" in sys.argv else 100000
        rids = [l.strip() for l in open(sys.argv[sys.argv.index("--rids") + 1]) if l.strip()]
        if "--ccdc" in sys.argv:
            ccdc = sys.argv[sys.argv.index("--ccdc") + 1]
            n = 0
            fires = {"A": 0, "B": 0, "C": 0, "any": 0}
            soft = {"A": 0, "B": 0, "C": 0}
            worst = {"A": [], "B": [], "C": []}
            offend = []
            for rid in rids[:cap]:
                path = os.path.join(ccdc, rid + ".xyz")
                if not os.path.exists(path):
                    continue
                try:
                    fr = _read_xyz_frames(path)[0]
                    res = manifold_angle_realism([fr])
                except Exception:
                    continue
                n += 1
                a = res["p3_n_hard_worst"] or 0
                b = res["elev_n_hard_worst"] or 0
                c = res["pyr_n_hard_worst"] or 0
                fires["A"] += (a > 0); fires["B"] += (b > 0); fires["C"] += (c > 0)
                fires["any"] += ((a + b + c) > 0)
                soft["A"] += ((res["p3_n_soft_worst"] or 0) > 0)
                soft["B"] += ((res["elev_n_soft_worst"] or 0) > 0)
                soft["C"] += ((res["pyr_n_soft_worst"] or 0) > 0)
                worst["A"].append(res["p3_excess_worst"] or 0.0)
                worst["B"].append(res["elev_worst"] or 0.0)
                worst["C"].append(res["pyr_dev_worst"] or 0.0)
                if (a + b + c) > 0:
                    offend.append((a + b + c, rid, res["p3_worst_where"], res["elev_worst_where"],
                                   res["pyr_worst_where"]))
            print(f"=== SILENT side (clean crystals as the 'build'): n={n} ===")
            for k in ("A", "B", "C", "any"):
                print(f"  branch {k}: HARD {fires[k]}/{n} = {100.0*fires[k]/max(n,1):.2f} % false-fire"
                      + (f"   (soft-band {soft[k]}/{n} = {100.0*soft[k]/max(n,1):.1f} %)"
                         if k != "any" else ""))
            for k in ("A", "B", "C"):
                v = worst[k]
                print(f"  branch {k} crystal band: p50={_pct(v,.5)} p90={_pct(v,.9)} "
                      f"p99={_pct(v,.99)} p99.9={_pct(v,.999)} max={round(max(v),2) if v else None}")
            offend.sort(reverse=True)
            for t in offend[:15]:
                print(f"  FALSE-FIRE {t[1]}: n={t[0]} A[{t[2]}] B[{t[3]}] C[{t[4]}]")
        else:
            builds = sys.argv[sys.argv.index("--builds") + 1]
            suffix = sys.argv[sys.argv.index("--suffix") + 1] if "--suffix" in sys.argv else "_ON"
            rows = []
            n = 0
            for rid in rids[:cap]:
                path = os.path.join(builds, rid + suffix + ".xyz")
                if not os.path.exists(path):
                    path = os.path.join(builds, rid + ".xyz")
                if not os.path.exists(path):
                    continue
                try:
                    res = manifold_angle_realism(_read_xyz_frames(path))
                except Exception:
                    continue
                n += 1
                rows.append((res["p3_excess_worst"] or 0.0, rid, res))
            rows.sort(reverse=True)
            nA = sum(1 for r in rows if (r[2]["p3_n_hard_worst"] or 0) > 0)
            nAs = sum(1 for r in rows if (r[2]["p3_n_soft_worst"] or 0) > 0)
            nB = sum(1 for r in rows if (r[2]["elev_n_hard_worst"] or 0) > 0)
            nC = sum(1 for r in rows if (r[2]["pyr_n_hard_worst"] or 0) > 0)
            nany = sum(1 for r in rows if ((r[2]["p3_n_hard_worst"] or 0)
                                           + (r[2]["elev_n_hard_worst"] or 0)
                                           + (r[2]["pyr_n_hard_worst"] or 0)) > 0)
            print(f"=== FIRE side: n={n} ===")
            print(f"  branch A HARD {nA} ({100.0*nA/max(n,1):.1f} %)   soft-band {nAs} "
                  f"({100.0*nAs/max(n,1):.1f} %)")
            print(f"  branch B HARD {nB} ({100.0*nB/max(n,1):.1f} %)")
            print(f"  branch C HARD {nC} ({100.0*nC/max(n,1):.1f} %)")
            print(f"  ANY      HARD {nany} ({100.0*nany/max(n,1):.1f} %)")
            for ad, rid, r in rows[:25]:
                print(f"  {rid:9} A f0={r['p3_excess_f0']:6.2f} worst={r['p3_excess_worst']:6.2f} "
                      f"best={r['p3_excess_best']:6.2f} nhard={r['p3_n_hard_worst']} "
                      f"| B {r['elev_worst']:6.2f} | C {r['pyr_dev_worst']:6.2f} "
                      f"| {r['p3_worst_where']}")

    else:
        print("usage: find_angle_realism.py {show <xyz> [frame] | manifold <xyz> | "
              "calibrate --ccdc DIR [--rids F] [--cap N] | "
              "verify --ccdc DIR --rids F [--cap N] | verify --builds DIR --rids F [--suffix S] | "
              "weights --dir D --rids F [--suffix S] [--cap N] [--f0]}")
