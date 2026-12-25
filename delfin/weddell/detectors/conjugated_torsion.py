#!/usr/bin/env python
"""CONJUGATED PROPER-TORSION detector — the eye's first torsion term.

Universal, geometry-only, reference-free, license-clean.  No SMILES / refcode / atom-index
hardcodes: the conjugation TYPE is read from the local graph (elements + bond-length pattern),
and the flag is a pure geometric dihedral vs a CCDC-calibrated per-type planar window.

WHY THIS EXISTS (the hole it closes)
------------------------------------
The Weddell battery has NO torsion / dihedral term anywhere -- it scores bond lengths, angles,
clashes, ring planarity, pyramidalization, coordination shape, but never the TWIST about a bond.
The deepest such gap: two sp2 units joined by a CONJUGATED single bond want to be COPLANAR
(the pi systems overlap).  A build that leaves an amide twisted 90 deg (omega broken), a nitro
group rotated out of its aryl plane, or an ester carbonyl perpendicular to its -O- is a real
defect that every existing term is blind to (bond lengths + angles can all be perfect while the
dihedral is wrong).

WHAT IT DOES
------------
1. Find every bond A-B between two sp2 centres (3- or 2-coordinate, planar geometry OR
   bond-order pi evidence -- robust to a centre BUILT pyramidal, like find_pyramidalization).
2. Classify the CONJUGATION TYPE from the local graph (universal element+bond patterns):
     amide      O=C-N  (also thioamide S=C-N)      -- stiff, ~0 +- small
     ester      O=C-O  (ester / carbamate / acid)  -- stiff
     aryl_nitro O2N-Ar                              -- moderate
     aryl_carboxyl (O)(O)C-Ar/vinyl                 -- moderate
     amidinate  N-C(=N)  / guanidinate N-C(N)N      -- stiff
     enone      O=C-C=C  (conjugated ketone/diene)  -- moderate
     biaryl     aromatic-ring - aromatic-ring       -- legitimately twists 20-45 (up to ~90 hindered)
   (a GENERIC sp2-sp2 single bond is deliberately NOT a type: many conjugated single bonds --
    styrene, vinyl-arene, aryl-C=X -- rotate freely, so claiming they "must be coplanar" would be
    chemically wrong.  Only the named patterns above, which have a real rotation barrier or are
    named in the literature as planarity-preferring, are classified.)
3. Compute the twist = angle between the two sp2 PLANES about the A-B bond, folded to [0, 90]
   (0 = coplanar s-cis OR s-trans; 90 = perpendicular / broken conjugation).  Bidirectional is
   inherent -- the measure IS |deviation from planar|.
4. Flag when the twist exceeds that TYPE's CCDC-calibrated planar window (p99.9 of the clean
   distribution).  Per-type is essential: an amide window ~20 deg would wrongly flag every real
   biaryl (which legitimately twists to 45+), so each conjugation type is calibrated separately
   -- a 90 deg amide fires while a 40 deg biaryl stays silent.

CALIBRATION
-----------
_TYPE_THR maps conjugation type -> the p99.9 twist (deg) of the clean-CCDC distribution
(the private clean reference corpus).  p99.9 (NOT the max): the max includes defective XRD, so
a p99.9 flag catches the defective ~0.1% tail -- the eye must see a defective crystal too.
Re-derivable with the __main__ '--calibrate <dir>' mode.
"""
from __future__ import annotations

import argparse
import json
import math
import os
import random
import sys
from pathlib import Path
from typing import Dict, List, Optional, Tuple

import numpy as np

from delfin.weddell.detectors.find_triangle_h import parse_multiframe_xyz  # noqa: E402  (shared universal XYZ parser)
from delfin.crystaltables import table  # noqa: E402  (the register: crystal-derived constants, swappable)


# --- covalent radii (whole periodic table) ------------------------------------------------------
_COV_R = {
    "H": 0.31, "Li": 1.28, "Be": 0.96, "B": 0.84, "C": 0.76, "N": 0.71,
    "O": 0.66, "F": 0.57, "Na": 1.66, "Mg": 1.41, "Al": 1.21, "Si": 1.11,
    "P": 1.07, "S": 1.05, "Cl": 1.02, "K": 2.03, "Ca": 1.76, "Sc": 1.70,
    "Ti": 1.60, "V": 1.53, "Cr": 1.39, "Mn": 1.39, "Fe": 1.32, "Co": 1.26,
    "Ni": 1.24, "Cu": 1.32, "Zn": 1.22, "Ga": 1.22, "Ge": 1.20, "As": 1.19,
    "Se": 1.20, "Br": 1.20, "Y": 1.90, "Zr": 1.75, "Nb": 1.64, "Mo": 1.54,
    "Ru": 1.46, "Rh": 1.42, "Pd": 1.39, "Ag": 1.45, "Cd": 1.44, "In": 1.42,
    "Sn": 1.39, "Sb": 1.39, "Te": 1.38, "I": 1.39, "La": 2.07, "Hf": 1.75,
    "Ta": 1.70, "W": 1.62, "Re": 1.51, "Os": 1.44, "Ir": 1.41, "Pt": 1.36,
    "Au": 1.36, "Hg": 1.32, "Tl": 1.45, "Pb": 1.46, "Bi": 1.48,
}
_METALS = frozenset((
    "Li Na K Rb Cs Fr Be Mg Ca Sr Ba Ra Al "
    "Sc Ti V Cr Mn Fe Co Ni Cu Zn Y Zr Nb Mo Tc Ru Rh Pd Ag Cd "
    "Hf Ta W Re Os Ir Pt Au Hg "
    "La Ce Pr Nd Pm Sm Eu Gd Tb Dy Ho Er Tm Yb Lu "
    "Ac Th Pa U Np Pu Am Cm Bk Cf"
).split())

# DOUBLE-bond upper cutoffs (A): a centre-neighbour bond <= this is a clear DOUBLE (used to read
# C=O / C=N / C=C / N=O off the geometry; length is invariant under twisting, angles are not).
_DOUBLE_CUT = table("conjugated_torsion._DOUBLE_CUT", pair_keys="sorted", default={
    ("C", "O"): 1.29, ("C", "N"): 1.35, ("C", "C"): 1.40, ("C", "S"): 1.68,
    ("N", "O"): 1.32, ("N", "N"): 1.32, ("C", "Se"): 1.80,
}, source="CSD-legacy", what="double-bond upper cutoffs reading the geometry (conjugated_torsion)")
# CONJUGATED/aromatic upper cutoffs (A): <= this = pi character (aromatic OR conjugated single).
_CONJ_CUT = table("conjugated_torsion._CONJ_CUT", pair_keys="sorted", default={
    ("C", "C"): 1.49, ("C", "N"): 1.45, ("C", "O"): 1.40, ("C", "S"): 1.78,
    ("N", "N"): 1.42, ("N", "O"): 1.42, ("B", "N"): 1.50,
}, source="CSD-legacy", what="conjugated/aromatic upper cutoffs: pi character (conjugated_torsion)")

# ---- CALIBRATED per-type planar windows (deg, p99.9 of the clean reference corpus) ---------------
# p99.9 of the twist distribution measured over 40,000 random clean CCDC structures.  p99.9 (NOT
# max): 99.9% of clean instances are below it, so it fires on the anomalous ~0.1% tail (the eye must
# also see a defective crystal).  The SPLIT is chemically honest and is the whole point of per-type
# calibration: amide/ester have a HIGH rotation barrier -> a TIGHT window (~48 deg) that a 90-deg
# built omega blows past; biaryl/aryl-nitro/aryl-carboxyl/enone/amidinate legitimately twist (low
# barrier / metal coordination) -> a WIDE window (~86-90 deg) so real twists stay silent and only a
# near-perpendicular build fires (build-vs-crystal for those is the CCDC-ANCHORED axis's job, not
# this universal VSEPR-style instrument).  Re-derive: `python conjugated_torsion.py <dir> --calibrate`.
_TYPE_THR: Dict[str, float] = table("conjugated_torsion._TYPE_THR", default={
    "amide": 48.4,          # n=2844   (p50 3.4, p99 29.0, max 63.7)   STIFF -> tight, valuable
    "ester": 48.7,          # n=2052   (p50 3.0, p99 18.5, max 88.6)   STIFF -> tight, valuable
    "amidinate": 86.1,      # n=9056   (p50 2.5, p99 55.5, max 89.3)   metal-coordinated -> wide
    "enone": 88.8,          # n=8987   (p50 4.1, p99 78.5, max 90.0)   s-cis/s-trans flexible -> wide
    "aryl_nitro": 87.2,     # n=1159   (p50 8.2, p99 80.3, max 88.3)   ortho strain twists -> wide
    "aryl_carboxyl": 89.8,  # n=12371  (p50 9.7, p99 86.8, max 90.0)   benzoate COO rotates -> wide
    "biaryl": 90.0,         # n=17937  (p50 20.9, p99 89.0, max 90.0)  freely twists -> silent (defers)
}, source="CSD-legacy", what="per-type planar windows, p99.9 of the clean reference corpus (conjugated_torsion --calibrate)")
_DEFAULT_THR = table("conjugated_torsion._DEFAULT_THR", default=89.0, source="CSD-legacy",
                     what="planar window for a type the table lacks (conjugated_torsion)")
from delfin.weddell.detectors import _cod_recal as _CR  # noqa: E402  (WEDDELL_COD_RECAL, register slots cod_recal.*)
# WEDDELL_COD_RECAL (family "torsion"): the per-type crystal-quota window on the COD (90 near the bound;
# slot cod_recal.conj_type_thr), merged into the windows above: a type the table lacks keeps its window,
# amide/ester always do (PINNED), and none becomes tighter (a new type: than _DEFAULT_THR).
_TYPE_THR = _CR.recal_dict("conj_type_thr", "torsion", _TYPE_THR, default=_DEFAULT_THR) or _TYPE_THR

# ---- GROUP-FREE REPLACEMENT for _TYPE_THR (env DELFIN_EYE_TORSION_LAW, default OFF) --------------
# _TYPE_THR above is a table of CHEMICAL GROUP NAMES.  Measured against 9,854,931 crystal torsions in
# 307,370 clean reference structures, at each type's OWN modal bond shortening s*:
#     signature      (was named)   s*    n@s*   p99.9   _TYPE_THR   too wide by
#     C3(O~)-O2       ester         6    4645    23.2       48.7        2.10x
#     C3(O~)-N3       amide         8    6799    32.5       48.4        1.49x
#     C3(N~)-N3       amidinate     8   54305    54.8       86.1        1.57x
#     C3r-C3r|a       biaryl        2   19248    89.0       90.0        1.01x  (on the curve)
# The group NAME is not the governing variable: amide and amidinate sit at the SAME s ~ 8%, so no
# function of s alone can produce 48.4 and 86.1 at once -- but their SIGNATURES differ (the carbon
# carries a pi-order O vs a pi-order N) and that split reproduces both bands, 32.5 and 54.8.  Pooled
# over all s the same signatures give 57.2 / 71.5 / 76.2 / 89.2, i.e. the committed numbers are a
# fair pooled summary and a poor conditional one: the information sits in s, not in the name.
# With the flag ON the threshold comes from the continuous, pair-parameterised law in torsion_band
# (fit to the p99 of the pi-capable acyclic band): thr(s) = 90/(1+exp((s-s50)/w)).  That law is a
# conservative ENVELOPE -- it removes the over-width at high s (C-N: 60/50/38/28 at s=8/9/10/11 vs a
# flat 86.1) and reproduces biaryl (85.9 at s=2 vs 90.0) without any name, but it does not reach the
# sharpness of the measured signature band, which is what torsion_band's own layer-1 table carries.
# OFF -> the committed table, byte-identical.
def _twist_threshold(mol: "_Mol", i: int, j: int, ctype: str) -> float:
    if os.environ.get("DELFIN_EYE_TORSION_LAW", "0") == "1":
        try:
            from delfin.weddell.detectors import torsion_band as _TB
            si, sj = mol.syms[i], mol.syms[j]
            l1 = _TB._l1(si, sj)
            s = (l1 - float(mol.D[i, j])) / l1 * 100.0
            return _TB.pi_thr(_TB._pair_key(si, sj), s)
        except Exception:
            pass
    return _TYPE_THR.get(ctype, _DEFAULT_THR)


_SP2_SUM_MIN = 348.0   # sum of the 3 neighbour angles >= this => planar-enough to be sp2 by geometry

# =================================================================================================
# CONJUGATION-PLANARITY axis constants (2026-07-17) — the inter-fragment / donor-into-pi coplanarity
# that the reference-free windows above DEFER (biaryl/enone/aryl_* get wide 86-90 deg windows, silent
# by design) and that the TERMINAL-DONOR case is wholly blind to (an aniline C-N is not amide/biaryl,
# and _twist returns None for a -NH2 with <2 heavy neighbours).  These are the twisted-amine (amine twisted
# out of its aromatic ring) and acyl-hydrazone (hydrazone/aryl inter-fragment twist) holes the human calibration found.
# Values are p99.9 of the clean CCDC distribution — re-derive with `--calibrate-planar <dir>`.
# =================================================================================================
# aryl-amine / aryl-ether conjugation-length upper bounds (A): a donor single bond AT this length or
# shorter carries partial double-bond (conjugation) character; a LONGER bond is a saturated sp3 donor
# (an aliphatic amine C-N ~1.47, an ether C-O ~1.43 in a saturated chain) and is NOT planar-preferring
# -> the saturated-part guard ("not fully conjugated, has saturated parts") is enforced by LENGTH.
_DONOR_CONJ_MAX = table("conjugated_torsion._DONOR_CONJ_MAX", pair_keys="sorted", default={("C", "N"): 1.45, ("C", "O"): 1.44, ("C", "S"): 1.82, ("C", "Se"): 1.95}, source="CSD-legacy",
                        what="donor conjugation length upper bounds: partial double character (conjugated_torsion)")
_FOLD_MIN = table("conjugated_torsion._FOLD_MIN", default=12.0, source="CSD-legacy",
                  what="folds below this are thermal/packing noise -> never flagged (conjugated_torsion)")        # folds below this are thermal/packing noise -> never flagged (both sides)

# CRYSTAL-ANCHORED |build_fold - crystal_fold| tolerance per type (deg, p99.9 clean-crystal crystal-vs-self
# spread + build thermal spread).  A build fold that differs from the crystal's OWN fold for the SAME
# conjugated bond by more than this is over-twisted (or over-planarised) vs the ground truth.
_PLANAR_DELTA_TOL = table("conjugated_torsion._PLANAR_DELTA_TOL", default={
    "arylamine": 33.0, "aryl_ether": 33.0, "aryl_thioether": 38.0,
    "biaryl": 28.0, "enone": 30.0, "amide": 28.0, "ester": 28.0,
    "aryl_carboxyl": 32.0, "amidinate": 32.0, "aryl_nitro": 32.0, "conj": 30.0,
}, source="CSD-legacy", what="crystal-anchored |build_fold - crystal_fold| tolerance per type (conjugated_torsion --calibrate-planar)")
_PLANAR_DELTA_DEFAULT = table("conjugated_torsion._PLANAR_DELTA_DEFAULT", default=32.0, source="CSD-legacy",
                              what="delta tolerance for a type the table lacks (conjugated_torsion)")

# SMOOTHNESS-LAW (no-crystal fallback): a conjugated pi system may BOW/BEND smoothly (real crystals do
# — bowed aromatics, butterfly ligands) but a genuine build defect is a SHARP LOCAL KINK: one bond
# folds hard while its conjugated NEIGHBOURS stay flat.  jag(b) = fold(b) - (median fold of the
# conjugated bonds ADJACENT to b) = the discrete 2nd-difference / local excess fold.  A smooth global
# bow spreads the fold evenly -> jag ~ 0 everywhere -> SILENT; a jagged corner spikes -> FIRE.  Per-type
# p99.9 of jag over clean crystals (biaryl/enone legitimately hinge -> wide; a fused-sheet ring bond -> tight).
# p99.9 of jag over 3000 clean crystals (--calibrate-planar).  The FLEXIBLE conjugated types
# (conj/biaryl/aryl_*/arylamine/enone/amidinate) genuinely rotate freely in real crystals (and a
# terminal-donor fold carries XRD-H orientation noise) -> a WIDE ~85-89 window: the smoothness law only
# fires a NEAR-PERPENDICULAR reference-free kink; the build-vs-crystal DEFECT for these is the crystal-
# anchored delta's job (the amine and hydrazone cases fire there).  The STIFF types (amide 48, ester 23, aryl_nitro 48)
# keep a tight window -> a reference-free omega/nitro kink fires even with no crystal.
_JAG_TOL = table("conjugated_torsion._JAG_TOL", default={
    "arylamine": 87.9, "aryl_ether": 86.2, "aryl_thioether": 88.5,
    "biaryl": 88.5, "enone": 84.7, "amide": 47.6, "ester": 22.9,
    "aryl_carboxyl": 87.4, "amidinate": 86.1, "aryl_nitro": 47.8, "conj": 88.3,
}, source="CSD-legacy", what="per-type smoothness-jag p99.9 windows (conjugated_torsion --calibrate-planar)")
_JAG_DEFAULT = table("conjugated_torsion._JAG_DEFAULT", default=88.0, source="CSD-legacy",
                     what="jag window for a type the table lacks (conjugated_torsion)")
# WEDDELL_COD_RECAL (family "torsion"): jag p99.9 per type measured on the COD (slot cod_recal.conj_jag_tol),
# merged like _TYPE_THR: amide/ester/aryl_nitro keep their tight window, a missing type keeps its window,
# none becomes tighter (a new type: than _JAG_DEFAULT).
_JAG_TOL = _CR.recal_dict("conj_jag_tol", "torsion", _JAG_TOL, default=_JAG_DEFAULT) or _JAG_TOL


def _key(a: str, b: str) -> Tuple[str, str]:
    return (a, b) if a <= b else (b, a)


def _double_cut(a: str, b: str) -> Optional[float]:
    k = _key(a, b)
    if k in _DOUBLE_CUT:
        return _DOUBLE_CUT[k]
    ra, rb = _COV_R.get(a), _COV_R.get(b)
    return 0.90 * (ra + rb) if (ra and rb) else None


def _conj_cut(a: str, b: str) -> Optional[float]:
    k = _key(a, b)
    if k in _CONJ_CUT:
        return _CONJ_CUT[k]
    ra, rb = _COV_R.get(a), _COV_R.get(b)
    return 0.965 * (ra + rb) if (ra and rb) else None


def _adjacency(syms: List[str], P: np.ndarray, cut_frac: float = 1.30):
    """Full covalent adjacency (heavy + H).  Returns nbr[i] = list of bonded atom indices."""
    n = len(syms)
    r = np.array([_COV_R.get(s, 1.5) for s in syms])
    d = np.sqrt(((P[:, None, :] - P[None, :, :]) ** 2).sum(-1))
    cut = cut_frac * (r[:, None] + r[None, :])
    np.fill_diagonal(d, 1e9)
    nbr: List[List[int]] = [[] for _ in range(n)]
    ii, jj = np.where(d <= cut)
    for i, j in zip(ii.tolist(), jj.tolist()):
        if i < j:
            nbr[i].append(j)
            nbr[j].append(i)
    return nbr, d


def _plane_normal(P: np.ndarray, center: int, neighbors: List[int]) -> Optional[np.ndarray]:
    """pi-lobe direction at an sp2/2-coord centre = smallest-variance axis of its bond vectors.
    Handles 3-coordinate (the sp2 plane) and 2-coordinate (perpendicular to the bent plane).
    `neighbors` MUST be the NON-METAL neighbours -- a coordinating metal is NOT part of the
    organic pi framework and would pull the plane normal off the true conjugation plane (clean-CCDC
    metal-bridged carboxylates were the entire ester near-90 tail before this exclusion)."""
    if len(neighbors) < 2:
        return None
    V = P[neighbors] - P[center]
    norms = np.linalg.norm(V, axis=1)
    if np.any(norms < 1e-6):
        return None
    V = V / norms[:, None]
    # SVD of the (k x 3) bond-vector matrix: the right-singular vector of the SMALLEST singular
    # value is perpendicular to the best-fit plane of the vectors = the pi lobe.
    try:
        _u, _s, vt = np.linalg.svd(V)
    except np.linalg.LinAlgError:
        return None
    return vt[-1]


def _sum_neighbor_angles(P: np.ndarray, center: int, neighbors: List[int]) -> float:
    if len(neighbors) < 3:
        return 0.0
    s = 0.0
    for a in range(len(neighbors)):
        for b in range(a + 1, len(neighbors)):
            v1 = P[neighbors[a]] - P[center]
            v2 = P[neighbors[b]] - P[center]
            nn = np.linalg.norm(v1) * np.linalg.norm(v2)
            if nn < 1e-9:
                continue
            s += math.degrees(math.acos(max(-1.0, min(1.0, float(np.dot(v1, v2) / nn)))))
    return s


def _rings(nbr: List[List[int]], syms: List[str], P: np.ndarray) -> List[frozenset]:
    """Aromatic-like rings (size 5-6, sp2-capable elements, aromatic-range bonds, planar)."""
    arom_el = {"C", "N", "O", "S", "Se"}
    adjA = {i: [k for k in nbr[i] if syms[k] in arom_el]
            for i in range(len(syms)) if syms[i] in arom_el}
    found = set()
    for start in adjA:
        stack = [(start, (start,))]
        while stack:
            node, path = stack.pop()
            for nb in adjA.get(node, ()):
                if nb == start and 5 <= len(path) <= 6:
                    found.add(frozenset(path))
                elif nb not in path and len(path) < 6:
                    stack.append((nb, path + (nb,)))
    rings = []
    for r in found:
        idx = list(r)
        # mean ring bond length < 1.46 (aromatic/conjugated) + roughly planar
        bl = [float(np.linalg.norm(P[a] - P[b])) for ai, a in enumerate(idx)
              for b in idx[ai + 1:] if b in nbr[a]]
        if not bl or (sum(bl) / len(bl)) > 1.46:
            continue
        Q = P[idx]
        c = Q.mean(0)
        _u, _s, vt = np.linalg.svd(Q - c)
        oop = float(np.sqrt(np.mean(np.dot(Q - c, vt[2]) ** 2)))
        if oop > 0.30:
            continue
        rings.append(r)
    return rings


class _Mol:
    """Cheap per-frame graph+geometry helper shared by classification + twist."""

    def __init__(self, syms: List[str], P: np.ndarray):
        self.syms = syms
        self.P = P
        self.nbr, self.D = _adjacency(syms, P)
        self.heavy = [[k for k in self.nbr[i] if syms[k] != "H"] for i in range(len(syms))]
        # heavy NON-METAL neighbours — define each centre's pi plane (H excluded: unreliable in XRD;
        # metals excluded: a coordinating metal is not part of the organic pi framework) and gate a
        # genuine -O- ester linkage (>=2 heavy non-metal neighbours).
        self.hnm = [[k for k in self.heavy[i] if syms[k] not in _METALS] for i in range(len(syms))]
        self.rings = _rings(self.nbr, syms, P)
        self.ring_of: List[List[frozenset]] = [[] for _ in range(len(syms))]
        for r in self.rings:
            for a in r:
                self.ring_of[a].append(r)

    def sigma(self, i: int) -> List[int]:
        return self.nbr[i]

    def is_sp2(self, i: int) -> bool:
        """sp2 by geometry (planar 3-coordinate) OR by bond-order pi evidence (robust to a centre
        built pyramidal).  2-coordinate O/N in a conjugated chain also qualifies (ester -O-)."""
        s = self.syms[i]
        if s in _METALS or s == "H":
            return False
        sig = self.nbr[i]
        if len(sig) == 3:
            if _sum_neighbor_angles(self.P, i, sig) >= _SP2_SUM_MIN:
                return True
            # pi evidence: any neighbour at conjugated/double distance
            for k in self.heavy[i]:
                cc = _conj_cut(s, self.syms[k])
                if cc is not None and float(self.D[i, k]) <= cc:
                    return True
            return bool(self.ring_of[i])
        if len(sig) == 2 and s in ("O", "N", "S"):
            # divalent conjugation vertex (ester -O-, thioester -S-, imine =N-): needs pi evidence
            for k in self.heavy[i]:
                cc = _conj_cut(s, self.syms[k])
                if cc is not None and float(self.D[i, k]) <= cc:
                    return True
        return False

    def has_double(self, c: int, elem: str, exclude: Optional[int] = None) -> Optional[int]:
        """Return a neighbour of c of element `elem` at DOUBLE-bond distance (or None)."""
        for k in self.heavy[c]:
            if k == exclude or self.syms[k] != elem:
                continue
            dc = _double_cut(self.syms[c], elem)
            if dc is not None and float(self.D[c, k]) <= dc:
                return k
        return None

    def count_elem(self, c: int, elem: str) -> int:
        return sum(1 for k in self.heavy[c] if self.syms[k] == elem)

    def share_ring(self, i: int, j: int) -> bool:
        return any(i in r and j in r for r in self.rings)


# A conjugated single bond flanked by two sp2 units keeps PARTIAL double-bond character and is
# therefore SHORTER than a pure single bond.  These per-pair upper bounds (A) gate an axis to the
# genuinely-conjugated regime: a LONG single bond (an sp3 amine C-N 1.47, an ether C-O 1.43) is
# NOT a planar-preferring conjugation axis and must be excluded (clean-CCDC: long-single C-N to an
# sp3 amine on a urea/amidinate carbon was the entire amide near-90 tail).
_CONJ_AXIS_MAX = table("conjugated_torsion._CONJ_AXIS_MAX", pair_keys="sorted", default={("C", "N"): 1.42, ("C", "O"): 1.40, ("C", "C"): 1.49, ("N", "N"): 1.40}, source="CSD-legacy",
                       what="conjugated-axis gate: a long single bond is NOT planar-preferring (conjugated_torsion)")


def _conj_axis_ok(a: str, b: str, d: float) -> bool:
    lim = _CONJ_AXIS_MAX.get(_key(a, b))
    if lim is not None:
        return d <= lim
    cc = _conj_cut(a, b)
    return cc is not None and d <= cc


def classify_axis(mol: _Mol, i: int, j: int) -> Optional[str]:
    """Return the conjugation TYPE of the sp2-sp2 bond i-j, or None if it is not a conjugated
    planar-preferring axis (a pure double bond, a saturated single bond, or a freely-rotating
    single bond like styrene, all excluded)."""
    si, sj = mol.syms[i], mol.syms[j]
    d_ij = float(mol.D[i, j])

    # exclude the bond that IS a pure double bond (its planarity is E/Z, a different regime handled
    # by stereo terms) -- only conjugated SINGLE (or aromatic-single) axes are our business.
    dc = _double_cut(si, sj)
    if dc is not None and d_ij <= dc:
        # a C-C at 1.36-1.49 is aromatic/conjugated-single (biaryl/diene) -- keep; a clear <=1.355
        # C=C is a true double -> skip.
        if not (_key(si, sj) == ("C", "C") and d_ij > 1.355):
            return None

    for a, b in ((i, j), (j, i)):
        sa, sb = mol.syms[a], mol.syms[b]
        # amide / thioamide: a = carbonyl/thiocarbonyl C, b = N ; axis = the C-N single-ish bond.
        # The C-N axis MUST be conjugation-length (partial double) -- a long single C-N to an sp3
        # amine on the same carbon is NOT the omega bond.
        if sa == "C" and sb == "N" and mol.count_elem(b, "H") <= 2 and _conj_axis_ok("C", "N", d_ij):
            if (mol.has_double(a, "O") is not None or mol.has_double(a, "S") is not None):
                return "amide"
            # amidinate/guanidinate: C bearing >=2 N, one of them a C=N double (delocalised NCN)
            if mol.count_elem(a, "N") >= 2 and mol.has_double(a, "N") is not None:
                return "amidinate"
        # ester / carbamate: a = carbonyl C (has a SECOND, double-bonded O), b = the ester -O-.
        # b MUST be a genuine bridging oxygen (>=2 heavy NON-METAL neighbours: the carbonyl C + an
        # R' carbon) -- this EXCLUDES a metal-coordinated carboxylate O (bonded to C + metals only,
        # which is the ester near-90 tail) and a bare carboxylate/acid terminal O.
        if sa == "C" and sb == "O" and _conj_axis_ok("C", "O", d_ij):
            if mol.has_double(a, "O", exclude=b) is not None and len(mol.hnm[b]) >= 2:
                return "ester"
        # aryl / vinyl nitro: a = N with two O (nitro), b = sp2 C ; axis = N-C(aryl)
        if sa == "N" and sb == "C":
            if mol.count_elem(a, "O") >= 2 and mol.is_sp2(b):
                return "aryl_nitro"
        # carboxyl / carboxylate / ester attached to an sp2 carbon: a = C with two O, b = sp2 C.
        # (the Ar-COO twist; legitimately flexible -> wide clean window.)
        if sa == "C" and sb == "C":
            if mol.count_elem(a, "O") >= 2 and mol.is_sp2(b):
                return "aryl_carboxyl"
            # enone / conjugated ene-one / diene: a = C=O carbonyl, b = C with a C=C double
            if (mol.has_double(a, "O") is not None
                    and mol.has_double(b, "C", exclude=a) is not None):
                return "enone"

    # biaryl: both centres are aromatic-ring members, in DIFFERENT rings (exocyclic single bond).
    # Legitimately twists (ortho strain) -> a WIDE clean window; only a near-perpendicular build
    # beyond the whole clean envelope fires here (build-vs-crystal biaryl is the CCDC-anchored axis).
    if mol.ring_of[i] and mol.ring_of[j] and not mol.share_ring(i, j):
        return "biaryl"

    return None


def _twist(mol: _Mol, i: int, j: int) -> Optional[float]:
    """Angle (deg, folded to [0,90]) between the sp2 planes of i and j about the i-j bond.
    Planes are built from HEAVY, NON-METAL neighbours only (>=2 needed).  H is EXCLUDED: an XRD
    hydrogen is riding-model/normalized, so a plane leaning on it is unreliable -- a terminal =NH2
    (only 1 heavy neighbour) therefore returns None and is skipped (its orientation is an
    H-placement question owned by the amine-H detectors, not a heavy-atom conjugation twist)."""
    ni = _plane_normal(mol.P, i, mol.hnm[i])
    nj = _plane_normal(mol.P, j, mol.hnm[j])
    if ni is None or nj is None:
        return None
    c = abs(float(np.dot(ni, nj)))
    c = max(0.0, min(1.0, c))
    return math.degrees(math.acos(c))


def analyze_conjugated_torsion(atoms: List[Tuple[str, float, float, float]]) -> Dict:
    """Return {axes:[...], n_axes, n_flagged} for one frame."""
    syms = [a[0] for a in atoms]
    P = np.array([[a[1], a[2], a[3]] for a in atoms], dtype=float)
    if len(syms) < 4:
        return {"axes": [], "n_axes": 0, "n_flagged": 0}
    mol = _Mol(syms, P)
    axes: List[Dict] = []
    n_flag = 0
    seen = set()
    for i in range(len(syms)):
        if syms[i] in _METALS or syms[i] == "H":
            continue
        for j in mol.heavy[i]:
            if j <= i or syms[j] == "H" or syms[j] in _METALS:
                continue
            key = (i, j)
            if key in seen:
                continue
            seen.add(key)
            ctype = classify_axis(mol, i, j)
            if ctype is None:
                continue
            tw = _twist(mol, i, j)
            if tw is None:
                continue
            thr = _twist_threshold(mol, i, j, ctype)
            rec = {
                "atoms": [i, j],
                "type": ctype,
                "twist_deg": round(tw, 2),
                "threshold_deg": round(thr, 2),
                "pair": f"{syms[i]}{i}-{syms[j]}{j}",
                "flag": tw > thr,
            }
            if tw > thr:
                rec["severity"] = round(1.0 + (tw - thr) / 20.0, 3)
                n_flag += 1
            axes.append(rec)
    return {"axes": axes, "n_axes": len(axes), "n_flagged": n_flag}


# =================================================================================================
# CONJUGATION-PLANARITY axis (2026-07-17) — dual ground truth (crystal wins) + the smoothness law.
# Universal, first-principles: any sp2-sp2 conjugated linkage OR lone-pair-donor-into-pi, any element,
# read from the graph + bond ORDERS (length; SMILES-aromaticity cross-check when a SMILES is supplied)
# + a plane-normal fold — NOT a hardcoded ligand list.  This is where conjugated_torsion earns its
# wiring: classify_axis above is a reference-free per-type WINDOW; the functions below add (1) the
# terminal DONOR-into-pi axis (aniline / enamine / aryl-ether) the window-path is blind to, (2) the
# CRYSTAL-ANCHORED build-vs-crystal fold delta, and (3) the SMOOTHNESS law (allow a smooth global bow,
# flag a sharp local kink).  Complementary to find_torsion (proper A-B-C-D dihedral for ROTATABLE
# bonds — it SKIPS terminal donors like -NH2 and never asks the pi-coplanarity / smoothness question).
# =================================================================================================
def _plane_normal_h(mol: "_Mol", center: int) -> Optional[np.ndarray]:
    """pi-lobe normal at an sp2 centre.  PREFER heavy non-metal neighbours (proton-robust, as _twist).
    For a TERMINAL DONOR (an aromatic amine -NH2, an -OH / -SH, i.e. <2 heavy non-metal neighbours) the
    coplanarity is intrinsically an H-orientation question — the N stays trigonal-PLANAR while only the
    H-N-H plane rotates out of the ring, so heavy atoms alone cannot see it (exactly the twisted-amine defect:
    'NH2 trigonal-planar but H not in the aromatic plane').  There we fall back to ALL non-metal
    neighbours INCLUDING H.  >=2 bond vectors needed to define a plane."""
    hnm = mol.hnm[center]
    if len(hnm) >= 2:
        return _plane_normal(mol.P, center, hnm)
    allnm = [k for k in mol.nbr[center] if mol.syms[k] not in _METALS]
    if len(allnm) >= 2:
        return _plane_normal(mol.P, center, allnm)
    return None


def _twist_h(mol: "_Mol", i: int, j: int) -> Optional[float]:
    """Plane-to-plane fold (deg, folded to [0,90]) allowing H to complete a TERMINAL donor's plane."""
    ni = _plane_normal_h(mol, i)
    nj = _plane_normal_h(mol, j)
    if ni is None or nj is None:
        return None
    c = max(0.0, min(1.0, abs(float(np.dot(ni, nj)))))
    return math.degrees(math.acos(c))


def _donor_axis(mol: "_Mol", i: int, j: int) -> Optional[str]:
    """Classify a LONE-PAIR DONOR (N/O/S/Se) -> aromatic/sp2-C conjugation axis: aniline (arylamine),
    enamine, aryl-ether/-hydroxyl (aryl_ether), aryl-thioether.  This is the terminal-donor coplanarity
    every other term skips.  UNIVERSAL/first-principles gates (no SMILES/refcode hardcode):
      * donor a in {N,O,S,Se}, partner b a carbon that is aromatic-ring or sp2 (the pi acceptor);
      * a is EXOCYCLIC (not itself a ring member) and a,b are NOT in a shared ring — an in-ring C-N
        (pyridine) is the ring, not a donor-into-pi hinge;
      * bond a-b at CONJUGATION length (<=_DONOR_CONJ_MAX) — a long single bond is a SATURATED sp3
        donor (saturated-part guard: never flag a saturated part);
      * a has NO double bond (excludes imine =N-, nitro/carboxyl handled by classify_axis) and <2 O
        on a (excludes nitro/carboxyl)."""
    for a, b in ((i, j), (j, i)):
        sa, sb = mol.syms[a], mol.syms[b]
        if sa not in ("N", "O", "S", "Se") or sb != "C":
            continue
        if mol.ring_of[a] or mol.share_ring(a, b):
            continue                                          # exocyclic donor only
        lim = _DONOR_CONJ_MAX.get(_key(sa, "C"))
        if lim is None or float(mol.D[a, b]) > lim:
            continue                                          # LONG = saturated sp3 donor -> skip
        if mol.count_elem(a, "O") >= 2:
            continue                                          # nitro / carboxyl -> other types
        if any(mol.has_double(a, e) is not None for e in ("O", "N", "S", "C")):
            continue                                          # imine / carbonyl etc. -> not a single-donor
        if not mol.ring_of[b]:
            continue                                          # partner must be an AROMATIC RING (the pi sheet
            #                                                   the lone pair conjugates INTO — a bare sp2 C is
            #                                                   too permissive: it admits freely-rotating enamine)
        return {"N": "arylamine", "O": "aryl_ether", "S": "aryl_thioether", "Se": "aryl_thioether"}[sa]
    return None


def _generic_conj(mol: "_Mol", i: int, j: int) -> Optional[str]:
    """A GENERIC sp2-sp2 conjugated SINGLE bond that classify_axis deliberately omits (a vinyl-arene, an
    aryl-C=X substituent, a hydrazone N-N, an azomethine/aryl-CH= linkage) — the acyl-hydrazone case (an
    acyl-hydrazone Ph-C=N-N=CH-thiophene whose inter-fragment single bonds should be coplanar for full
    pi conjugation).  classify_axis skips these because MANY rotate freely (styrene) so an ABSTRACT
    'must be planar' would be wrong — but the CRYSTAL knows (crystal-anchored: fire only where the build
    twists what the crystal keeps flat) and the SMOOTHNESS law knows (a sharp isolated kink vs a smooth
    sheet).  Gates: both sp2, NOT an aromatic ring bond, a conjugation-length SINGLE (shorter than a
    pure single, and not a pure double = E/Z's domain)."""
    si, sj = mol.syms[i], mol.syms[j]
    if mol.share_ring(i, j):
        return None                                           # intra-ring bond = the sheet, not a hinge
    if not (mol.is_sp2(i) and mol.is_sp2(j)):
        return None
    d = float(mol.D[i, j])
    dc = _double_cut(si, sj)
    if dc is not None and d <= dc:                            # a pure DOUBLE bond is E/Z, not this axis
        if not (_key(si, sj) == ("C", "C") and d > 1.355):   # ...but a C-C 1.36-1.49 IS conjugated-single
            return None
    cc = _conj_cut(si, sj)
    if cc is None or d > cc:
        return None                                           # too long = not conjugated (saturated) -> skip
    return "conj"


# =================================================================================================
# SMILES-ASSERTED pz-ALIGNMENT requirement (2026-07-19, env DELFIN_EYE_CONJ_PZ, default OFF)
# The ROOT inversion (project_conjugation_orbital_vsepr_root_axis): every path above INFERS conjugation
# from GEOMETRY (is_sp2, bond length) — exactly the quantities a build DEFECT corrupts, so a conjugating
# atom built PYRAMIDAL (aniline N as sp3) reads "not sp2 / bond too long" and its axis is SKIPPED = the
# defect hides itself.  Here the SMILES bond-orders (conj_mask) ASSERT "this atom conjugates into pi" and
# we REQUIRE the geometry to comply: the atom's pi-lobe (pz) must be PARALLEL to its pi partner's.
# _twist_h folds BOTH the inter-fragment twist AND the pyramidalisation into ONE angle (a pyramidal
# atom's smallest-variance axis tilts off the ring normal).  Conjugation is a STRONG electronic effect ->
# a conjugating donor / amide-N / methine bridge is planar+aligned in ~all clean crystals -> a TIGHT
# reference-free per-environment p99.9 window is honest (silent on clean, fires on the defective tail);
# the flexible biaryl keeps a WIDE window (it legitimately twists).  CH2 vs CH= falls out for free: a
# -CH2- (sp3, both bonds SINGLE) is NOT in conj_mask -> no coplanarity demand (the two rings are
# independent); a =CH- / aromatic methine IS -> both pi arms are required coplanar.  The XRD-H caveat:
# for a TERMINAL donor (-NH2/-OH) only H completes the plane; on the build side H is reliable, on a clean
# crystal the riding-model H follows the sp2 heavy geometry so p99.9 absorbs the residual placement
# noise.  Windows = p99.9 of pz_off over clean crystals, re-derive with `--calibrate-pz <dir>`.
# =================================================================================================
_PZ_TOL: Dict[str, float] = table("conjugated_torsion._PZ_TOL", default={   # PLACEHOLDER (default-OFF) — replace from --calibrate-pz p99.9
    "amide_n": 40.0, "arylamine": 50.0, "aryl_ether": 50.0, "aryl_thioether": 55.0,
    "biaryl": 82.0, "bridge": 60.0,
}, source="CSD-legacy", what="SMILES-asserted pz-alignment windows, p99.9 of pz_off (conjugated_torsion --calibrate-pz)")
_PZ_DEFAULT = table("conjugated_torsion._PZ_DEFAULT", default=60.0, source="CSD-legacy",
                    what="pz window for an environment the table lacks (conjugated_torsion)")


def _pz_env(mol: "_Mol", i: int, j: int) -> Optional[str]:
    """Conjugation ENVIRONMENT of the hinge bond i-j for the pz-window lookup (universal element+graph,
    no SMILES/refcode hardcode).  A lone-pair DONOR (N/O/S/Se, exocyclic) into an sp2/aromatic C ->
    amide_n (N adjacent to a C=O/C=S/C=N) / arylamine / aryl_ether / aryl_thioether; two aromatic rings
    on an exocyclic single bond -> biaryl; any other sp2-sp2 conjugated hinge (a vinyl-arene, a methine
    bridge) -> bridge.  None if i-j is not a planar-preferring hinge."""
    for a, b in ((i, j), (j, i)):
        sa, sb = mol.syms[a], mol.syms[b]
        if sa in ("N", "O", "S", "Se") and sb == "C":
            if not (mol.ring_of[b] or mol.is_sp2(b)):
                continue                                          # partner must be a pi sheet
            if sa == "N":
                for c in mol.hnm[a]:                              # amide/amidinate/imine-adjacent N
                    if mol.syms[c] == "C" and any(mol.has_double(c, e) is not None
                                                  for e in ("O", "S", "N")):
                        return "amide_n"
                return "arylamine"
            return {"O": "aryl_ether", "S": "aryl_thioether", "Se": "aryl_thioether"}[sa]
    if mol.ring_of[i] and mol.ring_of[j] and not mol.share_ring(i, j):
        return "biaryl"
    if mol.is_sp2(i) and mol.is_sp2(j):
        return "bridge"
    return None


def _conj_pz_anoms(mol: "_Mol", conj_mask) -> List[Dict]:
    """SMILES-ASSERTED pz-alignment anomalies: for every conj_mask hinge bond (donor->pi / bridge /
    biaryl) that is NOT a ring-internal bond, require pz(i) || pz(j); flag pz_off > the tight per-env
    window.  Reference-free (strong electronic effect).  Fires even on a self-hiding pyramidal/long-bond
    atom the geometry-inferred path skips — the whole point of the inversion."""
    if conj_mask is None:
        return []
    out: List[Dict] = []
    for pair in conj_mask:
        ij = tuple(pair)
        if len(ij) != 2:
            continue
        i, j = ij
        if mol.share_ring(i, j):
            continue                                              # ring sheet, not a hinge
        env = _pz_env(mol, i, j)
        if env is None:
            continue
        pz = _twist_h(mol, i, j)
        if pz is None:
            continue
        tol = _PZ_TOL.get(env, _PZ_DEFAULT)
        if pz > tol and pz > _FOLD_MIN:
            out.append({
                "type": "conj-pz-misalign",
                "where": f"{mol.syms[i]}{i}-{mol.syms[j]}{j}",
                "severity": round(1.0 + (pz - tol) / 20.0, 2),
                "detail": (f"{mol.syms[i]}-{mol.syms[j]} ({env}) is SMILES-conjugated but its pi-lobe is "
                           f"misaligned {pz:.0f}deg from the pi partner (> {tol:.0f}deg window) — a "
                           f"conjugating atom must be planar with pz || the pi system; a pyramidal or "
                           f"twisted build breaks the conjugation the topology asserts"),
                "delta": round(pz, 1), "pair": [i, j]})
    return out


def _axes_typed(atoms, mol=None):
    """Every planar-preferring conjugated axis in ONE frame as (i, j, type, fold).  Extends
    classify_axis (heavy-only fold, unchanged for the established biaryl/amide/enone/... types) with
    the terminal DONOR-into-pi axis (H-inclusive fold).  `mol` may be supplied to avoid rebuilding."""
    if mol is None:
        syms = [a[0] for a in atoms]
        P = np.array([[a[1], a[2], a[3]] for a in atoms], dtype=float)
        if len(syms) < 4:
            return [], None
        mol = _Mol(syms, P)
    out = []
    seen = set()
    for i in range(len(mol.syms)):
        if mol.syms[i] in _METALS or mol.syms[i] == "H":
            continue
        for j in mol.heavy[i]:
            if j <= i or mol.syms[j] == "H" or mol.syms[j] in _METALS:
                continue
            if (i, j) in seen:
                continue
            seen.add((i, j))
            ctype = classify_axis(mol, i, j) or _donor_axis(mol, i, j) or _generic_conj(mol, i, j)
            if ctype is None:
                continue
            tw = _twist_h(mol, i, j)             # H-inclusive planes (== _twist when >=2 heavy nbrs)
            if tw is None:
                continue
            out.append((i, j, ctype, tw))
    return out, mol


def _conj_bond_folds(mol: "_Mol"):
    """Fold of EVERY conjugated bond (aromatic-ring bonds + classified axes) — the local sheet
    curvature background used by the smoothness law.  {(i,j): fold_deg} with i<j."""
    folds = {}
    for i in range(len(mol.syms)):
        if mol.syms[i] in _METALS or mol.syms[i] == "H":
            continue
        for j in mol.heavy[i]:
            if j <= i or mol.syms[j] == "H" or mol.syms[j] in _METALS:
                continue
            if mol.share_ring(i, j):                          # aromatic/conjugated ring bond
                f = _twist(mol, i, j)
                if f is not None:
                    folds[(i, j)] = f
    return folds


def _jag(mol: "_Mol", i: int, j: int, fold: float, bg: dict) -> float:
    """Smoothness 2nd-difference for bond (i,j): its fold MINUS the median fold of the conjugated bonds
    ADJACENT to it (sharing atom i or j).  A smooth bow -> fold ~ neighbours -> ~0; a sharp kink spikes.
    An isolated hinge (biaryl/amine whose only conjugated neighbours are flat ring bonds) -> jag=fold."""
    adj = [f for (a, b), f in bg.items() if (a in (i, j)) != (b in (i, j))]  # share exactly one endpoint
    base = float(np.median(adj)) if adj else 0.0
    return max(0.0, fold - base)


def analyze_conjugation_planarity(atoms, conj_mask=None):
    """REFERENCE-FREE per-frame verdict (no crystal): the SMOOTHNESS law.  Every planar-preferring
    conjugated axis gets a fold + a jag (local 2nd-difference); flag jag > per-type _JAG_TOL and
    fold > _FOLD_MIN.  Smooth global bow -> jag low -> silent; sharp local kink -> jag spikes -> fire.
    `conj_mask` (optional set of frozenset({i,j})) = a SMILES bond-order gate: keep only axes RDKit
    also calls conjugated (belt-and-suspenders saturated-part guard).  {axes, n_axes, n_flagged}."""
    typed, mol = _axes_typed(atoms)
    if mol is None:
        return {"axes": [], "n_axes": 0, "n_flagged": 0}
    bg = _conj_bond_folds(mol)
    out = []
    nflag = 0
    for i, j, t, fold in typed:
        if conj_mask is not None and frozenset((i, j)) not in conj_mask:
            continue
        jg = _jag(mol, i, j, fold, bg)
        thr = _JAG_TOL.get(t, _JAG_DEFAULT)
        flag = bool(jg > thr and fold > _FOLD_MIN)
        rec = {"atoms": [i, j], "type": t, "fold_deg": round(fold, 2),
               "jag_deg": round(jg, 2), "jag_threshold_deg": round(thr, 2),
               "pair": f"{mol.syms[i]}{i}-{mol.syms[j]}{j}", "flag": flag}
        if flag:
            rec["severity"] = round(1.0 + (jg - thr) / 20.0, 3)
            nflag += 1
        out.append(rec)
    return {"axes": out, "n_axes": len(out), "n_flagged": nflag}


# ---- SMILES bond-order mask (optional; the task's "read conjugation from SMILES, not geometry alone")
def _smiles_conj_mask(smi, build_syms, build_P):
    """Set of frozenset({build_i, build_j}) that RDKit ALSO calls conjugated: an aromatic bond, a single
    bond between two sp2/aromatic atoms, or a single bond from a lone-pair donor (N/O/S) to an
    aromatic/sp2 C.  Maps RDKit heavy idx -> build idx via the M-L axis's structure mapping (build heavy
    idx == RDKit idx for a DELFIN build; the mapping tolerates the reorder).  None if RDKit / map absent
    (the caller then trusts the geometric bond-order gate, which already excludes long saturated bonds)."""
    try:
        from rdkit import Chem, RDLogger
        RDLogger.DisableLog("rdApp.*")
        from delfin.weddell.detectors import find_ml_bond_length as _MLX
    except Exception:
        return None
    m = Chem.MolFromSmiles(smi) if smi else None
    if m is None:
        return None
    try:
        imap = _MLX._structure_mapping(list(build_syms), np.asarray(build_P, float), smi, m)
    except Exception:
        imap = None
    if not imap:
        return None
    from rdkit.Chem import HybridizationType as _HYB
    def _sp2(a):
        return a.GetIsAromatic() or a.GetHybridization() == _HYB.SP2
    keep = set()
    for b in m.GetBonds():
        a1, a2 = b.GetBeginAtom(), b.GetEndAtom()
        bt = b.GetBondType()
        arom = b.GetIsAromatic() or bt == Chem.BondType.AROMATIC
        conj = arom or bt == Chem.BondType.DOUBLE
        if not conj and bt == Chem.BondType.SINGLE:
            s1, s2 = a1.GetSymbol(), a2.GetSymbol()
            if _sp2(a1) and _sp2(a2):
                conj = True
            elif ({s1, s2} & {"N", "O", "S", "Se"}) and (
                    (_sp2(a1) and s2 in ("N", "O", "S", "Se")) or (_sp2(a2) and s1 in ("N", "O", "S", "Se"))):
                conj = True                                   # donor lone pair into an sp2/aromatic partner
        if conj and a1.GetIdx() in imap and a2.GetIdx() in imap:
            keep.add(frozenset((imap[a1.GetIdx()], imap[a2.GetIdx()])))
    return keep or None


# ---- crystal-anchored coverage (dual ground truth part a; CRYSTAL-DRIVEN index correspondence) ----
def _heavy_corr(cryst_atoms, build_atoms):
    """cryst-full-idx -> build-full-idx via the heavy-atom Hungarian-Kabsch correspondence
    (find_csd_vs_delfin_diff._atom_correspondence — the SAME build-anchored map the M-L / torsion /
    graph-geom axes use).  HEAVY-only (each side's H is found locally by that structure's own bonding
    when a donor fold needs it).  {} on failure."""
    try:
        from delfin.weddell.detectors.find_csd_vs_delfin_diff import _atom_correspondence
    except Exception:
        return {}
    def _heavy(atoms):
        hv, h2f = [], []
        for k, a in enumerate(atoms):
            if a[0] != "H":
                hv.append((a[0], np.array([a[1], a[2], a[3]], float)))
                h2f.append(k)
        return hv, h2f
    ch, c_h2f = _heavy(cryst_atoms)
    bh, b_h2f = _heavy(build_atoms)
    if not ch or not bh:
        return {}
    try:
        corr = _atom_correspondence(ch, bh)          # pairs [(csd_heavy_idx, delfin_heavy_idx)]
    except Exception:
        corr = None
    if not corr or not corr.get("pairs"):
        return {}
    out = {}
    for chi, bhi in corr["pairs"]:
        if 0 <= chi < len(c_h2f) and 0 <= bhi < len(b_h2f):
            out[c_h2f[chi]] = b_h2f[bhi]
    return out


def _rdkit_conj_bonds(m):
    """Planar-preferring conjugated bonds READ FROM THE SMILES (bond orders / aromaticity — the task's
    'not geometry alone' + saturated-part guard): every conjugated SINGLE bond (an aromatic FUSION/ring bond is
    the sheet, skipped) between two sp2/aromatic atoms (biaryl / conj), or from a lone-pair DONOR (N/O/S)
    into an sp2/aromatic C (arylamine / aryl_ether).  A pure double is E/Z (skipped); a saturated single
    (both sp3) is not conjugated (skipped).  Returns [(rdkit_a, rdkit_b, type)]."""
    try:
        from rdkit import Chem
        from rdkit.Chem import HybridizationType as _HB
    except Exception:
        return []
    def _sp2(a):
        return a.GetIsAromatic() or a.GetHybridization() == _HB.SP2
    out = []
    for b in m.GetBonds():
        if b.GetBondType() != Chem.BondType.SINGLE or b.GetIsAromatic():
            continue                                          # doubles = E/Z; aromatic-in-ring = the sheet
        if b.IsInRing():
            continue                                          # a ring/fusion single bond is the sheet, not a hinge
        a1, a2 = b.GetBeginAtom(), b.GetEndAtom()
        s1, s2 = a1.GetSymbol(), a2.GetSymbol()
        if s1 == "H" or s2 == "H":
            continue
        typ = None
        if _sp2(a1) and _sp2(a2):
            typ = ("biaryl" if (a1.GetIsAromatic() and a2.GetIsAromatic()
                                and a1.IsInRing() and a2.IsInRing()) else "conj")
        elif _sp2(a1) and s2 in ("N", "O", "S", "Se") and not a2.GetIsAromatic():
            typ = {"N": "arylamine", "O": "aryl_ether", "S": "aryl_thioether", "Se": "aryl_thioether"}[s2]
        elif _sp2(a2) and s1 in ("N", "O", "S", "Se") and not a1.GetIsAromatic():
            typ = {"N": "arylamine", "O": "aryl_ether", "S": "aryl_thioether", "Se": "aryl_thioether"}[s1]
        if typ:
            out.append((a1.GetIdx(), a2.GetIdx(), typ))
    return out


def _conj_axes_mapped(smi, build_atoms, cryst_atoms):
    """SMILES-anchored (edge-preserving) crystal<->build correspondence for the conjugated bonds — the
    ROBUST primary (a twisted / symmetric build the geometric Kabsch mis-maps is placed by the graph
    isomorphism instead, the SAME map the M-L / torsion axes use).  Both sides via _MLX._structure_mapping
    (RDKit idx -> full xyz idx: identity fast-path for the build, graph iso for the crystal).  Returns the
    record list, or None when RDKit / the map is unavailable (caller falls back to the geometric map)."""
    try:
        from rdkit import Chem, RDLogger
        RDLogger.DisableLog("rdApp.*")
        from delfin.weddell.detectors import find_ml_bond_length as _MLX
    except Exception:
        return None
    m = Chem.MolFromSmiles(smi) if smi else None
    if m is None:
        return None
    bonds = _rdkit_conj_bonds(m)
    if not bonds:
        return []
    bs = [a[0] for a in build_atoms]
    bP = np.array([[a[1], a[2], a[3]] for a in build_atoms], float)
    cs = [a[0] for a in cryst_atoms]
    cP = np.array([[a[1], a[2], a[3]] for a in cryst_atoms], float)
    bh_s = [a[0] for a in build_atoms if a[0] != "H"]
    bh_P = [[a[1], a[2], a[3]] for a in build_atoms if a[0] != "H"]
    # HEAVY-only crystal for the mapping (the geometric correspondence must NOT see H — the many H atoms
    # bias the element-grouped Kabsch and mis-align a symmetric ligand); the fold then reads the H back
    # off the FULL crystal via the heavy_rank -> full_idx map.
    c_h2f = [k for k, a in enumerate(cryst_atoms) if a[0] != "H"]
    ch_s = [cs[k] for k in c_h2f]
    ch_P = np.array([cP[k] for k in c_h2f], float)
    try:
        imap_b = _MLX._structure_mapping(list(bs), bP, smi, m)               # RDKit -> build_full (RELIABLE)
        # crystal side, in ORDER of trust: full graph iso -> ligand+metal map -> build-anchored geometric.
        imap_ch = (_MLX._full_graph_mapping(smi, list(ch_s), ch_P)
                   or _MLX._ligand_map_plus_metal(smi, list(ch_s), ch_P, _MLX.ml_bonds_from_smiles(smi))
                   or _MLX._build_anchored_mapping([], list(ch_s), ch_P, bh_s, bh_P) or {})
    except Exception:
        return None
    if not imap_b:
        return None
    imap_c = {rd: c_h2f[chi] for rd, chi in imap_ch.items() if 0 <= chi < len(c_h2f)}  # RDKit -> crystal_full
    mol_b = _Mol(bs, bP)
    mol_c = _Mol(cs, cP)
    # build_full -> crystal_full: a DIRECT build<->crystal graph iso PRIMARY (edge-preserving, robust to a
    # distorted symmetric ligand), the geometric Kabsch inverse as fallback.  Each mapped bond is DUAL-EDGE
    # sanity-checked below, so a wrong geometric automorphism is dropped rather than fired.
    b2c = _graph_corr(build_atoms, cryst_atoms) or {b: c for c, b in _heavy_corr(cryst_atoms, build_atoms).items()}
    recs = []
    for a, b, t in bonds:
        bi, bj = imap_b.get(a), imap_b.get(b)
        if bi is None or bj is None:
            continue
        # crystal side: try the SMILES-anchored RDKit->crystal map (consistent atom identity) THEN the
        # direct build<->crystal graph iso, and accept the FIRST candidate that passes DUAL-EDGE sanity
        # (the mapped bond is a REAL bond on BOTH the crystal AND the build side).  A wrong automorphism on
        # a symmetric ligand maps to non-adjacent atoms -> dropped (never fired).
        if bj not in mol_b.nbr[bi]:
            continue                                          # build bond torn -> not this axis's business
        fc = None
        for ci, cj in ((imap_c.get(a), imap_c.get(b)), (b2c.get(bi), b2c.get(bj))):
            if ci is None or cj is None or cj not in mol_c.nbr[ci]:
                continue
            fc = _twist_h(mol_c, ci, cj)
            cci, ccj = ci, cj
            break
        if fc is None:
            continue
        fb = _twist_h(mol_b, bi, bj)
        if fb is None:
            continue
        recs.append({"type": t, "cryst": [cci, ccj], "build": [bi, bj],
                     "fold_build": fb, "fold_crystal": fc, "delta": fb - fc})
    return recs


def _graph_corr(build_atoms, cryst_atoms):
    """build_full_idx -> cryst_full_idx via a DIRECT build<->crystal heavy-graph ISOMORPHISM (both are the
    SAME molecule -> edge-preserving; maps a symmetric ligand's amine to a genuinely BONDED crystal N-C
    pair even when a global Kabsch mis-aligns a heavily-distorted build, and an A<->B swap of two chemically
    identical ligands is harmless — both are equally valid references).  {} if networkx is absent or the
    perceived graphs are not isomorphic (a torn/extra bond) -> caller falls back to the geometric map."""
    try:
        import networkx as nx
        from networkx.algorithms import isomorphism
    except Exception:
        return {}

    def _graph(atoms):
        syms = [a[0] for a in atoms]
        hv = [i for i in range(len(syms)) if syms[i] != "H"]
        HS = [syms[i] for i in hv]
        HP = np.array([[atoms[i][1], atoms[i][2], atoms[i][3]] for i in hv], float)
        if len(hv) < 3:
            return None, hv
        r = np.array([_COV_R.get(s, 1.5) for s in HS])
        D = np.sqrt(((HP[:, None, :] - HP[None, :, :]) ** 2).sum(-1))
        cut = 1.30 * (r[:, None] + r[None, :])
        np.fill_diagonal(D, 1e9)
        G = nx.Graph()
        for k in range(len(hv)):
            G.add_node(k, el=HS[k])
        ii, jj = np.where(D <= cut)
        for i, j in zip(ii.tolist(), jj.tolist()):
            if i < j:
                G.add_edge(i, j)
        return G, hv

    Gb, bhv = _graph(build_atoms)
    Gc, chv = _graph(cryst_atoms)
    if Gb is None or Gc is None or Gb.number_of_nodes() != Gc.number_of_nodes():
        return {}
    # DELFIN_EYE_ISO_BUDGET (12.10.2026): see iso_guard; off = plain VF2 below, byte-identical.
    if os.environ.get("DELFIN_EYE_ISO_BUDGET", "0") == "1":
        from delfin.weddell.detectors.iso_guard import iso_mapping
        _gm = iso_mapping(Gb, Gc, "el")
        return {} if _gm is None else {bhv[bk]: chv[ck] for bk, ck in _gm.items()}
    GM = isomorphism.GraphMatcher(Gb, Gc, node_match=lambda a, b: a["el"] == b["el"])
    if not GM.is_isomorphic():
        return {}
    return {bhv[bk]: chv[ck] for bk, ck in GM.mapping.items()}


def _anchored_records(cryst_atoms, build_atoms, smi=None, mask=None):
    """CRYSTAL-ANCHORED dual ground truth records [{type, cryst, build, fold_build, fold_crystal, delta}].
    TWO complementary sources, both XRD-silent by construction (crystal-as-build -> every delta 0):
      (1) INDEX correspondence (SMILES graph iso + build<->crystal graph iso + geometric, dual-edge
          sanity-checked) -- precise per-bond; the workhorse for a multi-type ligand (the acyl-hydrazone case).
      (2) TYPE-BUCKETED correspondence-free matching for the build axes (1) did NOT anchor -- sort each
          conjugation type's folds largest-first and pair build<->crystal within the bucket.  This is the
          ROBUST path for a SYMMETRIC ligand whose atoms no global correspondence can place unambiguously
          (the twisted-amine case's two identical aminopyridines): the amine's crystal reference is 'a coplanar crystal
          arylamine', which is correct regardless of WHICH one.  Returns (recs, n_crystal_axes)."""
    recs = []
    anchored = set()
    if smi:
        idx = _conj_axes_mapped(smi, build_atoms, cryst_atoms)
        if idx:
            recs.extend(idx)
            anchored = {frozenset(r["build"]) for r in idx}
    typed_b, _mb = _axes_typed(build_atoms)
    typed_c, _mc = _axes_typed(cryst_atoms)
    n_crystal = len(typed_c)
    if typed_b and typed_c:
        cby = {}
        for _ci, _cj, t, fc in typed_c:
            cby.setdefault(t, []).append(fc)
        for t in cby:
            cby[t].sort(reverse=True)
        bby = {}
        for bi, bj, t, fb in typed_b:
            if frozenset((bi, bj)) in anchored:
                continue                                      # already precisely anchored by (1)
            if mask is not None and frozenset((bi, bj)) not in mask:
                continue
            bby.setdefault(t, []).append((fb, bi, bj))
        for t in bby:
            bby[t].sort(reverse=True)                         # largest-first, mirror ccdc_biaryl_coverage
            clist = cby.get(t, [])
            for k, (fb, bi, bj) in enumerate(bby[t]):
                if k >= len(clist):
                    break                                     # more build axes than crystal -> unmatched
                fc = clist[k]
                recs.append({"type": t, "cryst": None, "build": [bi, bj],
                             "fold_build": fb, "fold_crystal": fc, "delta": fb - fc})
    return recs, max(n_crystal, len(recs))


def _merged_verdict(build_atoms, cryst_atoms=None, smi=None):
    """Merged CONJUGATION-PLANARITY verdict for ONE build frame — the coordinator's design made literal:
    the reference-free SMOOTHNESS law runs on EVERY conjugated axis, and is OVERRIDDEN per-bond by the
    CRYSTAL-ANCHORED delta wherever that bond maps to the crystal.  'The crystal wins': a biaryl / ligand
    genuinely folded IN THE CRYSTAL is anchored -> |build-crystal| ~ 0 -> SILENT, even though its jag is
    large; a build twist the crystal does NOT have -> delta fires.  Bonds the crystal map misses fall back
    to the smoothness law (a sharp local kink fires, a smooth global bow stays silent).  Returns
    (anoms, n_axes, n_anchored, source)."""
    syms = [a[0] for a in build_atoms]
    P = np.array([[a[1], a[2], a[3]] for a in build_atoms], float)
    mask = _smiles_conj_mask(smi, syms, P) if smi else None
    sm = analyze_conjugation_planarity(build_atoms, conj_mask=mask)
    sm_by = {frozenset(ax["atoms"]): ax for ax in sm["axes"]}
    anch = {}
    if cryst_atoms is not None:
        recs, _n = _anchored_records(cryst_atoms, build_atoms, smi=smi, mask=mask)
        for r in recs:
            anch[frozenset(r["build"])] = r
    anoms = []
    for key, r in anch.items():                              # crystal-anchored bonds (authoritative)
        t = r["type"]; bi, bj = r["build"]; bf = r["fold_build"]; cf = r["fold_crystal"]; d = r["delta"]
        tol = _PLANAR_DELTA_TOL.get(t, _PLANAR_DELTA_DEFAULT)
        if max(bf, cf) > _FOLD_MIN and abs(d) > tol:
            direction = "over-twisted" if d > 0 else "over-planarised"
            anoms.append({
                "type": "conj-planar-twist",
                "where": f"{syms[bi]}{bi}-{syms[bj]}{bj}",
                "severity": round(abs(d) / 20.0, 2),
                "detail": (f"{syms[bi]}-{syms[bj]} ({t}) conjugated fold {bf:.0f}deg vs crystal {cf:.0f}deg "
                           f"(delta {d:+.0f}deg, {direction}) -- pi system twisted where the crystal is "
                           f"{'flatter' if d > 0 else 'more twisted'}"),
                "delta": round(d, 1), "pair": [bi, bj]})
    for key, ax in sm_by.items():                            # smoothness for bonds NOT crystal-anchored
        if key in anch or not ax["flag"]:
            continue
        i, j = ax["atoms"]
        anoms.append({
            "type": "conj-planar-kink",
            "where": ax["pair"],
            "severity": round(ax.get("severity", 1.0), 2),
            "detail": (f"{syms[i]}-{syms[j]} ({ax['type']}) conjugated bond folds {ax['fold_deg']:.0f}deg "
                       f"— a SHARP local kink (jag {ax['jag_deg']:.0f}deg > {ax['jag_threshold_deg']:.0f}) "
                       f"while its conjugated neighbours stay flat (a smooth bow spreads the fold evenly)"),
            "delta": ax["jag_deg"], "pair": [i, j]})
    if os.environ.get("DELFIN_EYE_CONJ_PZ", "0") == "1" and mask is not None:
        mol_b = _Mol(syms, P)                                    # SMILES-asserted pz-alignment (default OFF)
        for pz in _conj_pz_anoms(mol_b, mask):
            if frozenset(pz["pair"]) in anch:
                continue                                          # crystal already judged this bond -> crystal wins
            anoms.append(pz)
    anoms.sort(key=lambda z: -z["severity"])
    source = "crystal+smoothness" if anch else ("smoothness" if cryst_atoms is None else "crystal")
    return anoms, max(sm["n_axes"], len(anch)), len(anch), source


def conj_planar_coverage(cryst_atoms, build_frames, smiles=None):
    """Does the build reproduce the CRYSTAL's OWN conjugated-fold for each planar-preferring bond?
    CRYSTAL-DRIVEN (the crystal's conjugation graph is the reference; the build fold is measured at the
    corresponding atoms via the heavy-atom correspondence — NOT correspondence-free type-bucketing,
    which breaks when a twisted build under-enumerates).  BIDIRECTIONAL |build - crystal| (over-twisted
    OR over-planarised), gated on max(build,cryst) > _FOLD_MIN so near-coplanar thermal noise is ignored.
    best-of over the manifold (a manifold that CONTAINS the crystal fold in some frame reads realized).
    None when the crystal has no such axis (silent).  XRD-silent by construction (crystal-as-build ->
    delta 0).  `smiles` (optional) restricts to RDKit-confirmed conjugated bonds (saturated-part guard).
    cryst_atoms / build_frames: (sym,x,y,z) list / list of such lists (WITH H — the donor fold needs it)."""
    # TWO signals, mirroring the M-L / torsion axes: best-of `realized` (some frame reproduces EVERY
    # crystal fold -> diversity-safe, a manifold that also holds a legit rotamer is not punished) AND the
    # PER-FRAME worst (frame-0-visible) so a defect in the EMITTED frame is surfaced even when the best-of
    # hides it (the twisted-amine case's frame 0 vs a clean sibling frame).
    best_nflag = None
    pf_worst = 0.0
    pf_detail = None
    pf_noff = 0
    n_axes_seen = 0
    for frame in build_frames:
        anoms, n_ax, n_anch, _src = _merged_verdict(frame, cryst_atoms, smi=smiles)
        n_axes_seen = max(n_axes_seen, n_ax)
        nflag = len(anoms)
        best_nflag = nflag if best_nflag is None else min(best_nflag, nflag)
        fw = max((abs(a["delta"]) for a in anoms), default=0.0)
        if fw > pf_worst:
            pf_worst = fw
            pf_noff = nflag
            a0 = anoms[0]
            pf_detail = {"type": a0["type"], "atoms": a0["pair"], "delta_deg": a0["delta"],
                         "where": a0["where"]}
    if best_nflag is None or n_axes_seen == 0:               # no conjugated planar axis anywhere -> silent
        return {"conj_planar_realized": None, "n_crystal_conj_axes": 0,
                "conj_planar_worst_delta": None, "n_conj_planar_off": None,
                "conj_planar_worst": None}
    return {"conj_planar_realized": bool(best_nflag == 0),   # best-of: some frame reproduces every crystal fold
            "n_crystal_conj_axes": n_axes_seen,
            "conj_planar_worst_delta": round(pf_worst, 1),   # PER-FRAME worst (frame-0-visible defect)
            "n_conj_planar_off": pf_noff,
            "conj_planar_worst": pf_detail}


def inspect_conj_planar(build_syms, build_P, smi=None, ccdc_full_syms=None, ccdc_full_P=None):
    """The conjugation-planarity verdict for inspect (frame 0): the merged SMOOTHNESS + crystal-anchored
    verdict (the crystal wins per-bond where it maps; the smoothness law covers the rest).  {anoms,
    n_axes, n_anchored, source}."""
    build_atoms = [(build_syms[k], float(build_P[k][0]), float(build_P[k][1]), float(build_P[k][2]))
                   for k in range(len(build_syms))]
    cryst_atoms = None
    if ccdc_full_syms is not None and ccdc_full_P is not None:
        cf_syms, cf_P = _crystal_fragment_with_h(ccdc_full_syms, ccdc_full_P, build_syms)
        if cf_syms:
            cryst_atoms = [(cf_syms[k], float(cf_P[k][0]), float(cf_P[k][1]), float(cf_P[k][2]))
                           for k in range(len(cf_syms))]
    anoms, n_axes, n_anchored, source = _merged_verdict(build_atoms, cryst_atoms, smi)
    return {"anoms": anoms, "n_axes": n_axes, "n_anchored": n_anchored, "source": source}


def _crystal_fragment_with_h(ccdc_syms, ccdc_P, build_syms):
    """Crystal fragment matched to the build's heavy formula but KEEPING H (the donor coplanarity fold
    needs the amine/hydroxyl H).  Mirrors find_ml_bond_length.extract_crystal_fragment but WITHOUT the
    heavy_only strip.  (frag_syms, frag_P) or (None, None)."""
    try:
        from delfin.weddell.detectors.csd_rmsd_best_isomer import extract_metal_fragment
        from collections import Counter
    except Exception:
        return None, None
    atoms = [(s, np.asarray(p, float)) for s, p in zip(ccdc_syms, ccdc_P)]
    bh = Counter(s for s in build_syms if s != "H")
    try:
        frag = extract_metal_fragment(atoms, bh)              # keeps H (heavy_only NOT applied)
    except Exception:
        frag = None
    if not frag:
        return [s for s in ccdc_syms], [np.asarray(p, float) for p in ccdc_P]  # fall back to full crystal
    return [s for s, _ in frag], [np.asarray(p, float) for _, p in frag]


def manifold_conj_planar(frames, smi=None, ccdc_syms=None, ccdc_P=None):
    """validate() row: the merged (crystal-anchored + smoothness) coverage over the WHOLE manifold
    (best-of realized + worst).  frames: list of (syms, P) WITH H.  ccdc_*: crystal (with H).  When no
    crystal is supplied the coverage is the reference-free smoothness law (crystal-independent)."""
    build_frames = [[(s, float(p[0]), float(p[1]), float(p[2])) for s, p in zip(fs, fP)]
                    for fs, fP in frames]
    cryst = None
    if ccdc_syms is not None and ccdc_P is not None:
        cf_syms, cf_P = _crystal_fragment_with_h(list(ccdc_syms), list(ccdc_P),
                                                 list(frames[0][0]) if frames else [])
        if cf_syms:
            cryst = [(cf_syms[k], float(cf_P[k][0]), float(cf_P[k][1]), float(cf_P[k][2]))
                     for k in range(len(cf_syms))]
    cov = conj_planar_coverage(cryst, build_frames, smiles=smi)
    return {"conj_planar_realized": cov["conj_planar_realized"],
            "conj_planar_worst_delta": cov["conj_planar_worst_delta"],
            "conj_planar_n_off": cov["n_conj_planar_off"],
            "conj_planar_worst": cov["conj_planar_worst"],
            "conj_planar_source": "crystal" if cryst else "smoothness",
            "n_conj_axes": cov["n_crystal_conj_axes"]}


# =================================================================================================
# calibration (offline; CCDC used ONLY to bake the per-type windows -- runtime is reference-free)
# =================================================================================================
def _percentile(sorted_vals: List[float], q: float) -> float:
    if not sorted_vals:
        return float("nan")
    if len(sorted_vals) == 1:
        return sorted_vals[0]
    pos = q / 100.0 * (len(sorted_vals) - 1)
    lo = int(math.floor(pos))
    hi = min(lo + 1, len(sorted_vals) - 1)
    frac = pos - lo
    return sorted_vals[lo] * (1 - frac) + sorted_vals[hi] * frac


def calibrate(clean_dir: Path, sample: int, seed: int) -> Dict:
    """Scan clean crystals; collect twist per conjugation type; return per-type high percentiles."""
    files = [f for f in clean_dir.glob("*.xyz") if f.stat().st_size > 0]
    files.sort()
    if sample and sample < len(files):
        files = random.Random(seed).sample(files, sample)
    by_type: Dict[str, List[float]] = {}
    n_frames = 0
    for f in files:
        for _hdr, atoms in parse_multiframe_xyz(f):
            n_frames += 1
            res = analyze_conjugated_torsion(atoms)
            for ax in res["axes"]:
                by_type.setdefault(ax["type"], []).append(ax["twist_deg"])
            break  # frame 0 only
    out: Dict[str, Dict] = {}
    for t, vals in by_type.items():
        vals.sort()
        out[t] = {
            "n": len(vals),
            "p50": round(_percentile(vals, 50.0), 2),
            "p95": round(_percentile(vals, 95.0), 2),
            "p99": round(_percentile(vals, 99.0), 2),
            "p99_9": round(_percentile(vals, 99.9), 2),
            "p99_99": round(_percentile(vals, 99.99), 2),
            "max": round(vals[-1], 2),
        }
    return {"n_frames": n_frames, "by_type": out}


def calibrate_planar(clean_dir: Path, sample: int, seed: int) -> Dict:
    """CONJUGATION-PLANARITY calibration on clean CCDC.  Per conjugation type, collect the smoothness
    jag (local 2nd-difference) AND the raw fold over frame-0 of clean crystals -> per-type p99.9.  The
    jag p99.9 is the _JAG_TOL for the reference-free smoothness law (XRD-silent on clean, fires on the
    anomalous ~0.1% tail).  Also reports the fraction of clean crystals the smoothness law would FIRE on
    at the current committed _JAG_TOL (the SILENT-side two-sided check; ~0.1% = the p99.9 tail)."""
    files = [f for f in clean_dir.glob("*.xyz") if f.stat().st_size > 0]
    files.sort()
    if sample and sample < len(files):
        files = random.Random(seed).sample(files, sample)
    jag_by: Dict[str, List[float]] = {}
    fold_by: Dict[str, List[float]] = {}
    n_frames = 0
    n_fire = 0
    for f in files:
        for _hdr, atoms in parse_multiframe_xyz(f):
            n_frames += 1
            typed, mol = _axes_typed(atoms)
            if mol is not None:
                bg = _conj_bond_folds(mol)
                fired = False
                for i, j, t, fold in typed:
                    jg = _jag(mol, i, j, fold, bg)
                    jag_by.setdefault(t, []).append(jg)
                    fold_by.setdefault(t, []).append(fold)
                    if jg > _JAG_TOL.get(t, _JAG_DEFAULT) and fold > _FOLD_MIN:
                        fired = True
                if fired:
                    n_fire += 1
            break  # frame 0 only
    out: Dict[str, Dict] = {}
    for t in sorted(set(jag_by) | set(fold_by)):
        jv = sorted(jag_by.get(t, []))
        fv = sorted(fold_by.get(t, []))
        out[t] = {
            "n": len(jv),
            "jag_p99": round(_percentile(jv, 99.0), 2) if jv else None,
            "jag_p99_9": round(_percentile(jv, 99.9), 2) if jv else None,
            "jag_max": round(jv[-1], 2) if jv else None,
            "fold_p99_9": round(_percentile(fv, 99.9), 2) if fv else None,
            "fold_max": round(fv[-1], 2) if fv else None,
        }
    return {"n_frames": n_frames, "n_fire_current_thr": n_fire,
            "fire_frac_current_thr": round(n_fire / max(1, n_frames), 5), "by_type": out}


def calibrate_pz(clean_dir: Path, sample: int, seed: int) -> Dict:
    """pz-ALIGNMENT calibration on clean CCDC: per ENVIRONMENT (arylamine / aryl_ether / amide_n /
    bridge / biaryl) collect pz_off (= _twist_h of the conjugated hinge, folding twist+pyramidalisation)
    over frame-0 of clean crystals -> per-env p99.9 = the _PZ_TOL window (silent on clean, fires on the
    ~0.1% tail).  On a CLEAN crystal geometry ~ SMILES, so the geometric hinge set (_axes_typed minus
    ring bonds) IS the conjugation assertion here; at RUNTIME the SMILES mask drives it.  Also reports the
    fraction of clean crystals the CURRENT committed _PZ_TOL would FIRE on (the silent-side check)."""
    files = [f for f in clean_dir.glob("*.xyz") if f.stat().st_size > 0]
    files.sort()
    if sample and sample < len(files):
        files = random.Random(seed).sample(files, sample)
    pz_by: Dict[str, List[float]] = {}          # H-inclusive (terminal donors use riding H)
    pzh_by: Dict[str, List[float]] = {}         # HEAVY-only (crystal-reliable; None for terminal donors)
    n_frames = 0
    n_fire = 0
    for f in files:
        for _hdr, atoms in parse_multiframe_xyz(f):
            n_frames += 1
            typed, mol = _axes_typed(atoms)
            if mol is not None:
                fired = False
                for i, j, _t, _tw in typed:
                    if mol.share_ring(i, j):
                        continue
                    env = _pz_env(mol, i, j)
                    if env is None:
                        continue
                    pz = _twist_h(mol, i, j)
                    if pz is None:
                        continue
                    pz_by.setdefault(env, []).append(pz)
                    pzh = _twist(mol, i, j)                       # heavy-only (>=2 heavy nbrs both sides)
                    if pzh is not None:
                        pzh_by.setdefault(env, []).append(pzh)
                    if pz > _PZ_TOL.get(env, _PZ_DEFAULT) and pz > _FOLD_MIN:
                        fired = True
                if fired:
                    n_fire += 1
            break  # frame 0 only
    out: Dict[str, Dict] = {}
    for env in sorted(set(pz_by) | set(pzh_by)):
        v = sorted(pz_by.get(env, []))
        vh = sorted(pzh_by.get(env, []))
        out[env] = {
            "n": len(v), "n_heavy": len(vh),
            "p50": round(_percentile(v, 50.0), 2) if v else None,
            "p99": round(_percentile(v, 99.0), 2) if v else None,
            "p99_9": round(_percentile(v, 99.9), 2) if v else None,
            "max": round(v[-1], 2) if v else None,
            "h_p50": round(_percentile(vh, 50.0), 2) if vh else None,
            "h_p99": round(_percentile(vh, 99.0), 2) if vh else None,
            "h_p99_9": round(_percentile(vh, 99.9), 2) if vh else None,
            "h_max": round(vh[-1], 2) if vh else None,
        }
    return {"n_frames": n_frames, "n_fire_current_thr": n_fire,
            "fire_frac_current_thr": round(n_fire / max(1, n_frames), 5), "by_env": out}


def _read_xyz_frame0(path: str):
    for _hdr, atoms in parse_multiframe_xyz(Path(path)):
        return atoms
    return []


def main() -> int:
    ap = argparse.ArgumentParser(description="Conjugated proper-torsion (sp2-sp2 coplanarity) detector")
    ap.add_argument("target", help="a single .xyz frame (analyze) OR a directory (with --calibrate*)")
    ap.add_argument("--calibrate", action="store_true")
    ap.add_argument("--calibrate-planar", action="store_true",
                    help="calibrate the CONJUGATION-PLANARITY smoothness jag thresholds on a clean-CCDC dir")
    ap.add_argument("--calibrate-pz", action="store_true",
                    help="calibrate the SMILES-asserted pz-ALIGNMENT per-environment windows on a clean-CCDC dir")
    ap.add_argument("--planar", action="store_true",
                    help="analyze mode: reference-free smoothness verdict for the CONJUGATION-PLANARITY axis")
    ap.add_argument("--crystal", default=None,
                    help="a crystal .xyz (WITH H): run the CRYSTAL-ANCHORED conjugation-planarity verdict")
    ap.add_argument("--silent-batch", action="store_true",
                    help="two-sided silent proof: feed each clean crystal in <dir> AS its own build -> false-fire rate")
    ap.add_argument("--smiles", default=None, help="SMILES (optional bond-order mask for --crystal / --planar)")
    ap.add_argument("--sample", type=int, default=40000)
    ap.add_argument("--seed", type=int, default=0)
    args = ap.parse_args()

    if args.crystal:
        bs, bP = [], []
        for _h, atoms in parse_multiframe_xyz(Path(args.target)):
            bs = [a[0] for a in atoms]
            bP = np.array([[a[1], a[2], a[3]] for a in atoms], float)
            break
        cs, cP = [], []
        for _h, atoms in parse_multiframe_xyz(Path(args.crystal)):
            cs = [a[0] for a in atoms]
            cP = np.array([[a[1], a[2], a[3]] for a in atoms], float)
            break
        res = inspect_conj_planar(bs, bP, args.smiles, cs, cP)
        print(f"source={res['source']}  n_axes={res['n_axes']}  n_anchored={res['n_anchored']}  "
              f"n_flagged={len(res['anoms'])}")
        for a in res["anoms"]:
            print(f"  [{a['type']:18}] {a['where']:14} sev {a['severity']:.2f}  {a['detail']}")
        # also exercise the MANIFOLD (validate-row) code path over ALL build frames
        allf = [([a[0] for a in atoms], np.array([[a[1], a[2], a[3]] for a in atoms], float))
                for _h, atoms in parse_multiframe_xyz(Path(args.target))]
        mv = manifold_conj_planar(allf, args.smiles, cs, cP)
        print(f"[manifold] realized={mv['conj_planar_realized']} worst_delta={mv['conj_planar_worst_delta']} "
              f"n_off={mv['conj_planar_n_off']} n_axes={mv['n_conj_axes']} src={mv['conj_planar_source']}")
        return 0

    if args.calibrate_planar:
        cal = calibrate_planar(Path(args.target), args.sample, args.seed)
        print(f"n_frames={cal['n_frames']}  "
              f"fire_frac_current_thr={cal['fire_frac_current_thr']} ({cal['n_fire_current_thr']} clean fired)")
        print(f"{'type':<16}{'n':>9}{'jag_p99':>9}{'jag_p99.9':>10}{'jag_max':>9}{'fold_p99.9':>11}{'fold_max':>9}")
        for t in sorted(cal["by_type"], key=lambda k: -(cal["by_type"][k]["n"] or 0)):
            r = cal["by_type"][t]
            def _f(x):
                return f"{x:>9.1f}" if isinstance(x, (int, float)) else f"{'--':>9}"
            print(f"{t:<16}{r['n']:>9}{_f(r['jag_p99'])}{_f(r['jag_p99_9'])}{_f(r['jag_max'])}"
                  f"{_f(r['fold_p99_9'])}{_f(r['fold_max'])}")
        print("\n_JAG_TOL (p99.9) = {")
        for t in sorted(cal["by_type"]):
            v = cal["by_type"][t]["jag_p99_9"]
            if v is not None:
                print(f'    "{t}": {v:.1f},  # n={cal["by_type"][t]["n"]}')
        print("}")
        return 0

    if args.planar:
        atoms = _read_xyz_frame0(args.target)
        print(json.dumps(analyze_conjugation_planarity(atoms), indent=2))
        return 0

    if args.silent_batch:
        # TWO-SIDED silent proof: feed each clean crystal AS ITS OWN build (build := crystal).  The crystal-
        # anchored delta is 0 by construction and the type-bucketed match suppresses the smoothness law, so a
        # correct axis fires 0 times -> XRD-silent.  Reports the false-fire rate over the clean set.
        d = Path(args.target)
        files = sorted(f for f in d.glob("*.xyz") if f.stat().st_size > 0)
        if args.sample and args.sample < len(files):
            files = random.Random(args.seed).sample(files, args.sample)
        n = n_fire = n_axes_tot = 0
        worst = []
        for f in files:
            syms = P = None
            for _h, atoms in parse_multiframe_xyz(f):
                syms = [a[0] for a in atoms]
                P = np.array([[a[1], a[2], a[3]] for a in atoms], float)
                break
            if not syms:
                continue
            n += 1
            r = inspect_conj_planar(syms, P, None, syms, P)      # build := crystal
            n_axes_tot += r["n_axes"]
            if r["anoms"]:
                n_fire += 1
                worst.append((f.stem, len(r["anoms"]), r["anoms"][0]["where"], r["anoms"][0]["delta"]))
        print(f"n_crystals={n}  crystal-as-build FIRES={n_fire}  false_fire_rate={n_fire/max(1,n):.5f}  "
              f"(total conj axes seen={n_axes_tot})")
        for w in worst[:15]:
            print(f"  FALSE-FIRE {w[0]}: {w[1]} anom(s), first {w[2]} delta={w[3]}")
        return 0

    if args.calibrate_pz:
        cal = calibrate_pz(Path(args.target), args.sample, args.seed)
        print(f"n_frames={cal['n_frames']}  "
              f"fire_frac_current_thr={cal['fire_frac_current_thr']} ({cal['n_fire_current_thr']} clean fired)")
        def _c(x):
            return f"{x:>8.1f}" if isinstance(x, (int, float)) else f"{'--':>8}"
        print(f"{'env':<16}{'n':>8}{'p50':>8}{'p99':>8}{'p99.9':>8}   |{'nH':>7}{'Hp50':>8}{'Hp99':>8}{'Hp99.9':>8}")
        for env in sorted(cal["by_env"], key=lambda k: -cal["by_env"][k]["n"]):
            r = cal["by_env"][env]
            print(f"{env:<16}{r['n']:>8}{_c(r['p50'])}{_c(r['p99'])}{_c(r['p99_9'])}   |"
                  f"{r['n_heavy']:>7}{_c(r['h_p50'])}{_c(r['h_p99'])}{_c(r['h_p99_9'])}")
        print("\n# HEAVY-only p99.9 (crystal-reliable window) = {")
        for env in sorted(cal["by_env"]):
            hv = cal["by_env"][env]["h_p99_9"]
            if hv is not None:
                print(f'    "{env}": {hv:.1f},  # nH={cal["by_env"][env]["n_heavy"]}')
        print("}")
        return 0

    if args.calibrate:
        cal = calibrate(Path(args.target), args.sample, args.seed)
        print(f"n_frames={cal['n_frames']}")
        print(f"{'type':<16}{'n':>9}{'p50':>8}{'p95':>8}{'p99':>8}{'p99.9':>8}{'p99.99':>9}{'max':>8}")
        for t in sorted(cal["by_type"], key=lambda k: -cal["by_type"][k]["n"]):
            r = cal["by_type"][t]
            print(f"{t:<16}{r['n']:>9}{r['p50']:>8.1f}{r['p95']:>8.1f}{r['p99']:>8.1f}"
                  f"{r['p99_9']:>8.1f}{r['p99_99']:>9.1f}{r['max']:>8.1f}")
        print("\n_TYPE_THR (p99.9) = {")
        for t in sorted(cal["by_type"]):
            print(f'    "{t}": {cal["by_type"][t]["p99_9"]:.1f},  # n={cal["by_type"][t]["n"]}')
        print("}")
        return 0

    atoms = _read_xyz_frame0(args.target)
    print(json.dumps(analyze_conjugated_torsion(atoms), indent=2))
    return 0


if __name__ == "__main__":
    sys.exit(main())
