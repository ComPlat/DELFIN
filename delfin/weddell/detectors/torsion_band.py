#!/usr/bin/env python
"""UNIVERSAL TORSION BAND -- the group-free replacement for the conjugation-TYPE threshold table.

WHY THIS EXISTS (the three holes it closes)
-------------------------------------------
(1) `conjugated_torsion._TYPE_THR` judges a twist by a hand-named CHEMICAL GROUP (amide 48.4 /
    ester 48.7 / amidinate 86.1 / biaryl 90.0).  Measured against 9,854,931 crystal torsions from
    307,370 clean crystal structures, at each type's own modal shortening, those numbers are 1.5-2.1x TOO
    WIDE (ester 48.7 vs 23.2, amide 48.4 vs 32.5, amidinate 86.1 vs 54.8; biaryl 90.0 vs 89.0 is
    right) -- and the group NAME is not even the right variable: amide and amidinate sit at the SAME
    bond shortening (s ~ 8%), so no function of s alone can produce 48.4 and 86.1 at once.
    Split by the LOCAL SIGNATURE instead -- element pair + sigma-partner count of each end + the
    ELEMENT of the pi-order neighbour each end carries -- the same population separates cleanly:
    C3(O~)-N3 p99.9 = 32.5 vs C3(N~)-N3 p99.9 = 54.8 at s=8 (n = 6799 / 54305).  The clusters the
    four group names describe FALL OUT of that signature; the names themselves buy nothing.  So the
    criterion here contains NO group names at all: an axis is described by (element pair, ring
    situation, bond shortening, coordination/pyramidality class of both ends, pi-order neighbour
    elements) and judged against the CCDC band of exactly that description.

(2) `classify_axis` returns an axis for C-C / C-N / C-O ONLY, through 7 hardcoded patterns.  Ten
    element pairs that DO occur in our builds have no torsion axis at all: C-P, B-N, As-C, N-N, O-P,
    C-S, C-Si, C-Sb, B-C, B-O (18,690 built bonds, ~3,700 out-of-band, no detector).  The biggest:
    a C-P|acyclic propeller whose crystal band is a very narrow 35-55 deg (p50 46-48) while we build
    25-35 (phosphine propeller destroyed); a B-N metallacycle whose crystal band is almost a delta
    function at 56.5-60.5 deg with 67% of ours below it; a C-C metallacycle at p50 54 deg (gauche
    lambda/delta chelate) where we build 0-5.  This module is pair-agnostic: it measures EVERY
    heavy-heavy non-metal bond and looks its band up in the same table.

(3) The band is BIDIRECTIONAL and it has to be, because the two directions are statistically
    different defects:
      OVER-TWIST  is a per-bond OUTLIER   -> judged per bond against p99.9 (the normal-band rule).
      OVER-PLANAR is a SYSTEMATIC COLLAPSE, not an outlier: a build that flattens a whole propeller
        puts every one of its bonds in the lowest decile, yet no single bond leaves the p0.1 tail.
        Firing on p10 per bond would be a 10% false-fire by construction.  So the low side is a
        STRUCTURE-level test first: each informative bond's position INSIDE its own band is a
        quantile that is Uniform(0,1) on a clean crystal, so their standardised mean (`flat_z`) is
        calibration-free; only when that fires is the per-bond p10 shortfall reported.
        HONEST LIMIT, measured: the over-planar bias is overwhelming in AGGREGATE (e.g. 355 of 997
        built C-P|a|1|PT bonds below p10 where 100 are expected) but a single structure carries only
        2-6 such bonds, so per-structure it clears the clean p99.9 (z > 4) for just 0.8% of builds
        against 0.1% of clean crystals.  `flat_z` is exactly the statistic to aggregate over a POOL;
        as a per-frame flag it is deliberately weak rather than dishonestly loud.

THREE LAYERS, one object (a CCDC normal band), most specific first
------------------------------------------------------------------
  1. SIGNATURE band   `_torsion_sigbands.tsv`  (332,607 torsions, the sharp split above)
  2. COARSE bin band  `_torsion_bands.tsv`     (857 bins, 98.8% of all 9,854,931 torsions)
  3. CONTINUOUS law   thr(s) below             (only when both ends are pi-capable and acyclic)
Measured layer usage over 120 builds: 94% coarse bin, 1.6% signature, 0.2% law, 4.2% no band.

THE MEASUREMENT (graph-primitive, no functional-group knowledge, whole periodic table)
--------------------------------------------------------------------------------------
For every bond A-B where both ends are heavy non-metal atoms carrying >=1 further heavy non-metal
substituent:
  dev  = median over all substituent pairs X-A-B-Y of acos(|cos(dihedral)|), in [0,90]
         (= |deviation from the nearest planar arrangement|; substituent-choice free, sign free)
  s    = (L1(pair) - L)/L1(pair) * 100 [%]  -- bond shortening vs the DATA-DERIVED pure-single
         reference L1 = p90 of that element pair's own length distribution in the clean crystal corpus
  ring = r<size> / m<size> (ring closes only through a metal) / a (acyclic)
  cls  = per end: L (<=2 sigma partners), T (>=4), else 3-coordinate graded by pyramidality
         (360 - sum of the three neighbour angles): P <=10 deg, I <=20 deg, Y >20 deg
bin = pair | ring[0] | int(s) clamped to [-4,16] | sorted(clsA,clsB)   -> `_torsion_bands.tsv`

THE CONTINUOUS FALLBACK (for a bin the table does not carry)
------------------------------------------------------------
Fitted to the p99 of the pi-capable acyclic band, weighted by n:
    thr(s) = 90 / (1 + exp((s - s50) / w))    [deg]
    C-C  s50 9.00  w 2.30 (RMS 4.1 deg)      C-N  9.40 / 2.00 (3.8)
    C-O  6.05 / 1.00 (4.9)                   C-S 12.55 / 2.85 (0.4)
    N-N  5.85 / 1.65 (1.2)                   pooled 10.30 / 1.95 (2.6)
C-C and C-N are near-identical -> the law is largely PAIR-INDEPENDENT; the pooled fit is the honest
default for any pair without its own data.  It is applied ONLY when both ends are pi-capable (class
P or L) and the bond is acyclic, because the correlation between shortening and twist is r = -0.434
there but only r = -0.086 when both ends are 4-coordinate -- shortening alone explains nothing
without the local coordination, which is why the end classes are part of the bin key.
BORON IS AN EXPLICIT EXCEPTION: 37% of B-C bonds with high s and planar ends still exceed 50 deg
(an empty p orbital shortens the bond without creating a rotation barrier), so the law is never
applied to a bond with a boron end -- boron is judged by its measured bin or not at all.

Env-gated everywhere it is wired; this module itself is pure measurement and has no default effect.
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

from delfin.weddell import _config
from delfin.crystaltables import table  # the register: crystal-derived constants, swappable

_HERE = os.path.dirname(os.path.abspath(__file__))

# --- covalent radii (whole periodic table; identical to the scan that produced the bands) ---------
_COV_R = {
    "H": 0.31, "D": 0.31, "Li": 1.28, "Be": 0.96, "B": 0.84, "C": 0.76, "N": 0.71,
    "O": 0.66, "F": 0.57, "Na": 1.66, "Mg": 1.41, "Al": 1.21, "Si": 1.11,
    "P": 1.07, "S": 1.05, "Cl": 1.02, "K": 2.03, "Ca": 1.76, "Sc": 1.70,
    "Ti": 1.60, "V": 1.53, "Cr": 1.39, "Mn": 1.39, "Fe": 1.32, "Co": 1.26,
    "Ni": 1.24, "Cu": 1.32, "Zn": 1.22, "Ga": 1.22, "Ge": 1.20, "As": 1.19,
    "Se": 1.20, "Br": 1.20, "Rb": 2.20, "Sr": 1.95, "Y": 1.90, "Zr": 1.75,
    "Nb": 1.64, "Mo": 1.54, "Tc": 1.47, "Ru": 1.46, "Rh": 1.42, "Pd": 1.39,
    "Ag": 1.45, "Cd": 1.44, "In": 1.42, "Sn": 1.39, "Sb": 1.39, "Te": 1.38,
    "I": 1.39, "Cs": 2.44, "Ba": 2.15, "La": 2.07, "Ce": 2.04, "Pr": 2.03,
    "Nd": 2.01, "Pm": 1.99, "Sm": 1.98, "Eu": 1.98, "Gd": 1.96, "Tb": 1.94,
    "Dy": 1.92, "Ho": 1.92, "Er": 1.89, "Tm": 1.90, "Yb": 1.87, "Lu": 1.87,
    "Hf": 1.75, "Ta": 1.70, "W": 1.62, "Re": 1.51, "Os": 1.44, "Ir": 1.41,
    "Pt": 1.36, "Au": 1.36, "Hg": 1.32, "Tl": 1.45, "Pb": 1.46, "Bi": 1.48,
    "Ac": 2.15, "Th": 2.06, "Pa": 2.00, "U": 1.96, "Np": 1.90, "Pu": 1.87,
    "Am": 1.80, "Cm": 1.69,
}
_METALS = frozenset((
    "Li Na K Rb Cs Fr Be Mg Ca Sr Ba Ra Al "
    "Sc Ti V Cr Mn Fe Co Ni Cu Zn Y Zr Nb Mo Tc Ru Rh Pd Ag Cd "
    "Hf Ta W Re Os Ir Pt Au Hg "
    "La Ce Pr Nd Pm Sm Eu Gd Tb Dy Ho Er Tm Yb Lu "
    "Ac Th Pa U Np Pu Am Cm Bk Cf"
).split())

_CUT_FRAC = 1.30          # covalent adjacency factor (same as every other Weddell detector)
_SIN_MIN = 0.342          # linearity guard: a near-collinear X-A-B (sp C, nitrile, allene) has no
#                           torsion plane -> that substituent is dropped (sin 20 deg)
_RING_DEPTH = 11          # BFS depth cap for the smallest-ring search

# ---- pi-law logistic parameters (fit to the p99 of the pi-capable acyclic band) -----------------
_PI_LAW: Dict[str, Tuple[float, float]] = table("torsion_band._PI_LAW", default={
    "C-C": (9.00, 2.30), "C-N": (9.40, 2.00), "C-O": (6.05, 1.00),
    "C-S": (12.55, 2.85), "N-N": (5.85, 1.65),
}, source="CSD-legacy", what="pi-law logistic thr(s) parameters per pair, fit to the p99 of the pi-capable acyclic band (torsion_band)")
_PI_LAW_POOLED = table("torsion_band._PI_LAW_POOLED", default=(10.30, 1.95), source="CSD-legacy",
                       what="pi-law parameters pooled over all pairs (torsion_band)")
_PI_CLS = frozenset("PL")          # pi-capable end: planar 3-coordinate, or <=2 sigma partners
_NO_LAW_ELEMENTS = frozenset(("B",))   # empty p orbital: shortening WITHOUT a rotation barrier

# ---- band-table / judgement constants ------------------------------------------------------------
_BIN_N_MIN = 200          # a bin below this is not trusted (the shipped table is already filtered)
_S_LO, _S_HI = -4, 16     # shortening clamp of the bin key
_S_BACKOFF = 2            # nearest-s search radius inside the same pair|ring|classes
_FLAT_Q = 0.10            # the low-side per-bond report level once the structure test has armed
_FLAT_N_MIN = 3           # a structure needs this many INFORMATIVE bonds before the test means anything
_FLAT_P50_MIN = float(os.environ.get("DELFIN_TORSION_FLAT_P50", "8.0"))
_FLAT_P10_MIN = float(os.environ.get("DELFIN_TORSION_FLAT_P10", "8.0"))
#                           the low side is only INFORMATIVE where the crystal band is away from zero.
#                           An aromatic ring bond has p10 = 0.2 deg: EVERY idealised build is flatter
#                           than a thermally-vibrating crystal there, so those bins would report the
#                           absence of thermal motion, not a conformational defect.  Requiring the
#                           bin's own low decile to be a real angle removes that trivial channel; the
#                           same filter runs in the clean calibration, so the null stays exact.
_BAND_Q = (0.001, 0.01, 0.10, 0.50, 0.90, 0.99, 0.999)   # the quantiles the shipped table carries
# Both cuts are MEASURED on the clean crystal corpus, not chosen: over 400 clean crystals that are also in the SMILES pool
# the low-side z has p99.9 = 4.0 and the over-side excess has p99 = 1.0 deg.  MARGIN 2.0 deg and
# Z_ARM 4.0 therefore sit on the clean p99.9 of each side -- the project's normal-band rule applied to
# the DETECTOR's own output, not to a maximum.  Measured effect at those cuts:
#   clean crystals  3/400 = 0.75% fire   (over 0.50%, low side 0.25%)
#   DELFIN builds  76/600 = 12.67% fire  (over 12.17%, low side 0.67%)  -> 17x separation
_FLAT_Z_ARM = float(os.environ.get("DELFIN_TORSION_FLAT_Z", "4.0"))
_MARGIN_DEG = float(os.environ.get("DELFIN_TORSION_MARGIN", "2.0"))


# =================================================================================================
# calibration tables (looked up through delfin.weddell._config: a locally rebuilt table first, then
# the shipped COD-derived one, then the module folder; absent -> empty, the band path is silent)
# =================================================================================================
def _load_l1() -> Dict[str, float]:
    out: Dict[str, float] = {}
    path = _config.calibration_file("_torsion_l1.tsv") or os.path.join(_HERE, "_torsion_l1.tsv")
    try:
        with open(path) as fh:
            for line in fh:
                f = line.rstrip("\n").split("\t")
                if len(f) >= 2 and f[0] and f[0] != "pair":
                    try:
                        out[f[0]] = float(f[1])
                    except ValueError:
                        pass
    except OSError:
        pass
    return out


def _load_bands() -> Dict[str, Tuple[int, float, float, float, float, float, float, float]]:
    out = {}
    path = _config.calibration_file("_torsion_bands.tsv") or os.path.join(_HERE, "_torsion_bands.tsv")
    try:
        with open(path) as fh:
            for line in fh:
                if not line or line[0] == "#":
                    continue
                f = line.rstrip("\n").split("\t")
                if len(f) < 9 or f[0] == "bin":
                    continue
                try:
                    out[f[0]] = (int(f[1]), float(f[2]), float(f[3]), float(f[4]),
                                 float(f[5]), float(f[6]), float(f[7]), float(f[8]))
                except ValueError:
                    continue
    except OSError:
        pass
    return out


def _load_sigbands() -> Dict[str, Tuple[int, float, float, float, float, float, float, float]]:
    out = {}
    path = _config.calibration_file("_torsion_sigbands.tsv") or os.path.join(_HERE, "_torsion_sigbands.tsv")
    try:
        with open(path) as fh:
            for line in fh:
                if not line or line[0] == "#":
                    continue
                f = line.rstrip("\n").split("\t")
                if len(f) < 9 or f[0] == "sig":
                    continue
                try:
                    out[f[0]] = (int(f[1]), float(f[2]), float(f[3]), float(f[4]),
                                 float(f[5]), float(f[6]), float(f[7]), float(f[8]))
                except ValueError:
                    continue
    except OSError:
        pass
    return out


_L1 = _load_l1()
_BANDS = _load_bands()
_SIGBANDS = _load_sigbands()


def _pair_key(a: str, b: str) -> str:
    return f"{a}-{b}" if a <= b else f"{b}-{a}"


def _l1(a: str, b: str) -> float:
    """Pure-single reference length: the DATA-DERIVED p90 of that pair's own clean-crystal distribution,
    with the same covalent fallback the calibration scan used for a pair it had never seen."""
    k = _pair_key(a, b)
    v = _L1.get(k)
    if v is not None:
        return v
    return 0.98 * (_COV_R.get(a, 1.5) + _COV_R.get(b, 1.5))


def pi_thr(pair: str, s: float) -> float:
    """thr(s) = 90 / (1 + exp((s - s50)/w)) -- the continuous, group-free stand-in for _TYPE_THR."""
    s50, w = _PI_LAW.get(pair, _PI_LAW_POOLED)
    try:
        return 90.0 / (1.0 + math.exp((s - s50) / w))
    except OverflowError:
        return 0.0 if s > s50 else 90.0


def band(key: str) -> Optional[Tuple[int, float, float, float, float, float, float, float]]:
    """(n, p0.1, p1, p10, p50, p90, p99, p99.9) for a bin key, with a nearest-shortening backoff
    inside the SAME pair|ring|classes (the s axis is continuous, the neighbouring bin is the honest
    stand-in; the pair/ring/class axes are categorical and are never crossed)."""
    b = _BANDS.get(key)
    if b is not None and b[0] >= _BIN_N_MIN:
        return b
    parts = key.split("|")
    if len(parts) != 4:
        return None
    try:
        s0 = int(parts[2])
    except ValueError:
        return None
    for d in range(1, _S_BACKOFF + 1):
        for s in (s0 - d, s0 + d):
            if s < _S_LO or s > _S_HI:
                continue
            b = _BANDS.get(f"{parts[0]}|{parts[1]}|{s}|{parts[3]}")
            if b is not None and b[0] >= _BIN_N_MIN:
                return b
    return None


def sig_band(sig: Optional[str], s_bin: int):
    """SIGNATURE-level band (the sharp layer).  `sig` already encodes the pi-order neighbour ELEMENT
    on each end, which is precisely what separates two populations the coarse bin has to average:
    at the identical C-N acyclic bin with s 8-11% the O-bearing and the N-bearing signature have
    p99.9 = 32.5 and 54.8 -- a single number for both (the committed 48.4 / 86.1) is either 1.5x too
    wide for one or 2.4x too wide for the other.  Backs off from the exact shortening to the
    pooled-over-s row of the same signature."""
    if not sig:
        return None
    for k in (f"{sig}|{max(0, min(16, s_bin))}", f"{sig}|ALL"):
        b = _SIGBANDS.get(k)
        if b is not None and b[0] >= _BIN_N_MIN:
            return b
    return None


# =================================================================================================
# the measurement (a numpy transcription of the scan that produced the bands)
# =================================================================================================
class _Graph:
    """Adjacency + per-atom counts for ONE frame, in the exact convention of the band calibration:
    nbr  = every atom within 1.30*(r+r) (H and metals included) -> the coordination number that
           decides L / T / 3-coordinate;  hm = heavy (metals included);  ho = heavy NON-metal (the
           organic graph the torsion and the rings live on);  nH = hydrogen count."""

    def __init__(self, syms: List[str], P: np.ndarray):
        n = len(syms)
        self.syms = syms
        self.P = P
        r = np.array([_COV_R.get(s, 1.5) for s in syms])
        d = np.sqrt(((P[:, None, :] - P[None, :, :]) ** 2).sum(-1))
        np.fill_diagonal(d, 1e9)
        self.D = d
        adj = d <= _CUT_FRAC * (r[:, None] + r[None, :])
        self.nbr: List[List[int]] = [[] for _ in range(n)]
        self.hm: List[List[int]] = [[] for _ in range(n)]
        self.ho: List[List[int]] = [[] for _ in range(n)]
        self.nH = [0] * n
        ii, jj = np.where(adj)
        for i, j in zip(ii.tolist(), jj.tolist()):
            if i >= j:
                continue
            si, sj = syms[i], syms[j]
            self.nbr[i].append(j)
            self.nbr[j].append(i)
            if si in ("H", "D"):
                self.nH[j] += 1
            elif sj in ("H", "D"):
                self.nH[i] += 1
            else:
                self.hm[i].append(j)
                self.hm[j].append(i)
                if si not in _METALS and sj not in _METALS:
                    self.ho[i].append(j)
                    self.ho[j].append(i)

    def ring_size(self, b: int, c: int, use_metal: bool) -> int:
        """Smallest ring (atom count) through the bond b-c, or 0.  BFS on the organic graph
        (use_metal=False) or on the heavy graph including metals (use_metal=True -> metallacycle)."""
        adj = self.hm if use_metal else self.ho
        dist = {b: 0}
        queue = [b]
        head = 0
        while head < len(queue):
            u = queue[head]
            head += 1
            dep = dist[u]
            if dep >= _RING_DEPTH:
                continue
            for v in adj[u]:
                if u == b and v == c:
                    continue
                if v == c:
                    return dep + 2
                if v in dist:
                    continue
                dist[v] = dep + 1
                queue.append(v)
        return 0

    def pyramidality(self, i: int) -> float:
        """360 - (sum of the three neighbour angles) for a 3-coordinate centre.  0 = planar (sp2),
        ~31.6 = ideal tetrahedral.  -1 when the centre is not 3-coordinate."""
        nb = self.nbr[i]
        if len(nb) != 3:
            return -1.0
        tot = 0.0
        for a in range(3):
            for b in range(a + 1, 3):
                v1 = self.P[nb[a]] - self.P[i]
                v2 = self.P[nb[b]] - self.P[i]
                n1 = float(np.linalg.norm(v1))
                n2 = float(np.linalg.norm(v2))
                if n1 < 1e-6 or n2 < 1e-6:
                    return -1.0
                tot += math.degrees(math.acos(max(-1.0, min(1.0, float(np.dot(v1, v2)) / (n1 * n2)))))
        return 360.0 - tot

    def end_class(self, i: int) -> str:
        n = len(self.nbr[i])
        if n <= 2:
            return "L"
        if n >= 4:
            return "T"
        p = self.pyramidality(i)
        if p < 0:
            return "?"
        if p <= 10.0:
            return "P"
        if p <= 20.0:
            return "I"
        return "Y"


def _dev_median(g: _Graph, i: int, j: int) -> Tuple[Optional[float], int]:
    """median over substituent pairs X-i-j-Y of acos(|cos(dihedral)|) in [0,90], plus the pair count."""
    P = g.P
    b2 = P[j] - P[i]
    l2 = float(np.linalg.norm(b2))
    if l2 < 1e-6:
        return None, 0
    vals: List[float] = []
    for X in g.ho[i]:
        if X == j:
            continue
        b1 = P[i] - P[X]
        n1 = np.cross(b1, b2)
        a1 = float(np.linalg.norm(n1))
        if a1 < 1e-6 or a1 / (float(np.linalg.norm(b1)) * l2) < _SIN_MIN:
            continue
        for Y in g.ho[j]:
            if Y == i:
                continue
            b3 = P[Y] - P[j]
            n2 = np.cross(b2, b3)
            a2 = float(np.linalg.norm(n2))
            if a2 < 1e-6 or a2 / (float(np.linalg.norm(b3)) * l2) < _SIN_MIN:
                continue
            c = abs(float(np.dot(n1, n2)) / (a1 * a2))
            vals.append(math.degrees(math.acos(max(0.0, min(1.0, c)))))
    if not vals:
        return None, 0
    vals.sort()
    m = len(vals)
    med = vals[m // 2] if m % 2 else 0.5 * (vals[m // 2 - 1] + vals[m // 2])
    return med, m


def _order_code(g: _Graph, a: int, b: int) -> int:
    """Bond-order code read off the LENGTH alone (the calibration's own definition): shortening vs the
    data-derived pure single reference -- >=16% triple, >=8% double/aromatic, >=4% partial, else single.
    No SMILES, no valence model, works for any element pair."""
    sa, sb = g.syms[a], g.syms[b]
    l1 = _l1(sa, sb)
    sh = (l1 - float(g.D[a, b])) / l1 * 100.0
    return 4 if sh >= 16 else (3 if sh >= 8 else (2 if sh >= 4 else 1))


def _pi_neighbour(g: _Graph, c: int, exclude: int, elem: str) -> bool:
    """Does end `c` carry a pi-order (code 3/4) neighbour of element `elem` besides its partner?"""
    for v in g.hm[c]:
        if v == exclude or g.syms[v] in _METALS or g.syms[v] != elem:
            continue
        if _order_code(g, c, v) >= 3:
            return True
    return False


def _signature(g: _Graph, i: int, j: int, ring: str, in_ring: List[bool]) -> Optional[str]:
    """The LOCAL SIGNATURE of a bond -- element pair + sigma-partner count of each end + the ELEMENT
    of any pi-order neighbour each end carries + ring situation.  NOTHING here is a chemical group
    name; the four keys the shipped signature table happens to carry are what this signature CLUSTERS
    INTO over 332,607 clean crystal torsions.  None when no calibrated signature applies (then the coarse
    bin or the continuous law judges the bond)."""
    si, sj = g.syms[i], g.syms[j]
    ni, nj = len(g.nbr[i]), len(g.nbr[j])
    for a, b, na, nb in ((i, j, ni, nj), (j, i, nj, ni)):
        sa, sb = g.syms[a], g.syms[b]
        if sa == "C" and sb == "N" and na == 3 and nb == 3:
            if _pi_neighbour(g, a, b, "O"):
                return "C3(O~)-N3"
            if _pi_neighbour(g, a, b, "N"):
                return "C3(N~)-N3"
        if sa == "C" and sb == "O" and na == 3 and nb == 2 and _pi_neighbour(g, a, b, "O"):
            return "C3(O~)-O2"
    if si == "C" and sj == "C" and ring == "a" and ni == 3 and nj == 3 \
            and in_ring[i] and in_ring[j]:
        return "C3r-C3r|a"
    return None


def scan_bonds(syms: List[str], P: np.ndarray) -> List[Dict]:
    """Every judgeable bond of one frame as a primitive record.  No chemistry names anywhere."""
    if len(syms) < 4:
        return []
    g = _Graph(list(syms), np.asarray(P, float))
    n = len(syms)
    rsz: Dict[Tuple[int, int], int] = {}
    in_ring = [False] * n
    for i in range(n):
        for j in g.ho[i]:
            if j <= i:
                continue
            r = g.ring_size(i, j, False)
            rsz[(i, j)] = r
            if r > 0:
                in_ring[i] = in_ring[j] = True
    out: List[Dict] = []
    for i in range(n):
        si = syms[i]
        if si in ("H", "D") or si in _METALS:
            continue
        for j in g.ho[i]:
            if j <= i:
                continue
            if len(g.ho[i]) < 2 or len(g.ho[j]) < 2:
                continue
            dev, npair = _dev_median(g, i, j)
            if dev is None:
                continue
            sj = syms[j]
            L = float(g.D[i, j])
            pair = _pair_key(si, sj)
            s = (_l1(si, sj) - L) / _l1(si, sj) * 100.0
            if rsz.get((i, j), 0) > 0:
                ring = "r"
            else:
                ring = "m" if g.ring_size(i, j, True) > 0 else "a"
            ca, cb = g.end_class(i), g.end_class(j)
            cls = ca + cb if ca <= cb else cb + ca
            sb = max(_S_LO, min(_S_HI, int(s) if s >= 0 else -int(-s + 0.999999)))
            out.append({"i": i, "j": j, "pair": pair, "ring": ring, "s": s, "s_bin": sb,
                        "L": L, "dev": dev, "npairs": npair, "cls": cls,
                        "sig": _signature(g, i, j, ring, in_ring),
                        "where": f"{si}{i}-{sj}{j}",
                        "key": f"{pair}|{ring}|{sb}|{cls}"})
    return out


def band_quantile(dev: float, bd) -> float:
    """Where `dev` sits inside its own bin's CCDC distribution, in [0,1], linearly interpolated
    between the published quantiles (0 deg -> 0 and 90 deg -> 1 as the outer anchors).  On a clean
    crystal these are Uniform(0,1) BY CONSTRUCTION -- which is what makes the structure-level test
    below calibration-free."""
    xs = [0.0] + [bd[k] for k in range(1, 8)] + [90.0]
    qs = [0.0] + list(_BAND_Q) + [1.0]
    if dev <= xs[0]:
        return 0.0
    for k in range(1, len(xs)):
        if dev <= xs[k]:
            span = xs[k] - xs[k - 1]
            f = 0.0 if span <= 1e-9 else (dev - xs[k - 1]) / span
            return qs[k - 1] + f * (qs[k] - qs[k - 1])
    return 1.0


# =================================================================================================
# the verdict
# =================================================================================================
def judge_frame(syms, P) -> Dict:
    """Judge one frame against the CCDC band table.

    OVER side (per-bond outlier): dev beyond p99.9 of its own bin -- or, for a bin the table does not
    carry, beyond the continuous pi law when both ends are pi-capable, the bond is acyclic and no end
    is boron.  LOW side (structure-level): count the bonds below their bin's p10 and compare against
    the binomial null (10%); only when that z exceeds the armed threshold is the per-bond p10
    shortfall reported.  Returns the two severities in degrees plus the offending bond."""
    bonds = scan_bonds(list(syms), np.asarray(P, float))
    n_binned = k_lo = n_over = 0
    qsum = 0.0
    over_sev = 0.0
    over_rec = None
    lo_cands: List[Tuple[float, Dict]] = []
    n_law = 0
    for b in bonds:
        # SHARP layer first (the signature separates populations the coarse bin averages), coarse bin
        # second, continuous law last.  Every layer is the same object: a CCDC normal band.
        bd = sig_band(b.get("sig"), b["s_bin"])
        src = "sig"
        if bd is None:
            bd = band(b["key"])
            src = "band"
        if bd is not None:
            b["src"] = src
            b["p10"], b["p999"] = bd[3], bd[7]
            b["n_bin"] = bd[0]
            if bd[4] >= _FLAT_P50_MIN and bd[3] >= _FLAT_P10_MIN:
                n_binned += 1
                b["q"] = band_quantile(b["dev"], bd)
                qsum += b["q"]
                if b["dev"] < bd[3]:
                    k_lo += 1
                    lo_cands.append((bd[3] - b["dev"], b))
            exc = b["dev"] - bd[7] - _MARGIN_DEG
        elif (b["ring"] == "a" and b["cls"][0] in _PI_CLS and b["cls"][1] in _PI_CLS
              and not ({b["pair"].split("-")[0], b["pair"].split("-")[1]} & _NO_LAW_ELEMENTS)):
            thr = pi_thr(b["pair"], b["s"])
            b["src"] = "law"
            b["p999"] = thr
            n_law += 1
            exc = b["dev"] - thr - _MARGIN_DEG
        else:
            b["src"] = "none"
            continue
        if exc > 0.0:
            n_over += 1
        if exc > over_sev:
            over_sev = exc
            over_rec = b
    # STRUCTURE-LEVEL low-side test.  On a clean crystal the band quantiles of the informative bonds
    # are Uniform(0,1), so their mean is 0.5 with variance 1/(12n) -- z is calibration-free and the
    # null needs no fitting.  A build that flattens a whole propeller drives every one of those
    # quantiles toward 0 at once, which is the signal a per-bond outlier test cannot see.
    z = 0.0
    if n_binned >= _FLAT_N_MIN:
        z = (0.5 - qsum / n_binned) * math.sqrt(12.0 * n_binned)
    flat_sev = 0.0
    flat_rec = None
    if z > _FLAT_Z_ARM and lo_cands:
        lo_cands.sort(key=lambda t: -t[0])
        flat_sev, flat_rec = lo_cands[0]
    worst = over_rec if over_sev >= flat_sev else flat_rec
    return {"n_bonds": len(bonds), "n_binned": n_binned, "n_law": n_law,
            "n_below_p10": k_lo, "flat_z": round(z, 2),
            "n_flagged": n_over + (k_lo if flat_sev > 0.0 else 0),
            "over_sev": round(over_sev, 2), "flat_sev": round(flat_sev, 2),
            "sev": round(max(over_sev, flat_sev), 2),
            "worst": ({"where": worst["where"], "key": worst["key"], "src": worst["src"],
                       "dev": round(worst["dev"], 1), "s": round(worst["s"], 2),
                       "band_hi": round(worst.get("p999", 0.0), 1),
                       "band_lo": round(worst.get("p10", 0.0), 1),
                       "direction": "over-twisted" if worst is over_rec else "over-planar"}
                      if worst is not None else None),
            "bonds": bonds}


def anoms_frame(syms, P) -> List[Dict]:
    """Weddell-style anomaly list for inspect()."""
    v = judge_frame(syms, P)
    w = v["worst"]
    if w is None or v["sev"] <= 0.0:
        return []
    if w["direction"] == "over-twisted":
        detail = (f"{w['where']} ({w['key']}) torsion {w['dev']:.0f}deg is {v['over_sev']:.0f}deg past "
                  f"the CCDC p99.9 of {w['band_hi']:.0f}deg for its own bond situation "
                  f"(shortening {w['s']:.1f}%, source {w['src']})")
    else:
        detail = (f"{w['where']} ({w['key']}) torsion {w['dev']:.0f}deg sits {v['flat_sev']:.0f}deg below "
                  f"the CCDC p10 of {w['band_lo']:.0f}deg -- and {v['n_below_p10']} of {v['n_binned']} "
                  f"bonds in this structure are below their own p10 (z {v['flat_z']:.1f}, 10% expected): "
                  f"a systematically FLATTENED build, not a single outlier")
    return [{"type": "torsion-band", "where": w["where"], "severity": round(v["sev"] / 10.0, 2),
             "detail": detail, "delta": v["sev"], "pair": [w["where"]]}]


_KEYS_EMPTY = {
    "band_torsion_worst_sev": 0.0,
    "band_torsion_worst_signed": None,
    "band_torsion_worst_where": None,
    "band_torsion_worst_type": None,
    "band_torsion_n_flagged": 0,
}


def manifold_band_torsion(frames) -> Dict:
    """validate()-row verdict over a build manifold: the per-frame WORST severity (frame-0-visible)."""
    worst = dict(_KEYS_EMPTY)
    for syms, P in frames:
        try:
            v = judge_frame(syms, P)
        except Exception:
            continue
        if v["sev"] > worst["band_torsion_worst_sev"]:
            w = v["worst"] or {}
            worst = {"band_torsion_worst_sev": v["sev"],
                     "band_torsion_worst_signed": (v["sev"] if w.get("direction") == "over-twisted"
                                                   else -v["sev"]),
                     "band_torsion_worst_where": w.get("where"),
                     "band_torsion_worst_type": w.get("key"),
                     "band_torsion_n_flagged": v["n_flagged"]}
    return worst


# =================================================================================================
# CLI -- measurement, silent-proof and calibration (offline; no loop.py involvement)
# =================================================================================================
def _frames(path: Path):
    from delfin.weddell.detectors.find_triangle_h import parse_multiframe_xyz
    for _hdr, atoms in parse_multiframe_xyz(path):
        yield ([a[0] for a in atoms],
               np.array([[a[1], a[2], a[3]] for a in atoms], float))


def _frame0(path: Path):
    for f in _frames(path):
        return f
    return None, None


def _pick(d: Path, sample: int, seed: int) -> List[Path]:
    files = sorted(f for f in d.glob("*.xyz") if f.stat().st_size > 0)
    if sample and sample < len(files):
        files = random.Random(seed).sample(files, sample)
        files.sort()
    return files


def main() -> int:
    ap = argparse.ArgumentParser(description="universal CCDC torsion band (group-free)")
    ap.add_argument("target", help="an .xyz frame, or a directory with --silent-batch/--zcal")
    ap.add_argument("--scan", action="store_true", help="dump every measured bond primitive")
    ap.add_argument("--silent-batch", action="store_true",
                    help="false-fire proof: judge each clean crystal in <dir> as if it were a build")
    ap.add_argument("--zcal", action="store_true",
                    help="distribution of the low-side binomial z over a clean-CCDC dir")
    ap.add_argument("--refcodes", default=None, help="file with refcodes to restrict a batch to")
    ap.add_argument("--sample", type=int, default=300)
    ap.add_argument("--seed", type=int, default=0)
    args = ap.parse_args()

    if args.silent_batch or args.zcal:
        d = Path(args.target)
        files = _pick(d, 0 if args.refcodes else args.sample, args.seed)
        if args.refcodes:
            want = {ln.strip() for ln in open(args.refcodes) if ln.strip()}
            files = [f for f in files if f.stem in want]
            if args.sample and args.sample < len(files):
                files = random.Random(args.seed).sample(files, args.sample)
                files.sort()
        n = fire_over = fire_flat = 0
        zs: List[float] = []
        sevs: List[float] = []
        worst: List[Tuple[float, str, str]] = []
        for f in files:
            syms, P = _frame0(f)
            if syms is None or len(syms) < 4:
                continue
            try:
                v = judge_frame(syms, P)
            except Exception:
                continue
            n += 1
            zs.append(v["flat_z"])
            sevs.append(v["sev"])
            if v["over_sev"] > 0:
                fire_over += 1
            if v["flat_sev"] > 0:
                fire_flat += 1
            if v["sev"] > 0 and v["worst"]:
                worst.append((v["sev"], f.stem, f"{v['worst']['where']} {v['worst']['key']} "
                                                f"{v['worst']['direction']}"))
        zs.sort()
        sevs.sort()

        def q(v, p):
            return v[min(len(v) - 1, int(p * len(v)))] if v else float("nan")
        if args.zcal:
            print(f"n_crystals={n}  flat_z  p50={q(zs,.50):.2f} p90={q(zs,.90):.2f} "
                  f"p99={q(zs,.99):.2f} p99.9={q(zs,.999):.2f} max={zs[-1] if zs else float('nan'):.2f}")
            for cut in (2.0, 2.5, 3.0, 3.5, 4.0, 5.0, 6.0):
                k = sum(1 for z in zs if z > cut)
                print(f"  z>{cut:<4} : {k:5d} / {n}  = {k/max(1,n):.4f}")
            return 0
        print(f"n_crystals={n}  FIRE_any={sum(1 for s in sevs if s>0)} "
              f"({sum(1 for s in sevs if s>0)/max(1,n):.4f})  over={fire_over} "
              f"({fire_over/max(1,n):.4f})  flat={fire_flat} ({fire_flat/max(1,n):.4f})")
        print(f"  sev p50={q(sevs,.50):.2f} p90={q(sevs,.90):.2f} p99={q(sevs,.99):.2f} "
              f"max={sevs[-1] if sevs else 0:.2f}")
        worst.sort(reverse=True)
        for s, rc, w in worst[:12]:
            print(f"  FIRE {rc:10s} sev {s:6.1f}  {w}")
        return 0

    syms, P = _frame0(Path(args.target))
    if syms is None:
        print("no frame")
        return 1
    v = judge_frame(syms, P)
    if args.scan:
        for b in v["bonds"]:
            print(f"{b['where']:14s} {b['key']:22s} L={b['L']:.3f} s={b['s']:6.2f} "
                  f"dev={b['dev']:6.2f} src={b.get('src','-'):5s} "
                  f"hi={b.get('p999', float('nan')):6.1f} lo={b.get('p10', float('nan')):6.1f}")
    v.pop("bonds")
    print(json.dumps(v, indent=2))
    return 0


if __name__ == "__main__":
    sys.exit(main())
