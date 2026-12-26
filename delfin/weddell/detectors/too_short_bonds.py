#!/usr/bin/env python
"""TOO-SHORT (sub-bond-order) BOND detector — the negative extreme of the bond term.

Universal, geometry-only, reference-free, license-clean.  No SMILES / refcode / atom-index
hardcodes: the flag is driven purely by the element pair + the measured clean-crystal floor.

WHY THIS EXISTS (the hole it closes)
------------------------------------
The Weddell core bond term (whole_system_anomaly.py:156-196) is bond-ORDER-UNAWARE and, to
allow legitimately short MULTIPLE bonds (C#C 1.20, C#N 1.16, C=O 1.20), it only flags a
COLLAPSE below 0.72 x the SINGLE-bond covalent-sum ideal.  For C-N that floor is
0.72*(0.76+0.71)=1.06 A -- so a FORMAL single/aromatic/amide bond CRUSHED to a sub-triple
length (amide C-N 1.10, aromatic C-C 1.15, ester C-O 1.05) sails through: it is shorter than
ANY real C-N bond (a nitrile triple is ~1.14) yet still above the 0.72-single floor.  The core
was near-blind to this "impossibly short bond" defect.

WHAT IT DOES
------------
Build a per-element-pair ABSOLUTE MINIMUM floor = the SHORTEST REAL bond length that pair ever
takes in clean crystals (the triple-bond length where a triple is possible, else the double,
else the short single).  Operationally this is the ~p0.1 percentile of the clean-crystal bonded
distance distribution for that pair: 99.9% of real bonds are LONGER, so a bond below it lies in
the defective ~0.1% tail (a genuinely crushed bond OR the rare defective XRD the eye must ALSO
see).  Flag any heavy-heavy (both non-H, both non-metal) bond shorter than its pair's floor.

  * The floor is a HARD PHYSICAL MINIMUM, not a soft ideal: it is set BELOW the shortest real
    multiple bond, so real triples/doubles/aromatics pass silently and only sub-physical
    crushes fire.  This is the opposite calibration philosophy from an "ideal length" band.
  * Metals are EXCLUDED (either atom a metal): dative + metal-multiple bonds (Re=O 1.66,
    W#N 1.75, uranyl U=O 1.75) are legitimately short and are judged by the core's metal-aware
    M-D term -- the generic covalent floor would false-flag them.  Metalloids (B/Si/Ga/Ge/As/
    Se/In/Sn/Sb/Te/Tl/Pb/Bi) form directional covalent bonds and ARE included (measured floors).
  * UNIVERSAL: pairs with enough clean statistics get a MEASURED p0.1 floor (baked table below);
    every other pair (whole periodic table) gets a covalent-radii fallback floor
    k * (r_i + r_j), with k calibrated so it sits below the shortest real bond of the measured
    pairs (conservative -> a fallback pair never false-flags a real multiple bond).

CALIBRATION
-----------
_FLOORS is the p0.1 of the bonded heavy-heavy distance distribution per element pair, measured
over a large random sample of the clean-CCDC ground-truth set
(the private clean crystal corpus).  _FALLBACK_K is the calibrated covalent-radii multiplier
for unmeasured pairs.  Re-derivable with the __main__ '--calibrate <dir>' mode.
"""
from __future__ import annotations

import argparse
import os
import json
import math
import random
import sys
from pathlib import Path
from typing import Dict, List, Optional, Tuple

from delfin.weddell.detectors.find_triangle_h import parse_multiframe_xyz  # noqa: E402  (shared universal XYZ parser)
from delfin.crystaltables import table  # noqa: E402  (the register: crystal-derived constants, swappable)


# --- covalent radii (Cordero-ish), whole periodic table so the fallback covers EVERY pair -----
_COV_R = {
    "H": 0.31, "Li": 1.28, "Be": 0.96, "B": 0.84, "C": 0.76, "N": 0.71,
    "O": 0.66, "F": 0.57, "Na": 1.66, "Mg": 1.41, "Al": 1.21, "Si": 1.11,
    "P": 1.07, "S": 1.05, "Cl": 1.02, "K": 2.03, "Ca": 1.76, "Sc": 1.70,
    "Ti": 1.60, "V": 1.53, "Cr": 1.39, "Mn": 1.39, "Fe": 1.32, "Co": 1.26,
    "Ni": 1.24, "Cu": 1.32, "Zn": 1.22, "Ga": 1.22, "Ge": 1.20, "As": 1.19,
    "Se": 1.20, "Br": 1.20, "Rb": 2.20, "Sr": 1.95, "Y": 1.90, "Zr": 1.75,
    "Nb": 1.64, "Mo": 1.54, "Tc": 1.47, "Ru": 1.46, "Rh": 1.42, "Pd": 1.39,
    "Ag": 1.45, "Cd": 1.44, "In": 1.42, "Sn": 1.39, "Sb": 1.39, "Te": 1.38,
    "I": 1.39, "Cs": 2.44, "Ba": 2.15, "La": 2.07, "Ce": 2.04, "Pr": 2.03,
    "Nd": 2.01, "Sm": 1.98, "Eu": 1.98, "Gd": 1.96, "Tb": 1.94, "Dy": 1.92,
    "Ho": 1.92, "Er": 1.89, "Tm": 1.90, "Yb": 1.87, "Lu": 1.87, "Hf": 1.75,
    "Ta": 1.70, "W": 1.62, "Re": 1.51, "Os": 1.44, "Ir": 1.41, "Pt": 1.36,
    "Au": 1.36, "Hg": 1.32, "Tl": 1.45, "Pb": 1.46, "Bi": 1.48, "Th": 2.06,
    "U": 1.96,
}

# metals EXCLUDED from the covalent floor (dative / multiple M-L bonds judged elsewhere).
# Mirrors whole_system_anomaly._is_metal (s-block + Al + d-block + f-block).  Post-transition
# metalloids (Ga/Ge/As/Se/In/Sn/Sb/Te/Tl/Pb/Bi) are NOT here -- they form real covalent bonds.
_METALS = frozenset((
    "Li Na K Rb Cs Fr Be Mg Ca Sr Ba Ra Al "
    "Sc Ti V Cr Mn Fe Co Ni Cu Zn Y Zr Nb Mo Tc Ru Rh Pd Ag Cd "
    "Hf Ta W Re Os Ir Pt Au Hg Rf Db Sg Bh Hs "
    "La Ce Pr Nd Pm Sm Eu Gd Tb Dy Ho Er Tm Yb Lu "
    "Ac Th Pa U Np Pu Am Cm Bk Cf Es Fm Md No Lr"
).split())


# ---- CALIBRATED per-pair p0.1 floors (Angstrom) ------------------------------------------------
# floor = 0.1th percentile of bonded heavy-heavy distances measured over 40,000 random clean
# CCDC structures (the shortest REAL bond that pair takes; 99.9% of clean bonds are longer, so a
# bond below the floor lies in the defective ~0.1% tail).  The `min` in each comment is the
# absolute shortest seen -- often a defective XRD (C-N 0.790, C-O 0.725, C-Cl 0.701) that p0.1
# correctly excludes.  Only pairs with >= _MIN_N clean observations are baked; everything else
# uses the covalent-radii fallback.  Re-derive: `python too_short_bonds.py <clean_dir> --calibrate`.
#
# NOTE on p0.1 vs the multiple-bond shoulder: for MOST pairs p0.1 sits BELOW the shortest real
# bond because a wide defective low tail (C-N min 0.790, C-O min 0.725, C-Cl min 0.701) separates
# the defects from the real population -> p0.1 is the right floor.  But for a few pairs the LEGIT
# shortest bond is a well-populated MULTIPLE bond whose low edge sits AT/above p0.1 (alkyne C#C
# 1.18-1.20, phosphaalkyne/phosphaalkene C~P 1.54-1.66, diboryne/B=B 1.50-1.57, P=Se 2.09, ...).
# For THOSE, using p0.1 would false-flag the real multiple bond, so the floor is lowered to just
# BELOW that population (marked "MB-lowered", justified by the clean low-tail histogram + the known
# shortest real multiple-bond length).  This lowering only REDUCES flags -> never adds a false neg
# elsewhere.  Re-derive: `python too_short_bonds.py <clean_dir> --calibrate`.
_FLOORS: Dict[Tuple[str, str], float] = table("too_short_bonds._FLOORS", pair_keys="sorted", default={
    ("C", "C"): 1.160,   # MB-lowered from p0.1=1.203 (n=1058508): alkyne C#C reaches 1.18 -> floor below it
    ("C", "N"): 1.103,   # n=248770   (min 0.790, p1 1.136, p50 1.357)  nitrile 1.14 passes, amide 1.10 flags
    ("C", "O"): 1.058,   # n=125985   (min 0.725, p1 1.116, p50 1.266)  C=O 1.20 / C#O 1.13 pass, ester 1.05 flags
    ("C", "P"): 1.520,   # MB-lowered from p0.1=1.658 (n=48986): phosphaalkyne HC#P 1.54 -> floor below it
    ("C", "S"): 1.480,   # MB-lowered from p0.1=1.552 (n=23429): short C=S reaches ~1.49 -> floor below it
    ("C", "F"): 1.135,   # n=21096    (min 1.010, p1 1.209, p50 1.337)  (min 1.01 = defective XRD in clean set)
    ("C", "Si"): 1.731,  # n=16725    (min 1.561, p1 1.806, p50 1.870)
    ("N", "N"): 1.090,   # MB-lowered from p0.1=1.110 (n=16031): diazonium N#N wall 1.10 -> floor just below
    ("N", "O"): 1.036,   # n=12084    (min 0.827, p1 1.142, p50 1.246)  nitrosonium N#O 1.06 passes
    ("B", "B"): 1.490,   # MB-lowered from p0.1=1.607 (n=11193): diboryne/B=B reaches 1.50 -> floor below it
    ("O", "P"): 1.409,   # n=5651     (min 1.362, p1 1.460, p50 1.539)
    ("B", "C"): 1.418,   # n=5320     (min 1.362, p1 1.505, p50 1.696)
    ("O", "S"): 1.305,   # n=4691     (min 1.177, p1 1.385, p50 1.445)
    ("C", "Cl"): 1.380,  # n=3467     (min 0.701, p1 1.669, p50 1.737)  (min 0.70 = defective XRD in clean set)
    ("B", "N"): 1.360,   # n=2844     (min 1.316, p1 1.397, p50 1.543)
    ("N", "P"): 1.515,   # n=2394     (min 1.471, p1 1.542, p50 1.645)
    ("N", "Si"): 1.500,  # narrow (min 1.524): floor below the N-Si / silaimine Si=N cluster
    ("Br", "C"): 1.760,  # narrow (min 1.777): floor below the shortest real C-Br (acyl/vinyl)
    ("O", "Si"): 1.490,  # narrow (min 1.506): floor below the shortest real Si-O (silanone edge)
    ("As", "C"): 1.660,  # narrow (min 1.679): floor below the As=C / shortest As-C cluster
    ("C", "Se"): 1.690,  # MB-lowered from p0.1=1.724 (n=997): C=Se cluster at 1.72 -> floor below it
    ("Cl", "O"): 1.281,  # n=990      (min 1.244, p1 1.334, p50 1.426)
    ("P", "S"): 1.880,   # n=871      (min 1.846, p1 1.916, p50 2.005)
    ("P", "P"): 2.006,   # n=840      (min 2.006, p1 2.069, p50 2.227)  narrow: floor = min (P=P 2.03)
    ("N", "S"): 1.445,   # n=798      (min 1.384, p1 1.479, p50 1.613)
    ("B", "O"): 1.310,   # narrow (min 1.325): floor just below the B-O cluster
    ("C", "Sn"): 2.050,  # narrow (min 2.070): floor just below the C-Sn cluster
    ("C", "Sb"): 2.038,  # n=381      (min 2.003, p1 2.096, p50 2.138)
    ("C", "I"): 1.970,   # narrow (min 1.990): floor just below the C-I cluster
    ("B", "F"): 1.151,   # n=311      (min 1.089, p1 1.291, p50 1.381)
    ("C", "Ge"): 1.808,  # n=295      (min 1.783, p1 1.882, p50 1.969)
    ("Si", "Si"): 2.230,  # MB-lowered from p0.1=2.269 (n=284): Si-Si cluster at 2.26 -> floor below it
    ("S", "S"): 1.930,   # narrow (min 1.950): floor just below the S-S cluster (S=S ~1.95)
    ("P", "Se"): 2.050,  # MB-lowered from p0.1=2.091 (n=238): P=Se cluster at 2.09 -> floor below it
    ("C", "Te"): 1.987,  # narrow (min 1.987): floor = min (C-Te cluster)
}, source="CSD-legacy", what="per-pair p0.1 bond floors, MB-lowered where the multiple bond reaches the tail (too_short_bonds --calibrate)")

# covalent-radii fallback for every UNMEASURED pair: floor = _FALLBACK_K * (r_i + r_j).  0.72 sits
# BELOW the lowest measured p0.1/covsum ratio (C-O 0.745, C-N 0.750, N-O 0.756 -- the triple-bond
# formers), so a fallback pair can never false-flag a real multiple bond.
_FALLBACK_K = table("too_short_bonds._FALLBACK_K", default=0.72, source="CSD-legacy",
                    what="covalent-radii multiplier for unmeasured pairs (too_short_bonds --calibrate)")

# a hard absolute floor: no two DISTINCT heavy nuclei sit closer than this in any real bond; below
# it the pair is physically impossible (already caught by severe_atom_overlap, but keeps the
# fallback sane for exotic radii).
_ABS_FLOOR = 0.85

_MIN_N = 200  # min clean observations for a baked measured floor
# 17.09.2026: floors from the 5733 PAIRED crystals (own corpus), clean minimum (collapse line
# excluded) capped by p0.1, minus 0.005 -- the p0.1 floors sat 1-2 % above real alkyne / nitrile /
# P=S bonds (31 of 4365 metal and 11 of 1368 organic crystals flagged).  Dark switch, default 0.
_MINFLOOR = os.environ.get("DELFIN_EYE_TOO_SHORT_MINFLOOR", "0") == "1"
_FLOORS_OLDMIN: Dict[Tuple[str, str], float] = table("too_short_bonds._FLOORS_OLDMIN", pair_keys="sorted", default={   # 17.09.2026: "min" of the ORIGINAL calibration x 0.99, for pairs the paired set lacks
    ("C", "N"): 0.7821,
    ("C", "O"): 0.7177,
    ("C", "F"): 0.9999,
    ("C", "Si"): 1.5454,
    ("N", "O"): 0.8187,
    ("O", "P"): 1.3484,
    ("B", "C"): 1.3484,
    ("O", "S"): 1.1652,
    ("C", "Cl"): 0.6940,
    ("B", "N"): 1.3028,
    ("N", "P"): 1.4563,
    ("N", "Si"): 1.5088,
    ("Br", "C"): 1.7592,
    ("O", "Si"): 1.4909,
    ("As", "C"): 1.6622,
    ("Cl", "O"): 1.2316,
    ("P", "S"): 1.8275,
    ("P", "P"): 1.9859,
    ("N", "S"): 1.3702,
    ("B", "O"): 1.3117,
    ("C", "Sn"): 2.0493,
    ("C", "Sb"): 1.9830,
    ("C", "I"): 1.9701,
    ("B", "F"): 1.0781,
    ("C", "Ge"): 1.7652,
    ("S", "S"): 1.9305,
    ("C", "Te"): 1.9671,
}, source="CSD-legacy", what="original-calibration min x 0.99 floors, dark switch DELFIN_EYE_TOO_SHORT_MINFLOOR=1")
_FLOORS_MIN: Dict[Tuple[str, str], float] = table("too_short_bonds._FLOORS_MIN", pair_keys="sorted", default={   # 17.09.2026, 5733 gepaarte Kristalle, min_clean x 0.99
    ("As", "C"): 1.7929,  # n=2767 (min 1.694, min_clean 1.811, p0.1 1.811, p50 1.941)
    ("B", "B"): 1.6285,  # n=4707 (min 1.565, min_clean 1.645, p0.1 1.653, p50 1.776)
    ("B", "C"): 1.4919,  # n=2233 (min 1.507, min_clean 1.507, p0.1 1.513, p50 1.709)
    ("B", "N"): 1.3801,  # n=766 (min 1.394, min_clean 1.394, p0.1 1.395, p50 1.544)
    ("B", "O"): 1.3226,  # n=398 (min 1.320, min_clean 1.336, p0.1 1.327, p50 1.436)
    ("Br", "C"): 1.7078,  # n=1711 (min 1.725, min_clean 1.725, p0.1 1.740, p50 1.893)
    ("C", "C"): 1.1048,  # n=140870 (min 1.116, min_clean 1.116, p0.1 1.208, p50 1.393)
    ("C", "Cl"): 1.6216,  # n=495 (min 1.638, min_clean 1.638, p0.1 1.646, p50 1.739)
    ("C", "F"): 1.1583,  # n=2419 (min 1.013, min_clean 1.170, p0.1 1.129, p50 1.341)
    ("C", "N"): 1.0563,  # n=31375 (min 1.067, min_clean 1.067, p0.1 1.113, p50 1.357)
    ("C", "O"): 1.0256,  # n=10319 (min 1.036, min_clean 1.036, p0.1 1.078, p50 1.335)
    ("C", "P"): 1.6196,  # n=3551 (min 1.558, min_clean 1.636, p0.1 1.613, p50 1.826)
    ("C", "S"): 1.3543,  # n=2290 (min 1.368, min_clean 1.368, p0.1 1.394, p50 1.747)
    ("C", "Sb"): 2.0394,  # n=1028 (min 1.988, min_clean 2.060, p0.1 2.047, p50 2.135)
    ("C", "Se"): 1.7028,  # n=2238 (min 1.692, min_clean 1.720, p0.1 1.728, p50 1.918)
    ("C", "Si"): 1.7087,  # n=2748 (min 1.707, min_clean 1.726, p0.1 1.740, p50 1.870)
    ("C", "Te"): 2.0463,  # n=521 (min 1.953, min_clean 2.067, p0.1 1.971, p50 2.136)
    ("N", "N"): 1.0949,  # n=2238 (min 1.106, min_clean 1.106, p0.1 1.118, p50 1.361)
    ("N", "O"): 1.0791,  # n=1534 (min 1.001, min_clean 1.090, p0.1 1.046, p50 1.233)
    ("N", "P"): 1.4880,  # n=266 (min 1.503, min_clean 1.503, p0.1 1.503, p50 1.643)
    ("N", "Si"): 1.6454,  # n=297 (min 1.591, min_clean 1.662, p0.1 1.591, p50 1.747)
    ("O", "P"): 1.4266,  # n=251 (min 1.441, min_clean 1.441, p0.1 1.442, p50 1.569)
    ("O", "S"): 1.3682,  # n=674 (min 1.343, min_clean 1.382, p0.1 1.369, p50 1.436)
    ("O", "Si"): 1.5820,  # n=202 (min 1.576, min_clean 1.598, p0.1 1.580, p50 1.642)
    ("Si", "Si"): 2.1354,  # n=249 (min 2.062, min_clean 2.157, p0.1 2.086, p50 2.358)
}, source="CSD-legacy", what="5733-paired-crystal min_clean floors, dark switch DELFIN_EYE_TOO_SHORT_MINFLOOR=1")

# WEDDELL_COD_RECAL (family "bond"): the three floor tables measured with the same rules on the COD
# (slots cod_recal.too_short_floors_min / too_short_floors_oldmin / too_short_floors), merged into the
# ones above: a pair the table lacks (thin, keep) keeps its floor, a pair with no floor falls through as
# before; and the effective floor of a pair (floor_for) is never higher than the one of the tables above
# (hard check: never tighter).
_FLOORS_MIN_BUILTIN, _FLOORS_OLDMIN_BUILTIN, _FLOORS_BUILTIN = _FLOORS_MIN, _FLOORS_OLDMIN, _FLOORS
from delfin.weddell.detectors import _cod_recal as _CR  # noqa: E402
_m = _CR.recal_dict("too_short_floors_min", "bond", _FLOORS_MIN, pairs=True)
_o = _CR.recal_dict("too_short_floors_oldmin", "bond", _FLOORS_OLDMIN, pairs=True)
_f = _CR.recal_dict("too_short_floors", "bond", _FLOORS, pairs=True)
_RECAL_FLOORS = any(t is not None for t in (_m, _o, _f))
_FLOORS_MIN, _FLOORS_OLDMIN, _FLOORS = _m or _FLOORS_MIN, _o or _FLOORS_OLDMIN, _f or _FLOORS


def _dist(a, b) -> float:
    return math.sqrt((a[1] - b[1]) ** 2 + (a[2] - b[2]) ** 2 + (a[3] - b[3]) ** 2)


def _pair(e1: str, e2: str) -> Tuple[str, str]:
    return (e1, e2) if e1 <= e2 else (e2, e1)


def _floor_chain(key, e1, e2, fmin, foldmin, floors) -> Optional[float]:
    if _MINFLOOR and key in fmin:
        return fmin[key]
    if _MINFLOOR and key in foldmin:
        return foldmin[key]
    if key in floors:
        return floors[key]
    ra, rb = _COV_R.get(e1), _COV_R.get(e2)
    if ra is None or rb is None:
        return None
    return max(_ABS_FLOOR, _FALLBACK_K * (ra + rb))


def floor_for(e1: str, e2: str) -> Optional[float]:
    """Absolute minimum bond length for this element pair (Angstrom), or None if either is a
    metal (excluded).  Measured p0.1 where available, else covalent-radii fallback."""
    if e1 in _METALS or e2 in _METALS or e1 == "H" or e2 == "H":
        return None
    key = _pair(e1, e2)
    v = _floor_chain(key, e1, e2, _FLOORS_MIN, _FLOORS_OLDMIN, _FLOORS)
    if _RECAL_FLOORS:
        b = _floor_chain(key, e1, e2, _FLOORS_MIN_BUILTIN, _FLOORS_OLDMIN_BUILTIN, _FLOORS_BUILTIN)
        if b is None or v is None or b < v:     # no built-in chain (no covalent radius): no floor, as off
            v = b
    return v


def analyze_too_short(atoms: List[Tuple[str, float, float, float]],
                      bond_cut_frac: float = 1.30) -> Dict:
    """Flag every heavy-heavy (non-H, non-metal) bond shorter than its pair's absolute floor.

    A "bond" is a heavy-heavy pair within bond_cut_frac*(r_i+r_j).  A too-short bond is ALWAYS
    within that cutoff (it is short, not long) AND far below any 1-3 geminal separation (~2.4 A),
    so this term is naturally immune to the 1-3 false-bond problem that plagues the long side."""
    n = len(atoms)
    flags: List[Dict] = []
    n_bonds = 0
    for i in range(n):
        ei = atoms[i][0]
        if ei == "H" or ei in _METALS:
            continue
        ri = _COV_R.get(ei)
        if ri is None:
            continue
        for j in range(i + 1, n):
            ej = atoms[j][0]
            if ej == "H" or ej in _METALS:
                continue
            rj = _COV_R.get(ej)
            if rj is None:
                continue
            d = _dist(atoms[i], atoms[j])
            if d > bond_cut_frac * (ri + rj) or d < 1e-6:
                continue                       # not bonded (too far) / degenerate
            n_bonds += 1
            fl = floor_for(ei, ej)
            if fl is None:
                continue
            if d < fl:
                # severity: how far below the physical floor (fraction), steep so a hard crush
                # dominates.  0 at the floor, grows as the bond crushes further.
                frac = (fl - d) / fl
                flags.append({
                    "atoms": [i, j],
                    "pair": f"{ei}-{ej}",
                    "d": round(d, 3),
                    "floor": round(fl, 3),
                    "measured": _pair(ei, ej) in _FLOORS,
                    "below_frac": round(frac, 3),
                    "severity": round(1.0 + frac / 0.10, 3),
                })
    return {"too_short": flags, "n_bonds": n_bonds, "n_too_short": len(flags)}


# =================================================================================================
# calibration (offline; CCDC used ONLY to bake the floors -- the runtime detector is reference-free)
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


def calibrate(clean_dir: Path, sample: int, seed: int, bond_cut_frac: float = 1.30) -> Dict:
    """Scan a clean-crystal directory; collect bonded heavy-heavy distances per element pair;
    return per-pair low percentiles + a suggested fallback k.  Read-only, deterministic."""
    files = [f for f in clean_dir.glob("*.xyz") if f.stat().st_size > 0]
    files.sort()
    if sample and sample < len(files):
        files = random.Random(seed).sample(files, sample)
    dists: Dict[Tuple[str, str], List[float]] = {}
    n_files = 0
    for f in files:
        for _hdr, atoms in parse_multiframe_xyz(f):
            n_files += 1
            m = len(atoms)
            for i in range(m):
                ei = atoms[i][0]
                if ei == "H" or ei in _METALS:
                    continue
                ri = _COV_R.get(ei)
                if ri is None:
                    continue
                for j in range(i + 1, m):
                    ej = atoms[j][0]
                    if ej == "H" or ej in _METALS:
                        continue
                    rj = _COV_R.get(ej)
                    if rj is None:
                        continue
                    d = _dist(atoms[i], atoms[j])
                    if _FALLBACK_K * (ri + rj) <= d <= bond_cut_frac * (ri + rj):   # 17.09.: below the collapse line = defective XRD, not a bond
                        dists.setdefault(_pair(ei, ej), []).append(d)
            break  # frame 0 only (clean crystals are single-frame; keeps stats one-per-structure)
    out: Dict[str, Dict] = {}
    fallback_ratios: List[float] = []
    for key, vals in dists.items():
        vals.sort()
        rec = {
            "n": len(vals),
            "min": round(vals[0], 4),
            "p0_1": round(_percentile(vals, 0.1), 4),
            "p0_5": round(_percentile(vals, 0.5), 4),
            "p1": round(_percentile(vals, 1.0), 4),
            "p50": round(_percentile(vals, 50.0), 4),
        }
        # clean minimum: the shortest value that is not ALONE -- at least three observations within
        # 0.02 A above it (a real bond type has neighbours; a defective XRD bond sits by itself).
        _mc = vals[0]
        for _k in range(len(vals) - 2):
            if vals[_k + 2] - vals[_k] <= 0.02:
                _mc = vals[_k]
                break
        rec["min_clean"] = round(_mc, 4)
        out["-".join(key)] = rec
        if len(vals) >= _MIN_N:
            covsum = _COV_R[key[0]] + _COV_R[key[1]]
            fallback_ratios.append(rec["p0_1"] / covsum)
    fallback_ratios.sort()
    # conservative fallback k = the 2nd-percentile of measured (p0.1 / covsum) ratios: below almost
    # every measured pair's shortest real bond -> a fallback pair floor will not exceed a real bond.
    k_suggest = round(_percentile(fallback_ratios, 2.0), 4) if fallback_ratios else 0.70
    return {"n_frames": n_files, "n_pairs": len(out), "fallback_k_suggest": k_suggest,
            "pairs": out}


def _emit_floor_table(cal: Dict) -> str:
    """Render the baked _FLOORS python literal from a calibration result (>= _MIN_N pairs)."""
    lines = ["_FLOORS_MIN = {"]
    for name in sorted(cal["pairs"]):
        rec = cal["pairs"][name]
        if rec["n"] < _MIN_N:
            continue
        a, b = name.split("-")
        lines.append(f'    ("{a}", "{b}"): {rec.get("min_clean", rec["min"]) * 0.99:.4f},  # n={rec["n"]} '
                     f'(min {rec["min"]:.3f}, min_clean {rec.get("min_clean", rec["min"]):.3f}, p0.1 {rec["p0_1"]:.3f}, p50 {rec["p50"]:.3f})')
    lines.append("}")
    return "\n".join(lines)


def _read_xyz_frame0(path: str):
    for _hdr, atoms in parse_multiframe_xyz(Path(path)):
        return atoms
    return []


def main() -> int:
    ap = argparse.ArgumentParser(description="Too-short (sub-bond-order) bond detector")
    ap.add_argument("target", help="a single .xyz frame (analyze) OR a directory (with --calibrate)")
    ap.add_argument("--calibrate", action="store_true",
                    help="scan the directory + print per-pair floors and the fallback k")
    ap.add_argument("--emit-table", action="store_true",
                    help="with --calibrate: also print the bake-ready _FLOORS python literal")
    ap.add_argument("--sample", type=int, default=40000)
    ap.add_argument("--seed", type=int, default=0)
    args = ap.parse_args()

    if args.calibrate:
        cal = calibrate(Path(args.target), args.sample, args.seed)
        print(json.dumps({k: v for k, v in cal.items() if k != "pairs"}, indent=2))
        print("\n--- per-pair floors (p0.1 = baked where n >= %d) ---" % _MIN_N)
        for name in sorted(cal["pairs"], key=lambda k: -cal["pairs"][k]["n"]):
            r = cal["pairs"][name]
            mark = "BAKE" if r["n"] >= _MIN_N else "fallback"
            print(f"  {name:<8} n={r['n']:>8}  min={r['min']:.3f}  p0.1={r['p0_1']:.3f}  "
                  f"p1={r['p1']:.3f}  p50={r['p50']:.3f}  [{mark}]")
        if args.emit_table:
            print("\n" + _emit_floor_table(cal))
        return 0

    atoms = _read_xyz_frame0(args.target)
    print(json.dumps(analyze_too_short(atoms), indent=2))
    return 0


if __name__ == "__main__":
    sys.exit(main())
