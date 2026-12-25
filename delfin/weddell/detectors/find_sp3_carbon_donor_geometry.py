#!/usr/bin/env python3
"""sp3-Carbon donor geometry detector.

When a sp3 carbon (CH3 / CH2 / CH) coordinates to a metal, the carbon
must remain tetrahedral: the four substituents (metal, plus three
heavy-or-H atoms) span ~109.5° angles in pairs.  HEAD geometry
sometimes collapses this to a linear M-C-X arrangement (the metal sits
behind the carbon along the C-X axis), which produces:

    M-C-X   ≈ 180°    (should be ~109°)
    M-C-H   ≈ 70-80°  (should be ~109°)
    H-C-H   ≈ 109°    (sp3 angle preserved internally)

The H-C-H angle alone is unaffected so generic angle / pyramidality
detectors miss this — it shows only at the metal-C-substituent level.

Detection (universal, geometric only — no SMILES knowledge needed):
    1. For every metal atom, find first-shell donors at distance < 2.8 Å.
    2. For every carbon donor, count attached H (within 1.3 Å) and
       attached heavy neighbours (within 1.8 Å, excluding the metal).
    3. Classify the carbon as sp3-CH3 (3 H + 1 heavy + 1 metal),
       sp3-CH2 (2 H + 1 heavy + 1 metal), or sp3-CH (1 H + 2 heavy +
       1 metal).  Skip if not sp3 by these counts.
    4. For every (metal, heavy-neighbour-of-C) pair, compute M-C-X
       angle.  Linear (>150°) is the diagnostic.
    5. Optionally compute M-C-H and flag <90° as confirmation.

Output: per-frame jsonl record with:
    - has_violation : bool
    - n_violations  : int
    - violations    : list of {C_idx, M_idx, X_idx, M_C_X_angle, M_C_H_min}
    - sp3_C_count   : int
    - sp3_M_C_X_max : float

Aggregate summary (last record): pct_files_violation, pct_frames_violation,
mean_violations_per_file, max_M_C_X_seen.
"""

from __future__ import annotations

import argparse
import json
import math
import os
import sys
from pathlib import Path
from typing import Dict, List, Optional, Tuple

# Plain transition metals; rare-earth and main-group included for safety.
_METALS = frozenset(
    "Li Na K Rb Cs Mg Ca Sr Ba "
    "Sc Ti V Cr Mn Fe Co Ni Cu Zn "
    "Y Zr Nb Mo Tc Ru Rh Pd Ag Cd "
    "Hf Ta W Re Os Ir Pt Au Hg "
    "Al Ga In Sn Tl Pb Bi "
    "La Ce Pr Nd Sm Eu Gd Tb Dy Ho Er Tm Yb Lu "
    "Th U".split()
)

_M_C_BOND_MAX = 2.8     # Å; first-shell M-C
_C_H_MAX      = 1.30    # Å
_C_HEAVY_MAX  = 1.80    # Å; covalent C-X for any heavy X != M

# UNIVERSAL local-coordination-geometry pass (env DELFIN_EYE_UNIVERSAL_LOCAL_GEOM, default OFF).  The
# C-only check above catches a linearised sp3 CARBON donor (M-C-X ~180 must be ~109).  The SAME defect is
# universal to EVERY covalent p-block donor -- a coordinated phosphine P, thioether S, ether O, amine N,
# arsine As, ... must keep its pyramidal/bent local geometry, not collapse to a linear M-D-X.  Conservative
# (threshold >> every sp3/sp2-bent ideal <=135 deg), sp-EXCLUDED (a carbonyl/nitrile/alkynyl donor is
# genuinely linear -> short multiple bond), planar/aromatic-EXCLUDED (OOP guard), hypervalent-EXCLUDED.
# HEAVY sigma-donors only (P/S/As/Se/Sb/Te/Si/Ge/Sn/B) -- exactly the pyramidal/bent donors that
# find_sp3_geometry excludes as "hypervalent/lone-pair" and no detector then covers.  O and N are
# DELIBERATELY excluded here: they form too many polyatomic groups (nitrate, nitro, carboxylate,
# N-oxide, amide) whose M-O/N-X angles are characteristically near-linear and NOT construction defects
# (measured 2026-07-14: dropping O/N removes the systematic 157/180-deg false family).  O/N local
# geometry belongs in dedicated group-aware detectors, not this bare linearisation check.
_UNIV_DONOR_ELEMS = frozenset({"P", "S", "As", "Se", "Sb", "Te", "Si", "Ge", "Sn", "B"})
# O/N are judged by a SEPARATE, group-aware pass (env DELFIN_EYE_ON_LOCAL_GEOM) -- they form
# polyatomic near-linear-legit groups (nitrate/nitro/carboxylate/N-oxide/amide/aromatic-N) that the
# bare heavy-donor guards do not all cover, so they get extra exclusions in _judge_p_block_donor.
_ON_DONOR_ELEMS = frozenset({"O", "N"})
_M_D_BOND_MAX = 3.0     # Å; generous ABSOLUTE outer bound (heavy donors sit further out)
# WEAK-CONTACT GATE (2026-07-14 clean-CCDC FP root fix).  The flat 3.0 A bound above also swept in
# LONG, WEAK secondary contacts (a 5th axial thioether at ~3.0 A beyond a square-planar N4 -- a Cu(II)
# crystal with Cu-S 2.96 A, M-S-C 177 deg): such a donor is barely bound and its M-D-X angle is set by the rigid
# ligand, NOT by a coordination constraint -> flagging it is a false positive.  A genuine first-shell
# sigma bond has M-D / (covr(M)+covr(D)) ~ 0.9-1.1; weak contacts sit >1.2.  Gate by that ratio so the
# real coordinate bonds (all measured build fires are ratio < 1.15) are kept and weak contacts dropped.
_M_D_RATIO_MAX = 1.20
_ON_SP_RATIO = 0.95        # O/N-pass sp cutoff (higher than heavy 0.92): catches sp2 aromatic N (ring C-N ~1.34-1.38)
_UNIV_LINEAR_DEG = 155.0   # heavy-donor (P/S/As/...) M-D-X collapse threshold; >= 20 deg over any real ideal
# O/N are sp3 lone-pair donors: a coordinated alcohol/ether O (O-C, O-H/O-C, O->M dative + a SECOND free
# lone pair on the 4th tetrahedral vertex) and a coordinated amine N are TETRAHEDRAL (M-D-C ideal ~109 deg),
# NOT trigonal.  The 155 lenience only spared pi-donating ALKOXIDES (M-O-C up to ~170) -- but those are
# 1-substituent and already excluded (len<2).  What the O/N pass judges (alcohol/ether/amine) must stay
# bent, so use a TIGHTER threshold (measured on a Mn-ethanol build: median M-O-C 151 vs ideal 109).  Calibrated
# to stay 0/275 clean.
_ON_LINEAR_DEG = 140.0
# Routed through the crystal-tables register (cod-reg-2412/cr4-ml)
from delfin.crystaltables import table as _ct_table  # noqa: E402
_M_D_RATIO_MAX = _ct_table("find_sp3_carbon_donor_geometry._M_D_RATIO_MAX", _M_D_RATIO_MAX, generator=None, source="CSD-legacy", what="M-D weak-contact ratio gate")
_ON_SP_RATIO = _ct_table("find_sp3_carbon_donor_geometry._ON_SP_RATIO", _ON_SP_RATIO, generator=None, source="CSD-legacy", what="O/N pass sp cutoff")
_UNIV_LINEAR_DEG = _ct_table("find_sp3_carbon_donor_geometry._UNIV_LINEAR_DEG", _UNIV_LINEAR_DEG, generator=None, source="CSD-legacy", what="heavy-donor collapse threshold")
_ON_LINEAR_DEG = _ct_table("find_sp3_carbon_donor_geometry._ON_LINEAR_DEG", _ON_LINEAR_DEG, generator=None, source="CSD-legacy", what="O/N tighter linear threshold")
_COVR: Dict[str, float] = {
    "H": 0.31, "B": 0.84, "C": 0.76, "N": 0.71, "O": 0.66, "F": 0.57, "Si": 1.11, "P": 1.07, "S": 1.05,
    "Cl": 1.02, "As": 1.19, "Se": 1.20, "Br": 1.20, "Ge": 1.20, "Sn": 1.39, "Sb": 1.39, "Te": 1.38,
    "I": 1.39,
}
_COVR = _ct_table("find_sp3_carbon_donor_geometry._COVR", _COVR, generator=None, source="CSD-legacy", what="covalent radii table")
# Metal covalent radii (Cordero 2008) for the weak-contact ratio gate only; default 1.45 (mid-TM).
_METAL_COVR: Dict[str, float] = {
    "Sc": 1.70, "Ti": 1.60, "V": 1.53, "Cr": 1.39, "Mn": 1.39, "Fe": 1.32, "Co": 1.26, "Ni": 1.24,
    "Cu": 1.32, "Zn": 1.22, "Y": 1.90, "Zr": 1.75, "Nb": 1.64, "Mo": 1.54, "Tc": 1.47, "Ru": 1.46,
    "Rh": 1.42, "Pd": 1.39, "Ag": 1.45, "Cd": 1.44, "La": 2.07, "Hf": 1.75, "Ta": 1.70, "W": 1.62,
    "Re": 1.51, "Os": 1.44, "Ir": 1.41, "Pt": 1.36, "Au": 1.36, "Hg": 1.32, "Ce": 2.04, "Pr": 2.03,
    "Nd": 2.01, "Sm": 1.98, "Eu": 1.98, "Gd": 1.96, "Tb": 1.94, "Dy": 1.92, "Ho": 1.92, "Er": 1.89,
    "Tm": 1.90, "Yb": 1.87, "Lu": 1.87, "Pb": 1.46, "Bi": 1.48, "Th": 2.06, "U": 1.96, "Ga": 1.22,
    "In": 1.42, "Tl": 1.45, "Ca": 1.76, "Sr": 1.95, "Ba": 2.15, "Al": 1.21, "Mg": 1.41,
}
def _covr(s: str) -> float:
    return _COVR.get(s, 0.90)
def _metal_covr(s: str) -> float:
    return _METAL_COVR.get(s, 1.45)
_LINEAR_DEG   = 150.0   # M-C-X angle threshold for "collapsed-to-linear"
_M_C_H_MIN    = 90.0    # Å° M-C-H below which we confirm collapse


def _parse_xyz_frames(path: Path) -> List[Tuple[str, List[Tuple[str, float, float, float]]]]:
    """Yield (title, atoms) per frame; ``atoms`` is a list of
    (symbol, x, y, z) tuples."""
    frames: List[Tuple[str, List[Tuple[str, float, float, float]]]] = []
    text = path.read_text(errors="replace")
    lines = text.split("\n")
    i = 0
    while i < len(lines):
        if not lines[i].strip():
            i += 1
            continue
        try:
            n = int(lines[i].strip())
        except Exception:
            i += 1
            continue
        title = lines[i + 1] if i + 1 < len(lines) else ""
        atoms: List[Tuple[str, float, float, float]] = []
        for k in range(i + 2, i + 2 + n):
            if k >= len(lines):
                break
            parts = lines[k].split()
            if len(parts) >= 4:
                try:
                    atoms.append(
                        (parts[0], float(parts[1]), float(parts[2]), float(parts[3]))
                    )
                except Exception:
                    continue
        frames.append((title, atoms))
        i = i + 2 + n
    return frames


def _angle_deg(p_center, p_a, p_b) -> float:
    cx, cy, cz = p_center
    ax, ay, az = p_a
    bx, by, bz = p_b
    v1 = (ax - cx, ay - cy, az - cz)
    v2 = (bx - cx, by - cy, bz - cz)
    n1 = math.sqrt(sum(c * c for c in v1))
    n2 = math.sqrt(sum(c * c for c in v2))
    if n1 < 1e-9 or n2 < 1e-9:
        return 0.0
    cos = sum(v1[i] * v2[i] for i in range(3)) / (n1 * n2)
    cos = max(-1.0, min(1.0, cos))
    return math.degrees(math.acos(cos))


def _oop_dist(p_c, p_a, p_b, p_d) -> float:
    """Perpendicular distance (Å) of atom p_c from the plane through its three
    neighbours p_a, p_b, p_d.  ~0 => p_c is coplanar with its neighbours (sp2/
    aromatic/carbene); large (>~0.3 Å) => pyramidal (sp3)."""
    ax, ay, az = p_a
    v1 = (p_b[0] - ax, p_b[1] - ay, p_b[2] - az)
    v2 = (p_d[0] - ax, p_d[1] - ay, p_d[2] - az)
    nx = v1[1] * v2[2] - v1[2] * v2[1]
    ny = v1[2] * v2[0] - v1[0] * v2[2]
    nz = v1[0] * v2[1] - v1[1] * v2[0]
    nn = math.sqrt(nx * nx + ny * ny + nz * nz)
    if nn < 1e-9:
        return 0.0
    return abs((p_c[0] - ax) * nx + (p_c[1] - ay) * ny + (p_c[2] - az) * nz) / nn


def _is_oxoanion_center(syms, coords, cx_idx: int) -> bool:
    """True if atom cx_idx is the central atom of an oxo/fluoro-anion (>=3 bonded O/F): the donor D
    bonded to it (perchlorate/nitrate/sulfate/phosphate/PF6/BF4 O or F) has a loose, non-diagnostic
    M-D-X geometry -- a weakly-coordinating counter-ion, not a ligand-donor defect."""
    cnt = 0
    cxx, cxy, cxz = coords[cx_idx]
    for q, qs in enumerate(syms):
        if q == cx_idx or qs not in ("O", "F"):
            continue
        qx, qy, qz = coords[q]
        if math.sqrt((cxx - qx) ** 2 + (cxy - qy) ** 2 + (cxz - qz) ** 2) \
                < (_covr(syms[cx_idx]) + _covr(qs)) * 1.30:
            cnt += 1
    return cnt >= 3


def _judge_p_block_donor(coords, syms, m_idx: int, d_idx: int, ds: str, *, on_mode: bool = False):
    """Shared linearisation judgment for a covalent p-block sigma-donor D (ds) bound to metal M.

    A coordinated phosphine/thioether/telluroether/ether/amine MUST keep its pyramidal/bent local
    geometry; a collapsed-to-linear M-D-X (>155 deg) is a construction defect.  Returns a violation
    dict or None.  Guards (all calibrated silent on clean CCDC): weak-contact ratio gate, sp/multiple-
    bond donor, <2 or >3 substituents, planar(sp2/aromatic) 3-substituent donor, oxo-anion counter-ion.
    on_mode adds the O/N group-aware guards (aromatic/conjugated sp2 N, and O/N whose linearising
    substituent is itself sp2/conjugated) -- the polyatomic near-linear-legit families."""
    mx, my, mz = coords[m_idx]
    dx, dy, dz = coords[d_idx]
    _md = math.sqrt((mx - dx) ** 2 + (my - dy) ** 2 + (mz - dz) ** 2)
    if _md > _M_D_BOND_MAX:
        return None
    # WEAK-CONTACT GATE: only judge a genuine first-shell bond, not a long secondary contact whose
    # M-D-X angle is set by the ligand, not the metal.
    if _md > (_metal_covr(syms[m_idx]) + _covr(ds)) * _M_D_RATIO_MAX:
        return None
    # aromatic/conjugated bonds are shorter -> a higher sp cutoff for O/N catches sp2 aromatic N (whose
    # ring C-N ~1.34-1.38 straddles the 0.92 heavy-donor cutoff) as a legitimately non-tetrahedral donor.
    _sp_ratio = _ON_SP_RATIO if on_mode else 0.92
    nm: List[Tuple[int, str]] = []
    is_sp = False
    for k, ks in enumerate(syms):
        if k == d_idx or k == m_idx or ks in _METALS:
            continue
        kx, ky, kz = coords[k]
        dk = math.sqrt((dx - kx) ** 2 + (dy - ky) ** 2 + (dz - kz) ** 2)
        _csum = _covr(ds) + _covr(ks)
        if dk < _csum * 1.30:
            nm.append((k, ks))
            if dk < _csum * _sp_ratio:               # short bond = multiple bond -> sp/linear donor
                is_sp = True
    # exclude: sp/linear donors; <2 substituents (1-substituent M-O-C/M-N-O is often a LEGITIMATE
    # linear/bent mode -- nitrosyl M-N=O, imido M=N-R, oxo/alkoxide M-O-C up to ~160, nitrate-O);
    # hypervalent (>3).  A 2-3-substituent donor gone linear is clearly collapsed.
    # DELFIN_EYE_CHALCOGENOLATE_LINEAR (05.10.2026, dark): the < 2 exclusion was written for O/N
    # (nitrosyl, imido, alkoxide may legitimately open up) but also silenced every ONE-substituent heavy
    # chalcogen donor -- thiolate / selenolate / tellurolate M-E-R, whose M-E-C angle sits near 100-110
    # deg in every crystal (two lone pairs on E, no M=E multiple bond).  A constructor frame with
    # Pt-Se-C 180.0 deg (crystal 104/102) therefore raised nothing.  With the switch a single-substituent
    # S/Se/Te donor (heavy mode only; sp/multiple-bond substituents stay excluded) is judged like the
    # others: M-E-X above _UNIV_LINEAR_DEG (155) is a collapse.
    _chalc1 = (not on_mode and ds in ("S", "Se", "Te") and len(nm) == 1
               and os.environ.get("DELFIN_EYE_CHALCOGENOLATE_LINEAR", "0") == "1")
    if is_sp or (len(nm) < 2 and not _chalc1) or len(nm) > 3:
        return None
    # exclude planar/aromatic 3-substituent donors (sp2/carbene/amide N read coplanar near a metal)
    if len(nm) == 3 and _oop_dist(coords[d_idx], coords[nm[0][0]],
                                  coords[nm[1][0]], coords[nm[2][0]]) < 0.30:
        return None
    # exclude weakly-coordinating oxo/fluoro counter-ions (ClO4/NO3/SO4/PF6/BF4).  For O/N donors, ANY
    # oxo-anion-centre substituent makes D an anion O/F (e.g. a Cu-O-ClO4 crystal, O bonded to a perchlorate
    # Cl + a spurious contact) -> not a ligand-donor defect.  For heavy donors keep the stricter ALL.
    _oxo = (any if on_mode else all)(_is_oxoanion_center(syms, coords, k) for (k, _ks) in nm)
    if _oxo:
        return None
    # For O/N, judge the collapse over HEAVY substituents only: a linear M-O-C/M-N-C is the LIGAND-
    # BACKBONE defect (ether/amine that must stay bent), whereas a linear M-O-H/M-N-H is an aqua/amine
    # H-placement issue owned by the X-H integrity detectors -> do not double-count it here.
    _subs = [(k, ks) for (k, ks) in nm if ks != "H"] if on_mode else nm
    if on_mode and not _subs:
        return None
    worst = 0.0
    worst_x: Optional[int] = None
    for (k, _ks) in _subs:
        a = _angle_deg(coords[d_idx], coords[m_idx], coords[k])
        if a > worst:
            worst, worst_x = a, k
    _thr = _ON_LINEAR_DEG if on_mode else _UNIV_LINEAR_DEG   # O/N sp3 must stay tetrahedral (~109) -> tighter
    if worst <= _thr:
        return None
    # O/N GROUP-AWARE GUARD: the substituent making the angle linear is itself sp2/conjugated (a short
    # double/aromatic bond to a further heavy atom) -> the D-X vector is fixed by the pi-system, not by
    # the metal (enol/enolate M-O-C=C, oxime/amidoxime M-N-C=N, aromatic-N-fused).  Excluded ONLY for
    # O/N (their conjugated donors legitimately open up); heavy P/S/... aryl donors stay judged.
    if on_mode and worst_x is not None and _substituent_is_sp2(coords, syms, worst_x, d_idx):
        return None
    return {
        "C_idx": d_idx, "M_idx": m_idx, "X_idx": worst_x,
        "M_C_X_angle": round(worst, 2), "M_C_H_min": None,
        "n_H": 0, "n_heavy": len(nm), "center_sym": ds, "universal": True, "on_donor": on_mode,
        "M_D_dist": round(_md, 3),
        "M_D_ratio": round(_md / (_metal_covr(syms[m_idx]) + _covr(ds)), 3),
    }


_SP_C_BENT_DEG = 130.0      # terminal sp C-donor: M-C-X below this is a construction defect (crystal min 136)
_SP_C_SHORT_RATIO = 0.86    # D-X / covalent sum below this = triple bond (C#O 0.80, C#N 0.78, C#C ~0.80)


def _judge_sp_c_donor_bent(coords, syms, metals, m_idx: int, d_idx: int):
    """Terminal sp carbon donor (C#O, C#N-R, C#N-, C#C-R) bent at the metal: M-C-X < _SP_C_BENT_DEG.
    Returns a violation dict or None.  Skips bridging carbons (a second metal within bond range), side-on
    ligands (X itself bound to the metal) and anything that is not one short heavy substituent."""
    _md = math.dist(coords[m_idx], coords[d_idx])
    if _md > _M_D_BOND_MAX or _md > (_metal_covr(syms[m_idx]) + _covr("C")) * _M_D_RATIO_MAX:
        return None
    for k in metals:
        if k != m_idx and math.dist(coords[k], coords[d_idx]) < (_metal_covr(syms[k]) + _covr("C")) * _M_D_RATIO_MAX:
            return None
    nb = [k for k, ks in enumerate(syms) if k != d_idx and ks not in _METALS
          and math.dist(coords[d_idx], coords[k]) < 1.30 * (_covr("C") + _covr(ks))]
    if len(nb) != 1 or syms[nb[0]] == "H":
        return None
    x = nb[0]
    if math.dist(coords[d_idx], coords[x]) >= _SP_C_SHORT_RATIO * (_covr("C") + _covr(syms[x])):
        return None
    if math.dist(coords[m_idx], coords[x]) < (_metal_covr(syms[m_idx]) + _covr(syms[x])) * _M_D_RATIO_MAX:
        return None
    a = _angle_deg(coords[d_idx], coords[m_idx], coords[x])
    if a >= _SP_C_BENT_DEG:
        return None
    return {"C_idx": d_idx, "M_idx": m_idx, "X_idx": x, "M_C_X_angle": round(a, 2), "M_C_H_min": None,
            "n_H": 0, "n_heavy": 1, "center_sym": "C", "sp_c_bent": True, "M_D_dist": round(_md, 3)}


def _substituent_is_sp2(coords, syms, x_idx: int, d_idx: int) -> bool:
    """True if substituent atom x_idx has a short (double/aromatic) bond to a heavy atom OTHER than the
    donor D -- i.e. x is an sp2/conjugated centre, so the D-X direction is set by its pi-system."""
    xx, xy, xz = coords[x_idx]
    for q, qs in enumerate(syms):
        if q == x_idx or q == d_idx or qs == "H" or qs in _METALS:
            continue
        qx, qy, qz = coords[q]
        dq = math.sqrt((xx - qx) ** 2 + (xy - qy) ** 2 + (xz - qz) ** 2)
        if dq < (_covr(syms[x_idx]) + _covr(qs)) * 0.93:     # short = double/aromatic bond
            return True
    return False


# Group-16 sigma-donors have TWO lone pairs: coordinating one via a dative bond leaves a SECOND,
# stereochemically-active lone pair that OCCUPIES the 4th tetrahedral vertex (User 2026-07-14: "but the
# other one takes up space as well").  Nothing may be pushed into that free-lone-pair cone.  Group 15
# (N/P/As) is EXCLUDED: they have only ONE lone pair and use it to coordinate -> no free lp.
_GROUP16 = frozenset({"O", "S", "Se", "Te"})
_LP_CONE_COS = 0.82         # cos(~35 deg): an atom within this half-angle of the free-lp axis is "in" it
_LP_CLASH_MAX = 2.9         # Å; a non-bonded atom this close ALONG the lp axis clashes the lone pair
# DELFIN_EYE_LONE_PAIR_HBOND (06.10.2026, dark).  The free lone pair of a coordinated O/S/Se/Te is
# the natural HYDROGEN-BOND ACCEPTOR: an H sitting in its cone at hydrogen-bond distance is the lone pair
# doing its job, not a clash.  The flat 2.9 A bound is at the van der Waals sum H...O (1.20 + 1.52), so it
# fired on 32 of 4365 clean metal crystals (44 hits, D...H 2.32-2.89 A) -- every occupant a C-H (weak
# C-H...O/Se hydrogen bond or intramolecular 1,4 contact), none an N/O/F-H.  With the switch an H occupant
# counts only when it is CLOSER than the shortest hydrogen-bond contact to that acceptor: polar H (carried
# by N/O/F) 1.60 A, any other H (C-H, B-H, H-H) 2.20 A (crystal minimum 2.32), both for an O acceptor and
# shifted by the acceptor's van der Waals radius over O for S/Se/Te (Bondi).  Heavy occupants are unchanged.
_LP_HB_FLOOR_POLAR = 1.60
_LP_HB_FLOOR_CH = 2.20
_VDW_LP_SHIFT = {"O": 0.0, "S": 0.28, "Se": 0.38, "Te": 0.54}   # Bondi r_vdw(D) - r_vdw(O)


def _lp_h_is_hbond_contact(coords, syms, x: int, d_idx: int, dist: float) -> bool:
    """H occupant x of the free-lp cone of donor d_idx at hydrogen-bond distance (see above)?"""
    best, carrier = None, None
    for k, ks in enumerate(syms):
        if k == x or k == d_idx:
            continue
        dk = math.dist(coords[x], coords[k])
        if best is None or dk < best:
            best, carrier = dk, ks
    floor = _LP_HB_FLOOR_POLAR if carrier in ("N", "O", "F") else _LP_HB_FLOOR_CH
    return dist >= floor + _VDW_LP_SHIFT.get(syms[d_idx], 0.0)


def _lone_pair_occupied(coords, syms, m_idx: int, d_idx: int):
    """Group-16 donor D bound to metal M via ONE of its two lone pairs: is the SECOND (free) lone-pair
    cone occupied by another atom (clash)?  D must be 3-coordinate (2 non-metal substituents + M) = sp3
    with exactly one free lp.  Returns a violation dict or None."""
    import numpy as _np
    dp = _np.array(coords[d_idx], float)
    subs = []
    for k, ks in enumerate(syms):
        if k == d_idx or k == m_idx:
            continue
        if ks in _METALS:
            continue
        if _np.linalg.norm(_np.array(coords[k], float) - dp) < (_covr(syms[d_idx]) + _covr(ks)) * 1.30:
            subs.append(k)
    if len(subs) != 2:                                   # need exactly 2 substituents + M -> one free lp
        return None
    _mp = _np.array(coords[m_idx], float)
    if _np.linalg.norm(_mp - dp) > (_metal_covr(syms[m_idx]) + _covr(syms[d_idx])) * _M_D_RATIO_MAX:
        return None                                      # weak M-D contact -> not a real coordinate bond
    def _u(i_or_p):
        v = (_np.array(coords[i_or_p], float) if isinstance(i_or_p, int) else i_or_p) - dp
        return v / (float(_np.linalg.norm(v)) + 1e-12)
    lp = -(_u(subs[0]) + _u(subs[1]) + _u(m_idx))        # the missing (free-lp) tetrahedral vertex
    n = float(_np.linalg.norm(lp))
    if n < 0.30:                                         # near-planar D -> no clear lp direction, skip
        return None
    lp /= n
    worst = None
    _nb = set(subs) | {m_idx, d_idx}
    _hb = os.environ.get("DELFIN_EYE_LONE_PAIR_HBOND", "0") == "1"
    _fa2 = os.environ.get("WEDDELL2_FALSEALARM2", "0").strip() == "1"
    for x, xs in enumerate(syms):
        if x in _nb or xs in _METALS:
            continue
        xv = _np.array(coords[x], float) - dp
        dist = float(_np.linalg.norm(xv))
        if dist < 0.4 or dist > _LP_CLASH_MAX:
            continue
        if _fa2 and xs != "H" and any(
                math.dist(coords[x], coords[s]) < (_covr(xs) + _covr(syms[s])) * 1.30 for s in subs):
            continue                                     # WEDDELL2_FALSEALARM2: a 1,3 neighbour of the donor --
            #                                              that distance is set by a bond angle, it is no clash
        c = float(_np.dot(xv / (dist + 1e-12), lp))
        if c > _LP_CONE_COS and _hb and xs == "H" and _lp_h_is_hbond_contact(coords, syms, x, d_idx, dist):
            continue                                     # H-bond contact to the acceptor lp, not a clash
        if c > _LP_CONE_COS:                           # X sits in the free-lone-pair cone, and close
            if worst is None or dist < worst[1]:
                worst = (x, dist, c)
    if worst is None:
        return None
    return {"C_idx": d_idx, "M_idx": m_idx, "X_idx": worst[0], "center_sym": syms[d_idx],
            "lone_pair_occupied": True, "occupant_sym": syms[worst[0]],
            "occupant_dist": round(worst[1], 3), "cone_cos": round(worst[2], 3)}


def _scan_frame(
    atoms: List[Tuple[str, float, float, float]],
) -> Dict:
    """Return a dict describing sp3-C donor violations in this frame."""
    coords = [(x, y, z) for _, x, y, z in atoms]
    syms = [s for s, _, _, _ in atoms]

    metals = [i for i, s in enumerate(syms) if s in _METALS]
    if not metals:
        return {
            "has_violation": False,
            "n_violations": 0,
            "violations": [],
            "sp3_C_count": 0,
            "sp3_M_C_X_max": 0.0,
        }

    violations: List[Dict] = []
    sp3_count = 0
    max_seen = 0.0

    for m_idx in metals:
        mx, my, mz = coords[m_idx]
        # First-shell carbon donors
        for c_idx, s in enumerate(syms):
            if s != "C" or c_idx == m_idx:
                continue
            cx, cy, cz = coords[c_idx]
            d_mc = math.sqrt(
                (mx - cx) ** 2 + (my - cy) ** 2 + (mz - cz) ** 2
            )
            if d_mc > _M_C_BOND_MAX:
                continue

            # Find C's H and heavy neighbours (excluding the metal)
            h_neigh: List[int] = []
            heavy_neigh: List[int] = []
            for k, s2 in enumerate(syms):
                if k == c_idx or k == m_idx:
                    continue
                kx, ky, kz = coords[k]
                d = math.sqrt((cx - kx) ** 2 + (cy - ky) ** 2 + (cz - kz) ** 2)
                if d < _C_H_MAX and s2 == "H":
                    h_neigh.append(k)
                elif d < _C_HEAVY_MAX and s2 != "H":
                    heavy_neigh.append(k)

            # sp3 if total substituent count (M + heavy + H) == 4
            n_sub = 1 + len(heavy_neigh) + len(h_neigh)
            if n_sub != 4:
                continue
            # sp3-CH3 / CH2 / CH (≥1 H)
            if len(h_neigh) < 1:
                continue
            # sp2/aromatic GUARD (2026-07-07 clean-CCDC FP root fix).  The metal is a
            # COORDINATE contact, NOT a covalent substituent: an aromatic/carbene C-H that
            # merely sits near a metal has 3 COPLANAR non-metal neighbours (2 ring atoms + H)
            # yet reads n_sub==4, misfiring sp3c_donor_linear on PERFECT crystals (one crystal:
            # imidazolylidene/aryl CH, M-C 2.63 A, ring bonds 1.39 A, neighbour angles summing
            # to 360 deg).  A REAL sp3 alkyl donor is PYRAMIDAL — its C sits well out of the
            # plane of its 3 non-metal neighbours (the metal on the opposite face).  Skip the
            # planar ones.  Universal (geometry-only, element-agnostic); a genuine collapsed
            # sp3 stays pyramidal so it is still caught.
            _nm = heavy_neigh + h_neigh
            if len(_nm) == 3 and _oop_dist(coords[c_idx], coords[_nm[0]],
                                           coords[_nm[1]], coords[_nm[2]]) < 0.30:
                continue

            sp3_count += 1
            mc_x_angles: List[float] = []
            mc_h_angles: List[float] = []
            worst_x: Optional[Tuple[int, float]] = None
            for x_idx in heavy_neigh:
                a = _angle_deg(coords[c_idx], coords[m_idx], coords[x_idx])
                mc_x_angles.append(a)
                if a > max_seen:
                    max_seen = a
                if worst_x is None or a > worst_x[1]:
                    worst_x = (x_idx, a)
            for h_idx in h_neigh:
                a = _angle_deg(coords[c_idx], coords[m_idx], coords[h_idx])
                mc_h_angles.append(a)

            # Diagnostic: M-C-X linear AND M-C-H squashed
            mc_x_max = max(mc_x_angles) if mc_x_angles else 0.0
            mc_h_min = min(mc_h_angles) if mc_h_angles else 90.0
            if mc_x_max > _LINEAR_DEG and mc_h_min < _M_C_H_MIN:
                violations.append(
                    {
                        "C_idx": c_idx,
                        "M_idx": m_idx,
                        "X_idx": worst_x[0] if worst_x else None,
                        "M_C_X_angle": round(mc_x_max, 2),
                        "M_C_H_min": round(mc_h_min, 2),
                        "n_H": len(h_neigh),
                        "n_heavy": len(heavy_neigh),
                    }
                )

    # --- TERMINAL sp C-DONOR BENT (DELFIN_EYE_SP_C_DONOR_BENT, 05.10.2026, dark) ---
    # The inverse of the linearisation above: a terminal carbonyl / isocyanide / cyanide / alkynyl carbon
    # donor (ONE heavy substituent at a triple-bond distance, no H, one metal) must stay near-linear at the
    # metal.  Nothing judged it reference-free: the p-block pass excludes sp donors, the C pass needs an H,
    # and the hyb-angle check sees no angle at a one-neighbour ligand atom.  The realism-gate audit
    # found eye-clean frames with W-C-O 106-116 deg and Fe-C-O 110 deg.  Crystal census (5810 crystals,
    # terminal C donors, short-bond ratio < 0.86): C-O n=1175 min 136.1 (p01 170.6), isocyanide C-N(C)
    # min 165.2, cyanide min 167.1, alkynyl min 174.0.  Cut 130 deg = silent on every crystal.  N donors
    # stay out: thiocyanate-N, azide-N and nitrosyl bend down to 115-123 deg in crystals.
    if os.environ.get("DELFIN_EYE_SP_C_DONOR_BENT", "0") == "1":
        for m_idx in metals:
            for d_idx, ds in enumerate(syms):
                if ds != "C" or d_idx == m_idx:
                    continue
                _v = _judge_sp_c_donor_bent(coords, syms, metals, m_idx, d_idx)
                if _v is not None:
                    violations.append(_v)

    # --- UNIVERSAL pass: the same linearisation defect for EVERY covalent p-block donor (not just C) ---
    # HEAVY sigma-donors (P/S/As/Se/Sb/Te/Si/Ge/Sn/B) and, via the group-aware on_mode, O/N.  Both go
    # through the ONE shared judgment _judge_p_block_donor (weak-contact + sp + oxo-anion + planar guards).
    _do_heavy = os.environ.get("DELFIN_EYE_UNIVERSAL_LOCAL_GEOM", "0") == "1"
    _do_on = os.environ.get("DELFIN_EYE_ON_LOCAL_GEOM", "0") == "1"
    if _do_heavy or _do_on:
        for m_idx in metals:
            for d_idx, ds in enumerate(syms):
                if d_idx == m_idx:
                    continue
                if ds in _UNIV_DONOR_ELEMS and _do_heavy:
                    _v = _judge_p_block_donor(coords, syms, m_idx, d_idx, ds, on_mode=False)
                elif ds in _ON_DONOR_ELEMS and _do_on:
                    _v = _judge_p_block_donor(coords, syms, m_idx, d_idx, ds, on_mode=True)
                else:
                    continue
                if _v is not None:
                    sp3_count += 1
                    if _v["M_C_X_angle"] > max_seen:
                        max_seen = _v["M_C_X_angle"]
                    violations.append(_v)

    # --- LONE-PAIR OCCUPANCY pass: a group-16 donor's SECOND (free) lone pair must not be clashed ---
    if os.environ.get("DELFIN_EYE_LONE_PAIR", "0") == "1":
        for m_idx in metals:
            for d_idx, ds in enumerate(syms):
                if ds not in _GROUP16 or d_idx == m_idx:
                    continue
                _lp = _lone_pair_occupied(coords, syms, m_idx, d_idx)
                if _lp is not None:
                    sp3_count += 1
                    violations.append(_lp)

    return {
        "has_violation": bool(violations),
        "n_violations": len(violations),
        "violations": violations,
        "sp3_C_count": sp3_count,
        "sp3_M_C_X_max": round(max_seen, 2),
    }


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("archive", help="archive directory of XYZ files")
    ap.add_argument("--output", default=None)
    ap.add_argument("--max-files", type=int, default=None)
    ap.add_argument("--quiet", action="store_true")
    args = ap.parse_args()

    archive = Path(args.archive)
    if not archive.is_dir():
        print(f"archive not found: {archive}", file=sys.stderr)
        return 2

    out_path = (
        Path(args.output) if args.output
        else archive.parent / f"{archive.name}_sp3coorddonor.jsonl"
    )

    files = sorted(archive.glob("*.xyz"))
    if args.max_files:
        files = files[: args.max_files]

    total_frames = 0
    total_violation_frames = 0
    total_violations = 0
    files_with_violation = 0
    sp3_total = 0
    max_overall = 0.0

    out_path.parent.mkdir(parents=True, exist_ok=True)
    with out_path.open("w") as fh:
        for fp in files:
            try:
                frames = _parse_xyz_frames(fp)
            except Exception as exc:
                fh.write(json.dumps({"file": fp.name, "error": str(exc)}) + "\n")
                continue
            file_had_violation = False
            for fi, (title, atoms) in enumerate(frames):
                rec = _scan_frame(atoms)
                rec["file"] = fp.name
                rec["frame"] = fi
                # parse label from title for class breakdown
                if "label=" in title:
                    rec["label"] = title.split("label=", 1)[1].strip()
                fh.write(json.dumps(rec) + "\n")
                total_frames += 1
                sp3_total += rec["sp3_C_count"]
                if rec["sp3_M_C_X_max"] > max_overall:
                    max_overall = rec["sp3_M_C_X_max"]
                if rec["has_violation"]:
                    total_violation_frames += 1
                    total_violations += rec["n_violations"]
                    file_had_violation = True
            if file_had_violation:
                files_with_violation += 1
            if not args.quiet and len(files) >= 50:
                if (files.index(fp) + 1) % 100 == 0:
                    sys.stderr.write(f"  {files.index(fp) + 1}/{len(files)} files\n")

        # Aggregate summary record
        summary = {
            "_summary": True,
            "n_files": len(files),
            "n_frames": total_frames,
            "n_files_with_violation": files_with_violation,
            "n_frames_with_violation": total_violation_frames,
            "n_violations_total": total_violations,
            "sp3_C_total": sp3_total,
            "pct_files_violation": (
                100.0 * files_with_violation / len(files) if files else 0.0
            ),
            "pct_frames_violation": (
                100.0 * total_violation_frames / total_frames if total_frames else 0.0
            ),
            "violations_per_1k_sp3_C": (
                1000.0 * total_violations / sp3_total if sp3_total else 0.0
            ),
            "max_M_C_X_observed": max_overall,
        }
        fh.write(json.dumps(summary) + "\n")

    if not args.quiet:
        print(json.dumps(summary, indent=2))
    return 0


if __name__ == "__main__":
    sys.exit(main())
