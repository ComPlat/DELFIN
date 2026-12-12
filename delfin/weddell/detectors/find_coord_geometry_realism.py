#!/usr/bin/env python
"""Coordination-geometry realism detector.

Per-frame, per-metal classification of the coordination polyhedron
(linear / bent / trig-planar / T-shape / Td / Sq-planar / Sq-pyramidal /
trig-bipyramidal / Oh / pentagonal-bipyramidal / dodecahedron / sq-antiprism)
plus pairwise D-M-D angle realism vs ideal.

Universal: relies only on element-symbol + 3D coordinates + covalent radii.
NOT SMILES- or refcode-specific.

Output
------
    <archive>_coordgeom.jsonl  (one record per (file, frame, metal))
    aggregate stats to stdout (markdown table per top-level prefix class)

Algorithm
---------
1. Identify metal atoms via METAL_SET.
2. For each metal, donors = heavy atoms within sum_of_covalent_radii * 1.30.
   (H is excluded — hydrides on metals are rare in DELFIN's pool and would
    require a separate radius; we accept the false-negative risk for now.)
3. CN = len(donors). For CN ∈ {2..9} compute all pairwise D-M-D angles.
4. Classify: try every plausible reference geometry for that CN, score it
   by the mean absolute deviation between the SORTED observed angle list
   and the SORTED reference angle list (matched index-by-index after sort).
   Pick the geometry with the smallest mean-abs-dev as 'geometry_class'.
5. Per-violation: an angle is reported as a violation if its deviation
   from the closest reference angle exceeds TOL (default 10°, 15° for
   geometries marked lone-pair-distorted).

Limitations
-----------
* Hapto donors (η^n-Cp, η^6-arene) appear as N separate ring atoms, which
  inflates CN. We DO NOT collapse rings to a centroid here — the detector
  flags this as a high-CN regular polyhedron (e.g. η5 → CN=5 'Sq_pyramid'
  family, η6 → CN=6 'Oh') and the quality framework can post-filter via
  hapto_count_match.
* Bridging donors are counted once per metal; this is correct.
* Multi-metal files emit one record per metal.

Usage
-----
    python find_coord_geometry_realism.py <archive-directory>
    python find_coord_geometry_realism.py <archive-directory> \\
        --output <archive-directory>_coordgeom.jsonl
"""

from __future__ import annotations

import argparse
import json
import math
import os
import sys
from itertools import combinations
from pathlib import Path
from typing import Dict, Iterator, List, Optional, Tuple

# --- Calibration-YAML wiring (canonical: config/detector_thresholds.yaml) ----
# Detector name: "coord_geometry_realism"
# YAML key map (metric -> stat-key inside a pair-slot):
#   bonded_factor / "*":  p_high (-> BONDED_FACTOR)
#   angle_tol     / "*":  p_high (-> default per-pair tol, 10°)
#   angle_tol     / "<geom>": p_high (-> per-geometry tol, e.g. "Td", "Oh")
# Lazy import inside helper to keep this detector standalone.

def _runtime_thresholds(metric: str) -> dict:
    """Returns YAML-overrides for this detector+metric, or {} if no YAML."""
    from delfin.weddell.detectors.calibration_framework import load_runtime_thresholds_for  # noqa: E402
    return load_runtime_thresholds_for("coord_geometry_realism", metric)

def _t(metric: str, key: str, default):
    """Get threshold: YAML wins if present, else default.
    Returns the pair-slot dict (e.g. {p_low,p_high,...}) for `key`, or default."""
    return _runtime_thresholds(metric).get(key, default)

# Per-element-pair M-D cutoff table (Welle-5b-C).  Source = delfin
# _METAL_LIGAND_BOND_LENGTHS (628 unique (metal,donor) pairs from CSD averages).
from delfin.weddell.detectors._md_cutoff_table import md_cutoff as _md_cutoff_lookup  # noqa: E402

# ---- Constants --------------------------------------------------------------

METAL_SET = {
    "Sc", "Ti", "V", "Cr", "Mn", "Fe", "Co", "Ni", "Cu", "Zn",
    "Y", "Zr", "Nb", "Mo", "Tc", "Ru", "Rh", "Pd", "Ag", "Cd",
    "Hf", "Ta", "W", "Re", "Os", "Ir", "Pt", "Au", "Hg",
    "La", "Ce", "Pr", "Nd", "Sm", "Eu", "Gd", "Tb", "Dy", "Ho",
    "Er", "Tm", "Yb", "Lu",
}

# Cordero (2008) covalent radii in Å — sufficient for bonded-radius gating.
COV_R = {
    "H": 0.31, "B": 0.84, "C": 0.76, "N": 0.71, "O": 0.66, "F": 0.57,
    "Si": 1.11, "P": 1.07, "S": 1.05, "Cl": 1.02,
    "As": 1.19, "Se": 1.20, "Br": 1.20,
    "Te": 1.38, "I": 1.39,
    # metals
    "Sc": 1.70, "Ti": 1.60, "V": 1.53, "Cr": 1.39, "Mn": 1.61, "Fe": 1.52,
    "Co": 1.50, "Ni": 1.24, "Cu": 1.32, "Zn": 1.22,
    "Y": 1.90, "Zr": 1.75, "Nb": 1.64, "Mo": 1.54, "Tc": 1.47, "Ru": 1.46,
    "Rh": 1.42, "Pd": 1.39, "Ag": 1.45, "Cd": 1.44,
    "Hf": 1.75, "Ta": 1.70, "W": 1.62, "Re": 1.51, "Os": 1.44, "Ir": 1.41,
    "Pt": 1.36, "Au": 1.36, "Hg": 1.32,
    "La": 2.07, "Ce": 2.04, "Pr": 2.03, "Nd": 2.01, "Sm": 1.98, "Eu": 1.98,
    "Gd": 1.96, "Tb": 1.94, "Dy": 1.92, "Ho": 1.92, "Er": 1.89, "Tm": 1.90,
    "Yb": 1.87, "Lu": 1.87,
}
COV_R_DEFAULT = 1.50  # fallback for unknown elements
BONDED_FACTOR = 1.30  # d_M-X <= (r_M + r_X) * 1.30  ⇒ donor

# ---- Realism verdict thresholds (GATE-0 blindspot fix, 2026-06-12) -----------
#
# Why a SEPARATE verdict: the per-pair `n_violations` count is governed by the
# `angle_tol` calibration, which a 5-sample auto-calibration once inflated to
# p_high≈79°.  At 79° per-angle tolerance EVERY polyhedron is "within tol" → the
# detector emitted no usable pass/flag (it was effectively SILENT — the GATE-0
# blindspot).  The realism verdict below is INDEPENDENT of that tolerance and
# uses a CShM-like aggregate (`mean_abs_dev`) plus a per-CN cap, calibrated on
# the cf_ON eye-pool so it (a) FLAGS genuinely-wrong coordination (one crystal's
# non-clean square-planar, another's bent linear Au) and (b) stays CLEAN on
# perfect polyhedra (two octahedral reference crystals, mad=0).
#
# Distribution (cf_ON, n=2747 metal records): clean Oh/Td/Sq sit at mad≈0;
# the structural median is mad≈9; genuinely-distorted tail starts ≳15 for the
# well-defined CN3-6 polyhedra.  High-CN multiset-matching carries a larger
# intrinsic baseline (CN8 median mad≈28) so its realism floor is looser.
REALISM_MAD_FLOOR_LOWCN = 15.0     # CN3-6: flag if mean_abs_dev exceeds this
REALISM_MAXDEV_FLOOR_LOWCN = 45.0  # CN3-6: OR a single angle this far off ideal
REALISM_MAD_FLOOR_HIGHCN = 28.0    # CN7-8: looser (noisy multiset baseline)
# CN=2 transition-metal centres are realistically LINEAR (d10 ML2 etc.).  A
# clearly-bent linear unit (e.g. a P-Au-S crystal at 137.9° instead of 180°) is a
# defect.  Restrict the flag to the unambiguous bent band [100°,160°]: angles
# <100° at a "CN2" metal are almost always a mis-counted chelate bite (one arm
# just outside the donor cutoff), not a true bent-linear defect, so they are
# left for the CN/topology detectors rather than flagged here.
REALISM_LINEAR_BENT_LO = 100.0
REALISM_LINEAR_BENT_HI = 160.0
# Hard cap on the per-angle `angle_tol` so a pathological YAML auto-calibration
# can never again silence the per-pair violation count.  A real coordination
# angle never legitimately deviates 30°+ from its ideal in a clean polyhedron.
ANGLE_TOL_HARD_CAP = 30.0

# ---- Reference geometries ---------------------------------------------------
#
# For each (CN, geometry_class) we list the COMPLETE sorted multiset of D-M-D
# angles in the ideal polyhedron (cosine-derived). Length = CN*(CN-1)/2.
#
# These canonical lists are matched index-by-index against the SORTED observed
# angle list — so a small mean abs-dev means the polyhedron is close to ideal.

def _trig_bipyr_angles() -> List[float]:
    # 3 equatorial donors at 120° apart in xy-plane; 2 axial along ±z.
    # Pairs: 3 eq-eq (120°) + 6 ax-eq (90°) + 1 ax-ax (180°) = 10 = 5*4/2
    return sorted([120.0, 120.0, 120.0,
                   90.0, 90.0, 90.0, 90.0, 90.0, 90.0,
                   180.0])

def _sq_pyramid_angles() -> List[float]:
    # Apical along +z, 4 basal in xy-plane at 90° apart, slightly below z=0.
    # Use ideal C4v with apical-basal = 105° (typical for d-block) ... but
    # the textbook IDEAL square pyramid (cubic-fragment) has apical-basal=90,
    # basal-trans=180. We use textbook ideal here.
    # Pairs: 4 basal-basal cis (90°) + 2 basal-basal trans (180°)
    #        + 4 apical-basal (90°) = 10
    return sorted([90.0]*4 + [180.0]*2 + [90.0]*4)

def _oh_angles() -> List[float]:
    # 6 vertices at ±x, ±y, ±z. Pairs: 12 cis (90°) + 3 trans (180°) = 15
    return sorted([90.0]*12 + [180.0]*3)

def _td_angles() -> List[float]:
    # 4 vertices at corners of a tetrahedron. All 6 pairs at 109.471°.
    return sorted([109.4712]*6)

def _sq_planar_angles() -> List[float]:
    # 4 vertices in xy-plane at 90° apart. 4 cis (90°) + 2 trans (180°) = 6
    return sorted([90.0]*4 + [180.0]*2)

def _trig_planar_angles() -> List[float]:
    # 3 in-plane at 120°. 3 pairs.
    return sorted([120.0]*3)

def _t_shape_angles() -> List[float]:
    # Two trans at 180°, one perpendicular (90° to each).
    return sorted([90.0, 90.0, 180.0])

def _bent_angles() -> List[float]:
    # CN=2 with non-180° angle; canonical reference 109.5° (sp3-like) — we
    # treat any CN=2 with angle < 160° as 'bent' and use 109.5 as ideal.
    return sorted([109.5])

def _linear_angles() -> List[float]:
    return sorted([180.0])

def _pent_bipyr_angles() -> List[float]:
    # 5 equatorial at 72° apart (regular pentagon), 2 axial along ±z.
    # CN=7 ⇒ 21 pairs.
    # Equatorial-equatorial: pairs separated by k*72° for k=1..2.
    #   adjacent: 72°  (5 pairs)
    #   second-neighbour: 144° (5 pairs)  → REGULAR PENTAGON
    eq_eq = [72.0]*5 + [144.0]*5
    ax_eq = [90.0]*10                  # 2 axial × 5 eq = 10
    ax_ax = [180.0]                    # 1
    return sorted(eq_eq + ax_eq + ax_ax)

def _dodecahedron_angles() -> List[float]:
    # CN=8 triangular dodecahedron (D2d). Idealized angles ~73.7° and 144.7°
    # appear as the dominant pair-angles; mixed populations make a precise
    # multiset cumbersome — we use a coarse 28-element multiset that the
    # MSE-minimizer can still discriminate from the square-antiprism.
    # 28 pairs total for CN=8.
    return sorted([73.7]*8 + [120.0]*4 + [144.7]*8 + [180.0]*8)

def _sq_antiprism_angles() -> List[float]:
    # CN=8 square antiprism (D4d). Two parallel squares rotated by 45°,
    # ~78° intra-square, ~75° between-square cis, ~145° trans.
    return sorted([75.0]*8 + [78.0]*4 + [142.0]*8 + [180.0]*8)

def _tcap_trig_prism_angles() -> List[float]:
    # CN=7 capped trigonal prism (alternative for CN=7) — use 21 pairs.
    return sorted([76.0]*6 + [82.0]*6 + [135.0]*6 + [144.0]*3)


REF_GEOMETRIES: Dict[int, List[Tuple[str, List[float], float, bool]]] = {
    # CN -> [(name, ideal_angle_multiset, tol_deg, is_lone_pair_distorted)]
    2: [("linear",       _linear_angles(),    10.0, False),
        ("bent",         _bent_angles(),      15.0, True)],
    3: [("trig_planar",  _trig_planar_angles(), 10.0, False),
        ("T_shape",      _t_shape_angles(),     10.0, False)],
    4: [("Td",           _td_angles(),         10.0, False),
        ("Sq_planar",    _sq_planar_angles(),  10.0, False)],
    5: [("Sq_pyramid",   _sq_pyramid_angles(), 12.0, True),
        ("trig_bipyr",   _trig_bipyr_angles(), 12.0, False)],
    6: [("Oh",           _oh_angles(),         10.0, False)],
    7: [("pent_bipyr",   _pent_bipyr_angles(), 12.0, False),
        ("cap_trig_prism", _tcap_trig_prism_angles(), 12.0, False)],
    8: [("dodecahedron", _dodecahedron_angles(), 12.0, False),
        ("sq_antiprism", _sq_antiprism_angles(), 12.0, False)],
}

# ---- Frame parsing (re-implemented to avoid cross-script imports) -----------

def parse_multiframe_xyz(path: Path) -> Iterator[Tuple[str, List[Tuple[str, float, float, float]]]]:
    """Yield (header, atoms) for each frame in a multi-frame XYZ file."""
    try:
        text = path.read_text()
    except (OSError, UnicodeDecodeError):
        return
    lines = text.splitlines()
    i = 0
    n = len(lines)
    while i < n:
        line = lines[i].strip()
        if not line:
            i += 1
            continue
        try:
            natoms = int(line)
        except ValueError:
            i += 1
            continue
        if i + 1 >= n:
            break
        header = lines[i + 1]
        atoms: List[Tuple[str, float, float, float]] = []
        for j in range(natoms):
            ai = i + 2 + j
            if ai >= n:
                break
            parts = lines[ai].split()
            if len(parts) < 4:
                continue
            try:
                atoms.append((parts[0], float(parts[1]), float(parts[2]), float(parts[3])))
            except ValueError:
                continue
        if len(atoms) == natoms:
            yield header, atoms
        i += 2 + natoms

# ---- Geometry helpers -------------------------------------------------------

def _dist(a, b):
    dx, dy, dz = a[1]-b[1], a[2]-b[2], a[3]-b[3]
    return math.sqrt(dx*dx + dy*dy + dz*dz)

def _angle_at(c, a, b):
    """Angle at c between vectors c->a and c->b, in degrees."""
    v1 = (a[1]-c[1], a[2]-c[2], a[3]-c[3])
    v2 = (b[1]-c[1], b[2]-c[2], b[3]-c[3])
    m1 = math.sqrt(sum(x*x for x in v1))
    m2 = math.sqrt(sum(x*x for x in v2))
    if m1 < 1e-9 or m2 < 1e-9:
        return float("nan")
    cos = sum(v1[k]*v2[k] for k in range(3)) / (m1*m2)
    cos = max(-1.0, min(1.0, cos))
    return math.degrees(math.acos(cos))

def _cov_r(sym: str) -> float:
    return COV_R.get(sym, COV_R_DEFAULT)

# ---- Core detector ----------------------------------------------------------

def _classify_geometry(cn: int, sorted_obs: List[float]) -> Tuple[str, List[float], float, bool]:
    """Return (best_class_name, best_ideal_multiset, mean_abs_dev, lone_pair_dist).

    Falls back to 'unclassified_CN<n>' when no reference exists for this CN.
    """
    cands = REF_GEOMETRIES.get(cn)
    if not cands:
        return (f"unclassified_CN{cn}", [], float("nan"), False)
    best = None
    for name, ideal, tol, lp in cands:
        if len(ideal) != len(sorted_obs):
            continue
        mad = sum(abs(o - i) for o, i in zip(sorted_obs, ideal)) / len(ideal)
        if best is None or mad < best[2]:
            best = (name, ideal, mad, tol, lp)
    if best is None:
        return (f"unclassified_CN{cn}", [], float("nan"), False)
    name, ideal, mad, tol, lp = best
    return name, ideal, mad, lp


def _realism_verdict(cn: int, geom: str, mad: Optional[float],
                     max_dev: float, sorted_obs: List[float]) -> Tuple[bool, str]:
    """Independent coordination-geometry-realism pass/flag.

    Returns (realism_flag, realism_reason).  This does NOT depend on the
    (possibly mis-calibrated) per-pair `angle_tol`; it uses a CShM-like
    aggregate so the detector always emits a usable verdict.  See the
    REALISM_* threshold block for the calibration rationale.
    """
    if mad is None:
        return (False, "")
    if cn == 2:
        # The single D-M-D angle.  A CN=2 metal centre is realistically linear.
        obs = sorted_obs[0] if sorted_obs else 180.0
        if REALISM_LINEAR_BENT_LO <= obs <= REALISM_LINEAR_BENT_HI:
            return (True, f"bent_linear({obs:.0f}deg,ideal=180)")
        return (False, "")
    if cn <= 6:
        if mad > REALISM_MAD_FLOOR_LOWCN or abs(max_dev) > REALISM_MAXDEV_FLOOR_LOWCN:
            return (True, f"poly_distort(mad={mad:.1f},max_dev={abs(max_dev):.1f})")
        return (False, "")
    # cn >= 7 — looser, multiset-matching baseline is intrinsically noisier
    if mad > REALISM_MAD_FLOOR_HIGHCN:
        return (True, f"highcn_distort(mad={mad:.1f})")
    return (False, "")


def _label_pair(cn: int, geom: str, i: int, j: int, ideal_mset: List[float],
                obs_sorted_to_pair: List[Tuple[int, int]]) -> str:
    """Lightweight semantic label for a violating donor pair.

    'cis' if its assigned ideal angle is ≤120°, 'trans' if 170-180°,
    'mid' otherwise. Geometry-specific overrides (axial-equatorial etc.)
    happen via the geometry name + ideal value.
    """
    return geom  # the ideal angle is already reported per record


def _has_bonding_metal_neighbor(atoms: List[Tuple[str, float, float, float]],
                                mi: int, msym: str,
                                factor: float = BONDED_FACTOR) -> bool:
    """True if metal `mi` has ANOTHER metal within a bonding M-M distance.

    ENV-AWARE cluster guard (keyed only on the local metal-metal element pair via
    covalent radii — never on compound identity).  A metal in a polynuclear /
    M-M-bonded cluster is coordinated BY neighbouring metals, which the donor loop
    in analyze_frame deliberately skips (`if sym in METAL_SET: continue`), so a
    cluster core/surface atom reads cn==0.  Flagging it `decoordinated` is a
    systematic FALSE POSITIVE on gold/silver/carbonyl clusters (an Au-Fe cluster 14x,
    a Pt@Ag24 and an Fe3Ru2 cluster ...).  A metal neighbour inside
    BONDED_FACTOR*(r_M+r_M') — the SAME covalent window used for M-D — is a genuine
    M-M bond; a genuinely detached mononuclear metal (no metal neighbour in range)
    still fires.
    """
    m = atoms[mi]
    for j, a in enumerate(atoms):
        if j == mi or a[0] not in METAL_SET:
            continue
        rsum = COV_R.get(msym, COV_R_DEFAULT) + COV_R.get(a[0], COV_R_DEFAULT)
        if _dist(m, a) <= rsum * factor:
            return True
    return False


def analyze_frame(atoms: List[Tuple[str, float, float, float]],
                  default_tol: float = 10.0) -> List[dict]:
    """Return list of per-metal records for one frame."""
    metals = [(i, a[0], a) for i, a in enumerate(atoms) if a[0] in METAL_SET]
    if not metals:
        return []
    # Decoordination heuristic: count ligand heavy atoms (non-metal, non-H).
    # A metal with cn < `min_donors` is only flagged as `decoordinated` when the
    # file is a genuine complex — i.e. there ARE ligand heavy atoms that *should*
    # be coordinating. A bare/monatomic metal (no ligand heavy atoms) is left
    # un-flagged, as are genuinely 0/1-donor species in a metal-only file.
    #
    # CALIBRATION (2026-06-11, vs 1000 clean TM reference crystals + the Mo-arene case/mutated recall):
    # the old `cn < 2` rule produced 469 false-positive decoord records on 175 of
    # 1000 real TM crystals (17.5%).  Forensics showed 453/469 (96.6%) were cn==1
    # metals that carry exactly ONE genuine, tight M-D bond (closest-donor
    # d/ideal median = 1.01) — i.e. they ARE coordinated; the cn<2 rule
    # mis-fired on metals whose remaining donors sit at a sparse but real
    # 1.4-1.6×ideal.  A genuinely DEcoordinated metal (the Mo-arene case, nearest donor
    # 3.36 Å = 1.6×ideal) has ZERO donors inside the calibrated 1.20×ideal
    # window.  Raising the threshold to `cn < 1` (flag only cn==0) drops the
    # real-crystal FP rate to 1.3% (98.7% clean) while STILL catching the Mo-arene case
    # (cn==0).  Distance cutoff (max_factor) deliberately kept at the calibrated
    # 1.20 so the cn==1/cn==0 separation rests on bond-length physics, not a
    # loosened window — loosening to 1.40 would re-admit the Mo-arene case's 1.6× donors
    # and break recall.  min_factor relaxed 0.85→0.80 to admit genuine short
    # terminal-oxo/nitrido M=O/M≡N multiple bonds (e.g. Mo=O at 1.62-1.73 Å),
    # which has no recall cost (it only governs the too-close floor).
    n_ligand_heavy = sum(
        1 for a in atoms if a[0] != "H" and a[0] not in METAL_SET
    )
    records = []
    # Allow callers (YAML, env) to override the calibrated min/max factors.
    _min_factor = _t("md_cutoff", "min_factor", {}).get("p_high", 0.80) \
        if isinstance(_t("md_cutoff", "min_factor", {}), dict) else 0.80
    # 1.20 -> 1.30: real Jahn-Teller-elongated / weak M-D bonds reach ~1.22-1.25x ideal (one Cu crystal:
    # Cu-N 2.43 = 1.22x, another: Cu-N 2.46 = 1.23x) and were mis-read as 0-donor 'decoordinated'.
    # 1.30 admits them while staying well below the Mo-arene case's genuinely-decoordinated 1.6x donor (still
    # fires) — the cn==0/cn>=1 separation still rests on bond-length physics, not a blown-open window.
    _max_factor = _t("md_cutoff", "max_factor", {}).get("p_high", 1.30) \
        if isinstance(_t("md_cutoff", "max_factor", {}), dict) else 1.30
    # Minimum donor count below which a genuine complex's metal is flagged
    # `decoordinated`.  Calibrated default = 1 (flag only cn==0); YAML can
    # override via coord_geometry_realism / decoord / min_donors / p_high.
    _min_donors = _t("decoord", "min_donors", {}).get("p_high", 1) \
        if isinstance(_t("decoord", "min_donors", {}), dict) else 1
    for mi, msym, m in metals:
        donors: List[Tuple[int, str, Tuple[str, float, float, float]]] = []
        donor_details: List[dict] = []
        spurious_details: List[dict] = []
        for j, a in enumerate(atoms):
            if j == mi:
                continue
            sym = a[0]
            if sym == "H":
                continue
            if sym in METAL_SET:
                # Skip M-M direct bonds for coordination geometry; treat as
                # separate centres.
                continue
            d = _dist(m, a)
            d_min, d_max, src_tag = _md_cutoff_lookup(
                msym, sym, min_factor=_min_factor, max_factor=_max_factor,
            )
            if d_min <= d <= d_max:
                donors.append((j, sym, a))
                ideal_val = (d_min + d_max) / 2.0 if src_tag != "cov_legacy" else None
                donor_details.append({
                    "idx": j, "sym": sym, "d": round(d, 3),
                    "min_cutoff": round(d_min, 3), "max_cutoff": round(d_max, 3),
                    "src": src_tag,
                })
            elif d < d_max * 1.50:  # report near-misses as "spurious_neighbors" (within 1.5×max)
                if d > d_max:
                    reason = f"exceeds_{msym}_{sym}_max"
                elif d < d_min:
                    reason = f"below_{msym}_{sym}_min"
                else:
                    reason = "out_of_range"
                spurious_details.append({
                    "idx": j, "sym": sym, "d": round(d, 3),
                    "min_cutoff": round(d_min, 3), "max_cutoff": round(d_max, 3),
                    "reason": reason, "src": src_tag,
                })
        cn = len(donors)
        if cn < 2:
            # A metal with fewer than `_min_donors` donors inside bonding range
            # is a DECOORDINATION defect *iff* the file is a genuine complex
            # (ligand heavy atoms exist that should be coordinating). The
            # classic symptom: an η^n-arene/Cp that floated away (>1.5x max
            # cutoff) leaving the metal with 0 donors. Previously such a
            # file scored CLEAN (n_violations=0) — a commit that decoordinates
            # more metals could paradoxically dilute %clean upward. We now
            # record it as a positive defect: file becomes dirty and the
            # per-record `decoordinated` flag is set.
            #
            # cn==1 metals (one genuine tight M-D bond) flow through here too so
            # they still emit a record, but with the calibrated `_min_donors==1`
            # default they are NOT flagged decoord — only cn==0 (no donor inside
            # the 1.20×ideal window) is. See calibration note above.
            # M-M-bonded cluster guard (env-aware, 2026-07-15 decoord FP audit):
            # a metal coordinated by OTHER metals (polynuclear cluster core /
            # surface) is NOT decoordinated — the donor loop above skips M-M bonds
            # so a cluster atom reads cn==0.  Silences the systematic FP on
            # Au/Ag/carbonyl clusters (the Au-Fe 14x, Pt@Ag24 and Fe3Ru2 cases)
            # while a genuinely detached mononuclear metal still fires.
            is_decoord = (cn < _min_donors) and (n_ligand_heavy > 0) \
                and not _has_bonding_metal_neighbor(atoms, mi, msym)
            records.append({
                "metal_idx": mi, "metal_sym": msym,
                "cn_observed": cn, "geometry_class": "isolated_or_undercoord",
                "n_violations": 1 if is_decoord else 0,
                "max_dev_angle": 0.0,
                "mean_abs_dev": 0.0, "violations": [],
                "decoordinated": is_decoord,
                # A decoordinated metal is, by definition, an unrealistic
                # coordination geometry → realism flag follows the decoord flag.
                "realism_flag": bool(is_decoord),
                "realism_reason": "decoordinated" if is_decoord else "",
                "n_ligand_heavy": n_ligand_heavy,
                "donors": donor_details,
                "spurious_neighbors": spurious_details,
            })
            continue
        # all pairwise angles
        pairs = []
        for (k1, k2) in combinations(range(cn), 2):
            a1 = donors[k1][2]
            a2 = donors[k2][2]
            ang = _angle_at(m, a1, a2)
            if not math.isnan(ang):
                pairs.append((donors[k1][0], donors[k2][0],
                              donors[k1][1], donors[k2][1], ang))

        if not pairs:
            continue

        sorted_pairs = sorted(pairs, key=lambda p: p[4])
        sorted_obs = [p[4] for p in sorted_pairs]

        geom, ideal_mset, mad, lp = _classify_geometry(cn, sorted_obs)
        # YAML can override per-geometry tolerance; falls back to lone-pair
        # 15° / regular default_tol otherwise.
        _per_geom_tol = _t("angle_tol", geom, {}).get("p_high")
        if _per_geom_tol is not None:
            tol = float(_per_geom_tol)
        else:
            _default_yaml = _t("angle_tol", "*", {}).get("p_high")
            base_default = float(_default_yaml) if _default_yaml is not None else default_tol
            tol = 15.0 if lp else base_default
        # Hard cap (GATE-0 fix): never let a pathological YAML auto-calibration
        # (e.g. the 5-sample p_high≈79°) inflate the tolerance past physical
        # reality and silence the per-pair violation count.
        tol = min(tol, ANGLE_TOL_HARD_CAP)

        # build per-pair violation records by zipping sorted_obs with ideal_mset
        violations = []
        max_dev = 0.0
        if ideal_mset:
            for (sp, ideal_a) in zip(sorted_pairs, ideal_mset):
                d1, d2, s1, s2, obs = sp
                dev = obs - ideal_a
                if abs(dev) > tol:
                    violations.append({
                        "d1_idx": d1,
                        "d2_idx": d2,
                        "d1_sym": s1,
                        "d2_sym": s2,
                        "observed_angle": round(obs, 2),
                        "ideal": round(ideal_a, 2),
                        "dev": round(dev, 2),
                        "ideal_class": _ideal_class_label(ideal_a),
                    })
                if abs(dev) > abs(max_dev):
                    max_dev = dev

        _mad_val = None if math.isnan(mad) else round(mad, 2)
        realism_flag, realism_reason = _realism_verdict(
            cn, geom, _mad_val, max_dev, sorted_obs)
        records.append({
            "metal_idx": mi,
            "metal_sym": msym,
            "cn_observed": cn,
            "geometry_class": geom,
            "n_violations": len(violations),
            "max_dev_angle": round(max_dev, 2),
            "mean_abs_dev": _mad_val,
            "violations": violations,
            "decoordinated": False,
            # Independent realism verdict (GATE-0 blindspot fix): a usable
            # pass/flag that does NOT depend on the per-pair angle_tol.
            "realism_flag": realism_flag,
            "realism_reason": realism_reason,
            "donors": donor_details,
            "spurious_neighbors": spurious_details,
        })
    return records


def _ideal_class_label(ideal_deg: float) -> str:
    """Coarse human-readable bucket."""
    if ideal_deg < 80:
        return "cis-narrow"     # 72° pent-bipyr eq-eq, 73.7° dodec
    if ideal_deg < 100:
        return "cis-90"         # Oh, Sq-planar, Sq-pyr cis
    if ideal_deg < 130:
        return "cis-120"        # trig-planar, trig-bipyr eq-eq, Td
    if ideal_deg < 160:
        return "diag-145"       # antiprism / pentagonal eq2-neighbour
    return "trans-180"


# ---- Archive scanning -------------------------------------------------------

def _file_class(name: str) -> str:
    """Coarse chemistry class from filename — 5-class system.

    Returns one of ``no_metal``/``sigma``/``hapto``/``multi-sigma``/
    ``multi-hapto``.  Pure filename heuristic — no SMILES context here.
    Mirrors ``find_topology_loss.class_of`` filename branch.
    """
    stem = name[:-4] if name.endswith(".xyz") else name
    if stem.startswith(("D-", "D2-", "D3-")):
        return "hapto"
    if "hapto" in stem.lower():
        return "hapto"
    if stem.startswith("X10"):
        return "sigma"
    import re as _re
    m = _re.match(r"^(0?\d{1,3})", stem)
    if m:
        try:
            n = int(m.group(1))
            if 1 <= n <= 9:
                return "sigma"
            return "multi-sigma"
        except ValueError:
            return "sigma"
    return "sigma"


def scan_archive(arch_dir: Path, output: Optional[Path] = None,
                 default_tol: float = 10.0) -> dict:
    files = sorted(f for f in arch_dir.glob("*.xyz") if f.stat().st_size > 0)
    if output is None:
        output = arch_dir.parent / f"{arch_dir.name}_coordgeom.jsonl"

    n_files = len(files)
    by_class: Dict[str, dict] = {}      # file-class -> {n_files,sum_max_dev,n_clean,...}
    geom_counts: Dict[str, Dict[str, int]] = {}   # file-class -> {geom_name: count}
    per_file_max: List[Tuple[str, float, str]] = []  # (filename, worst_max_dev, worst_geom)
    n_decoord = 0                       # total decoordinated metal records (NEW)
    n_files_decoord = 0                 # files with >=1 decoordinated metal (NEW)
    n_realism_flag = 0                  # total realism-flagged metal records
    n_files_realism_flag = 0            # files with >=1 realism-flagged metal
    realism_offenders: List[Tuple[str, str, int, str]] = []  # (file,geom,cn,reason)

    with output.open("w") as out:
        for f in files:
            fclass = _file_class(f.name)
            bc = by_class.setdefault(fclass, {
                "n_files": 0, "sum_max_dev": 0.0,
                "n_files_clean": 0, "n_records": 0,
                "n_files_seen": 0,
            })
            gc = geom_counts.setdefault(fclass, {})

            file_max_dev = 0.0
            worst_geom = "n/a"
            file_clean = True
            n_records_in_file = 0
            file_has_decoord = False
            file_has_realism_flag = False
            file_realism_reason = ""

            for header, atoms in parse_multiframe_xyz(f):
                recs = analyze_frame(atoms, default_tol=default_tol)
                for r in recs:
                    n_records_in_file += 1
                    out.write(json.dumps({
                        "file": f.name,
                        "header": header,
                        **r,
                    }) + "\n")
                    if r["n_violations"] > 0:
                        file_clean = False
                    if r.get("realism_flag"):
                        # The independent realism verdict — unrealistic
                        # coordination geometry → flips the file dirty.
                        n_realism_flag += 1
                        file_clean = False
                        if not file_has_realism_flag:
                            file_has_realism_flag = True
                            file_realism_reason = r.get("realism_reason", "")
                    if r.get("decoordinated"):
                        # Decoordination is a positive, counted defect: it
                        # flips the file dirty and increments the aggregate.
                        n_decoord += 1
                        file_has_decoord = True
                        file_clean = False
                    if abs(r["max_dev_angle"]) > abs(file_max_dev):
                        file_max_dev = r["max_dev_angle"]
                        worst_geom = r["geometry_class"]
                    g = r["geometry_class"]
                    gc[g] = gc.get(g, 0) + 1

            bc["n_files_seen"] += 1
            if file_has_decoord:
                n_files_decoord += 1
            if file_has_realism_flag:
                n_files_realism_flag += 1
                realism_offenders.append(
                    (f.name, worst_geom, 0, file_realism_reason))
            if n_records_in_file > 0:
                bc["n_files"] += 1
                bc["sum_max_dev"] += abs(file_max_dev)
                bc["n_records"] += n_records_in_file
                if file_clean:
                    bc["n_files_clean"] += 1
                per_file_max.append((f.name, file_max_dev, worst_geom))

    # build aggregate rows
    rows = []
    for cls, bc in sorted(by_class.items()):
        n = max(1, bc["n_files"])
        # top geom for this class
        gc = geom_counts.get(cls, {})
        top_geom = max(gc.items(), key=lambda kv: kv[1])[0] if gc else "n/a"
        rows.append({
            "class": cls,
            "n_files": bc["n_files"],
            "n_records": bc["n_records"],
            "mean_max_dev": round(bc["sum_max_dev"] / n, 2),
            "pct_files_clean": round(100.0 * bc["n_files_clean"] / n, 1),
            "top_geom": top_geom,
        })

    per_file_max.sort(key=lambda r: abs(r[1]), reverse=True)
    return {
        "archive": str(arch_dir),
        "n_files": n_files,
        "by_class": rows,
        "top_offenders": per_file_max[:10],
        # NEW decoordination aggregate scalars: number of metal records with
        # cn<2 in a genuine complex (positive defect) and number of affected
        # files. These flip previously-"clean" decoordinated files to dirty.
        "coord_geom_n_decoord": n_decoord,
        "coord_geom_n_files_decoord": n_files_decoord,
        # NEW realism verdict (GATE-0 blindspot fix): number of metal records
        # whose coordination geometry is unrealistic per the independent
        # CShM-like verdict (NOT governed by the per-pair angle_tol), and the
        # number of affected files.  This is the metric that was SILENT before.
        "coord_geom_n_realism_flag": n_realism_flag,
        "coord_geom_n_files_realism_flag": n_files_realism_flag,
        "coord_geom_realism_offenders": realism_offenders[:15],
        "jsonl_path": str(output),
    }


# ---- CLI --------------------------------------------------------------------

def main() -> int:
    ap = argparse.ArgumentParser(
        description="Coordination-geometry realism detector (per metal, per frame)")
    ap.add_argument("archive", help="xyz archive directory (multi-frame XYZ)")
    ap.add_argument("--output", type=str, default=None,
                    help="Output JSONL path (default: <archive>_coordgeom.jsonl)")
    ap.add_argument("--tol", type=float, default=10.0,
                    help="Per-angle deviation tolerance in degrees (default 10°)")
    args = ap.parse_args()

    p = Path(args.archive)
    if not p.is_dir():
        print(f"ERROR: {p} is not a directory", file=sys.stderr)
        return 2
    out = Path(args.output) if args.output else None
    res = scan_archive(p, output=out, default_tol=args.tol)

    print()
    print(f"=== Coord-geometry realism :: {Path(res['archive']).name} ===")
    print(f"files scanned: {res['n_files']}    JSONL: {res['jsonl_path']}")
    print(f"coord_geom_n_decoord: {res['coord_geom_n_decoord']}   "
          f"coord_geom_n_files_decoord: {res['coord_geom_n_files_decoord']}")
    print(f"coord_geom_n_realism_flag: {res['coord_geom_n_realism_flag']}   "
          f"coord_geom_n_files_realism_flag: {res['coord_geom_n_files_realism_flag']}")
    print()
    # markdown table
    print("| Klasse | n_files | n_records | mean_max_dev | %files_clean | top_geom |")
    print("|---|---:|---:|---:|---:|---|")
    for r in res["by_class"]:
        print(f"| {r['class']} | {r['n_files']} | {r['n_records']} | "
              f"{r['mean_max_dev']:.2f}° | {r['pct_files_clean']:.1f}% | "
              f"{r['top_geom']} |")

    print()
    print(f"--- top-10 worst-deviating files ---")
    for name, dev, geom in res["top_offenders"]:
        print(f"  {name:<60} max_dev={dev:+7.2f}°   geom={geom}")
    print()
    print(f"--- realism-flagged files (sample) ---")
    for name, geom, _cn, reason in res["coord_geom_realism_offenders"]:
        print(f"  {name:<40} geom={geom:<12} {reason}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
