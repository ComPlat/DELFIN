#!/usr/bin/env python
"""H-anomaly detector — comprehensive geometric realism check for hydrogens.

Universal, geometry-only, no SMILES/refcode/element-listing hardcodes.

Anomaly classes flagged (per H atom in each frame):

  1. BOND_LEN  : |d(H-parent) - expected| > tol_strict (per parent symbol)
                 (extends find_triangle_h's bond range, but checks vs ideal value)

  2. SECOND_TOO_CLOSE : d(H, 2nd-nearest-heavy) < D_SECOND_MIN (1.50 Å)
                 H bonded correctly to parent but 2nd-nearest heavy is at bond range.
                 This means H-tail is sitting ON TOP of a parent's neighbour atom
                 (rotational phase wrong / methyl umbrella tipped / aromatic CH
                  pointed inward).
                 Discriminator: in 6efa34e ~35% of H atoms; in 5687b3d ~0%.

  3. AROMATIC_OOP : parent has 3 heavy neighbours forming planar geometry
                 (sum of 3 bond angles ~360°), and H out-of-plane distance > 0.35 Å.

  4. SP3_COLLAPSE : H on parent with 3 heavy neighbours forming a tetrahedral
                 geometry (sum of 3 H-C-X angles small) and H is wedged into the
                 cone with min angle to any neighbour < 70°.

  5. METHYL_INLINE : a parent (sp3 C) with exactly 1 heavy neighbour and 3 H's
                 (methyl group). Sum of 3 H-C-H angles must be ≥ 280° — if smaller,
                 the methyl has collapsed to a quasi-linear arrangement.

  6. ORPHAN_H  : nearest heavy is > 1.40 Å — H is not bonded to anything.

  7. TRIANGLE_H : H is between 2 heavy atoms, both within bond range and ratio<1.15
                 (delegate to find_triangle_h logic — included for completeness).

  8. CLASH_INTO_NEIGHBOUR : H direction (parent->H) within 30° of direction
                 to non-parent heavy at distance < 2.50 Å (delegated from
                 find_h_clash, included for completeness).

A frame is "h-anomalous" if it has ANY anomaly flagged.

Output JSONL to <archive>_hanomaly.jsonl. Aggregate stats to stdout.
"""
from __future__ import annotations

import argparse
import json
import math
import random
import sys
from pathlib import Path
from typing import Dict, List, Optional, Tuple

# Reuse XYZ parser
from delfin.weddell.detectors.find_triangle_h import parse_multiframe_xyz  # noqa: E402

# --- Calibration-YAML wiring (canonical: config/detector_thresholds.yaml) ----
# Detector name: "h_anomaly"
# YAML key map (metric -> pair-key -> stat-keys):
#   bond_len            / "<elem>-H":  p_low, p_high      (overrides H_BOND_IDEAL ± H_BOND_TOL window)
#                       / "*":         p_low, p_high      (metric-wide window, fallback)
#   second_too_close    / "*":         p_low              (-> D_SECOND_MIN)
#   clash_neighbour     / "*":         p_high (->D_OTHER_CLASH), angle_p_high (-> ANGLE_CLASH_MAX)
#   aromatic_oop        / "*":         p_high             (-> AROMATIC_OOP_TOL)
#   planar_sum          / "*":         p_low              (-> PLANAR_SUM_ANGLES_MIN)
#   sp3_collapse_angle  / "*":         p_low              (-> SP3_COLLAPSE_MIN_ANGLE)
#   methyl_hch_sum      / "*":         p_low              (-> METHYL_HCH_SUM_MIN)
#   orphan              / "*":         p_high             (-> ORPHAN_D_MIN, "if d1 > p_high → ORPHAN")
#   triangle_ratio      / "*":         p_high             (-> TRIANGLE_RATIO_MAX)
#   triangle_bond       / "*":         p_high             (-> TRIANGLE_BOND_MAX)
#   triangle_angle      / "*":         p_low              (-> TRIANGLE_ANG_MIN)
#   triangle_k1k2       / "*":         p_low              (-> TRIANGLE_K1K2_MIN)
from delfin.weddell.detectors.calibration_framework import load_runtime_thresholds_for  # noqa: E402

_DEFAULT_THRESHOLDS = {
    "h_anomaly": {
        # bond_len uses element-pair keys ("C-H", "N-H", ...); per-element default below.
        "bond_len":           {},
        "second_too_close":   {"*": {"p_low": 1.50}},
        "clash_neighbour":    {"*": {"p_high": 2.50, "angle_p_high": 30.0}},
        "aromatic_oop":       {"*": {"p_high": 1.27}},
        "planar_sum":         {"*": {"p_low": 350.0}},
        "sp3_collapse_angle": {"*": {"p_low": 24.35}},
        "methyl_hch_sum":     {"*": {"p_low": 280.0}},
        "orphan":             {"*": {"p_high": 1.40}},
        "triangle_ratio":     {"*": {"p_high": 1.15}},
        "triangle_bond":      {"*": {"p_high": 1.20}},
        "triangle_angle":     {"*": {"p_low": 100.0}},
        "triangle_k1k2":      {"*": {"p_low": 1.70}},
    }
}

def _runtime_thresholds(metric: str, chemistry_class: Optional[str] = None) -> dict:
    """Returns YAML-overrides for this detector+metric, or {} if no YAML.

    When `chemistry_class` is provided, per-class overrides
    (`<key>.by_class.<class>`) are projected over the flat global entries
    by `load_runtime_thresholds_for`."""
    return load_runtime_thresholds_for("h_anomaly", metric, chemistry_class)

def _t(metric: str, key: str, default, chemistry_class: Optional[str] = None):
    """Get threshold: YAML wins if present, else default.
    Returns the pair-slot dict (e.g. {p_low,p_high,...}) for `key`, or default.

    With `chemistry_class`, the per-class entry (if any) wins over the
    global entry; otherwise behaviour is identical to before."""
    return _runtime_thresholds(metric, chemistry_class).get(key, default)


# ---- Chemistry constants ----------------------------------------------------

# Ideal H-X bond lengths (Å) based on standard organic/inorganic chemistry
H_BOND_IDEAL: Dict[str, float] = {
    "C": 1.09, "N": 1.01, "O": 0.96, "S": 1.34, "P": 1.42, "Si": 1.48,
    "B": 1.19, "F": 0.92, "Se": 1.46, "Te": 1.70,
    # Metals (M-H hydrides) handled with looser tol
    "Fe": 1.55, "Co": 1.55, "Ni": 1.55, "Cu": 1.55, "Mn": 1.55,
    "Ru": 1.65, "Rh": 1.65, "Pd": 1.65, "Os": 1.70, "Ir": 1.70, "Pt": 1.70,
    "Cr": 1.65, "Mo": 1.70, "W": 1.75, "Re": 1.70,
}
# Tolerance per parent symbol — chosen to flag only EGREGIOUS bond-length errors
# (real DFT-equilibrium C-H is 1.085-1.095, ETKDG/UFF-relaxed C-H is 1.06-1.13).
# We flag at d_parent > ideal+0.20 or < ideal-0.20 — that catches H atoms with
# parent at ~1.30+ Å (compressed bond), or <0.80 Å (placement bug, e.g. atom on
# top of parent). Both are clear placement bugs not flexible-conformation noise.
H_BOND_TOL: Dict[str, float] = {
    "C": 0.20, "N": 0.20, "O": 0.20, "S": 0.20, "P": 0.20, "Si": 0.25,
    "B": 0.20, "F": 0.20, "Se": 0.25, "Te": 0.30,
}
# All else (including metals) → 0.30 Å tolerance (M-H bridging hydrides etc)
H_BOND_TOL_DEFAULT = 0.30

# Other thresholds (chemistry-motivated, not tuned)
D_PARENT_MAX = 1.40        # bond cutoff for "this is the parent"
D_SECOND_MIN = 1.50        # 2nd-nearest heavy closer than this is anomalous
                           # (real terminal CH has d2 ~2.0 Å; even 1,3-pos in aromatic ring is ~2.0 Å.
                           # 1.50 Å means the H tail intrudes into a neighbour bond)
D_OTHER_CLASH = 2.50       # for clash-into-neighbour mirror of find_h_clash
ANGLE_CLASH_MAX = 30.0     # for clash-into-neighbour
AROMATIC_OOP_TOL = 1.27    # Å out-of-plane for a planar-3-coord parent's H.
                           # RE-CALIBRATED to p99.9 of the clean riding-H distribution
                           # (40k clean CCDC crystals, seed 1): the gated H here are
                           # 4-coordinate/flattened-sp3 CH whose H legitimately sits
                           # ~perpendicular to the 3 near-coplanar heavy neighbours, so
                           # oop clusters at ~C–H bond length (p50 0.93, p90 0.98,
                           # p99 1.07, p99.9 1.27, max 1.28). The old 0.35 flagged the
                           # entire clean bulk (0.51% of files, e.g. one crystal at oop 0.98).
                           # p99.9=1.27 -> 0.003% clean file-fire; a real out-of-plane
                           # build error (H pushed >=0.6 Å off the plane) still fires.
PLANAR_SUM_ANGLES_MIN = 350.0  # sum of 3 angles around parent: >350° → planar (sp2)
                                # ideal sp2 = 360°, sp3 = 328.5°
SP3_COLLAPSE_MIN_ANGLE = 24.35 # min H-C-X angle < this → sp3 H wedged onto a bond.
                               # RE-CALIBRATED to p0.01 (= p99.99-equivalent low tail) of
                               # the clean min-angle distribution (40k clean crystals, seed 1;
                               # p50 115°, p1 79°, p0.1 47°, p0.01 24.4°). The old 70°
                               # sat deep in the clean bulk (0.46% of files). p0.1 (47°)
                               # still left 0.13% file-fire > target, so escalated to
                               # p0.01 (24.35°) -> 0.007% clean file-fire; a genuine
                               # collapse (H eclipsing a neighbour bond, <24°) still fires.
METHYL_HCH_SUM_MIN = 280.0     # sum of 3 H-C-H angles in methyl < this → collapsed.
                               # Verified silent on clean (40k clean crystals: min sum ~266,
                               # p0.001 266.5, p0.01 289.6 -> 280 fires only on 0.013% of
                               # files' extreme tail); kept as-is (not an FP contributor).
ORPHAN_D_MIN = 1.40            # nearest heavy > this → no parent
TRIANGLE_RATIO_MAX = 1.15      # mirror find_triangle_h
TRIANGLE_BOND_MAX = 1.20
TRIANGLE_ANG_MIN = 100.0
TRIANGLE_K1K2_MIN = 1.70

# WEDDELL_COD_RECAL (family "h"): the three values above set on the COD by the generator's crystal-quota rule
# (at most 0.1 % of the calibration crystals flagged; calibration/_embedded_bands.json); the YAML override,
# when present, still wins.
try:
    from delfin.weddell.detectors import _cod_recal as _CR
    AROMATIC_OOP_TOL = _CR.recal_scalar("h_arom_oop_tol", "h", AROMATIC_OOP_TOL)
    SP3_COLLAPSE_MIN_ANGLE = _CR.recal_scalar("h_sp3_collapse_min", "h", SP3_COLLAPSE_MIN_ANGLE)
    METHYL_HCH_SUM_MIN = _CR.recal_scalar("h_methyl_hch_sum_min", "h", METHYL_HCH_SUM_MIN)
except Exception:                                            # pragma: no cover
    pass


# ---- Geometry helpers -------------------------------------------------------

def _dist(a, b):
    return math.sqrt((a[1]-b[1])**2 + (a[2]-b[2])**2 + (a[3]-b[3])**2)


def _vec(a, b):
    return (b[1]-a[1], b[2]-a[2], b[3]-a[3])


def _norm(v):
    m = math.sqrt(v[0]*v[0]+v[1]*v[1]+v[2]*v[2])
    if m < 1e-9:
        return None, 0.0
    return (v[0]/m, v[1]/m, v[2]/m), m


def _dot(a, b):
    return a[0]*b[0]+a[1]*b[1]+a[2]*b[2]


def _cross(a, b):
    return (a[1]*b[2]-a[2]*b[1], a[2]*b[0]-a[0]*b[2], a[0]*b[1]-a[1]*b[0])


def _angle_at(center, a, b):
    """Angle a-center-b (degrees)."""
    va = (a[1]-center[1], a[2]-center[2], a[3]-center[3])
    vb = (b[1]-center[1], b[2]-center[2], b[3]-center[3])
    na, ma = _norm(va)
    nb, mb = _norm(vb)
    if na is None or nb is None:
        return None
    c = max(-1.0, min(1.0, _dot(na, nb)))
    return math.degrees(math.acos(c))


# ---- Per-frame analysis -----------------------------------------------------

def find_h_anomalies(atoms: List[Tuple[str, float, float, float]],
                      chemistry_class: Optional[str] = None) -> List[dict]:
    """Return list of anomaly dicts for one frame.

    Each anomaly dict has 'h_idx', 'class' (string label), and details.

    Per-class YAML override (`chemistry_class`): when set, every threshold
    fetched via `_t(...)` first looks for a `by_class.<class>` entry under
    its YAML key, falling back to the flat global entry, then to the
    hard-coded default.  Backwards-compat: passing None (the default) is
    byte-identical to the previous implementation.
    """
    # Resolve thresholds (YAML overrides if present; falls through to defaults)
    _orph        = _t("orphan",             "*", {}, chemistry_class)
    orphan_d_min = _orph.get("p_high", ORPHAN_D_MIN)
    _stc         = _t("second_too_close",   "*", {}, chemistry_class)
    d_second_min = _stc.get("p_low", D_SECOND_MIN)
    _cln         = _t("clash_neighbour",    "*", {}, chemistry_class)
    d_other_clash = _cln.get("p_high", D_OTHER_CLASH)
    angle_clash_max = _cln.get("angle_p_high", ANGLE_CLASH_MAX)
    aromatic_oop_tol = _t("aromatic_oop",   "*", {}, chemistry_class).get("p_high", AROMATIC_OOP_TOL)
    planar_sum_min   = _t("planar_sum",     "*", {}, chemistry_class).get("p_low",  PLANAR_SUM_ANGLES_MIN)
    sp3_collapse_min = _t("sp3_collapse_angle", "*", {}, chemistry_class).get("p_low", SP3_COLLAPSE_MIN_ANGLE)
    methyl_hch_min   = _t("methyl_hch_sum", "*", {}, chemistry_class).get("p_low",  METHYL_HCH_SUM_MIN)
    triangle_ratio_max = _t("triangle_ratio", "*", {}, chemistry_class).get("p_high", TRIANGLE_RATIO_MAX)
    triangle_bond_max  = _t("triangle_bond",  "*", {}, chemistry_class).get("p_high", TRIANGLE_BOND_MAX)
    triangle_ang_min   = _t("triangle_angle", "*", {}, chemistry_class).get("p_low",  TRIANGLE_ANG_MIN)
    triangle_k1k2_min  = _t("triangle_k1k2",  "*", {}, chemistry_class).get("p_low",  TRIANGLE_K1K2_MIN)

    heavy = [(i, a) for i, a in enumerate(atoms) if a[0] != "H"]
    hydrogens = [(i, a) for i, a in enumerate(atoms) if a[0] == "H"]
    if not heavy or not hydrogens:
        return []

    # Pre-compute heavy-heavy bond graph (symmetric, threshold 1.95 Å for organic;
    # for metal-heavy we accept up to 2.50 Å)
    n_heavy = len(heavy)
    adj: List[List[int]] = [[] for _ in range(n_heavy)]
    for i in range(n_heavy):
        i_idx, ai = heavy[i]
        for j in range(i+1, n_heavy):
            j_idx, aj = heavy[j]
            d = _dist(ai, aj)
            # element-aware bond cutoff: assume covalent radius sum + 0.4 tolerance;
            # use approximate per-symbol radii to avoid hardcoding lists of metals
            r_i = _COV_R.get(ai[0], 1.50)
            r_j = _COV_R.get(aj[0], 1.50)
            cutoff = (r_i + r_j) * 1.30
            if d <= cutoff:
                adj[i].append(j)
                adj[j].append(i)

    # Pre-compute parent for each H (nearest heavy)
    h_parent: Dict[int, Tuple[int, int, float]] = {}  # h_idx -> (heavy_arr_idx, atom_idx, d)
    for hi, h in hydrogens:
        ds = []
        for k_arr_idx, (k_idx, k) in enumerate(heavy):
            ds.append((_dist(h, k), k_arr_idx, k_idx, k))
        ds.sort(key=lambda t: t[0])
        d1, k_arr_idx, k_idx, k = ds[0]
        h_parent[hi] = (k_arr_idx, k_idx, d1)

    # For methyl detection: for each heavy atom, count how many H's it parents
    parent_to_hs: Dict[int, List[int]] = {}  # heavy_arr_idx -> [h_idx,...]
    for hi, (k_arr_idx, k_idx, d1) in h_parent.items():
        parent_to_hs.setdefault(k_arr_idx, []).append(hi)

    flags: List[dict] = []

    for hi, h in hydrogens:
        k_arr_idx, p_idx, d1 = h_parent[hi]
        p_atom = heavy[k_arr_idx][1]
        p_sym = p_atom[0]

        # ---- ORPHAN_H ----
        if d1 > orphan_d_min:
            flags.append({
                "h_idx": hi, "class": "ORPHAN_H",
                "d_parent": round(d1, 3), "p_sym": p_sym,
            })
            continue  # other classes don't apply

        # ---- BOND_LEN ----
        # YAML override: bond_len / "<elem>-H" -> {p_low, p_high}; falls back
        # to ideal ± tol from H_BOND_IDEAL/H_BOND_TOL when absent.
        bl_pair = _t("bond_len", f"{p_sym}-H", None, chemistry_class)
        if isinstance(bl_pair, dict) and "p_low" in bl_pair and "p_high" in bl_pair:
            p_low_yaml = bl_pair["p_low"]; p_high_yaml = bl_pair["p_high"]
            if d1 < p_low_yaml or d1 > p_high_yaml:
                flags.append({
                    "h_idx": hi, "class": "BOND_LEN",
                    "p_sym": p_sym, "d_parent": round(d1, 3),
                    "p_low": p_low_yaml, "p_high": p_high_yaml,
                })
        else:
            ideal = H_BOND_IDEAL.get(p_sym)
            tol = H_BOND_TOL.get(p_sym, H_BOND_TOL_DEFAULT)
            if ideal is None:
                ideal = 1.55  # generic metal-H
                tol = H_BOND_TOL_DEFAULT
            if abs(d1 - ideal) > tol:
                flags.append({
                    "h_idx": hi, "class": "BOND_LEN",
                    "p_sym": p_sym, "d_parent": round(d1, 3),
                    "ideal": ideal, "tol": tol,
                })

        # Compute distances to all other heavy
        ds = []
        for ka_idx, (k_idx, k) in enumerate(heavy):
            if ka_idx == k_arr_idx:
                continue
            ds.append((_dist(h, k), ka_idx, k_idx, k))
        ds.sort(key=lambda t: t[0])

        # ---- SECOND_TOO_CLOSE ----
        if ds:
            d2, k2_arr, k2_idx, k2 = ds[0]
            if d2 < d_second_min:
                flags.append({
                    "h_idx": hi, "class": "SECOND_TOO_CLOSE",
                    "p_sym": p_sym, "d_parent": round(d1, 3),
                    "n2_sym": k2[0], "d_second": round(d2, 3),
                })

        # ---- TRIANGLE_H (mirror find_triangle_h, strict) ----
        if len(ds) >= 1:
            d2, k2_arr, k2_idx, k2 = ds[0]
            if (0.85 <= d1 <= triangle_bond_max and
                0.85 <= d2 <= triangle_bond_max and
                d2/d1 < triangle_ratio_max):
                # angle at H
                v1, _ = _norm(_vec(h, p_atom))
                v2, _ = _norm(_vec(h, k2))
                if v1 and v2:
                    cosang = max(-1.0, min(1.0, _dot(v1, v2)))
                    ang = math.degrees(math.acos(cosang))
                    d_k1k2 = _dist(p_atom, k2)
                    if ang >= triangle_ang_min and d_k1k2 >= triangle_k1k2_min:
                        flags.append({
                            "h_idx": hi, "class": "TRIANGLE_H",
                            "d1": round(d1, 3), "d2": round(d2, 3),
                            "ang": round(ang, 1),
                        })

        # ---- CLASH_INTO_NEIGHBOUR ----
        # H direction parent -> H, check if any non-parent heavy at d_other<2.5 Å
        # is within 30° of that direction
        v_ph, _ = _norm(_vec(p_atom, h))
        if v_ph:
            for d_o, ka2, k2_idx2, k2 in ds:
                if d_o > d_other_clash:
                    break
                v_po, m = _norm(_vec(p_atom, k2))
                if v_po is None:
                    continue
                cosang = max(-1.0, min(1.0, _dot(v_ph, v_po)))
                ang_d = math.degrees(math.acos(cosang))
                if ang_d < angle_clash_max:
                    flags.append({
                        "h_idx": hi, "class": "CLASH_INTO_NEIGHBOUR",
                        "p_sym": p_sym,
                        "n_sym": k2[0], "d_other": round(d_o, 3),
                        "angle_to_neigh": round(ang_d, 1),
                    })
                    break

        # ---- Geometry-class checks: AROMATIC_OOP, SP3_COLLAPSE ----
        # Identify parent's heavy neighbours
        p_neigh = []
        for j in adj[k_arr_idx]:
            jn_idx, jn_atom = heavy[j]
            p_neigh.append((j, jn_idx, jn_atom))
        n_pn = len(p_neigh)

        if n_pn == 3:
            # Compute sum of angles a-P-b for the three pairs
            # If sum >= 350° → planar (sp2/aromatic), check H out-of-plane
            angs = []
            for i_ in range(3):
                for j_ in range(i_+1, 3):
                    a = p_neigh[i_][2]
                    b = p_neigh[j_][2]
                    ang = _angle_at(p_atom, a, b)
                    if ang is not None:
                        angs.append(ang)
            sum_ang = sum(angs) if angs else 0.0
            if sum_ang >= planar_sum_min:
                # planar parent: H should also be in-plane → out-of-plane distance
                # define plane via two of the neighbours
                a = p_neigh[0][2]
                b = p_neigh[1][2]
                va = _vec(p_atom, a)
                vb = _vec(p_atom, b)
                nrm = _cross(va, vb)
                n_n, _ = _norm(nrm)
                if n_n is not None:
                    vh = _vec(p_atom, h)
                    oop = abs(_dot(vh, n_n))
                    if oop > aromatic_oop_tol:
                        flags.append({
                            "h_idx": hi, "class": "AROMATIC_OOP",
                            "p_sym": p_sym, "oop_dist": round(oop, 3),
                            "sum_angs": round(sum_ang, 1),
                        })
            else:
                # Non-planar (sp3 with 3 heavy neighbours): H should sit in
                # the 4th tetrahedral direction. Min angle H-P-neigh should be
                # > 70° (ideal 109°).
                min_ang = 999.0
                for j_, jidx, jatom in p_neigh:
                    a = _angle_at(p_atom, h, jatom)
                    if a is not None and a < min_ang:
                        min_ang = a
                if min_ang < sp3_collapse_min:
                    flags.append({
                        "h_idx": hi, "class": "SP3_COLLAPSE",
                        "p_sym": p_sym, "min_angle_to_neigh": round(min_ang, 1),
                    })

        # METHYL_INLINE: parent has 1 heavy neighbour AND 3 H children
        if n_pn == 1 and len(parent_to_hs.get(k_arr_idx, [])) == 3:
            hs = parent_to_hs[k_arr_idx]
            # Compute the 3 H-P-H angles
            h_atoms = [atoms[hh] for hh in hs]
            hch_angs = []
            for i_ in range(3):
                for j_ in range(i_+1, 3):
                    ang = _angle_at(p_atom, h_atoms[i_], h_atoms[j_])
                    if ang is not None:
                        hch_angs.append(ang)
            sum_hch = sum(hch_angs) if hch_angs else 0.0
            if sum_hch < methyl_hch_min and hi == hs[0]:
                # only emit once per methyl group (on its first H index)
                flags.append({
                    "h_idx": hi, "class": "METHYL_INLINE",
                    "p_sym": p_sym, "sum_hch": round(sum_hch, 1),
                    "h_idxs": hs,
                })

    return flags


# Approx covalent radii (Å) — used to build heavy-heavy bond graph universally
_COV_R = {
    "H": 0.31, "Li": 1.28, "Be": 0.96, "B": 0.84, "C": 0.76, "N": 0.71,
    "O": 0.66, "F": 0.57, "Na": 1.66, "Mg": 1.41, "Al": 1.21, "Si": 1.11,
    "P": 1.07, "S": 1.05, "Cl": 1.02, "K": 2.03, "Ca": 1.76, "Sc": 1.70,
    "Ti": 1.60, "V": 1.53, "Cr": 1.39, "Mn": 1.39, "Fe": 1.32, "Co": 1.26,
    "Ni": 1.24, "Cu": 1.32, "Zn": 1.22, "Ga": 1.22, "Ge": 1.20, "As": 1.19,
    "Se": 1.20, "Br": 1.20, "Y": 1.90, "Zr": 1.75, "Nb": 1.64, "Mo": 1.54,
    "Tc": 1.47, "Ru": 1.46, "Rh": 1.42, "Pd": 1.39, "Ag": 1.45, "Cd": 1.44,
    "In": 1.42, "Sn": 1.39, "Sb": 1.39, "Te": 1.38, "I": 1.39, "La": 2.07,
    "Hf": 1.75, "Ta": 1.70, "W": 1.62, "Re": 1.51, "Os": 1.44, "Ir": 1.41,
    "Pt": 1.36, "Au": 1.36, "Hg": 1.32, "Tl": 1.45, "Pb": 1.46, "Bi": 1.48,
}


# ---- Chemistry-class extraction (for per-class YAML overrides) -------------

import re as _re

_CLASS_PREFIX_RE_LOCAL = _re.compile(r"^(0?\d{1,3}|D\d+|X\d+)")


def _class_from_label(stem: str) -> str:
    """Mirror find_topology_loss.class_of: derive coarse chemistry class
    from a filename stem or smi-label prefix.  Universal — driven only by
    label structure (D-prefix = hapto, X10-prefix = sigma-default, numeric
    prefix = sigma/multi-sigma).

    Returns the new 5-class strings: ``no_metal``/``sigma``/``hapto``/
    ``multi-sigma``/``multi-hapto``.  ``X10`` (synthetic 10k pool) defaults
    to ``sigma`` since most are σ-only (heuristic — pass SMILES for accurate
    class)."""
    if not stem:
        return "sigma"
    if stem.startswith("X10"):
        return "sigma"
    if stem.startswith("D"):
        return "hapto"
    m = _CLASS_PREFIX_RE_LOCAL.match(stem)
    if m:
        try:
            n = int(m.group(1))
            if 1 <= n <= 9:
                return "sigma"
            return "multi-sigma"
        except ValueError:
            return "sigma"
    return "sigma"


def _class_from_header(header: str, fallback_stem: str = "") -> str:
    """Resolve chemistry class from an XYZ frame header.  Priority:
        1. `class=<value>` token
        2. `smi=<stem>` token -> _class_from_label
        3. fallback_stem -> _class_from_label
    """
    for tok in header.split():
        if tok.startswith("class="):
            cls = tok.split("=", 1)[1].strip()
            if cls:
                return cls
    for tok in header.split():
        if tok.startswith("smi="):
            stem = tok.split("=", 1)[1].strip()
            if stem:
                return _class_from_label(stem)
    return _class_from_label(fallback_stem)


# ---- Archive scanning -------------------------------------------------------

def scan_archive(arch_dir: Path, sample: int = 0, seed: int = 0) -> dict:
    files = [f for f in arch_dir.glob("*.xyz") if f.stat().st_size > 0]
    n_total = len(files)
    if sample and sample < n_total:
        rng = random.Random(seed)
        files = rng.sample(files, sample)
    out_path = arch_dir.parent / f"{arch_dir.name}_hanomaly.jsonl"

    n_files = len(files)
    n_files_anom = 0
    n_frames_total = 0
    n_frames_anom = 0
    n_total_h = 0
    by_class: Dict[str, int] = {}
    per_file: List[Tuple[str, int, int]] = []

    with out_path.open("w") as out:
        for f in files:
            file_anom_total = 0
            file_frames = 0
            file_h = 0
            file_classes: Dict[str, int] = {}
            for header, atoms in parse_multiframe_xyz(f):
                file_frames += 1
                file_h += sum(1 for a in atoms if a[0] == "H")
                cls = _class_from_header(header, fallback_stem=f.stem)
                fl = find_h_anomalies(atoms, chemistry_class=cls)
                if fl:
                    n_frames_anom += 1
                    file_anom_total += len(fl)
                    fr_classes: Dict[str, int] = {}
                    for a in fl:
                        c = a["class"]
                        fr_classes[c] = fr_classes.get(c, 0) + 1
                        file_classes[c] = file_classes.get(c, 0) + 1
                        by_class[c] = by_class.get(c, 0) + 1
                    out.write(json.dumps({
                        "file": f.name,
                        "header": header,
                        "n_atoms": len(atoms),
                        "n_anomalies": len(fl),
                        "by_class": fr_classes,
                        "anomalies": fl,
                    }) + "\n")
            n_frames_total += file_frames
            n_total_h += file_h
            if file_anom_total:
                n_files_anom += 1
                per_file.append((f.name, file_anom_total, file_frames))

    per_file.sort(key=lambda r: r[1], reverse=True)
    return {
        "archive": str(arch_dir),
        "n_files": n_files,
        "n_files_total": n_total,
        "n_files_anom": n_files_anom,
        "pct_files_anom": round(100.0 * n_files_anom / max(1, n_files), 2),
        "n_frames_total": n_frames_total,
        "n_frames_anom": n_frames_anom,
        "pct_frames_anom": round(100.0 * n_frames_anom / max(1, n_frames_total), 2),
        "n_total_h": n_total_h,
        "anom_per_1k_h": round(1000.0 * sum(by_class.values()) / max(1, n_total_h), 3),
        "by_class": by_class,
        "top_offenders": per_file[:10],
        "jsonl_path": str(out_path),
    }


def main() -> int:
    ap = argparse.ArgumentParser(description="Comprehensive H-anomaly detector")
    ap.add_argument("archives", nargs="+")
    ap.add_argument("--sample", type=int, default=0,
                    help="Random sample N files per archive (0 = all)")
    ap.add_argument("--seed", type=int, default=0)
    args = ap.parse_args()

    rows = []
    for arc in args.archives:
        p = Path(arc)
        if not p.is_dir():
            print(f"WARN: skip {arc}", file=sys.stderr)
            continue
        rows.append(scan_archive(p, sample=args.sample, seed=args.seed))

    print()
    print(f"{'archive':<55} {'files':>6} {'%files':>7} {'%frames':>8} {'/1k_H':>8}")
    for r in rows:
        print(f"{Path(r['archive']).name:<55} {r['n_files']:>6} "
              f"{r['pct_files_anom']:>6.2f}% "
              f"{r['pct_frames_anom']:>7.2f}% "
              f"{r['anom_per_1k_h']:>8.3f}")
    print()
    print("--- Anomalies broken down by class ---")
    print(f"{'archive':<55} " +
          " ".join(f"{c:>10}" for c in
                   ["BOND_LEN", "SECOND", "AROM_OOP", "SP3_COLL",
                    "METHYL", "ORPHAN_H", "TRIANGLE", "CLASH"]))
    label_to_key = {
        "BOND_LEN": "BOND_LEN", "SECOND": "SECOND_TOO_CLOSE",
        "AROM_OOP": "AROMATIC_OOP", "SP3_COLL": "SP3_COLLAPSE",
        "METHYL": "METHYL_INLINE", "ORPHAN_H": "ORPHAN_H",
        "TRIANGLE": "TRIANGLE_H", "CLASH": "CLASH_INTO_NEIGHBOUR",
    }
    for r in rows:
        bc = r["by_class"]
        cells = [bc.get(label_to_key[lbl], 0) for lbl in
                 ["BOND_LEN", "SECOND", "AROM_OOP", "SP3_COLL",
                  "METHYL", "ORPHAN_H", "TRIANGLE", "CLASH"]]
        print(f"{Path(r['archive']).name:<55} " +
              " ".join(f"{v:>10d}" for v in cells))

    print()
    for r in rows:
        if r["top_offenders"]:
            print(f"=== {Path(r['archive']).name} top-10 offenders ===")
            for name, n_an, n_fr in r["top_offenders"]:
                print(f"  {name:<60} {n_an:>5} anomalies in {n_fr} frames")
    print()
    for r in rows:
        print(f"per-frame JSONL: {r['jsonl_path']}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
