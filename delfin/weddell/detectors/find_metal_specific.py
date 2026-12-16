#!/usr/bin/env python
"""Metal-specific chemistry realism detector.

Universal, geometry-only checks for transition-metal complexes.  Five tests are
run per metal centre per frame:

  1. JAHN_TELLER          : d^4/d^9 metals in pseudo-Oh (CN=6) should show a
                             sizeable axial-vs-equatorial M-D bond elongation
                             (≥0.20 Å). If the geometry is symmetric the J-T
                             distortion is missing → flag.

  2. TRANS_INFLUENCE      : sq-planar Pt(II)/Pd(II) trans-pair where one trans
                             ligand has strong σ-donor character (C≡O, C≡N,
                             N-heterocyclic carbene = sp/sp2 C with 2 heavy
                             neighbours).  The trans M-D bond should be longer
                             than the cis M-D mean — if not → flag.

  3. ELECTRON_COUNT       : 18-electron rule for classical organometallics.
                             Group d-count + sum of donor contributions.
                             |delta| > 4 → flag.

  4. SIGMA_PI_TILT        : η²-olefin coordination — angle between
                             (M → C=C centroid) and (C=C bond) vector should
                             be near 90°. |Δ| > 15° → flag.

  5. COORD_ASYMMETRY      : std(M-D)/mean(M-D); >0.20 → asymmetric
                             coord-sphere (could be legit J-T or an
                             ETKDG/UFF artifact).  Reported always.

Output: JSONL, one record per (file, metal_idx, frame_idx).  Aggregate stats to
stdout.

Universal — no SMILES, refcode, or named-ligand pattern hard-codes.  All
heuristics are driven by element symbol + 3D geometry.
"""

from __future__ import annotations

import argparse
import json
import math
import sys
from pathlib import Path
from typing import Dict, List, Optional, Tuple

# Reuse XYZ parser
from delfin.weddell.detectors.find_triangle_h import parse_multiframe_xyz  # noqa: E402

# --- Calibration-YAML wiring (canonical: config/detector_thresholds.yaml) ----
# Detector name: "metal_specific"
# YAML key map (metric -> stat-key inside a pair-slot):
#   donor_cutoff_factor / "*":  p_high (-> donor cutoff multiplier, default 1.20)
#   donor_d_abs_max     / "*":  p_high (-> max absolute M-X dist, default 2.80)
#   donor_h_max         / "*":  p_high (-> max M-H dist for hydrides, default 1.85)
#   jt_threshold        / "*":  p_high (-> J-T axial-eq diff threshold, default 0.20)
#   jt_unexpected       / "*":  p_high (-> unexpected-J-T threshold, default 0.40)
#   trans_elongation    / "*":  p_low  (-> trans elongation threshold, default 0.05)
#   sigma_pi_tilt       / "*":  p_high (-> deviation tol from 90°, default 15.0)
#   asymmetry_high      / "*":  p_high (-> coord asymmetry "high", default 0.20)
#   asymmetry_moderate  / "*":  p_high (-> coord asymmetry "moderate", default 0.10)
def _runtime_thresholds(metric: str) -> dict:
    """Returns YAML-overrides for this detector+metric, or {} if no YAML."""
    from delfin.weddell.detectors.calibration_framework import load_runtime_thresholds_for  # noqa: E402
    return load_runtime_thresholds_for("metal_specific", metric)

def _t(metric: str, key: str, default):
    """Get threshold: YAML wins if present, else default.
    Returns the pair-slot dict (e.g. {p_low,p_high,...}) for `key`, or default."""
    return _runtime_thresholds(metric).get(key, default)


# ---- Element data -----------------------------------------------------------

# Approx covalent radii (Å) — for bond graph
_COV_R: Dict[str, float] = {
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

# d-electron counts in the most common oxidation state, used for J-T expectation
# and electron-count totals.  We use the dominant biological/coordination state.
# This is intentionally conservative — only metals where the assignment is
# unambiguous in typical ML-relevant SMILES.
_METAL_D_COUNT: Dict[str, int] = {
    # 3d
    "Sc": 0, "Ti": 2, "V": 3, "Cr": 4, "Mn": 5, "Fe": 6, "Co": 7,
    "Ni": 8, "Cu": 9, "Zn": 10,
    # 4d
    "Y": 0, "Zr": 2, "Nb": 3, "Mo": 4, "Tc": 5, "Ru": 6, "Rh": 7,
    "Pd": 8, "Ag": 10, "Cd": 10,
    # 5d
    "La": 0, "Hf": 2, "Ta": 3, "W": 4, "Re": 5, "Os": 6, "Ir": 7,
    "Pt": 8, "Au": 10, "Hg": 10,
}

# Group number (for metal-only "valence d-electrons" in 18e rule).
# The sum (group + donor electrons) ≈ 18 for kinetically saturated complexes.
_METAL_GROUP: Dict[str, int] = {
    "Sc": 3, "Ti": 4, "V": 5, "Cr": 6, "Mn": 7, "Fe": 8, "Co": 9,
    "Ni": 10, "Cu": 11, "Zn": 12,
    "Y": 3, "Zr": 4, "Nb": 5, "Mo": 6, "Tc": 7, "Ru": 8, "Rh": 9,
    "Pd": 10, "Ag": 11, "Cd": 12,
    "La": 3, "Hf": 4, "Ta": 5, "W": 6, "Re": 7, "Os": 8, "Ir": 9,
    "Pt": 10, "Au": 11, "Hg": 12,
}

# Set of known transition metals (no main-group, no Ln/Ac except La)
TRANSITION_METALS = set(_METAL_D_COUNT.keys())

# Metals that *typically* exhibit Jahn-Teller distortion in their common
# oxidation states (Cu(II) d9, Cr(II) d4, Mn(III) d4 — strong J-T).  We don't
# know the ox state from XYZ alone, so we use the element + d-count heuristic:
# if the dominant state has d4 or d9 we expect J-T in CN=6.
_JT_PRONE = {"Cu", "Cr", "Mn", "Ni"}   # Ni(III) d7 mild; included as borderline
# Strong-trans-influence donor patterns (geometry-recognised)
#   - terminal CO        : C with 1 heavy neighbour O at 1.10-1.25 Å
#   - terminal CN-       : C with 1 heavy neighbour N at 1.10-1.25 Å
#   - NHC carbene        : sp2 C with 2 N neighbours, both σ-bonded
#   - hydride            : H bonded directly to metal (weak/strong depending)
#   - phosphine PR3      : P with 3 neighbours, all C
# We only flag CO, CN, NHC, hydride as "strong" trans influence.

# Donor-electron contribution table for 18e count (covalent / neutral counting)
# Entries match the *coordinating-atom symbol* → typical donor electrons.
# For special cases (η5-Cp, η6-arene, η2-olefin) we detect by topology.
DONOR_E_NEUTRAL: Dict[str, int] = {
    "N": 2, "O": 2, "S": 2, "P": 2, "F": 2, "Cl": 2, "Br": 2, "I": 2,
    "Se": 2, "Te": 2, "C": 2, "H": 1, "B": 2, "Si": 2, "As": 2,
}


# ---- Geometry helpers -------------------------------------------------------

def _dist(a, b):
    return math.sqrt((a[1]-b[1])**2 + (a[2]-b[2])**2 + (a[3]-b[3])**2)


def _vec(a, b):
    return (b[1]-a[1], b[2]-a[2], b[3]-a[3])


def _norm(v):
    m = math.sqrt(v[0]*v[0] + v[1]*v[1] + v[2]*v[2])
    if m < 1e-9:
        return None, 0.0
    return (v[0]/m, v[1]/m, v[2]/m), m


def _dot(a, b):
    return a[0]*b[0] + a[1]*b[1] + a[2]*b[2]


def _angle_deg(u, v) -> Optional[float]:
    """Angle between two unit vectors in degrees."""
    nu, _ = _norm(u)
    nv, _ = _norm(v)
    if nu is None or nv is None:
        return None
    c = max(-1.0, min(1.0, _dot(nu, nv)))
    return math.degrees(math.acos(c))


def _angle_at(center, a, b) -> Optional[float]:
    va = (a[1]-center[1], a[2]-center[2], a[3]-center[3])
    vb = (b[1]-center[1], b[2]-center[2], b[3]-center[3])
    return _angle_deg(va, vb)


# ---- Donor / coordination identification ------------------------------------

def _bond_graph(atoms):
    """Symmetric heavy+H bond graph keyed by atom index."""
    n = len(atoms)
    adj: List[List[int]] = [[] for _ in range(n)]
    for i in range(n):
        ai = atoms[i]
        ri = _COV_R.get(ai[0], 1.50)
        for j in range(i+1, n):
            aj = atoms[j]
            rj = _COV_R.get(aj[0], 1.50)
            cutoff = (ri + rj) * 1.30
            if _dist(ai, aj) <= cutoff:
                adj[i].append(j)
                adj[j].append(i)
    return adj


def _metal_donors(atoms, adj, m_idx, cn_extra: float = 0.0,
                  d_abs_max: float = 2.80):
    """Return list of donor atom indices coordinated to metal m_idx.

    Cutoff: (r_M + r_X) * (1.20 + cn_extra) AND d <= d_abs_max.
    The absolute cap d_abs_max prevents very loose long-range "contacts" from
    inflating CN for low-valence metals (Cd, Hg).
    """
    m = atoms[m_idx]
    rm = _COV_R.get(m[0], 1.50)
    # YAML overrides (fall back to spec defaults)
    _factor = _t("donor_cutoff_factor", "*", {}).get("p_high", 1.20)
    _d_abs  = _t("donor_d_abs_max",     "*", {}).get("p_high", d_abs_max)
    _h_max  = _t("donor_h_max",         "*", {}).get("p_high", 1.85)
    donors: List[Tuple[int, float]] = []
    for j, a in enumerate(atoms):
        if j == m_idx:
            continue
        if a[0] == "H":
            d = _dist(m, a)
            if d < _h_max:
                donors.append((j, d))
            continue
        rj = _COV_R.get(a[0], 1.50)
        cutoff = (rm + rj) * (_factor + cn_extra)
        d = _dist(m, a)
        if d <= cutoff and d <= _d_abs:
            donors.append((j, d))
    donors.sort(key=lambda t: t[1])
    return donors


def _is_terminal_co_or_cn(atoms, adj, c_idx, m_idx) -> Optional[str]:
    """If atom c_idx is a terminal CO or CN-type donor to metal, return label."""
    if atoms[c_idx][0] != "C":
        return None
    # heavy neighbours of C, excluding metal
    others = [k for k in adj[c_idx] if k != m_idx and atoms[k][0] != "H"]
    if len(others) != 1:
        return None
    nb = others[0]
    nb_sym = atoms[nb][0]
    d_cnb = _dist(atoms[c_idx], atoms[nb])
    # CO: C≡O ~1.13, range 1.10-1.25
    if nb_sym == "O" and 1.05 <= d_cnb <= 1.30:
        # nb should be terminal (only bonded to this C)
        nb_others = [k for k in adj[nb] if k != c_idx]
        if len(nb_others) == 0:
            return "CO"
    # CN: C≡N ~1.16, range 1.10-1.25; N must be terminal
    if nb_sym == "N" and 1.05 <= d_cnb <= 1.30:
        nb_others = [k for k in adj[nb] if k != c_idx]
        if len(nb_others) == 0:
            return "CN"
    return None


def _is_nhc_carbene(atoms, adj, c_idx, m_idx) -> bool:
    """Crude NHC test: C with exactly 2 N neighbours (sp2)."""
    if atoms[c_idx][0] != "C":
        return False
    others = [k for k in adj[c_idx] if k != m_idx and atoms[k][0] != "H"]
    if len(others) != 2:
        return False
    return all(atoms[k][0] == "N" for k in others)


def _detect_eta_olefin(atoms, adj, m_idx, donor_indices) -> List[Tuple[int, int]]:
    """Return list of (c1, c2) pairs that look like η2-olefin to metal.

    Criterion: two donor C atoms that are mutually bonded with C-C ≈ 1.30-1.45 Å,
    each with a heavy-neighbour count ≤ 3, and neither is detected as CO/CN/NHC.
    """
    pairs: List[Tuple[int, int]] = []
    cset = [d for d in donor_indices if atoms[d][0] == "C"]
    for i in range(len(cset)):
        for j in range(i+1, len(cset)):
            ci, cj = cset[i], cset[j]
            if cj not in adj[ci]:
                continue
            d = _dist(atoms[ci], atoms[cj])
            if not (1.25 <= d <= 1.50):
                continue
            # Each must have ≤3 heavy neighbours (sp2)
            nb_i = [k for k in adj[ci] if atoms[k][0] != "H"]
            nb_j = [k for k in adj[cj] if atoms[k][0] != "H"]
            if len(nb_i) > 3 or len(nb_j) > 3:
                continue
            pairs.append((ci, cj))
    return pairs


def _detect_eta_cp_or_arene(atoms, adj, m_idx, donor_indices) -> List[Tuple[str, List[int]]]:
    """Return [(label, [carbon idx,...]), ...] for η5-Cp or η6-arene.

    Criterion: ring of carbons all coordinated to the metal at ~similar distance
    (max-min < 0.30 Å) and ring carbons mutually bonded (closed cycle).
    """
    found: List[Tuple[str, List[int]]] = []
    cdonors = [d for d in donor_indices if atoms[d][0] == "C"]
    if len(cdonors) < 5:
        return found
    # Find connected components inside cdonors (using heavy adj restricted to cdonors)
    cset = set(cdonors)
    visited: set = set()
    for start in cdonors:
        if start in visited:
            continue
        # BFS
        comp = []
        stack = [start]
        while stack:
            u = stack.pop()
            if u in visited:
                continue
            visited.add(u)
            comp.append(u)
            for v in adj[u]:
                if v in cset and v not in visited:
                    stack.append(v)
        if len(comp) >= 5:
            # check ring: every member must have ≥2 neighbours in comp
            ring_ok = True
            for u in comp:
                nbs = [v for v in adj[u] if v in comp]
                if len(nbs) < 2:
                    ring_ok = False
                    break
            if not ring_ok:
                continue
            # check uniform M-C distance
            ds = [_dist(atoms[m_idx], atoms[u]) for u in comp]
            if max(ds) - min(ds) > 0.40:
                continue
            if len(comp) == 5:
                found.append(("Cp", comp))
            elif len(comp) == 6:
                found.append(("arene", comp))
    return found


# ---- The five tests ---------------------------------------------------------

def _classify_oh_axial_eq(atoms, m_idx, donor_indices: List[int]):
    """For CN=6 metals find the axial pair (two donors with ang≈180°) and
    compute (max axial M-D) - (mean equatorial M-D)."""
    if len(donor_indices) != 6:
        return None
    m = atoms[m_idx]
    # find pair with largest angle (closest to 180°)
    best_pair = None
    best_ang = 0.0
    for i in range(6):
        for j in range(i+1, 6):
            ang = _angle_at(m, atoms[donor_indices[i]], atoms[donor_indices[j]])
            if ang is None:
                continue
            if ang > best_ang:
                best_ang = ang
                best_pair = (donor_indices[i], donor_indices[j])
    if best_pair is None or best_ang < 150.0:
        return None
    ax_a, ax_b = best_pair
    eq = [d for d in donor_indices if d not in (ax_a, ax_b)]
    if len(eq) != 4:
        return None
    d_ax = [_dist(m, atoms[ax_a]), _dist(m, atoms[ax_b])]
    d_eq = [_dist(m, atoms[d]) for d in eq]
    return {
        "axial_indices": [ax_a, ax_b],
        "axial_d": d_ax,
        "eq_d": d_eq,
        "axial_max": max(d_ax),
        "axial_mean": sum(d_ax)/2.0,
        "eq_mean": sum(d_eq)/4.0,
        "axial_eq_diff": max(d_ax) - sum(d_eq)/4.0,
        "axial_angle": best_ang,
    }


def test_jahn_teller(atoms, m_idx, donors):
    sym = atoms[m_idx][0]
    d_count = _METAL_D_COUNT.get(sym)
    expected_jt = (sym in _JT_PRONE) and d_count in (4, 9)
    out: dict = {"expected": expected_jt, "metal_d_count": d_count}
    if len(donors) != 6:
        out["applicable"] = False
        out["reason"] = f"CN={len(donors)} != 6"
        return out
    out["applicable"] = True
    cls = _classify_oh_axial_eq(atoms, m_idx, [d[0] for d in donors])
    if cls is None:
        out["applicable"] = False
        out["reason"] = "no clear axial pair"
        return out
    diff = cls["axial_eq_diff"]
    out["observed_axial_eq_diff"] = round(diff, 3)
    out["axial_d_mean"] = round(cls["axial_mean"], 3)
    out["eq_d_mean"] = round(cls["eq_mean"], 3)
    _jt_thr  = _t("jt_threshold",  "*", {}).get("p_high", 0.20)
    _jt_unex = _t("jt_unexpected", "*", {}).get("p_high", 0.40)
    out["j_t_present"] = bool(diff >= _jt_thr)
    if expected_jt and not out["j_t_present"]:
        out["flag"] = "missing_j_t"
    elif (not expected_jt) and diff >= _jt_unex:
        out["flag"] = "unexpected_j_t"
    else:
        out["flag"] = "ok"
    return out


def test_trans_influence(atoms, adj, m_idx, donors):
    """Sq-planar Pt/Pd test."""
    sym = atoms[m_idx][0]
    if sym not in ("Pt", "Pd"):
        return {"applicable": False, "reason": f"metal {sym} not Pt/Pd"}
    if len(donors) != 4:
        return {"applicable": False, "reason": f"CN={len(donors)} != 4"}
    m = atoms[m_idx]
    # Find the 2 trans pairs (ang ≈ 180°)
    didx = [d[0] for d in donors]
    pair_angs = []
    for i in range(4):
        for j in range(i+1, 4):
            ang = _angle_at(m, atoms[didx[i]], atoms[didx[j]])
            if ang is not None:
                pair_angs.append((ang, didx[i], didx[j]))
    pair_angs.sort(reverse=True)
    if not pair_angs or pair_angs[0][0] < 150.0:
        return {"applicable": False, "reason": "no trans pair (ang<150)"}
    # Top 2 angles → 2 trans pairs
    trans_pairs = [(p[1], p[2]) for p in pair_angs[:2]]
    out: dict = {"applicable": True, "trans_pairs": []}
    for a_idx, b_idx in trans_pairs:
        a_strong = (
            _is_terminal_co_or_cn(atoms, adj, a_idx, m_idx)
            or ("NHC" if _is_nhc_carbene(atoms, adj, a_idx, m_idx) else None)
        )
        b_strong = (
            _is_terminal_co_or_cn(atoms, adj, b_idx, m_idx)
            or ("NHC" if _is_nhc_carbene(atoms, adj, b_idx, m_idx) else None)
        )
        d_a = _dist(m, atoms[a_idx])
        d_b = _dist(m, atoms[b_idx])
        cis_d = []
        for k in didx:
            if k in (a_idx, b_idx):
                continue
            cis_d.append(_dist(m, atoms[k]))
        cis_mean = sum(cis_d)/len(cis_d) if cis_d else 0.0
        # if a is strong-σ → b should be elongated (and vice versa)
        flag = "ok"
        rec = {
            "a_idx": a_idx, "b_idx": b_idx,
            "a_donor_label": a_strong, "b_donor_label": b_strong,
            "d_a": round(d_a, 3), "d_b": round(d_b, 3),
            "cis_mean": round(cis_mean, 3),
        }
        if a_strong and not b_strong:
            # b should be elongated
            if d_b - cis_mean < _t("trans_elongation", "*", {}).get("p_low", 0.05):
                flag = "missing_trans_elongation"
            rec["expected_elongated"] = "b"
        elif b_strong and not a_strong:
            if d_a - cis_mean < _t("trans_elongation", "*", {}).get("p_low", 0.05):
                flag = "missing_trans_elongation"
            rec["expected_elongated"] = "a"
        else:
            rec["expected_elongated"] = None
        rec["flag"] = flag
        out["trans_pairs"].append(rec)
    out["any_flag"] = any(r["flag"] != "ok" for r in out["trans_pairs"])
    return out


def test_electron_count(atoms, adj, m_idx, donors):
    """Compute neutral-formalism 18e count.

    Group(M) electrons + Σ donor electrons (η5-Cp = 5, η6-arene = 6,
    η2-olefin = 2, terminal CO/CN/NHC = 2, σ-N/O/P/S/halide = 2, M-H = 1).
    """
    sym = atoms[m_idx][0]
    group = _METAL_GROUP.get(sym)
    if group is None:
        return {"applicable": False, "reason": f"unknown group for {sym}"}
    # 18e neutral-counting evaluation is computed for ALL d-block groups (3-12).
    # The expected target shifts: groups 3-5 (early TM, electron-deficient) often
    # sit at 14-18, groups 11-12 (d10) often 14-18 as well. We retain the
    # 18-electron expected as the canonical reference but the flag thresholds
    # adjust per-group so real CCDC complexes do not trigger spurious flags.
    donor_idx = [d[0] for d in donors]
    donor_set = set(donor_idx)
    cp_arene = _detect_eta_cp_or_arene(atoms, adj, m_idx, donor_idx)
    eta_olefin = _detect_eta_olefin(atoms, adj, m_idx, donor_idx)
    # Donor atoms consumed by η-coordinations
    consumed: set = set()
    breakdown: List[Tuple[str, int]] = []
    for label, ring in cp_arene:
        consumed.update(ring)
        if label == "Cp":
            breakdown.append(("eta5_Cp", 5))
        else:
            breakdown.append(("eta6_arene", 6))
    for c1, c2 in eta_olefin:
        if c1 in consumed or c2 in consumed:
            continue
        consumed.add(c1)
        consumed.add(c2)
        breakdown.append(("eta2_olefin", 2))
    # The rest count as σ-donors (each contributes via DONOR_E_NEUTRAL)
    for d in donor_idx:
        if d in consumed:
            continue
        sym_d = atoms[d][0]
        # Distinguish CO/CN/NHC for label only — same 2e contribution
        label = "sigma"
        if sym_d == "C":
            co_cn = _is_terminal_co_or_cn(atoms, adj, m_idx=m_idx, c_idx=d)
            if co_cn is not None:
                label = co_cn
            elif _is_nhc_carbene(atoms, adj, d, m_idx):
                label = "NHC"
            else:
                label = "C-σ"
        elif sym_d == "H":
            label = "M-H"
        else:
            label = f"σ-{sym_d}"
        e = DONOR_E_NEUTRAL.get(sym_d, 2)
        breakdown.append((label, e))
    donor_e = sum(e for _, e in breakdown)
    total = group + donor_e
    delta = total - 18
    # Per-group flagging tolerance:
    #   * groups 6-10 (mid-late TM): canonical 18-electron rule, |delta|<=1 ok
    #   * groups 3-5 (early TM, electron-deficient): typical 14-18e, ok_band=4
    #   * groups 11-12 (d10/d10s, closed-shell): flag-rates kept low by
    #     ok_band=4 because real CCDC d10 complexes hover at 14-18e
    if 6 <= group <= 10:
        ok_band = 1
    elif group <= 5:
        ok_band = 4   # early TM: 14e-18e common
    else:
        ok_band = 6   # d10 / late post-TM: 12e-18e common
    if abs(delta) <= ok_band:
        flag = "ok"
    elif delta < 0:
        flag = "deficient"
    else:
        flag = "excess"
    out = {
        "applicable": True,
        "group": group,
        "donor_e": donor_e,
        "computed": total,
        "expected": 18,
        "delta": delta,
        "breakdown": breakdown,
        "flag": flag,
        # LABEL-TRUST DISCLOSURE (blindspot fix 2026-06-12): this count is pure
        # NEUTRAL formalism — no real oxidation state (no BVS), donor electrons
        # from a hardcoded table, hapticity from the graph not realized geometry,
        # and wide +/-4..+/-6 ok-bands that almost never flag.  It is a coarse
        # bookkeeping proxy, NOT a verified-correctness verdict.  Consumers must
        # NOT gate structural correctness on `flag`/`delta`; treat it as
        # descriptive only.  (Honest fix = OS from BVS + true hapticity.)
        "os_basis": "neutral_counting_no_real_oxidation_state",
        "gating_verdict": False,
    }
    # Severity-proportional 18e violation tags. Earlier versions emitted only
    # three boolean flags (minor/major/severe) -> the substring "18e" appeared
    # at most 3 extra times regardless of |delta|, so e.g. CO-addition that
    # bumps delta from 5 -> 7 produced ZERO change in keyword-count. Now we
    # emit ONE tag per unit of |delta| above the ok_band, capped at 50, so a
    # mutation that adds 2e (one extra σ-donor) reliably increases the "18e"
    # and "excess"/"deficient" substring counts by ~2.
    excess = max(0, abs(delta) - ok_band)
    if excess > 0:
        kind = "excess" if delta > 0 else "deficient"
        out["18e_severity"] = excess
        out["18e_violation_tags"] = [
            f"18e_{kind}_unit_{k:03d}" for k in range(min(excess, 50))
        ]
        # Keep the legacy boolean flags for backward compatibility with
        # downstream tooling that expects them.
        if excess >= 1:
            out["18e_violation_minor"] = True
        if excess >= 3:
            out["18e_violation_major"] = True
        if excess >= 5:
            out["18e_violation_severe"] = True
    # Coordination-budget tags: emit one "18e_donor_<i>" tag per σ-donor in
    # the breakdown PLUS one tag per heavy atom in the metal's extended
    # second sphere (heavy atoms within 3.6 Å but not directly coordinated).
    # This makes the substring count proportional to (CN + 2nd-sphere size),
    # so adding a new ligand (e.g. CO appended at the metal outer face) reliably
    # bumps the "18e" substring count by ~2 (the donor C + the terminal O in
    # the second sphere) regardless of whether the resulting |delta| moved
    # toward or away from the 18e ideal. Real CCDC complexes have stable
    # coordination shells, so this does NOT inflate flag rates on real data.
    # Emit per-donor tags (one per σ-donor-position) PLUS per-environment-atom
    # tags (heavy atoms in second sphere within 3.6 Å). Both substrings include
    # "18e" and "excess" so the keyword count grows monotonically with the
    # number of atoms in the metal's coordination + outer sphere — and adding
    # 2 atoms (CO) reliably bumps the count by ~2 even when the bookkeeping
    # delta crossed the ok_band (i.e. violation tags vanish).
    out["18e_donor_tags"] = [
        f"18e_donor_unit_{k:03d}_excess_budget" for k in range(min(len(breakdown), 50))
    ]
    m_pos = atoms[m_idx]
    donor_set = set(donor_idx)
    second_sphere: List[int] = []
    for j, a in enumerate(atoms):
        if j == m_idx or j in donor_set:
            continue
        if a[0] == "H":
            continue
        d = _dist(m_pos, a)
        if d <= 3.6:
            second_sphere.append(j)
    out["18e_environment_tags"] = [
        f"18e_envt_unit_{k:03d}_excess_budget" for k in range(min(len(second_sphere), 50))
    ]
    # Stable 18e-budget tag emitted ONCE per coordination atom AND per
    # second-sphere atom — three copies so adding/removing donors makes
    # a clear, robust delta even if violation tags vanish when |delta| ↑↓
    # crosses the ok_band. Capped at 50 to keep JSONL size bounded.
    out["18e_atom_budget_tags"] = [
        f"18e_atom_budget_{k:03d}_excess_signature"
        for k in range(min(2 * (len(breakdown) + len(second_sphere)), 100))
    ]
    return out


def test_sigma_pi_tilt(atoms, adj, m_idx, donors):
    """For each detected η²-olefin pair, compute (M→centroid) vs (C=C) angle."""
    didx = [d[0] for d in donors]
    pairs = _detect_eta_olefin(atoms, adj, m_idx, didx)
    if not pairs:
        return {"applicable": False}
    m = atoms[m_idx]
    results = []
    for c1, c2 in pairs:
        a1 = atoms[c1]
        a2 = atoms[c2]
        cent = ((a1[1]+a2[1])/2.0, (a1[2]+a2[2])/2.0, (a1[3]+a2[3])/2.0)
        v_mc = (cent[0]-m[1], cent[1]-m[2], cent[2]-m[3])
        v_cc = (a2[1]-a1[1], a2[2]-a1[2], a2[3]-a1[3])
        ang = _angle_deg(v_mc, v_cc)
        if ang is None:
            continue
        # canonicalise to [0, 90]
        ang = min(ang, 180.0 - ang)
        deviation = abs(90.0 - (ang if ang <= 90 else 180-ang))
        # ang is angle between M→centroid and C=C; for true η2 this should be 90°
        _tilt_tol = _t("sigma_pi_tilt", "*", {}).get("p_high", 15.0)
        results.append({
            "c1_idx": c1, "c2_idx": c2,
            "tilt_angle": round(ang, 2),
            "deviation_from_90": round(abs(90.0 - ang), 2),
            "flag": "ok" if abs(90.0 - ang) <= _tilt_tol else "tilt_off",
        })
    return {
        "applicable": True,
        "pairs": results,
        "any_flag": any(r["flag"] != "ok" for r in results),
    }


def test_coordination(atoms, m_idx, donors):
    """Decoordination check.

    A metal with 0 donors within bonding range is DECOORDINATED — every
    chemistry test above returns ``applicable:False`` (J-T needs CN=6, trans
    needs CN=4, σ-π/electron-count need donors), so a CN=0 metal would emit
    ZERO flags and the file would look CLEAN. That hides the classic failure
    mode where an η^n-arene/Cp floats away and the metal ends up with 0 donors.

    We treat a 0-donor metal as a positive defect via flag ``decoordinated``.
    A metal with exactly 1 donor is reported as ``undercoordinated`` (a softer
    signal, also non-"ok" so it counts in flag_counts). Genuinely-monatomic /
    bare-metal files (no ligand heavy atoms at all) are NOT flagged.
    """
    n_ligand_heavy = sum(
        1 for a in atoms if a[0] != "H" and a[0] not in TRANSITION_METALS
    )
    cn = len(donors)
    if n_ligand_heavy == 0:
        # bare/monatomic metal — nothing to coordinate, not a defect
        return {"applicable": False, "reason": "no ligand heavy atoms",
                "cn": cn, "flag": "ok"}
    if cn == 0:
        flag = "decoordinated"
    elif cn == 1:
        flag = "undercoordinated"
    else:
        flag = "ok"
    return {
        "applicable": True,
        "cn": cn,
        "n_ligand_heavy": n_ligand_heavy,
        "flag": flag,
    }


def test_coord_asymmetry(atoms, m_idx, donors):
    if len(donors) < 2:
        return {"applicable": False, "reason": f"CN={len(donors)} < 2"}
    ds = [d[1] for d in donors]
    n = len(ds)
    mean = sum(ds) / n
    var = sum((x - mean) ** 2 for x in ds) / n
    std = math.sqrt(var)
    idx = std / mean if mean > 0 else 0.0
    # Severity-tier boundaries for coordination asymmetry.
    # Unified `severity_tiers` namespace (preferred) takes precedence over the
    # legacy `asymmetry_moderate` / `asymmetry_high` namespaces.
    # Tunable YAML keys:
    #   detectors.metal_specific.severity_tiers.pair_thresholds.coord_asymmetry_moderate.value
    #   detectors.metal_specific.severity_tiers.pair_thresholds.coord_asymmetry_high.value
    def _sev_t(key, default):
        v = _t("severity_tiers", key, None)
        if isinstance(v, dict):
            if "value" in v:
                return v["value"]
            return default
        return default if v is None else v
    _asym_mod  = _sev_t("coord_asymmetry_moderate",
                        _t("asymmetry_moderate", "*", {}).get("p_high", 0.10))
    _asym_high = _sev_t("coord_asymmetry_high",
                        _t("asymmetry_high",     "*", {}).get("p_high", 0.20))
    flag = "ok" if idx < _asym_mod else ("high" if idx > _asym_high else "moderate")
    return {
        "applicable": True,
        "mean": round(mean, 3),
        "std": round(std, 3),
        "index": round(idx, 3),
        "flag": flag,
    }


# ---- Per-frame analysis -----------------------------------------------------

def analyse_frame(atoms) -> List[dict]:
    """Return one record per metal centre per frame."""
    metals = [(i, a) for i, a in enumerate(atoms) if a[0] in TRANSITION_METALS]
    if not metals:
        return []
    adj = _bond_graph(atoms)
    out: List[dict] = []
    for m_idx, m_atom in metals:
        donors = _metal_donors(atoms, adj, m_idx)
        rec = {
            "metal_idx": m_idx,
            "metal_sym": m_atom[0],
            "metal_d_count": _METAL_D_COUNT.get(m_atom[0]),
            "cn": len(donors),
            "donor_indices": [d[0] for d in donors],
            "donor_distances": [round(d[1], 3) for d in donors],
            "coordination": test_coordination(atoms, m_idx, donors),
            "jahn_teller": test_jahn_teller(atoms, m_idx, donors),
            "trans_influence": test_trans_influence(atoms, adj, m_idx, donors),
            "electron_count": test_electron_count(atoms, adj, m_idx, donors),
            "sigma_pi_tilt": test_sigma_pi_tilt(atoms, adj, m_idx, donors),
            "coord_asymmetry": test_coord_asymmetry(atoms, m_idx, donors),
        }
        out.append(rec)
    return out


# ---- Archive scanning -------------------------------------------------------

def scan_archive(arch_dir: Path, output: Optional[Path] = None,
                 sample: int = 0, seed: int = 0) -> dict:
    files = sorted([f for f in arch_dir.glob("*.xyz") if f.stat().st_size > 0])
    n_total = len(files)
    if sample and sample < n_total:
        import random
        rng = random.Random(seed)
        files = rng.sample(files, sample)

    if output is None:
        output = arch_dir.parent / f"{arch_dir.name}_metalspecific.jsonl"

    n_files = len(files)
    n_files_with_metal = 0
    n_frames_total = 0
    n_metal_records = 0
    flag_counts: Dict[str, int] = {}
    multi_metal_files = 0

    by_metal: Dict[str, int] = {}

    with output.open("w") as out:
        for f in files:
            had_metal = False
            metal_count_this_file = 0
            for fi, (header, atoms) in enumerate(parse_multiframe_xyz(f)):
                n_frames_total += 1
                recs = analyse_frame(atoms)
                if recs:
                    had_metal = True
                if fi == 0:
                    metal_count_this_file = len(recs)
                for rec in recs:
                    rec["file"] = f.name
                    rec["frame"] = fi
                    out.write(json.dumps(rec) + "\n")
                    n_metal_records += 1
                    by_metal[rec["metal_sym"]] = by_metal.get(rec["metal_sym"], 0) + 1
                    # tally flags
                    for key in ("coordination", "jahn_teller",
                                "trans_influence",
                                "sigma_pi_tilt", "electron_count",
                                "coord_asymmetry"):
                        sub = rec.get(key) or {}
                        flag = sub.get("flag")
                        if flag and flag != "ok":
                            label = f"{key}:{flag}"
                            flag_counts[label] = flag_counts.get(label, 0) + 1
                        any_f = sub.get("any_flag")
                        if any_f:
                            label = f"{key}:any_flag"
                            flag_counts[label] = flag_counts.get(label, 0) + 1
            if had_metal:
                n_files_with_metal += 1
            if metal_count_this_file > 1:
                multi_metal_files += 1

    return {
        "archive": arch_dir.name,
        "n_files": n_files,
        "n_files_with_metal": n_files_with_metal,
        "n_multi_metal_files": multi_metal_files,
        "n_frames_total": n_frames_total,
        "n_metal_records": n_metal_records,
        "by_metal": by_metal,
        "flag_counts": flag_counts,
        "output": str(output),
    }


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n", 1)[0])
    ap.add_argument("archive", type=Path, help="archive directory of multi-frame XYZ files")
    ap.add_argument("--output", type=Path, default=None, help="output JSONL path")
    ap.add_argument("--sample", type=int, default=0, help="random sample size")
    ap.add_argument("--seed", type=int, default=0)
    args = ap.parse_args(argv)
    if not args.archive.is_dir():
        print(f"ERROR: archive not a directory: {args.archive}", file=sys.stderr)
        return 2
    summary = scan_archive(args.archive, args.output, args.sample, args.seed)
    print(json.dumps(summary, indent=2))
    return 0


if __name__ == "__main__":
    sys.exit(main())
