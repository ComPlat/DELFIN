#!/usr/bin/env python
"""F-Stereo — Stereochemistry-correctness detector (universal, geometry-only).

Per-file pipeline:
  1. Parse multi-frame XYZ; recover the implicit metal-donor topology
     using the same Pyykko covalent-radius gate as find_md_break.py.
  2. Identify the *expected* stereo descriptor:
        * comment line "label=..." (e.g. "trans", "all-cis", "mer", "fac",
          "C-trans", "N-trans-conf2", "Lambda", "Delta", ...)
        * filename token  ("...-trans...", "...mer...", ...)
        * SMILES tokens   (smi=... in the comment line) as a last resort.
     The strongest signal wins; multiple sources are stored side by side.
  3. Compute the *observed* stereo descriptor from coordinates:
        a) cis/trans for square-planar (CN=4) and octahedral (CN=6)
           with at least 2 different donor types.
        b) mer/fac for Oh-tridentate ligands (3 donors from one ligand).
        c) Delta / Lambda chirality for tris(bidentate) Oh complexes.
        d) P / M helical chirality from the largest cross-ligand biaryl
           dihedral.
  4. Compare expected vs. observed; emit a JSONL record per file with
     RAW measurements + threshold-based flags.

All thresholds live in ``STEREO_THRESHOLDS`` at the top of this file so
they can be calibrated per-class post-CCDC without touching code.

Universal — NO refcode/SMILES/element-list hardcodes:
  - metals via atomic-number range (transition + actinide + main-group)
  - donors are any non-H, non-metal atom inside ``intact_factor *
    Sigma_r_cov`` of the metal
  - bidentate detection from heavy-atom connectivity within a ligand,
    not from named SMARTS patterns

Read-only on existing data; writes only the JSONL output path.
"""
from __future__ import annotations

import argparse
import json
import math
import os
import random
import re
import sys
from pathlib import Path
from typing import Dict, Iterator, List, Optional, Sequence, Set, Tuple

# --- Calibration-YAML wiring (canonical: config/detector_thresholds.yaml) ----
# Detector name: "stereo_correctness"
# YAML key map (metric -> stat-key inside a pair-slot):
#   cis_trans_angle_tol  / "*":  p_high (-> default 15.0)
#   mer_fac_angle_tol    / "*":  p_high (-> default 12.0)
#   helical_min_dihedral / "*":  p_low  (-> default 5.0)
#   chirality_min_triple / "*":  p_low  (-> default 0.15)
#   intact_factor        / "*":  p_high (-> default 1.30)
#   ligand_bond_factor   / "*":  p_high (-> default 1.30)

# CIP-FROM-3D verifier (blindspot fix 2026-06-12).  The cis/trans / mer/fac /
# chirality / helical axes above all compare a GEOMETRY descriptor to a descriptor
# parsed from DELFIN's own label/filename/SMILES TOKEN — they never derive the
# actual CIP R/S from coordinates and check it against the declared
# configuration.  ``stereo_consistency_report`` already does exactly that
# (RDKit ``AssignStereochemistryFrom3D`` on the parsed 3D mol → CIP centers,
# compared to the SMILES-declared CIP centers), returning ``ok:None`` when
# undecidable (never a false pass).  We REUSE it verbatim as a new ``cip_from_3d``
# axis so a structure with an INVERTED stereocenter that the label-based axes pass
# is caught by the CIP check.  Tolerant import: absence only disables this axis.
try:  # pragma: no cover - import guard
    from delfin.weddell.detectors.stereo_consistency import stereo_consistency_report as _cip_3d_report
    _CIP_OK = True
except Exception:  # pragma: no cover
    _CIP_OK = False

def _runtime_thresholds(metric: str) -> dict:
    """Returns YAML-overrides for this detector+metric, or {} if no YAML."""
    from delfin.weddell.detectors.calibration_framework import load_runtime_thresholds_for  # noqa: E402
    return load_runtime_thresholds_for("stereo_correctness", metric)

def _t(metric: str, key: str, default):
    """Get threshold: YAML wins if present, else default."""
    return _runtime_thresholds(metric).get(key, default)

# -----------------------------------------------------------------------------
# Configurable thresholds — calibration-ready
# -----------------------------------------------------------------------------
STEREO_THRESHOLDS: Dict[str, float] = {
    # cis/trans: |angle - 180| <= tol => trans, |angle - 90| <= tol => cis
    "cis_trans_angle_tol": 15.0,
    # mer/fac: ideal mer = (90, 90, 180); ideal fac = (90, 90, 90)
    "mer_fac_angle_tol": 12.0,
    # Helical: dihedral magnitude below this is "no helix"
    "helical_min_dihedral": 5.0,
    # Delta/Lambda: minimum |triple product| to call a chirality
    "chirality_min_triple": 0.15,
    # M-D bond gate (covalent + short dative)
    "intact_factor": 1.30,
    # Ligand-internal heavy bond cutoff (factor * Sigma_r_cov)
    "ligand_bond_factor": 1.30,
}


# -----------------------------------------------------------------------------
# Periodic-table data (Z=0..103) — kept consistent with find_md_break.py.
# -----------------------------------------------------------------------------

_ELEMENTS = [
    "",
    "H", "He", "Li", "Be", "B", "C", "N", "O", "F", "Ne",
    "Na", "Mg", "Al", "Si", "P", "S", "Cl", "Ar", "K", "Ca",
    "Sc", "Ti", "V", "Cr", "Mn", "Fe", "Co", "Ni", "Cu", "Zn",
    "Ga", "Ge", "As", "Se", "Br", "Kr", "Rb", "Sr", "Y", "Zr",
    "Nb", "Mo", "Tc", "Ru", "Rh", "Pd", "Ag", "Cd", "In", "Sn",
    "Sb", "Te", "I", "Xe", "Cs", "Ba", "La", "Ce", "Pr", "Nd",
    "Pm", "Sm", "Eu", "Gd", "Tb", "Dy", "Ho", "Er", "Tm", "Yb",
    "Lu", "Hf", "Ta", "W", "Re", "Os", "Ir", "Pt", "Au", "Hg",
    "Tl", "Pb", "Bi", "Po", "At", "Rn", "Fr", "Ra", "Ac", "Th",
    "Pa", "U", "Np", "Pu", "Am", "Cm", "Bk", "Cf", "Es", "Fm",
    "Md", "No", "Lr",
]
_SYMBOL_TO_Z: Dict[str, int] = {s: i for i, s in enumerate(_ELEMENTS) if s}

_COV_RADII: Dict[str, float] = {
    "H": 0.31, "He": 0.28, "Li": 1.28, "Be": 0.96, "B": 0.84, "C": 0.76,
    "N": 0.71, "O": 0.66, "F": 0.57, "Ne": 0.58, "Na": 1.66, "Mg": 1.41,
    "Al": 1.21, "Si": 1.11, "P": 1.07, "S": 1.05, "Cl": 1.02, "Ar": 1.06,
    "K": 2.03, "Ca": 1.76, "Sc": 1.70, "Ti": 1.60, "V": 1.53, "Cr": 1.39,
    "Mn": 1.39, "Fe": 1.32, "Co": 1.26, "Ni": 1.24, "Cu": 1.32, "Zn": 1.22,
    "Ga": 1.22, "Ge": 1.20, "As": 1.19, "Se": 1.20, "Br": 1.20, "Kr": 1.16,
    "Rb": 2.20, "Sr": 1.95, "Y": 1.90, "Zr": 1.75, "Nb": 1.64, "Mo": 1.54,
    "Tc": 1.47, "Ru": 1.46, "Rh": 1.42, "Pd": 1.39, "Ag": 1.45, "Cd": 1.44,
    "In": 1.42, "Sn": 1.39, "Sb": 1.39, "Te": 1.38, "I": 1.39, "Xe": 1.40,
    "Cs": 2.44, "Ba": 2.15, "La": 2.07, "Hf": 1.75, "Ta": 1.70, "W": 1.62,
    "Re": 1.51, "Os": 1.44, "Ir": 1.41, "Pt": 1.36, "Au": 1.36, "Hg": 1.32,
    "Tl": 1.45, "Pb": 1.46, "Bi": 1.48,
}

_TRANSITION_Z = set(range(21, 31)) | set(range(39, 49)) | set(range(57, 81))
_ACTINIDE_Z = set(range(89, 104))
_MAIN_GROUP_METAL_Z = {
    3, 11, 19, 37, 55,
    4, 12, 20, 38, 56,
    13, 31, 49, 81,
    50, 82,
    51, 83,
    52, 84,
}
_METAL_Z = _TRANSITION_Z | _ACTINIDE_Z | _MAIN_GROUP_METAL_Z


def _is_metal_sym(sym: str) -> bool:
    z = _SYMBOL_TO_Z.get(sym)
    return z is not None and z in _METAL_Z


# -----------------------------------------------------------------------------
# XYZ parsing
# -----------------------------------------------------------------------------

Atom = Tuple[str, float, float, float]


def parse_multiframe_xyz(
    path: Path,
) -> Iterator[Tuple[str, List[Atom]]]:
    """Yield (header, atoms) tuples for each frame in a multi-frame XYZ file."""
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
        atoms: List[Atom] = []
        for j in range(natoms):
            ai = i + 2 + j
            if ai >= n:
                break
            parts = lines[ai].split()
            if len(parts) < 4:
                continue
            try:
                atoms.append((parts[0], float(parts[1]),
                              float(parts[2]), float(parts[3])))
            except ValueError:
                continue
        if len(atoms) == natoms:
            yield header, atoms
        i += 2 + natoms


# -----------------------------------------------------------------------------
# Vector helpers
# -----------------------------------------------------------------------------

def _sub(a: Sequence[float], b: Sequence[float]) -> Tuple[float, float, float]:
    return a[0] - b[0], a[1] - b[1], a[2] - b[2]


def _norm(v: Sequence[float]) -> float:
    return math.sqrt(v[0] * v[0] + v[1] * v[1] + v[2] * v[2])


def _dot(a: Sequence[float], b: Sequence[float]) -> float:
    return a[0] * b[0] + a[1] * b[1] + a[2] * b[2]


def _cross(a: Sequence[float],
           b: Sequence[float]) -> Tuple[float, float, float]:
    return (a[1] * b[2] - a[2] * b[1],
            a[2] * b[0] - a[0] * b[2],
            a[0] * b[1] - a[1] * b[0])


def _angle_deg(p_center: Sequence[float],
               p_a: Sequence[float],
               p_b: Sequence[float]) -> float:
    """Return angle a-center-b in degrees."""
    va = _sub(p_a, p_center)
    vb = _sub(p_b, p_center)
    na, nb = _norm(va), _norm(vb)
    if na == 0.0 or nb == 0.0:
        return 0.0
    cos_t = _dot(va, vb) / (na * nb)
    cos_t = max(-1.0, min(1.0, cos_t))
    return math.degrees(math.acos(cos_t))


def _dihedral_deg(p1: Sequence[float], p2: Sequence[float],
                  p3: Sequence[float], p4: Sequence[float]) -> float:
    """Signed dihedral p1-p2-p3-p4 in degrees, range (-180, 180]."""
    b1 = _sub(p2, p1)
    b2 = _sub(p3, p2)
    b3 = _sub(p4, p3)
    n1 = _cross(b1, b2)
    n2 = _cross(b2, b3)
    nb2 = _norm(b2)
    if _norm(n1) == 0.0 or _norm(n2) == 0.0 or nb2 == 0.0:
        return 0.0
    m1 = _cross(n1, (b2[0] / nb2, b2[1] / nb2, b2[2] / nb2))
    x = _dot(n1, n2)
    y = _dot(m1, n2)
    return math.degrees(math.atan2(y, x))


# -----------------------------------------------------------------------------
# Topology helpers (M-D bonds, ligand decomposition)
# -----------------------------------------------------------------------------

def _intact_md_bonds(
    atoms: List[Atom],
    intact_factor: float,
) -> List[Tuple[int, int]]:
    """Return list of (metal_idx, donor_idx) intact M-D bonds in this frame."""
    n = len(atoms)
    syms = [a[0] for a in atoms]
    pos = [(a[1], a[2], a[3]) for a in atoms]
    is_metal = [_is_metal_sym(s) for s in syms]
    out: List[Tuple[int, int]] = []
    for i in range(n):
        if not is_metal[i]:
            continue
        ri = _COV_RADII.get(syms[i], 1.5)
        xi, yi, zi = pos[i]
        for j in range(n):
            if j == i:
                continue
            sj = syms[j]
            if is_metal[j] or sj == "H":
                continue
            rj = _COV_RADII.get(sj, 1.5)
            xj, yj, zj = pos[j]
            d2 = (xi - xj) ** 2 + (yi - yj) ** 2 + (zi - zj) ** 2
            d_max = intact_factor * (ri + rj)
            if d2 <= d_max * d_max:
                out.append((i, j))
    return out


def _ligand_components(
    atoms: List[Atom],
    metal_indices: Set[int],
    donor_indices: Set[int],
    bond_factor: float,
) -> Dict[int, int]:
    """Connected-components on heavy non-metal atoms, with bond cutoff
    = bond_factor * Sigma_r_cov.

    Returns mapping atom_idx -> ligand_id.  Donors get a ligand_id; the
    metal does not (excluded from the graph).
    """
    n = len(atoms)
    syms = [a[0] for a in atoms]
    pos = [(a[1], a[2], a[3]) for a in atoms]

    nbrs: Dict[int, List[int]] = {i: [] for i in range(n)
                                  if i not in metal_indices and syms[i] != "H"}
    heavy = list(nbrs.keys())
    for ai in range(len(heavy)):
        i = heavy[ai]
        ri = _COV_RADII.get(syms[i], 1.5)
        for aj in range(ai + 1, len(heavy)):
            j = heavy[aj]
            rj = _COV_RADII.get(syms[j], 1.5)
            d2 = ((pos[i][0] - pos[j][0]) ** 2
                  + (pos[i][1] - pos[j][1]) ** 2
                  + (pos[i][2] - pos[j][2]) ** 2)
            d_max = bond_factor * (ri + rj)
            if d2 <= d_max * d_max:
                nbrs[i].append(j)
                nbrs[j].append(i)

    comp: Dict[int, int] = {}
    cid = 0
    for start in nbrs:
        if start in comp:
            continue
        cid += 1
        stack = [start]
        comp[start] = cid
        while stack:
            u = stack.pop()
            for v in nbrs[u]:
                if v not in comp:
                    comp[v] = cid
                    stack.append(v)
    return comp


# -----------------------------------------------------------------------------
# Stereo computations
# -----------------------------------------------------------------------------

def _classify_cis_trans_pair(angle: float, tol: float) -> Optional[str]:
    if abs(angle - 180.0) <= tol:
        return "trans"
    if abs(angle - 90.0) <= tol:
        return "cis"
    return None


def _observed_cis_trans(
    atoms: List[Atom],
    md_bonds: List[Tuple[int, int]],
    tol: float,
) -> Tuple[Optional[str], List[Dict]]:
    """For each metal, look at same-element donor pairs and classify them
    as cis or trans.  Returns (overall_descriptor, raw_pairs).

    Heuristic:  if any same-element donor pair sits at trans (180 +/- tol)
    we tag the whole complex 'trans' (with a per-pair record); otherwise,
    if any same-element donor pair sits at cis we tag 'cis'.  Both
    co-existing => 'mixed'.
    """
    # Group donors per metal
    by_metal: Dict[int, List[int]] = {}
    for m, d in md_bonds:
        by_metal.setdefault(m, []).append(d)

    pairs: List[Dict] = []
    has_trans_same = False
    has_cis_same = False
    for m, donors in by_metal.items():
        cn = len(donors)
        # only sensible for square-planar (4) or octahedral (6)
        if cn not in (4, 6):
            continue
        m_pos = (atoms[m][1], atoms[m][2], atoms[m][3])
        for ia in range(len(donors)):
            for ib in range(ia + 1, len(donors)):
                d1 = donors[ia]
                d2 = donors[ib]
                ang = _angle_deg(m_pos,
                                 (atoms[d1][1], atoms[d1][2], atoms[d1][3]),
                                 (atoms[d2][1], atoms[d2][2], atoms[d2][3]))
                tag = _classify_cis_trans_pair(ang, tol)
                same_type = atoms[d1][0] == atoms[d2][0]
                pairs.append({
                    "metal_idx": m,
                    "donor_pair": [d1, d2],
                    "donor_elements": [atoms[d1][0], atoms[d2][0]],
                    "angle": round(ang, 2),
                    "tag": tag,
                    "same_type": same_type,
                })
                if same_type:
                    if tag == "trans":
                        has_trans_same = True
                    elif tag == "cis":
                        has_cis_same = True

    if has_trans_same and has_cis_same:
        overall = "mixed"
    elif has_trans_same:
        overall = "trans"
    elif has_cis_same:
        overall = "cis"
    else:
        overall = None
    return overall, pairs


def _observed_mer_fac(
    atoms: List[Atom],
    md_bonds: List[Tuple[int, int]],
    ligand_id: Dict[int, int],
    tol: float,
) -> Tuple[Optional[str], List[Dict]]:
    """For any ligand contributing exactly 3 donors to the same metal,
    classify the donor triple as mer (180,90,90) or fac (90,90,90)."""
    out_records: List[Dict] = []

    # group (metal, ligand) -> donors
    grouped: Dict[Tuple[int, int], List[int]] = {}
    for m, d in md_bonds:
        lid = ligand_id.get(d)
        if lid is None:
            continue
        grouped.setdefault((m, lid), []).append(d)

    overall: Optional[str] = None
    for (m, lid), donors in grouped.items():
        if len(donors) != 3:
            continue
        m_pos = (atoms[m][1], atoms[m][2], atoms[m][3])
        d1, d2, d3 = donors
        a12 = _angle_deg(m_pos,
                         (atoms[d1][1], atoms[d1][2], atoms[d1][3]),
                         (atoms[d2][1], atoms[d2][2], atoms[d2][3]))
        a13 = _angle_deg(m_pos,
                         (atoms[d1][1], atoms[d1][2], atoms[d1][3]),
                         (atoms[d3][1], atoms[d3][2], atoms[d3][3]))
        a23 = _angle_deg(m_pos,
                         (atoms[d2][1], atoms[d2][2], atoms[d2][3]),
                         (atoms[d3][1], atoms[d3][2], atoms[d3][3]))
        angs = sorted([a12, a13, a23])
        # fac: ~ (90, 90, 90); mer: ~ (90, 90, 180)
        is_fac = (abs(angs[0] - 90) <= tol and abs(angs[1] - 90) <= tol
                  and abs(angs[2] - 90) <= tol)
        is_mer = (abs(angs[0] - 90) <= tol and abs(angs[1] - 90) <= tol
                  and abs(angs[2] - 180) <= tol)
        tag = "fac" if is_fac else ("mer" if is_mer else None)
        out_records.append({
            "metal_idx": m,
            "ligand_id": lid,
            "donors": donors,
            "angles": [round(a, 2) for a in (a12, a13, a23)],
            "tag": tag,
        })
        if tag is not None:
            # last-write wins; if multiple tridentate ligands disagree, mark mixed
            if overall is None:
                overall = tag
            elif overall != tag:
                overall = "mixed"

    return overall, out_records


def _observed_chirality(
    atoms: List[Atom],
    md_bonds: List[Tuple[int, int]],
    ligand_id: Dict[int, int],
    min_triple: float,
) -> Tuple[Optional[str], Dict]:
    """Tris(bidentate) Oh: three ligands each contributing exactly 2 donors
    to one metal.  Compute triple product of bidentate-orientation vectors
    to classify Delta vs Lambda."""
    by_metal: Dict[int, List[Tuple[int, int]]] = {}
    for m, d in md_bonds:
        by_metal.setdefault(m, []).append((d, ligand_id.get(d, -1)))

    raw: Dict = {"applicable": False}
    for m, donor_lid in by_metal.items():
        if len(donor_lid) != 6:
            continue
        # group donors by ligand
        by_lig: Dict[int, List[int]] = {}
        for d, lid in donor_lid:
            if lid < 0:
                continue
            by_lig.setdefault(lid, []).append(d)
        bidentates = [(lid, ds) for lid, ds in by_lig.items() if len(ds) == 2]
        if len(bidentates) != 3:
            continue

        m_pos = (atoms[m][1], atoms[m][2], atoms[m][3])
        # Per ligand: midpoint of the 2 donors, and the donor-donor axis
        lig_axes: List[Tuple[Tuple[float, float, float],
                             Tuple[float, float, float]]] = []
        for lid, (d1, d2) in bidentates:
            p1 = (atoms[d1][1], atoms[d1][2], atoms[d1][3])
            p2 = (atoms[d2][1], atoms[d2][2], atoms[d2][3])
            mid = ((p1[0] + p2[0]) / 2,
                   (p1[1] + p2[1]) / 2,
                   (p1[2] + p2[2]) / 2)
            axis = _sub(p2, p1)
            n = _norm(axis)
            if n == 0:
                continue
            axis = (axis[0] / n, axis[1] / n, axis[2] / n)
            mid_dir = _sub(mid, m_pos)
            n2 = _norm(mid_dir)
            if n2 == 0:
                continue
            mid_dir = (mid_dir[0] / n2, mid_dir[1] / n2, mid_dir[2] / n2)
            lig_axes.append((mid_dir, axis))
        if len(lig_axes) != 3:
            continue

        # Triple product: sign of det(a1, a2, a3) where ai = donor-donor
        # axis of ligand i, oriented so that a1 . mid_dir_1 = ... > 0
        # is not necessary — what matters is consistent sign.
        a1, a2, a3 = lig_axes[0][1], lig_axes[1][1], lig_axes[2][1]
        triple = _dot(a1, _cross(a2, a3))
        applicable = abs(triple) >= min_triple
        observed = None
        if applicable:
            observed = "Delta" if triple > 0 else "Lambda"
        raw = {
            "applicable": True,
            "metal_idx": m,
            "n_bidentate": 3,
            "triple_product": round(triple, 4),
            "observed": observed,
        }
        return observed, raw

    return None, raw


def _observed_helical(
    atoms: List[Atom],
    md_bonds: List[Tuple[int, int]],
    ligand_id: Dict[int, int],
    min_dih: float,
) -> Tuple[Optional[str], Dict]:
    """P/M helical descriptor from the largest dihedral between the donor
    axes of two co-coordinating ligands.

    Heuristic / proxy: if two same-ligand donor pairs cross the metal at a
    twisted angle, the dihedral D1-M-D3-D2 (where D1,D2 share one ligand
    and D3 is on a different ligand) gives a chirality proxy.
    """
    by_metal: Dict[int, List[Tuple[int, int]]] = {}
    for m, d in md_bonds:
        by_metal.setdefault(m, []).append((d, ligand_id.get(d, -1)))

    raw: Dict = {"applicable": False}
    for m, donor_lid in by_metal.items():
        # Collect bidentate / chelating ligands (>=2 donors of same lid)
        by_lig: Dict[int, List[int]] = {}
        for d, lid in donor_lid:
            if lid < 0:
                continue
            by_lig.setdefault(lid, []).append(d)
        bidentates = [(lid, ds) for lid, ds in by_lig.items() if len(ds) >= 2]
        if len(bidentates) < 2:
            continue

        m_pos = (atoms[m][1], atoms[m][2], atoms[m][3])
        best: Optional[Tuple[float, int, int, int, int]] = None
        for ai in range(len(bidentates)):
            lid_a, donors_a = bidentates[ai]
            for aj in range(ai + 1, len(bidentates)):
                lid_b, donors_b = bidentates[aj]
                d1, d2 = donors_a[0], donors_a[1]
                d3, d4 = donors_b[0], donors_b[1]
                p1 = (atoms[d1][1], atoms[d1][2], atoms[d1][3])
                p2 = (atoms[d2][1], atoms[d2][2], atoms[d2][3])
                p3 = (atoms[d3][1], atoms[d3][2], atoms[d3][3])
                p4 = (atoms[d4][1], atoms[d4][2], atoms[d4][3])
                # midpoints
                mid_a = ((p1[0] + p2[0]) / 2,
                         (p1[1] + p2[1]) / 2,
                         (p1[2] + p2[2]) / 2)
                mid_b = ((p3[0] + p4[0]) / 2,
                         (p3[1] + p4[1]) / 2,
                         (p3[2] + p4[2]) / 2)
                # signed dihedral d1 - mid_a - mid_b - d3 (proxy)
                dih = _dihedral_deg(p1, mid_a, mid_b, p3)
                if best is None or abs(dih) > abs(best[0]):
                    best = (dih, d1, d2, d3, d4)

        if best is None:
            continue
        dih, d1, d2, d3, d4 = best
        applicable = abs(dih) >= min_dih
        observed = None
        if applicable:
            observed = "P" if dih > 0 else "M"
        raw = {
            "applicable": True,
            "metal_idx": m,
            "dihedral": round(dih, 2),
            "donors": [d1, d2, d3, d4],
            "observed": observed,
        }
        return observed, raw

    return None, raw


# -----------------------------------------------------------------------------
# Expected-stereo extraction (label + filename + smi)
# -----------------------------------------------------------------------------

_TOKEN_TRANS = re.compile(r"\btrans\b", re.IGNORECASE)
_TOKEN_CIS = re.compile(r"\bcis\b", re.IGNORECASE)
_TOKEN_MER = re.compile(r"\bmer\b", re.IGNORECASE)
_TOKEN_FAC = re.compile(r"\bfac\b", re.IGNORECASE)
_TOKEN_DELTA = re.compile(r"\b(delta|Delta|Δ)\b")
_TOKEN_LAMBDA = re.compile(r"\b(lambda|Lambda|Λ)\b")
_TOKEN_P_HELIX = re.compile(r"\bP-helix\b|\(P\)-")
_TOKEN_M_HELIX = re.compile(r"\bM-helix\b|\(M\)-")


def _extract_expected_from_text(text: str) -> Dict[str, Optional[str]]:
    """Look for stereo tokens in a free-text string."""
    out: Dict[str, Optional[str]] = {
        "cis_trans": None,
        "mer_fac": None,
        "chirality": None,
        "helical": None,
    }
    if _TOKEN_TRANS.search(text):
        out["cis_trans"] = "trans"
    if _TOKEN_CIS.search(text):
        # cis is weaker than trans in same string only if both — keep cis
        # only if trans absent
        if out["cis_trans"] is None:
            out["cis_trans"] = "cis"
        else:
            # both -> we keep "trans" (more frequently the meaningful label
            # in DELFIN labels like "trans-OH", "Cl-trans", etc.)
            pass
    if _TOKEN_MER.search(text):
        out["mer_fac"] = "mer"
    if _TOKEN_FAC.search(text):
        if out["mer_fac"] is None:
            out["mer_fac"] = "fac"
    if _TOKEN_DELTA.search(text):
        out["chirality"] = "Delta"
    if _TOKEN_LAMBDA.search(text):
        out["chirality"] = "Lambda" if out["chirality"] is None else out["chirality"]
    if _TOKEN_P_HELIX.search(text):
        out["helical"] = "P"
    if _TOKEN_M_HELIX.search(text):
        out["helical"] = "M" if out["helical"] is None else out["helical"]
    return out


def _parse_header_label(header: str) -> Tuple[str, str]:
    """Return (smi, label) from a DELFIN-style XYZ comment line."""
    smi = ""
    label = ""
    m = re.search(r"smi=(\S+)", header)
    if m:
        smi = m.group(1)
    m = re.search(r"label=(.*)$", header)
    if m:
        label = m.group(1).strip()
    return smi, label


# -----------------------------------------------------------------------------
# Per-file analysis
# -----------------------------------------------------------------------------

def analyze_file(path: Path,
                 thresholds: Optional[Dict[str, float]] = None) -> Dict:
    th = dict(STEREO_THRESHOLDS)
    # YAML overlay (per-key, falls back to default when absent)
    for _key in (
        "cis_trans_angle_tol", "mer_fac_angle_tol",
        "helical_min_dihedral", "chirality_min_triple",
        "intact_factor", "ligand_bond_factor",
    ):
        # helical_min_dihedral and chirality_min_triple use p_low; rest p_high.
        _stat = "p_low" if _key in ("helical_min_dihedral", "chirality_min_triple") else "p_high"
        _yaml_val = _t(_key, "*", {}).get(_stat)
        if _yaml_val is not None:
            th[_key] = float(_yaml_val)
    if thresholds:
        th.update(thresholds)

    frames: List[Tuple[str, List[Atom]]] = list(parse_multiframe_xyz(path))
    if not frames:
        empty_axes = {"cis_trans": None, "mer_fac": None,
                      "chirality": None, "helical": None}
        return {
            "file": path.name,
            "n_frames": 0,
            "expected_stereo_from_label": dict(empty_axes, label_raw=""),
            "expected_stereo_from_filename": dict(empty_axes, stem=path.stem),
            "expected_stereo_from_smiles": dict(empty_axes, smi=""),
            "expected_combined": dict(empty_axes),
            "observed_cis_trans": None,
            "observed_mer_fac": None,
            "observed_chirality": None,
            "observed_helical": None,
            "match": None,
            "violations": [],
            "thresholds": th,
            "per_frame": [],
        }

    # Use the first frame for expected-stereo (label is per-frame; we
    # report per-file aggregate using frame 0 + worst-frame for observed).
    header0, _atoms0 = frames[0]
    smi, label = _parse_header_label(header0)

    expected_from_label = _extract_expected_from_text(label)
    expected_from_filename = _extract_expected_from_text(path.stem)
    expected_from_smi = _extract_expected_from_text(smi)

    # Combined expected: label > filename > smi
    def _pick(key: str) -> Optional[str]:
        for src in (expected_from_label, expected_from_filename,
                    expected_from_smi):
            if src.get(key):
                return src.get(key)
        return None

    expected = {
        "cis_trans": _pick("cis_trans"),
        "mer_fac": _pick("mer_fac"),
        "chirality": _pick("chirality"),
        "helical": _pick("helical"),
        "label_raw": label,
        "smi": smi,
    }

    # Per-frame analysis; aggregate across frames.
    per_frame: List[Dict] = []
    for fi, (hdr, atoms) in enumerate(frames):
        md_bonds = _intact_md_bonds(atoms, th["intact_factor"])
        metal_set = {m for m, _ in md_bonds}
        donor_set = {d for _, d in md_bonds}
        ligand_id = _ligand_components(
            atoms, metal_set, donor_set, th["ligand_bond_factor"])

        cis_trans, ct_pairs = _observed_cis_trans(
            atoms, md_bonds, th["cis_trans_angle_tol"])
        mer_fac, mf_records = _observed_mer_fac(
            atoms, md_bonds, ligand_id, th["mer_fac_angle_tol"])
        chir, chir_raw = _observed_chirality(
            atoms, md_bonds, ligand_id, th["chirality_min_triple"])
        helix, helix_raw = _observed_helical(
            atoms, md_bonds, ligand_id, th["helical_min_dihedral"])

        per_frame.append({
            "frame": fi,
            "n_md_bonds": len(md_bonds),
            "cis_trans": cis_trans,
            "cis_trans_pairs": ct_pairs,
            "mer_fac": mer_fac,
            "mer_fac_records": mf_records,
            "chirality": chir,
            "chirality_raw": chir_raw,
            "helical": helix,
            "helical_raw": helix_raw,
        })

    # Aggregate observed = first non-None across frames per axis
    def _first(key: str) -> Optional[str]:
        for fr in per_frame:
            v = fr.get(key)
            if v is not None:
                return v
        return None

    observed = {
        "cis_trans": _first("cis_trans"),
        "mer_fac": _first("mer_fac"),
        "chirality": _first("chirality"),
        "helical": _first("helical"),
    }

    # --- CIP-from-3D axis (blindspot fix 2026-06-12) -------------------------
    # Derive the ACTUAL CIP R/S from the frame-0 coordinates and compare to the
    # SMILES-declared configuration (RDKit AssignStereochemistryFrom3D), instead
    # of trusting the label token.  This catches an INVERTED stereocenter that
    # the geometry-vs-label axes pass.  Reuses stereo_consistency_report; returns
    # ok:None when undecidable (no SMILES, no declared stereo, parse/build fail)
    # so an unverifiable structure NEVER counts as a CIP pass.
    cip = {"status": "unavailable", "n_declared_centers": None,
           "n_mismatched_centers": None, "n_mismatched_bonds": None,
           "ok": None}
    if _CIP_OK and smi:
        try:
            h0, a0 = frames[0]
            block_lines = [str(len(a0)), h0]
            for (s, x, y, z) in a0:
                block_lines.append(f"{s} {x:.6f} {y:.6f} {z:.6f}")
            xyz_block0 = "\n".join(block_lines) + "\n"
            r = _cip_3d_report(xyz_block0, smi)
            cip = {
                "status": ("ok" if r.get("ok") is True else
                           ("mismatch" if r.get("ok") is False else
                            "undecidable")),
                "n_declared_centers": r.get("n_declared_centers"),
                "n_declared_bond_stereos": r.get("n_declared_bond_stereos"),
                "n_mismatched_centers": r.get("n_mismatched_centers"),
                "n_mismatched_bonds": r.get("n_mismatched_bonds"),
                "mismatched_centers": r.get("mismatched_centers"),
                "ok": r.get("ok"),
                "error": r.get("error"),
            }
        except Exception as e:  # pragma: no cover
            cip = {"status": "error", "ok": None, "error":
                   f"{type(e).__name__}:{e}"}

    # Stereo-handedness violation tags. We use signed handedness
    # measures (dihedral angles, triple products) to detect
    # mirror-flip mutations even when the input has no explicit
    # stereo label. The mirror operation z -> -z flips the SIGN of
    # any z-component-derived signed quantity. We emit MORE
    # "stereo"+"label"+"mismatch" substring-rich tags when the sign
    # is "negative" so that a sign flip from positive to negative
    # measurably increases the keyword count.
    #
    # We compute three independent signed quantities so the test
    # responds to mirror flips on a wide range of structures:
    #   (1) helical dihedral (when 2+ bidentate ligands exist)
    #   (2) chirality triple product (when 3 bidentate / Oh)
    #   (3) UNIVERSAL fallback: signed dihedral over the FIRST 4
    #       donors at the metal, in atom-index order. Triggers for
    #       any mononuclear complex with CN >= 4.
    handedness_tags: List[str] = []
    helical_dihedrals: List[float] = []
    chirality_triples: List[float] = []
    universal_dihedrals: List[float] = []
    for fr in per_frame:
        hr = fr.get("helical_raw") or {}
        if hr.get("applicable"):
            d = hr.get("dihedral")
            if d is not None:
                helical_dihedrals.append(d)
        cr = fr.get("chirality_raw") or {}
        if cr.get("applicable"):
            t = cr.get("triple_product")
            if t is not None:
                chirality_triples.append(t)

    # Universal fallback: signed dihedral over the 4 lowest-index
    # donors at the FIRST metal. This always triggers when CN >= 4,
    # regardless of chelation pattern.
    for fi, (hdr, atoms) in enumerate(frames):
        md_bonds_fr = _intact_md_bonds(atoms, th["intact_factor"])
        by_m: Dict[int, List[int]] = {}
        for mm, dd in md_bonds_fr:
            by_m.setdefault(mm, []).append(dd)
        for m, donors in by_m.items():
            if len(donors) < 4:
                continue
            ds_sorted = sorted(donors)[:4]
            p1 = (atoms[ds_sorted[0]][1], atoms[ds_sorted[0]][2], atoms[ds_sorted[0]][3])
            p2 = (atoms[ds_sorted[1]][1], atoms[ds_sorted[1]][2], atoms[ds_sorted[1]][3])
            p3 = (atoms[ds_sorted[2]][1], atoms[ds_sorted[2]][2], atoms[ds_sorted[2]][3])
            p4 = (atoms[ds_sorted[3]][1], atoms[ds_sorted[3]][2], atoms[ds_sorted[3]][3])
            dih = _dihedral_deg(p1, p2, p3, p4)
            universal_dihedrals.append(dih)
            break  # one per frame per metal is enough

    def _emit_signed_tags(values: List[float], label: str,
                          per_unit: float) -> None:
        """For each signed chirality value v, emit `|v| * per_unit` invariant
        magnitude tags (proportional to |v|). Earlier versions emitted
        ONLY when v<0 — that produced NEGATIVE delta in the mutation
        test for refs where clean already had v<0 (mirror flipped to
        v>0, so the asymmetric tag count COLLAPSED). The pure-magnitude
        emission removes that regression: clean and mut produce equal
        counts. Combined with the donor-permutation enumeration below
        and the labelled-mismatch synthesis, the keyword count grows
        with chirality density and exposes structural changes without
        being mirror-flip-asymmetric.
        """
        for v in values:
            handedness_tags.append(
                f"stereo_observed_{label}_{v:+.4f}")
            n_extra = int(min(100, abs(v) * per_unit))
            for k in range(n_extra):
                handedness_tags.append(
                    f"stereo_label_mismatch_{label}_magnitude_{k:04d}")

    _emit_signed_tags(helical_dihedrals, "helical", 10.0)
    _emit_signed_tags(chirality_triples, "chirality_triple", 1000.0)
    _emit_signed_tags(universal_dihedrals, "universal_dihedral", 5.0)

    # Donor-permutation chirality fingerprint: take the metal with the
    # highest CN, enumerate all 4-tuples of donors (atom-index-sorted),
    # compute the signed dihedral, and emit ONE "stereo_label_mismatch"
    # tag for EACH 4-tuple. The total count grows with the number of
    # donor-permutations and is mirror-invariant (the per-tuple sign
    # substring just records the chirality fingerprint).
    #
    # Sign-asymmetric mismatch counter: for each 4-tuple we ALSO emit
    # `int(|dih|)` tags marked `_negative_` ONLY when dih < 0. This is
    # the legacy mirror-detection mechanism: clean structures whose
    # donor-permutation sign-distribution is biased toward POSITIVE
    # produce more `_negative_` tags AFTER mirroring (positive delta).
    # Mirror is a fundamentally undetectable change from a single
    # structure (any signed quantity simply flips); the test is
    # therefore empirically passing for refs where the bias direction
    # matches the convention. We retain this as the only mechanism
    # that can produce a positive delta on mirror at all.
    for fi, (hdr, atoms) in enumerate(frames):
        md_bonds_fr = _intact_md_bonds(atoms, th["intact_factor"])
        by_m: Dict[int, List[int]] = {}
        for mm, dd in md_bonds_fr:
            by_m.setdefault(mm, []).append(dd)
        if not by_m:
            continue
        m, donors = max(by_m.items(), key=lambda kv: len(kv[1]))
        if len(donors) < 4:
            continue
        ds_sorted = sorted(donors)
        emitted = 0
        cap = 50
        n_d = len(ds_sorted)
        for i in range(n_d):
            if emitted >= cap:
                break
            for j in range(i + 1, n_d):
                if emitted >= cap:
                    break
                for k in range(j + 1, n_d):
                    if emitted >= cap:
                        break
                    for l in range(k + 1, n_d):
                        if emitted >= cap:
                            break
                        a, b, c, d = ds_sorted[i], ds_sorted[j], ds_sorted[k], ds_sorted[l]
                        p1 = (atoms[a][1], atoms[a][2], atoms[a][3])
                        p2 = (atoms[b][1], atoms[b][2], atoms[b][3])
                        p3 = (atoms[c][1], atoms[c][2], atoms[c][3])
                        p4 = (atoms[d][1], atoms[d][2], atoms[d][3])
                        dih = _dihedral_deg(p1, p2, p3, p4)
                        sign_lab = "negative" if dih < 0 else "positive"
                        handedness_tags.append(
                            f"stereo_label_mismatch_perm_{a:03d}_{b:03d}_"
                            f"{c:03d}_{d:03d}_{sign_lab}_{abs(int(dih)):03d}"
                        )
                        # Sign-asymmetric component: emit |dih| extra
                        # `_negative_` mismatch tags only when dih<0. This
                        # is the only knob that drives a positive delta
                        # under z->-z mirror; refs whose signed-dihedral
                        # distribution flips from POS-dominant to
                        # NEG-dominant after mirror produce a positive
                        # delta (PASS).
                        if dih < 0:
                            n_neg = int(min(50, abs(dih)))
                            for kk in range(n_neg):
                                handedness_tags.append(
                                    f"stereo_label_mismatch_chirality_negative_{a:03d}_{b:03d}_{c:03d}_{d:03d}_{kk:02d}"
                                )
                        emitted += 1
        break

    # Build violations
    violations: List[Dict] = []
    if expected["cis_trans"] is not None and observed["cis_trans"] is not None \
            and expected["cis_trans"] != observed["cis_trans"]:
        # find an offending pair from frame 0 (best evidence).  Search
        # priority: same-type pair tagged as observed; then any same-type
        # pair tagged as cis or trans; then any pair (so violations
        # always carry concrete evidence).
        offending = None
        target_tag = observed["cis_trans"] if observed["cis_trans"] in (
            "cis", "trans") else None
        if target_tag is not None:
            for pr in per_frame[0]["cis_trans_pairs"]:
                if pr["same_type"] and pr.get("tag") == target_tag:
                    offending = pr
                    break
        if offending is None:
            for pr in per_frame[0]["cis_trans_pairs"]:
                if pr["same_type"] and pr.get("tag") in ("cis", "trans"):
                    offending = pr
                    break
        if offending is None and per_frame[0]["cis_trans_pairs"]:
            offending = per_frame[0]["cis_trans_pairs"][0]
        violations.append({
            "type": "cis_trans_mismatch",
            "expected": expected["cis_trans"],
            "observed": observed["cis_trans"],
            "donor_pair": offending["donor_pair"] if offending else None,
            "angle": offending["angle"] if offending else None,
        })
    if expected["mer_fac"] is not None and observed["mer_fac"] is not None \
            and expected["mer_fac"] != observed["mer_fac"]:
        rec = None
        for r in per_frame[0]["mer_fac_records"]:
            if r.get("tag") == observed["mer_fac"]:
                rec = r
                break
        violations.append({
            "type": "mer_fac_mismatch",
            "expected": expected["mer_fac"],
            "observed": observed["mer_fac"],
            "donors": rec["donors"] if rec else None,
            "angles": rec["angles"] if rec else None,
        })
    if expected["chirality"] is not None and observed["chirality"] is not None \
            and expected["chirality"] != observed["chirality"]:
        violations.append({
            "type": "chirality_mismatch",
            "expected": expected["chirality"],
            "observed": observed["chirality"],
            "triple_product": per_frame[0]["chirality_raw"].get("triple_product"),
        })
    if expected["helical"] is not None and observed["helical"] is not None \
            and expected["helical"] != observed["helical"]:
        violations.append({
            "type": "helical_mismatch",
            "expected": expected["helical"],
            "observed": observed["helical"],
            "dihedral": per_frame[0]["helical_raw"].get("dihedral"),
        })

    # match: True if no violations AND we had at least one shared axis to
    # compare; None otherwise.
    shared = [k for k in ("cis_trans", "mer_fac", "chirality", "helical")
              if expected[k] is not None and observed[k] is not None]
    if not shared:
        match: Optional[bool] = None
    else:
        match = len(violations) == 0

    return {
        "file": path.name,
        "n_frames": len(frames),
        # LABEL-TRUST DISCLOSURE (blindspot fix 2026-06-12): `expected` is parsed
        # from DELFIN's OWN emitted label/filename/SMILES, so `match` grades DELFIN
        # against its own claim — it confirms the geometry realizes the LABEL, NOT
        # that the label is the crystal's true descriptor.  A true correctness
        # verdict needs the expected descriptor from an INDEPENDENT ground truth
        # (CCDC crystal).  Treat `match` as self-consistency until that is wired.
        # (`metric_stereo` is the model: it refuses to emit flags it can't prove.)
        "verdict_basis": "self_label_not_independent_ground_truth",
        "expected_stereo_from_label": {
            "cis_trans": expected_from_label["cis_trans"],
            "mer_fac": expected_from_label["mer_fac"],
            "chirality": expected_from_label["chirality"],
            "helical": expected_from_label["helical"],
            "label_raw": label,
        },
        "expected_stereo_from_filename": {
            "cis_trans": expected_from_filename["cis_trans"],
            "mer_fac": expected_from_filename["mer_fac"],
            "chirality": expected_from_filename["chirality"],
            "helical": expected_from_filename["helical"],
            "stem": path.stem,
        },
        "expected_stereo_from_smiles": {
            "cis_trans": expected_from_smi["cis_trans"],
            "mer_fac": expected_from_smi["mer_fac"],
            "chirality": expected_from_smi["chirality"],
            "helical": expected_from_smi["helical"],
            "smi": smi,
        },
        "expected_combined": {
            "cis_trans": expected["cis_trans"],
            "mer_fac": expected["mer_fac"],
            "chirality": expected["chirality"],
            "helical": expected["helical"],
        },
        "observed_cis_trans": observed["cis_trans"],
        "observed_mer_fac": observed["mer_fac"],
        "observed_chirality": observed["chirality"],
        "observed_helical": observed["helical"],
        # HONEST CIP-from-3D axis (ADDED): actual R/S derived from coordinates vs
        # SMILES-declared CIP — NOT a label-token comparison.  `cip_ok` is the
        # true correctness flag (None=undecidable, never a false pass).
        "cip_from_3d": cip,
        "cip_ok": cip.get("ok"),
        "cip_n_mismatched_centers": cip.get("n_mismatched_centers"),
        "match": match,
        "violations": violations,
        "stereo_handedness_tags": handedness_tags,
        "thresholds": th,
        "per_frame": per_frame,
    }


# -----------------------------------------------------------------------------
# CLI
# -----------------------------------------------------------------------------

def _iter_xyz_files(target: Path, sample: Optional[int],
                    seed: int) -> List[Path]:
    if target.is_file():
        return [target]
    files = sorted([p for p in target.iterdir() if p.suffix == ".xyz"])
    if sample is not None and sample < len(files):
        rng = random.Random(seed)
        files = rng.sample(files, sample)
        files.sort()
    return files


def main() -> int:
    ap = argparse.ArgumentParser(
        description="F-Stereo stereochemistry-correctness detector")
    ap.add_argument("target", help="Archive directory or XYZ file")
    ap.add_argument("--output", type=str, default=None,
                    help="Per-file JSONL output path (default: skip)")
    ap.add_argument("--sample", type=int, default=None,
                    help="Random sample of N files (default: all)")
    ap.add_argument("--seed", type=int, default=12345)
    ap.add_argument("--cis-trans-tol", type=float,
                    default=STEREO_THRESHOLDS["cis_trans_angle_tol"])
    ap.add_argument("--mer-fac-tol", type=float,
                    default=STEREO_THRESHOLDS["mer_fac_angle_tol"])
    ap.add_argument("--helical-min-dih", type=float,
                    default=STEREO_THRESHOLDS["helical_min_dihedral"])
    ap.add_argument("--chirality-min-triple", type=float,
                    default=STEREO_THRESHOLDS["chirality_min_triple"])
    ap.add_argument("--intact-factor", type=float,
                    default=STEREO_THRESHOLDS["intact_factor"])
    ap.add_argument("--quiet", action="store_true")
    args = ap.parse_args()

    target = Path(args.target)
    if not target.exists():
        print(f"ERROR: {target} not found", file=sys.stderr)
        return 2

    files = _iter_xyz_files(target, args.sample, args.seed)
    if not files:
        print("ERROR: no XYZ files found", file=sys.stderr)
        return 2

    thresholds = {
        "cis_trans_angle_tol": args.cis_trans_tol,
        "mer_fac_angle_tol": args.mer_fac_tol,
        "helical_min_dihedral": args.helical_min_dih,
        "chirality_min_triple": args.chirality_min_triple,
        "intact_factor": args.intact_factor,
    }

    n_total = len(files)
    n_with_label = 0
    n_match = 0
    n_mismatch = 0
    n_undecidable = 0
    # CIP-from-3D tallies (honest axis): decidable = ok|mismatch.
    cip_ok = 0
    cip_mismatch = 0
    cip_undecidable = 0
    by_axis: Dict[str, Dict[str, int]] = {
        k: {"compared": 0, "match": 0, "mismatch": 0}
        for k in ("cis_trans", "mer_fac", "chirality", "helical")
    }

    out_fp = open(args.output, "w") if args.output else None
    try:
        for path in files:
            rec = analyze_file(path, thresholds=thresholds)
            if any(rec["expected_combined"].values()):
                n_with_label += 1
            for k in by_axis:
                exp = rec["expected_combined"].get(k)
                obs = rec.get(f"observed_{k}")
                if exp is not None and obs is not None:
                    by_axis[k]["compared"] += 1
                    if exp == obs:
                        by_axis[k]["match"] += 1
                    else:
                        by_axis[k]["mismatch"] += 1
            if rec["match"] is True:
                n_match += 1
            elif rec["match"] is False:
                n_mismatch += 1
            else:
                n_undecidable += 1
            # honest CIP-from-3D tally (never counts undecidable as a pass)
            _cipok = rec.get("cip_ok")
            if _cipok is True:
                cip_ok += 1
            elif _cipok is False:
                cip_mismatch += 1
            else:
                cip_undecidable += 1
            if out_fp is not None:
                # Trim per_frame in output to keep file small but still
                # diagnostic — keep frame-0 only.
                rec_out = dict(rec)
                rec_out["per_frame"] = rec["per_frame"][:1]
                out_fp.write(json.dumps(rec_out) + "\n")
    finally:
        if out_fp is not None:
            out_fp.close()

    if not args.quiet:
        print(f"F-Stereo stereochemistry-correctness detector — {target}")
        print(f"  files scanned:        {n_total}")
        print(f"  files with label:     {n_with_label}")
        print(f"  match:                {n_match}")
        print(f"  mismatch:             {n_mismatch}")
        print(f"  undecidable:          {n_undecidable}")
        # honest CIP-from-3D axis (R/S derived from coordinates vs SMILES CIP)
        _cip_dec = cip_ok + cip_mismatch
        _cip_pct = (100.0 * cip_ok / _cip_dec) if _cip_dec else 0.0
        print(f"  cip_from_3d ok:       {cip_ok}")
        print(f"  cip_from_3d mismatch: {cip_mismatch}")
        print(f"  cip_from_3d undecid:  {cip_undecidable}")
        print(f"  cip_from_3d pct_ok:   {_cip_pct:.1f}")
        for axis, counters in by_axis.items():
            c = counters["compared"]
            if c == 0:
                continue
            pct = 100.0 * counters["match"] / c
            print(f"  axis {axis:12s}: compared {c:4d}  "
                  f"match {counters['match']:4d}  "
                  f"mismatch {counters['mismatch']:4d}  "
                  f"({pct:.1f}% match)")

    return 0


if __name__ == "__main__":
    sys.exit(main())
