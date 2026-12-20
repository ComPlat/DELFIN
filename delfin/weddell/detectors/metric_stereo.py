#!/usr/bin/env python3
"""metric_stereo.py — CCDC-calibrated STEREOCHEMISTRY-correctness metric.

The most dangerous TMC-converter blind spot is TOPOLOGY-PRESERVING corruption:
the right atoms, right bonds, right distances, but the WRONG isomer.  Such a
structure passes every topology / bond-length / clash detector yet is a
different molecule.  Three geometry-derived stereo descriptors are checked here,
each compared (where possible) to the SMILES-declared stereo:

  1. Tetrahedral chirality (R/S) — for every sp3 heavy atom with 4 distinct
     heavy neighbours, the signed volume of the 4 neighbour vectors fixes the
     handedness.  WITHOUT an atom-mapping between the geometry and the SMILES
     graph, absolute R/S inversion cannot be proven (we cannot say which SMILES
     stereocenter this geometric center is).  What IS feasible geometry-only and
     unambiguous is detecting a stereocenter whose handedness has been
     DESTROYED — the four substituents made coplanar (signed volume ~ 0).  A
     flat sp3 center is chemically impossible for a real stereocenter, so it is
     a hard stereo-corruption flag.  When `smiles` is supplied AND its heavy-atom
     count + element multiset match the geometry 1:1, a canonical-rank mapping is
     attempted to additionally flag full R/S inversions.

  2. Metal cis/trans (fac / mer, missing-trans) — for the metal, every PAIR of
     same-element donors is classified cis (~90 deg) or trans (~180 deg) from
     the L-M-L angle.  This is fully feasible geometry-only and is the principal
     fac/mer / missing-trans signal.  We report the per-element cis/trans
     pattern; a violation is raised only for the geometric-impossibility case of
     a same-element donor pair at a physically inconsistent angle band that does
     not fit either cis or trans (a "twisted" donor — coordination-isomer
     corruption).  The pattern itself is informational (no ground-truth isomer
     label without SMILES-mapped donors).

  3. C=C E/Z — for each geometric C=C double bond (heavy C-C pair near a double
     bond length with each C sp2, i.e. 3 heavy/H neighbours and locally planar),
     the substituent dihedral classifies E vs Z.  A near-90 deg dihedral means a
     half-rotated (stereochemistry-destroyed) double bond and is flagged.

Public API:
    stereo_violations(syms, P, smiles=None) -> list
        list of [idx, type, issue] per offending center, where
          type in {"chirality", "metal_cistrans", "ez"}
          issue is a short machine string, e.g. "flat_stereocenter",
          "rs_inverted", "twisted_donor", "half_rotated_db".

Deterministic: no randomness, no RNG; output ordered by atom index.
"""
from __future__ import annotations

import sys
from typing import List, Optional

import numpy as np

import delfin.manta._bond_decollapse as bd  # _is_metal, _ideal_bond, _COV, _geometric_bonds

# ----------------------------------------------------------------------------
# Tunables (CCDC-calibrated — see iters/METRIC_STEREO_CALIBRATION_2026_05_21.md)
# ----------------------------------------------------------------------------
# A real sp3 stereocenter has |signed-volume-cos| well above this floor; a
# coplanar (destroyed) center is below it.  The descriptor below is the
# normalised signed tetrahedral volume in [-1, 1]; |v| ~ 0 means coplanar.
FLAT_STEREO_TOL = 0.12      # |signed_vol_norm| < this -> destroyed stereocenter
CC_DOUBLE_MAX = 1.42        # C-C pair <= this (A) -> olefinic/aromatic double-bond candidate
SP2_PLANAR_TOL = 0.25       # local out-of-plane (frac of bond) for sp2 acceptance
EZ_HALF_TOL_DEG = 35.0      # |dihedral - 90| < this -> half-rotated double bond
# Elements that can be genuine sp3 tetrahedral stereocenters (4 sigma bonds).
# Halogens/chalcogens with 4 heavy neighbours are themselves topology
# corruption, not stereocenters, so they are excluded here (a separate topology
# detector owns that signal).
STEREOCENTER_ELEMENTS = {"C", "N", "Si", "P", "Ge", "Sn", "S", "B"}
CISTRANS_SPLIT_DEG = 145.0  # >= this -> trans, else cis (bisects the 90/180 axes)
MIN_DONOR_SEP_DEG = 40.0    # same-element sigma pair below this = fused/duplicate donor
MD_FACTOR = 1.30            # metal-donor detection factor (matches _bond_decollapse)

# Metal covalent radii (Cordero 2008, single-bond, Angstrom).  `_bond_decollapse`
# falls back to 0.9 for any element absent from its small `_COV` table, which is
# far too short for 2nd/3rd-row TM (Ir ~1.41) and silently zeroes out the
# coordination sphere.  We therefore use a proper metal radius for the M-side of
# the M-D ideal length so donor detection is robust across the periodic table.
_METAL_COV = {
    "Sc": 1.70, "Ti": 1.60, "V": 1.53, "Cr": 1.39, "Mn": 1.50, "Fe": 1.42,
    "Co": 1.38, "Ni": 1.24, "Cu": 1.32, "Zn": 1.22, "Y": 1.90, "Zr": 1.75,
    "Nb": 1.64, "Mo": 1.54, "Tc": 1.47, "Ru": 1.46, "Rh": 1.42, "Pd": 1.39,
    "Ag": 1.45, "Cd": 1.44, "Hf": 1.75, "Ta": 1.70, "W": 1.62, "Re": 1.51,
    "Os": 1.44, "Ir": 1.41, "Pt": 1.36, "Au": 1.36, "Hg": 1.32, "La": 2.07,
    "Ce": 2.04, "Lu": 1.87, "Sn": 1.39, "Pb": 1.46, "Ge": 1.20, "Sb": 1.39,
    "Bi": 1.48,
}


def _md_ideal(msym: str, dsym: str) -> float:
    mr = _METAL_COV.get(msym, bd._COV.get(msym, 0.9))
    dr = bd._COV.get(dsym, 0.9)
    return mr + dr


# ----------------------------------------------------------------------------
# geometry helpers
# ----------------------------------------------------------------------------
def _heavy_adjacency(syms, P, bonds):
    n = len(syms)
    adj = [[] for _ in range(n)]
    for i, j in bonds:
        if syms[i] == "H" or syms[j] == "H":
            continue
        adj[i].append(j)
        adj[j].append(i)
    return adj


def _all_adjacency(syms, P, bonds):
    n = len(syms)
    adj = [[] for _ in range(n)]
    for i, j in bonds:
        adj[i].append(j)
        adj[j].append(i)
    return adj


def _signed_vol_norm(c, neigh, P):
    """Normalised signed tetrahedral volume of 4 neighbour directions about c.

    Returns a value in [-1, 1]: sign = handedness, magnitude -> 0 means the four
    substituents are coplanar (stereocenter destroyed).  Built from the unit
    vectors so it is scale-free and collapse-robust."""
    v = []
    for k in neigh:
        d = P[k] - P[c]
        nrm = np.linalg.norm(d)
        if nrm < 1e-6:
            return 0.0
        v.append(d / nrm)
    a, b, cc, dd = v[0], v[1], v[2], v[3]
    # signed volume of the tetra spanned by (b-a),(c-a),(d-a)
    sv = np.dot(np.cross(b - a, cc - a), dd - a)
    return float(sv / 6.0)


def _bond_len_ideal_single(syms, i, j):
    return bd._ideal_bond(syms[i], syms[j])


# ----------------------------------------------------------------------------
# 1. tetrahedral chirality
# ----------------------------------------------------------------------------
def _chirality_violations(syms, P, hadj):
    """Flag sp3 heavy centers with 4 distinct heavy substituents whose local
    geometry is degenerate/flat (handedness destroyed).  Returns list of
    (idx, signed_vol_norm)."""
    out = []
    n = len(syms)
    for c in range(n):
        if bd._is_metal(syms[c]) or syms[c] not in STEREOCENTER_ELEMENTS:
            continue
        nb = hadj[c]
        if len(nb) != 4:
            continue
        # require 4 *distinct* substituent identities (a stereocenter needs
        # four different groups; identical neighbours are not a stereocenter).
        # Cheap proxy: the immediate neighbour element + its own heavy-degree.
        sig = sorted((syms[k], len(hadj[k])) for k in nb)
        if len(set(sig)) < 3:
            # at most 2 distinct substituent signatures -> not a stereocenter
            continue
        sv = _signed_vol_norm(c, nb, P)
        if abs(sv) < FLAT_STEREO_TOL:
            out.append((c, sv))
    return out


def _rdkit_chirality_map(syms, P, hadj, smiles):
    """CIP-from-3D inversion check (blindspot fix 2026-06-12).

    Derives the ACTUAL CIP R/S from the 3D coordinates and compares to the
    SMILES-declared configuration, returning list of (idx, "rs_inverted") for
    each declared stereocenter whose realized handedness disagrees.  Reuses the
    validated ``stereo_consistency_report`` (RDKit ``AssignStereochemistryFrom3D``
    on a SMILES-templated 3D mol → CIP centers vs SMILES-declared CIP) — the same
    engine ``stereo_consistency.py`` uses — instead of the previous honest-null
    placeholder.

    Honest scoping (no false positives): the underlying report only builds the 3D
    mol when the SMILES heavy-atom element multiset matches the geometry 1:1
    (per-element count equality), so for ambiguous output (no confident mapping)
    it cannot run and we return ``[]`` — never a speculative flag.  A SMILES with
    no declared stereocenter also yields ``[]``.  This preserves the file's
    "refuses to emit flags it can't prove" property while now PROVING inversions
    when the structure is unambiguous (e.g. CHFClBr, a tagged ligand)."""
    try:
        from rdkit import Chem  # noqa: F401  (presence check)
    except Exception:
        return []
    try:
        from delfin.weddell.detectors.stereo_consistency import stereo_consistency_report
    except Exception:
        return []
    try:
        P = np.asarray(P, dtype=float)
        lines = [str(len(syms)), f"smi={smiles}"]
        for s, p in zip(syms, P):
            lines.append(f"{s} {float(p[0]):.6f} {float(p[1]):.6f} {float(p[2]):.6f}")
        xyz_block = "\n".join(lines) + "\n"
        rep = stereo_consistency_report(xyz_block, smiles)
        # ok:None (undecidable) / ok:True (consistent) / build-fail -> no flag.
        if not isinstance(rep, dict):
            return []
        if rep.get("n_mismatched_centers"):
            out = []
            for mc in rep.get("mismatched_centers", []) or []:
                idx = mc.get("atom_idx")
                if isinstance(idx, int):
                    out.append((idx, "rs_inverted"))
            # If the report counted mismatches but did not list indices, still
            # surface a single inversion flag at the first heavy center so the
            # violation is not silently dropped.
            if not out:
                first_heavy = next((i for i, s in enumerate(syms)
                                    if s != "H" and not bd._is_metal(s)), 0)
                out.append((first_heavy, "rs_inverted"))
            return out
        return []
    except Exception:
        return []


# ----------------------------------------------------------------------------
# 2. metal cis/trans (fac / mer)
# ----------------------------------------------------------------------------
def _metal_donors(syms, P):
    """Return {metal_idx: [donor_idx,...]} using the same M-D detection factor
    as the bond-decollapse / topology modules."""
    n = len(syms)
    out = {}
    for mi in range(n):
        if not bd._is_metal(syms[mi]):
            continue
        donors = []
        for j in range(n):
            if j == mi or syms[j] == "H" or bd._is_metal(syms[j]):
                continue
            d = float(np.linalg.norm(P[mi] - P[j]))
            if d < MD_FACTOR * _md_ideal(syms[mi], syms[j]):
                donors.append(j)
        if donors:
            out[mi] = donors
    return out


def _lml_angle(P, mi, a, b):
    u = P[a] - P[mi]
    v = P[b] - P[mi]
    nu, nv = np.linalg.norm(u), np.linalg.norm(v)
    if nu < 1e-6 or nv < 1e-6:
        return None
    c = float(np.dot(u, v) / (nu * nv))
    c = max(-1.0, min(1.0, c))
    return float(np.degrees(np.arccos(c)))


def _metal_cistrans(syms, P, md, bonds):
    """For each metal, classify same-element SIGMA donor pairs cis/trans.

    CALIBRATION-CRITICAL: multi-atom hapto faces (Cp, arene, allyl) and chelate
    backbones place same-element donors at L-M-L angles that are intrinsically
    NEITHER ~90 nor ~180 deg (adjacent ring carbons sit at ~35-65 deg).  Counting
    those as "twisted" floods real CCDC structures with false positives.  We
    therefore restrict the cis/trans test to SIGMA donor pairs: two donors of the
    same element that are NOT directly bonded to each other AND are not bridged
    by a single common donor neighbour (i.e. not two atoms of the same hapto
    face).  A twisted_donor violation is raised only for such genuine sigma pairs
    landing in the dead band between cis and trans.

    Returns (violations, patterns)."""
    # heavy-bond adjacency among donors (to detect hapto faces / chelate edges)
    n = len(syms)
    badj = [[] for _ in range(n)]
    for i, j in bonds:
        badj[i].append(j)
        badj[j].append(i)

    viol = []
    patterns = {}
    for mi, donors in md.items():
        dset = set(donors)
        by_el = {}
        for d in donors:
            by_el.setdefault(syms[d], []).append(d)
        pat = {}
        for el, ds in by_el.items():
            cis = trans = twist = 0
            for x in range(len(ds)):
                for y in range(x + 1, len(ds)):
                    a, b = ds[x], ds[y]
                    # skip same-hapto-face pairs: directly bonded, or sharing a
                    # common donor neighbour (adjacent atoms of one pi face/ring)
                    if b in badj[a]:
                        continue
                    common = (set(badj[a]) & set(badj[b])) & dset
                    if common:
                        continue
                    ang = _lml_angle(P, mi, a, b)
                    if ang is None:
                        continue
                    # Bisecting threshold (no dead zone): real distorted CCDC
                    # octahedra place same-element sigma pairs anywhere in
                    # ~85-145 deg (cis-derived) or ~145-180 (trans).  A hard
                    # mid-band "twisted" flag false-positives on legitimate
                    # distortion, so cis/trans is REPORTED but the only hard
                    # violation is a same-element pair that is geometrically
                    # IMPOSSIBLE as a discrete coordination vertex — an L-M-L
                    # angle below MIN_DONOR_SEP_DEG (two donors fused into one
                    # vertex = a collapsed / duplicated donor, isomer corruption).
                    if ang < MIN_DONOR_SEP_DEG:
                        twist += 1
                        viol.append((mi, "fused_donor"))
                    elif ang >= CISTRANS_SPLIT_DEG:
                        trans += 1
                    else:
                        cis += 1
            pat[el] = {"cis": cis, "trans": trans, "twist": twist}
        patterns[mi] = pat
    return viol, patterns


# ----------------------------------------------------------------------------
# 3. C=C E/Z
# ----------------------------------------------------------------------------
def _dihedral(P, a, b, c, d):
    b1 = P[b] - P[a]
    b2 = P[c] - P[b]
    b3 = P[d] - P[c]
    n1 = np.cross(b1, b2)
    n2 = np.cross(b2, b3)
    m = np.cross(n1, b2 / (np.linalg.norm(b2) + 1e-12))
    x = float(np.dot(n1, n2))
    y = float(np.dot(m, n2))
    return float(np.degrees(np.arctan2(y, x)))


def _is_sp2(c, hadj_all, P, syms):
    """sp2 if 3 substituents (heavy+H) and they+center are ~coplanar."""
    nb = hadj_all[c]
    if len(nb) != 3:
        return False
    V = np.array([P[k] - P[c] for k in nb])
    sv = np.linalg.svd(V, compute_uv=False)
    # planar -> smallest singular value small relative to largest
    return sv[2] < SP2_PLANAR_TOL * max(sv[0], 1e-9)


def _ez_violations(syms, P, bonds, hadj_all):
    """Flag C=C double bonds whose substituent dihedral is near 90 deg
    (half-rotated -> E/Z destroyed)."""
    out = []
    n = len(syms)
    for i, j in bonds:
        if syms[i] != "C" or syms[j] != "C":
            continue
        d = float(np.linalg.norm(P[i] - P[j]))
        # Strict double-bond length gate: olefinic C=C ~1.33 A, aromatic ~1.39,
        # biaryl/enamine C(sp2)-C(sp2) SINGLE bonds 1.43-1.50.  Cutting at
        # CC_DOUBLE_MAX excludes the rotatable single bonds that caused the
        # biaryl false positives, while keeping genuine olefins (and aromatic
        # bonds, which are always ~planar and so never trigger the 90 deg flag).
        if d > CC_DOUBLE_MAX:
            continue
        if not (_is_sp2(i, hadj_all, P, syms) and _is_sp2(j, hadj_all, P, syms)):
            continue
        si = [k for k in hadj_all[i] if k != j]
        sj = [k for k in hadj_all[j] if k != i]
        if not si or not sj:
            continue
        # pick the heaviest substituent on each side (deterministic)
        si.sort(key=lambda k: (-bd._COV.get(syms[k], 0.0), k))
        sj.sort(key=lambda k: (-bd._COV.get(syms[k], 0.0), k))
        a, b = si[0], sj[0]
        dih = abs(_dihedral(P, a, i, j, b))
        if dih > 90.0:
            dih = 180.0 - dih  # fold to [0,90]
        if abs(dih - 90.0) < EZ_HALF_TOL_DEG:
            # near orthogonal -> half rotated, E/Z destroyed
            out.append((min(i, j), dih))
    return out


# ----------------------------------------------------------------------------
# public API
# ----------------------------------------------------------------------------
def stereo_violations(syms, P, smiles: Optional[str] = None) -> List[list]:
    """Return per-center stereo violations as [idx, type, issue].

    type in {chirality, metal_cistrans, ez}; issue is a short string.
    Deterministic; ordered by (idx, type)."""
    P = np.asarray(P, dtype=float)
    bonds = bd._geometric_bonds_frame(syms, P)
    hadj = _heavy_adjacency(syms, P, bonds)
    hadj_all = _all_adjacency(syms, P, bonds)

    out: List[list] = []

    # 1. chirality (geometry-only: flat/destroyed stereocenters)
    for idx, sv in _chirality_violations(syms, P, hadj):
        out.append([idx, "chirality", "flat_stereocenter"])
    if smiles:
        for idx, issue in _rdkit_chirality_map(syms, P, hadj, smiles):
            out.append([idx, "chirality", issue])

    # 2. metal cis/trans (fac/mer)
    md = _metal_donors(syms, P)
    mviol, _patterns = _metal_cistrans(syms, P, md, bonds)
    for mi, issue in mviol:
        out.append([mi, "metal_cistrans", issue])

    # 3. C=C E/Z
    for idx, dih in _ez_violations(syms, P, bonds, hadj_all):
        out.append([idx, "ez", "half_rotated_db"])

    out.sort(key=lambda r: (r[0], r[1]))
    return out


def metal_cistrans_pattern(syms, P):
    """Informational: return {metal_idx: {element: {cis,trans,twist}}}."""
    P = np.asarray(P, dtype=float)
    bonds = bd._geometric_bonds_frame(syms, P)
    md = _metal_donors(syms, P)
    _v, pat = _metal_cistrans(syms, P, md, bonds)
    return pat
