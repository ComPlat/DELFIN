#!/usr/bin/env python3
"""find_isomer_coverage_named.py — geometric isomer-namer.

For each frame in a DELFIN multi-frame XYZ archive:

    * Identify the metal centre and its donors via covalent-radius cutoffs
      (same approach as ``find_chelate_planarity.py``).
    * Classify the coordination polyhedron geometrically by best-fit
      among DELFIN's idealised vertex sets (LIN, TS, TP, OH, SQ, SAP,
      ...) — using Procrustes/Kabsch on the unit sphere.
    * Recover the donor permutation against the canonical vertices via
      Hungarian assignment.
    * Construct the canonical-form tuple in DELFIN's exact convention
      (mirrors ``_canonical_oh``, ``_canonical_tpr`` etc. from
      ``smiles_converter.py``) and the corresponding human-readable label
      from ``_label_from_canonical_form``.
    * Match the geometric label against the **theoretical** isomer set
      enumerated by DELFIN's own Pólya/Burnside enumerator
      (``theoretical_isomers.py``).  Result: each frame is named as one
      of the theoretical isomers — or flagged ``unknown`` if none match.

In contrast to ``find_isomer_coverage_gap.py`` (which compares DELFIN's
own ``label=`` strings against the theoretical set and frequently misses
because DELFIN emits geometry-prefix or post-UFF reclassified labels),
this detector is **purely geometric**: it does not trust DELFIN's label
output at all.  It looks at the actual 3D coordination polyhedron and
asks "which named theoretical isomer is this?".

Output per SMILES record (one record per metal centre)::

    {
      "smiles_id": "X10-SYS0004_3d_Co_CN5_hetero",
      "metal": "Co",
      "metal_idx": 4,
      "cn": 6,
      "polyhedron_class": "bis-tridentate-NOO+NOO",
      "theoretical_isomers": ["O-trans", "all-trans", "top-NOO/bot-NOO", ...],
      "observed_isomers": [
        {"frame": 0, "delfin_label": "cis-cross-O",
         "best_geom": "OH",
         "geometric_canonical": "('OH', (('N','O'),('N','O'),('O','O')))",
         "matched_name": "O-trans",
         "rmsd": 0.21},
        ...
      ],
      "named_observed": ["O-trans", "all-trans"],
      "named_missing": ["top-NOO/bot-NOO", ...],
      "coverage_pct": 50.0,
      "n_frames": 8,
      "n_frames_unknown_geometry": 0
    }

Universal: NO refcode-pattern matching, NO ligand-name dictionaries.
Polyhedron-class is derived only from (CN, ligand denticity-pattern,
donor-element multisets per ligand).

CLI::

    python find_isomer_coverage_named.py <archive_dir> [--sample N]
        [--output PATH] [--smiles-pool <pool-file>]
        [--procs 30]
"""
from __future__ import annotations

import argparse
import json
import math
import multiprocessing as mp
import os
import random
import re
import sys
from collections import Counter, defaultdict
from pathlib import Path
from typing import Dict, Iterator, List, Optional, Tuple

import numpy as np
from scipy.optimize import linear_sum_assignment

from delfin.weddell import _config

SCRIPTS_DIR = Path(__file__).resolve().parent

from delfin.weddell.detectors.find_topology_loss import (  # noqa: E402
    label_from_filename,
    label_from_header,
    load_pool,
    class_of,
)
from delfin.weddell.detectors.find_triangle_h import parse_multiframe_xyz  # noqa: E402
from delfin.weddell.detectors.theoretical_isomers import theoretical_isomer_count  # noqa: E402
from delfin.weddell.detectors.find_isomer_coverage_gap import (  # noqa: E402
    batch_enumerate,
)


# ---------------------------------------------------------------------- #
# Metal & donor identification (same as find_chelate_planarity.py)
# ---------------------------------------------------------------------- #

METALS = set("Sc Ti V Cr Mn Fe Co Ni Cu Zn "
             "Y  Zr Nb Mo Tc Ru Rh Pd Ag Cd "
             "Hf Ta W  Re Os Ir Pt Au Hg "
             "La Ce Pr Nd Pm Sm Eu Gd Tb Dy Ho Er Tm Yb Lu".split())
DONOR_CUT = {"N": 2.40, "O": 2.30, "P": 2.70, "S": 2.70, "C": 2.55,
             "Cl": 2.80, "Br": 2.95, "I": 3.10, "F": 2.20, "H": 1.85}
BOND_CUT = 1.85

# Cordero (2008) covalent radii (Å) — UNIVERSAL fallback for donor elements that
# are ABSENT from the tuned DONOR_CUT table above.  The old flat 2.30 Å default
# silently dropped every HEAVY chalcogen/pnictogen/tetrel donor (Te, As, Se, Sb,
# Sn, Ge, Bi, In, Ga, Tl, Pb, Si, B, ...): their M–donor bonds are 2.4–2.9 Å, far
# beyond 2.30, so a Pd–Te2Cl2 square-planar centre was read as CN2 (only the two
# Cl seen), its realistic polyhedron mis-flagged as a "mismatch", and the whole
# system falsely counted "crystal-isomer-missing".  First-principles fallback =
# r_cov(metal) + r_cov(donor) + tol; NO element- or refcode-specific hardcoding.
# Elements present in DONOR_CUT keep their exact tuned value → light-donor systems
# are byte-identical (purely additive: this only ADDS heavy-donor detection).
_COVR = {"H": 0.31, "B": 0.84, "C": 0.76, "N": 0.71, "O": 0.66, "F": 0.57,
         "Si": 1.11, "P": 1.07, "S": 1.05, "Cl": 1.02, "Ga": 1.22, "Ge": 1.20,
         "As": 1.19, "Se": 1.20, "Br": 1.20, "In": 1.42, "Sn": 1.39, "Sb": 1.39,
         "Te": 1.38, "I": 1.39, "Tl": 1.45, "Pb": 1.46, "Bi": 1.48,
         "Sc": 1.70, "Ti": 1.60, "V": 1.53, "Cr": 1.39, "Mn": 1.50, "Fe": 1.42,
         "Co": 1.38, "Ni": 1.24, "Cu": 1.32, "Zn": 1.22, "Y": 1.90, "Zr": 1.75,
         "Nb": 1.64, "Mo": 1.54, "Tc": 1.47, "Ru": 1.46, "Rh": 1.42, "Pd": 1.39,
         "Ag": 1.45, "Cd": 1.44, "Hf": 1.75, "Ta": 1.70, "W": 1.62, "Re": 1.51,
         "Os": 1.44, "Ir": 1.41, "Pt": 1.36, "Au": 1.36, "Hg": 1.32,
         "La": 2.07, "Ce": 2.04, "Pr": 2.03, "Nd": 2.01, "Pm": 1.99, "Sm": 1.98,
         "Eu": 1.98, "Gd": 1.96, "Tb": 1.94, "Dy": 1.92, "Ho": 1.92, "Er": 1.89,
         "Tm": 1.90, "Yb": 1.87, "Lu": 1.87}
_DONOR_FALLBACK_TOL = 0.40   # coordination-bond slack beyond the covalent sum


def _donor_cutoff(metal_sym: str, donor_sym: str) -> float:
    """Distance cutoff for an M–donor contact.  Tuned DONOR_CUT wins (identical
    legacy behaviour for common light donors); otherwise a metal-aware covalent-
    radius sum so heavy donors absent from the table are still seen."""
    fixed = DONOR_CUT.get(donor_sym)
    if fixed is not None:
        return fixed
    rm = _COVR.get(metal_sym)
    rd = _COVR.get(donor_sym)
    if rm is not None and rd is not None:
        return rm + rd + _DONOR_FALLBACK_TOL
    return 2.30                                   # last resort: unknown element


def _dist(a: Tuple[str, float, float, float],
          b: Tuple[str, float, float, float]) -> float:
    return math.sqrt((a[1] - b[1]) ** 2 + (a[2] - b[2]) ** 2
                     + (a[3] - b[3]) ** 2)


def find_metal_idxs(atoms: List[Tuple]) -> List[int]:
    return [i for i, a in enumerate(atoms) if a[0] in METALS]


def find_donors(atoms: List[Tuple], metal_idx: int,
                cn_target: Optional[int] = None) -> List[int]:
    """Return donor atom indices (covalently coordinated to metal).

    If ``cn_target`` is provided and the geometric CN exceeds it, prune
    the farthest "donors" (typically C atoms picked up by a too-generous
    cutoff after UFF drift).  Cutoff slightly tightened from
    ``find_chelate_planarity.py`` since first-row TM-C bonds are rarely
    > 2.30 Å — a 2.50 Å contact is usually a close non-bonded carbon.
    """
    m = atoms[metal_idx]
    donors = []
    for i, a in enumerate(atoms):
        if i == metal_idx or a[0] == "H":
            continue
        if a[0] in METALS:
            continue
        cut = _donor_cutoff(m[0], a[0])
        if _dist(m, a) < cut:
            donors.append((i, _dist(m, a), a[0]))
    # Sort by distance ascending
    donors.sort(key=lambda t: t[1])
    if cn_target is not None and len(donors) > cn_target:
        donors = donors[:cn_target]
    return [d[0] for d in donors]


def build_nonmetal_graph(atoms: List[Tuple]) -> Dict[int, set]:
    n = len(atoms)
    nbrs = {i: set() for i in range(n) if atoms[i][0] not in METALS}
    keys = list(nbrs.keys())
    for ii, i in enumerate(keys):
        for j in keys[ii + 1:]:
            d = _dist(atoms[i], atoms[j])
            if d >= BOND_CUT:
                continue
            cut_pair = 1.30 if (atoms[i][0] == "H" or atoms[j][0] == "H") else BOND_CUT
            if d < cut_pair:
                nbrs[i].add(j)
                nbrs[j].add(i)
    return nbrs


def cluster_donors_by_ligand(donor_idxs: List[int],
                             nbrs: Dict[int, set]) -> List[List[int]]:
    """Group donors by connected non-metal-graph component."""
    seen: set = set()
    groups: List[List[int]] = []
    donor_set = set(donor_idxs)
    for d in donor_idxs:
        if d in seen:
            continue
        stack = [d]
        comp_donors: List[int] = []
        local_seen = {d}
        while stack:
            cur = stack.pop()
            if cur in donor_set:
                comp_donors.append(cur)
            for nb in nbrs.get(cur, ()):
                if nb not in local_seen:
                    local_seen.add(nb)
                    stack.append(nb)
        for c in comp_donors:
            seen.add(c)
        groups.append(sorted(comp_donors))
    return groups


# ---------------------------------------------------------------------- #
# DELFIN's idealised polyhedra vectors  (mirrors _TOPO_GEOMETRY_VECTORS)
# ---------------------------------------------------------------------- #

_GEOM_VECTORS_RAW: Dict[str, List[Tuple[float, float, float]]] = {
    'LIN': [(2, 0, 0), (-2, 0, 0)],
    'TP':  [(2, 0, 0), (-1, 1.732, 0), (-1, -1.732, 0)],
    'TS':  [(2, 0, 0), (-2, 0, 0), (0, 2, 0)],
    'OH':  [(2, 0, 0), (-2, 0, 0), (0, 2, 0), (0, -2, 0), (0, 0, 2), (0, 0, -2)],
    'SQ':  [(2, 0, 0), (-2, 0, 0), (0, 2, 0), (0, -2, 0)],
    'TH':  [(1.155, 1.155, 1.155), (-1.155, -1.155, 1.155),
            (-1.155, 1.155, -1.155), (1.155, -1.155, -1.155)],
    'TBP': [(0, 0, 2), (0, 0, -2), (2, 0, 0), (-1, 1.732, 0), (-1, -1.732, 0)],
    'SP':  [(0, 0, 2.2), (2, 0, 0.4), (0, 2, 0.4), (-2, 0, 0.4), (0, -2, 0.4)],
    'PBP': [(0, 0, 2), (0, 0, -2), (2, 0, 0), (0.618, 1.902, 0),
            (-1.618, 1.176, 0), (-1.618, -1.176, 0), (0.618, -1.902, 0)],
    'SAP': [(1.414, 0, 0.8), (0, 1.414, 0.8), (-1.414, 0, 0.8), (0, -1.414, 0.8),
            (1, 1, -0.8), (-1, 1, -0.8), (-1, -1, -0.8), (1, -1, -0.8)],
    'DD':  [(1.414, 0, 1), (0, 1.414, -1), (-1.414, 0, 1), (0, -1.414, -1),
            (0.9, 0.9, 0), (-0.9, 0.9, 0), (-0.9, -0.9, 0), (0.9, -0.9, 0)],
    'SS':  [(0, 0, 2), (0, 0, -2), (2, 0, 0.4), (-2, 0, 0.4)],
    'TPR': [(2, 0, 1), (-1, 1.732, 1), (-1, -1.732, 1),
            (2, 0, -1), (-1, 1.732, -1), (-1, -1.732, -1)],
    'COH': [(2, 0, 0), (-2, 0, 0), (0, 2, 0), (0, -2, 0), (0, 0, 2), (0, 0, -2),
            (1.155, 1.155, 1.155)],
    'TTP': [(1.633, 0, 1.155), (-0.816, 1.414, 1.155), (-0.816, -1.414, 1.155),
            (1.633, 0, -1.155), (-0.816, 1.414, -1.155), (-0.816, -1.414, -1.155),
            (1.0, 1.732, 0), (-2.0, 0, 0), (1.0, -1.732, 0)],
}


def _normalise_vectors(vs: List[Tuple[float, float, float]]) -> np.ndarray:
    arr = np.asarray(vs, dtype=float)
    norms = np.linalg.norm(arr, axis=1, keepdims=True)
    norms[norms < 1e-9] = 1.0
    return arr / norms


# Pre-compute unit-sphere vertex arrays per geometry (constant; fast).
GEOM_UNIT: Dict[str, np.ndarray] = {
    g: _normalise_vectors(v) for g, v in _GEOM_VECTORS_RAW.items()
}

# CN -> candidate geometries (only those whose vertex count matches CN).
CN_TO_GEOMS: Dict[int, List[str]] = defaultdict(list)
for g, arr in GEOM_UNIT.items():
    CN_TO_GEOMS[len(arr)].append(g)


# ---------------------------------------------------------------------- #
# Geometric classification: best-fit polyhedron + donor permutation
# ---------------------------------------------------------------------- #

def _kabsch_align(P: np.ndarray, Q: np.ndarray) -> np.ndarray:
    """Return rotation matrix R s.t. R @ P best aligns to Q (both Nx3)."""
    H = P.T @ Q
    U, _, Vt = np.linalg.svd(H)
    d = np.sign(np.linalg.det(Vt.T @ U.T))
    D = np.diag([1.0, 1.0, d])
    return Vt.T @ D @ U.T


def _best_perm_after_rotation(donor_unit: np.ndarray,
                              ref_unit: np.ndarray) -> Tuple[np.ndarray, float]:
    """Hungarian assignment between rotated donors and reference vertices.

    Returns (perm, mean_sq_error) where perm[i] = donor_index_at_canonical_pos_i.
    Cost matrix is squared Euclidean distance on unit sphere (= 2 - 2 cos(θ)).
    """
    n = len(ref_unit)
    cost = np.zeros((n, n))
    for i in range(n):
        for j in range(n):
            d = ref_unit[i] - donor_unit[j]
            cost[i, j] = float(np.dot(d, d))
    row, col = linear_sum_assignment(cost)
    perm = np.empty(n, dtype=int)
    perm[row] = col
    err = float(cost[row, col].sum() / max(1, n))
    return perm, err


def _refine_alignment(donor_unit: np.ndarray, ref_unit: np.ndarray,
                      n_iter: int = 4) -> Tuple[float, np.ndarray]:
    """Iteratively co-refine rotation and permutation.

    Steps:
      1. Initial rotation = Kabsch on identity-permutation pairing.
      2. Hungarian → permutation.
      3. New rotation = Kabsch on (donor[perm[i]], ref[i]) pairs.
      4. Repeat n_iter times.

    Returns (final_mean_sq_err, perm) where ``perm[i] = donor_idx`` at
    canonical position i.
    """
    n = len(ref_unit)
    # Use centroid-aligned (already normalised) vectors directly.
    P = donor_unit.copy()
    Q = ref_unit.copy()
    R = np.eye(3)
    best_err = float("inf")
    best_perm = np.arange(n)
    # Try multiple initial orientations (random rotations) since SVD seed
    # is sensitive when the true permutation is far from identity.
    rng = np.random.default_rng(0)
    n_starts = 6
    for trial in range(n_starts):
        if trial == 0:
            R0 = np.eye(3)
        else:
            # Random rotation via Gram-Schmidt of random matrix
            A = rng.standard_normal((3, 3))
            U, _, Vt = np.linalg.svd(A)
            R0 = U @ Vt
            if np.linalg.det(R0) < 0:
                R0[:, 0] *= -1
        Pr = P @ R0.T
        for _ in range(n_iter):
            perm, err = _best_perm_after_rotation(Pr, Q)
            # perm[i] = donor_idx at canonical pos i
            paired = P[perm]  # original donor order, paired to canonical
            R_new = _kabsch_align(paired, Q)
            Pr = P @ R_new.T
        # Final perm with this rotation
        perm, err = _best_perm_after_rotation(Pr, Q)
        if err < best_err:
            best_err = err
            best_perm = perm
    return best_err, best_perm


def classify_polyhedron(donor_xyz: np.ndarray, metal_xyz: np.ndarray,
                        cn_hint: Optional[int] = None
                        ) -> Tuple[str, float, np.ndarray]:
    """Best-fit polyhedron classification.

    Inputs:
        donor_xyz: (N, 3) donor coordinates.
        metal_xyz: (3,)  metal coordinate.
        cn_hint:   if given, restrict candidates to geometries with this
                   vertex count (otherwise = len(donor_xyz)).

    Returns (best_geom, mean_sq_err, perm) where ``perm[i] = donor_idx``
    at canonical position i.
    """
    n = len(donor_xyz)
    if cn_hint is None:
        cn_hint = n
    # Centre on metal, then unit-normalise.
    centred = donor_xyz - metal_xyz
    norms = np.linalg.norm(centred, axis=1, keepdims=True)
    norms[norms < 1e-9] = 1.0
    donor_unit = centred / norms

    candidates = CN_TO_GEOMS.get(cn_hint, [])
    if not candidates:
        return "?", float("inf"), np.arange(n)

    best_geom = candidates[0]
    best_err = float("inf")
    best_perm = np.arange(n)
    for g in candidates:
        ref = GEOM_UNIT[g]
        if len(ref) != n:
            continue
        err, perm = _refine_alignment(donor_unit, ref)
        if err < best_err:
            best_err = err
            best_geom = g
            best_perm = perm
    return best_geom, best_err, best_perm


# ---------------------------------------------------------------------- #
# Canonical-form construction (mirrors DELFIN's _canonical_* exactly)
# ---------------------------------------------------------------------- #

def _build_canonical_form(geom: str, types: List[str]) -> tuple:
    """Build canonical-form tuple in DELFIN's exact convention.

    ``types`` is the per-canonical-position list of donor-element symbols
    (length matches the polyhedron's vertex count).  Mirrors the
    `_canonical_*` functions from ``smiles_converter.py``.
    """
    t = list(types)
    if geom == 'OH':
        pairs = tuple(sorted([
            tuple(sorted([t[0], t[1]])),
            tuple(sorted([t[2], t[3]])),
            tuple(sorted([t[4], t[5]])),
        ]))
        return ('OH', pairs)
    if geom == 'SQ':
        pairs = tuple(sorted([
            tuple(sorted([t[0], t[1]])),
            tuple(sorted([t[2], t[3]])),
        ]))
        return ('SQ', pairs)
    if geom == 'TBP':
        axial = tuple(sorted([t[0], t[1]]))
        eq = tuple(sorted([t[2], t[3], t[4]]))
        return ('TBP', axial, eq)
    if geom == 'SP':
        basal = tuple(sorted([
            tuple(sorted([t[1], t[3]])),
            tuple(sorted([t[2], t[4]])),
        ]))
        return ('SP', t[0], basal)
    if geom == 'PBP':
        axial = tuple(sorted([t[0], t[1]]))
        eq = tuple(sorted([t[2], t[3], t[4], t[5], t[6]]))
        return ('PBP', axial, eq)
    if geom == 'TH':
        return ('TH', tuple(sorted(t)))
    if geom == 'LIN':
        return ('LIN', tuple(sorted(t)))
    if geom == 'TP':
        return ('TP', tuple(sorted(t)))
    if geom == 'TS':
        trans = tuple(sorted([t[0], t[1]]))
        return ('TS', trans, t[2])
    if geom == 'SAP':
        trans_pairs = tuple(sorted([
            tuple(sorted([t[0], t[6]])),
            tuple(sorted([t[1], t[7]])),
            tuple(sorted([t[2], t[4]])),
            tuple(sorted([t[3], t[5]])),
        ]))
        return ('SAP', trans_pairs)
    if geom == 'DD':
        a_pairs = tuple(sorted([
            tuple(sorted([t[0], t[2]])),
            tuple(sorted([t[1], t[3]])),
        ]))
        b_pairs = tuple(sorted([
            tuple(sorted([t[4], t[6]])),
            tuple(sorted([t[5], t[7]])),
        ]))
        return ('DD', a_pairs, b_pairs)
    if geom == 'SS':
        axial = tuple(sorted([t[0], t[1]]))
        eq = tuple(sorted([t[2], t[3]]))
        return ('SS', axial, eq)
    if geom == 'TPR':
        top = tuple(sorted(t[:3]))
        bottom = tuple(sorted(t[3:6]))
        combined = tuple(sorted([top, bottom]))
        return ('TPR', combined)
    if geom == 'COH':
        base_pairs = tuple(sorted([
            tuple(sorted([t[0], t[1]])),
            tuple(sorted([t[2], t[3]])),
            tuple(sorted([t[4], t[5]])),
        ]))
        return ('COH', base_pairs, t[6])
    if geom == 'TTP':
        prism = tuple(sorted(t[:6]))
        caps = tuple(sorted(t[6:9]))
        return ('TTP', prism, caps)
    return (geom, tuple(t))


def _label_from_canonical_form(cf: tuple) -> str:
    """Direct port of DELFIN's _label_from_canonical_form (no Morgan-class
    enrichment — donor symbols here are bare elements)."""
    if not cf:
        return ''
    geom = cf[0]

    def _strip(symbol):
        if not symbol:
            return symbol
        m = re.match(r'([A-Za-z]+)(\d*)', str(symbol))
        if not m:
            return str(symbol)
        return m.group(1)

    def _pair(p):
        a, b = _strip(p[0]), _strip(p[1])
        return f'{a}-{b}' if a <= b else f'{b}-{a}'

    if geom in ('PBP', 'TBP', 'SS'):
        ax = cf[1]
        return f'{_pair(ax)}-ax'
    if geom == 'LIN':
        ttup = cf[1]
        a, b = _strip(ttup[0]), _strip(ttup[1])
        return '' if a == b else f'{a}-{b}'
    if geom == 'TS':
        ax, uniq = cf[1], cf[2]
        return f'{_pair(ax)}-ax/{_strip(uniq)}-eq'
    if geom == 'OH':
        pairs = cf[1]
        same = [p for p in pairs if p[0] == p[1]]
        if len(same) == 0:
            return 'all-cis'
        if len(same) == len(pairs):
            return 'all-trans'
        return f'{_strip(same[0][0])}-trans'
    if geom == 'SQ':
        pairs = cf[1]
        same = sum(1 for p in pairs if p[0] == p[1])
        return 'trans' if same >= 1 else 'cis'
    if geom == 'COH':
        base_pairs, cap = cf[1], cf[2]
        pair_sig = ','.join(_pair(p) for p in base_pairs)
        return f'cap-{_strip(cap)}/{pair_sig}'
    if geom == 'SP':
        apical, basal_pairs = cf[1], cf[2]
        pair_sig = ','.join(_pair(p) for p in basal_pairs)
        return f'ap-{_strip(apical)}/{pair_sig}'
    if geom == 'SAP':
        pairs = cf[1]
        same = sum(1 for p in pairs if p[0] == p[1])
        return f'{same}-trans' if same else 'all-cis'
    if geom == 'DD':
        a_pairs, b_pairs = cf[1], cf[2]
        same_a = sum(1 for p in a_pairs if p[0] == p[1])
        same_b = sum(1 for p in b_pairs if p[0] == p[1])
        return f'A{same_a}/B{same_b}-trans'
    if geom == 'TPR':
        combined = cf[1]
        top, bottom = combined[0], combined[1]
        return (f'top-{"".join(_strip(s) for s in top)}/'
                f'bot-{"".join(_strip(s) for s in bottom)}')
    if geom == 'TTP':
        caps = cf[2]
        cap_sig = ''.join(_strip(s) for s in caps)
        return f'caps-{cap_sig}'
    return ''


# ---------------------------------------------------------------------- #
# Theoretical-isomer matching (strip Morgan-hash digits → bare element)
# ---------------------------------------------------------------------- #

_MORGAN_RE = re.compile(r'([A-Za-z]+)\d+')


def _bareify_label(label: str) -> str:
    """Strip Morgan-class digits from a theoretical label (e.g. 'N0-N1-ax'
    → 'N-N-ax').  Geometric labels (built from XYZ symbols only) lack
    Morgan digits, so matching after bare-ification is element-symbol-only.
    """
    if not label:
        return label
    return _MORGAN_RE.sub(r'\1', label)


def _bareify_canonical(cf):
    """Recursively strip Morgan-class digits from a canonical-form tuple
    (e.g. ('OH', (('N0','N1'),('O0','O1'),('O2','O3'))) →
          ('OH', (('N','N'),('O','O'),('O','O')))).  Used to re-derive a
    bare-element label so observed (bare) and theoretical (Morgan) match
    on the same physical isomer.
    """
    if isinstance(cf, str):
        m = _MORGAN_RE.fullmatch(cf)
        return m.group(1) if m else cf
    if isinstance(cf, (tuple, list)):
        out = tuple(_bareify_canonical(x) for x in cf)
        return out
    return cf


def _parse_canonical_string(s: str):
    """ast.literal_eval an iso['canonical'] string; return None on failure."""
    if not s:
        return None
    try:
        import ast
        return ast.literal_eval(s)
    except Exception:
        return None


# ---------------------------------------------------------------------- #
# Polyhedron-class signature  (for cross-SMILES aggregation)
# ---------------------------------------------------------------------- #

def _denticity_pattern(donor_groups: List[List[int]],
                       atoms: List[Tuple]) -> str:
    """Return a denticity-class string.

    Sort ligand-groups by denticity (largest first); for each group emit
    "<denticity>-dentate-<sorted-element-string>".  Join with ``+``.
    Examples::
        bis-tridentate-NOO+NOO            (two NOO tridentates → CN6)
        tris-bidentate-NN+NN+NN           (three NN bidentates → CN6)
        mono+tridentate-NNN+OOOO          (one mono + one tridentate)

    Universal — only depends on group sizes & donor elements.  No SMILES
    or refcode lookups.
    """
    parts: List[Tuple[int, str]] = []
    for grp in donor_groups:
        n = len(grp)
        elems = "".join(sorted(atoms[i][0] for i in grp))
        parts.append((n, elems))
    parts.sort(key=lambda t: (-t[0], t[1]))
    sizes = [n for n, _ in parts]
    elem_strs = [e for _, e in parts]
    # Compact prefix: e.g. all sizes equal → "tris-tridentate-..."; mixed
    # → "mono+tri-..." (just rank-based, never SMILES-specific).
    size_words = {1: "mono", 2: "bi", 3: "tri", 4: "tetra", 5: "penta",
                  6: "hexa", 7: "hepta", 8: "octa", 9: "nona"}
    multiplicity = {1: "", 2: "bis-", 3: "tris-", 4: "tetrakis-",
                    5: "pentakis-", 6: "hexakis-"}
    if len(sizes) == 0:
        return "empty"
    # Group identical sizes for prefix
    counter = Counter(sizes)
    if len(counter) == 1:
        s = sizes[0]
        mult = multiplicity.get(len(sizes), f"{len(sizes)}x-")
        sw = size_words.get(s, f"{s}-coord")
        sig = "+".join(elem_strs)
        return f"{mult}{sw}dentate-{sig}"
    # Mixed: use list form
    pieces = []
    for s, count in sorted(counter.items(), reverse=True):
        sw = size_words.get(s, f"{s}-coord")
        if count == 1:
            pieces.append(f"{sw}dentate")
        else:
            mult = multiplicity.get(count, f"{count}x-")
            pieces.append(f"{mult}{sw}dentate")
    sig = "+".join(elem_strs)
    return "+".join(pieces) + "-" + sig


# ---------------------------------------------------------------------- #
# Per-frame analysis
# ---------------------------------------------------------------------- #

def analyse_frame(atoms: List[Tuple], header: str,
                  cn_targets: Optional[Dict[str, int]] = None,
                  ) -> List[Dict]:
    """Identify metal+donors+polyhedron+canonical-label per metal.

    Returns one record per metal centre.  Each record::
        {
          'metal_idx': int,
          'metal_sym': str,
          'cn': int,
          'donor_idxs': [...],
          'donor_elems': [...],
          'donor_groups': [[...], ...],
          'polyhedron_class': '...',
          'best_geom': 'OH',
          'rmsd': float,                   # mean sq error on unit sphere
          'geometric_canonical': "(geom, ...)",
          'geometric_label': '...',
          'delfin_label': '...',
        }
    """
    delfin_label = ""
    m = re.search(r"label=(.*)$", header)
    if m:
        delfin_label = m.group(1).strip()

    metal_idxs = find_metal_idxs(atoms)
    if not metal_idxs:
        return []

    nbrs = build_nonmetal_graph(atoms)
    out: List[Dict] = []
    for mi in metal_idxs:
        m_atom = atoms[mi]
        cn_target = None
        if cn_targets is not None:
            cn_target = cn_targets.get(m_atom[0])
        donors = find_donors(atoms, mi, cn_target=cn_target)
        cn = len(donors)
        if cn < 2:
            out.append({
                'metal_idx': mi,
                'metal_sym': m_atom[0],
                'cn': cn,
                'donor_idxs': donors,
                'donor_elems': [atoms[d][0] for d in donors],
                'donor_groups': [],
                'polyhedron_class': 'low-cn',
                'best_geom': '?',
                'rmsd': float('inf'),
                'geometric_canonical': '',
                'geometric_label': '',
                'delfin_label': delfin_label,
            })
            continue
        donor_groups = cluster_donors_by_ligand(donors, nbrs)
        donor_xyz = np.array([(atoms[d][1], atoms[d][2], atoms[d][3])
                              for d in donors])
        metal_xyz = np.array([m_atom[1], m_atom[2], m_atom[3]])
        donor_elems = [atoms[d][0] for d in donors]
        try:
            best_geom, err, perm = classify_polyhedron(donor_xyz, metal_xyz,
                                                       cn_hint=cn)
        except Exception as e:  # pragma: no cover
            best_geom = '?'
            err = float('inf')
            perm = np.arange(cn)
        # perm[i] = donor_listidx at canonical position i.
        if best_geom in GEOM_UNIT and len(GEOM_UNIT[best_geom]) == cn:
            types_per_pos = [donor_elems[int(perm[i])] for i in range(cn)]
            cf = _build_canonical_form(best_geom, types_per_pos)
            geom_label = _label_from_canonical_form(cf)
        else:
            cf = ()
            geom_label = ''
        out.append({
            'metal_idx': mi,
            'metal_sym': m_atom[0],
            'cn': cn,
            'donor_idxs': donors,
            'donor_elems': donor_elems,
            'donor_groups': donor_groups,
            'polyhedron_class': _denticity_pattern(donor_groups, atoms),
            'best_geom': best_geom,
            'rmsd': float(err),
            'geometric_canonical': str(cf) if cf else '',
            'geometric_label': geom_label,
            'delfin_label': delfin_label,
        })
    return out


# ---------------------------------------------------------------------- #
# Per-SMILES record builder (ties geometric labels to theoretical names)
# ---------------------------------------------------------------------- #

# Geometry-keyed synthetic bare-form prefix + realism gate (blindspot fix 2026-07-17).
# A SINGLE-ISOMER coordination form (homoleptic TH MA4, LIN MA2, homoleptic OH ...) has
# NO distinguishing human label, so _label_from_canonical_form returns '' and the form was
# silently dropped from the theoretical bare set — making it IMPOSSIBLE to ever credit even
# when the build realizes exactly that (perfectly realistic!) polyhedron (a clean Cu(II) crystal,
# Td → falsely "crystal-isomer-missing").  We instead represent every such form by a
# geometry-keyed synthetic bare label so it counts as a theoretical form AND can be matched
# geometrically.  The prefix cannot collide with any real label (which are lowercase words
# or element-dash tokens).  Universal: keyed on the polyhedron code only, no element/refcode.
_SINGLE_GEOM_PREFIX = "⟨geom⟩:"
# rmsd = mean-squared deviation of the donor directions from the ideal polyhedron on the
# UNIT SPHERE (a CShM proxy).  A frame is credited as realizing the single-isomer polyhedron
# only when it fits BELOW this ceiling — the governing principle: a polyhedron near NO
# canonical form is the ONLY thing that is a defect.  Calibrated on the d8base2 archive:
# label-matched (accepted-realistic) frames span 0–0.51 (p90 0.14); the unknown-geometry
# garbage tail runs 0.5–1.3; 0.35 admits realistic single-isomer geoms (clean cluster
# p50≈0.02) and rejects garbage.  Applies ONLY to the NEW empty-label path (label-matched
# crediting is untouched → never-worse for everything already credited).
_REALISM_RMSD = 0.35


def _theoretical_label_set_per_metal(theo_record: Dict
                                     ) -> List[Dict]:
    """Convert the {'metals': [...]} record into a list of per-metal sets:
        [{ 'metal_sym': str, 'cn': int, 'labels_bare': set([...]),
           'bare_to_originals': {bare_label: [original_labels...]} }, ...]

    Multiple theoretical labels can share the same bare form when Morgan
    classes (O1 carbonyl vs O2 ether) produce distinct theoretical names
    but identical element-only canonicals.  Geometric matching cannot
    distinguish them — so all theoretical labels sharing one bare form
    are treated as collectively observed when the bare form is hit.

    Single-isomer geometries (empty label) are ALSO represented, via a
    geometry-keyed synthetic bare form (``_SINGLE_GEOM_PREFIX + geom``), so
    a realistic homoleptic polyhedron the build realizes can be credited.
    """
    out = []
    for m in theo_record.get('metals', []) or []:
        labels = []
        bare_canon_labels_per_iso: Dict[str, str] = {}
        single_isomer_geoms: set = set()
        for iso in m.get('theoretical_isomers', []):
            lab = iso.get('label', '')
            if lab:
                labels.append(lab)
                cf = _parse_canonical_string(iso.get('canonical', ''))
                if cf is not None:
                    bcf = _bareify_canonical(cf)
                    bare_lab = _label_from_canonical_form(bcf)
                    if bare_lab and bare_lab != _bareify_label(lab):
                        bare_canon_labels_per_iso[lab] = bare_lab
            else:
                g = iso.get('geom')
                if g:
                    single_isomer_geoms.add(g)
        bare_set = set()
        bare_to_originals: Dict[str, List[str]] = defaultdict(list)
        for lab in labels:
            b = _bareify_label(lab)
            bare_set.add(b)
            bare_to_originals[b].append(lab)
            alt = bare_canon_labels_per_iso.get(lab)
            if alt:
                bare_set.add(alt)
                if lab not in bare_to_originals[alt]:
                    bare_to_originals[alt].append(lab)
        # Single-isomer (empty-label) theoretical forms → geometry-keyed bare forms.
        for g in single_isomer_geoms:
            key = _SINGLE_GEOM_PREFIX + g
            bare_set.add(key)
            if key not in bare_to_originals:
                bare_to_originals[key].append(g)
        out.append({
            'metal_sym': m.get('metal_sym'),
            'cn': m.get('cn'),
            'donor_syms': m.get('donor_syms', []),
            'labels': labels,
            'labels_bare': bare_set,
            'bare_to_originals': dict(bare_to_originals),
            'single_isomer_geoms': single_isomer_geoms,
        })
    return out


def build_per_smiles_record(smiles_id: str, smiles: str,
                            class_str: str,
                            xyz_path: Path,
                            theoretical: Dict,
                            ) -> List[Dict]:
    """One record per metal centre across all frames.

    ``theoretical`` is the per-SMILES enumeration result
    (``{'metals': [...]}``) from ``find_isomer_coverage_gap.batch_enumerate``.
    """
    if not theoretical or 'error' in theoretical:
        return [{
            'smiles_id': smiles_id,
            'smiles': smiles,
            'class': class_str,
            'error': theoretical.get('error', 'no theoretical') if theoretical
                     else 'no theoretical',
        }]

    metal_theo = _theoretical_label_set_per_metal(theoretical)

    # Build CN-target hint per metal-symbol from theoretical record.
    cn_targets: Dict[str, int] = {}
    for tm in metal_theo:
        sym = tm.get('metal_sym')
        cn = tm.get('cn')
        if sym and cn:
            # If multiple metals of same sym, prefer max (worst case).
            cn_targets[sym] = max(cn_targets.get(sym, 0), cn)

    # Walk all frames; for each frame, get metal-records (1+ per frame).
    # Group observations per metal_idx (since a SMILES with 2 metals has
    # 2 separate coverage records).
    per_metal_obs: Dict[int, List[Dict]] = defaultdict(list)
    n_frames = 0
    for frame_idx, (header, atoms) in enumerate(parse_multiframe_xyz(xyz_path)):
        n_frames += 1
        recs = analyse_frame(atoms, header, cn_targets=cn_targets)
        for r in recs:
            per_metal_obs[r['metal_idx']].append({**r, 'frame': frame_idx})

    # Order metal_idx by first occurrence; map to theoretical metals by
    # (metal_sym, cn) signature (theoretical enumerator returns metals in
    # SMILES-atom-index order).
    metal_order = sorted(per_metal_obs.keys())
    records = []
    for k, metal_idx in enumerate(metal_order):
        observations = per_metal_obs[metal_idx]
        if not observations:
            continue
        # Determine reference (metal_sym, cn) and polyhedron-class
        first = observations[0]
        metal_sym = first['metal_sym']
        cn = first['cn']
        polyhedron_class = first['polyhedron_class']

        # Pick the matching theoretical metal entry: prefer same (sym, cn)
        theo_match = None
        for tm in metal_theo:
            if (tm['metal_sym'] == metal_sym and tm['cn'] == cn
                    and not theo_match):
                theo_match = tm
                break
        if theo_match is None and k < len(metal_theo):
            theo_match = metal_theo[k]
        if theo_match is None:
            theo_match = {'labels': [], 'labels_bare': set(),
                          'bare_to_originals': {}}

        theoretical_labels = sorted(set(theo_match['labels']))
        theoretical_bare = theo_match['labels_bare']
        bare_to_originals = theo_match['bare_to_originals']

        # Determine the theoretical geometry-set so we can flag
        # polyhedron-mismatch (e.g. observed TH where theoretical is SQ).
        theo_geoms: set = set()
        for tm_orig in theoretical.get('metals', []) or []:
            for iso in tm_orig.get('theoretical_isomers', []):
                g = iso.get('geom')
                if g:
                    theo_geoms.add(g)
        # Filter to the matched metal entry if possible — we cannot reliably
        # tag per-metal here, so use the global set.
        observed_isomers = []
        n_unknown_geom = 0
        n_polyhedron_mismatch = 0
        named_observed_set: set = set()
        for obs in observations:
            geom_label = obs['geometric_label']
            geom_label_bare = _bareify_label(geom_label) if geom_label else ''
            bg = obs['best_geom']
            single_key = (_SINGLE_GEOM_PREFIX + bg) if bg else ''
            matched_list: List[str] = []
            mismatch = False
            single_geom_credit = False
            if geom_label_bare and geom_label_bare in theoretical_bare:
                matched_list = list(bare_to_originals.get(
                    geom_label_bare, [geom_label_bare]))
                named_observed_set.update(matched_list)
            elif (single_key and single_key in theoretical_bare
                    and obs['rmsd'] is not None and obs['rmsd'] <= _REALISM_RMSD):
                # Realistic SINGLE-ISOMER polyhedron (empty label) cleanly realized —
                # credit it geometrically (governing principle: a realistic canonical
                # form is valid, never a defect).  NOT added to named_observed_set (that
                # drives the legacy label-coverage_pct whose denominator excludes these).
                single_geom_credit = True
            else:
                if bg and theo_geoms and bg not in theo_geoms:
                    mismatch = True
                    n_polyhedron_mismatch += 1
                elif not geom_label:
                    n_unknown_geom += 1
            observed_isomers.append({
                'frame': obs['frame'],
                'delfin_label': obs['delfin_label'],
                'best_geom': bg,
                'rmsd': round(obs['rmsd'], 4),
                'geometric_canonical': obs['geometric_canonical'],
                'geometric_label': geom_label,
                'matched_name': (matched_list[0] if matched_list
                                 else (f'realistic-{bg}' if single_geom_credit
                                       else ('polyhedron-mismatch' if mismatch
                                             else 'unknown'))),
                'matched_alternates': matched_list[1:],
            })

        all_frames_mismatch = (n_polyhedron_mismatch > 0
                               and n_polyhedron_mismatch == len(observations))
        named_missing_raw = sorted(
            lab for lab in theoretical_labels
            if lab not in named_observed_set
        )
        if all_frames_mismatch:
            named_missing = []
            named_missing_cn_mismatch = named_missing_raw
        else:
            named_missing = named_missing_raw
            named_missing_cn_mismatch = []
        n_theo = len(theoretical_labels)
        coverage_pct = (
            100.0 * len(named_observed_set) / n_theo
            if n_theo else 0.0
        )

        # --- HONEST geometry-deduped coverage (blindspot fix 2026-06-12) ------
        # The legacy `coverage_pct` above credits EVERY original theoretical
        # label that shares an observed BARE-element form (`bare_to_originals`),
        # so two distinct hetero-donor isomers (O-carbonyl-trans vs O-ether-trans,
        # same bare `[OO|...]`) both count as covered when only ONE bare geometry
        # is realized — a Morgan-collapse over-credit (mode f).  The honest count
        # measures DISTINCT REALIZED geometries against DISTINCT theoretical
        # geometries at the SAME bare-element resolution geometry can actually
        # resolve, so it can never exceed what was geometrically realized:
        #   numerator   = # distinct realized bare-geometric forms that match a
        #                 theoretical bare form (deduped by geometry fingerprint)
        #   denominator = # distinct theoretical bare-geometric forms
        realized_bare_forms: set = set()
        for obs in observations:
            gl = obs.get('geometric_label')
            glb = _bareify_label(gl) if gl else ''
            if glb and glb in theoretical_bare:
                realized_bare_forms.add(glb)
                continue
            # Single-isomer realistic polyhedron (empty label) cleanly realized — credit
            # its geometry-keyed theoretical form (rmsd-gated, see the matching loop above).
            bg = obs.get('best_geom')
            single_key = (_SINGLE_GEOM_PREFIX + bg) if bg else ''
            rmsd = obs.get('rmsd')
            if (single_key and single_key in theoretical_bare
                    and rmsd is not None and rmsd <= _REALISM_RMSD):
                realized_bare_forms.add(single_key)
        theoretical_bare_forms = set(theoretical_bare)
        n_theo_bare = len(theoretical_bare_forms)
        coverage_geom_pct = (
            round(100.0 * len(realized_bare_forms) / n_theo_bare, 2)
            if n_theo_bare else 0.0
        )
        # Over-credit exposed = #originals credited by the collapse MINUS the
        # number of distinct geometries actually realized.  >0 means the legacy
        # coverage_pct counted more isomers as covered than geometry supports.
        n_morgan_overcredit = max(0, len(named_observed_set)
                                  - len(realized_bare_forms))

        records.append({
            'smiles_id': smiles_id,
            'smiles': smiles,
            'class': class_str,
            'metal': metal_sym,
            'metal_idx': metal_idx,
            'cn': cn,
            'polyhedron_class': polyhedron_class,
            'theoretical_geoms': sorted(theo_geoms),
            'theoretical_isomers': theoretical_labels,
            'observed_isomers': observed_isomers,
            'named_observed': sorted(named_observed_set),
            'named_missing': named_missing,
            'named_missing_cn_mismatch': named_missing_cn_mismatch,
            'coverage_pct': round(coverage_pct, 2),
            # HONEST geometry-deduped keys (ADDED; legacy keys kept).
            'coverage_geom_pct': coverage_geom_pct,
            'n_realized_bare_forms': len(realized_bare_forms),
            'n_theoretical_bare_forms': n_theo_bare,
            'n_morgan_overcredit': n_morgan_overcredit,
            'n_frames': n_frames,
            'n_frames_unknown_geometry': n_unknown_geom,
            'n_frames_polyhedron_mismatch': n_polyhedron_mismatch,
        })
    return records


# ---------------------------------------------------------------------- #
# Multi-process worker
# ---------------------------------------------------------------------- #

# Globals populated in worker init.
_W_ARCHIVE: Optional[Path] = None
_W_THEO: Dict[str, Dict] = {}
_W_LOOKUP: Dict[str, str] = {}


def _worker_init(archive: str,
                 theo: Dict[str, Dict],
                 lookup: Dict[str, str]) -> None:
    global _W_ARCHIVE, _W_THEO, _W_LOOKUP
    _W_ARCHIVE = Path(archive)
    _W_THEO = theo
    _W_LOOKUP = lookup


def _worker_run(filename: str) -> List[Dict]:
    f = _W_ARCHIVE / filename
    label = label_from_filename(f.name)
    smi = _W_LOOKUP.get(label)
    if smi is None:
        # Try header-based lookup
        try:
            for header, _atoms in parse_multiframe_xyz(f):
                lab_h = label_from_header(header)
                if lab_h:
                    smi = _W_LOOKUP.get(lab_h)
                break
        except Exception:
            pass
    smi = smi or ""
    cls = class_of(f.name, smi)
    smiles_id = label
    theo = _W_THEO.get(smi)
    if not theo:
        return [{
            'smiles_id': smiles_id,
            'smiles': smi,
            'class': cls,
            'error': 'no theoretical record',
            'file': f.name,
        }]
    try:
        recs = build_per_smiles_record(smiles_id, smi, cls, f, theo)
        for r in recs:
            r['file'] = f.name
        return recs
    except Exception as e:
        return [{
            'smiles_id': smiles_id,
            'smiles': smi,
            'class': cls,
            'error': f'analyse failed: {type(e).__name__}: {e}',
            'file': f.name,
        }]


# ---------------------------------------------------------------------- #
# Archive sweep
# ---------------------------------------------------------------------- #

def scan_archive(archive_dir: Path,
                 lookup: Dict[str, str],
                 sample: int = 0,
                 seed: int = 0,
                 output: Optional[Path] = None,
                 procs: int = 1,
                 batch_size: int = 200,
                 verbose: bool = True) -> Dict:
    files = sorted(archive_dir.glob("*.xyz"))
    files = [f for f in files if f.stat().st_size > 0]
    n_total = len(files)
    if sample and sample < n_total:
        rng = random.Random(seed)
        files = rng.sample(files, sample)
        files.sort(key=lambda p: p.name)

    if output is None:
        output = archive_dir.parent / f"{archive_dir.name}_isonamed.jsonl"

    # Stage 1: gather (label, smiles) for unique SMILES
    file_to_smi: Dict[str, str] = {}
    n_unmapped = 0
    for f in files:
        label = label_from_filename(f.name)
        smi = lookup.get(label)
        if smi is None:
            try:
                for header, _atoms in parse_multiframe_xyz(f):
                    lab_h = label_from_header(header)
                    if lab_h:
                        smi = lookup.get(lab_h)
                    break
            except Exception:
                pass
        if smi is None:
            n_unmapped += 1
            continue
        file_to_smi[f.name] = smi

    unique_smiles = set(file_to_smi.values())
    if verbose:
        print(f"[{archive_dir.name}] {len(files)} files, "
              f"{len(unique_smiles)} unique SMILES, {n_unmapped} unmapped",
              file=sys.stderr, flush=True)

    # Stage 2: batch-enumerate theoretical isomers via DELFIN's enumerator.
    theo: Dict[str, Dict] = {}
    smi_items = [(s, s) for s in unique_smiles]
    for chunk_start in range(0, len(smi_items), batch_size):
        chunk = smi_items[chunk_start:chunk_start + batch_size]
        if verbose:
            print(f"  enumerating chunk {chunk_start // batch_size + 1} "
                  f"of {(len(smi_items) - 1) // batch_size + 1} "
                  f"({len(chunk)} SMILES)",
                  file=sys.stderr, flush=True)
        partial = batch_enumerate(chunk)
        theo.update(partial)

    # Stage 3: per-file analysis (multi-proc).
    all_records: List[Dict] = []
    if procs > 1 and len(files) > procs:
        ctx = mp.get_context("fork")
        with ctx.Pool(processes=procs, initializer=_worker_init,
                      initargs=(str(archive_dir), theo, lookup)) as pool:
            for recs in pool.imap_unordered(
                    _worker_run, [f.name for f in files], chunksize=10):
                all_records.extend(recs)
    else:
        _worker_init(str(archive_dir), theo, lookup)
        for f in files:
            all_records.extend(_worker_run(f.name))

    # Stage 4: write JSONL + aggregate stats
    n_written = 0
    n_with_theo = 0
    n_complete = 0
    n_partial = 0
    n_zero = 0
    by_polyclass: Dict[str, Dict] = defaultdict(
        lambda: {'n_smiles': 0, 'sum_cov': 0.0, 'n_complete': 0,
                 'isomer_present': Counter(), 'isomer_absent': Counter()})
    missing_named_global: Counter = Counter()
    polyclass_isomer_grid: Dict[Tuple[str, str], int] = defaultdict(int)
    polyclass_smiles_count: Counter = Counter()

    with output.open("w") as out:
        for rec in all_records:
            out.write(json.dumps(rec) + "\n")
            if 'error' in rec:
                continue
            n_written += 1
            theo_n = len(rec['theoretical_isomers'])
            cov = rec['coverage_pct']
            pc = rec['polyhedron_class']
            if theo_n == 0:
                n_zero += 1
                continue
            n_with_theo += 1
            by_polyclass[pc]['n_smiles'] += 1
            by_polyclass[pc]['sum_cov'] += cov
            polyclass_smiles_count[pc] += 1
            for nm in rec['named_observed']:
                by_polyclass[pc]['isomer_present'][nm] += 1
                polyclass_isomer_grid[(pc, nm)] += 1
            for nm in rec['named_missing']:
                by_polyclass[pc]['isomer_absent'][nm] += 1
                missing_named_global[nm] += 1
            if cov >= 100.0:
                n_complete += 1
                by_polyclass[pc]['n_complete'] += 1
            elif cov > 0.0:
                n_partial += 1

    polyclass_summary = {}
    for pc, d in by_polyclass.items():
        n = d['n_smiles']
        polyclass_summary[pc] = {
            'n_smiles': n,
            'mean_coverage_pct': round(d['sum_cov'] / max(1, n), 2),
            'pct_complete': round(100.0 * d['n_complete'] / max(1, n), 2),
            'top_present': d['isomer_present'].most_common(10),
            'top_absent': d['isomer_absent'].most_common(10),
        }

    return {
        'archive': str(archive_dir),
        'jsonl_path': str(output),
        'n_files_total': n_total,
        'n_records_written': n_written,
        'n_unmapped': n_unmapped,
        'n_with_theoretical': n_with_theo,
        'n_complete': n_complete,
        'n_partial': n_partial,
        'n_no_theoretical': n_zero,
        'pct_complete': round(100.0 * n_complete / max(1, n_with_theo), 2),
        'top_missing_named_isomers': missing_named_global.most_common(20),
        'per_polyhedron_class': polyclass_summary,
    }


# ---------------------------------------------------------------------- #
# CLI
# ---------------------------------------------------------------------- #

# The SMILES pool file is configured through delfin.weddell._config (WEDDELL_SMILES_POOL).
_DEFAULT_POOLS = [Path(_config.smiles_pool())] if _config.smiles_pool() else []


def main() -> int:
    ap = argparse.ArgumentParser(
        description="Geometric isomer-namer (Pólya theoretical names "
                    "matched to actual XYZ polyhedra).")
    ap.add_argument("archive", help="<archive>/<run> directory")
    ap.add_argument("--output", help="Custom JSONL path")
    ap.add_argument("--sample", type=int, default=0,
                    help="Random subsample N files (0=all)")
    ap.add_argument("--seed", type=int, default=0)
    ap.add_argument("--smiles-pool", default="",
                    help="Comma-separated SMILES pool files (LABEL|SMILES)")
    ap.add_argument("--procs", type=int, default=30,
                    help="Multi-process workers (default 30)")
    ap.add_argument("--batch-size", type=int, default=200,
                    help="SMILES per Pólya enumeration subprocess")
    ap.add_argument("--quiet", action="store_true")
    args = ap.parse_args()

    if args.smiles_pool:
        pool_files = [Path(p) for p in args.smiles_pool.split(",")]
    else:
        pool_files = list(_DEFAULT_POOLS)
    if not pool_files:
        print("ERROR: no SMILES pool file: pass --smiles-pool or set WEDDELL_SMILES_POOL",
              file=sys.stderr)
        return 2
    lookup = load_pool(pool_files)
    print(f"loaded {len(lookup)} label -> SMILES mappings", file=sys.stderr)

    arc = Path(args.archive)
    if not arc.is_dir():
        print(f"ERROR: {arc} not a directory", file=sys.stderr)
        return 2
    out_path = Path(args.output) if args.output else None
    stats = scan_archive(arc, lookup, sample=args.sample, seed=args.seed,
                         output=out_path, procs=args.procs,
                         batch_size=args.batch_size, verbose=not args.quiet)

    print()
    print("=== aggregate ===")
    for k in ['archive', 'jsonl_path', 'n_files_total', 'n_records_written',
              'n_unmapped', 'n_with_theoretical', 'n_complete', 'n_partial',
              'n_no_theoretical', 'pct_complete']:
        print(f"  {k:<24} {stats.get(k)}")
    print()
    print("=== per polyhedron-class (top 20) ===")
    cls_items = sorted(stats['per_polyhedron_class'].items(),
                       key=lambda kv: -kv[1]['n_smiles'])[:20]
    print(f"  {'class':<55} {'n':>6} {'mCov%':>7} {'%cmpl':>7}")
    for pc, d in cls_items:
        print(f"  {pc[:55]:<55} {d['n_smiles']:>6} "
              f"{d['mean_coverage_pct']:>6.1f}% {d['pct_complete']:>6.1f}%")
    print()
    print("=== top-20 most-missing named isomers ===")
    print(f"  {'name':<35} {'n_smiles_missing':>16}")
    for name, n in stats['top_missing_named_isomers']:
        print(f"  {name[:35]:<35} {n:>16}")
    print()
    print(f"per-file JSONL: {stats['jsonl_path']}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
