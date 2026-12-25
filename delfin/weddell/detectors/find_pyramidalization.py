#!/usr/bin/env python
"""Pyramidalization detector — Walsh angle, sp2 OOP, and improper torsion check.

Universal, geometry-only, no SMILES/refcode/element-listing hardcodes.

Motivation: existing detectors only flag sp3-N pyramidality (F25). However,
"pyramidalization" is a broader phenomenon that can affect ANY sp2 atomic
center. A sp2 atom (3 heavy/light neighbours, planar geometry) should sit IN
the plane of its three substituents. Out-of-plane displacement of the
central atom is called "pyramidalization" and is quantified by the Walsh
angle. Equivalent information is encoded in the "improper torsion"
(dihedral X-Y-Z-W where Y is the central atom, traversing the 4 atoms
around the center). For a perfectly planar sp2 center the improper torsion
is 0° (or 180° depending on order), and pyramidalization is 0°.

The detector works in three layers:

  1. Walsh-angle on every sp2 atom (per-atom-type context):
        - Identify candidate sp2 centers: atoms with EXACTLY 3 heavy
          neighbours (covalent-radius bond graph).
        - Among those, classify by chemistry context (aromatic, amide,
          imine, carbonyl, vinyl, generic_sp2).
        - Compute Walsh angle = arctan(d_oop / r_mean), where d_oop is the
          perpendicular distance of the central atom to the plane of its
          three neighbours and r_mean is the mean center-neighbour bond
          length. Flag if > walsh_pyramidalized_min_deg.

  2. Improper torsion for every flagged sp2 atom: for the 4-tuple
        (n_a, center, n_b, n_c), the dihedral n_a–center–n_b–n_c is
        called improper. It should be 0° (or |dihedral| < 5°) when the
        center is planar. Flag |dihedral| > improper_non_planar_min_deg.

  3. sp2 detection via geometry alone (no SMILES needed):
        - 3 neighbours
        - sum of 3 X-Y-Z bond angles >= 350° (planar enough to BE sp2)
          OR the center is a member of a closed cycle of size 5 or 6
          where >=4 atoms are coplanar (aromatic ring heuristic).
        Both criteria are geometry-derivable and avoid hardcoded element
        templates.

Per-atom-type "context" string is informational only (it never gates the
flag): it is derived from the elemental symbols of the three neighbours.
Examples:
  - amide_N    : N with neighbours C,C and one of them is double-bonded to O
  - aromatic_C : C with 3 neighbours where the C is in a 5/6-ring with
                 angle-sum > 350°.
  - carbonyl_C : C with 3 neighbours including one O at ~1.20 Å
  - imine_N    : N with 2 heavy + (the third bond is implicit/H), but with
                 a C neighbour at ~1.27 Å (double bond)
  - generic_sp2 : everything else with planar 3-neighbour geometry

Output JSONL to <archive>_pyramid.jsonl with one record per (file,frame).
"""
from __future__ import annotations

import argparse
import json
import math
import random
import sys
from pathlib import Path
from typing import Dict, List, Optional, Tuple

from delfin.crystaltables import table

# Reuse XYZ parser
from delfin.weddell.detectors.find_triangle_h import parse_multiframe_xyz  # noqa: E402
from delfin.weddell.detectors.calibration_framework import load_runtime_thresholds_for  # noqa: E402


def _runtime_thresholds(metric: str) -> dict:
    return load_runtime_thresholds_for("pyramidalization", metric)


def _t(metric: str, key: str, default):
    """Look up scalar threshold from canonical YAML.

    Convention: scalar thresholds are stored under
        detectors -> <det> -> <metric> -> pair_thresholds -> "_scalar" -> <key>: <num>
    Falls back to `default` if YAML missing or unset."""
    rt = _runtime_thresholds(metric)
    scalar = rt.get("_scalar") if isinstance(rt, dict) else None
    if isinstance(scalar, dict) and key in scalar:
        return scalar[key]
    if key in rt:
        return rt[key]
    return default


# ---- Calibration thresholds -------------------------------------------------

PYRAMID_THRESHOLDS = {
    'walsh_planar_max_deg': 5.0,            # < 5°: ok (planar sp2)
    'walsh_pyramidalized_min_deg': 15.0,    # > 15°: pyramidalized (flag)
    'improper_planar_max_deg': 5.0,         # |improper| < 5°: ok
    'improper_non_planar_min_deg': 15.0,    # > 15°: non-planar (flag)
    'sp2_sum_angles_min_deg': 350.0,        # geometric sp2 detection
    'aromatic_ring_size': (5, 6),           # ring sizes recognized as aromatic
    'double_bond_max': {                    # element-pair bond < this → "double"
        ('C', 'O'): 1.30,
        ('C', 'N'): 1.32,
        ('C', 'C'): 1.40,
        ('N', 'N'): 1.30,
        ('N', 'O'): 1.30,
    },
}

# CONJUGATION cutoffs (Å) — a neighbour bond at/below this proves pi-character (aromatic
# OR double OR conjugated), which forces the centre to be PLANAR sp2.  This is the
# BOND-ORDER expected-sp2 signal used to detect a centre that was BUILT pyramidal (whose
# angle-sum has therefore dropped below the sp2_sum gate, and whose ring — if any — has
# bent out of the aromatic-planarity window): bond LENGTHS are invariant under
# pyramidalization, angles are not.  Conservative — an sp3 single bond (C-C 1.52, C-N 1.47,
# C-O 1.43) sits ABOVE its cutoff and never qualifies, so genuinely sp3 centres are excluded
# (calibrated to stay silent on the clean-CCDC ground truth; the motivating imine C-N 1.418 <= 1.43).
_CONJ_CUT = table("find_pyramidalization._CONJ_CUT", pair_keys="sorted",
                  default={('C', 'C'): 1.46, ('C', 'N'): 1.43, ('C', 'O'): 1.34, ('C', 'S'): 1.72,
                           ('C', 'B'): 1.55, ('N', 'N'): 1.40, ('N', 'O'): 1.38},
                  generator={"cod": "delfin.weddell.detectors.find_pyramidalization",
                             "csd": None},
                  source="CSD-legacy",
                  what="aromatic/conjugated bond-length cutoff per pair (Å; silent on clean-CCDC)")

# DOUBLE-bond cutoffs (Å) — below this the bond is a clear double/triple (shorter than aromatic).
# Together with _CONJ_CUT they classify each centre-neighbour bond into d(ouble) / c(onjugated) /
# s(ingle), which — with the neighbour ELEMENTS — forms the atom's TOPOLOGICAL ENVIRONMENT signature.
_DOUBLE_CUT = {
    ('C', 'C'): 1.38, ('C', 'N'): 1.32, ('C', 'O'): 1.25, ('C', 'S'): 1.65,
    ('N', 'N'): 1.28, ('N', 'O'): 1.25,
}


def _conj_cutoff(e1, e2):
    """Bond <= this Å = pi-CHARACTER (conjugated/aromatic/double).  UNIVERSAL (user 2026-07-15 "the
    whole periodic table"): the tuned table for common organic pairs, else a covalent-radii fallback
    (0.965 x single-bond sum -- a bond shorter than 96.5% of the single bond has partial multiple-bond
    character) for EVERY other element pair.  _COV_R spans H->Bi + metals, so no pair is uncovered."""
    key = tuple(sorted((e1, e2)))
    if key in _CONJ_CUT:
        return _CONJ_CUT[key]
    ra, rb = _COV_R.get(e1), _COV_R.get(e2)
    return 0.965 * (ra + rb) if (ra and rb) else None


def _double_cutoff(e1, e2):
    """Bond <= this Å = a clear DOUBLE/triple (shorter than aromatic).  Tuned table else 0.90 x single."""
    key = tuple(sorted((e1, e2)))
    if key in _DOUBLE_CUT:
        return _DOUBLE_CUT[key]
    ra, rb = _COV_R.get(e1), _COV_R.get(e2)
    return 0.90 * (ra + rb) if (ra and rb) else None


def _bond_class(e1, e2, d):
    """d(ouble/triple) / c(onjugated/aromatic) / s(ingle) from the centre-neighbour bond length —
    UNIVERSAL over the whole periodic table via _conj_cutoff / _double_cutoff (covalent-radii fallback)."""
    dc = _double_cutoff(e1, e2)
    if dc is not None and d <= dc:
        return 'd'
    cc = _conj_cutoff(e1, e2)
    if cc is not None and d <= cc:
        return 'c'
    return 's'


def _env_signature(p_sym, p_atom, heavy_neigh, n_h, atoms):
    """The atom's TOPOLOGICAL ENVIRONMENT (user 2026-07-15: "take the environment of an atom into account
    — which neighbouring atoms, how bonded, parts of the topology").  = centre element + the sorted multiset
    of {heavy-neighbour element + bond class}.  HEAVY-ONLY (H is unreliable in XRD ground truth AND its
    count is implicit: 3 - n_heavy = n_H for a trigonal centre), so the signature is ROBUST across
    build-vs-crystal.  Two centres share a signature iff they are the SAME kind of sp2 in the SAME
    local bonding pattern -> the clean-crystal Walsh ceiling can be per-ENVIRONMENT (an N~CH-C~
    conjugated backbone carbon is judged against clean N~CH-C~ carbons, NOT against unrelated
    strained/anti-Bredt sp2 that inflate the coarse-context ceiling).  A trailing 'h<k>' records the
    H count for readability without breaking the heavy match (it is a suffix, not a neighbour token)."""
    parts = [atoms[hi][0] + _bond_class(p_sym, atoms[hi][0], _dist(p_atom, atoms[hi])) for hi in heavy_neigh]
    return p_sym + '|' + ','.join(sorted(parts)) + (f"|h{n_h}" if n_h else "")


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
    """Angle a-center-b in degrees."""
    va = (a[1]-center[1], a[2]-center[2], a[3]-center[3])
    vb = (b[1]-center[1], b[2]-center[2], b[3]-center[3])
    na, ma = _norm(va)
    nb, mb = _norm(vb)
    if na is None or nb is None:
        return None
    c = max(-1.0, min(1.0, _dot(na, nb)))
    return math.degrees(math.acos(c))


def _dihedral(p1, p2, p3, p4):
    """Standard dihedral p1-p2-p3-p4 in degrees, in (-180, 180]."""
    b1 = _vec(p2, p1)
    b2 = _vec(p2, p3)
    b3 = _vec(p3, p4)
    n1 = _cross(b1, b2)
    n2 = _cross(b2, b3)
    nn1, m1 = _norm(n1)
    nn2, m2 = _norm(n2)
    if nn1 is None or nn2 is None:
        return None
    bn2, _ = _norm(b2)
    if bn2 is None:
        return None
    m_vec = _cross(nn1, bn2)
    x = _dot(nn1, nn2)
    y = _dot(m_vec, nn2)
    return math.degrees(math.atan2(y, x))


# Approx covalent radii (Å)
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


def _build_heavy_adj(atoms: List[Tuple[str, float, float, float]]
                     ) -> Tuple[List[int], List[List[int]]]:
    """Build heavy-atom adjacency. Returns (heavy_indices, adj) where adj[k]
    is the list of heavy-array indices bonded to heavy k."""
    heavy = [i for i, a in enumerate(atoms) if a[0] != "H"]
    n = len(heavy)
    adj: List[List[int]] = [[] for _ in range(n)]
    for i in range(n):
        ai = atoms[heavy[i]]
        ri = _COV_R.get(ai[0], 1.50)
        for j in range(i + 1, n):
            aj = atoms[heavy[j]]
            rj = _COV_R.get(aj[0], 1.50)
            cutoff = (ri + rj) * 1.30
            if _dist(ai, aj) <= cutoff:
                adj[i].append(j)
                adj[j].append(i)
    return heavy, adj


def _find_rings(adj: List[List[int]], max_size: int = 6) -> List[List[int]]:
    """Find all rings of size 3..max_size via simple DFS (heavy-graph only)."""
    rings: List[List[int]] = []
    seen: set = set()
    n = len(adj)
    for start in range(n):
        # BFS-style search for cycles starting at `start`
        stack = [(start, [start])]
        while stack:
            node, path = stack.pop()
            if len(path) > max_size:
                continue
            for nb in adj[node]:
                if nb == start and len(path) >= 3:
                    canonical = tuple(sorted(path))
                    if canonical not in seen:
                        seen.add(canonical)
                        rings.append(list(path))
                elif nb not in path:
                    stack.append((nb, path + [nb]))
    return rings


def _classify_sp2_context(p_sym: str,
                          atoms: List[Tuple[str, float, float, float]],
                          center_idx: int,
                          neigh_indices: List[int],
                          in_aromatic_ring: bool,
                          dbl_thresh: Dict[Tuple[str, str], float]) -> str:
    """Return informational context string for an sp2 center."""
    if in_aromatic_ring:
        return f"aromatic_{p_sym}"
    p_atom = atoms[center_idx]
    # Check for short bonds to identify double-bond partners
    short_partners: List[str] = []
    for ni in neigh_indices:
        n_atom = atoms[ni]
        d = _dist(p_atom, n_atom)
        key = tuple(sorted([p_sym, n_atom[0]]))
        thresh = dbl_thresh.get(key, dbl_thresh.get((key[1], key[0])))
        if thresh is not None and d <= thresh:
            short_partners.append(n_atom[0])
    if p_sym == "N":
        # Amide: N bonded to C and one of the C's neighbours is O (C=O)
        n_syms = sorted(atoms[ni][0] for ni in neigh_indices)
        if "C" in n_syms:
            # Look at each C-neighbour to see if it has a short C=O
            for ni in neigh_indices:
                if atoms[ni][0] != "C":
                    continue
                n_atom = atoms[ni]
                # Search neighbours of this C for an O at <1.30 Å
                for j_idx, jat in enumerate(atoms):
                    if j_idx == ni or jat[0] != "O":
                        continue
                    if _dist(n_atom, jat) < 1.30:
                        return "amide_N"
        if "C" in short_partners:
            return "imine_N"
        return "generic_sp2_N"
    if p_sym == "C":
        if "O" in short_partners:
            return "carbonyl_C"
        if "N" in short_partners:
            return "iminium_C"
        if "C" in short_partners:
            return "vinyl_C"
        return "generic_sp2_C"
    if p_sym == "B":
        return "trigonal_B"
    return f"generic_sp2_{p_sym}"


def analyze_pyramidalization(
        atoms: List[Tuple[str, float, float, float]],
        thresholds: Optional[Dict] = None,
        force_sp2: Optional[set] = None) -> Dict:
    """Return per-frame analysis dict with sp2_centers and improper_torsions."""
    th = thresholds or PYRAMID_THRESHOLDS
    # Severity-tier boundaries for sp2 walsh-angle and improper-torsion
    # planarity. Unified `severity_tiers` namespace (preferred) takes
    # precedence over legacy per-metric namespaces.
    # Tunable YAML keys (severity_tiers.pair_thresholds):
    #   walsh_ok_max          -> walsh_deg < this  => flag="ok"
    #   walsh_pyramidalized_min -> walsh_deg >= this => flag="pyramidalized"
    #   improper_ok_max       -> dev <= this        => imp_flag="ok"
    #   improper_non_planar_min -> dev >= this      => imp_flag="non_planar"
    def _sev_t(key, default):
        v = _t('severity_tiers', key, None)
        if isinstance(v, dict):
            return v.get('value', default)
        return default if v is None else v
    walsh_max = _sev_t('walsh_ok_max',
                       _t('walsh_planar_max_deg', 'value', th['walsh_planar_max_deg']))
    walsh_min = _sev_t('walsh_pyramidalized_min',
                       _t('walsh_pyramidalized_min_deg', 'value', th['walsh_pyramidalized_min_deg']))
    imp_min = _sev_t('improper_non_planar_min',
                     _t('improper_non_planar_min_deg', 'value', th['improper_non_planar_min_deg']))
    imp_max = _sev_t('improper_ok_max',
                     _t('improper_planar_max_deg', 'value', th['improper_planar_max_deg']))
    sp2_sum_min = _t('sp2_sum_angles_min_deg', 'value', th['sp2_sum_angles_min_deg'])
    ar_sizes = set(_t('aromatic_ring_size', 'value', th['aromatic_ring_size']))
    dbl_thresh = _t('double_bond_max', 'value', th['double_bond_max'])

    heavy, adj = _build_heavy_adj(atoms)
    n_h = len(heavy)
    if n_h == 0:
        return {"sp2_centers": [], "improper_torsions": [],
                "n_sp2_centers": 0, "n_pyramidalized": 0,
                "n_impropers": 0, "n_non_planar_impropers": 0}

    # Rings (heavy-graph only)
    rings = _find_rings(adj, max_size=max(ar_sizes))
    # Identify "aromatic-like" rings: size in ar_sizes AND mean bond-length < 1.50 Å
    # AND interior angles consistent with planarity.
    aromatic_member: set = set()
    for ring in rings:
        if len(ring) not in ar_sizes:
            continue
        # Mean bond length in the ring
        mean_d = 0.0
        for i in range(len(ring)):
            a = atoms[heavy[ring[i]]]
            b = atoms[heavy[ring[(i + 1) % len(ring)]]]
            mean_d += _dist(a, b)
        mean_d /= len(ring)
        if mean_d > 1.50:
            continue
        # Planarity: check the ring is roughly planar (max OOP < 0.30 Å)
        # Compute centroid + normal from first 3 ring atoms
        if len(ring) >= 3:
            r0 = atoms[heavy[ring[0]]]
            r1 = atoms[heavy[ring[1]]]
            r2 = atoms[heavy[ring[2]]]
            v1 = _vec(r0, r1)
            v2 = _vec(r0, r2)
            nrm = _cross(v1, v2)
            n_n, _ = _norm(nrm)
            if n_n is None:
                continue
            max_oop = 0.0
            for k in ring[3:]:
                rk = atoms[heavy[k]]
                vh = _vec(r0, rk)
                oop = abs(_dot(vh, n_n))
                if oop > max_oop:
                    max_oop = oop
            if max_oop > 0.30:
                continue
        for k in ring:
            aromatic_member.add(k)

    sp2_records: List[Dict] = []
    improper_records: List[Dict] = []
    n_sp2 = 0
    n_pyr = 0
    n_non_planar_imp = 0
    n_imp = 0

    # H-neighbour map: each H is bound to its single nearest heavy atom (covalent range).
    # An sp2 C-H (aromatic / imine / vinyl / aldehyde CH) has 2 HEAVY + 1 H neighbours, so the
    # OLD 3-HEAVY-only candidate gate made EVERY sp2 C-H INVISIBLE (the imine C of N=CH-C: 2 heavy
    # nbrs -> skipped, Walsh 19 unseen).  Treat H as a full sigma-neighbour so the Walsh plane
    # is the true 3-substituent plane and every trigonal centre — C-H included — is examined.
    h_nbrs: List[List[int]] = [[] for _ in range(n_h)]
    heavy_of_full = {heavy[k]: k for k in range(n_h)}
    for hi, at in enumerate(atoms):
        if at[0] != "H":
            continue
        best = None
        best_d = 1e9
        for k in range(n_h):
            ai = atoms[heavy[k]]
            cutoff = (_COV_R.get(ai[0], 1.5) + _COV_R.get("H", 0.31)) * 1.30
            d = _dist(at, ai)
            if d <= cutoff and d < best_d:
                best_d = d
                best = k
        if best is not None:
            h_nbrs[best].append(hi)

    for k in range(n_h):
        center_atom_idx = heavy[k]
        p_atom = atoms[center_atom_idx]
        p_sym = p_atom[0]
        heavy_nb_full = [heavy[j] for j in adj[k]]        # full indices of heavy neighbours
        sigma = heavy_nb_full + h_nbrs[k]                 # all sigma-neighbours (heavy + H)
        # trigonal sp2 CANDIDATE: exactly 3 sigma-neighbours (heavy OR H), >=1 heavy (heavy
        # carries the pi bond-order evidence; an sp3 CH-R2 is excluded below via the evidence
        # gate, an sp3 CH2-R2 has 2 heavy + 2 H = 4 sigma and never reaches here).
        if len(sigma) != 3 or len(heavy_nb_full) < 1:
            continue
        a = atoms[sigma[0]]
        b = atoms[sigma[1]]
        c = atoms[sigma[2]]
        ang_ab = _angle_at(p_atom, a, b)
        ang_ac = _angle_at(p_atom, a, c)
        ang_bc = _angle_at(p_atom, b, c)
        if None in (ang_ab, ang_ac, ang_bc):
            continue
        sum_ang = ang_ab + ang_ac + ang_bc
        is_planar_geom = sum_ang >= sp2_sum_min
        is_aromatic = k in aromatic_member
        # EXPECTED-sp2 by BOND-ORDER evidence, ROBUST to the current pyramidalization.
        # The old gate (planar-geom OR aromatic-member) is self-defeating: a real sp2 centre
        # BUILT pyramidal has sum_ang < 350 (fails planar-geom) AND its ring — if any — has
        # bent past the 0.30A aromatic-planarity window (fails aromatic-member), so it was
        # SKIPPED — the detector could only ever flag atoms that were ALREADY planar (the imine
        # C: N-CH-C sum 324, Walsh 19, C-N 1.42 conjugated, MISSED).  Bond LENGTHS are
        # invariant under pyramidalization: a neighbour bond in the conjugated range proves
        # the centre MUST be planar, regardless of its current angles.  This closes the hole
        # universally (any pi-conjugated C/N), conservative cutoffs keep sp3 centres out.
        is_pi_center = False
        if p_sym == "B":
            # electron-deficient B (3 sigma, EMPTY p orbital) is TRIGONAL PLANAR by electron count --
            # no pi-bond needed (unlike C/N).  A 3-coordinate (non-cluster; carborane B has >3 nbrs so
            # never reaches here) B built pyramidal is a real defect.  O/S/Se/P are DELIBERATELY NOT here:
            # with 3 sigma they carry LONE PAIRS and are correctly PYRAMIDAL (sulfoxide, ether, phosphine)
            # even with a pi-bond, so forcing planarity would be wrong -- their sp2 case is the AROMATIC
            # RING (2-coordinate), judged by the core ring-planarity term, not per-atom pyramidalization.
            is_pi_center = True
        elif p_sym in ("C", "N"):
            for _hi in heavy_nb_full:
                _cut = _conj_cutoff(p_sym, atoms[_hi][0])
                if _cut is not None and _dist(p_atom, atoms[_hi]) <= _cut:
                    is_pi_center = True
                    break
        # 2026-09-25: callers with a SMILES may name the sp2 centres from the template BOND
        # ORDERS -- an imine N whose N=C the construction left at single-bond length (1.49 A) failed
        # every length-based gate above and was never examined, so a lever that restores the length
        # "created" its pyramidalization in the eye (an imine N in one A/B run).
        _forced = bool(force_sp2) and center_atom_idx in force_sp2
        if not (is_planar_geom or is_aromatic or is_pi_center or _forced):
            continue
        n_sp2 += 1

        # Walsh angle: distance from center to plane(a,b,c)
        v1 = _vec(a, b)
        v2 = _vec(a, c)
        nrm = _cross(v1, v2)
        n_n, mag = _norm(nrm)
        if n_n is None:
            continue
        # Signed perpendicular distance from p_atom to plane through a
        v_pa = _vec(a, p_atom)
        d_oop = abs(_dot(v_pa, n_n))
        # Mean center-neighbour bond length
        d_a = _dist(p_atom, a)
        d_b = _dist(p_atom, b)
        d_c = _dist(p_atom, c)
        r_mean = (d_a + d_b + d_c) / 3.0
        if r_mean < 1e-6:
            continue
        walsh_deg = math.degrees(math.atan2(d_oop, r_mean))

        if walsh_deg < walsh_max:
            flag = "ok"
        elif walsh_deg >= walsh_min:
            flag = "pyramidalized"
            n_pyr += 1
        else:
            flag = "borderline"

        context = _classify_sp2_context(p_sym, atoms, center_atom_idx,
                                        heavy_nb_full, is_aromatic, dbl_thresh)

        sp2_records.append({
            "atom_idx": center_atom_idx,
            "symbol": p_sym,
            "context": context,
            "walsh_angle_deg": round(walsh_deg, 2),
            "n_neighbors": 3,
            "neighbor_idxs": list(sigma),
            "n_heavy_neighbors": len(heavy_nb_full),
            "has_h_substituent": len(h_nbrs[k]) > 0,
            "pi_evidence": bool(is_pi_center),
            "env_sig": _env_signature(p_sym, p_atom, heavy_nb_full, len(h_nbrs[k]), atoms),
            "sum_neigh_angles_deg": round(sum_ang, 2),
            "flag": flag,
        })

        # Improper torsion: dihedral n_a - center - n_b - n_c over the 3 sigma-neighbours
        # (heavy + H).  Standard organic-chemistry sign convention: improper(a,P,b,c).
        n_a, n_b, n_c = a, b, c
        torsion = _dihedral(n_a, p_atom, n_b, n_c)
        if torsion is None:
            continue
        n_imp += 1
        # Planarity deviation: closer of (|torsion|, |180-|torsion||) to 0.
        abs_t = abs(torsion)
        dev = min(abs_t, abs(180.0 - abs_t))
        if dev <= imp_max:
            imp_flag = "ok"
        elif dev >= imp_min:
            imp_flag = "non_planar"
            n_non_planar_imp += 1
        else:
            imp_flag = "borderline"
        improper_records.append({
            "atoms": [sigma[0], center_atom_idx, sigma[1], sigma[2]],
            "center_atom_idx": center_atom_idx,
            "center_symbol": p_sym,
            "context": context,
            "torsion_deg": round(torsion, 2),
            "expected_planar": True,
            "deviation_from_planar_deg": round(dev, 2),
            "flag": imp_flag,
        })

    return {
        "sp2_centers": sp2_records,
        "improper_torsions": improper_records,
        "n_sp2_centers": n_sp2,
        "n_pyramidalized": n_pyr,
        "n_impropers": n_imp,
        "n_non_planar_impropers": n_non_planar_imp,
    }


# ---- Archive scanning -------------------------------------------------------

def scan_archive(arch_dir: Path,
                 sample: int = 0,
                 seed: int = 0,
                 output: Optional[Path] = None,
                 thresholds: Optional[Dict] = None) -> Dict:
    files = [f for f in arch_dir.glob("*.xyz") if f.stat().st_size > 0]
    n_total = len(files)
    if sample and sample < n_total:
        rng = random.Random(seed)
        files = rng.sample(files, sample)
    out_path = output if output is not None else (
        arch_dir.parent / f"{arch_dir.name}_pyramid.jsonl")

    n_files = len(files)
    n_files_with_pyr = 0
    n_frames_total = 0
    n_frames_with_pyr = 0
    sum_sp2 = 0
    sum_pyr = 0
    sum_imp = 0
    sum_non_planar_imp = 0
    by_context_total: Dict[str, int] = {}
    by_context_pyr: Dict[str, int] = {}
    per_file: List[Tuple[str, int, int]] = []

    with out_path.open("w") as out:
        for f in files:
            file_pyr = 0
            file_frames = 0
            for header, atoms in parse_multiframe_xyz(f):
                file_frames += 1
                res = analyze_pyramidalization(atoms, thresholds=thresholds)
                rec = {
                    "file": f.name,
                    "header": header,
                    **res,
                }
                out.write(json.dumps(rec) + "\n")
                n_frames_total += 1
                sum_sp2 += res["n_sp2_centers"]
                sum_pyr += res["n_pyramidalized"]
                sum_imp += res["n_impropers"]
                sum_non_planar_imp += res["n_non_planar_impropers"]
                for s in res["sp2_centers"]:
                    ctx = s["context"]
                    by_context_total[ctx] = by_context_total.get(ctx, 0) + 1
                    if s["flag"] == "pyramidalized":
                        by_context_pyr[ctx] = by_context_pyr.get(ctx, 0) + 1
                if res["n_pyramidalized"] > 0 or res["n_non_planar_impropers"] > 0:
                    n_frames_with_pyr += 1
                    file_pyr += res["n_pyramidalized"]
            if file_pyr > 0:
                n_files_with_pyr += 1
                per_file.append((f.name, file_pyr, file_frames))

    per_file.sort(key=lambda r: r[1], reverse=True)
    pct_pyr = (100.0 * sum_pyr / sum_sp2) if sum_sp2 else 0.0
    pct_imp = (100.0 * sum_non_planar_imp / sum_imp) if sum_imp else 0.0
    return {
        "archive": str(arch_dir),
        "n_files": n_files,
        "n_files_total": n_total,
        "n_files_with_pyr": n_files_with_pyr,
        "n_frames_total": n_frames_total,
        "n_frames_with_pyr": n_frames_with_pyr,
        "n_sp2_centers_total": sum_sp2,
        "n_pyramidalized_total": sum_pyr,
        "pct_sp2_pyramidalized": round(pct_pyr, 3),
        "n_impropers_total": sum_imp,
        "n_non_planar_impropers_total": sum_non_planar_imp,
        "pct_improper_non_planar": round(pct_imp, 3),
        "by_context_total": by_context_total,
        "by_context_pyramidalized": by_context_pyr,
        "top_offenders": per_file[:10],
        "jsonl_path": str(out_path),
        "thresholds": thresholds or PYRAMID_THRESHOLDS,
    }


def main() -> int:
    ap = argparse.ArgumentParser(
        description="Pyramidalization detector — Walsh / sp2 OOP / improper torsion")
    ap.add_argument("archives", nargs="+",
                    help="One or more directories of XYZ files to scan.")
    ap.add_argument("--sample", type=int, default=0,
                    help="Random sample N files per archive (0 = all)")
    ap.add_argument("--seed", type=int, default=0)
    ap.add_argument("--output", default=None,
                    help="Output JSONL path (only honored for single archive)")
    ap.add_argument("--walsh-min", type=float, default=None,
                    help="Override walsh_pyramidalized_min_deg")
    ap.add_argument("--improper-min", type=float, default=None,
                    help="Override improper_non_planar_min_deg")
    args = ap.parse_args()

    thresholds = dict(PYRAMID_THRESHOLDS)
    if args.walsh_min is not None:
        thresholds['walsh_pyramidalized_min_deg'] = args.walsh_min
    if args.improper_min is not None:
        thresholds['improper_non_planar_min_deg'] = args.improper_min

    rows = []
    for arc in args.archives:
        p = Path(arc)
        if not p.is_dir():
            print(f"WARN: skip {arc}", file=sys.stderr)
            continue
        out_path = None
        if args.output and len(args.archives) == 1:
            out_path = Path(args.output)
        rows.append(scan_archive(p, sample=args.sample, seed=args.seed,
                                 output=out_path, thresholds=thresholds))

    print()
    print(f"{'archive':<55} {'files':>6} {'sp2':>7} {'pyr':>6} {'%pyr':>7} "
          f"{'imp':>7} {'np_imp':>7} {'%np':>7}")
    for r in rows:
        print(f"{Path(r['archive']).name:<55} {r['n_files']:>6} "
              f"{r['n_sp2_centers_total']:>7} {r['n_pyramidalized_total']:>6} "
              f"{r['pct_sp2_pyramidalized']:>6.2f}% "
              f"{r['n_impropers_total']:>7} "
              f"{r['n_non_planar_impropers_total']:>7} "
              f"{r['pct_improper_non_planar']:>6.2f}%")

    print()
    print("--- Pyramidalization by context (totals / pyramidalized) ---")
    for r in rows:
        print(f"=== {Path(r['archive']).name} ===")
        contexts = sorted(set(list(r['by_context_total'].keys())
                              + list(r['by_context_pyramidalized'].keys())))
        for ctx in contexts:
            tot = r['by_context_total'].get(ctx, 0)
            pyr = r['by_context_pyramidalized'].get(ctx, 0)
            pct = (100.0 * pyr / tot) if tot else 0.0
            print(f"  {ctx:<30} {tot:>6} total {pyr:>4} pyramidalized "
                  f"({pct:5.1f}%)")

    print()
    for r in rows:
        if r['top_offenders']:
            print(f"=== {Path(r['archive']).name} top-10 offenders ===")
            for name, n_pyr, n_fr in r['top_offenders']:
                print(f"  {name:<60} {n_pyr:>5} pyr in {n_fr} frames")

    print()
    for r in rows:
        print(f"per-frame JSONL: {r['jsonl_path']}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
