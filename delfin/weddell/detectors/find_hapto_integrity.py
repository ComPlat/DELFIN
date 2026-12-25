#!/usr/bin/env python
"""find_hapto_integrity.py — η^n-ring (Cp/arene) INTEGRITY detector.

Closes a confirmed BLINDSPOT: NO existing pool detector scores whether an
η^n-coordinated ring (cyclopentadienyl, arene, allyl, cot, ...) is still a
PHYSICALLY SENSIBLE ring on the DELFIN XYZ output. The 30 existing hapto keys
only COUNT / CLASSIFY hapticity (η²/η⁵/η⁶ ...); they never test whether the ring
stayed coordinated, planar, regular, and intact.

The motivating failure (an η⁶-arene on Mo in one archive) passed the WHOLE detector
battery while its arene ring had:
  - DECOORDINATED  : ring floated to ~3.36 Å from Mo (centroid > 2.5 Å)
  - C-H COLLISION  : a ring C-H squashed to 0.46 Å (<< 1.09 Å)

This detector is geometry-only and H-INCLUSIVE. It does NOT rely on a
SMILES→XYZ element-count match (the silent `ok:True`-on-mismatch trap in
hapto_realism.py). η-rings are found purely from the 3D distance graph, exactly
in the spirit of hapto_realism._find_hapto_blocks (ring carbons that are
metal-bonded AND form a C-C cycle), but extended to:
  (a) never abort on SMILES mismatch (no SMILES used at all),
  (b) include ring C-H bonds,
  (c) check exocyclic substituents,
  (d) emit a quantitative slip parameter.

Per η-ring metrics (any metal, ring size 3-8). Thresholds CALIBRATED against
197 real CCDC crystals (2026-06-11) so experimentally-correct η^n rings of ANY
hapticity (incl. puckered η⁴-cod / η⁴-cyclohexadiene) score clean — see the
threshold block below for the measured real-crystal distributions:
  1. slip parameter       = max(M-Cring) / min(M-Cring).  Ideal ≈ 1.0.
                            FLAG `slipped` if > 1.80 (real η⁴-cod reaches 1.68).
  2. centroid distance    = |M - ring_centroid|.
                            FLAG `decoordinated` if > 2.5 Å (real max 2.26 Å).
  3. ring planarity       = RMS out-of-plane deviation from best-fit plane.
                            FLAG `nonplanar` if > 0.65 Å (real η⁴ tubs reach 0.56).
  4. ring C-C uniformity  = std-dev of ring C-C bond lengths.
                            FLAG `cc_irregular` if std > 0.13 Å (real max 0.104).
  5. ring C-H integrity   = each ring-C's attached H at C-H ≈ 1.09 Å.
                            FLAG `ch_broken` if any < 0.60 Å or > 1.30 Å
                            (real X-ray ring C-H min 0.687 Å).
  6. exocyclic clash      = first atom of any substituent on a ring carbon must
                            not collide (min dist < 0.75 × vdW-sum) with the
                            metal or any other ligand atom.
                            FLAG `substituent_clash`.

Calibration / literature
-------------------------
M→ring-centroid distances for η^n carbocyclic ligands are well established from
standard organometallic crystallography (Cambridge Structural Database /
Mogul fragment statistics; cf. Werner, Coord. Chem. Rev.; Mingos & Crabtree,
Comprehensive Organometallic Chemistry). Representative windows:
    η²-alkene   ~1.95-2.45 Å
    η³-allyl    ~1.95-2.30 Å
    η⁴-diene    ~1.85-2.20 Å
    η⁵-Cp       ~1.70-2.00 Å   (ferrocene class)
    η⁶-arene    ~1.60-1.90 Å   (bis(benzene) / half-sandwich class)
    η⁷-cht      ~1.65-2.00 Å
    η⁸-cot      ~1.60-2.00 Å
A single conservative `decoordinated` cut at 2.5 Å sits safely above every
window, so it flags genuine ring float (the Mo arene case ~3.36 Å) for ANY ring size while
never firing on a properly coordinated ring of any η^n. A normal terminal C-H
is ~1.09 Å, so the [0.90, 1.30] Å C-H band catches both compressed (0.46 Å
collision of the Mo arene case) and over-stretched bonds without touching real C-H.

Usage
-----
    python find_hapto_integrity.py <archive_dir> [--output OUT.jsonl]
                                   [--sample N] [--seed S] [--quiet]

Output: one JSONL record per η-ring; per-pool aggregate JSON to stdout.
Deterministic (sorted iteration, fixed-seed sampling, no global RNG).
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

from delfin.weddell.detectors.find_triangle_h import parse_multiframe_xyz  # noqa: E402  (multi-frame XYZ parser)
from delfin.weddell.detectors._frame_invariant import invariant_smallest_eigvec as _frame_invariant_eigvec  # noqa: E402

Atom = Tuple[str, float, float, float]

# --- thresholds (geometry-only, universal) ----------------------------------
ETA_BOND_MAX = 2.7        # M-C distance that qualifies a carbon as η-bonded (Å)
# Candidate radius for DISCOVERING an intended η-ring. A decoordinated ring has
# floated past ETA_BOND_MAX (the Mo arene case: ~3.3 Å); we must still find it to flag it
# as `decoordinated`, so the discovery radius is wider than the bond radius. A
# ring qualifies as a candidate η-ring if >=3 of its carbons sit within this
# radius AND at least one carbon sits within ETA_BOND_MAX OR the whole ring is
# closer to this metal than to any other metal (handled in analyze_frame).
ETA_CANDIDATE_MAX = 3.6   # M-C distance to consider a carbon part of a candidate ring (Å)
RING_CC_MIN = 1.20        # min C-C to call two ring carbons bonded (Å)
RING_CC_MAX = 1.80        # max C-C to call two ring carbons bonded (Å)
MIN_RING = 3              # smallest η-ring considered
MAX_RING = 8              # largest η-ring considered

# --- thresholds CALIBRATED against 197 real CCDC crystals (2026-06-11) --------
# The original cuts (1.30 / 0.10 / 0.08 / 0.90) were derived assuming every
# η-ring is a flat aromatic η⁵-Cp / η⁶-arene. The real precision set is in fact
# DOMINATED by PARTIAL-hapticity carbocycles — η⁴-1,5-cyclooctadiene (cod, a
# tub-shaped 8-ring on Rh/Ir) and η⁴-cyclohexadiene — whose 4 coordinated
# carbons sit ~2.2 Å from the metal while the 2-4 uncoordinated (sp³ CH₂)
# carbons fold ~3.1 Å away. Such rings are EXPERIMENTALLY CORRECT yet have
# large intrinsic slip (max(M-C)/min(M-C) up to ~1.68) and large out-of-plane
# pucker (best-fit-plane RMS up to ~0.56 Å). The tight aromatic-only cuts
# false-flagged 32/49 (slipped), 33/49 (nonplanar), and 24/49 (substituent
# clash, a logic bug — see check 6) of these real rings → only 12% scored clean.
#
# Measured real-crystal distribution on the 49 real η-rings (CRYSTAL_reference):
#   slip          : min 1.01  p50 1.33  p95 1.48  p99 1.68  max 1.68
#   centroid_dist : min 1.63  p50 2.01  p95 2.12  p99 2.26  max 2.26 Å
#   planarity_oop : min 0.001 p50 0.42  p95 0.56  p99 0.56  max 0.56 Å
#   cc_std        : min 0.000 p50 0.056 p95 0.082 p99 0.104 max 0.104 Å
#   ring C-H (min): min 0.687 (short X-ray H positions are routine) up to 1.10 Å
# Each cut = (real p99 / real max) + a small margin, so real η^n rings of ANY
# hapticity pass while genuine corruption is still caught. Separation vs the
# motivating broken Mo arene (centroid 2.98 Å, ring C-H 0.458 Å) and
# vs the decoordinate-mutated reference crystals is preserved.
SLIP_MAX = 1.80           # max(M-C)/min(M-C); > => `slipped`  (real max 1.68; η⁴-cod)
CENTROID_MAX = 2.50       # M->centroid (Å); > => `decoordinated`  (real max 2.26; Mo arene case 2.98)
# The 2.50 cut was calibrated on 49 mostly mid-TM η-rings (Fe/Mo).  A LARGE metal binds its η-ring
# further out (centroid ~= sqrt((M-C)^2 - r_ring^2)): a Th η5-Cp with normal Th-C 2.8-2.9 sits at
# centroid ~2.58, an actinide/lanthanide η-Cp even further -> the flat cut false-flags them
# 'decoordinated'.  Scale the cut by the metal's covalent radius (Cordero) beyond a mid-TM baseline.
_HAP_COVR = {"Sc":1.70,"Ti":1.60,"V":1.53,"Cr":1.39,"Mn":1.50,"Fe":1.32,"Co":1.26,"Ni":1.24,
             "Cu":1.32,"Zn":1.22,"Y":1.90,"Zr":1.75,"Nb":1.64,"Mo":1.54,"Ru":1.46,"Rh":1.42,
             "Pd":1.39,"Ag":1.45,"Hf":1.75,"Ta":1.70,"W":1.62,"Re":1.51,"Os":1.44,"Ir":1.41,
             "Pt":1.36,"Au":1.36,"La":2.07,"Ce":2.04,"Pr":2.03,"Nd":2.01,"Sm":1.98,"Eu":1.98,
             "Gd":1.96,"Tb":1.94,"Dy":1.92,"Ho":1.92,"Er":1.89,"Yb":1.87,"Lu":1.87,
             "Th":2.06,"U":1.96,"Np":1.90,"Pu":1.87}


def _centroid_max(metal_sym):
    """Metal-size-aware decoordination cut: a large (f-block/early-TM) centre binds its η-ring
    further out.  Baseline 2.50 for mid-TM (cov <=1.5); grows with covalent radius above that."""
    return CENTROID_MAX + max(0.0, _HAP_COVR.get(metal_sym, 1.45) - 1.45)
DECOORD_PLANAR_MAX = 0.10 # RMS out-of-plane (Å) ABOVE which a no-M-C ring is too puckered to be a
#                           decoordinated eta-ring candidate: a saturated chair (OOP~0.2) in a ligand
#                           backbone is NOT a slipped arene (decoord FP audit 2026-07-15; 11/16 clean
#                           decoord fires and one further crystal were size-6 chairs near Cu/Zn/Co/Ni).
PLANARITY_MAX = 0.65      # RMS out-of-plane (Å); > => `nonplanar`  (real max 0.56; η⁴ tubs)
CC_STD_MAX = 0.13         # std-dev of ring C-C (Å); > => `cc_irregular`  (real max 0.104)
CH_MIN = 0.60             # ring C-H lower bound (Å)  (real min 0.687; Mo arene collision 0.458)
CH_MAX = 1.30             # ring C-H upper bound (Å)  (real max 1.10)
CH_PARENT_MAX = 1.30      # max C-H to call an H "attached" to a ring carbon (Å)
CLASH_VDW_FRAC = 0.75     # substituent collision if dist < frac * vdW-sum
# Routed through the crystal-tables register (cod-reg-2412/cr4-ml)
from delfin.crystaltables import table as _ct_table  # noqa: E402
SLIP_MAX = _ct_table("find_hapto_integrity.SLIP_MAX", SLIP_MAX, generator=None, source="CSD-legacy", what="slipped ring cut")
CENTROID_MAX = _ct_table("find_hapto_integrity.CENTROID_MAX", CENTROID_MAX, generator=None, source="CSD-legacy", what="centroid decoord cut")
_HAP_COVR = _ct_table("find_hapto_integrity._HAP_COVR", _HAP_COVR, generator=None, source="CSD-legacy", what="per-metal radius scale")
DECOORD_PLANAR_MAX = _ct_table("find_hapto_integrity.DECOORD_PLANAR_MAX", DECOORD_PLANAR_MAX, generator=None, source="CSD-legacy", what="decoord planarity")
PLANARITY_MAX = _ct_table("find_hapto_integrity.PLANARITY_MAX", PLANARITY_MAX, generator=None, source="CSD-legacy", what="ring planarity")
CC_STD_MAX = _ct_table("find_hapto_integrity.CC_STD_MAX", CC_STD_MAX, generator=None, source="CSD-legacy", what="ring C-C irregularity")
CH_MIN = _ct_table("find_hapto_integrity.CH_MIN", CH_MIN, generator=None, source="CSD-legacy", what="ring C-H lower bound")
CH_MAX = _ct_table("find_hapto_integrity.CH_MAX", CH_MAX, generator=None, source="CSD-legacy", what="ring C-H upper bound")
CH_PARENT_MAX = _ct_table("find_hapto_integrity.CH_PARENT_MAX", CH_PARENT_MAX, generator=None, source="CSD-legacy", what="H attached cut")

# Bondi van der Waals radii (Å); fallback 1.70 for unlisted elements.
_VDW = {
    "H": 1.20, "He": 1.40, "Li": 1.82, "B": 1.92, "C": 1.70, "N": 1.55,
    "O": 1.52, "F": 1.47, "Ne": 1.54, "Na": 2.27, "Mg": 1.73, "Al": 1.84,
    "Si": 2.10, "P": 1.80, "S": 1.80, "Cl": 1.75, "Ar": 1.88, "K": 2.75,
    "Ca": 2.31, "Br": 1.85, "I": 1.98, "Se": 1.90, "Te": 2.06, "As": 1.85,
    # transition / heavy metals (Bondi-style / generic metallic ~2.0-2.4)
    "Sc": 2.15, "Ti": 2.11, "V": 2.07, "Cr": 2.06, "Mn": 2.05, "Fe": 2.04,
    "Co": 2.00, "Ni": 1.97, "Cu": 1.96, "Zn": 2.01, "Y": 2.32, "Zr": 2.23,
    "Nb": 2.18, "Mo": 2.17, "Tc": 2.16, "Ru": 2.13, "Rh": 2.10, "Pd": 2.10,
    "Ag": 2.11, "Cd": 2.18, "La": 2.43, "Hf": 2.23, "Ta": 2.22, "W": 2.18,
    "Re": 2.16, "Os": 2.16, "Ir": 2.13, "Pt": 2.13, "Au": 2.14, "Hg": 2.23,
    "Sn": 2.17, "Pb": 2.02, "Sb": 2.06, "Bi": 2.07, "Ga": 1.87, "Ge": 2.11,
}

_METALS = {
    "Sc", "Ti", "V", "Cr", "Mn", "Fe", "Co", "Ni", "Cu", "Zn",
    "Y", "Zr", "Nb", "Mo", "Tc", "Ru", "Rh", "Pd", "Ag", "Cd",
    "La", "Hf", "Ta", "W", "Re", "Os", "Ir", "Pt", "Au", "Hg",
    "Sn", "Pb", "Ga", "Ge", "In", "Tl", "Ce", "Nd", "Sm", "Eu",
    "Gd", "Yb", "Lu", "Th", "U", "Al", "Be", "Sr", "Ba",
}

# Covalent radii (Cordero 2008) for RECOGNISING real heavy main-group bonds ON ring substituents.
# Si-P 2.27, Si-Si 2.34, Se-Se 2.33, P-P 2.17, Ge-C 1.95 all EXCEED the flat 1.95 A ceiling, so the
# 1-2/1-3 exclusion missed them and the BONDED partner was scored as a clash (hapto FP audit 2026-07-15).
_RCOV = {"H":0.31,"B":0.84,"C":0.76,"N":0.71,"O":0.66,"F":0.57,"Si":1.11,"P":1.07,
    "S":1.05,"Cl":1.02,"Ge":1.20,"As":1.19,"Se":1.20,"Br":1.20,"Sn":1.39,"Sb":1.39,
    "Te":1.38,"I":1.39,"Li":1.28,"Na":1.66,"K":2.03,"Rb":2.20,"Cs":2.44,"Mg":1.41,
    "Ca":1.76,"Ga":1.22,"In":1.42,"Tl":1.45,"Pb":1.46,"Bi":1.48,"Al":1.21}
_RCOV_FALLBACK = 1.20
_RCOV_TOL = 1.15          # genuine heavy bonds <=1.055x r_cov; collapse-defect contacts >1.20x -> 1.15 splits
def _cov_bond_max(a, b):
    return _RCOV_TOL * (_RCOV.get(a, _RCOV_FALLBACK) + _RCOV.get(b, _RCOV_FALLBACK))
# alkali/alkaline-earth CATIONS skipped as clash partners (ionic ion-pairs like B...K 3.34 A are not steric)
_CLASH_SKIP_ELEMS = _METALS | {"Li", "Na", "K", "Rb", "Cs", "Mg", "Ca"}


def _vdw(sym: str) -> float:
    return _VDW.get(sym, 1.70)


def _dist(a: Atom, b: Atom) -> float:
    return math.sqrt((a[1] - b[1]) ** 2 + (a[2] - b[2]) ** 2 + (a[3] - b[3]) ** 2)


def _smallest_cycle_through(start: int, adj: Dict[int, set],
                            node_set: set) -> Optional[List[int]]:
    """Smallest simple cycle (size >= MIN_RING) through `start` within
    `node_set`, found by BFS. Deterministic (sorted neighbour iteration)."""
    parent: Dict[int, int] = {start: -1}
    best: Optional[List[int]] = None
    queue = [start]
    qi = 0
    while qi < len(queue):
        u = queue[qi]
        qi += 1
        for v in sorted(adj.get(u, ())):
            if v not in node_set:
                continue
            if v not in parent:
                parent[v] = u
                queue.append(v)
            elif v != parent[u]:
                path_u = []
                x = u
                while x != -1:
                    path_u.append(x); x = parent[x]
                path_v = []
                x = v
                while x != -1:
                    path_v.append(x); x = parent[x]
                su = set(path_u)
                lca = next((p for p in path_v if p in su), start)
                cyc = []
                for p in path_u:
                    cyc.append(p)
                    if p == lca:
                        break
                tail = []
                for p in path_v:
                    if p == lca:
                        break
                    tail.append(p)
                cyc = cyc + tail[::-1]
                if len(cyc) >= MIN_RING and (best is None or len(cyc) < len(best)):
                    best = cyc
    return best


def _find_eta_rings(adj: Dict[int, set], nodes: List[int]) -> List[List[int]]:
    """Find ALL distinct η-candidate rings (size MIN_RING..MAX_RING) among the
    candidate carbons `nodes`. A complex can coordinate several rings to one
    metal (bis-Cp sandwich, sandwich+arene, ...), so every distinct minimal
    cycle is returned. Deterministic: nodes iterated sorted, rings de-duplicated
    by their sorted carbon tuple, returned sorted.
    """
    node_set = set(nodes)
    seen: set = set()
    rings: List[List[int]] = []
    for start in sorted(nodes):
        cyc = _smallest_cycle_through(start, adj, node_set)
        if cyc is None or not (MIN_RING <= len(cyc) <= MAX_RING):
            continue
        key = tuple(sorted(cyc))
        if key in seen:
            continue
        seen.add(key)
        rings.append(cyc)
    rings.sort(key=lambda c: tuple(sorted(c)))
    return rings


def _best_fit_plane_rms(pts) -> float:
    """RMS out-of-plane deviation of points from their best-fit plane (Å)."""
    n = len(pts)
    cx = sum(p[0] for p in pts) / n
    cy = sum(p[1] for p in pts) / n
    cz = sum(p[2] for p in pts) / n
    # 3x3 covariance
    xx = xy = xz = yy = yz = zz = 0.0
    for p in pts:
        dx, dy, dz = p[0] - cx, p[1] - cy, p[2] - cz
        xx += dx * dx; xy += dx * dy; xz += dx * dz
        yy += dy * dy; yz += dy * dz; zz += dz * dz
    # smallest-eigenvector of covariance = plane normal. Power-iterate on the
    # adjugate-style inverse is overkill; use analytic 3x3 eigen via numpy if
    # available, else a deterministic Jacobi sweep.
    cov = [[xx, xy, xz], [xy, yy, yz], [xz, yz, zz]]
    if os.environ.get("WEDDELL2_ORIENT_INVARIANT", "0") == "1":
        # WEDDELL2 W29: invariant smallest-eigenvector (centred covariance, eigh,
        # canonical sign); the Jacobi sweep below ties on the first index.
        normal = _frame_invariant_eigvec(cov)
        nrm = math.sqrt(sum(c * c for c in normal)) or 1.0
        normal = [c / nrm for c in normal]
        sq = 0.0
        for p in pts:
            d = (p[0] - cx) * normal[0] + (p[1] - cy) * normal[1] + (p[2] - cz) * normal[2]
            sq += d * d
        return math.sqrt(sq / n)
    normal = _smallest_eigvec_3x3(cov)
    nrm = math.sqrt(sum(c * c for c in normal)) or 1.0
    normal = [c / nrm for c in normal]
    sq = 0.0
    for p in pts:
        d = (p[0] - cx) * normal[0] + (p[1] - cy) * normal[1] + (p[2] - cz) * normal[2]
        sq += d * d
    return math.sqrt(sq / n)


def _smallest_eigvec_3x3(a: List[List[float]]) -> List[float]:
    """Deterministic smallest-eigenvalue eigenvector of a symmetric 3x3 matrix
    via cyclic Jacobi rotations (no numpy dependency, no RNG)."""
    import copy
    m = copy.deepcopy(a)
    v = [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]]
    for _ in range(50):
        # largest off-diagonal
        p, q, mx = 0, 1, abs(m[0][1])
        for i, j in ((0, 1), (0, 2), (1, 2)):
            if abs(m[i][j]) > mx:
                mx = abs(m[i][j]); p, q = i, j
        if mx < 1e-12:
            break
        app, aqq, apq = m[p][p], m[q][q], m[p][q]
        phi = 0.5 * math.atan2(2 * apq, aqq - app) if (aqq - app) != 0 else math.pi / 4
        c, s = math.cos(phi), math.sin(phi)
        for k in range(3):
            mkp, mkq = m[k][p], m[k][q]
            m[k][p] = c * mkp - s * mkq
            m[k][q] = s * mkp + c * mkq
        for k in range(3):
            mpk, mqk = m[p][k], m[q][k]
            m[p][k] = c * mpk - s * mqk
            m[q][k] = s * mpk + c * mqk
        for k in range(3):
            vkp, vkq = v[k][p], v[k][q]
            v[k][p] = c * vkp - s * vkq
            v[k][q] = s * vkp + c * vkq
    eigvals = [m[0][0], m[1][1], m[2][2]]
    idx = min(range(3), key=lambda i: eigvals[i])
    return [v[0][idx], v[1][idx], v[2][idx]]


def analyze_frame(atoms: List[Atom]) -> Dict:
    """Find every η-ring around every metal in one frame and score integrity.

    Returns a dict with per-ring `rings` list plus top-level frame counts.
    """
    n = len(atoms)
    metals = sorted(i for i in range(n) if atoms[i][0] in _METALS)
    carbons = [i for i in range(n) if atoms[i][0] == "C"]
    hydrogens = [i for i in range(n) if atoms[i][0] == "H"]

    # C-C ring adjacency (within bond band) for all carbons.
    cc_adj: Dict[int, set] = {c: set() for c in carbons}
    for a_i in range(len(carbons)):
        ci = carbons[a_i]
        for b_i in range(a_i + 1, len(carbons)):
            cj = carbons[b_i]
            d = _dist(atoms[ci], atoms[cj])
            if RING_CC_MIN <= d <= RING_CC_MAX:
                cc_adj[ci].add(cj)
                cc_adj[cj].add(ci)

    rings: List[Dict] = []
    seen_rings: set = set()
    for m in metals:
        # Candidate carbons: within the (wider) discovery radius of THIS metal.
        # We need the wider radius so a DECOORDINATED ring that floated past the
        # tight η-bond radius is still discovered and can be flagged.
        cand_c = sorted(
            c for c in carbons if _dist(atoms[m], atoms[c]) <= ETA_CANDIDATE_MAX)
        if len(cand_c) < MIN_RING:
            continue
        for cyc in _find_eta_rings(cc_adj, cand_c):
            # Require a genuine hapto-INTENT: either at least one ring carbon is
            # within the tight η-bond radius (still partly coordinated), OR the
            # ring is unambiguously assigned to THIS metal (closest metal to the
            # ring centroid). This keeps a fully-floated ring (decoordinated)
            # attached to the metal it slipped off of, while not stealing
            # arbitrary distant rings owned by another metal.
            min_mc = min(_dist(atoms[m], atoms[c]) for c in cyc)
            ccx = sum(atoms[c][1] for c in cyc) / len(cyc)
            ccy = sum(atoms[c][2] for c in cyc) / len(cyc)
            ccz = sum(atoms[c][3] for c in cyc) / len(cyc)
            this_d = math.sqrt((atoms[m][1] - ccx) ** 2 + (atoms[m][2] - ccy) ** 2
                               + (atoms[m][3] - ccz) ** 2)
            if min_mc > ETA_BOND_MAX:
                _rp = [(atoms[c][1], atoms[c][2], atoms[c][3]) for c in cyc]
                if _best_fit_plane_rms(_rp) >= DECOORD_PLANAR_MAX:
                    continue  # too puckered (saturated chair backbone ring) to be a slipped eta-arene
                closest = min(
                    (math.sqrt((atoms[mm][1] - ccx) ** 2 + (atoms[mm][2] - ccy) ** 2
                               + (atoms[mm][3] - ccz) ** 2) for mm in metals),
                    default=this_d)
                if this_d > closest + 1e-6:
                    continue  # some other metal owns this ring
            key = (m, tuple(sorted(cyc)))
            if key in seen_rings:
                continue
            seen_rings.add(key)
            rings.append(_score_ring(atoms, m, cyc, cc_adj, hydrogens))

    n_clean = sum(1 for r in rings if r["is_clean"])
    return {
        "n_atoms": n,
        "rings": rings,
        "n_rings": len(rings),
        "n_clean": n_clean,
        "n_decoord": sum(1 for r in rings if "decoordinated" in r["flags"]),
        "n_slipped": sum(1 for r in rings if "slipped" in r["flags"]),
        "n_nonplanar": sum(1 for r in rings if "nonplanar" in r["flags"]),
        "n_cc_irregular": sum(1 for r in rings if "cc_irregular" in r["flags"]),
        "n_ch_broken": sum(1 for r in rings if "ch_broken" in r["flags"]),
        "n_substituent_clash": sum(
            1 for r in rings if "substituent_clash" in r["flags"]),
    }


def _fused_ring_carbons(ring: List[int], cc_adj: Dict[int, set]) -> List[int]:
    """η-ring carbons + carbons of the same fused carbocyclic system.

    BFS outward from the η-ring through C-C bonds, admitting a carbon only if
    it has >=2 carbon neighbours (i.e. it is itself a ring-junction / in-cycle
    carbon, not a dangling substituent chain). This captures the fused arene
    framework (e.g. the central junction carbon of an acenaphthylene ligand)
    whose C-H collision belongs to the coordinated ring system, while excluding
    exocyclic alkyl/aryl substituents (those are covered by check 6). Returns a
    deterministic sorted list.
    """
    ring_set = set(ring)
    fused = set(ring)
    queue = sorted(ring)
    qi = 0
    while qi < len(queue):
        u = queue[qi]
        qi += 1
        for v in sorted(cc_adj.get(u, ())):
            if v in fused:
                continue
            # admit only in-cycle carbons (>=2 carbon neighbours)
            if len(cc_adj.get(v, ())) >= 2:
                fused.add(v)
                queue.append(v)
    return sorted(fused)


def _score_ring(atoms: List[Atom], m: int, ring: List[int],
                cc_adj: Dict[int, set], hydrogens: List[int]) -> Dict:
    m_atom = atoms[m]
    ring_set = set(ring)
    ring_pts = [(atoms[c][1], atoms[c][2], atoms[c][3]) for c in ring]

    # 1) slip parameter
    mc = [_dist(m_atom, atoms[c]) for c in ring]
    mc_min = min(mc)
    mc_max = max(mc)
    slip = mc_max / mc_min if mc_min > 1e-6 else float("inf")

    # 2) centroid distance
    cx = sum(p[0] for p in ring_pts) / len(ring_pts)
    cy = sum(p[1] for p in ring_pts) / len(ring_pts)
    cz = sum(p[2] for p in ring_pts) / len(ring_pts)
    centroid_dist = math.sqrt(
        (m_atom[1] - cx) ** 2 + (m_atom[2] - cy) ** 2 + (m_atom[3] - cz) ** 2)

    # 3) planarity (RMS OOP)
    planarity_oop = _best_fit_plane_rms(ring_pts) if len(ring_pts) >= 3 else 0.0

    # 4) ring C-C uniformity (only consecutive ring bonds)
    cc_bonds: List[float] = []
    k = len(ring)
    for i in range(k):
        a = ring[i]
        b = ring[(i + 1) % k]
        if b in cc_adj.get(a, ()):
            cc_bonds.append(_dist(atoms[a], atoms[b]))
    if cc_bonds:
        mean_cc = sum(cc_bonds) / len(cc_bonds)
        cc_std = math.sqrt(
            sum((x - mean_cc) ** 2 for x in cc_bonds) / len(cc_bonds))
    else:
        cc_std = 0.0

    # 5) ring C-H integrity.
    # The coordinated π-face can be ONE ring of a fused polycyclic ligand
    # (e.g. an acenaphthylene/fluoranthene-type arene). A C-H collision on a
    # carbon FUSED to the η-ring is still a failure of that ring framework. So
    # the C-H integrity set = the η-ring carbons PLUS the carbons of the same
    # fused carbocyclic system (the C-C-bonded connected component reachable
    # from the ring through carbons that are themselves part of a cycle). For
    # each such carbon, the nearest H within an attachment window is its C-H;
    # a collision (<0.90 Å) is detected even below the attachment window since
    # a squashed H sits absurdly close to its parent carbon.
    frame_set = _fused_ring_carbons(ring, cc_adj)
    n_ch_broken = 0
    ch_min_seen = None
    ch_max_seen = None
    for c in frame_set:
        best_h = None
        best_d = None
        for h in hydrogens:
            d = _dist(atoms[c], atoms[h])
            if best_d is None or d < best_d:
                best_d = d
                best_h = h
        if best_h is None or best_d is None:
            continue
        # Only this carbon's H: nearest, and not closer to a different frame
        # carbon (unless it is a collision, which we always want to flag).
        is_collision = best_d < CH_MIN
        if not is_collision and best_d > CH_PARENT_MAX:
            continue  # no H attached to this carbon
        if not is_collision:
            closer_other = any(
                _dist(atoms[best_h], atoms[oc]) < best_d
                for oc in frame_set if oc != c)
            if closer_other:
                continue
        ch_min_seen = best_d if ch_min_seen is None else min(ch_min_seen, best_d)
        ch_max_seen = best_d if ch_max_seen is None else max(ch_max_seen, best_d)
        if best_d < CH_MIN or best_d > CH_MAX:
            n_ch_broken += 1

    # 6) exocyclic substituent clash.
    # CALIBRATION FIX (2026-06-11): the original loop fired on 24/49 real CCDC
    # crystals because it counted ATOMS THAT ARE ONE OR TWO BONDS AWAY from the
    # substituent atom as "clashes". Two failure modes were observed on real,
    # correct structures:
    #   (1) the substituent's own attached hydrogen, a real C-H at ~1.0 Å
    #       (0.75*vdW(C,H)=2.18 Å, so it always registered), and
    #   (2) a 1,3 (geminal) carbon two bonds away, a real non-bonded C···C at
    #       ~2.42 Å set by the ~120°/1.40 Å aromatic framework. With
    #       0.75*vdW(C,C)=2.55 Å, every such geminal pair registered.
    # Neither is a steric clash. A genuine clash is a close contact between
    # atoms that are NOT covalently connected (1-2) and NOT geminal (1-3, i.e.
    # sharing a common bonded neighbour). We therefore build the covalent
    # neighbour sets of the substituent atom `other` and exclude any partner `t`
    # that is bonded to `other` or shares a bonded neighbour with it. What
    # remains — a non-bonded, non-geminal atom pushed inside CLASH_VDW_FRAC*vdW
    # — is a real fragment-overrun collision.
    n_substituent_clash = 0
    BOND_MAX = 1.95            # heavy-heavy covalent bond ceiling (Å)
    # Lower bond floor for neighbour detection: a multiple bond (C=O 1.20 Å,
    # C≡O / C≡N / C≡C 1.13-1.20 Å) is shorter than the ring-C-C floor (1.20 Å),
    # so it must be admitted as a covalent bond when deciding 1-2 / 1-3
    # exclusions — otherwise a real terminal carbonyl / cyano / acetylide on a
    # ring substituent reads as a "clash" against the substituent carbon.
    BOND_MIN = 1.05

    def _bonded(p: int, q: int) -> bool:
        sp, sq = atoms[p][0], atoms[q][0]
        dpq = _dist(atoms[p], atoms[q])
        if sp == "H" or sq == "H":
            # 2026-08-12: THE SAME GAP AS BELOW, ONLY FOR HYDROGEN.  The flat
            # 1.30 A ceiling recognises only C-H (1.09).  A P-H (1.35-1.44), Si-H (1.48),
            # S-H (1.34) or B-H (1.19-1.35) lies above it -> the partner does not count as
            # bonded -> the atom's OWN bond is counted as a substituent_clash.
            # Found on a real reference crystal: a phosphine P...H at 1.349 A was reported
            # as a collision -- that IS the P atom's own P-H bond (swarm K4, 2026-08-12).
            # Fix as in the heavy-atom branch below: the same function, the same existing
            # constant _RCOV_TOL=1.15, NO new number.  C-H stays untouched because
            # _cov_bond_max("C","H") = 1.15*(0.76+0.31) = 1.23 < CH_PARENT_MAX = 1.30.
            # MEASURED: substituent_clash 1/1500 -> 0/1500 crystals, ch_broken stays 0,
            # zero new findings -> zero cost.
            return dpq <= max(CH_PARENT_MAX, _cov_bond_max(sp, sq))
        # heavy-heavy: the flat 1.95 A ceiling only recognises 2nd-period (C/N/O) bonds; a real heavy
        # main-group bond ON a ring substituent (Si-P, Si-Si, Se-Se, P-P, Ge-C at 1.95-2.34 A) needs the
        # covalent-radius ceiling, else the bonded partner is mis-scored as a clash (hapto FP audit).
        return BOND_MIN <= dpq <= max(BOND_MAX, _cov_bond_max(sp, sq))

    for c in ring:
        for j, other in enumerate(atoms):
            if j == c or j == m or other[0] == "H":
                continue
            if j in ring_set:
                continue
            d_sub = _dist(atoms[c], other)
            # is `other` a substituent first-atom bonded to ring carbon c?
            if not (RING_CC_MIN <= d_sub <= 1.95):
                continue
            # covalent neighbours of the substituent atom (1-2 partners), so any
            # 1-3 partner (sharing one of these) can be excluded as geminal.
            nbrs = {t for t in range(len(atoms))
                    if t != j and _bonded(j, t)}
            for t in range(len(atoms)):
                if t == j or t == c:
                    continue
                if t in ring_set:
                    continue
                # A metal near a ligand atom is COORDINATION, not a clash. Metal
                # vdW radii are large (~2.0-2.4 Å), so a normal M-C / M-N
                # coordination bond at 2.2-2.3 Å otherwise reads as a collision
                # (0.75*vdW(C,Ru)=2.8 Å). Skip all metals as clash partners; this
                # check is for substituent-vs-other-LIGAND overruns only.
                if atoms[t][0] in _CLASH_SKIP_ELEMS:
                    continue
                if t in nbrs:
                    continue  # 1-2 bonded to the substituent atom
                # geminal (1-3): t shares a bonded neighbour with `other`.
                if any(_bonded(t, nb) for nb in nbrs):
                    continue
                dt = _dist(other, atoms[t])
                vdw_sum = _vdw(other[0]) + _vdw(atoms[t][0])
                if dt < CLASH_VDW_FRAC * vdw_sum:
                    n_substituent_clash += 1
                    break

    flags: List[str] = []
    if slip > SLIP_MAX:
        flags.append("slipped")
    # 'decoordinated' means the WHOLE ring floated off the metal.  A ring still bonded to the metal
    # through its closest carbon (an asymmetric eta3-allyl / eta1-slipped ring: a Pd crystal with mc_min
    # 2.06, another at 1.93, a Rh crystal at 2.19) is COORDINATED, not decoordinated — its large centroid
    # distance just reflects the slip, which the `slipped` flag already covers.  Require the ring
    # to be genuinely detached (closest M-C beyond ~1.3x the ideal M-C bond) as well.
    _mc_bond = 1.30 * (_HAP_COVR.get(m_atom[0], 1.45) + 0.76)
    if centroid_dist > _centroid_max(m_atom[0]) and mc_min > _mc_bond:
        flags.append("decoordinated")
    if planarity_oop > PLANARITY_MAX:
        flags.append("nonplanar")
    if cc_std > CC_STD_MAX:
        flags.append("cc_irregular")
    if n_ch_broken > 0:
        flags.append("ch_broken")
    if n_substituent_clash > 0:
        flags.append("substituent_clash")

    return {
        "metal_sym": m_atom[0],
        "metal_idx": m,
        "ring_idxs": sorted(ring),
        "ring_size": len(ring),
        "slip": round(slip, 3) if math.isfinite(slip) else None,
        "centroid_dist": round(centroid_dist, 3),
        "planarity_oop": round(planarity_oop, 4),
        "cc_std": round(cc_std, 4),
        "mc_min": round(mc_min, 3),
        "mc_max": round(mc_max, 3),
        "ch_min": round(ch_min_seen, 3) if ch_min_seen is not None else None,
        "ch_max": round(ch_max_seen, 3) if ch_max_seen is not None else None,
        "n_ch_broken": n_ch_broken,
        "n_substituent_clash": n_substituent_clash,
        "flags": flags,
        "is_clean": len(flags) == 0,
    }


def scan_archive(archive_dir: Path, sample: int, seed: int,
                 output_path: Optional[Path]) -> Dict:
    files = sorted(archive_dir.glob("*.xyz"))
    files = [f for f in files if f.stat().st_size > 0]
    n_total_files = len(files)
    if sample and sample < n_total_files:
        rng = random.Random(seed)
        files = sorted(rng.sample(files, sample))

    if output_path is None:
        output_path = archive_dir.parent / f"{archive_dir.name}_haptoint.jsonl"
    output_path.parent.mkdir(parents=True, exist_ok=True)

    n_malformed = 0
    n_frames = 0
    n_rings = 0
    n_clean = 0
    n_decoord = 0
    n_slipped = 0
    n_nonplanar = 0
    n_cc_irregular = 0
    n_ch_broken = 0
    n_substituent_clash = 0
    n_files_with_ring = 0
    per_file: List[Tuple[str, int, int]] = []  # (name, n_rings, n_flagged)

    with output_path.open("w") as out:
        for f in files:
            file_rings = 0
            file_flagged = 0
            frame_idx = -1
            for header, atoms in parse_multiframe_xyz(f):
                frame_idx += 1
                n_frames += 1
                try:
                    res = analyze_frame(atoms)
                except Exception:
                    n_malformed += 1
                    continue
                for r in res["rings"]:
                    n_rings += 1
                    file_rings += 1
                    if r["is_clean"]:
                        n_clean += 1
                    else:
                        file_flagged += 1
                    if "decoordinated" in r["flags"]:
                        n_decoord += 1
                    if "slipped" in r["flags"]:
                        n_slipped += 1
                    if "nonplanar" in r["flags"]:
                        n_nonplanar += 1
                    if "cc_irregular" in r["flags"]:
                        n_cc_irregular += 1
                    if "ch_broken" in r["flags"]:
                        n_ch_broken += 1
                    if "substituent_clash" in r["flags"]:
                        n_substituent_clash += 1
                    out.write(json.dumps({
                        "file": f.name,
                        "header": header,
                        "frame": frame_idx,
                        "metal_sym": r["metal_sym"],
                        "ring_size": r["ring_size"],
                        "slip": r["slip"],
                        "centroid_dist": r["centroid_dist"],
                        "planarity_oop": r["planarity_oop"],
                        "cc_std": r["cc_std"],
                        "n_ch_broken": r["n_ch_broken"],
                        "n_substituent_clash": r["n_substituent_clash"],
                        "flags": r["flags"],
                        "is_clean": r["is_clean"],
                    }) + "\n")
            if file_rings:
                n_files_with_ring += 1
                per_file.append((f.name, file_rings, file_flagged))

    per_file.sort(key=lambda t: (t[2], t[1]), reverse=True)
    summary = {
        "archive": str(archive_dir),
        "n_files_scanned": len(files),
        "n_files_total": n_total_files,
        "sample_used": sample if sample and sample < n_total_files else 0,
        "n_frames": n_frames,
        "n_malformed_frames": n_malformed,
        "n_files_with_ring": n_files_with_ring,
        "hapto_int_n_rings": n_rings,
        "hapto_int_n_clean": n_clean,
        "hapto_int_pct_clean": round(100.0 * n_clean / max(1, n_rings), 2),
        "hapto_int_n_decoord": n_decoord,
        "hapto_int_n_slipped": n_slipped,
        "hapto_int_n_nonplanar": n_nonplanar,
        "hapto_int_n_cc_irregular": n_cc_irregular,
        "hapto_int_n_ch_broken": n_ch_broken,
        "hapto_int_n_substituent_clash": n_substituent_clash,
        "top_offenders": per_file[:10],
        "jsonl_path": str(output_path),
    }
    return summary


def main() -> int:
    ap = argparse.ArgumentParser(description="η^n-ring (Cp/arene) integrity detector")
    ap.add_argument("archives", nargs="+",
                    help="One or more archive directories of built .xyz files")
    ap.add_argument("--sample", type=int, default=0,
                    help="Random sample N files per archive (0 = all)")
    ap.add_argument("--seed", type=int, default=0, help="RNG seed for sampling")
    ap.add_argument("--output", type=str, default="",
                    help="JSONL output path (only valid for single-archive runs).")
    ap.add_argument("--quiet", action="store_true",
                    help="Suppress the per-archive human table (JSON summary still printed).")
    args = ap.parse_args()

    if args.output and len(args.archives) > 1:
        print("ERROR: --output only valid with a single archive", file=sys.stderr)
        return 2

    rows: List[Dict] = []
    for arc in args.archives:
        path = Path(arc)
        if not path.is_dir():
            print(f"WARN: {arc} is not a directory, skipping", file=sys.stderr)
            continue
        out_p = Path(args.output) if args.output else None
        rows.append(scan_archive(path, args.sample, args.seed, out_p))

    if not args.quiet:
        print()
        print(f"{'archive':<55} {'files':>7} {'rings':>7} {'%clean':>8} "
              f"{'decoord':>8} {'slip':>6} {'nonpl':>6} {'cc_irr':>7} "
              f"{'ch_brk':>7} {'sub_cl':>7}")
        for r in rows:
            print(f"{Path(r['archive']).name:<55} {r['n_files_scanned']:>7} "
                  f"{r['hapto_int_n_rings']:>7} {r['hapto_int_pct_clean']:>7.2f}% "
                  f"{r['hapto_int_n_decoord']:>8} {r['hapto_int_n_slipped']:>6} "
                  f"{r['hapto_int_n_nonplanar']:>6} {r['hapto_int_n_cc_irregular']:>7} "
                  f"{r['hapto_int_n_ch_broken']:>7} {r['hapto_int_n_substituent_clash']:>7}")
        print()
        for r in rows:
            if r["top_offenders"]:
                print(f"=== {Path(r['archive']).name} top offenders (flagged,total rings) ===")
                for name, nr, nf in r["top_offenders"]:
                    print(f"  {name:<60} flagged={nf:>3} of {nr:>3} rings")
        print()

    # Machine-readable JSON summary (one object per archive) to stdout.
    print(json.dumps(rows if len(rows) != 1 else rows[0]))
    return 0


if __name__ == "__main__":
    sys.exit(main())
