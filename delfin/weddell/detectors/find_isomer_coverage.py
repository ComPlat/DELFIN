#!/usr/bin/env python3
"""find_isomer_coverage.py — HONEST 3D-realized stereoisomer coverage detector.

DELFIN enumerates the complete set of coordination stereoisomers for a metal
complex and emits one 3D frame per isomer in a multi-frame XYZ.  The EXISTING
completeness metrics (``find_polya_completeness.py`` ``completeness_ratio =
n_frames / N_theory``; ``find_isomer_coverage_named.py`` label coverage) trust
the enumeration / the per-frame label string.  They therefore report "complete"
even when the 3D CONSTRUCTION collapses two distinct stereoisomers onto the same
geometry (duplicate frames) or silently skips valid ones.

This detector measures the TRUTH: of the theoretically-expected coordination
stereoisomers, which are ACTUALLY realized in 3D as distinct geometries.

Method (per complex, XYZ-only, no SMILES required)
---------------------------------------------------
1.  Derive the coordination spec from the structure (frame 0):
      * metal  = first atom (or first metal element)
      * donors = nearest heavy atoms inside an element-wise M-D cutoff,
                 capped at the modal CN across frames
      * chelate grouping = donors in the same connected non-metal bond
                 component are arms of one chelate (denticity = #donors in
                 the component); asym flag set when the arms' elements differ
      * geometry = best-fit ideal polyhedron for that CN (cshm / Kabsch),
                 chosen consistently across all frames (the modal best-fit)
2.  THEORETICAL set: build ``ligand_specs`` from the spec and call DELFIN's own
    ``enumerate_chelate_configs(geometry, ligand_specs)``.  Each config maps
    vertex_index -> (ligand_instance, arm).  Reduce each config to a canonical
    STEREO-FINGERPRINT by placing it on the ideal polyhedron vertices
    (``polyhedra.ref_vectors``) — see ``fingerprint`` below.  This gives the
    set of EXPECTED fingerprints (n_expected, with multiplicity tracked).
3.  REALIZED set: for each emitted frame, place the actual donor positions,
    map them onto the ideal vertices via determinant-corrected Kabsch
    best-permutation (no reflection), and compute the SAME fingerprint.
    Collect the distinct realized fingerprints.
4.  Compare: n_expected, n_realized_distinct, n_missing (= expected - realized,
    with identities), n_duplicate_labels (= n_frames - n_realized_distinct),
    coverage = n_realized / n_expected.  Also n_extra_realized (realized not in
    the expected set — would indicate the enumerator under-counts).

The stereo-fingerprint
----------------------
fingerprint = the canonical coordination-isomer key = the MINIMUM, over the
polyhedron's PROPER rotation group, of the pair

  * element-sequence-by-permuted-vertex  (which donor element sits where), and
  * chelate-edge-set                      (which vertex pairs are linked into one
                                           bidentate ring, as permuted-vertex
                                           pairs).

Two placements share this key iff they are the SAME coordination stereoisomer.
Because the group is the PROPER rotation group (no reflections), the key already
separates enantiomers (Delta/Lambda) — a cis-bis-chelate's two mirror images get
distinct chelate-edge sets that the proper group cannot interconvert.  This was
verified to reproduce the exact textbook stereoisomer counts (octahedral
MABCDEF = 30, MA2B2C2 = 6, square-planar MA2B2 = 2) and the 8-expected /
5-realized / 3-missing ground truth of one reference build.  The IDENTICAL
function is applied to theoretical configs (placed on the
ideal polyhedron vertices) and to each realized frame (donor positions mapped
onto the ideal vertices by a determinant-corrected Kabsch best-permutation,
which forbids reflection and so preserves handedness), making the expected and
realized fingerprint SETS directly comparable.  No trans-pair assumption, no
hard-coded octahedron: the key is built generically from the rotation group +
chelate connectivity, valid for every geometry (CN3..CN9).

Universality / robustness
--------------------------
* Geometry is selected generically from the rotation group + ideal vertices —
  no hard-coded octahedron.  CN3..CN9 covered (whatever DELFIN's polyhedra /
  rotation groups provide).
* All-monodentate (non-chelate) and single-expected-isomer complexes handled.
* hapto / pi systems (carbon donors forming a contiguous ring bonded to the
  metal) are flagged and skipped (status="hapto_skip") rather than crashing.
* Deterministic: no RNG; PYTHONHASHSEED=0 recommended for byte-identical maps.

CCDC licence: the per-complex JSONL carries filenames (reference ids) and
DERIVED numbers only — no raw crystal coordinates.  Keep the JSONL in a private
location, never commit it to a public repo.

CLI
---
    python find_isomer_coverage.py <archive_dir> [--output OUT.jsonl]
        [--summary OUT_summary.json] [--procs N] [--sample N] [--limit N]
        [--validate FILE.xyz [--expect EXPECTED/REALIZED/MISSING]]
"""
from __future__ import annotations

import argparse
import itertools
import json
import math
import multiprocessing as mp
import os
import sys
from collections import Counter, defaultdict
from pathlib import Path
from typing import Dict, List, Optional, Tuple

import numpy as np

# --- DELFIN imports (read-only use of the generator) --------------------- #
# MOVE-READY (private eye): prefer the copies VENDORED alongside the eye so the coordination-
# isomer coverage axis is self-contained (both are pure group-theory / polyhedron geometry,
# license-clean).  Fall back to a delfin checkout (env DELFIN_DIR) for parity.  No hard-coded path.
_DELFIN_DIR = os.environ.get("DELFIN_DIR")
if _DELFIN_DIR and _DELFIN_DIR not in sys.path:
    sys.path.insert(0, _DELFIN_DIR)
try:
    from delfin.weddell.detectors._polya_isomer_count import enumerate_chelate_configs, _GROUPS, count_isomers  # vendored in weddell
    from delfin.weddell.detectors import _polyhedra as PLY  # vendored in weddell
except Exception:
    from delfin.manta.polya_isomer_count import (  # noqa: E402
        enumerate_chelate_configs,
        _GROUPS,
        count_isomers,
    )
    from delfin.fffree import polyhedra as PLY  # noqa: E402

SCRIPTS_DIR = Path(__file__).resolve().parent
from delfin.weddell.detectors.find_triangle_h import parse_multiframe_xyz  # noqa: E402

try:
    from delfin.weddell.detectors.find_topology_loss import class_of, load_pool, label_from_filename
except Exception:  # pragma: no cover
    def class_of(filename, smi=""):
        return "unknown"

    def load_pool(pool_files):
        return {}

    def label_from_filename(fname):
        return fname[:-4] if fname.endswith(".xyz") else fname


# ----------------------------------------------------------------------- #
# Constants: metal set, donor cutoffs, geometry maps
# ----------------------------------------------------------------------- #
METALS = set("Sc Ti V Cr Mn Fe Co Ni Cu Zn "
             "Y Zr Nb Mo Tc Ru Rh Pd Ag Cd "
             "Hf Ta W Re Os Ir Pt Au Hg "
             "La Ce Pr Nd Pm Sm Eu Gd Tb Dy Ho Er Tm Yb Lu".split())
DONOR_CUT = {"N": 2.40, "O": 2.30, "P": 2.70, "S": 2.70, "C": 2.55,
             "Cl": 2.80, "Br": 2.95, "I": 3.10, "F": 2.20, "Se": 2.90,
             "As": 2.90,
             # 2026-07-07: donor elements that were MISSING (fell to the 2.30 default, too tight)
             # -> the metal read 0-1 donors -> no coverage.  Real M-donor bond lengths:
             "B": 2.55,    # boryl / borane B-M ~2.0-2.5 (one Hg-boryl crystal: Hg-B 2.46)
             "Si": 2.60,   # silyl Si-M ~2.3-2.5
             "Ge": 2.70,   # germyl
             "Sb": 3.00,   # stibine Sb-M (> As)
             "Te": 3.05}   # telluride Te-M (> Se)
BOND_CUT = 1.85

# Cordero (2008) covalent radii (Angstrom).  Two uses, ONE table:
#  (1) ELEMENT-DEPENDENT non-metal bond detection (env DELFIN_EYE_COVALENT_BONDS).  The flat BOND_CUT=1.85
#      is TOO SHORT for bonds to heavier donors (Se-C ~1.95, Te-C, As-C, Sn-C, Sb-C), so the eye silently
#      MISSED those bonds -> a Se-C-C-C-Se chelate ring was read as TWO MONODENTATE Se on the CRYSTAL side
#      (build side saw the chelate) -> the crystal isomer fp mismatched -> ccdc_isomer_realized FALSE
#      NEGATIVE (measured 2026-07-14: a Nb(Cl)4 crystal with a Se-Se chelate, all Se-C = 1.95-1.96 A > 1.85).
#  (2) the M-donor CONTACT cutoff fallback (_donor_cutoff below) for heavy donors ABSENT from DONOR_CUT.
# Element-dependent cut = r_a + r_b + tol is standard chemistry and universal across all donors.  In/Tl/Pb
# added 2026-07-17 so the p-block DONOR set matches the report path (find_isomer_coverage_named._COVR).
_COV_R: Dict[str, float] = {
    "H": 0.31, "B": 0.84, "C": 0.76, "N": 0.71, "O": 0.66, "F": 0.57, "Si": 1.11, "P": 1.07, "S": 1.05,
    "Cl": 1.02, "As": 1.19, "Se": 1.20, "Br": 1.20, "Ge": 1.20, "Sn": 1.39, "Sb": 1.39, "Te": 1.38,
    "I": 1.39, "Bi": 1.48, "Al": 1.21, "Ga": 1.22, "In": 1.42, "Tl": 1.45, "Pb": 1.46,
}
_COV_BOND_TOL = 0.40
_DONOR_FALLBACK_TOL = 0.40   # coordination-bond slack beyond the covalent sum (parity w/ the report path)

# --------------------------------------------------------------------------- #
# 2026-08-27: THE DONOR CUTOFF MISREADS 11.3 % OF THE CRYSTALS
# --------------------------------------------------------------------------- #
# `_find_donors` extends the fixed DONOR_CUT by `r_excess = max(0, COV[M]-1.6)`.
# The comment there calls 1.6 A "a typical first-row TM".  Re-measured
# (denominator: the 60 metals in METALS):
#
#     r_excess == 0  ->  51 of 60 = 85.0 %   the extension is INEFFECTIVE
#     r_excess >  0  ->   9 of 60 = 15.0 %   (Sc Y Zr Nb Ta Hf W La)
#
# 1.6 is not the typical but almost the LARGEST radius of the first row.
# Two consequences, both measured:
#
#  (1) 31 metals are NOT IN PLY.COV at all and silently fall to 1.6.  Of those
#      14 are LANTHANIDES -- exactly the class for which the extension was built
#      according to its own comment ("La-O 2.5-2.6 read as non-bonded").  Only
#      La is in the table; Ce to Lu get NOTHING.
#  (2) Every metal with COV < 1.6 -- i.e. all late transition metals -- gets no
#      extension at all, although its dative bonds can be longer than the table
#      value.  Documented case, a Cd crystal (COV 1.44):
#          Cd-O 2.161 / 2.163   cut 2.30   detected
#          Cd-N 2.163 / 2.164   cut 2.40   detected
#          Cd-N 2.453 / 2.453   cut 2.40   DISCARDED  <- the two amine N
#      => CN(crystal) reads 4, the build has modal 6 -> len(donors) != cn in
#      _realized_fingerprint -> ccdc_isomer_fp uncomputable -> ccdc_isomer_realized: null.
#      Reach over 5732 archives with a crystal: 648 = 11.30 %, of which 304
#      (5.30 %) solely through donors 0 to 0.30 A outside the cutoff.
#
# THE REPAIR is not a new idea but the formula the code already trusts for
# untabled donors in `_donor_cutoff` -- only no longer ONLY there:
#
#     cut = max(DONOR_CUT[d] + r_excess,  COV[M] + COV[d] + TOL)
#
# The CUTOFF is monotone: max(old, new) >= old.  Re-counted over all 464
# pairs (metal x donor): 426 grew, 38 unchanged, 0 SHRANK.
#
# ⛔ HERE IT USED TO SAY "NEVER-WORSE BY CONSTRUCTION ... hence never turns a
#    matched crystal isomer into 'missing'".  REFUTED on 2026-08-30 -- the
#    switch-off arm against the switch-on arm, 5732 systems, BOTH arms from the
#    same 6000-system archive (140 990 frames per arm, the build is identical):
#
#        ccdc_isomer_lost 16     true -> null 22     true -> false 7
#
#    The proof shows that the CUTOFF is monotone.  It does NOT show that the
#    VERDICT is monotone: the fingerprint compares `len(donors)` against `cn`
#    (_realized_fingerprint), and that EQUALITY breaks on growing just as on
#    shrinking.  The fix heals `CN(crystal) < CN(build)` and thereby creates the
#    opposite direction.  Monotonicity of an intermediate quantity is no proof
#    about the final verdict.
#
# ✅ WHAT THE MEASUREMENT SHOWS NEVERTHELESS -- the lever is good, just not landable:
#        became computable      139  (null->true 109, null->false 30)
#        became uncomputable     46  (false->null 24, true->null 22)   net +93
#        hits                   111 gained : 29 lost                   3.8 : 1
#    `ccdc_isomer_lost` is NETTED (in the loop's gate, <= gained) and passes
#    with 16 : ~111.  It is blocked at `good_regressions=27`: a wider cutoff
#    reads a higher CN, that raises the isomer THEORY (one system 14->66, another
#    1->14), and `manifold_gate` contains `2*n_missing_iso`.  Larger theory at
#    the SAME manifold = a higher gate.
#
# ⛔ AND THE GUARD MUST NOT OPEN IT.  `LOOP_GATE_GOODREG_FRAME_GUARD=1`
#    excuses all 27 and makes `never_worse_ok` true.  That would be wrong: the
#    guard assumes that a moved denominator distorts the verdict.  Here the build
#    is IDENTICAL and the new theory is the CORRECT one -- the newly missing
#    isomers are really missing.  The next step is to BUILD the manifold on the
#    corrected CN, not to defuse the gate.
#
# ⚠️ WHAT THIS DOES NOT SECURE: whether the larger cutoff also collects WRONG
#    donors.  Monotonicity protects the isomer verdict, not the chemistry.  The
#    largest increases (+0.50 A) hit Si/Ge on early transition metals.
#    Hence env-gated, default 0 = byte-identical, and the evidence belongs
#    in a --revalidate/--compare, not in an --ab (it is an eye switch!).
#
# ⚠️ NOT CHANGED ALONG: find_chelate_planarity.py keeps a THIRD, separate
#    DONOR_CUT table with a flat 2.30 default.  That is a DIFFERENT axis with
#    a different reach -- bundling would make the verdict unattributable.
_DONOR_CUT_COVALENT = os.environ.get("DELFIN_EYE_DONOR_CUT_COVALENT", "0") == "1"

# ⛔ TWO DONORS STAY EXCLUDED, and for a MECHANICAL reason, not out of caution:
#      C  -- every backbone atom of a chelate ring is a C.  DONOR_CUT["C"] at
#            2.55 is already the loosest value of the table; the covalent sum
#            on a lanthanide would be 2.07+0.76+0.40 = 3.23 A and would suck in
#            half the ring.  The backbone demotion in _find_donors catches that
#            partly, but not on the report path.
#      H  -- on the report path H IS in DONOR_CUT with 1.85 (hydride).  The
#            covalent sum there would be 2.7 to 2.8 A -- with that EVERY H near
#            a metal would become a donor.  That is not an improvement, that is
#            an explosion of the CN.
#    Both are exactly the elements for which "contact" does not mean "bond".
_KEIN_KOVALENT_WACHSTUM = frozenset({"C", "H"})    # "no covalent growth" for these donors

# Cordero (2008) for the 31 metals MISSING from PLY.COV.  Without them the
# candidate cutoff stays ineffective for exactly these elements, because
# `PLY.COV.get(metal_sym)` returns None and the function falls to the legacy value.
_COV_M_EXTRA: Dict[str, float] = {
    "Li": 1.28, "Na": 1.66, "K": 2.03, "Rb": 2.20, "Cs": 2.44,
    "Mg": 1.41, "Ca": 1.76, "Sr": 1.95, "Ba": 2.15,
    "Al": 1.21, "Ga": 1.22, "In": 1.42, "Tl": 1.45, "Sn": 1.39,
    "Pb": 1.46, "Bi": 1.48, "Tc": 1.47,
    "Ce": 2.04, "Pr": 2.03, "Nd": 2.01, "Pm": 1.99, "Sm": 1.98,
    "Eu": 1.98, "Gd": 1.96, "Tb": 1.94, "Dy": 1.92, "Ho": 1.92,
    "Er": 1.89, "Tm": 1.90, "Yb": 1.87, "Lu": 1.87,
}


def _donor_cutoff(metal_sym: str, donor_sym: str, r_excess: float) -> float:
    """Distance cutoff for an M-donor contact.  Tuned DONOR_CUT wins (byte-identical LEGACY behaviour,
    incl. the +r_excess large-metal extension, for every tabled light AND hand-added heavy donor);
    otherwise a metal-aware Cordero covalent-radius sum so donors ABSENT from the table (Sn/In/Tl/Pb/Bi/
    Ga/Al, and any future element) are still detected instead of silently dropped by the flat 2.30
    default.  This is the SAME honesty fix already landed in the REPORT path (find_isomer_coverage_named.
    _donor_cutoff): without it a heavy tetrel/pnictogen/triel donor reads as non-bonded -> the metal's CN
    is under-counted -> the crystal's realistic polyhedron is mis-flagged 'missing' -> a FALSE
    ccdc_isomer_lost on the GATE.  PURELY ADDITIVE / never-worse: tabled donors are unchanged, and for the
    untabled heavy donors the covalent sum is ALWAYS > the old 2.30 (+r_excess) default, so donor
    detection can only GROW -- it never removes a donor, hence never turns a matched crystal-isomer into
    'missing'.  Numerically identical to the report path wherever PLY.COV holds the metal (both are
    Cordero)."""
    rm = PLY.COV.get(metal_sym)
    if rm is None and _DONOR_CUT_COVALENT:
        rm = _COV_M_EXTRA.get(metal_sym)                     # the 31 metals without a PLY.COV entry
    rd = _COV_R.get(donor_sym)
    kovalent = (rm + rd + _DONOR_FALLBACK_TOL) if (rm is not None and rd is not None) else None

    fixed = DONOR_CUT.get(donor_sym)
    if fixed is not None:
        tabelle = fixed + r_excess                           # EXACT legacy behaviour (byte-identical)
        if (_DONOR_CUT_COVALENT and kovalent is not None
                and donor_sym not in _KEIN_KOVALENT_WACHSTUM):
            # the LARGER of the two wins.  max(old, new) >= old, so the cutoff
            # can only grow -> never one donor fewer -> never a matched crystal
            # isomer turned to 'missing'.  Measured over all 464 pairs
            # (metal x donor): 426 grew, 38 equal, 0 shrank.
            return max(tabelle, kovalent)
        return tabelle
    if kovalent is not None:
        return kovalent                                      # universal heavy-donor fallback (Cordero)
    return 2.30 + r_excess                                   # last resort: exotic element (legacy default)

# geometry_key (rotation-group key) -> ref_vectors shape name
_GEOM_KEY_TO_SHAPE = {
    "linear": "L-2 linear",                          # 2026-07-07: was MISSING -> CN2 (d10 Cu/Ag/Au/Hg
                                                     # linear, 12% of builds) got no_geometry_for_cn.
    "trigonal_planar": "SP-3 trigonal planar",
    "tshape": "T-3 T-shape",
    "trigonal_pyramidal": "TPY-3 trigonal pyramidal",  # 2026-07-07: was MISSING (CN3 pyramidal isomer)
    "octahedron": "OC-6 octahedron",
    "square_planar": "SP-4 square planar",
    "tetrahedron": "T-4 tetrahedron",
    "trigonal_bipyramid": "TBP-5 trigonal bipyramid",
    "square_pyramid": "SPY-5 square pyramid",
    "trigonal_prism": "TPR-6 trigonal prism",
    "pentagonal_bipyramid": "PB-7 pentagonal bipyramid",
    "square_antiprism": "SQAP-8 square antiprism",
    "tricapped_trigonal_prism": "TTP-9 tricapped trigonal prism",
}

# CN -> list of geometry_keys (candidates to best-fit among)
CN_TO_GEOM_KEYS: Dict[int, List[str]] = defaultdict(list)
for _gk, (_grp, _n) in _GROUPS.items():
    CN_TO_GEOM_KEYS[_n].append(_gk)

# Pre-cache ideal vertex arrays + trans-partner maps per geometry_key.
_GEOM_REF: Dict[str, np.ndarray] = {}
for _gk, _shape in _GEOM_KEY_TO_SHAPE.items():
    try:
        _GEOM_REF[_gk] = PLY.ref_vectors(_shape)
    except Exception:
        pass


# ----------------------------------------------------------------------- #
# Geometry helpers
# ----------------------------------------------------------------------- #
def _dist(a, b) -> float:
    return math.sqrt((a[1] - b[1]) ** 2 + (a[2] - b[2]) ** 2
                     + (a[3] - b[3]) ** 2)


# Above this CN the exhaustive n! permutation search is replaced by a Hungarian
# + iterative-Kabsch refinement from several random initial orientations
# (deterministic seed).  n!=5040 at CN7 is fine; CN8=40320 / CN9=362880 are not.
_EXHAUSTIVE_PERM_CN_MAX = 7

# --- Residual gate (blindspot fix 2026-06-14) ---------------------------- #
# A realized frame's fingerprint is computed by force-mapping its donor
# directions onto the chosen ideal polyhedron vertices via determinant-corrected
# Kabsch (best permutation).  Kabsch ALWAYS returns a mapping, even for a
# destroyed donor cloud — so a badly-distorted frame (collapsed/scattered/
# decoordinated donors) is silently counted as "realizing" whatever isomer its
# permutation happened to land on, inflating coverage_pct / n_realized_distinct.
#
# The gate rejects a frame from the realized set when its PER-DONOR residual to
# the assigned ideal vertices exceeds a physical ceiling.  `_kabsch_best_perm`
# returns the SUM of squared deviations of the UNIT donor vectors from the unit
# ideal vertices; dividing by the donor count gives the per-donor mean squared
# chord deviation s, which maps to a per-donor angular deviation theta by
#   s = 2*(1 - cos theta)   ->   theta = arccos(1 - s/2).
#
# Calibration (one archive of 302 complexes / 2131 realized frames, the same
# negative-control set the other honest-metric passes used): the per-donor s
# distribution of GENUINELY realized polyhedra is p50=0.019 (~11 deg),
# p95=0.355 (~35 deg), p99=0.549 (~43.5 deg), p99.5=0.580 (~44.8 deg),
# max=0.807.  A per-donor angular deviation of 45 deg (s = 2*(1-cos45) = 0.586)
# is the ceiling of the real-realization population: 99.5% of true realizations
# sit below it, and at >45 deg per donor the cloud no longer recognizably
# realizes that polyhedron (a donor is closer to a neighbouring vertex than to
# its assigned one).  The floor is therefore a PHYSICAL angular bound, not a
# tuned cutoff: it is the half-way angle between two octahedral cis vertices
# (90 deg), i.e. the point past which the optimal vertex assignment is no longer
# unambiguous.
_RESID_FLOOR_ANGLE_DEG = 45.0
_RESID_FLOOR_PER_DONOR = 2.0 * (1.0 - math.cos(math.radians(_RESID_FLOOR_ANGLE_DEG)))  # 0.5858


def _kabsch_resid_for_perm(P: np.ndarray, Qp: np.ndarray) -> float:
    H = P.T @ Qp
    U, _, Vt = np.linalg.svd(H)
    d = np.sign(np.linalg.det(Vt.T @ U.T))
    R = Vt.T @ np.diag([1.0, 1.0, d]) @ U.T
    return float(((P @ R.T - Qp) ** 2).sum())


def _rotation_invariant_poly_starts(P: np.ndarray, Q: np.ndarray) -> List[np.ndarray]:
    """Start rotations (P @ R.T ~ Q) for the high-CN vertex search that move WITH the donor cloud
    (WEDDELL2 K1c).  The historical starts (identity + 7 seeded random rotations) sit in the lab
    frame, so a rigidly moved copy of the same complex could settle in another vertex assignment
    -- another coordination-isomer fingerprint for identical geometry.  Here: FIRST the anchor
    starts that put donor 0 and the donor most perpendicular to it (smallest |cos|, lower index on a
    tie) onto every ordered pair of distinct ideal vertices, in fixed (a, b) order; THEN the 4
    principal-axis starts (csd_rmsd_best_isomer._principal_axis_starts, axes about the metal).  The
    anchors come first because a near-regular polyhedron has a near-isotropic scatter matrix whose
    principal axes are not stably defined, while an anchor start moves exactly with the cloud; the
    search keeps the earliest start among residuals tied within _POLY_START_TIE_TOL.  No random
    numbers; the order of the starts is fixed."""
    from delfin.weddell.detectors.csd_rmsd_best_isomer import _principal_axis_starts

    def _orthonormal_frame_from_pair(u, w):
        e1 = u / np.linalg.norm(u)
        w2 = w - (w @ e1) * e1
        nw = np.linalg.norm(w2)
        if nw < 1e-8:
            return None
        e2 = w2 / nw
        return np.column_stack([e1, e2, np.cross(e1, e2)])

    principal = list(_principal_axis_starts(np.asarray(Q, float), np.asarray(P, float)))
    starts: List[np.ndarray] = []
    n = len(P)
    if n < 2:
        return principal or [np.eye(3)]
    u0 = P[0] / max(np.linalg.norm(P[0]), 1e-12)
    cosv = [abs(float(u0 @ (P[k] / max(np.linalg.norm(P[k]), 1e-12)))) if k else 2.0 for k in range(n)]
    j = min(range(1, n), key=lambda k: (round(cosv[k], 9), k))
    Fp = _orthonormal_frame_from_pair(P[0], P[j])
    if Fp is not None:
        for a in range(len(Q)):
            for b in range(len(Q)):
                if a == b:
                    continue
                Fq = _orthonormal_frame_from_pair(Q[a], Q[b])
                if Fq is not None:
                    starts.append(Fq @ Fp.T)
    starts.extend(principal)
    return starts or [np.eye(3)]


# WEDDELL2 K1c: residuals within this of the smallest one are a tie, won by the earliest start.  The
# xyz files carry 6 decimals, so equivalent vertex assignments of one cloud differ by ~1e-7 in the
# residual; a strict "<" would let that rounding noise pick the assignment.
_POLY_START_TIE_TOL = 1e-6


def _vertex_tie_set(cands) -> List[Tuple[float, Tuple[int, ...]]]:
    """WEDDELL2 K1c3: the (resid, perm) candidates within _POLY_START_TIE_TOL of the smallest residual, in
    candidate order, each permutation once."""
    if not cands:
        return []
    r_min = min(r for r, _p in cands)
    out, seen = [], set()
    for r, p in cands:
        if r <= r_min + _POLY_START_TIE_TOL and p not in seen:
            seen.add(p)
            out.append((r, p))
    return out


def _canonical_key_over_ties(ties, key_of_perm):
    """WEDDELL2 K1c3: over the tied vertex assignments, the canonically smallest fingerprint key (the Python tuple
    order the keys are already minimised in over the rotation group); equal keys -> smaller residual, then the
    earlier assignment.  Keys that are None do not count.  Returns (key, resid) or None."""
    best = None
    for r, p in ties:
        k = key_of_perm(p)
        if k is None:
            continue
        if best is None or k < best[0] or (k == best[0] and r < best[1]):
            best = (k, r)
    return best


def _tie_canonical_on() -> bool:
    return os.environ.get("WEDDELL2_POLY_INVARIANT_STARTS", "0").strip() == "1"


def _kabsch_best_perm(P: np.ndarray, Q: np.ndarray, return_ties: bool = False):
    """Best vertex permutation aligning donor units P onto ideal vertices Q by
    a PROPER rotation (no reflection).  Returns (perm, resid) where
    ``perm[i]`` = ideal-vertex index that donor i occupies.  Exhaustive over
    permutations for CN<=7; for CN>=8 uses deterministic Hungarian + iterative
    Kabsch refinement (the n! search is intractable there and high-CN donor
    clouds are rare).  With return_ties (WEDDELL2 K1c3) returns (perm, resid, ties), ties = every candidate
    assignment within _POLY_START_TIE_TOL of the smallest residual (_vertex_tie_set)."""
    n = len(Q)
    if n <= _EXHAUSTIVE_PERM_CN_MAX:
        best_resid = float("inf")
        best_perm: Tuple[int, ...] = tuple(range(n))
        cands = [] if return_ties else None
        for perm in itertools.permutations(range(n)):
            resid = _kabsch_resid_for_perm(P, Q[list(perm)])
            if cands is not None:
                cands.append((resid, perm))
            if resid < best_resid:
                best_resid = resid
                best_perm = perm
        if return_ties:
            return best_perm, best_resid, _vertex_tie_set(cands)
        return best_perm, best_resid
    # High-CN: co-refine rotation + Hungarian assignment from several seeds.
    try:
        from scipy.optimize import linear_sum_assignment
    except Exception:
        # Fallback: identity-ish greedy (rare path).
        _r = _kabsch_resid_for_perm(P, Q)
        return (tuple(range(n)), _r, [(_r, tuple(range(n)))]) if return_ties else (tuple(range(n)), _r)
    invariant =os.environ.get("WEDDELL2_POLY_INVARIANT_STARTS", "0").strip() == "1"
    if invariant:
        starts = _rotation_invariant_poly_starts(P, Q)       # WEDDELL2 K1c
    else:                                                  # historical: identity + 7 seeded random (lab frame)
        rng = np.random.default_rng(0)
        starts = []
        for trial in range(8):
            if trial == 0:
                R0 = np.eye(3)
            else:
                A = rng.standard_normal((3, 3))
                U, _, Vt = np.linalg.svd(A)
                R0 = U @ Vt
                if np.linalg.det(R0) < 0:
                    R0[:, 0] *= -1
            starts.append(R0)
    best_resid = float("inf")
    best_perm = tuple(range(n))
    per_start: List[Tuple[float, Tuple[int, ...]]] = []
    for R0 in starts:
        Pr = P @ R0.T
        perm = tuple(range(n))
        for _ in range(6):
            cost = ((Pr[:, None, :] - Q[None, :, :]) ** 2).sum(axis=2)
            row, col = linear_sum_assignment(cost)
            perm = tuple(int(c) for c in col)  # donor row -> vertex col
            Qp = Q[list(perm)]
            H = P.T @ Qp
            U, _, Vt = np.linalg.svd(H)
            d = np.sign(np.linalg.det(Vt.T @ U.T))
            R = Vt.T @ np.diag([1.0, 1.0, d]) @ U.T
            Pr = P @ R.T
        resid = _kabsch_resid_for_perm(P, Q[list(perm)])
        per_start.append((resid, perm))
        if resid < best_resid:
            best_resid = resid
            best_perm = perm
    if invariant and per_start:
        # every start has run; the earliest start within the tie tolerance of the smallest residual wins
        r_min = min(r for r, _p in per_start)
        best_resid, best_perm = next((r, p) for r, p in per_start if r <= r_min + _POLY_START_TIE_TOL)
    if return_ties:
        return best_perm, best_resid, _vertex_tie_set(per_start)
    return best_perm, best_resid


def _cshm_resid(P: np.ndarray, Q: np.ndarray) -> float:
    """Min squared deviation of donor units P vs ideal vertices Q over all
    permutations and a proper rotation (used only to RANK candidate geoms)."""
    _, resid = _kabsch_best_perm(P, Q)
    return resid


# ----------------------------------------------------------------------- #
# Stereo-fingerprint (shared by theoretical and realized placement)
# ----------------------------------------------------------------------- #


def _achiral_key(elem: List[str], chel_partner: List[Optional[int]],
                 group) -> tuple:
    """Geometry-agnostic achiral connectivity signature: the minimum, over the
    polyhedron's PROPER rotation group, of (element-sequence-by-permuted-vertex,
    chelate-edge-set-as-permuted-vertex-pairs).  This captures the full
    cis/trans/fac/mer/sandwich pattern by element AND which donors are
    chelate-ring-linked, for every geometry (octahedron, TBP, SPY, tetrahedron,
    high-CN, ...) — no hard-coded trans-pair concept.  Two placements share this
    key iff they are the same coordination isomer up to proper rotation
    (ignoring handedness, which the chirality sign adds back)."""
    n = len(elem)
    edges = [(v, chel_partner[v]) for v in range(n)
             if chel_partner[v] is not None and v < chel_partner[v]]
    best = None
    for g in group:
        lab = tuple(e for _, e in sorted((g[v], elem[v] or "?")
                                         for v in range(n)))
        ge = frozenset(frozenset((g[a], g[b])) for a, b in edges)
        ge_key = tuple(sorted(tuple(sorted(e)) for e in ge))
        key = (lab, ge_key)
        if best is None or key < best:
            best = key
    return best


def _fingerprint(elem_by_vertex: List[str],
                 chel_partner: List[Optional[int]],
                 group, vecs: np.ndarray) -> tuple:
    """The shared stereo-fingerprint = the rotation-group canonical key
    (element sequence ordered by permuted vertex + chelate-edge set as
    permuted-vertex pairs), minimised over the polyhedron's PROPER rotation
    group.  Because the group is proper (no reflections), this key already
    distinguishes enantiomers (Delta/Lambda) — verified to reproduce the exact
    textbook stereoisomer counts (octahedral MABCDEF=30, MA2B2C2=6, and the
    8/5/3 ground truth of one reference build).  Identical formula for theoretical (ideal
    vertex) and realized (donor-position-mapped-to-ideal) placements, so the
    two are directly comparable.  ``vecs`` is accepted for signature symmetry
    (a handedness annotation is computed separately for human-readable names).
    """
    return _achiral_key(elem_by_vertex, chel_partner, group)


def _fp_to_named(fp: tuple) -> str:
    """Human-readable name for a fingerprint: element sequence + chelate edges."""
    if fp and fp[0] == _OKEY_TAG:          # chelate-aware orbit key (DELFIN_EYE_THEORY_CHELATE_CHIRAL)
        return _okey_named(fp)
    lab, edges = fp
    elem_seq = "".join(lab)
    if edges:
        edge_str = "chel" + "+".join("-".join(str(v) for v in e) for e in edges)
    else:
        edge_str = "mono"
    return f"[{elem_seq}|{edge_str}]"


# ----------------------------------------------------------------------- #
# Structure -> coordination spec  (from frame 0)
# ----------------------------------------------------------------------- #
def _find_metal(atoms: List[tuple]) -> Optional[int]:
    if atoms and atoms[0][0] in METALS:
        return 0
    for i, a in enumerate(atoms):
        if a[0] in METALS:
            return i
    return None


def _find_donors(atoms: List[tuple], mi: int,
                 cn_cap: Optional[int] = None) -> List[int]:
    m = atoms[mi]
    # METAL-AWARE cutoff (2026-07-07): DONOR_CUT is a fixed per-donor table calibrated for a
    # typical first-row TM (~1.6 A radius).  A LARGE metal (lanthanide/actinide La 2.07, heavy
    # p-block) has M-L bonds ~0.4-0.7 A longer, so the fixed cut under-detects donors (La-O 2.5-2.6
    # read as non-bonded -> cn=0 -> 'no_geometry').  Extend the cut by the metal's excess radius
    # over the reference.  Byte-identical for normal TMs (excess=0); only large metals reach further.
    try:
        _r_excess = max(0.0, PLY.COV.get(m[0], 1.6) - 1.6)
    except Exception:
        _r_excess = 0.0
    cand = []
    for i, a in enumerate(atoms):
        if i == mi or a[0] == "H" or a[0] in METALS:
            continue
        cut = _donor_cutoff(m[0], a[0], _r_excess)
        d = _dist(m, a)
        if d < cut:
            cand.append((i, d))
    cand.sort(key=lambda t: t[1])

    # Demote backbone carbons: a carbon "donor" that is covalently bonded (in
    # the non-metal graph) to ANOTHER, closer metal-coordinated donor is a
    # chelate-ring backbone atom picked up by the generous C cutoff, not a real
    # sigma/pi donor.  (Universal: keeps isolated C donors and contiguous
    # hapto carbon faces, drops only second-shell backbone C.)  We only apply
    # this to carbon, whose cutoff is the loosest.
    cand_idx = [i for i, _ in cand]
    cand_set = set(cand_idx)
    dist_of = {i: d for i, d in cand}
    nb = _nonmetal_graph(atoms)
    kept = []
    for i, d in cand:
        if atoms[i][0] == "C":
            # bonded to a closer non-carbon donor in the candidate set?
            backbone = any(
                (j in cand_set) and (dist_of[j] < d) and (atoms[j][0] != "C")
                for j in nb.get(i, ()))
            if backbone:
                continue
        kept.append((i, d))
    cand = kept
    if cn_cap is not None and len(cand) > cn_cap:
        cand = cand[:cn_cap]
    return [i for i, _ in cand]


def _nonmetal_graph(atoms: List[tuple]) -> Dict[int, set]:
    _cov = os.environ.get("DELFIN_EYE_COVALENT_BONDS", "0") == "1"
    nb: Dict[int, set] = defaultdict(set)
    idx = [i for i, a in enumerate(atoms) if a[0] not in METALS]
    for ii in range(len(idx)):
        i = idx[ii]
        for jj in range(ii + 1, len(idx)):
            j = idx[jj]
            d = _dist(atoms[i], atoms[j])
            si, sj = atoms[i][0], atoms[j][0]
            if si == "H" or sj == "H":
                cut = 1.30
            elif _cov:
                # ELEMENT-DEPENDENT: covalent-radii sum + tolerance -> catches Se-C/Te-C/As-C/etc. bonds
                # the flat 1.85 A cutoff missed (chelate rings through heavy donors read as monodentate).
                cut = _COV_R.get(si, 0.85) + _COV_R.get(sj, 0.85) + _COV_BOND_TOL
            else:
                if d >= BOND_CUT:           # flat legacy path -- byte-identical when the flag is OFF
                    continue
                cut = BOND_CUT
            if d < cut:
                nb[i].add(j)
                nb[j].add(i)
    return nb


def _chelate_groups(donors: List[int], nb: Dict[int, set]) -> List[List[int]]:
    """Group donors by connected non-metal component."""
    dset = set(donors)
    seen: set = set()
    groups: List[List[int]] = []
    for d in donors:
        if d in seen:
            continue
        stack = [d]
        loc = {d}
        compd = []
        while stack:
            c = stack.pop()
            if c in dset:
                compd.append(c)
            for x in nb.get(c, ()):
                if x not in loc:
                    loc.add(x)
                    stack.append(x)
        for c in compd:
            seen.add(c)
        groups.append(sorted(compd))
    return groups


def _donor_env_types(atoms: List[tuple], donors: List[int],
                     nb: Dict[int, set], rounds: int = 2) -> Dict[int, str]:
    """Conformer-invariant donor labels via Weisfeiler-Lehman refinement of each donor atom's local
    non-metal-graph environment.  Two donors of the SAME element in DIFFERENT chemical environments
    (pyridine-N bonded to aromatic C vs nitroso-N bonded to O) get DIFFERENT labels; symmetry-
    equivalent donors keep the SAME label.  The bond graph is a conformer INVARIANT, so this never
    over-splits conformers the way MolBar's distance-inferred barcode does (24-vs-2).  Returns
    {donor_index: "<elem><rank>"} -- the shared alphabet used by BOTH the theoretical enumeration and
    the realized fingerprint, so distinct coordination isomers that differ only in WHICH like-element
    donor sits where are separated (User 2026-07-13: "the N's still have to be distinguished";
    verified on a five-N-donor system: frame0 != frame1 by MolBar config).  rounds = WL radius: 0 == bare element
    (coverage's over-merge), infinity ~= MolBar's over-split; ~2 is the sweet spot."""
    lab: Dict[int, str] = {i: atoms[i][0] for i in range(len(atoms))
                           if atoms[i][0] not in METALS}
    for _ in range(max(0, int(rounds))):
        nxt: Dict[int, str] = {}
        for i in lab:
            nbrs = sorted(lab[j] for j in nb.get(i, ()) if j in lab)
            nxt[i] = lab[i] + "|" + ",".join(nbrs)
        codes = {s: str(k) for k, s in enumerate(sorted(set(nxt.values())))}
        lab = {i: codes[nxt[i]] for i in nxt}
    # donor type = element + canonical rank of the WL class.  Rank per element over ALL non-metal
    # atoms (not just the spec-frame donors) and return a label for EVERY non-metal atom, so a donor
    # detected at a slightly different atom index in some frame still resolves to the SAME type --
    # otherwise it falls back to the bare element and breaks the theory/realized alphabet match.
    by_elem: Dict[str, set] = defaultdict(set)
    for i in lab:
        by_elem[atoms[i][0]].add(lab[i])
    rank: Dict[tuple, int] = {}
    for e, classes in by_elem.items():
        for r, c in enumerate(sorted(classes)):
            rank[(e, c)] = r
    return {i: f"{atoms[i][0]}{rank[(atoms[i][0], lab[i])]}" for i in lab}


def _is_hapto(donors: List[int], groups: List[List[int]],
              atoms: List[tuple]) -> bool:
    """Flag pi/hapto: a single ligand component contributes >=3 donors that are
    all carbon and mutually bonded (a contiguous bonded carbon set), i.e. an
    eta-n arene/Cp face rather than discrete sigma donors."""
    nb = _nonmetal_graph(atoms)
    for g in groups:
        carbons = [d for d in g if atoms[d][0] == "C"]
        if len(carbons) >= 3:
            # mutually contiguous carbons (each bonded to >=1 other donor C)?
            inner = 0
            cset = set(carbons)
            for c in carbons:
                if nb.get(c, set()) & cset:
                    inner += 1
            if inner >= 3:
                return True
    return False


# ----------------------------------------------------------------------- #
# Per-complex analysis
# ----------------------------------------------------------------------- #
def _arm_adjacency(donors: List[int], nb: Dict[int, set]) -> set:
    """Backbone topology of ONE multidentate ligand: donor atoms (i,j) are 'arm-adjacent' iff they are
    connected in the non-metal graph WITHOUT passing through another donor of the same ligand.  Returns
    a set of frozenset({atom_i, atom_j}).  A linear polydentate gives a PATH, a macrocycle a CYCLE, a
    tripodal ligand a STAR -- the graph that must be embedded onto CIS (adjacent) polyhedron vertices,
    because a chelate ring's consecutive arms are joined by a short backbone and cannot span trans."""
    from collections import deque
    dset = set(donors)
    adj: set = set()
    for di in donors:
        seen = {di}
        dq = deque([di])
        while dq:
            c = dq.popleft()
            for x in nb.get(c, ()):
                if x in seen:
                    continue
                if x in dset:                       # reached another donor: adjacent, do NOT traverse it
                    if x != di:
                        adj.add(frozenset((di, x)))
                    continue
                seen.add(x)
                dq.append(x)
    return adj


def _build_ligand_specs(groups: List[List[int]],
                        atoms: List[tuple],
                        donor_label: Optional[Dict[int, str]] = None,
                        nb: Optional[Dict[int, set]] = None,
                        fold_nb: Optional[Dict[int, set]] = None) -> Tuple[list, dict]:
    """ligand_specs for enumerate_chelate_configs + an elem map.

    Returns (ligand_specs, ligand_arm_elem) where ligand_arm_elem[(li,arm)] = donor LABEL (bare element
    by default, or the WL donor-type when donor_label is given).  When `nb` (the bond graph) is given,
    each multidentate spec also carries `arm_adj` = the ligand's backbone topology as arm-INDEX pairs,
    so enumerate_chelate_configs can embed it onto cis vertices instead of over-enumerating all subsets
    (route A, User 2026-07-13: multidentate ligands constrain the possible isomers)."""
    _lab = (lambda d: donor_label.get(d, atoms[d][0])) if donor_label \
        else (lambda d: atoms[d][0])
    # FOLD MARKER (DELFIN_EYE_THEORY_FOLD; fold_nb is None -> byte-identical).  A donor that is a
    # coordination-created stereocentre gets a trailing '*', which _theoretical_fingerprints then
    # expands into BOTH folds.  It is a separate parameter from `nb` on purpose: `nb` also switches
    # on the arm_adj cis-constraint, so reusing it would silently change the enumeration on a
    # completely different axis.
    # ALWAYS group-15-scoped, with no escape hatch: predicting a fold the construction refuses
    # to build on chemical grounds would only inflate the denominator with isomers that cannot
    # exist -- "all of them, forced" (User 2026-08-01), the opposite of realistic completeness.
    _fold = ((lambda d: "*" if _stereo_kind(atoms, d, fold_nb, _STEREO_G15) else "")
             if fold_nb is not None else (lambda d: ""))
    ligand_specs = []
    ligand_arm_elem: Dict[tuple, str] = {}
    # sort groups deterministically (by size desc, label string) for stable ligand-instance indexing
    sorted_groups = sorted(
        groups, key=lambda g: (-len(g), "".join(sorted(_lab(d) for d in g))))
    for li, g in enumerate(sorted_groups):
        dent = len(g)
        # canonical arm order over the ACTUAL donor atoms (label, then atom index) so arm indices map
        # to specific atoms -- required for arm_adj to be consistent with ligand_arm_elem.
        arm_atoms = sorted(g, key=lambda d: (_lab(d), d))
        arm_labels = [_lab(d) + _fold(d) for d in arm_atoms]
        for a, e in enumerate(arm_labels):
            ligand_arm_elem[(li, a)] = e
        spec = {"type": "".join(sorted(arm_labels)), "denticity": dent,
                "asym": (dent >= 2 and len(set(arm_labels)) > 1)}
        if dent >= 3 and nb is not None:
            _pos = {d: a for a, d in enumerate(arm_atoms)}
            spec["arm_adj"] = sorted(tuple(sorted((_pos[d1], _pos[d2])))
                                     for e in _arm_adjacency(g, nb) for d1, d2 in [tuple(e)])
        ligand_specs.append(spec)
    return ligand_specs, ligand_arm_elem


_FOLD_CAP = 6          # 2^6 = 64 fold combinations per config; beyond that we bail out LOUDLY


def _theoretical_fingerprints(geom_key: str, ligand_specs: list,
                              ligand_arm_elem: dict,
                              stats: Optional[dict] = None) -> Tuple[List[tuple], dict]:
    """Enumerate theoretical configs and reduce each to a fingerprint.

    Returns (fingerprints_list, multiplicity) where fingerprints_list has one
    entry per theoretical config (may contain duplicates if two distinct
    configs share a fingerprint — which itself indicates an enumerator/
    fingerprint mismatch we surface as a diagnostic)."""
    V = _GEOM_REF[geom_key]
    group, n = _GROUPS[geom_key]
    all_mono = all(s["denticity"] == 1 for s in ligand_specs)

    fps: List[tuple] = []

    def _emit_fold_fps(elem, chel_partner):
        """One config -> one fingerprint, or 2^k of them if it carries fold markers.

        THE POINT OF THE WHOLE AXIS.  A donor that only becomes a stereocentre through
        coordination has two folds, and both are genuine, isolable stereoisomers -- the metal
        bond consumes the lone pair, so the centre cannot invert.  The enumeration inherited
        exactly ONE fold from the spec frame, so nature's fold fell outside the theory set
        whenever it was the other one: measured 0/83 in_expected on systems carrying such a
        centre, which realise nature's isomer in 52 % of cases against 90 % everywhere else.
        Marked vertices are expanded over BOTH signs BEFORE canonicalisation, so the rotation
        group still quotients equivalent assignments away."""
        idx = [i for i, e in enumerate(elem) if e and e.endswith("*")]
        if not idx:
            fps.append(_fingerprint(elem, chel_partner, group, V))
            return
        if len(idx) > _FOLD_CAP:
            # NO SILENT CAP: fall back to the unmarked fingerprint and record it, so a system
            # with many stereocentres reads as 'not enumerated' rather than 'complete'.
            if stats is not None:
                stats["fold_capped"] = stats.get("fold_capped", 0) + 1
                stats["fold_centres"] = len(idx)
            fps.append(_fingerprint([e[:-1] if e and e.endswith("*") else e for e in elem],
                                    chel_partner, group, V))
            return
        if stats is not None:
            stats["fold_centres"] = max(stats.get("fold_centres", 0), len(idx))
        for signs in itertools.product("+-", repeat=len(idx)):
            e2 = list(elem)
            for j, i in enumerate(idx):
                e2[i] = elem[i][:-1] + signs[j]
            fps.append(_fingerprint(e2, chel_partner, group, V))
    if all_mono:
        # All-monodentate: enumerate distinct vertex colorings directly via the
        # rotation group (no cis-edge machinery -> works for geometries the
        # chelate enumerator can't build cis-edges for, e.g. trigonal_planar,
        # tshape, trigonal_prism).
        labels = [s["type"] for s in ligand_specs]
        seen_orbits: set = set()
        for perm_labels in set(itertools.permutations(labels)):
            orbit = min(tuple(perm_labels[g[i]] for i in range(n))
                        for g in group)
            if orbit in seen_orbits:
                continue
            seen_orbits.add(orbit)
            elem = list(orbit)
            chel_partner: List[Optional[int]] = [None] * n
            _emit_fold_fps(elem, chel_partner)
    else:
        configs = enumerate_chelate_configs(geom_key, ligand_specs)
        for cfg in configs:
            elem = [None] * n
            chel_partner = [None] * n
            by_lig: Dict[int, List[int]] = defaultdict(list)
            for v, (li, arm) in cfg.items():
                elem[v] = ligand_arm_elem.get((li, arm), "?")
                by_lig[li].append(v)
            for li, vs in by_lig.items():
                if len(vs) == 2:  # bidentate -> chelate ring
                    chel_partner[vs[0]] = vs[1]
                    chel_partner[vs[1]] = vs[0]
            _emit_fold_fps(elem, chel_partner)
    return fps, Counter(fps)


# CONFIGURATIONALLY STABLE stereocentre elements -- the group-15 pnictogens.  Coordination
# donates their lone pair to the metal, which LOCKS the pyramidal configuration; an
# uncoordinated secondary amine inverts freely, the metal-bound one does not.  Oxygen and the
# chalcogens invert essentially barrierlessly, and a coordinated C-H is not this axis at all.
#
# NOT a guess and NOT this file's finding: the CONSTRUCTION side measured it on 2026-07-14 and
# restricted itself accordingly (delfin/manta/_stereocenter_enum.py, _STEREO_DONOR_ELEMENTS)
# after including O/C drove an [OOOO] and a [CC] system from ccdc_isomer_realized true to
# FALSE.  The EYE was never brought in line: _nh_sign is element-free, so on 38 of the 83
# systems that carry a sign it demands a fold the chemistry says does not exist and the builder
# deliberately refuses to make.  Two instruments, never held against each other.
#
# Deliberately duplicated rather than imported: weddell must not depend on delfin (the eye has
# to be able to judge a build it did not make).  Keep the two lists in step by hand.
_STEREO_G15 = frozenset({"N", "P", "As", "Sb", "Bi"})


def _stereo_kind(atoms: List[tuple], d: int, nb: Dict[int, set], elems=None):
    """IS this donor a coordination-created stereocentre, and of which kind?  GRAPH ONLY.

    The precondition of _nh_sign, split out because its two callers need different halves:
    _nh_sign needs COORDINATES to read which fold a built frame realised, while the THEORETICAL
    enumeration must know only THAT the centre exists, so it can enumerate BOTH folds.  Sharing
    one predicate is not tidiness -- if the two sides disagreed about what a stereocentre is,
    a realised fingerprint could never match a theoretical one, which is exactly the failure
    measured 2026-08-01: 83 of 883 systems (9.3 %) carry such a centre, the theory set carried
    NONE of them (0/83 ccdc_isomer_in_expected), and they realise nature's isomer in 52 % of
    cases against 90 % everywhere else.

    ⚠️ KNOWN LAXITY, deliberately preserved: the X-H branch does not require the heavy
    substituents to be distinguishable, so a donor with one H and two IDENTICAL heavies is
    called chiral although both folds are the same structure.  Tightening it would change
    _nh_sign's output and therefore the ccdc_isomer floor -- a separate, gated A/B.  Kept
    identical here so theory and realisation stay commensurable; its cost shows up as a
    spuriously doubled denominator and is measurable as such.

    `elems` restricts the centre to a set of donor elements (see _STEREO_G15); None keeps the
    element-free legacy behaviour so _nh_sign stays byte-identical by default.

    Returns ("H", hs, heavy, None) | ("R", hs, heavy, keyed3) | None.
    """
    if elems is not None and atoms[d][0] not in elems:
        return None
    nbrs = list(nb.get(d, ()))
    hs = [x for x in nbrs if atoms[x][0] == "H"]
    heavy = [x for x in nbrs if atoms[x][0] != "H"]
    if len(hs) == 1 and len(heavy) >= 1:
        return ("H", hs, heavy, None)
    if len(hs) == 0 and len(heavy) == 3:
        def _key(x):
            return (atoms[x][0], tuple(sorted(atoms[y][0] for y in nb.get(x, ()))))
        if len({_key(x) for x in heavy}) == 3:
            return ("R", hs, heavy, sorted(heavy, key=_key))
    return None


def _nh_sign(atoms: List[tuple], mi: int, d: int, nb: Dict[int, set]) -> str:
    """Chirality sign of a coordination-created STEREOCENTRE (UNIVERSAL: X-H AND X-R, element-free): a
    donor with exactly 3 DISTINGUISHABLE non-metal substituents + the metal = a tetrahedral R/S centre
    that only exists once coordinated (secondary amine N-H, but ALSO tertiary N/P with 3 different R
    groups, etc.).  Returns '+'/'-'/'' via the scalar triple product of the metal + the two highest-
    priority substituents (orientation-invariant under proper rotation).  ''=not a stereocentre (two
    substituents indistinguishable -> no chirality).  This is the distinct stereoisomer axis the
    coordination fingerprint alone is blind to (User 2026-07-13: universal, X-H and X-R)."""
    try:
        # DELFIN_EYE_STEREO_G15=1 restricts the sign to configurationally stable centres, the
        # same scope the builder settled on (see _STEREO_G15).  Default OFF -> byte-identical;
        # it moves the ccdc_isomer floor, so it earns its own A/B.  Measured motivation: of 83
        # systems carrying a sign, 38 carry it on O/C/B, where flipping is not a stereoisomer.
        kind = _stereo_kind(atoms, d, nb,
                            _STEREO_G15 if os.environ.get("DELFIN_EYE_STEREO_G15", "0") == "1"
                            else None)
        if kind is None:
            return ""
        hs, heavy = kind[1], kind[2]
        D = np.array(atoms[d][1:4], float); M = np.array(atoms[mi][1:4], float)
        if kind[0] == "H":
            # X-H stereocentre: the single H is the natural anchor -> which side it points vs (M,
            # backbone).  Robust regardless of backbone symmetry (the fold is defined by the H).
            H = np.array(atoms[hs[0]][1:4], float)
            B = np.mean([np.array(atoms[b][1:4], float) for b in heavy], axis=0)
            s = float(np.dot(M - D, np.cross(H - D, B - D)))
            return "+" if s > 1e-6 else ("-" if s < -1e-6 else "")
        # X-R stereocentre (no H): the 3 heavy substituents are DISTINGUISHABLE (checked in
        # _stereo_kind), i.e. a tertiary amine / P with three different R groups.
        keyed = kind[3]
        v0 = np.array(atoms[keyed[0]][1:4], float) - D
        v1 = np.array(atoms[keyed[1]][1:4], float) - D
        s = float(np.dot(M - D, np.cross(v0, v1)))
        return "+" if s > 1e-6 else ("-" if s < -1e-6 else "")
    except Exception:
        return ""


def _realized_fingerprint(atoms: List[tuple], mi: int, donors: List[int],
                          groups: List[List[int]], geom_key: str,
                          donor_label: Optional[Dict[int, str]] = None,
                          nb: Optional[Dict[int, set]] = None
                          ) -> Tuple[Optional[tuple], float]:
    """Fingerprint for one realized frame.  Returns (fp, resid).  Vertex labels are the bare donor
    element by default, or the WL donor-type when donor_label is given (SAME alphabet as the theory
    side).  The fingerprint is conformer-INVARIANT: two conformers of one isomer -> same fp; the
    resid returned here is the per-frame polyhedron-quality (deviation from the ideal vertices)."""
    V = _GEOM_REF[geom_key]
    group, n = _GROUPS[geom_key]
    if len(donors) != n:
        return None, float("inf")
    m = atoms[mi]
    dxyz = np.array([(atoms[i][1], atoms[i][2], atoms[i][3]) for i in donors])
    du = dxyz - np.array([m[1], m[2], m[3]])
    norms = np.linalg.norm(du, axis=1, keepdims=True)
    norms[norms < 1e-9] = 1.0
    du = du / norms

    def _k1c3_fp_of_vertex_perm(perm):
        # perm[i] = ideal vertex occupied by donor i
        vert_of_donor = {donors[i]: perm[i] for i in range(n)}
        elem: List[Optional[str]] = [None] * n
        chel_partner: List[Optional[int]] = [None] * n
        _nh_on = nb is not None and os.environ.get("DELFIN_EYE_NH_STEREO", "0") == "1"
        for d, vv in vert_of_donor.items():
            _lab = (donor_label.get(d, atoms[d][0]) if donor_label else atoms[d][0])
            if _nh_on:                                # append the N-H stereocentre sign (up/down fold)
                _lab = _lab + _nh_sign(atoms, mi, d, nb)
            elem[vv] = _lab
        for g in groups:
            gd = [d for d in g if d in vert_of_donor]
            if len(gd) == 2:
                a, b = vert_of_donor[gd[0]], vert_of_donor[gd[1]]
                chel_partner[a] = b
                chel_partner[b] = a
        return _fingerprint(elem, chel_partner, group, V)

    if _tie_canonical_on():                       # WEDDELL2 K1c3: canonically smallest fp over the tied assignments
        _p0, _r0, _ties = _kabsch_best_perm(du, V, return_ties=True)
        _best = _canonical_key_over_ties(_ties, _k1c3_fp_of_vertex_perm)
        return _best if _best is not None else (_k1c3_fp_of_vertex_perm(_p0), _r0)
    perm, resid = _kabsch_best_perm(du, V)
    return _k1c3_fp_of_vertex_perm(perm), resid


def _frame_geometry(atoms: List[tuple], mi: int, donors: List[int], cn: int) -> Optional[str]:
    """The frame's OWN polyhedron (2026-09-19, DELFIN_EYE_FRAME_OWN_POLYHEDRON): best CShM fit
    over the CN candidates from the frame's donor cloud -- the same rule as _crystal_geometry, with
    the donors already known.  A TPR-6 prism force-mapped onto the octahedron sits 24 degrees per
    donor from the ideal vertices (resid 0.18), far inside the 45-degree floor, so it "realised"
    octahedral isomers it never was (one crystal: the only frame carrying the crystal's cis
    fingerprint was a prism).  A frame realises an isomer only in its own polyhedron.  None when
    undecidable."""
    cands = [gk for gk in CN_TO_GEOM_KEYS.get(cn, [])
             if gk in _GEOM_REF and len(_GEOM_REF[gk]) == cn]
    if len(donors) != cn or not cands:
        return None
    if len(cands) == 1:
        return cands[0]
    m = atoms[mi]
    du = np.array([(atoms[i][1] - m[1], atoms[i][2] - m[2], atoms[i][3] - m[3]) for i in donors])
    norms = np.linalg.norm(du, axis=1, keepdims=True)
    norms[norms < 1e-9] = 1.0
    du = du / norms
    best, best_r = None, float("inf")
    for gk in cands:
        r = _cshm_resid(du, _GEOM_REF[gk])
        if r < best_r:
            best, best_r = gk, r
    return best


def _pick_geometry(frames: list, mi_per_frame: list, donors_per_frame: list,
                   cn: int, valid_mask=None) -> Optional[str]:
    """Choose the geometry_key that best fits the realized donor clouds
    (modal best-fit across frames among CN-matching candidates that have a
    rotation group + ref_vectors).

    🔴 SECOND SITE OF THE SAME DEFECT as in the CN decision (measured
    2026-08-27).  Here too ALL frames vote, including topologically broken ones --
    and `geom_key` enters `_isomer_fp_of_frame(atoms, geom_key, cn, ...)`,
    i.e. the fingerprint of the CRYSTAL.  So the polyhedron reading of the
    crystal also hangs on the build.

    EVIDENCE, a 10 000-system comparison run, both arms, same crystal:
        one system    poly_ccdc  "L-2 linear"        ->  null
        another       poly_ccdc  null                ->  "OC-6 octahedron"
    Both have a UNIFORM donor count across all frames -- so their fingerprint
    does NOT drift through the CN decision, but here.

    `valid_mask` (True/False per frame) lets only valid frames vote.
    ⚠️ FAIL-SAFE: if no valid frame votes, all frames count again -- so the
    switch can never produce a `None` where a polyhedron stood before.
    Off as long as `DELFIN_EYE_GEOM_VOTE_VALID_ONLY != 1`.
    ⚠️ Systems with only ONE candidate polyhedron leave the function earlier --
    by construction they are not affected by this switch, which bounds its
    reach from above."""
    cands = [gk for gk in CN_TO_GEOM_KEYS.get(cn, [])
             if gk in _GEOM_REF and len(_GEOM_REF[gk]) == cn]
    if not cands:
        return None
    if len(cands) == 1:
        return cands[0]
    _gate = (os.environ.get("DELFIN_EYE_GEOM_VOTE_VALID_ONLY") == "1"
             and valid_mask is not None)
    if _gate and not any(valid_mask):
        _gate = False                      # no valid frame -> the old path
    votes: Counter = Counter()
    resid_sum: Counter = Counter()          # per-candidate SUM of per-frame CShM residuals
    resid_n: Counter = Counter()            # per-candidate frame count (for the mean)
    for _fi, ((_h, atoms), mi, donors) in enumerate(
            zip(frames, mi_per_frame, donors_per_frame)):
        if mi is None or len(donors) != cn:
            continue
        if _gate and not valid_mask[_fi]:
            continue                       # a broken frame does not vote
        m = atoms[mi]
        dxyz = np.array([(atoms[i][1], atoms[i][2], atoms[i][3])
                         for i in donors])
        du = dxyz - np.array([m[1], m[2], m[3]])
        norms = np.linalg.norm(du, axis=1, keepdims=True)
        norms[norms < 1e-9] = 1.0
        du = du / norms
        best_gk = None
        best_r = float("inf")
        for gk in cands:
            r = _cshm_resid(du, _GEOM_REF[gk])
            resid_sum[gk] += r; resid_n[gk] += 1
            if r < best_r:
                best_r = r
                best_gk = gk
        if best_gk is not None:
            votes[best_gk] += 1
    if not votes:
        return cands[0]
    # CN6 -> OCTAHEDRON (2026-07-13, proven defect + CCDC ground truth): a distorted octahedron fits
    # the lower-symmetry trigonal_prism MARGINALLY better by raw CShM (the Bailar-twist continuum), so
    # the modal vote mis-picks TPR for what is chemically an octahedron.  The realized fingerprints are
    # then computed in the WRONG rotation group (TPR order 6 vs Oh 24) while n_expected is octahedral-
    # clamped -> fingerprint-space mismatch: spurious n_extra + inflated n_missing (MEASURED: one
    # system geom TPR n_extra 2; another geom TPR n_extra 1).  Real CN6 coordination isomerism is
    # octahedral, the theory count is ALREADY octahedral-clamped, AND the CCDC crystals are OC-6 (all
    # three measured cases poly_ccdc=OC-6) -- so analysing in octahedral space is the CONSISTENT, ground-truth-
    # matched choice.  A TPR-distorted BUILD then honestly realises few octahedral isomers (high
    # missing) -- that is the poly-mismatch construction defect correctly surfaced on the isomer axis,
    # not hidden by re-basing onto the geometry the defect produced.  Env-gated for a clean pop A/B.
    if cn == 6 and os.environ.get("DELFIN_EYE_CN6_OCT_BIAS", "0") == "1" \
            and "octahedron" in cands:
        return "octahedron"
    return votes.most_common(1)[0][0]


def _read_first_frame(path) -> Optional[List[tuple]]:
    """First frame of an xyz as [(elem, x, y, z), ...] (the CCDC crystal is single-frame)."""
    try:
        L = open(path).read().splitlines()
        n = int(L[0].split()[0])
        atoms = []
        for ln in L[2:2 + n]:
            t = ln.split()
            if len(t) >= 4:
                atoms.append((t[0], float(t[1]), float(t[2]), float(t[3])))
        return atoms or None
    except Exception:
        return None


def _isomer_fp_of_frame(atoms: List[tuple], geom_key: str, cn: int,
                        use_labels: bool) -> Optional[tuple]:
    """Coverage isomer-fingerprint of ONE structure (used for the CCDC ground-truth isomer).  Uses the
    SAME donor-labeling + polyhedron + canonicalization as the build's realized fingerprints, so the
    CCDC fingerprint is directly comparable -- membership in the build's realized set answers the hard
    completeness FLOOR: is the isomer that actually crystallised realised in the build?"""
    mi = _find_metal(atoms)
    if mi is None:
        return None
    donors = _find_donors(atoms, mi, cn_cap=cn)
    if len(donors) != cn:
        return None
    nb = _nonmetal_graph(atoms)
    groups = _chelate_groups(donors, nb)
    dl = _donor_env_types(atoms, donors, nb) if use_labels else None
    try:
        fp, _ = _realized_fingerprint(atoms, mi, donors, groups, geom_key, dl, nb)
        return fp
    except Exception:
        return None


def _frame_content_key(atoms):
    """Translation-invariant, order-invariant, 0.1A-rounded content key for a frame -- IDENTICAL to
    eye.py's per-frame _fkeys (centre, round(1), sort, hash).  Used to match this module's frames to
    eye.py's VALID-frame set (reals<3.0) robustly across the two multiframe parsers (order-agnostic)."""
    try:
        _P = np.array([[a[1], a[2], a[3]] for a in atoms], float)
        _c = _P - _P.mean(axis=0)
        return hash(tuple(sorted(tuple(np.round(_r, 1)) for _r in _c)))
    except Exception:
        return None


def _k13_order_free_spec_map(smiles, smi_sym, smi_edges, frames, perceived, ccdc_xyz=None) -> dict:
    """WEDDELL2 K13 (WEDDELL2_SPEC_ORDER_FREE): SMILES index -> xyz index of the spec frame by a route that does not
    depend on the build's atom order.  (1) The first frame whose perceived graph CONTAINS the SMILES graph (element-
    labelled monomorphism over all nodes: every SMILES bond perceived, extra contacts allowed -- the order-free form of
    the identity test; iso_guard.iso_mapping(mono=True) under its step budget), frame-graph nodes inserted in a
    canonical order (element, perceived degree, distance to the metal to 1e-3 A, index).  (2) No such frame: per frame
    the composed map SMILES -> crystal (graph, find_ml_bond_length) -> build (_atom_correspondence), a bijection onto
    equal elements; the frame with the largest share of perceived SMILES bonds (earlier on a tie) is taken at >= 80 %
    ("crystal_partialNN").  Returns {"mapping", "how", "frame"} or {"error": ...}."""
    import networkx as nx
    from delfin.weddell.detectors import iso_guard as _IG
    n = len(smi_sym)
    g_smi = nx.Graph()
    for s in range(n):
        g_smi.add_node(s, e=smi_sym[s])
    g_smi.add_edges_from(smi_edges)
    perceived_frames = []
    for fi, (_h, atoms) in enumerate(frames):
        heavy, syms, edges = perceived(atoms)
        if len(heavy) != n:
            return {"error": f"heavy_count_{n}_vs_{len(heavy)}"}
        perceived_frames.append((heavy, syms, edges))
        if sorted(syms) != sorted(smi_sym) or len(edges) < len(smi_edges):
            continue
        deg: Dict[int, int] = defaultdict(int)
        for a, b in edges:
            deg[a] += 1
            deg[b] += 1
        mi = _find_metal(atoms)
        mpos = atoms[mi] if mi is not None else None
        rkey = {k: (round(_dist(atoms[heavy[k]], mpos), 3) if mpos is not None else 0.0) for k in range(n)}
        g = nx.Graph()
        for k in sorted(range(n), key=lambda k: (syms[k], deg[k], rkey[k], k)):
            g.add_node(k, e=syms[k])
        g.add_edges_from(sorted(tuple(sorted(e)) for e in edges))
        hit = _IG.iso_mapping(g, g_smi, "e", mono=True)        # frame node -> SMILES index
        if hit is not None and len(hit) == n:
            return {"mapping": {s: heavy[k] for k, s in hit.items()}, "how": "monomorphism", "frame": fi}
    if ccdc_xyz is None:
        return {"error": "no_isomorphic_frame"}
    try:
        import collections as _co
        from pathlib import Path as _P
        from delfin.weddell.detectors import csd_rmsd_best_isomer as _CR
        from delfin.weddell.detectors import find_ml_bond_length as _FML
        from delfin.weddell.detectors.find_csd_vs_delfin_diff import _atom_correspondence as _corr
        f0h = [a[0] for a in frames[0][1] if a[0] != "H"]
        crys = _CR.heavy_only(_CR.extract_metal_fragment(_CR.parse_xyz_single(_P(ccdc_xyz)),
                                                         _co.Counter(f0h)))
        cs, cp = [s for s, _ in crys], np.array([p for _, p in crys], float)
        cmap = (_FML._full_graph_mapping(smiles, cs, cp)
                or _FML._ligand_map_plus_metal(smiles, cs, cp, _FML.ml_bonds_from_smiles(smiles)))
    except Exception:
        return {"error": "no_isomorphic_frame"}
    if not cmap or any(s not in cmap for s in range(n)):
        return {"error": "no_isomorphic_frame"}
    best = (-1.0, None, None)
    for fi, ((_h, atoms), (heavy, syms, edges)) in enumerate(zip(frames, perceived_frames)):
        fh = [(atoms[i][0], np.array([atoms[i][1], atoms[i][2], atoms[i][3]], float)) for i in heavy]
        try:
            c = _corr(crys, fh)
        except Exception:
            c = None
        if not c or not c.get("pairs"):
            continue
        c2b = {int(ci): int(bi) for ci, bi in c["pairs"]}
        comp = {s: c2b.get(int(cmap[s])) for s in range(n)}
        if any(v is None for v in comp.values()) or len(set(comp.values())) != n \
                or any(syms[comp[s]] != smi_sym[s] for s in range(n)):
            continue
        und = set(tuple(sorted(e)) for e in edges)
        frac = sum(1 for p, q in smi_edges if tuple(sorted((comp[p], comp[q]))) in und) / max(1, len(smi_edges))
        if frac > best[0]:
            best = (frac, fi, comp)
    if best[0] >= 0.80:
        frac, fi, comp = best
        heavy = perceived_frames[fi][0]
        return {"mapping": {s: heavy[comp[s]] for s in range(n)}, "how": f"crystal_partial{int(round(100 * frac))}",
                "frame": fi}
    return {"error": "no_isomorphic_frame"}


def _graph_spec_from_smiles(smiles: str, frames: list, ccdc_xyz=None):
    """Donors, CN and the non-metal bond graph of a build, read from its SMILES.

    WHY.  Three majority votes over the BUILT frames -- the CN, the polyhedron and the first
    frame with full CN (the 'spec frame') -- decided what the EXPECTED isomer set and the
    crystal fingerprint are.  One extra frame (a mirror frame in one 6000-system run) tips a
    vote, and the expectation moves although neither the SMILES nor the crystal changed: one
    system went from "[CCCNN|chel3-4]" (theory 3) to "[CNCNCN|mono]" (theory 6), another lost
    its crystal isomer by a different vertex mapping -- the wandering denominator.  The SMILES graph is
    candidate-independent: donors = heavy atoms bonded to the metal, chelate membership =
    connectivity of the metal-free graph, the same in every frame by construction.

    HOW.  The SMILES atoms are mapped onto the build's heavy atoms.  MEASURED 16.09. on 204
    systems: the identity mapping (RDKit order = xyz order) holds for 139; the assembler writes
    the metal first and regroups the ligands for the rest (homoleptic halides Br Zn Br Br Br ->
    Zn Br Br Br Br; both PEt3 before both SePh in one system; halides last in two others).  So the
    mapping is a GRAPH ISOMORPHISM (element-labelled, VF2 via networkx) between the SMILES
    graph (metal included) and the graph perceived in a frame -- tried frame by frame until an
    intact frame matches; the identity is only the fast path and is verified the same way.
    Heavy-heavy edges then come from the SMILES; X-H edges from the matched frame with the
    1.30 A rule of _nonmetal_graph, so the donor-type alphabet (_donor_env_types counts H
    neighbours) stays the one the crystal side computes from its own distances.  Returns
    {"error": reason} whenever no trustworthy mapping exists -> the caller keeps the votes.
    """
    if not smiles:
        return {"error": "no_smiles"}
    try:
        from rdkit import Chem  # local: the module stays importable without RDKit
        mol = Chem.MolFromSmiles(smiles, sanitize=False)
    except Exception:
        return {"error": "rdkit_exception"}
    if mol is None:
        return {"error": "smiles_parse_failed"}
    if any(a.GetAtomicNum() <= 1 for a in mol.GetAtoms()):
        return {"error": "explicit_h_in_smiles"}
    metals = [a for a in mol.GetAtoms() if a.GetSymbol() in METALS]
    if len(metals) != 1:
        return {"error": f"n_metals_{len(metals)}"}   # analyse_complex reads ONE metal centre
    m = metals[0]
    n_smi = mol.GetNumAtoms()
    smi_sym = [a.GetSymbol() for a in mol.GetAtoms()]
    smi_edges = [(b.GetBeginAtomIdx(), b.GetEndAtomIdx()) for b in mol.GetBonds()]
    smi_adj: Dict[int, set] = defaultdict(set)
    for p, q in smi_edges:
        smi_adj[p].add(q)
        smi_adj[q].add(p)

    def _perceived(atoms):
        """(heavy indices, element list, edge set) of one frame: covalent-radius bonds between
        non-metal heavy atoms + metal-donor bonds by the module's own donor rule."""
        heavy = [i for i, a in enumerate(atoms) if a[0] != "H"]
        pos = {i: k for k, i in enumerate(heavy)}
        edges = set()
        nm = [i for i in heavy if atoms[i][0] not in METALS]
        for u in range(len(nm)):
            i = nm[u]
            for v in range(u + 1, len(nm)):
                j = nm[v]
                cut = _COV_R.get(atoms[i][0], 0.85) + _COV_R.get(atoms[j][0], 0.85) + _COV_BOND_TOL
                if _dist(atoms[i], atoms[j]) < cut:
                    edges.add((pos[i], pos[j]))
        mi = _find_metal(atoms)
        if mi is not None and mi in pos:
            for d in _find_donors(atoms, mi, cn_cap=None):
                if d in pos:
                    edges.add((pos[mi], pos[d]))
        return heavy, [atoms[i][0] for i in heavy], edges

    def _fits(perm, edges):
        """perm[k] = SMILES index of the k-th heavy atom; every SMILES bond must be perceived."""
        inv = {s: k for k, s in enumerate(perm)}
        for p, q in smi_edges:
            a, b = inv[p], inv[q]
            if (a, b) not in edges and (b, a) not in edges:
                return False
        return True

    mapping = None                 # SMILES index -> xyz index
    how = None
    frame_used = None
    part_best = (-1.0, None, None)  # (fraction of SMILES bonds perceived, frame, heavy) under identity
    _k13_on = os.environ.get("WEDDELL2_SPEC_ORDER_FREE", "0").strip() == "1"
    if _k13_on:                    # WEDDELL2 K13: one route for every atom order (no identity / identity_partial)
        _k13 = _k13_order_free_spec_map(smiles, smi_sym, smi_edges, frames, _perceived, ccdc_xyz)
        if "error" in _k13:
            return _k13
        mapping, how, frame_used = _k13["mapping"], _k13["how"], _k13["frame"]
    for fi, (_h, atoms) in enumerate([] if _k13_on else frames):
        heavy, syms, edges = _perceived(atoms)
        if len(heavy) != n_smi:
            return {"error": f"heavy_count_{n_smi}_vs_{len(heavy)}"}
        if syms == smi_sym:
            if _fits(list(range(n_smi)), edges):
                mapping = {s: heavy[s] for s in range(n_smi)}
                how, frame_used = "identity", fi
                break
            # a torn frame: remember how much of the SMILES it still shows (see below)
            _und = set(tuple(sorted(e)) for e in edges)
            _frac = sum(1 for p, q in smi_edges if tuple(sorted((p, q))) in _und) / max(1, len(smi_edges))
            if _frac > part_best[0]:
                part_best = (_frac, fi, heavy)
        try:
            import networkx as nx
            from networkx.algorithms.isomorphism import GraphMatcher
        except Exception:
            return {"error": "no_networkx"}
        g_smi = nx.Graph()
        for s in range(n_smi):
            g_smi.add_node(s, e=smi_sym[s])
        g_smi.add_edges_from(smi_edges)
        g_xyz = nx.Graph()
        for k in range(n_smi):
            g_xyz.add_node(k, e=syms[k])
        g_xyz.add_edges_from(edges)
        if g_smi.number_of_edges() != g_xyz.number_of_edges():
            continue               # a torn or spurious bond in this frame: try the next one
        if os.environ.get("DELFIN_EYE_ISO_BUDGET", "0") == "1":   # 12.10.2026, see iso_guard; off = plain VF2
            from delfin.weddell.detectors.iso_guard import iso_mapping
            _gm = iso_mapping(g_smi, g_xyz, "e")
            if _gm is not None:
                mapping = {s: heavy[k] for s, k in _gm.items()}
                how, frame_used = "isomorphism", fi
                break
            continue
        gm = GraphMatcher(g_smi, g_xyz, node_match=lambda a, b: a["e"] == b["e"])
        if gm.is_isomorphic():
            mapping = {s: heavy[k] for s, k in gm.mapping.items()}
            how, frame_used = "isomorphism", fi
            break
    if mapping is None and part_best[0] >= 0.80:
        # MEASURED 16.09. (204 systems): 10 of the 11 systems without an intact frame keep the
        # SMILES element sequence exactly; what fails is a torn P-Se / W-C / ring bond or a cage
        # contact in a 1-2-frame build.  A broken build is precisely where the expectation must
        # come from the SMILES, not from the wreck -- so the identity mapping stands when the
        # best frame still shows >= 80 % of the SMILES bonds (the topology gates judge the tear).
        _frac, fi, heavy = part_best
        mapping = {s: heavy[s] for s in range(n_smi)}
        how, frame_used = f"identity_partial{int(round(100 * _frac))}", fi
    if mapping is None:
        return {"error": "no_isomorphic_frame"}
    atoms = frames[frame_used][1]
    donors = sorted(mapping[n.GetIdx()] for n in m.GetNeighbors()
                    if n.GetAtomicNum() > 1 and n.GetSymbol() not in METALS)
    if len(donors) < 2:
        return {"error": f"donors_{len(donors)}"}
    nb: Dict[int, set] = defaultdict(set)
    for p, q in smi_edges:
        if smi_sym[p] in METALS or smi_sym[q] in METALS:
            continue
        i, j = mapping[p], mapping[q]
        nb[i].add(j)
        nb[j].add(i)
    nonmetal = [i for i, a in enumerate(atoms) if a[0] not in METALS]
    hyd = [i for i in nonmetal if atoms[i][0] == "H"]
    for h in hyd:
        for i in nonmetal:
            if i == h or (atoms[i][0] == "H" and i < h):
                continue                              # each H-H pair once, no self edge
            if _dist(atoms[h], atoms[i]) < 1.30:
                nb[h].add(i)
                nb[i].add(h)
    return {"mi": mapping[m.GetIdx()], "donors": donors, "cn": len(donors), "nb": nb,
            "mapping": how, "map_frame": frame_used}



def _cn4_theory_dcount_on() -> bool:
    return os.environ.get("DELFIN_EYE_CN4_THEORY_DCOUNT", "0") == "1"


def _dcount_of_smiles(smiles: Optional[str]) -> Optional[int]:
    """Ionic d-count of the (single) metal from the SMILES via the eye's copy of _oxidation_state;
    None when unknown (no SMILES, several metals, undeterminable)."""
    if not smiles:
        return None
    try:
        from rdkit import Chem
        from delfin.weddell.detectors import _oxidation_state_eye as _OX
        mol = Chem.MolFromSmiles(smiles, sanitize=False)
        if mol is None:
            return None
        mets = [a.GetIdx() for a in mol.GetAtoms() if a.GetSymbol() in METALS]
        if len(mets) != 1:
            return None
        r = _OX.oxidation_state(mol, mets[0])
        return None if r is None else int(r[1])
    except Exception:
        return None


def _plausible_geoms(cn: int, geoms, dcount: Optional[int]):
    """2026-09-17: the isomer THEORY summed over every polyhedron of the CN, blind to the
    d-count -- [ZnBr4]2- got theory 2 (T-4 + SP-4) and a d10 square-planar frame counted as a realized
    isomer.  Square-planar CN4 is a d7-d9 alternative (d8 primary); at d10 and d0-d6 only the
    tetrahedron is an expected polyhedron.  Unknown d-count -> unchanged."""
    if cn == 6 and dcount is not None and _cn4_theory_dcount_on():
        # 2026-09-18: the CN6 theory summed OC-6 and TPR-6 alike -- a 6000-system run read 250 "isomers lost"
        # when d3-d10 prisms fell.  The trigonal prism is an expected polyhedron at d0-d2 (and wherever the
        # crystal itself is one: the primary geom_key is never dropped); at d3-d10 it is not.
        if int(dcount) <= 2:
            return list(geoms)
        return [g for i, g in enumerate(geoms) if g != "trigonal_prism" or i == 0]
    if cn != 4 or dcount is None or not _cn4_theory_dcount_on():
        return list(geoms)
    if int(dcount) in (7, 8, 9):
        return list(geoms)
    return [g for i, g in enumerate(geoms) if g != "square_planar" or i == 0]   # never drop the primary

def _crystal_geometry(cc_atoms: List[tuple], cn: int) -> Optional[str]:
    """The crystal's OWN polyhedron: best CShM fit over the CN candidates, read
    from the crystal's donor cloud alone -- the polyhedron in which the crystal fingerprint is
    taken must not depend on which frames the candidate built.  None when the crystal does not
    show exactly `cn` donors -> the caller keeps the frame vote.  Honours DELFIN_EYE_CN6_OCT_BIAS
    exactly like _pick_geometry so both paths read CN6 in the same rotation group."""
    cands = [gk for gk in CN_TO_GEOM_KEYS.get(cn, [])
             if gk in _GEOM_REF and len(_GEOM_REF[gk]) == cn]
    if not cands:
        return None
    if len(cands) == 1:
        return cands[0]
    mi = _find_metal(cc_atoms)
    if mi is None:
        return None
    donors = _find_donors(cc_atoms, mi, cn_cap=cn)
    # 2026-09-28: a crystal with an ELONGATED bond (Jahn-Teller Cu(II): Cu-N 2.41 A beside 2.00 in one
    # crystal) shows fewer than cn donors under the per-donor cutoff, the function returned None and the
    # caller fell back to the FRAME VOTE -- a manifold-dependent reference: the candidate's 36 sibling
    # frames tipped the vote, the crystal-matching octahedra became 'other polyhedron' and best_valid jumped 1.44 -> 2.04
    # with every frame still present.  With DELFIN_EYE_CRYSTAL_GEOM_NEAREST=1 the crystal's polyhedron is
    # read from its cn NEAREST heavy atoms when the cutoff finds fewer -- the crystal stays the reference.
    if len(donors) != cn and os.environ.get("DELFIN_EYE_CRYSTAL_GEOM_NEAREST", "0") == "1":
        _m = cc_atoms[mi]
        _cand = sorted(((float(np.linalg.norm(np.array(a[1:4]) - np.array(_m[1:4]))), i)
                        for i, a in enumerate(cc_atoms) if i != mi and a[0] != "H"), key=lambda t: t[0])
        _near = [i for d, i in _cand[:cn] if d < 3.6]
        if len(_near) == cn:
            donors = _near
    if len(donors) != cn:
        return None
    if cn == 6 and os.environ.get("DELFIN_EYE_CN6_OCT_BIAS", "0") == "1" \
            and "octahedron" in cands:
        return "octahedron"
    m = cc_atoms[mi]
    du = np.array([(cc_atoms[i][1] - m[1], cc_atoms[i][2] - m[2], cc_atoms[i][3] - m[3])
                   for i in donors])
    norms = np.linalg.norm(du, axis=1, keepdims=True)
    norms[norms < 1e-9] = 1.0
    du = du / norms
    best, best_r = None, float("inf")
    for gk in cands:
        r = _cshm_resid(du, _GEOM_REF[gk])
        if r < best_r:
            best, best_r = gk, r
    return best


def _arm_adjacency_short(donors: List[int], nb: Dict[int, set], max_bonds: int) -> set:
    """Like _arm_adjacency, but a donor pair is backbone-adjacent only when its shortest path in the
    non-metal graph (not passing another donor of the ligand) has at most `max_bonds` bonds, i.e. the
    chelate ring it closes with the metal has at most max_bonds + 2 members.  Only such a SHORT ring
    forces the two arms onto cis vertices; a long backbone (the two phosphines of a PNP pincer are
    eight bonds apart around the pyridine) can span trans, and the plain _arm_adjacency -- which
    ignores the path length -- would forbid the mer isomer of every pincer.
    Used ONLY by the chelate-aware isomer space (DELFIN_EYE_THEORY_CHELATE_CHIRAL)."""
    from collections import deque
    dset = set(donors)
    adj: set = set()
    for di in donors:
        dist = {di: 0}
        dq = deque([di])
        while dq:
            c = dq.popleft()
            if dist[c] >= max_bonds:
                continue
            for x in nb.get(c, ()):
                if x in dist:
                    continue
                dist[x] = dist[c] + 1
                if x in dset:                       # reached another donor: adjacent, not traversed
                    adj.add(frozenset((di, x)))
                    continue
                dq.append(x)
    return adj


# Longest donor-donor backbone path (bonds) that still forces the two arms cis in the chelate-aware
# cap: 5 bonds = a seven-membered chelate ring.  Trans-spanning chelates need longer backbones.
_CHEL_CIS_MAX_BONDS = 5


# ═══ THE CHELATE-AWARE ISOMER SPACE (DELFIN_EYE_THEORY_CHELATE_CHIRAL, 30.09.2026) ═══════════════
# WHY.  The coverage denominator was capped at the Burnside count over the donor-ELEMENT multiset as
# if every donor were monodentate ("chelation only ADDS constraints", see the clamp in
# analyse_complex).  The premise is false: linking donors into a ligand breaks symmetry and CREATES
# isomers.  V(8-quinolinolate)3 -- element multiset N3O3 has two orbits (fac, mer, both achiral);
# the tris-chelate has four (fac/mer x Delta/Lambda).  M(en)3 read 1 instead of 2 (Delta and Lambda
# merged -- a build of only Delta read 100 % coverage), M(dien)2 1 instead of 4, M(AB)2C2 6 instead
# of 8, Zn(q)2(unsym-Me2phen) 2 instead of 8.  A second, independent loss sat in the fingerprint:
# the chelate edge set carries only BIDENTATE rings (kappa>=3 ligands leave no trace), and donor
# arms are labelled by ELEMENT, so an unsymmetric N,N' chelate cannot show its two orientations.
#
# WHAT.  With the switch, a system with at least one chelate is read in the space of ORBITS OF
# ADMISSIBLE DONOR-TO-VERTEX MAPS under G x H:
#   G  the proper rotation group of the polyhedron (mirror images stay distinct);
#   H  the permutations of identical ligands times, per ligand, the graph automorphisms of that
#      ligand restricted to its donor atoms (the arm symmetry: en swaps its two N, the two O of
#      iminodiacetate swap, an unsymmetric phenanthroline swaps nothing);
#   admissible  every chelate ring closes on cis vertices: a bidentate always, a kappa>=3 ligand
#      for every donor pair whose backbone path (not through another donor) has <= 5 bonds.
# Ligand identity and arm symmetry come from the ligand GRAPH (heavy atoms, Weisfeiler-Lehman
# colours seeded with element + donor mark; arm permutations must preserve colour and the
# pairwise backbone distance), never from coordinates -- a conformer cannot change them.  The SAME
# key is computed for the theory (enumerated maps), for every built frame (Kabsch vertex map) and
# for the crystal, so expected, realised and the crystal floor live in one space.  The count is
# exact by construction, so no clamp applies.  Systems without a chelate keep the old space (the
# element count is exact there).  Weddell stays independent: nothing here imports delfin.
# Default OFF -> nothing below is called, rows byte-identical.

_OKEY_TAG = "OK"
_OKEY_LEAF_CAP = 200000          # theory maps per polyhedron; beyond it the system falls back LOUDLY


class _OkeyTooLarge(Exception):
    pass


def _okey_on() -> bool:
    return os.environ.get("DELFIN_EYE_THEORY_CHELATE_CHIRAL", "0") == "1"


def _gate_own_on() -> bool:
    """30.09.2026, user decision: the gate and the completeness metric read the system's OWN
    polyhedron only (DELFIN_EYE_GATE_OWN_POLYHEDRON, default 0 = the all-polyhedra sum)."""
    return os.environ.get("DELFIN_EYE_GATE_OWN_POLYHEDRON", "0") == "1"


def _crystal_iso_own_on() -> bool:
    """09.10.2026 (#523, finding a): the crystal-isomer floor (ccdc_isomer_realized) counts only frames
    whose OWN polyhedron is the one the crystal fingerprint is read on -- the same exclusive best-fit
    rule (lowest per-donor Kabsch residual over the CN-plausible polyhedra, ties to the crystal's) the
    per-polyhedron cells use, and with them n_isomers_built under DELFIN_EYE_GATE_OWN_POLYHEDRON.
    Before, the N-H-aware built set force-mapped EVERY valid frame onto the crystal's polyhedron under
    the 45-degree floor: a tetrahedral frame (tau4 0.8-0.9) carried the square-planar crystal's
    fingerprint -- RV30_null6k_b: 262 systems read 'crystal isomer built' while their own polyhedron
    had 0 built isomers.  Default 0 = byte-identical."""
    return os.environ.get("DELFIN_EYE_CRYSTAL_ISO_OWN_POLYHEDRON", "0") == "1"


def _cn3_planar_chelate_on() -> bool:
    """09.10.2026 (#523, finding b): a chelate on a trigonal-planar CN3 centre spans a 120-degree edge
    -- the polyhedron has no other pair.  The cis ceiling (100 deg) left trigonal_planar without a
    single chelate edge, so every CN3 system with a chelate read theory 0 in its own polyhedron (RV30:
    18 crystal-trigonal-planar systems fell out of the coverage set).  Same reasoning as the
    tetrahedron special case in _okey_cis (109.5 deg, a Td bis-chelate exists).  Default 0."""
    return os.environ.get("DELFIN_EYE_CN3_PLANAR_CHELATE", "0") == "1"


def _h8(s: str) -> str:
    import hashlib
    return hashlib.md5(s.encode()).hexdigest()[:10]


def _arm_auts(cols: List[str], D: List[List[int]]) -> List[tuple]:
    """Arm permutations p (arm i -> arm p[i]) preserving the WL colour and the pairwise backbone
    distance of the donors -- the ligand's graph automorphisms restricted to its donors."""
    k = len(cols)
    out: List[tuple] = []

    def bt(p: List[int]) -> None:
        i = len(p)
        if i == k:
            out.append(tuple(p))
            return
        for j in range(k):
            if j in p or cols[j] != cols[i]:
                continue
            if all(D[j][p[m]] == D[i][m] for m in range(i)):
                p.append(j)
                bt(p)
                p.pop()
    bt([])
    return out or [tuple(range(k))]


def _ligand_units(atoms: List[tuple], donors: List[int], nb: Dict[int, set]) -> List[dict]:
    """One unit per ligand bound to the metal: type (graph-canonical), arms (donor atoms in a
    canonical order), aut (arm symmetry), adj (arm pairs that must sit on cis vertices)."""
    from collections import deque
    dset = set(donors)
    seen: set = set()
    units: List[dict] = []
    for d in sorted(donors):
        if d in seen:
            continue
        comp = {d}
        st = [d]
        while st:
            c = st.pop()
            for x in nb.get(c, ()):
                if x not in comp and atoms[x][0] != "H":
                    comp.add(x)
                    st.append(x)
        arms = [x for x in comp if x in dset]
        seen.update(arms)
        col = {x: atoms[x][0] + ("*" if x in dset else "") for x in comp}
        # radius-2 colour of every atom (two WL rounds): the arm signature _align_units uses to tell
        # the arms of an unsymmetric ligand apart when the converged colours differ by a far bond
        loc = dict(col)
        for _ in range(2):
            loc = {x: _h8(loc[x] + "|" + ",".join(sorted(loc[y] for y in nb.get(x, ()) if y in comp)))
                   for x in comp}
        ncls = len(set(col.values()))
        for _ in range(len(comp)):
            new = {x: _h8(col[x] + "|" + ",".join(sorted(col[y] for y in nb.get(x, ()) if y in comp)))
                   for x in comp}
            nn = len(set(new.values()))
            col = new
            if nn == ncls:
                break
            ncls = nn
        arms.sort(key=lambda a: (col[a], a))
        k = len(arms)
        D = []
        for a in arms:
            dist = {a: 0}
            dq = deque([a])
            while dq:
                c = dq.popleft()
                for x in nb.get(c, ()):
                    if x in comp and x not in dist:
                        dist[x] = dist[c] + 1
                        dq.append(x)
            D.append([dist.get(b, -1) for b in arms])
        # CANONICAL ARM ORDER.  Arms of equal colour were ordered by atom index, which differs
        # between the build and the crystal; the orbit key is only label-free when the arm
        # positions mean the same thing in both.  Among the orderings that keep the colour sort,
        # take the one with the lexicographically smallest backbone-distance matrix; any two such
        # orderings differ by a distance-preserving permutation, which the arm symmetry (aut)
        # already quotients out.
        _blocks: List[List[int]] = []
        for _i in range(k):
            if _i and col[arms[_i]] == col[arms[_i - 1]]:
                _blocks[-1].append(_i)
            else:
                _blocks.append([_i])
        _n_ord = 1
        for _b in _blocks:
            _n_ord *= math.factorial(len(_b))
        if _n_ord > 1 and _n_ord <= 50000:
            _best = None
            for _combo in itertools.product(*[itertools.permutations(_b) for _b in _blocks]):
                _o = [i for _p in _combo for i in _p]
                _flat = tuple(D[_o[i]][_o[j]] for i in range(k) for j in range(k))
                if _best is None or _flat < _best[0]:
                    _best = (_flat, _o)
            _o = _best[1]
            arms = [arms[i] for i in _o]
            D = [[D[_o[i]][_o[j]] for j in range(k)] for i in range(k)]
        if k == 2 and not _chel_trans_span_on():
            adj = [(0, 1)]
        elif k >= 2:
            _pos = {x: i for i, x in enumerate(arms)}
            adj = sorted(tuple(sorted((_pos[a], _pos[b])))
                         for e in _arm_adjacency_short(arms, nb, _CHEL_CIS_MAX_BONDS)
                         for a, b in [tuple(e)])
        else:
            adj = []
        typ = "".join(atoms[a][0] for a in arms) + ":" + _h8(",".join(sorted(col.values())))
        units.append({"type": typ, "arms": arms, "aut": _arm_auts([col[a] for a in arms], D),
                      "adj": adj, "D": D, "el": [atoms[a][0] for a in arms],
                      "sig": [loc[a] for a in arms]})
    return units


# ═══ THREE GAPS OF THE CHELATE ORBIT SPACE (05.10.2026, all dark, read only under
# DELFIN_EYE_THEORY_CHELATE_CHIRAL) ═══════════════════════════════════════════════════════════════
# Measured on a champion archive (5670 systems): in 131 systems the CRYSTAL's own orbit key
# lay outside the theory set, and 74 systems had no admissible map at all (fallback).  A crystal
# realises its arrangement, so a theory that excludes it is wrong by construction.  Three causes:
#  (1) DELFIN_EYE_CHELATE_CRYSTAL_ALIGN -- the ligand TYPE is a Weisfeiler-Lehman hash over the
#      ligand graph.  Theory and build frames read the graph from the SMILES; the crystal (and a
#      build frame in an order the SMILES spec could not map) from interatomic distances.  One
#      differently perceived bond anywhere in the ligand (a long Te-Br, a charged aromatic ring, a
#      contact in the crystal) changes the hash, and the crystal key can then never equal a theory
#      key nor a built key: a false "crystal isomer lost".  Fix: such units are ALIGNED to the
#      theory units -- same denticity, same arm elements, and an arm permutation that preserves the
#      backbone distance matrix (else the cis-adjacency pattern).  The aligned unit takes the
#      theory unit's type, arm order and arm symmetry.  When no or no unique alignment exists, the
#      key is uncomputable (None), never guessed.
#  (2) DELFIN_EYE_CHELATE_TRANS_SPAN -- a BIDENTATE was always forced cis, whatever its backbone;
#      kappa>=3 ligands already used the backbone rule (<= 5 bonds = ring <= 7 forces cis).  Trans-
#      spanning diphosphines with long chains (P-M-P 177 deg) were outside the theory.  Fix: the
#      same backbone rule for bidentates.
#  (3) DELFIN_EYE_CHELATE_POLY_WIDE -- a chelate edge had to be < 100 deg.  On a trigonal bipyramid
#      every vertex triple contains a 120 or 180 deg pair, so a facial tridentate (tacn, Tp,
#      tripodal amines) had NO admissible map; likewise the trigonal pyramid (107 deg).  Fix: for
#      kappa>=3 ligands an edge is admissible up to 125 deg: the 120 deg equatorial edge of the
#      TBP and the trigonal plane, 107 deg of the trigonal pyramid; the 132 deg rectangle diagonal
#      of the prism and anything wider stay trans-like (135 deg admitted it and inflated prism
#      theories of hexadentates 2 -> 124).  Bidentates keep < 100 deg.
_CHEL_POLY_WIDE_DEG = 125.0


def _chel_trans_span_on() -> bool:
    return os.environ.get("DELFIN_EYE_CHELATE_TRANS_SPAN", "0") == "1"


def _chel_poly_wide_on() -> bool:
    return os.environ.get("DELFIN_EYE_CHELATE_POLY_WIDE", "0") == "1"


def _chel_align_on() -> bool:
    return os.environ.get("DELFIN_EYE_CHELATE_CRYSTAL_ALIGN", "0") == "1"


_ALIGN_MAX = 2000


def _align_units(units: Optional[List[dict]], ref: Optional[List[dict]],
                 atoms: List[tuple]) -> Optional[List[dict]]:
    """Units of a crystal (or a distance-graph frame) re-expressed in the theory's unit types.
    Returns the units unchanged when their type multiset already equals the theory's; an aligned
    copy when every unit maps onto a theory unit consistently; None when no alignment exists or
    the alignment is ambiguous (ambiguity is never resolved by choice)."""
    if units is None or ref is None:
        return None
    if sorted(u["type"] for u in units) == sorted(r["type"] for r in ref):
        return units
    if len(units) != len(ref):
        return None

    def arm_perms(u: dict, r: dict) -> List[tuple]:
        k = len(r["arms"])
        if len(u["arms"]) != k:
            return []
        ue = [atoms[a][0] for a in u["arms"]]
        re_ = r["el"]
        if sorted(ue) != sorted(re_):
            return []
        Du, Dr = u.get("D"), r.get("D")
        adj_r = set(r["adj"])
        exact, loose = [], []
        for p in itertools.permutations(range(k)):          # p[i] = unit arm placed at theory arm i
            if any(ue[p[i]] != re_[i] for i in range(k)):
                continue
            if Du is not None and Dr is not None and all(Du[p[i]][p[j]] == Dr[i][j]
                                                         for i in range(k) for j in range(k)):
                exact.append(p)
            else:
                inv = {p[i]: i for i in range(k)}
                if {tuple(sorted((inv[a], inv[b]))) for a, b in u["adj"]} == adj_r:
                    loose.append(p)
            if len(exact) + len(loose) > _ALIGN_MAX:
                return []
        ps = exact or loose
        us, rs = u.get("sig"), r.get("sig")
        if us is not None and rs is not None:
            # the radius-2 arm signature separates arms whose backbone distances are symmetric but
            # whose ends differ (an unsymmetric N,N' chelate); used only when it keeps an order
            ps_sig = [p for p in ps if all(us[p[i]] == rs[i] for i in range(k))]
            if ps_sig:
                ps = ps_sig
        return ps

    cand_all = []
    cand = []
    for u in units:
        cu = []
        for ri, r in enumerate(ref):
            ps = arm_perms(u, r)
            if ps:
                cu.append((ri, ps))
        if not cu:
            return None
        cand_all.append(cu)
        # strongest evidence first: the identical type hash, then the radius-2 arm signatures
        tier = [c for c in cu if ref[c[0]]["type"] == u["type"]]
        if not tier and u.get("sig") is not None:
            tier = [c for c in cu if ref[c[0]].get("sig") is not None
                    and sorted(ref[c[0]]["sig"]) == sorted(u["sig"])]
        cand.append(tier or cu)
    sols: List[tuple] = []

    def bt(i: int, used: set, acc: list) -> None:
        if len(sols) > _ALIGN_MAX:
            return
        if i == len(units):
            sols.append(tuple(acc))
            return
        for ri, _ps in cand[i]:
            if ri in used:
                continue
            acc.append(ri)
            used.add(ri)
            bt(i + 1, used, acc)
            used.discard(ri)
            acc.pop()
    bt(0, set(), [])
    if not sols and cand != cand_all:      # the tiers over-constrained: read without them
        cand = cand_all
        bt(0, set(), [])
    if not sols or len(sols) > _ALIGN_MAX:
        return None
    # identical theory units are interchangeable; a unit that could be two different TYPES is ambiguous
    if len({tuple(ref[ri]["type"] for ri in s) for s in sols}) != 1:
        return None
    out = []
    for ui, (u, ri) in enumerate(zip(units, sols[0])):
        r = ref[ri]
        ps = dict(cand[ui])[ri]
        base = ps[0]
        auts = {tuple(a) for a in r["aut"]}
        for p in ps[1:]:                    # every admissible arm order must be one theory arm symmetry
            rel = tuple(base.index(p[i]) for i in range(len(p)))
            if rel not in auts:
                return None
        out.append({"type": r["type"], "arms": [u["arms"][base[i]] for i in range(len(base))],
                    "aut": r["aut"], "adj": r["adj"], "D": r.get("D"), "el": r["el"]})
    return out


def _okey(units: List[dict], vmap: Dict[int, int], group, signs: Optional[Dict[int, str]] = None) -> tuple:
    """Canonical orbit key of one donor-to-vertex map under G x H."""
    best = None
    for g in group:
        parts = []
        for u in units:
            arms = u["arms"]
            if signs is None:
                vs = min(tuple(g[vmap[arms[p[a]]]] for a in range(len(arms))) for p in u["aut"])
            else:
                vs = min(tuple((g[vmap[arms[p[a]]]], signs.get(arms[p[a]], ""))
                               for a in range(len(arms))) for p in u["aut"])
            parts.append((u["type"], vs))
        key = tuple(sorted(parts))
        if best is None or key < best:
            best = key
    return (_OKEY_TAG, best)


def _okey_cis(geom_key: str, n: int) -> set:
    """Vertex pairs a chelate ring can close on: ideal separation below 100 deg (the enumerator's
    CHELATE_CIS_MAX_DEG), every pair of the tetrahedron (109.5 deg; a Td bis-chelate exists)."""
    if geom_key == "tetrahedron":
        return {frozenset((i, j)) for i in range(n) for j in range(i + 1, n)}
    if geom_key == "trigonal_planar" and _cn3_planar_chelate_on():
        return {frozenset((i, j)) for i in range(n) for j in range(i + 1, n)}
    V = np.asarray(_GEOM_REF[geom_key], float)
    V = V / np.linalg.norm(V, axis=1, keepdims=True)
    c = math.cos(math.radians(100.0))
    return {frozenset((i, j)) for i in range(n) for j in range(i + 1, n) if float(V[i] @ V[j]) > c}


def _theory_okeys(geom_key: str, units: List[dict]) -> set:
    """All orbits of admissible donor-to-vertex maps (the expected isomer set of this polyhedron)."""
    group, n = _GROUPS[geom_key]
    if sum(len(u["arms"]) for u in units) != n:
        return set()
    cis = _okey_cis(geom_key, n)
    cis_poly = cis
    if _chel_poly_wide_on():
        _Vw = np.asarray(_GEOM_REF[geom_key], float)
        _Vw = _Vw / np.linalg.norm(_Vw, axis=1, keepdims=True)
        _cw = math.cos(math.radians(_CHEL_POLY_WIDE_DEG))
        cis_poly = cis | {frozenset((i, j)) for i in range(n) for j in range(i + 1, n)
                          if float(_Vw[i] @ _Vw[j]) > _cw}
    multi = sorted([u for u in units if len(u["arms"]) > 1], key=lambda u: -len(u["arms"]))
    mono = [u for u in units if len(u["arms"]) == 1]
    by_t: Dict[str, List[int]] = defaultdict(list)
    for u in mono:
        by_t[u["type"]].append(u["arms"][0])
    mono_perms = list(set(itertools.permutations([u["type"] for u in mono])))
    out: set = set()
    vmap: Dict[int, int] = {}
    leaves = [0]

    def place(ui: int, used: set) -> None:
        if ui == len(multi):
            free = [v for v in range(n) if v not in used]
            for perm in mono_perms:
                leaves[0] += 1
                if leaves[0] > _OKEY_LEAF_CAP:
                    raise _OkeyTooLarge()
                it = {t: iter(ds) for t, ds in by_t.items()}
                for v, t in zip(free, perm):
                    vmap[next(it[t])] = v
                out.add(_okey(units, vmap, group))
            return
        u = multi[ui]
        k = len(u["arms"])
        _cs = cis_poly if k >= 3 else cis
        back: Dict[int, List[int]] = defaultdict(list)
        for a, b in u["adj"]:
            back[max(a, b)].append(min(a, b))

        def arm(a: int) -> None:
            if a == k:
                place(ui + 1, used)
                return
            for v in range(n):
                if v in used:
                    continue
                if all(frozenset((v, vmap[u["arms"][b]])) in _cs for b in back[a]):
                    vmap[u["arms"][a]] = v
                    used.add(v)
                    arm(a + 1)
                    used.discard(v)
        arm(0)
    place(0, set())
    return out


def _realized_okey(atoms: List[tuple], mi: int, donors: List[int], geom_key: str,
                   units: List[dict], signs_nb: Optional[Dict[int, set]] = None
                   ) -> Tuple[Optional[tuple], float]:
    """The orbit key of one built frame (or the crystal): donors Kabsch-mapped onto the ideal
    vertices exactly as in _realized_fingerprint.  With signs_nb (and NH_STEREO) every arm also
    carries its coordination-created stereocentre sign."""
    V = _GEOM_REF[geom_key]
    group, n = _GROUPS[geom_key]
    if len(donors) != n or set(donors) != {a for u in units for a in u["arms"]}:
        return None, float("inf")
    m = atoms[mi]
    dxyz = np.array([(atoms[i][1], atoms[i][2], atoms[i][3]) for i in donors])
    du = dxyz - np.array([m[1], m[2], m[3]])
    norms = np.linalg.norm(du, axis=1, keepdims=True)
    norms[norms < 1e-9] = 1.0
    du = du / norms
    signs = None
    if signs_nb is not None and os.environ.get("DELFIN_EYE_NH_STEREO", "0") == "1":
        signs = {d: _nh_sign(atoms, mi, d, signs_nb) for d in donors}
    if _tie_canonical_on():                       # WEDDELL2 K1c3: canonically smallest key over the tied assignments
        _p0, _r0, _ties = _kabsch_best_perm(du, V, return_ties=True)
        _best = _canonical_key_over_ties(
            _ties, lambda p: _okey(units, {donors[i]: p[i] for i in range(n)}, group, signs))
        if _best is not None:
            return _best
        return _okey(units, {donors[i]: _p0[i] for i in range(n)}, group, signs), _r0
    perm, resid = _kabsch_best_perm(du, V)
    vmap = {donors[i]: perm[i] for i in range(n)}
    return _okey(units, vmap, group, signs), resid


def _crystal_okey(atoms: List[tuple], geom_key: str, cn: int, with_signs: bool,
                  ref_units: Optional[List[dict]] = None) -> Optional[tuple]:
    mi = _find_metal(atoms)
    if mi is None:
        return None
    donors = _find_donors(atoms, mi, cn_cap=cn)
    if len(donors) != cn:
        return None
    nb = _nonmetal_graph(atoms)
    try:
        units = _ligand_units(atoms, donors, nb)
        if ref_units is not None:                 # DELFIN_EYE_CHELATE_CRYSTAL_ALIGN
            # no unique alignment: keep the unaligned reading (never turns a reading uncomputable)
            units = _align_units(units, ref_units, atoms) or units
        fp, _ = _realized_okey(atoms, mi, donors, geom_key, units, nb if with_signs else None)
        return fp
    except Exception:
        return None


def _okey_named(fp: tuple) -> str:
    parts = []
    for typ, vs in fp[1]:
        el, _, h = typ.partition(":")
        parts.append(f"{el}~{h[:4]}@" + "-".join(
            (f"{v[0]}{v[1]}" if isinstance(v, tuple) else str(v)) for v in vs))
    return "[" + "|".join(parts) + "]"


def analyse_complex(xyz_path: Path, smiles: str = "",
                    class_str: str = "", ccdc_xyz=None, valid_fkeys=None) -> dict:
    """Full per-complex coverage record.  If ccdc_xyz is given, also checks the hard completeness
    FLOOR: the isomer that actually crystallised (the CCDC structure) MUST be realised in the build
    (User 2026-07-13: not every theoretical isomer is buildable, but the CCDC one ALWAYS is)."""
    rec: dict = {
        "file": xyz_path.name,
        "smiles": smiles,
        "class": class_str,
    }
    try:
        frames = list(parse_multiframe_xyz(xyz_path))
    except Exception as e:
        rec["status"] = "parse_error"
        rec["error"] = f"{type(e).__name__}: {e}"
        return rec
    if not frames:
        rec["status"] = "empty"
        return rec
    n_frames = len(frames)
    rec["n_frames"] = n_frames

    # Per-frame metal + donor extraction; determine modal CN.
    #
    # 🔴 A BROKEN FRAME MUST NOT REALISE AN ISOMER -- BUT IT DECIDES WHAT THE ISOMER IS
    #    (measured 2026-08-27).  `cn` is a pure majority decision over ALL frames, without a
    #    validity gate -- and `cn` subsequently fixes how the CRYSTAL is read
    #    (`_isomer_fp_of_frame(..., cn)` -> `_find_donors(cn_cap=cn)`).  So the fingerprint
    #    of the crystal hangs on the BUILD, although the crystal never changes.
    #
    #    EVIDENCE, a 10 000-system comparison run (2345 shared systems, both arms):
    #        one system  OFF 5 frames, 0 broken -> CN 6 -> crystal [ClClClClSS], in_expected T
    #                    ON 13 frames, 8 broken -> CN 4 -> crystal [ClSClS],     in_expected F
    #        best_valid_rmsd 0.276 in both arms -- the SAME best frame.
    #    Of 8 `ccdc_isomer_lost`, SEVEN carry a CHANGED crystal fingerprint; only one is a
    #    genuine loss at an unchanged fingerprint.  75 of 2345 fingerprints (3.2 %) drift.
    #
    #    ⇒ The HARD completeness floor is attackable for every additive mechanism that
    #      appends frames with a deviating coordination number: purely additive, no frame
    #      removed, build unchanged -- and the gate falls nevertheless.  That is not a
    #      threshold problem but a dimension error like `pyramid_over_max` and
    #      `root_defects_increased`: a quantity that MAXIMISES or VOTES over frames,
    #      read as a statement about a single frame.
    #
    # THE REPAIR IS NOT A NEW MECHANISM.  `valid_fkeys` is already available (passed in by
    # eye.py) and is already used further down for exactly this purpose, keeping broken
    # frames away from the `realized_set` and from the `ccdc_isomer` floor.  The CN decision
    # is the ONLY place that ignores it.
    #
    # FAIL-SAFE AND BYTE-IDENTITY: off as long as `DELFIN_EYE_CN_VOTE_VALID_ONLY != 1`.
    # On, but NO valid frame votes (everything broken), it falls back to the old decision --
    # so the switch can never push a system into a worse status (`no_donors`,
    # `under_coordinated`, `cn_unstable`) that previously had one.  Both counts are written
    # along, so that the difference can be read instead of believed.
    _cn_vote_valid_only = (os.environ.get("DELFIN_EYE_CN_VOTE_VALID_ONLY") == "1"
                           and valid_fkeys is not None)
    mi_list = []
    donors_raw_list = []
    cn_votes: Counter = Counter()
    cn_votes_valid: Counter = Counter()
    for _h, atoms in frames:
        mi = _find_metal(atoms)
        mi_list.append(mi)
        if mi is None:
            donors_raw_list.append([])
            continue
        ds = _find_donors(atoms, mi, cn_cap=None)
        donors_raw_list.append(ds)
        cn_votes[len(ds)] += 1
        if _cn_vote_valid_only and _frame_content_key(atoms) in valid_fkeys:
            cn_votes_valid[len(ds)] += 1
    if all(mi is None for mi in mi_list):
        rec["status"] = "no_metal"
        return rec
    if not cn_votes:
        rec["status"] = "no_donors"
        return rec
    # ═══ FALLBACK 2: THE VALID MAJORITY CAN BE UNUSABLE (2026-09-02) ═══════════════════════
    #
    # OCCASION, measured on one As/C/P/I crystal (a 6000-system run, mini archive):
    #     without switch  cn_all_frames 4, crystal fingerprint [AsCPI|mono] -> READABLE
    #     with switch     only 6 of 21 frames valid, their majority picks CN >= 5
    #                     -> n_isomers_theory jumps 5 -> 36
    #                     -> ccdc_isomer_realized becomes None, in BOTH arms
    #
    # The cause sits one function deeper (_isomer_fp_of_frame):
    #     donors = _find_donors(atoms, mi, cn_cap=cn)
    #     if len(donors) != cn:  return None
    # `_find_donors` CAPS at cn but does not fill up.  If the valid majority
    # picks a CN LARGER than the donor count of the CRYSTAL, the crystal is
    # unreadable by construction -- and a repair that mutes an axis is no
    # repair ("unmeasured is not passed").
    #
    # The previous fallback only applies when NO valid frame votes at all.
    # This one applies when the valid majority exists but fails on the crystal.
    # ⚠️ A TIGHTENING, not a loosening: it prevents a `None` where a verdict
    # stood before -- it creates none where there was none.
    #
    # The crystal probe reads ONE frame and counts donors, nothing else.  Only
    # active when the switch is on -> the default stays byte-identical.
    _cc_cn_max = None
    if _cn_vote_valid_only and cn_votes_valid and ccdc_xyz is not None:
        try:
            _cc_probe = _read_first_frame(ccdc_xyz)
            if _cc_probe is not None:
                _cc_pmi = _find_metal(_cc_probe)
                if _cc_pmi is not None:
                    _cc_cn_max = len(_find_donors(_cc_probe, _cc_pmi, cn_cap=None))
        except Exception:
            _cc_cn_max = None
    _cn_valid_pick = cn_votes_valid.most_common(1)[0][0] if cn_votes_valid else None
    _cn_all_pick = cn_votes.most_common(1)[0][0] if cn_votes else None
    # ⛔ AMENDED 2026-09-02, my own pre-registration (3) tipped it.
    #    The first version fell back as soon as the valid CN fails on the crystal.
    #    Measured on one crystal that is unreadable at EVERY CN
    #    (`ccdc_isomer_fp` None in all variants) -- the fallback therefore gains
    #    nothing and loses the theory stabilisation the filter had brought
    #    (24->24 back to 9->24).
    #    ⇒ Only fall back when the ALL-FRAMES CN really makes the crystal READABLE.
    #      If the fallback does not help the crystal, the valid choice is the
    #      better one -- it at least stabilises the denominator.
    if (_cn_vote_valid_only and cn_votes_valid and _cc_cn_max is not None
            and _cn_valid_pick > _cc_cn_max
            and _cn_all_pick is not None and _cn_all_pick <= _cc_cn_max):
        cn = cn_votes.most_common(1)[0][0]
        rec["cn_vote_source"] = "fallback_crystal_unreadable"
        rec["cn_all_frames"] = cn
        rec["cn_valid_rejected"] = _cn_valid_pick
        rec["cn_crystal_donors"] = _cc_cn_max
        rec["cn_n_voters"] = sum(cn_votes.values())
    elif _cn_vote_valid_only and cn_votes_valid:
        cn = _cn_valid_pick
        rec["cn_vote_source"] = "valid"
        rec["cn_all_frames"] = cn_votes.most_common(1)[0][0]
        rec["cn_n_voters"] = sum(cn_votes_valid.values())
        if _cc_cn_max is not None:
            rec["cn_crystal_donors"] = _cc_cn_max
    else:
        cn = cn_votes.most_common(1)[0][0]
        if _cn_vote_valid_only:
            rec["cn_vote_source"] = "fallback_all"   # on, but no valid frame
        rec["cn_n_voters"] = sum(cn_votes.values())
    # ═══ THE EXPECTATION WITHOUT A SPEC FRAME (DELFIN_EYE_SPEC_FROM_GRAPH) ═══════════════════
    # CN, donors and chelate membership from the SMILES graph, the polyhedron from the crystal
    # (below) -- candidate-independent by construction.  Every vote above stays as the fallback
    # when the SMILES cannot be mapped onto the build.  Default OFF -> byte-identical rows.
    _gspec = None
    if os.environ.get("DELFIN_EYE_SPEC_FROM_GRAPH", "0") == "1":
        _gspec = _graph_spec_from_smiles(smiles, frames, ccdc_xyz=ccdc_xyz)   # crystal used only under K13
        if _gspec is not None and "error" in _gspec:
            rec["spec_fallback_reason"] = _gspec["error"]
            _gspec = None
        if _gspec is not None:
            rec["spec_source"] = "smiles_graph"
            rec["spec_mapping"] = f'{_gspec["mapping"]}@{_gspec["map_frame"]}'
            rec["cn_all_frames"] = cn_votes.most_common(1)[0][0]
            rec["cn_vote_source"] = "smiles_graph"
            cn = _gspec["cn"]
        else:
            rec["spec_source"] = "frame_vote"
    rec["cn"] = cn
    # UNDER-COORDINATED build (2026-07-07): the modal CN is 0 or 1 — the metal has no real
    # coordination sphere to enumerate isomers over.  This is a CONSTRUCTION defect (all M-L bonds
    # stretched beyond coordinate distance, e.g. W-donors >3.1 A in one build, Ag-Se 3.1 A in another), NOT
    # an eye limitation, so it gets its OWN honest status (was mislabelled 'no_geometry_for_cn').
    # The Level-3 gate independently flags the broken frames; here we just report the manifold can't
    # be enumerated because the metal is under-coordinated in the build.
    if cn < 2:
        rec["status"] = "under_coordinated"
        return rec

    # Re-extract donors capped at modal CN for all frames.
    # 2026-09-19 (DELFIN_EYE_SPEC_PER_ORDER): the graph spec maps the SMILES onto ONE frame
    # (map_frame) and its donor ATOM INDICES were applied to every frame of the build.  The builder
    # does not keep one atom order across isomers (a 6000-system archive: 448 of 5815 systems carry
    # more than one element sequence among their frames; one N2Br4 system writes trans-OC-6 as N6 N17
    # Br2-5 and cis-OC-6 as N5 N17 Br2-4 Br16).  Read with the map frame's indices, a cis frame of it
    # got donors Br Br Br N C N (a pyridine carbon at 3.18 A instead of Br16 at 2.74 A), its
    # fingerprint left the expected set, and the crystal's cis isomer read as "not built" although
    # sixteen intact cis frames were in the file -- the only frame that "realised" it was a prism
    # force-mapped onto the octahedron (a mini run read ccdc_isomer_lost 3).  With the switch, the
    # spec is PER ELEMENT SEQUENCE: a frame whose element sequence differs from the map frame's is
    # mapped on its own (cached by sequence); if that mapping fails the old distance donors apply.
    _spec_per_order = (_gspec is not None
                       and os.environ.get("DELFIN_EYE_SPEC_PER_ORDER", "0") == "1")
    _spec_by_seq: Dict[tuple, Optional[dict]] = {}
    if _spec_per_order:
        try:
            _map_seq = tuple(a[0] for a in frames[_gspec["map_frame"]][1])
            _spec_by_seq[_map_seq] = _gspec
        except Exception:
            _spec_per_order = False
    n_frames_respec_failed = 0
    donors_list = []
    for _fk, ((_h, atoms), mi) in enumerate(zip(frames, mi_list)):
        if mi is None:
            donors_list.append([])
            continue
        _gs_k = _gspec
        if _spec_per_order:
            _seq_k = tuple(a[0] for a in atoms)
            if _seq_k not in _spec_by_seq:
                try:
                    _sp = _graph_spec_from_smiles(smiles, [frames[_fk]], ccdc_xyz=ccdc_xyz)
                except Exception:
                    _sp = None
                _spec_by_seq[_seq_k] = None if (_sp is None or "error" in _sp) else _sp
                if _spec_by_seq[_seq_k] is None:
                    n_frames_respec_failed += 1
            _gs_k = _spec_by_seq[_seq_k]
        if _gs_k is not None and mi == _gs_k["mi"]:
            # the SMILES says which atoms are donors; a frame that tore one off is caught by the
            # Kabsch residual floor / the validity gate below, not by a shrinking donor list
            donors_list.append(list(_gs_k["donors"]))
            continue
        donors_list.append(_find_donors(atoms, mi, cn_cap=cn))
    if _spec_per_order:
        rec["n_spec_orders"] = len(_spec_by_seq)
        rec["n_spec_orders_failed"] = n_frames_respec_failed

    # Spec from the first VALID frame with a metal + full CN (2026-09-10).  The
    # numerator of the coverage (lines below, under DELFIN_EYE_ISOMER_VALID_FRAME) counts only
    # topology-valid frames, but the spec -- the EXPECTED isomer set -- came from the first frame
    # with full CN even when that frame was broken: 1844 of 5468 systems (33.7 %) have a broken
    # frame 0, and there the denominator was read off a defect.  Same filter on both sides now;
    # the old rule stays as the fallback when no valid frame carries the full CN.
    _spec_valid = (os.environ.get("DELFIN_EYE_ISOMER_VALID_FRAME") == "1"
                   and valid_fkeys is not None)
    spec_idx = None
    if _spec_valid:
        spec_idx = next((k for k in range(n_frames)
                         if mi_list[k] is not None and len(donors_list[k]) == cn
                         and _frame_content_key(frames[k][1]) in valid_fkeys),
                        None)
    if spec_idx is None:
        spec_idx = next((k for k in range(n_frames)
                         if mi_list[k] is not None and len(donors_list[k]) == cn),
                        None)
    if spec_idx is None:
        rec["status"] = "cn_unstable"
        return rec
    atoms0 = frames[spec_idx][1]
    mi0 = mi_list[spec_idx]
    donors0 = donors_list[spec_idx]
    # heavy-atom bonds from the SMILES (X-H from the frame), so a torn chelate arm in the
    # spec frame cannot turn a chelate into two monodentates in the THEORY
    nb0 = _gspec["nb"] if _gspec is not None else _nonmetal_graph(atoms0)
    groups0 = _chelate_groups(donors0, nb0)
    # DONOR-ENVIRONMENT LABELS (env-gated): distinguish like-element donors by their conformer-
    # invariant graph environment so coverage stops MERGING distinct coordination isomers (element-
    # only is too coarse: a five-N-donor system -> "MA5B=1", collapsing frame0 != frame1 which MolBar sees as
    # different configs).  The SAME label feeds theory (_build_ligand_specs), realized fingerprints,
    # and the Burnside clamp below, so refined isomers become EXPECTED, not spurious 'extra'.
    donor_label = None
    if os.environ.get("DELFIN_EYE_DONOR_ENV_LABEL", "0") == "1":
        try:
            donor_label = _donor_env_types(atoms0, donors0, nb0)
            rec["donor_types"] = sorted(donor_label.values())
        except Exception:
            donor_label = None

    rec["metal"] = atoms0[mi0][0]
    rec["donor_elems"] = sorted(atoms0[d][0] for d in donors0)
    # the multiset the Burnside CLAMP counts over: donor TYPES when refined (so the clamp bound
    # matches the refined n_expected and does not collapse it back to the element count), else elements
    _clamp_spec = (dict(Counter(donor_label[d] for d in donors0)) if donor_label
                   else dict(Counter(rec["donor_elems"])))
    rec["n_chelate"] = sum(1 for g in groups0 if len(g) == 2)
    rec["n_monodentate"] = sum(1 for g in groups0 if len(g) == 1)
    rec["n_higher_dentate"] = sum(1 for g in groups0 if len(g) >= 3)
    rec["denticities"] = sorted((len(g) for g in groups0), reverse=True)

    # hapto / pi flag.
    if _is_hapto(donors0, groups0, atoms0):
        rec["status"] = "hapto_skip"
        return rec

    # Geometry selection.
    # The same validity set as in the CN decision and as for the
    # `realized_set` further down -- ONE source, not three.
    _geom_mask = None
    if os.environ.get("DELFIN_EYE_GEOM_VOTE_VALID_ONLY") == "1" \
            and valid_fkeys is not None:
        _geom_mask = [_frame_content_key(_at) in valid_fkeys
                      for _h, _at in frames]
    geom_key = None
    if _gspec is not None and ccdc_xyz is not None:
        # the polyhedron the crystal fingerprint is read in comes from the crystal itself
        try:
            _cc0 = _read_first_frame(ccdc_xyz)
            geom_key = _crystal_geometry(_cc0, cn) if _cc0 is not None else None
        except Exception:
            geom_key = None
        rec["geom_source"] = "crystal" if geom_key is not None else "frame_vote"
    if geom_key is None:
        geom_key = _pick_geometry(frames, mi_list, donors_list, cn,
                                  valid_mask=_geom_mask)
    if geom_key is None:
        rec["status"] = "no_geometry_for_cn"
        return rec
    rec["geometry"] = geom_key

    # THEORETICAL fingerprints.
    # FOLD AXIS (DELFIN_EYE_THEORY_FOLD, default OFF -> byte-identical).  The realised
    # fingerprint has carried the coordination-created R/S fold since NH_STEREO (which
    # the self-optimisation loop turns on by setdefault for every run), but the THEORY never did -- so a
    # crystal whose fold sign was set could not be a member of expected_set at all.  Measured
    # 2026-08-01: 0/83 in_expected on exactly those systems, against 661/800 elsewhere.
    # Only meaningful WITH the sign on the realised side, so it is tied to the same switch.
    _fold_on = (os.environ.get("DELFIN_EYE_THEORY_FOLD", "0") == "1"
                and os.environ.get("DELFIN_EYE_NH_STEREO", "0") == "1")
    _fold_stats: Dict[str, int] = {}
    ligand_specs, ligand_arm_elem = _build_ligand_specs(groups0, atoms0, donor_label,
                                                        nb0 if donor_label else None,
                                                        fold_nb=nb0 if _fold_on else None)
    try:
        theo_fps, theo_mult = _theoretical_fingerprints(
            geom_key, ligand_specs, ligand_arm_elem, _fold_stats)
    except Exception as e:
        rec["status"] = "enum_error"
        rec["error"] = f"{type(e).__name__}: {e}"
        return rec
    if _fold_on:
        rec["theory_fold_centres"] = _fold_stats.get("fold_centres", 0)
        rec["theory_fold_capped"] = _fold_stats.get("fold_capped", 0)
    expected_set = set(theo_fps)
    n_configs = len(theo_fps)
    n_expected = len(expected_set)
    # SAFETY NET: if the arm-adjacency constraint over-constrained to ZERO configs (no cis-embedding
    # fits this polyhedron -- e.g. a ligand topology the cis-graph can't host), fall back to the
    # unconstrained enumeration so completeness stays measurable rather than breaking to exp=0.
    if donor_label and n_expected == 0 and any(s.get("arm_adj") for s in ligand_specs):
        for _s in ligand_specs:
            _s.pop("arm_adj", None)
        try:
            theo_fps, theo_mult = _theoretical_fingerprints(geom_key, ligand_specs,
                                                            ligand_arm_elem, _fold_stats)
            expected_set = set(theo_fps); n_configs = len(theo_fps); n_expected = len(expected_set)
            rec["arm_constraint_fallback"] = True
        except Exception:
            pass
    # diagnostic: two distinct configs collapsing to one fingerprint
    rec["n_theoretical_configs"] = n_configs
    rec["n_fingerprint_collisions"] = n_configs - n_expected

    # DELFIN_EYE_THEORY_CHELATE_CHIRAL (30.09.2026, see _ligand_units): a system with a chelate is
    # read in the space of G x H orbits of admissible donor-to-vertex maps -- theory, every frame
    # and the crystal alike.  Without a chelate, or when the space cannot be built, the old space
    # stays (recorded in okey_fallback).
    _okey_mode = _okey_on() and any(len(_g0) >= 2 for _g0 in groups0)
    _units0 = None
    _units_cache: Dict[tuple, Optional[list]] = {}
    _seq0 = tuple(_a[0] for _a in atoms0)

    def _units_for(_at, _dn):
        _sq = tuple(_a[0] for _a in _at)
        _ck = (_sq, tuple(sorted(_dn)))
        if _ck not in _units_cache:
            if _sq == _seq0:
                _nbu = nb0
            elif _spec_per_order and _spec_by_seq.get(_sq) is not None:
                _nbu = _spec_by_seq[_sq]["nb"]
            else:
                _nbu = _nonmetal_graph(_at)
            try:
                _units_cache[_ck] = _ligand_units(_at, _dn, _nbu)
                if (_nbu is not nb0 and _units0 is not None and _chel_align_on()
                        and not (_spec_per_order and _spec_by_seq.get(_sq) is not None)):
                    # a frame whose graph came from distances: same ligand types as the theory
                    _units_cache[_ck] = (_align_units(_units_cache[_ck], _units0, _at)
                                         or _units_cache[_ck])
            except Exception:
                _units_cache[_ck] = None
        return _units_cache[_ck]

    def _frame_key(_at, _mi, _dn, _grp, _g, _dl, _nbs=None):
        if not _okey_mode:
            return _realized_fingerprint(_at, _mi, _dn, _grp, _g, _dl, _nbs)
        _u = _units_for(_at, _dn)
        if _u is None:
            return None, float("inf")
        return _realized_okey(_at, _mi, _dn, _g, _u, _nbs)

    if _okey_mode:
        try:
            _units0 = _units_for(atoms0, donors0)
            _ok0 = _theory_okeys(geom_key, _units0) if _units0 else set()
        except _OkeyTooLarge:
            _ok0 = None
            rec["okey_fallback"] = "too_many_maps"
        except Exception as _e:
            _ok0 = None
            rec["okey_fallback"] = f"{type(_e).__name__}: {_e}"
        if not _ok0:
            rec.setdefault("okey_fallback", "no_admissible_map")
            _okey_mode = False
        else:
            rec["isomer_space"] = "chelate_orbits"
            rec["n_expected_element_space"] = n_expected
            expected_set = set(_ok0)
            n_configs = n_expected = len(expected_set)
            rec["n_theoretical_configs"] = n_configs
            rec["n_fingerprint_collisions"] = 0

    # Stable chelate membership (keyed by donor atom index) derived ONCE from
    # the spec frame.  DELFIN emits the same atoms (same indices) in every
    # frame, only repositioned, so ligand membership is a constant of the
    # complex.  Re-clustering per frame would let geometric noise spuriously
    # merge two monodentate donors into a fake chelate (or split a chelate),
    # producing realized fingerprints with edges the theory never had.
    donor_to_ligand: Dict[int, int] = {}
    for gi, g in enumerate(groups0):
        for d in g:
            donor_to_ligand[d] = gi

    def _stable_groups(donors: List[int]) -> List[List[int]]:
        by_lig: Dict[int, List[int]] = defaultdict(list)
        for d in donors:
            by_lig[donor_to_ligand.get(d, -1 - d)].append(d)
        return [sorted(vs) for vs in by_lig.values()]

    # REALIZED fingerprints.
    # Residual gate (blindspot fix 2026-06-14): a frame whose donor cloud is so
    # distorted that its PER-DONOR Kabsch residual to the assigned ideal vertices
    # exceeds the calibrated physical floor (_RESID_FLOOR_PER_DONOR, = 45 deg
    # per-donor angular deviation) is NOT counted as realizing an isomer — it was
    # force-mapped, not realized.  Its residual is still recorded (so mean_resid
    # over ALL force-mapped frames stays comparable to the legacy value) and the
    # rejection is surfaced as n_frames_resid_rejected.
    # EYE PRIO 1 (User 2026-07-15): only TOPOLOGY-VALID frames may realize an isomer.  valid_fkeys is
    # eye.py's set of frame content keys with reals<3.0 (not broken); a frame whose key is absent is
    # topology-broken and must NOT count toward realized_set / the ccdc_isomer floor.  Env-gated ->
    # byte-identical when DELFIN_EYE_ISOMER_VALID_FRAME != 1 or when eye.py did not pass the set.
    _iso_valid_gate = (os.environ.get("DELFIN_EYE_ISOMER_VALID_FRAME") == "1" and valid_fkeys is not None)
    realized: List[tuple] = []
    realized_resids = []           # per-donor resids of KEPT (gated-in) frames
    all_resids_per_donor = []      # per-donor resids of EVERY mapped frame (diag)
    n_frames_bad_geom = 0
    n_frames_resid_rejected = 0
    n_frames_topo_invalid = 0
    # 2026-09-19 (diagnosis): DELFIN_EYE_ISO_TRACE=<file> appends one JSON line per system with
    # the per-frame fingerprint decision (status, named fp, per-donor resid) plus the crystal fp,
    # the geometry key and the expected set.  Pure observability -- nothing else changes.
    _iso_trace = os.environ.get("DELFIN_EYE_ISO_TRACE") or None
    _trace_fr: List[dict] = []
    _fi = -1
    _own_poly = os.environ.get("DELFIN_EYE_FRAME_OWN_POLYHEDRON", "0") == "1"
    _cio_on = _crystal_iso_own_on()
    _cio_main: List[tuple] = []    # (frame index, fp, resid) of the main realized loop
    _cio_cand: List[tuple] = []    # (frame index, resid on geom_key) of frames carrying the crystal fp
    n_frames_other_polyhedron = 0
    _other_poly_keys: List = []   # content keys of frames of another polyhedron
    for (_h, atoms), mi, donors in zip(frames, mi_list, donors_list):
        _fi += 1
        if _iso_valid_gate and _frame_content_key(atoms) not in valid_fkeys:
            n_frames_topo_invalid += 1
            if _iso_trace: _trace_fr.append({"i": _fi, "st": "topo_invalid"})
            continue
        if mi is None or len(donors) != cn:
            n_frames_bad_geom += 1
            if _iso_trace: _trace_fr.append({"i": _fi, "st": "bad_geom", "mi": mi, "nd": (len(donors) if donors else None)})
            continue
        groups = _stable_groups(donors)
        if _own_poly and geom_key is not None:
            try:
                _fg = _frame_geometry(atoms, mi, donors, cn)
            except Exception:
                _fg = None
            if _fg is not None and _fg != geom_key:
                n_frames_other_polyhedron += 1
                _other_poly_keys.append(_frame_content_key(atoms))
                if _iso_trace: _trace_fr.append({"i": _fi, "st": "other_polyhedron", "poly": _fg})
                continue
        fp, resid = _frame_key(atoms, mi, donors, groups, geom_key, donor_label)
        if fp is None:
            n_frames_bad_geom += 1
            if _iso_trace: _trace_fr.append({"i": _fi, "st": "no_fp"})
            continue
        resid_per_donor = resid / max(1, cn)
        all_resids_per_donor.append(resid_per_donor)
        if resid_per_donor > _RESID_FLOOR_PER_DONOR:
            # Force-mapped distortion — do NOT count it as a realized isomer.
            n_frames_resid_rejected += 1
            if _iso_trace: _trace_fr.append({"i": _fi, "st": "resid_rejected", "fp": _fp_to_named(fp), "rpd": round(resid_per_donor, 4)})
            continue
        realized.append(fp)
        realized_resids.append(resid)
        if _cio_on:
            _cio_main.append((_fi, fp, resid))
        if _iso_trace: _trace_fr.append({"i": _fi, "st": "ok", "fp": _fp_to_named(fp), "raw": str(fp), "rpd": round(resid_per_donor, 4), "don": [atoms[_d][0] for _d in donors], "mi": mi})
    realized_set = set(realized)
    if _own_poly:
        rec["n_frames_other_polyhedron"] = n_frames_other_polyhedron
        rec["other_polyhedron_fkeys"] = [_k for _k in _other_poly_keys if _k is not None]   # keys of frames of another polyhedron
    n_realized = len(realized_set)
    realized_in_expected = realized_set & expected_set

    # HARD COMPLETENESS FLOOR (User 2026-07-13): not every theoretical isomer is buildable (some are
    # sterically/geometrically forbidden -> a 'missing' there is NOT a defect), BUT the isomer that
    # actually crystallised MUST always be realisable.  Compute the CCDC structure's fingerprint the
    # SAME way and check membership in the build's realized set: False = a REAL, always-valid
    # completeness violation (we fail to build the isomer nature proves is buildable).
    if ccdc_xyz is not None:
        _cc_atoms = _read_first_frame(ccdc_xyz)
        if _cc_atoms is not None:
            _cc_fp = (_crystal_okey(_cc_atoms, geom_key, cn,
                                    os.environ.get("DELFIN_EYE_NH_STEREO", "0") == "1",
                                    _units0 if _chel_align_on() else None)
                      if _okey_mode else
                      _isomer_fp_of_frame(_cc_atoms, geom_key, cn, donor_label is not None))
            rec["ccdc_isomer_fp"] = _fp_to_named(_cc_fp) if _cc_fp else None
            if os.environ.get("DELFIN_EYE_NH_STEREO", "0") == "1":
                # N-H-AWARE floor: the crystal fp now carries the N-H fold signs, but the main realized_set
                # is sign-less (keeps completeness counting intact).  Build a DEDICATED N-H-aware built set
                # from the VALID frames so the crystal's FULL stereoisomer (coordination + N-H fold) must be
                # realised -- one crystal: coordination matched but the N-H fold did not -> the crystal isomer
                # is genuinely MISSING, which the coordination-only floor could not see.
                _built_nh = set()
                for _fi2, ((_h2, _at2), _mi2, _dn2) in enumerate(zip(frames, mi_list, donors_list)):
                    if _iso_valid_gate and _frame_content_key(_at2) not in valid_fkeys:
                        continue                              # topology-broken frame -> does not realize
                    if _mi2 is None or len(_dn2) != cn:
                        continue
                    _nbf = _nonmetal_graph(_at2)
                    # ══ FIX 3 (2026-09-04): THIS LOOP VIOLATES THE DOCTRINE
                    #    STATED EIGHTY LINES FURTHER UP (at `_stable_groups`):
                    #    "Re-clustering per frame would let geometric noise
                    #     spuriously merge two monodentate donors into a fake
                    #     chelate (or split a chelate), producing realized
                    #     fingerprints with edges the theory never had."
                    #    The two SIBLING loops obey it (the main realized loop
                    #    and the per-polyhedron loop use `_stable_groups`), this
                    #    one did not -- and it is the one that sets
                    #    `ccdc_isomer_realized`, the HARD completeness floor.
                    #    A frame with a stretched chelate arm yields an edgeless
                    #    fingerprint that can never match the crystal.
                    #    Default OFF -> byte-identical.
                    _grpf = (_stable_groups(_dn2)
                             if os.environ.get("DELFIN_EYE_STABLE_GROUPS_REALIZED",
                                               "0") == "1"
                             else _chelate_groups(_dn2, _nbf))
                    _dlf = _donor_env_types(_at2, _dn2, _nbf) if donor_label else None
                    _fnh, _rsnh = _frame_key(_at2, _mi2, _dn2, _grpf, geom_key, _dlf, _nbf)
                    if _fnh is not None and (_rsnh / max(1, cn)) <= _RESID_FLOOR_PER_DONOR:
                        _built_nh.add(_fnh)
                        if _cio_on and _cc_fp is not None and _fnh == _cc_fp:
                            _cio_cand.append((_fi2, _rsnh))
                rec["ccdc_isomer_realized"] = (_cc_fp in _built_nh) if _cc_fp is not None else None
            else:
                rec["ccdc_isomer_realized"] = (_cc_fp in realized_set) if _cc_fp is not None else None
                if _cio_on and _cc_fp is not None:
                    _cio_cand.extend((_f, _r) for _f, _p, _r in _cio_main if _p == _cc_fp)
            # NOT-KNOWN IS NOT NOT-BUILT (2026-08-01).  bool(_cc_fp is not None and ...) collapsed an
            # UNCOMPUTABLE crystal fingerprint into False -- reading as 'we fail to build the isomer
            # nature made'.  Measured on one builder A/B: of 35 ffree 'false' readings 12 were merely
            # uncomputable, of 26 legacy ones 18 were.  The honest floor is 148/171 = 86.5 % (ffree)
            # and 158/166 = 95.1 % (legacy), not 80.8 / 85.8 %, and the REAL misses are 23 vs 8 --
            # i.e. the gap this campaign has to close is 15 systems, not 9.
            # GATE-NEUTRAL BY CONSTRUCTION: the never-worse floor (loop.py, ccdc_isomer_lost) requires
            # the BASELINE `is True` and the candidate `is not True`.  A None baseline was False before
            # and is not-True now -- it never fired either way; a None candidate counts as a loss
            # exactly as False did.  This changes what we can READ, never what the gate DOES.
            rec["ccdc_isomer_fp_computable"] = bool(_cc_fp is not None)
            rec["ccdc_isomer_in_expected"] = (_cc_fp in expected_set) if _cc_fp is not None else None
            if _okey_mode:
                # the theory carries no stereocentre signs: membership is read sign-free
                _cc_fp0 = _crystal_okey(_cc_atoms, geom_key, cn, False,
                                        _units0 if _chel_align_on() else None)
                rec["ccdc_isomer_in_expected"] = (_cc_fp0 in expected_set) if _cc_fp0 is not None else None
    if _iso_trace:
        try:
            import json as _tj
            _ccf = None
            try:
                _ccf = {"fp": (_fp_to_named(_cc_fp) if _cc_fp else None), "raw": (str(_cc_fp) if _cc_fp else None)}
            except Exception:
                _ccf = None
            with open(_iso_trace, "a") as _tf:
                _tf.write(_tj.dumps({"rc": rec.get("refcode"), "geom_key": geom_key,
                                     "geom_source": rec.get("geom_source"), "cn": cn,
                                     "expected_raw": sorted(str(x) for x in expected_set),
                                     "expected_named": sorted(_fp_to_named(x) for x in expected_set),
                                     "realized_named": sorted(_fp_to_named(x) for x in realized_set),
                                     "realized_raw": sorted(str(x) for x in realized_set),
                                     "crystal": _ccf, "frames": _trace_fr}) + "\n")
        except Exception as _te:
            try:
                with open(_iso_trace, "a") as _tf:
                    _tf.write('{"rc": %r, "trace_error": %r}\n' % (rec.get("refcode"), str(_te)))
            except Exception:
                pass

    missing = sorted(expected_set - realized_set, key=str)
    extra = sorted(realized_set - expected_set, key=str)
    n_missing = len(missing)
    n_extra = len(extra)
    n_dup = len(realized) - n_realized
    # Honest coverage = fraction of EXPECTED isomers actually realized in 3D.
    # Uses the intersection as numerator so it is naturally bounded to [0,100];
    # extra realized fingerprints (n_realized > n_expected) are reported
    # separately as the enumerator-undercount / detector-distortion signal and
    # do NOT inflate coverage.
    coverage = (100.0 * len(realized_in_expected) / n_expected) if n_expected else 0.0

    # --- Truth-leak (b) fix: clamp n_expected to the Burnside monodentate maximum ----------
    # enumerate_chelate_configs' flexible kappa>=3 branch over-generates (every vertex subset,
    # pruned only later at realized-match time), so the THEORETICAL count can exceed the physical
    # maximum (one Ru CN6 complex, donor multiset AsAsCNOS -> n_expected 42 > octahedral max 30; a Ru complex
    # cannot have 42 CN6 isomers).  Chelation only ADDS constraints (linked arms, cis-only edges) vs
    # free monodentate donors, so the true isomer count can NEVER exceed count_isomers over the proper
    # rotation group for the donor ELEMENT multiset (Burnside, textbook-validated: Oh MABCDEF=30).  The
    # excess fingerprints are geometrically infeasible -> never realized (realized_in_expected counts
    # feasible frames only) -> all counted as 'missing', so clamping n_expected reduces n_missing by
    # exactly the same amount.  Silent when the enumeration is already <= the bound (min = no-op).
    # Two bounds, whichever is TIGHTER: (1) the picked geometry's own monodentate Burnside count
    # (fixes the flexible kappa>=3 over-enumeration), and (2) for CN6, the OCTAHEDRAL count -- a CN6
    # complex assigned the rare low-symmetry trigonal_prism is almost always a DISTORTED OCTAHEDRON,
    # and the trigonal-prism rotation group (order 6 vs octahedral 24) inflates the count with
    # arrangements that only exist under that low-symmetry reading (the same complex: trigonal_prism -> 42 vs
    # octahedral 15).  Real coordination isomerism at CN6 is octahedral, so the completeness target is
    # the chemically-dominant geometry.  Silent for genuine octahedra (min = no-op).
    # 30.09.2026: THE PREMISE "chelation only ADDS constraints" IS FALSE -- linking donors breaks
    # symmetry and creates isomers (M(AB)3: 4 > 2 = B(A3B3); M(en)3: Delta/Lambda merged to 1).
    # Under DELFIN_EYE_THEORY_CHELATE_CHIRAL a chelate system is read in the exact G x H orbit space
    # (_ligand_units / _theory_okeys) and this clamp is skipped.  Default OFF: unchanged below.
    try:
        _spec = _clamp_spec
        _bounds = [count_isomers(geom_key, _spec)]
        if cn == 6 and geom_key != "octahedron":
            _bounds.append(count_isomers("octahedron", _spec))
        _pos = [b for b in _bounds if b > 0]
        _mono_max = min(_pos) if _pos else 0
    except Exception:
        _mono_max = 0
    if 0 < _mono_max < n_expected and not _okey_mode:   # the orbit space is exact: no clamp
        rec["n_expected_raw"] = n_expected            # diagnostic: pre-clamp over-enumeration
        _drop = n_expected - _mono_max
        n_expected = _mono_max
        n_missing = max(0, n_missing - _drop)
        coverage = (100.0 * min(len(realized_in_expected), n_expected) / n_expected) if n_expected else 0.0

    # DELFIN_EYE_GATE_OWN_POLYHEDRON: the single-polyhedron reading of geom_key, kept only as the
    # fallback for an own polyhedron that gets no cell below (never observed on a champion reading: 5385/5385 have one).
    _own_single = (geom_key, n_expected, min(len(realized_in_expected), n_expected), n_missing)
    # ===== COMPLETENESS TARGET OVER *ALL* CN-ALLOWED POLYHEDRA =================================
    # (EYE_POLYA_ALL_POLYHEDRA, default 1; =0 reproduces the single-polyhedron reading exactly.)
    #
    # The target used to be conditioned on the polyhedron the BUILD happened to make
    # (`geom_key = _pick_geometry(frames, ...)`), and the manifold_gate charges 2 * n_isomers_missing.
    # That inverts the incentive: a manifold that only builds the tetrahedron reports
    # n_expected=1, missing=0 -- full marks -- while the whole square-planar branch with its cis/trans
    # isomers never existed (one system: build T-4, crystal SS-4, coverage 100%).  Worse, a construction
    # fix that ADDS the missing polyhedron RAISES n_expected and therefore the gate: the loop would
    # punish exactly the fix we need.  Goodhart, not in the gate but in the TARGET.
    #
    # A stereo-fingerprint is polyhedron-specific (frames are Kabsch-mapped onto that polyhedron's
    # reference vertices and canonicalised under ITS rotation group), so the sets cannot simply be
    # unioned.  Instead every CN-allowed polyhedron contributes its own expected set and its own
    # realized set; a frame passes the residual floor for at most the polyhedron it actually is.
    # Totals are sums.  Adding a polyhedron can then only RAISE realized, never raise expected.
    _rie_total = len(realized_in_expected)
    rec["per_polyhedron"] = {geom_key: {"expected": n_expected,
                                        "realized": len(realized_in_expected)}}
    if int(os.environ.get("EYE_POLYA_ALL_POLYHEDRA", "1")):
        # TWO HOLES IN MY OWN FIRST VERSION OF THIS BLOCK, both found by re-reading it:
        #
        # (a) DOUBLE CREDIT.  Each polyhedron probed the same frames independently, so a distorted
        #     CN4 frame could pass the residual floor for T-4 AND for SS-4 and be counted as realizing
        #     an isomer TWICE.  Completeness would look better than it is -- the permissive direction,
        #     the dangerous one.  A frame IS one polyhedron: assign it exclusively to its best fit
        #     (lowest per-donor residual, below the floor).  The realized sets are then disjoint by
        #     construction and a frame can never be spent twice.
        #
        # (b) ARBITRARY CLAMP.  The Burnside bound was applied by TRUNCATING the expected set in
        #     string order, which can discard exactly the fingerprints that were realized.  The
        #     original clamps the COUNT and leaves the set intact.  Do the same, per polyhedron.
        _geoms = [geom_key] + sorted(g for g in CN_TO_GEOM_KEYS.get(cn, [])
                                     if g != geom_key and g in _GEOM_REF and len(_GEOM_REF[g]) == cn)
        _geoms = _plausible_geoms(cn, _geoms, _dcount_of_smiles(smiles))
        _exp_by, _cap_by, _real_by = {}, {}, {}
        for _g in _geoms:
            try:
                if _okey_mode:
                    _theo_g = list(_theory_okeys(_g, _units0))
                    if not _theo_g:                # no admissible map on this polyhedron
                        continue
                else:
                    _theo_g, _ = _theoretical_fingerprints(_g, ligand_specs, ligand_arm_elem)
            except _OkeyTooLarge:
                continue
            except Exception:
                continue
            _exp_by[_g] = set(_theo_g)
            _cap_by[_g] = len(_exp_by[_g])
            try:                                   # clamp the COUNT, never the SET
                _bg = 0 if _okey_mode else count_isomers(_g, _clamp_spec)
                if 0 < _bg < _cap_by[_g]:
                    _cap_by[_g] = _bg
            except Exception:
                pass
            _real_by[_g] = set()

        _cells_valid_gate = (_iso_valid_gate and os.environ.get("DELFIN_EYE_POLY_CELLS_VALID_FRAME", "0") == "1")
        for (_h2, _at2), _mi2, _dn2 in zip(frames, mi_list, donors_list):
            # 2026-09-25: the per-polyhedron cell accounting re-walked EVERY frame without the
            # topology-valid gate the main realized loop applies (valid_fkeys): a hard, topology-broken
            # frame could realise an expected isomer here and the row read n_realized_in_expected 2 where
            # the gated loop saw 1 (one system: 76 of 78 frames hard; the clean gate then 'lost' that isomer,
            # 12 false isomers_lost in one revalidation run).  Under DELFIN_EYE_POLY_CELLS_VALID_FRAME=1 the
            # same gate holds in this loop.  Default 0 = byte-identical.
            if _cells_valid_gate and _frame_content_key(_at2) not in valid_fkeys:
                continue
            if _mi2 is None or len(_dn2) != cn:
                continue
            _grp = _stable_groups(_dn2)
            _best = None                            # (resid_per_donor, geometry, fingerprint)
            for _g in _exp_by:
                _fp2, _rs2 = _frame_key(_at2, _mi2, _dn2, _grp, _g, donor_label)
                if _fp2 is None:
                    continue
                _r = _rs2 / max(1, cn)
                if _r > _RESID_FLOOR_PER_DONOR:
                    continue
                if _best is None or _r < _best[0]:
                    _best = (_r, _g, _fp2)
            if _best is not None:
                _real_by[_best[1]].add(_best[2])    # exclusive: one frame, one polyhedron

        n_expected = _rie_total = n_missing = 0
        rec["per_polyhedron"] = {}
        for _g in _exp_by:
            _rie_g = min(len(_real_by[_g] & _exp_by[_g]), _cap_by[_g])
            rec["per_polyhedron"][_g] = {"expected": _cap_by[_g], "realized": _rie_g}
            n_expected += _cap_by[_g]
            _rie_total += _rie_g
            n_missing += max(0, _cap_by[_g] - _rie_g)
        coverage = (100.0 * _rie_total / n_expected) if n_expected else 0.0
    rec["polyhedra_considered"] = sorted(rec["per_polyhedron"])
    # DELFIN_EYE_CRYSTAL_ISO_OWN_POLYHEDRON (09.10.2026): a frame realises the crystal's isomer
    # only if the crystal's polyhedron (geom_key, on which the crystal fingerprint is read) is the frame's
    # own -- lowest per-donor residual over the same candidate polyhedra as the cells above (ties go to
    # geom_key, as there: it is iterated first and only a strictly lower residual displaces it).
    if _cio_on and rec.get("ccdc_isomer_realized") is True:
        _cio_geoms = list(_exp_by) if int(os.environ.get("EYE_POLYA_ALL_POLYHEDRA", "1")) else []
        if not _cio_geoms:
            _cio_geoms = _plausible_geoms(
                cn, [geom_key] + sorted(g for g in CN_TO_GEOM_KEYS.get(cn, [])
                                        if g != geom_key and g in _GEOM_REF and len(_GEOM_REF[g]) == cn),
                _dcount_of_smiles(smiles))
        _cio_other = [g for g in _cio_geoms if g != geom_key]
        _cio_own_frames = 0
        for _cfi, _crs in _cio_cand:
            _cr0 = _crs / max(1, cn)
            (_ch, _cat), _cmi, _cdn = frames[_cfi], mi_list[_cfi], donors_list[_cfi]
            _cgrp = _stable_groups(_cdn)
            _won = True
            for _g in _cio_other:
                try:
                    _fpg, _rsg = _frame_key(_cat, _cmi, _cdn, _cgrp, _g, donor_label)
                except Exception:
                    continue
                if _fpg is None:
                    continue
                _rg = _rsg / max(1, cn)
                if _rg <= _RESID_FLOOR_PER_DONOR and _rg < _cr0:
                    _won = False
                    break
            if _won:
                _cio_own_frames += 1
        rec["ccdc_isomer_realized_forcemap"] = True
        rec["ccdc_isomer_n_frames_own"] = _cio_own_frames
        rec["ccdc_isomer_realized"] = _cio_own_frames > 0
    # ===== THE SYSTEM'S OWN POLYHEDRON (30.09.2026, user decision; DELFIN_EYE_GATE_OWN_POLYHEDRON) =====
    # The landing gate and the paper's completeness metric read the isomers of ONE polyhedron: the one
    # the system actually is.  Side polyhedra (a prism beside an octahedron, SPY beside TBP) stay in
    # `per_polyhedron` and are reported, never judged.  DEFINITION of "own":
    #   (1) a crystal file exists and its donor cloud classifies at this CN (_crystal_geometry: best
    #       CShM over the CN candidates, cn nearest heavy atoms under DELFIN_EYE_CRYSTAL_GEOM_NEAREST)
    #       -> the CRYSTAL's polyhedron.  Under DELFIN_EYE_SPEC_FROM_GRAPH that is geom_key already
    #       (geom_source = crystal); without it geom_key came from the frame vote and the crystal's
    #       polyhedron is read here, used if it has a cell.
    #   (2) otherwise (no crystal, or it does not classify) -> geom_key from the frame vote: the modal
    #       best-fit polyhedron of the build frames (_pick_geometry; valid frames only under
    #       DELFIN_EYE_GEOM_VOTE_VALID_ONLY) -- the polyhedron of the built main frames.
    #   The own cell's REALIZED count is the exclusive best-fit assignment of the all-polyhedra block
    #   (a frame that is a prism does not realise an octahedral isomer).  If the own polyhedron has no
    #   cell at all (no admissible map / enumeration failed), the single-polyhedron reading of geom_key
    #   computed before that block is used and the source says so.
    _own_poly, _own_src = geom_key, (rec.get("geom_source") or "frame_vote")
    if _gate_own_on() and rec.get("geom_source") != "crystal" and ccdc_xyz is not None:
        try:
            _cc0o = _read_first_frame(ccdc_xyz)
            _cgo = _crystal_geometry(_cc0o, cn) if _cc0o is not None else None
        except Exception:
            _cgo = None
        if _cgo is not None and _cgo in rec["per_polyhedron"]:
            _own_poly, _own_src = _cgo, "crystal"
    # 30.09.2026 (DELFIN_EYE_THEORY_CHELATE_CHIRAL): n_expected is the SUM over every CN-plausible
    # polyhedron (EYE_POLYA_ALL_POLYHEDRA); the gate keeps reading it.  The count of the system's
    # OWN polyhedron (the crystal's, else the frame vote) is reported beside it, so a reader can
    # quote "4 octahedral stereoisomers" instead of "6 = 4 octahedral + 2 prismatic".
    if _okey_on():
        _pp = rec["per_polyhedron"].get(_own_poly, {})
        rec["theory_chelate_chiral"] = {
            "isomer_space": "chelate_orbits" if _okey_mode else "element",
            "primary_polyhedron": _own_poly,
            "n_expected_primary": _pp.get("expected"),
            "n_realized_primary": _pp.get("realized"),
            "n_expected_sum": n_expected,
            "per_polyhedron": rec["per_polyhedron"],
        }
    if _gate_own_on():
        # the all-polyhedra sums are REPORTED under their own names; n_expected / n_realized_in_expected /
        # n_missing / coverage_pct -- the fields every gate term reads -- become the own polyhedron's.
        rec["n_expected_all_polyhedra"] = n_expected
        rec["n_realized_all_polyhedra"] = _rie_total
        rec["n_missing_all_polyhedra"] = n_missing
        rec["coverage_pct_all_polyhedra"] = round(coverage, 2)
        _cell = rec["per_polyhedron"].get(_own_poly)
        if _cell is not None:
            _e_o, _r_o = int(_cell["expected"]), int(_cell["realized"])
            _m_o = max(0, _e_o - _r_o)
            _scope = "own_polyhedron"
        else:
            _own_poly, _e_o, _r_o, _m_o = _own_single
            _scope = "own_polyhedron_single_reading"
        n_expected, _rie_total, n_missing = _e_o, _r_o, _m_o
        coverage = (100.0 * _r_o / _e_o) if _e_o else 0.0
        rec["isomer_gate_scope"] = _scope
        rec["isomer_gate_polyhedron"] = _own_poly
        rec["isomer_gate_polyhedron_source"] = _own_src

    rec["status"] = "ok"
    rec["n_expected"] = n_expected
    rec["n_realized_distinct"] = n_realized
    rec["n_realized_in_expected"] = _rie_total
    rec["n_missing"] = n_missing
    rec["n_duplicate_labels"] = n_dup
    rec["n_extra_realized"] = n_extra
    rec["n_frames_bad_geometry"] = n_frames_bad_geom
    rec["coverage_pct"] = round(coverage, 2)
    rec["mean_resid"] = round(float(np.mean(realized_resids)), 4) \
        if realized_resids else None
    # --- Residual-gate honest keys (blindspot fix 2026-06-14) ----------------
    # n_frames_resid_rejected = frames force-mapped onto the polyhedron whose
    # per-donor residual exceeded the physical floor (NOT counted as realized).
    # mean_resid_per_donor / max_resid_per_donor are the gate-comparable, CN-
    # normalised residual stats over EVERY mapped frame (the legacy mean_resid is
    # an un-normalised sum-of-squares over kept frames only — both retained).
    rec["n_frames_resid_rejected"] = n_frames_resid_rejected
    rec["resid_floor_per_donor"] = round(_RESID_FLOOR_PER_DONOR, 4)
    rec["mean_resid_per_donor"] = round(float(np.mean(all_resids_per_donor)), 4) \
        if all_resids_per_donor else None
    rec["max_resid_per_donor"] = round(float(np.max(all_resids_per_donor)), 4) \
        if all_resids_per_donor else None
    rec["expected_fingerprints"] = [_fp_to_named(fp) for fp in
                                     sorted(expected_set, key=str)]
    rec["realized_fingerprints"] = [
        f"{_fp_to_named(fp)} x{ct}"
        for fp, ct in sorted(Counter(realized).items(), key=lambda x: str(x[0]))]
    rec["missing_fingerprints"] = [_fp_to_named(fp) for fp in missing]
    rec["extra_fingerprints"] = [_fp_to_named(fp) for fp in extra]
    return rec


# ----------------------------------------------------------------------- #
# Multiprocessing worker
# ----------------------------------------------------------------------- #
_W_ARCHIVE: Optional[Path] = None
_W_LOOKUP: Dict[str, str] = {}


def _winit(archive: str, lookup: Dict[str, str]) -> None:
    global _W_ARCHIVE, _W_LOOKUP
    _W_ARCHIVE = Path(archive)
    _W_LOOKUP = lookup


def _wrun(fname: str) -> dict:
    f = _W_ARCHIVE / fname
    label = label_from_filename(fname)
    smi = _W_LOOKUP.get(label, "")
    cls = ""
    try:
        cls = class_of(fname, smi)
    except Exception:
        cls = "unknown"
    try:
        return analyse_complex(f, smiles=smi, class_str=cls)
    except Exception as e:
        return {"file": fname, "status": "worker_error",
                "error": f"{type(e).__name__}: {e}"}


# ----------------------------------------------------------------------- #
# Archive sweep + summary
# ----------------------------------------------------------------------- #
def scan_archive(archive: Path, lookup: Dict[str, str],
                 output: Optional[Path] = None,
                 summary: Optional[Path] = None,
                 procs: int = 30, sample: int = 0,
                 limit: int = 0, seed: int = 0) -> dict:
    files = sorted(f for f in archive.glob("*.xyz") if f.stat().st_size > 0)
    if sample and sample < len(files):
        import random
        rng = random.Random(seed)
        files = sorted(rng.sample(files, sample), key=lambda p: p.name)
    if limit:
        files = files[:limit]
    n_total = len(files)

    if output is None:
        output = archive.parent / f"{archive.name}_isomer_coverage.jsonl"

    names = [f.name for f in files]
    records: List[dict] = []
    if procs > 1 and n_total > procs:
        ctx = mp.get_context("fork")
        with ctx.Pool(procs, initializer=_winit,
                      initargs=(str(archive), lookup)) as pool:
            for r in pool.imap_unordered(_wrun, names, chunksize=8):
                records.append(r)
    else:
        _winit(str(archive), lookup)
        for nm in names:
            records.append(_wrun(nm))

    records.sort(key=lambda r: r.get("file", ""))
    with output.open("w") as fh:
        for r in records:
            fh.write(json.dumps(r) + "\n")

    summ = summarize(records, archive, output)
    if summary is None:
        summary = archive.parent / f"{archive.name}_isomer_coverage_summary.json"
    with summary.open("w") as fh:
        json.dump(summ, fh, indent=2)
    summ["_summary_path"] = str(summary)
    summ["_jsonl_path"] = str(output)
    return summ


def summarize(records: List[dict], archive: Path, output: Path) -> dict:
    status_counts: Counter = Counter(r.get("status", "?") for r in records)
    ok = [r for r in records if r.get("status") == "ok"]
    multi = [r for r in ok if r.get("n_expected", 0) > 1]

    n_multi = len(multi)
    n_collapsed = sum(1 for r in multi
                      if r["n_realized_distinct"] < r["n_expected"])
    covs = [r["coverage_pct"] for r in multi]
    mean_cov = round(sum(covs) / len(covs), 2) if covs else None
    # also over ALL ok (including single-expected)
    covs_all = [r["coverage_pct"] for r in ok]
    mean_cov_all = round(sum(covs_all) / len(covs_all), 2) if covs_all else None

    # coverage distribution buckets (over multi-isomer complexes)
    buckets = {"=100": 0, "[80,100)": 0, "[50,80)": 0, "[1,50)": 0, "=0_above_realized": 0}
    for r in multi:
        c = r["coverage_pct"]
        if c >= 100:
            buckets["=100"] += 1
        elif c >= 80:
            buckets["[80,100)"] += 1
        elif c >= 50:
            buckets["[50,80)"] += 1
        elif c > 0:
            buckets["[1,50)"] += 1
        else:
            buckets["=0_above_realized"] += 1

    # extras (enumerator under-count signal)
    extras = [r for r in ok if r.get("n_extra_realized", 0) > 0]

    # worst classes: by metal, by CN, by chelate-count
    def _class_stats(keyfn):
        agg: Dict[str, List[float]] = defaultdict(list)
        col: Dict[str, int] = defaultdict(int)
        for r in multi:
            k = keyfn(r)
            agg[k].append(r["coverage_pct"])
            if r["n_realized_distinct"] < r["n_expected"]:
                col[k] += 1
        out = []
        for k, lst in agg.items():
            out.append({
                "key": k,
                "n": len(lst),
                "mean_coverage_pct": round(sum(lst) / len(lst), 2),
                "frac_collapsed": round(col[k] / len(lst), 3),
            })
        out.sort(key=lambda d: (d["mean_coverage_pct"], -d["n"]))
        return out

    by_metal = _class_stats(lambda r: r.get("metal", "?"))
    by_cn = _class_stats(lambda r: f"CN{r.get('cn', '?')}")
    by_chel = _class_stats(lambda r: f"{r.get('n_chelate', 0)}chel")
    by_geom = _class_stats(lambda r: r.get("geometry", "?"))

    # most-common missing fingerprint names
    miss_counter: Counter = Counter()
    for r in multi:
        for nm in r.get("missing_fingerprints", []):
            miss_counter[nm] += 1

    # --- Skipped-class surfacing (blindspot fix 2026-06-14) ------------------
    # hapto/pi complexes are status="hapto_skip" and silently drop out of the
    # coverage aggregate, biasing the mean toward easy sigma-only complexes.
    # Surface the skip tally explicitly so the headline coverage is read in the
    # context of what was NOT scored.  n_hapto_skip is the eta-n/pi exclusion;
    # frac_ok_of_scannable = fraction of metal-bearing files that produced an OK
    # coverage record (1 - the silent attrition rate).
    n_hapto_skip = int(status_counts.get("hapto_skip", 0))
    n_no_geom = int(status_counts.get("no_geometry_for_cn", 0))
    n_enum_err = int(status_counts.get("enum_error", 0))
    n_cn_unstable = int(status_counts.get("cn_unstable", 0))
    n_metal_files = sum(v for k, v in status_counts.items()
                        if k not in ("no_metal", "parse_error", "empty",
                                     "no_donors", "worker_error"))
    # --- Residual-gate aggregate (blindspot fix 2026-06-14) -----------------
    n_resid_rej_total = sum(int(r.get("n_frames_resid_rejected", 0) or 0)
                            for r in ok)
    n_files_resid_rej = sum(1 for r in ok
                            if (r.get("n_frames_resid_rejected", 0) or 0) > 0)
    maxres = [r["max_resid_per_donor"] for r in ok
              if isinstance(r.get("max_resid_per_donor"), (int, float))]

    return {
        "archive": str(archive),
        "jsonl": str(output),
        "n_files": len(records),
        "status_counts": dict(status_counts),
        "n_hapto_skip": n_hapto_skip,
        "n_no_geometry_for_cn": n_no_geom,
        "n_enum_error": n_enum_err,
        "n_cn_unstable": n_cn_unstable,
        "n_metal_files": n_metal_files,
        "frac_ok_of_metal_files": (round(len(ok) / n_metal_files, 4)
                                   if n_metal_files else None),
        "resid_floor_per_donor": round(_RESID_FLOOR_PER_DONOR, 4),
        "n_frames_resid_rejected_total": n_resid_rej_total,
        "n_files_with_resid_rejection": n_files_resid_rej,
        "max_resid_per_donor_p95": (round(float(np.percentile(maxres, 95)), 4)
                                    if maxres else None),
        "n_ok": len(ok),
        "n_multi_isomer": n_multi,
        "n_multi_collapsed": n_collapsed,
        "frac_multi_collapsed": round(n_collapsed / n_multi, 4) if n_multi else None,
        "mean_coverage_pct_multi": mean_cov,
        "mean_coverage_pct_all_ok": mean_cov_all,
        "coverage_buckets_multi": buckets,
        "n_with_extra_realized": len(extras),
        "extra_examples": [{"file": r["file"], "metal": r.get("metal"),
                            "cn": r.get("cn"),
                            "extra": r.get("extra_fingerprints")}
                           for r in extras[:25]],
        "worst_by_metal": by_metal[:20],
        "worst_by_cn": by_cn,
        "worst_by_chelate_count": by_chel,
        "worst_by_geometry": by_geom,
        "top_missing_fingerprints": miss_counter.most_common(25),
    }


# ----------------------------------------------------------------------- #
# Self-validation on one multi-frame file
# ----------------------------------------------------------------------- #
def validate_file(xyz_path: str, expect: Optional[str] = None) -> int:
    """Run the detector on ONE multi-frame XYZ (``--validate FILE``) and print the
    record.  ``expect`` = "EXPECTED/REALIZED/MISSING" checks the three counts
    against a known ground truth (the detector was developed on a reference
    build with 8 expected / 5 realized / 3 missing isomers and 3 duplicate
    frames); without it the check passes when the record has status ``ok``."""
    p = Path(xyz_path)
    if not p.exists():
        print(f"validation file not found at {p}", file=sys.stderr)
        return 2
    rec = analyse_complex(p, smiles=p.stem,
                          class_str="sigma")
    print(f"=== {p.stem} validation ===")
    for k in ["file", "metal", "cn", "geometry", "n_chelate",
              "n_monodentate", "n_frames", "n_expected",
              "n_realized_distinct", "n_missing", "n_duplicate_labels",
              "n_extra_realized", "coverage_pct"]:
        print(f"  {k:<22} {rec.get(k)}")
    print("  expected_fingerprints:")
    for s in rec.get("expected_fingerprints", []):
        print(f"      {s}")
    print("  realized_fingerprints:")
    for s in rec.get("realized_fingerprints", []):
        print(f"      {s}")
    print("  MISSING:")
    for s in rec.get("missing_fingerprints", []):
        print(f"      {s}")
    if expect:
        try:
            e_exp, e_real, e_miss = (int(x) for x in expect.split("/"))
        except ValueError:
            print(f"--expect must be EXPECTED/REALIZED/MISSING, got {expect!r}", file=sys.stderr)
            return 2
        ok = (rec.get("n_expected") == e_exp and rec.get("n_realized_distinct") == e_real
              and rec.get("n_missing") == e_miss)
        print(f"\n  GROUND-TRUTH {expect}: {'PASS' if ok else 'FAIL'}")
    else:
        ok = rec.get("status") == "ok"
        print(f"\n  status ok: {'PASS' if ok else 'FAIL'}")
    return 0 if ok else 1


# ----------------------------------------------------------------------- #
# CLI
# ----------------------------------------------------------------------- #
def main(argv: Optional[List[str]] = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("archive", nargs="?", help="archive dir of multi-frame XYZ")
    ap.add_argument("--output", type=Path, default=None)
    ap.add_argument("--summary", type=Path, default=None)
    ap.add_argument("--procs", type=int, default=30)
    ap.add_argument("--sample", type=int, default=0)
    ap.add_argument("--limit", type=int, default=0)
    ap.add_argument("--seed", type=int, default=0)
    ap.add_argument("--smiles-pool", default="",
                    help="comma-separated LABEL|SMILES pool files")
    ap.add_argument("--validate", default=None, metavar="FILE",
                    help="run the detector on ONE multi-frame XYZ and print the record")
    ap.add_argument("--expect", default=None, metavar="EXP/REAL/MISS",
                    help="with --validate: expected n_expected/n_realized_distinct/n_missing")
    args = ap.parse_args(argv)

    if args.validate:
        return validate_file(args.validate, args.expect)
    if not args.archive:
        ap.error("archive required (or --validate FILE)")

    lookup: Dict[str, str] = {}
    if args.smiles_pool:
        lookup = load_pool([Path(p) for p in args.smiles_pool.split(",")])

    arc = Path(args.archive)
    if not arc.is_dir():
        print(f"ERROR: {arc} not a directory", file=sys.stderr)
        return 2

    summ = scan_archive(arc, lookup, output=args.output, summary=args.summary,
                        procs=args.procs, sample=args.sample, limit=args.limit,
                        seed=args.seed)

    print("=== isomer-coverage summary ===")
    for k in ["archive", "n_files", "n_ok", "n_multi_isomer",
              "n_multi_collapsed", "frac_multi_collapsed",
              "mean_coverage_pct_multi", "mean_coverage_pct_all_ok",
              "n_with_extra_realized"]:
        print(f"  {k:<26} {summ.get(k)}")
    print(f"  status_counts: {summ.get('status_counts')}")
    print(f"  coverage_buckets_multi: {summ.get('coverage_buckets_multi')}")
    print("  worst-by-CN:")
    for d in summ.get("worst_by_cn", []):
        print(f"      {d['key']:<8} n={d['n']:<5} meanCov={d['mean_coverage_pct']:<6} "
              f"fracCollapse={d['frac_collapsed']}")
    print("  worst-by-chelate-count:")
    for d in summ.get("worst_by_chelate_count", []):
        print(f"      {d['key']:<8} n={d['n']:<5} meanCov={d['mean_coverage_pct']:<6} "
              f"fracCollapse={d['frac_collapsed']}")
    print("  worst-by-metal (top 12):")
    for d in summ.get("worst_by_metal", [])[:12]:
        print(f"      {d['key']:<4} n={d['n']:<5} meanCov={d['mean_coverage_pct']:<6} "
              f"fracCollapse={d['frac_collapsed']}")
    print(f"  jsonl: {summ.get('_jsonl_path')}")
    print(f"  summary: {summ.get('_summary_path')}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
