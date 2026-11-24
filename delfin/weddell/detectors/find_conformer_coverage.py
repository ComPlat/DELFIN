#!/usr/bin/env python3
"""find_conformer_coverage.py — HONEST 3D-realized ring-CONFORMER coverage.

This is the SECOND axis of completeness, the analogue of
``find_isomer_coverage.py`` (coordination-stereoisomer coverage) but for ring
PUCKER.  ``find_isomer_coverage.py`` asks "of the expected coordination
stereoisomers, which are realized as distinct 3D geometries?".  This detector
asks the orthogonal question: "of the flexible saturated rings DELFIN emits
(cyclohexyl, piperidinyl, sugar, ...), are their pucker conformations actually
SAMPLED across the emitted frames, or are they all FROZEN in a single pucker
family (e.g. one reference complex with six cyclohexyl rings: ALL chair in ALL
7 frames)?".

No metric currently measures this.  Eye-validation found DELFIN emits all-chair
for that 6-cyclohexyl-ring complex while the boat / twist-boat / etc.
families are physically accessible and never realized — a silent conformer-
completeness gap.

Method (per complex, XYZ-only, no SMILES required)
---------------------------------------------------
1.  Ring perception on the HEAVY-ATOM graph (covalent-radius bonds, frame 0
    connectivity which is constant across frames since DELFIN repositions the
    SAME atoms).  Minimal rings (SSSR-like) of size 4..7 are kept.
2.  Each ring is classified as FLEXIBLE or rigid:
      * AROMATIC / planar rings (all ring atoms sp2-flat, max out-of-plane
        deviation small) have NO pucker DOF -> skipped.
      * Rings containing a metal (chelate rings) are skipped (different DOF;
        handled by the coordination axis).
      * Remaining saturated rings of size 4..7 are flexible.
3.  Per FRAME, every flexible ring is parametrised by the rigorous
    Cremer-Pople (1975) puckering coordinates computed from the ACTUAL 3D
    ring-atom positions (mean plane -> signed z_j -> amplitude/phase
    (q_m, phi_m); 6-rings -> the (Q, theta, phi) sphere).  The CP coordinates
    are mapped to a canonical pucker LABEL:
      * 6-ring:  chair (theta<~50 or >~130 deg), boat / twist-boat
                 (theta ~90, by phi band), half-chair / envelope intermediate.
      * 5-ring:  envelope / twist (by the phase phi_2 band) or near-planar.
      * 4/7-ring: planar / puckered / twist by amplitude + phase.
    The label is REDUCED to its pucker FAMILY (chair / boat / twist-boat /
    half-chair-or-envelope / planar) — the chemically meaningful equivalence
    class.
4.  The frame's conformer-fingerprint = the canonicalised multiset of per-ring
    pucker families (sorted, so ring-ordering / ring-equivalence does not
    matter).  Realized set = distinct fingerprints across emitted frames.
5.  Honest reporting (NO fabricated single "theoretical" count — ring-pucker
    space is large and continuous; we report defensible DIVERSITY + a COLLAPSE
    flag that directly captures the all-chair failure above):
      * ``n_realized_conformers``  = distinct frame fingerprints
      * ``n_frames``
      * ``pucker_family_diversity`` = total number of distinct (ring -> family)
        states observed pooled over all rings & frames (how many pucker
        families are explored at all)
      * ``per_ring`` breakdown: for each flexible ring the set of families it
        visits across frames, and ``n_families`` for it.
      * ``all_rings_single_family`` (bool) = COLLAPSE flag: every flexible ring
        stayed in exactly ONE pucker family across ALL frames (the frozen
        all-chair signature).
      * A coverage-style ratio is emitted ONLY where defensible: per ring,
        ``families_realized / families_accessible`` where
        ``families_accessible`` is the small, well-established count of
        meaningfully-distinct low-energy pucker families for that ring type
        (6-ring: 2 = {chair, boat/twist-boat-basin}; conservative).  This is
        clearly labelled ``accessible_family_floor`` — a LOWER bound on what a
        flexible ring should explore, not a fake exact theoretical number.

Honesty
-------
We do NOT claim a single exact "theoretical conformer count".  The defensible
signal is: (a) the COLLAPSE flag (all rings frozen in one family = the gap), and
(b) the realized family diversity.  The accessible-family floor (>=2 for a
flexible 6/5/7-ring) is a conservative lower bound used only to compute a
collapse ratio, never an overclaimed exact count.

CCDC licence: the per-complex JSONL carries filenames (reference ids) and
DERIVED numbers only — no raw crystal coordinates.  Keep the JSONL in a private
location, never commit it to a public repo.

CLI
---
    python find_conformer_coverage.py <archive_dir> [--output OUT.jsonl]
        [--summary OUT_summary.json] [--procs N] [--sample N] [--limit N]
        [--validate-collapse FILE.xyz] [--self-test]
"""
from __future__ import annotations

import argparse
import json
import math
import multiprocessing as mp
import os
import sys
from collections import Counter, defaultdict
from pathlib import Path
from typing import Dict, List, Optional, Sequence, Tuple

import numpy as np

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
# Constants
# ----------------------------------------------------------------------- #
METALS = set("Sc Ti V Cr Mn Fe Co Ni Cu Zn "
             "Y Zr Nb Mo Tc Ru Rh Pd Ag Cd "
             "Hf Ta W Re Os Ir Pt Au Hg "
             "La Ce Pr Nd Pm Sm Eu Gd Tb Dy Ho Er Tm Yb Lu "
             "Li Na K Rb Cs Be Mg Ca Sr Ba Al Ga In Sn Pb Sb Bi".split())

# Covalent radii (Angstrom) for heavy-atom bond perception.  Pyykko single-bond
# radii; generous enough for ring perception, tight enough to avoid through-space
# false bonds.
COV_R = {
    "H": 0.31, "B": 0.84, "C": 0.76, "N": 0.71, "O": 0.66, "F": 0.57,
    "Si": 1.11, "P": 1.07, "S": 1.05, "Cl": 1.02, "As": 1.21, "Se": 1.20,
    "Br": 1.20, "I": 1.39, "Sb": 1.39, "Te": 1.38, "B,": 0.84,
}
COV_DEFAULT = 1.10
BOND_TOL = 0.45   # Angstrom slack on (r_i + r_j)

# ===== THE EYE ONLY SEES RINGS UP TO SIZE 7 (2026-08-26) =========================
#
# This line is a MEASUREMENT LIMIT, not chemistry.  A 400-system chair-reach
# summary confirms it: `ring_size_stats` has entries exclusively for 4/5/6/7.
#
# ⚠ WHY THIS BLOCKS THE PUCKERING.  Since 2026-08-26 the builder can, under
#   `DELFIN_FFFREE_PUCKER_SPACE`, pucker ANY ring size from 4 upwards -- crown
#   ethers, calixarenes, porphyrinoids, large chelate rings.  If it puckers a
#   16- or 21-ring, the eye does NOT measure it: the ring drops out of the ring
#   list beforehand.  An A/B would then see zero effect and book the mechanism
#   as ineffective -- a NULL MEASUREMENT that looks like a verdict.  Exactly the
#   construction on which this campaign has carried a wrong number several times.
#
# ⛔ Default unchanged (4,5,6,7) -> byte-identical.  Raise it ONLY through the
#   environment variable, and then the width is recorded in the log.
# 🔑 AND THE DENOMINATOR IS ALWAYS COUNTED: `n_rings_over_window` says how many
#   rings the window limit discarded -- also at the default.  Without this number
#   "no large rings present" could not be told apart from "nobody looked",
#   and that is the same mistake as in the earlier fire census of 2026-08-14.
_RING_MAX = 7
try:
    _RING_MAX = max(4, int(os.environ.get("DELFIN_EYE_RING_SIZE_MAX", "7") or 7))
except Exception:
    _RING_MAX = 7
RING_SIZES = tuple(range(4, _RING_MAX + 1))

# Upper limit up to which rings are SEARCHED at all, to obtain the denominator.
# Deliberately higher than the window: only then can one count what the window
# discards.  The BFS runs per bond anyway; the size is only a filter.
_RING_PROBE_MAX = max(_RING_MAX, 24)

# Planarity threshold: a ring whose max |z_j| (signed out-of-mean-plane
# displacement) is below this (Angstrom) is treated as planar (aromatic / sp2).
PLANAR_Z_MAX = 0.10
# Cremer-Pople total puckering amplitude below this (Angstrom) => effectively
# planar even if individual z noise exists.
PLANAR_Q_MAX = 0.10


# ----------------------------------------------------------------------- #
# Heavy-atom graph + ring perception
# ----------------------------------------------------------------------- #
def _heavy_indices(atoms: Sequence[tuple]) -> List[int]:
    return [i for i, a in enumerate(atoms) if a[0] != "H"]


def _bonds(atoms: Sequence[tuple]) -> Dict[int, set]:
    """Covalent-radius heavy-atom adjacency (hydrogens excluded)."""
    heavy = _heavy_indices(atoms)
    pos = {i: np.array(atoms[i][1:4], dtype=float) for i in heavy}
    rad = {i: COV_R.get(atoms[i][0], COV_DEFAULT) for i in heavy}
    nb: Dict[int, set] = defaultdict(set)
    for ii in range(len(heavy)):
        i = heavy[ii]
        for jj in range(ii + 1, len(heavy)):
            j = heavy[jj]
            d = float(np.linalg.norm(pos[i] - pos[j]))
            if d <= rad[i] + rad[j] + BOND_TOL and d > 0.4:
                nb[i].add(j)
                nb[j].add(i)
    return nb


def _smallest_rings(nb: Dict[int, set],
                    max_size: int = 7) -> List[List[int]]:
    """SSSR-like minimal-ring perception.

    For every bond (u,v) that lies in a ring, find the shortest cycle through
    it via BFS on the graph with that edge removed.  Deduplicate by atom-set.
    Drop any ring that is a strict superset of a smaller accepted ring (keeps
    only the chemically minimal rings, e.g. avoids reporting the 10-atom
    perimeter of a fused bicyclic).
    """
    nodes = sorted(nb.keys())
    edges = set()
    for u in nodes:
        for v in nb[u]:
            if u < v:
                edges.add((u, v))

    found: Dict[frozenset, List[int]] = {}
    for (u, v) in sorted(edges):
        # shortest path u->v NOT using the direct edge
        prev = {u: None}
        dq = [u]
        head = 0
        target_found = False
        while head < len(dq):
            cur = dq[head]
            head += 1
            if cur == v:
                target_found = True
                break
            for w in sorted(nb[cur]):
                if cur == u and w == v:
                    continue  # forbid the direct edge
                if w not in prev:
                    prev[w] = cur
                    dq.append(w)
        if not target_found:
            continue
        # reconstruct path v..u
        path = []
        cur = v
        while cur is not None:
            path.append(cur)
            cur = prev[cur]
        size = len(path)
        if size < 3 or size > max_size:
            continue
        key = frozenset(path)
        if key not in found:
            found[key] = path

    # Drop supersets of smaller rings (fused-ring perimeters)
    rings = sorted(found.values(), key=lambda r: (len(r), sorted(r)))
    accepted: List[List[int]] = []
    accepted_sets: List[frozenset] = []
    for r in rings:
        rs = frozenset(r)
        if any(rs > a for a in accepted_sets):
            continue
        accepted.append(r)
        accepted_sets.append(rs)
    return accepted


def _order_ring(ring: List[int], nb: Dict[int, set]) -> Optional[List[int]]:
    """Return ring atoms in CYCLIC connectivity order, or None if not a clean
    cycle.  Needed because CP coordinates require ring-order traversal."""
    n = len(ring)
    rset = set(ring)
    start = ring[0]
    order = [start]
    prev = None
    cur = start
    for _ in range(n - 1):
        nxts = [w for w in nb[cur] if w in rset and w != prev]
        # in a simple cycle each interior atom has exactly two ring neighbours
        nxts = [w for w in nxts if w not in order]
        if not nxts:
            return None
        nxt = sorted(nxts)[0]
        order.append(nxt)
        prev, cur = cur, nxt
    # closure check
    if start not in nb[order[-1]]:
        return None
    return order


# ----------------------------------------------------------------------- #
# CCDC-ANCHORED ring-pucker coverage (2026-07-14): does the build MANIFOLD realise
# the CRYSTAL's ring-pucker basins -- for LIGAND rings AND METALLACYCLES?
#
# Unlike analyse_complex (manifold-INTERNAL pucker diversity, metal rings skipped),
# this asks the CCDC-anchored completeness question, exactly like ccdc_isomer_realized:
# every flexible ring the crystal actually shows (a chelate ring in a chair, a sugar in
# a specific twist) must be REALISED by SOME frame of the build.  Basin-level (chair vs
# boat = real barrier; boat<->twist-boat = noise, folded to one basin) so it is robust.
# Fingerprint = multiset of (ring_size, is_metallacycle, basin) -> NO atom correspondence
# needed (works through symmetry / atom re-ordering), same design as isomer coverage.
# ----------------------------------------------------------------------- #
# Metal covalent radii (Cordero 2008) for metallacycle ring perception ONLY -- kept LOCAL
# so the shared COV_R / analyse_complex path stays byte-identical.
_MC_METAL_R = {
    "Sc": 1.70, "Ti": 1.60, "V": 1.53, "Cr": 1.39, "Mn": 1.39, "Fe": 1.32, "Co": 1.26,
    "Ni": 1.24, "Cu": 1.32, "Zn": 1.22, "Y": 1.90, "Zr": 1.75, "Nb": 1.64, "Mo": 1.54,
    "Tc": 1.47, "Ru": 1.46, "Rh": 1.42, "Pd": 1.39, "Ag": 1.45, "Cd": 1.44, "La": 2.07,
    "Hf": 1.75, "Ta": 1.70, "W": 1.62, "Re": 1.51, "Os": 1.44, "Ir": 1.41, "Pt": 1.36,
    "Au": 1.36, "Hg": 1.32, "Ce": 2.04, "Pr": 2.03, "Nd": 2.01, "Sm": 1.98, "Eu": 1.98,
    "Gd": 1.96, "Tb": 1.94, "Dy": 1.92, "Ho": 1.92, "Er": 1.89, "Tm": 1.90, "Yb": 1.87,
    "Lu": 1.87, "Pb": 1.46, "Bi": 1.48, "Ca": 1.76, "Sr": 1.95, "Ba": 2.15, "Mg": 1.41,
    "Al": 1.21, "Ga": 1.22, "In": 1.42, "Sn": 1.39, "Sb": 1.39, "Li": 1.28, "Na": 1.66,
    "K": 2.03,
}


def _mc_radius(sym: str) -> float:
    if sym in _MC_METAL_R:
        return _MC_METAL_R[sym]
    return COV_R.get(sym, COV_DEFAULT)


# Metallacycle chelate rings are FLOPPY (long M-D bonds, low-barrier pseudorotation): the fine
# planar<->envelope<->twist basin boundary at PLANAR_Q_MAX=0.10 flips on sub-A noise and is NOT a
# chemically meaningful conformer distinction (a 5-ring chelate pseudorotates freely).  So for a
# metallacycle use a COARSE, DECISIVE basin: near-planar/pseudorotating folded to one 'planar' basin
# (Q < _MC_PLANAR_Q), and only a SUBSTANTIAL pucker counts (6M chair vs boat-twistboat; else puckered).
# Ligand rings keep the standard, well-calibrated pucker_basin.
_MC_PLANAR_Q = 0.45


def _basin_for_ring(cp: dict, is_mc: bool) -> str:
    if not is_mc:
        return pucker_basin(cp)
    if not cp.get("ok", False):
        return "undefined"
    if cp.get("Q", 0.0) < _MC_PLANAR_Q:
        return "planar"
    if cp["N"] == 6:
        theta = cp.get("theta", 0.0)
        return "chair" if (theta <= 45.0 or theta >= 135.0) else "boat-twistboat"
    return "puckered"


def _bonds_metal_aware(atoms: Sequence[tuple]) -> Dict[int, set]:
    """Heavy-atom adjacency INCLUDING metals (proper metal covalent radii), for
    metallacycle ring perception.  H excluded, same tolerance model as _bonds."""
    heavy = _heavy_indices(atoms)
    pos = {i: np.array(atoms[i][1:4], dtype=float) for i in heavy}
    rad = {i: _mc_radius(atoms[i][0]) for i in heavy}
    nb: Dict[int, set] = defaultdict(set)
    for ii in range(len(heavy)):
        i = heavy[ii]
        for jj in range(ii + 1, len(heavy)):
            j = heavy[jj]
            d = float(np.linalg.norm(pos[i] - pos[j]))
            if 0.4 < d <= rad[i] + rad[j] + BOND_TOL:
                nb[i].add(j)
                nb[j].add(i)
    return nb


def _ring_basins_of_frame(atoms: Sequence[tuple], coords: np.ndarray):
    """Perceive flexible rings (ligand + metallacycle) in ONE frame and return the
    multiset (Counter) of (ring_size, is_metallacycle, basin) fingerprints.  Aromatic/
    planar-rigid rings (no pucker DOF) are excluded; metallacycles are KEPT."""
    from collections import Counter as _C
    nb = _bonds_metal_aware(atoms)
    rings = [r for r in _smallest_rings(nb, max_size=max(RING_SIZES)) if len(r) in RING_SIZES]
    fp = _C()
    for r in rings:
        order = _order_ring(r, nb)
        if order is None or len(order) not in RING_SIZES:
            continue
        is_mc = any(atoms[i][0] in METALS for i in order)
        try:
            cp = cremer_pople(coords[order])
        except Exception:
            continue
        if not cp.get("ok", False):
            continue
        q = cp.get("Q", 0.0)
        # aromatic/planar-RIGID ligand ring: no pucker DOF -> not a conformer axis.
        # (A metallacycle that is planar in this frame is a real 'planar' basin, kept.)
        if q < PLANAR_Q_MAX and not is_mc:
            continue
        fp[(len(order), is_mc, _basin_for_ring(cp, is_mc))] += 1
    return fp


# ===================================================================== #
#  THE MANIFOLD CELL  (2026-08-26)
#
#  WHY.  We never counted the manifold in its OWN coordinates.  So far it was
#  counted in three units, and all three are wrong:
#
#    * FRAMES          -- inflated.  A system can carry 84 frames for 2 isomers;
#                         the number says nothing about the space.
#    * ISOMER LABEL    -- collapses exactly what we want to build.  `eye.py`
#                         says it itself: two frames with the same fingerprint are
#                         "CONFORMERS of one isomer -- entirely legitimate".  The
#                         "90 % duplicates" of 2026-08-12 were EXACTLY THAT and thus
#                         not noise but the conformer space.
#    * RMSD CLUSTERS   -- ⛔ FORBIDDEN.  The project ranks RMSD as the worst
#                         instrument, and still it decides today about manifold
#                         membership: `backbone_reembed.py` _DEDUP_RMSD
#                         0.30 · `conformer_enum.py` RMSD_DEDUP · `conformer_complete.py`
#                         rmsd_dedup 0.5.  Two genuine puckers below the threshold
#                         silently drop out, and nobody sees it.
#
#  WHAT A CELL IS.  A frame gets ONE hashable key from three chemical
#  coordinates -- NO geometric distance, NO RMSD, NO threshold:
#
#      cell = ( isomer fingerprint , ring puckers , backbone torsions )
#
#  The three parts already existed individually and were simply never joined.
#
#  ⚠️ THE ADJACENCIES ARE DELIBERATELY DIFFERENT, exactly as the existing axes
#     choose them -- otherwise the cell would contradict the numbers that are
#     already in the verdict:
#       rings    -> `_bonds_metal_aware`  (metallacycles ARE conformer axes)
#       backbone -> `_bonds`  metal-blind (only ligand-internal torsions, as
#                    `ccdc_backbone_coverage` does it)
#
#  WHAT THIS SOLVES.
#    1. GENUINE redundancy becomes measurable: two frames in the SAME cell are
#       redundant.  Two in different cells are manifold.  That is the honest
#       replacement for the withdrawn 90 % number -- and the only safe place to
#       discard anything.
#    2. "Perfect" becomes countable (see manifold_cells()).
#    3. The gate gets a win axis that cannot be gamed: a frame in a NEW cell is
#       progress, one in an occupied cell is ballast.
# ===================================================================== #

def manifold_cell(atoms: Sequence[tuple], coords=None, iso_fp=None):
    """ONE frame -> ONE hashable manifold cell.  No RMSD, no threshold.

    `iso_fp` comes from outside (the eye owns `_coord_isomer_fp`), so that this
    module does not have to fall back on eye.py.  If it is None, the cell carries
    only the conformational axes -- then it counts conformers WITHIN one isomer.

    Returns None when the frame cannot be evaluated -- an unreadable frame must
    not invent a cell (otherwise broken material counts as diversity)."""
    try:
        if coords is None:
            coords = np.array([(a[1], a[2], a[3]) for a in atoms], dtype=float)
        nb_mc = _bonds_metal_aware(atoms)                 # rings: metallacycle counts
        ring = tuple(sorted(_ring_basins_of_frame(atoms, coords).items()))
        nb_org = _bonds(atoms)                            # backbone: metal-blind
        back = tuple(sorted(_backbone_bins_of_frame(atoms, nb_org,
                                                    _ring_bond_set(nb_org)).items()))
    except Exception:
        return None
    return (iso_fp, ring, back)


def manifold_cells(build_frames_atoms: List[Sequence[tuple]],
                   iso_fps: Optional[List] = None,
                   clean_mask: Optional[List[bool]] = None,
                   crystal_atoms: Optional[Sequence[tuple]] = None,
                   crystal_iso_fp=None) -> dict:
    """Counts the manifold of ONE system in cells.

    `clean_mask[i]` = True when frame i is defect-free.  The user's sentence on
    this: "Isomers that can only be built with defects we do not need."  Hence
    `cells_clean_n` is the number that counts -- `cells_n` stands next to it so
    that one SEES the difference instead of guessing it.

    `crystal_atoms` gives the one point of which we KNOW that it exists.
    If the crystal cell lies in the manifold, and on a CLEAN frame at that, then
    this system is provably built correctly for the crystal conformer.  That is a
    denominator-free definition of "perfect" -- it needs no theory about how
    many cells there COULD be (that is the referee, a separate task, and it comes
    LAST).  ⚠️ It is therefore a LOWER bound, not completeness."""
    out = {"cells_n": None, "cells_clean_n": None, "frames_n": len(build_frames_atoms),
           "frames_per_cell_max": None, "redundant_frames": None,
           "ccdc_cell_hit": None, "ccdc_cell_hit_clean": None}
    if not build_frames_atoms:
        return out
    from collections import Counter as _C
    seen, seen_clean = _C(), _C()
    for _i, _at in enumerate(build_frames_atoms):
        _fp = iso_fps[_i] if (iso_fps and _i < len(iso_fps)) else None
        _cell = manifold_cell(_at, None, _fp)
        if _cell is None:
            continue
        seen[_cell] += 1
        if clean_mask and _i < len(clean_mask) and clean_mask[_i]:
            seen_clean[_cell] += 1
    out["cells_n"] = len(seen)
    out["cells_clean_n"] = len(seen_clean)
    if seen:
        out["frames_per_cell_max"] = max(seen.values())
        # GENUINE redundancy: frames that merely repeat an already occupied cell.
        out["redundant_frames"] = int(sum(seen.values()) - len(seen))
    if crystal_atoms is not None:
        _cc = manifold_cell(crystal_atoms, None, crystal_iso_fp)
        if _cc is not None:
            # ⛔ EQUALITY WOULD BE WRONG, demonstrably so (2026-08-26, 6 systems).
            #    The first version asked `seen.get(_cc) > 0`, i.e. EXACT equality of
            #    the whole cell including counts.  Cross-check against the existing axes:
            #      one crystal: ccdc_backbone_frac 1.0 · no flexible ring · isomer true
            #      another:     ccdc_pucker true · backbone n/a · isomer true
            #    Both times ALL old axes say "crystal conformer present", the cell
            #    said false.  Cause: the build carries features the crystal does not
            #    have at all (one ring more, one more rotatable bond from bond
            #    perception) -- under equality that tips the whole cell.
            # ⇒ CORRECT is CONTAINMENT: a frame carries the crystal conformer when
            #   it shows EVERY crystal basin and EVERY crystal torsion class at least
            #   as often and is the same isomer.  Extras of the build do no harm.
            #
            # ⚠️ This stays STRICTER than the old axes, and that is the point:
            #   `ccdc_pucker` and `ccdc_backbone` form the UNION over all frames --
            #   chair in frame 1, correct torsion in frame 7 counts as satisfied
            #   there.  But a crystal is ONE structure, not a construction kit.  The
            #   cell demands ONE frame that carries everything at once.
            def _deckt(gross, klein):
                # "covers": every (key, count) of the small multiset is present at
                # least as often in the large one
                g = dict(gross)
                for _k, _v in klein:
                    if g.get(_k, 0) < _v:
                        return False
                return True
            # ⚠️ A "false" HAS THREE CAUSES, and confusing them is exactly the
            #    mistake the denominator rule was built against.  Therefore it is
            #    counted PER AXIS how many cells satisfy it -- then one sees at once
            #    WHICH one kills the system instead of guessing.
            _ci, _cr, _cb = _cc
            _n_iso = _n_ring = _n_back = 0
            for _cell, _n in seen.items():
                _fi, _fr, _fb = _cell
                _ok_i = (_ci is None or _fi == _ci)
                _ok_r = _deckt(_fr, _cr)
                _ok_b = _deckt(_fb, _cb)
                _n_iso += 1 if _ok_i else 0
                _n_ring += 1 if _ok_r else 0
                _n_back += 1 if _ok_b else 0
                if _ok_i and _ok_r and _ok_b:
                    out["ccdc_cell_hit"] = True
                    if seen_clean.get(_cell, 0) > 0:
                        out["ccdc_cell_hit_clean"] = True
            if out["ccdc_cell_hit"] is None:
                out["ccdc_cell_hit"] = False
            if out["ccdc_cell_hit_clean"] is None:
                out["ccdc_cell_hit_clean"] = False
            _z = len(seen) or 1
            out["ccdc_cell_miss"] = (f"iso {_n_iso}/{_z} · ring {_n_ring}/{_z} · "
                                     f"back {_n_back}/{_z}")
    return out


def ccdc_pucker_coverage(crystal_atoms: Sequence[tuple],
                         build_frames_atoms: List[Sequence[tuple]]) -> dict:
    """Is every flexible ring-pucker BASIN the CRYSTAL shows REALISED by some build frame?

    crystal_atoms / build_frames_atoms: (sym, x, y, z) tuples (heavy or all; H ignored).
    Returns a dict with ccdc_pucker_realized (None if the crystal has no flexible ring)
    plus the crystal / realised / missing pucker fingerprints for debugging.  Basin-level
    and multiset-based, so it is robust to geometric noise and atom re-ordering."""
    out = {"ccdc_pucker_realized": None, "n_crystal_flexible_rings": 0,
           "crystal_puckers": [], "realized_puckers": [], "missing_puckers": []}
    try:
        cx = np.array([(a[1], a[2], a[3]) for a in crystal_atoms], dtype=float)
        cryst_fp = _ring_basins_of_frame(crystal_atoms, cx)
    except Exception as e:
        out["error"] = f"crystal: {type(e).__name__}: {e}"
        return out
    n_flex = sum(cryst_fp.values())
    out["n_crystal_flexible_rings"] = int(n_flex)
    out["crystal_puckers"] = sorted(f"{s}{'M' if m else ''}:{b}" for (s, m, b), c in cryst_fp.items() for _ in range(c))
    if n_flex == 0:
        return out                       # no pucker DOF -> nothing to realise (silent)
    # union of realised basins over the whole build manifold (per fingerprint the MAX count
    # any single frame achieves -> a 2-chair crystal needs a frame with 2 chairs, not two
    # 1-chair frames)
    realised: Dict[tuple, int] = {}
    for atoms in build_frames_atoms:
        try:
            bx = np.array([(a[1], a[2], a[3]) for a in atoms], dtype=float)
            ffp = _ring_basins_of_frame(atoms, bx)
        except Exception:
            continue
        for k, c in ffp.items():
            if c > realised.get(k, 0):
                realised[k] = c
    out["realized_puckers"] = sorted(f"{s}{'M' if m else ''}:{b}" for (s, m, b), c in realised.items() for _ in range(c))
    missing = []
    for k, c in cryst_fp.items():
        deficit = c - realised.get(k, 0)
        if deficit > 0:
            s, m, b = k
            missing += [f"{s}{'M' if m else ''}:{b}"] * deficit
    out["missing_puckers"] = sorted(missing)
    out["ccdc_pucker_realized"] = (len(missing) == 0)
    return out


# ----------------------------------------------------------------------- #
# CCDC-ANCHORED backbone/chain conformation coverage (2026-07-14): does the build MANIFOLD realise the
# CRYSTAL's ACYCLIC backbone rotamers?  The chain analogue of ccdc_pucker (which owns ring torsions).
# Coarse sign-folded bins (anti/gauche/cis) + canonical element-priority reference atoms make the
# (element-pair, bin) multiset atom-ORDER-independent, like isomer/pucker coverage.
# ----------------------------------------------------------------------- #
_ZNUM = {"H": 1, "B": 5, "C": 6, "N": 7, "O": 8, "F": 9, "Si": 14, "P": 15, "S": 16, "Cl": 17,
         "As": 33, "Se": 34, "Br": 35, "Sn": 50, "Sb": 51, "Te": 52, "I": 53}


def _znum(s):
    return _ZNUM.get(s, 0)


def _dihedral(p0, p1, p2, p3) -> float:
    b0 = np.asarray(p0, float) - np.asarray(p1, float)
    b1 = np.asarray(p2, float) - np.asarray(p1, float)
    b2 = np.asarray(p3, float) - np.asarray(p2, float)
    b1 = b1 / (np.linalg.norm(b1) + 1e-12)
    v = b0 - np.dot(b0, b1) * b1
    w = b2 - np.dot(b2, b1) * b1
    return math.degrees(math.atan2(float(np.dot(np.cross(b1, v), w)), float(np.dot(v, w))))


def _tors_bin(t: float) -> str:
    a = abs(t)                              # sign-folded (gauche+/- share a bin) -> robust
    if a >= 150.0:
        return "anti"
    if a <= 30.0:
        return "cis"
    return "gauche"


def _ring_bond_set(nb: Dict[int, set]) -> set:
    rb = set()
    for r in _smallest_rings(nb, max_size=max(RING_SIZES)):
        for i in range(len(r)):
            for j in range(i + 1, len(r)):
                if r[j] in nb[r[i]]:
                    rb.add(frozenset((r[i], r[j])))
    return rb


def _ref_neighbor(nb, syms, b, c):
    """Canonical (atom-ORDER-independent) reference neighbour of b (!= c): highest Z, then highest
    heavy-degree, then highest neighbour-Z-sum -> crystal + build pick the SAME atom (same molecule)."""
    cand = [x for x in nb[b] if x != c]
    if not cand:
        return None
    def key(x):
        return (_znum(syms[x]), sum(1 for y in nb[x] if syms[y] != "H"),
                sum(_znum(syms[y]) for y in nb[x]))
    m = max(key(x) for x in cand)
    return sorted(x for x in cand if key(x) == m)[0]


def _backbone_bins_of_frame(atoms, nb, ring_bonds):
    from collections import Counter as _C
    P = [(a[1], a[2], a[3]) for a in atoms]
    syms = [a[0] for a in atoms]
    fp = _C()
    for b in sorted(nb.keys()):
        for c in sorted(nb[b]):
            if b >= c or frozenset((b, c)) in ring_bonds:
                continue
            # rotatable BACKBONE bond: both ends carry another HEAVY neighbour (not a terminal bond)
            if not [x for x in nb[b] if x != c and syms[x] != "H"]:
                continue
            if not [x for x in nb[c] if x != b and syms[x] != "H"]:
                continue
            a = _ref_neighbor(nb, syms, b, c)
            d = _ref_neighbor(nb, syms, c, b)
            if a is None or d is None:
                continue
            try:
                t = _dihedral(P[a], P[b], P[c], P[d])
            except Exception:
                continue
            fp[(tuple(sorted((syms[b], syms[c]))), _tors_bin(t))] += 1
    return fp


def ccdc_backbone_coverage(crystal_atoms: Sequence[tuple],
                           build_frames_atoms: List[Sequence[tuple]]) -> dict:
    """Does the build MANIFOLD realise the CRYSTAL's acyclic backbone rotamer bins?  Reference-free
    conformer completeness on the ACYCLIC ligand backbone (ring torsions -> ccdc_pucker).  Returns
    ccdc_backbone_realized (all bins realised), ccdc_backbone_frac (graded), and the missing bins."""
    out = {"ccdc_backbone_realized": None, "ccdc_backbone_frac": None,
           "n_crystal_backbone_bonds": 0, "backbone_missing": []}
    try:
        nb_c = _bonds(crystal_atoms)                       # metal-blind -> ligand-internal backbone only
        cf = _backbone_bins_of_frame(crystal_atoms, nb_c, _ring_bond_set(nb_c))
    except Exception as e:
        out["error"] = f"crystal: {type(e).__name__}: {e}"
        return out
    n_bonds = sum(cf.values())
    out["n_crystal_backbone_bonds"] = int(n_bonds)
    if n_bonds == 0:
        return out
    realised: Dict[tuple, int] = {}
    for atoms in build_frames_atoms:
        try:
            nb_b = _bonds(atoms)
            ffp = _backbone_bins_of_frame(atoms, nb_b, _ring_bond_set(nb_b))
        except Exception:
            continue
        for k, v in ffp.items():
            if v > realised.get(k, 0):
                realised[k] = v
    missing = []
    for k, v in cf.items():
        deficit = v - realised.get(k, 0)
        if deficit > 0:
            missing += [f"{'-'.join(k[0])}:{k[1]}"] * deficit
    out["backbone_missing"] = sorted(missing)
    out["ccdc_backbone_frac"] = round((n_bonds - len(missing)) / n_bonds, 3)
    out["ccdc_backbone_realized"] = (len(missing) == 0)
    return out


# ----------------------------------------------------------------------- #
# Cremer-Pople (1975) puckering coordinates
# ----------------------------------------------------------------------- #
def cremer_pople(coords: np.ndarray) -> dict:
    """Compute Cremer-Pople puckering coordinates for an ordered ring.

    Parameters
    ----------
    coords : (N,3) array of ring atom positions IN RING ORDER.

    Returns dict with:
      N, z (signed out-of-mean-plane displacements), Q (total puckering
      amplitude), and for N==6: (Q, theta, phi); for N==5: (q2, phi2);
      generic q_m / phi_m amplitudes/phases for 2 <= m <= N//2.

    Reference: Cremer & Pople, J. Am. Chem. Soc. 1975, 97, 1354.
    """
    N = len(coords)
    R = coords - coords.mean(axis=0)
    # Mean plane: R' = sum_j R_j sin(2pi j /N), R'' = sum_j R_j cos(2pi j /N)
    j = np.arange(N)
    s = np.sin(2.0 * np.pi * j / N)
    c = np.cos(2.0 * np.pi * j / N)
    Rp = (R * s[:, None]).sum(axis=0)
    Rpp = (R * c[:, None]).sum(axis=0)
    n = np.cross(Rp, Rpp)
    nn = np.linalg.norm(n)
    if nn < 1e-12:
        # degenerate (collinear) — no defined plane
        return {"N": N, "z": np.zeros(N), "Q": 0.0, "ok": False}
    n = n / nn
    z = R @ n  # signed displacement of each ring atom from the mean plane

    out: dict = {"N": N, "z": z, "ok": True}
    Q = float(np.sqrt((z ** 2).sum()))
    out["Q"] = Q

    # Puckering amplitude/phase pairs q_m, phi_m for 2 <= m <= (N//2 - 1) when N
    # even there is also a single q_{N/2} mode (no phase).
    qm: Dict[int, float] = {}
    phim: Dict[int, float] = {}
    if N >= 4:
        m_max_pair = (N - 1) // 2
        for m in range(2, m_max_pair + 1):
            cm = np.sqrt(2.0 / N) * (z * np.cos(2.0 * np.pi * m * j / N)).sum()
            sm = -np.sqrt(2.0 / N) * (z * np.sin(2.0 * np.pi * m * j / N)).sum()
            qm[m] = float(np.sqrt(cm ** 2 + sm ** 2))
            phim[m] = float(np.degrees(math.atan2(sm, cm)) % 360.0)
        if N % 2 == 0:
            mhalf = N // 2
            q_half = (1.0 / np.sqrt(N)) * (z * np.cos(np.pi * j)).sum()
            qm[mhalf] = float(q_half)  # signed amplitude, no phase
    out["q_m"] = qm
    out["phi_m"] = phim

    if N == 6:
        # Spherical: Q already = sqrt(q2^2 + q3^2). theta from the q3 (chair)
        # component, phi from q2 phase.
        q2 = qm.get(2, 0.0)
        q3 = qm.get(3, 0.0)  # q_{N/2} signed
        theta = float(np.degrees(math.atan2(q2, q3))) if (q2 or q3) else 0.0
        # atan2 gives [-180,180]; chair pole when |q3| dominates
        out["theta"] = theta % 180.0 if theta >= 0 else (theta + 360.0) % 180.0
        # recompute cleanly: theta in [0,180]
        out["theta"] = float(np.degrees(math.atan2(q2, q3)))
        if out["theta"] < 0:
            out["theta"] += 360.0
        if out["theta"] > 180.0:
            out["theta"] = 360.0 - out["theta"]
        out["phi"] = phim.get(2, 0.0)
        out["q2"] = q2
        out["q3"] = q3
    elif N == 5:
        out["q2"] = qm.get(2, 0.0)
        out["phi2"] = phim.get(2, 0.0)
    return out


# ----------------------------------------------------------------------- #
# Pucker family classification
# ----------------------------------------------------------------------- #
def classify_pucker(cp: dict) -> Tuple[str, str]:
    """Map Cremer-Pople coordinates to (detailed_label, family).

    family is the chemically meaningful equivalence class used for the
    diversity / collapse signal:
        planar | chair | boat | twist-boat | half-chair/envelope | puckered
    """
    if not cp.get("ok", False):
        return ("undefined", "undefined")
    N = cp["N"]
    Q = cp.get("Q", 0.0)

    if N == 6:
        if Q < PLANAR_Q_MAX:
            return ("planar", "planar")
        theta = cp.get("theta", 0.0)
        phi = cp.get("phi", 0.0)
        # Canonical Cremer-Pople sphere (Boeyens nomenclature):
        #   theta ~ 0   -> 4C1 chair ; theta ~ 180 -> 1C4 chair (same family)
        #   theta ~ 90  -> boat / twist-boat equatorial band (by phi)
        #       boats at phi = 0,60,120,...; twist-boats at phi = 30,90,...
        #   45 < theta < 75 (and mirror) -> half-chair / envelope transitional
        if theta <= 45.0 or theta >= 135.0:
            return ("chair", "chair")
        if 75.0 <= theta <= 105.0:
            # equatorial band: boat vs twist-boat by phi (60-deg alternation)
            sextant = round(phi / 60.0) % 6
            # boats: phi near multiples of 60; twist-boats near 30 + 60k
            frac = (phi % 60.0)
            if frac < 15.0 or frac > 45.0:
                return ("boat", "boat")
            return ("twist-boat", "twist-boat")
        # 45 < theta < 75  (and mirror 105..135) -> half-chair / envelope
        return ("half-chair/envelope", "half-chair/envelope")

    if N == 5:
        q2 = cp.get("q2", 0.0)
        if abs(q2) < PLANAR_Q_MAX:
            return ("planar", "planar")
        phi2 = cp.get("phi2", 0.0)
        # cyclopentane pseudorotation: envelope (E) at phi2 = 36k deg,
        # twist (T) at phi2 = 18 + 36k deg (Altona-Sundaralingam convention
        # differs by phase origin; we use the 36-deg alternation).
        frac = (phi2 % 36.0)
        if frac < 9.0 or frac > 27.0:
            return ("envelope", "envelope")
        return ("twist", "twist")

    # 4- and 7-rings: amplitude-based coarse families.
    if N == 4:
        if Q < PLANAR_Q_MAX:
            return ("planar", "planar")
        return ("puckered", "puckered")  # butterfly
    if N == 7:
        if Q < PLANAR_Q_MAX:
            return ("planar", "planar")
        # use phase of dominant mode for chair/boat/twist coarse split
        qm = cp.get("q_m", {})
        if not qm:
            return ("puckered", "puckered")
        m_dom = max(qm, key=lambda m: abs(qm[m]))
        phi = cp.get("phi_m", {}).get(m_dom, 0.0)
        frac = (phi % 51.43)  # 360/7
        if frac < 12.85 or frac > 38.57:
            return ("chair-boat", "chair-boat")
        return ("twist", "twist")

    return ("puckered", "puckered")


def pucker_basin(cp: dict) -> str:
    """Map Cremer-Pople coordinates to the COARSE pucker BASIN.

    The fine families (boat / twist-boat / half-chair / envelope) within the
    theta~90 equatorial band of a 6-ring interconvert with negligible barrier
    (pseudorotation) and are NOT distinct populated minima — only the chair
    basin (theta~0/180) is separated from the equatorial boat-twist-boat basin
    by a real (~10 kcal/mol) barrier.  The COLLAPSE flag must therefore be
    driven by BASINS, not fine families, otherwise sub-degree geometric noise
    near theta=90 spuriously flips boat<->twist-boat and HIDES a genuine
    single-basin collapse (exactly what happened with the six-cyclohexyl-ring
    reference complex: all rings stuck
    in the equatorial basin, never reaching chair, but the fine labels flickered
    boat/twist-boat and looked 'diverse').

    Basins:
      6-ring : 'planar' | 'chair' | 'boat-twistboat'(equatorial)
      5-ring : 'planar' | 'twist-envelope' (single pseudorotation basin)
      4-ring : 'planar' | 'puckered'
      7-ring : 'planar' | 'puckered'
    """
    if not cp.get("ok", False):
        return "undefined"
    N = cp["N"]
    Q = cp.get("Q", 0.0)
    if N == 6:
        if Q < PLANAR_Q_MAX:
            return "planar"
        theta = cp.get("theta", 0.0)
        if theta <= 45.0 or theta >= 135.0:
            return "chair"
        return "boat-twistboat"
    if N == 5:
        if abs(cp.get("q2", 0.0)) < PLANAR_Q_MAX:
            return "planar"
        # cyclopentane envelope<->twist is a single low-barrier pseudorotation
        # itinerary -> one populated basin
        return "twist-envelope"
    if Q < PLANAR_Q_MAX:
        return "planar"
    return "puckered"


# Accessible-family floor: conservative lower bound on the number of
# meaningfully-distinct low-energy pucker families a FLEXIBLE ring of this size
# should be able to populate.  NOT an exact theoretical count — used only for
# the collapse-ratio denominator.  6-ring: {chair-basin, boat/twist-boat-basin}
# = 2.  5-ring: {envelope, twist} pseudorotation = 2.  7-ring: >= 2.  4-ring:
# {planar, puckered} = 2 (butterfly).
ACCESSIBLE_FAMILY_FLOOR = {4: 2, 5: 2, 6: 2, 7: 2}


# ----------------------------------------------------------------------- #
# Ring flexibility test
# ----------------------------------------------------------------------- #
def _ring_is_flexible(ring_order: List[int], atoms: Sequence[tuple],
                      frames_coords: List[np.ndarray],
                      nb: Dict[int, set]) -> Tuple[bool, str]:
    """Decide whether a ring carries pucker DOF.

    Skip when:
      * any ring atom is a metal (chelate ring)
      * the ring is (near-)planar in EVERY frame AND every ring atom is sp2-ish
        (<= 3 heavy neighbours and roughly planar local geometry) -> aromatic /
        conjugated planar ring with no pucker DOF.
    """
    # metal in ring?
    for i in ring_order:
        if atoms[i][0] in METALS:
            return False, "metal_ring"
    # planar in every frame?
    max_q = 0.0
    for coords in frames_coords:
        ringc = coords[ring_order]
        cp = cremer_pople(ringc)
        max_q = max(max_q, cp.get("Q", 0.0))
    if max_q < PLANAR_Z_MAX:
        return False, "planar_rigid"
    return True, "flexible"


# ----------------------------------------------------------------------- #
# Per-complex analysis
# ----------------------------------------------------------------------- #
def analyse_complex(xyz_path: Path, smiles: str = "",
                    class_str: str = "") -> dict:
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

    atoms0 = frames[0][1]
    natoms = len(atoms0)
    # connectivity from frame 0 (constant across frames; DELFIN repositions the
    # same atoms)
    nb = _bonds(atoms0)
    # ⚠ SEARCH WIDE FIRST, THEN FILTER -- only then is there a DENOMINATOR.
    #   Whoever searches narrowly from the start cannot say afterwards whether no
    #   large rings were there or whether nobody looked.  The filter stays the same.
    rings_all = _smallest_rings(nb, max_size=_RING_PROBE_MAX)
    rings = [r for r in rings_all if len(r) in RING_SIZES]
    _ueber = [r for r in rings_all if len(r) > max(RING_SIZES)]
    rec["n_rings_over_window"] = len(_ueber)
    if _ueber:
        rec["ring_sizes_over_window"] = sorted(len(r) for r in _ueber)
    if not rings:
        # No countable ring -- but if LARGE ones are present, that is a
        # measurement hole and not a finding.  The status now says which applies.
        rec["status"] = "no_ring_in_window" if _ueber else "no_ring"
        return rec

    # cache per-frame coordinate arrays (consistent atom order across frames)
    frames_coords: List[np.ndarray] = []
    consistent = True
    for _h, atoms in frames:
        if len(atoms) != natoms:
            consistent = False
            break
        frames_coords.append(np.array([(a[1], a[2], a[3]) for a in atoms],
                                      dtype=float))
    if not consistent:
        rec["status"] = "inconsistent_frames"
        return rec

    # order each ring; classify flexibility
    flexible_rings: List[List[int]] = []
    ring_diag: List[dict] = []
    n_aromatic_skipped = 0
    n_metal_skipped = 0
    for r in rings:
        order = _order_ring(r, nb)
        if order is None or len(order) not in RING_SIZES:
            continue
        flex, why = _ring_is_flexible(order, atoms0, frames_coords, nb)
        if not flex:
            if why == "metal_ring":
                n_metal_skipped += 1
            else:
                n_aromatic_skipped += 1
            continue
        flexible_rings.append(order)

    rec["n_rings_total"] = len(rings)
    rec["n_rings_aromatic_planar_skipped"] = n_aromatic_skipped
    rec["n_rings_metal_skipped"] = n_metal_skipped
    rec["n_flexible_rings"] = len(flexible_rings)

    if not flexible_rings:
        rec["status"] = "no_flexible_ring"
        return rec

    # Per frame: classify each flexible ring.  We track TWO levels:
    #   * BASIN  (chair / boat-twistboat / planar / ...) — the chemically real,
    #     barrier-separated populated minima.  Drives the COLLAPSE flag and the
    #     basin-level frame fingerprint (the defensible conformer-completeness
    #     signal).
    #   * fine FAMILY/label (chair / boat / twist-boat / half-chair-envelope) —
    #     descriptive only; kept in per-ring breakdown.  NOT used for collapse
    #     because boat<->twist-boat within the equatorial basin interconverts
    #     barrier-free (sub-degree noise would otherwise fake 'diversity').
    per_ring_basins: Dict[int, set] = defaultdict(set)
    per_ring_families: Dict[int, set] = defaultdict(set)
    per_ring_labels: Dict[int, Counter] = defaultdict(Counter)
    frame_fps_basin: List[tuple] = []
    frame_fps_family: List[tuple] = []
    ring_sizes = [len(r) for r in flexible_rings]
    for coords in frames_coords:
        basin_this: List[str] = []
        fam_this: List[str] = []
        for ri, order in enumerate(flexible_rings):
            cp = cremer_pople(coords[order])
            label, family = classify_pucker(cp)
            basin = pucker_basin(cp)
            per_ring_basins[ri].add(basin)
            per_ring_families[ri].add(family)
            per_ring_labels[ri][label] += 1
            basin_this.append(basin)
            fam_this.append(family)
        # canonical multiset (sorted) so ring order / equivalence is ignored
        frame_fps_basin.append(tuple(sorted(basin_this)))
        frame_fps_family.append(tuple(sorted(fam_this)))

    # n_realized_conformers = distinct BASIN-level frame fingerprints (the
    # honest count of meaningfully-distinct ring-conformer combinations).
    n_realized = len(set(frame_fps_basin))
    n_realized_family = len(set(frame_fps_family))

    # per-ring breakdown
    per_ring = []
    all_single_basin = True          # COLLAPSE flag: every ring one basin
    total_distinct_basins = 0
    for ri, order in enumerate(flexible_rings):
        basins = sorted(per_ring_basins[ri])
        fams = sorted(per_ring_families[ri])
        n_basin = len(basins)
        total_distinct_basins += n_basin
        if n_basin > 1:
            all_single_basin = False
        floor = ACCESSIBLE_FAMILY_FLOOR.get(len(order), 2)
        per_ring.append({
            "ring_size": len(order),
            "atom_indices": list(order),
            "basins_realized": basins,
            "n_basins_realized": n_basin,
            "families_realized": fams,
            "n_families_realized": len(fams),
            "accessible_family_floor": floor,
            "basin_coverage_ratio": round(min(1.0, n_basin / floor), 3),
            "dominant_label": per_ring_labels[ri].most_common(1)[0][0],
            "label_counts": dict(per_ring_labels[ri]),
        })

    # diversity = distinct (ring -> basin) states pooled (how many basins are
    # explored at all across the whole complex)
    pucker_family_diversity = total_distinct_basins

    # per ring-size breakdown (basin level)
    by_size: Dict[int, dict] = {}
    for ri, order in enumerate(flexible_rings):
        sz = len(order)
        d = by_size.setdefault(sz, {"n_rings": 0, "basins": set(),
                                    "families": set()})
        d["n_rings"] += 1
        d["basins"] |= per_ring_basins[ri]
        d["families"] |= per_ring_families[ri]
    ring_type_breakdown = {
        str(sz): {"n_rings": d["n_rings"],
                  "basins_seen": sorted(d["basins"]),
                  "n_basins_seen": len(d["basins"]),
                  "families_seen": sorted(d["families"])}
        for sz, d in sorted(by_size.items())
    }

    # collapse-ratio (defensible): fraction of flexible rings stuck in exactly
    # one pucker BASIN across all frames.
    n_collapsed_rings = sum(1 for ri in range(len(flexible_rings))
                            if len(per_ring_basins[ri]) == 1)
    frac_rings_single_family = round(
        n_collapsed_rings / len(flexible_rings), 4)

    rec["status"] = "ok"
    rec["n_realized_conformers"] = n_realized
    rec["n_realized_conformers_finefamily"] = n_realized_family
    rec["pucker_family_diversity"] = pucker_family_diversity
    rec["all_rings_single_family"] = bool(all_single_basin)
    rec["n_rings_single_family"] = n_collapsed_rings
    rec["frac_rings_single_family"] = frac_rings_single_family
    rec["mean_basins_per_ring"] = round(
        sum(len(per_ring_basins[ri]) for ri in range(len(flexible_rings)))
        / len(flexible_rings), 3)
    rec["mean_families_per_ring"] = round(
        sum(len(per_ring_families[ri]) for ri in range(len(flexible_rings)))
        / len(flexible_rings), 3)
    # global flag: do ANY rings ever reach the chair basin? (cyclohexyl rings
    # that never reach chair are physically suspect — chair is the global min)
    chair_capable = sum(1 for ri in range(len(flexible_rings))
                        if len(flexible_rings[ri]) == 6)
    chair_reached = sum(1 for ri in range(len(flexible_rings))
                        if len(flexible_rings[ri]) == 6
                        and "chair" in per_ring_basins[ri])
    rec["n_six_rings"] = chair_capable
    rec["n_six_rings_reaching_chair"] = chair_reached
    rec["ring_sizes"] = sorted(ring_sizes)
    rec["ring_type_breakdown"] = ring_type_breakdown
    rec["per_ring"] = per_ring
    rec["realized_fingerprints"] = [
        f"{{{', '.join(fp)}}} x{ct}"
        for fp, ct in sorted(Counter(frame_fps_basin).items(),
                             key=lambda x: str(x[0]))]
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
        output = archive.parent / f"{archive.name}_conformer_coverage.jsonl"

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
        summary = archive.parent / f"{archive.name}_conformer_coverage_summary.json"
    with summary.open("w") as fh:
        json.dump(summ, fh, indent=2)
    summ["_summary_path"] = str(summary)
    summ["_jsonl_path"] = str(output)
    return summ


def summarize(records: List[dict], archive: Path, output: Path) -> dict:
    status_counts: Counter = Counter(r.get("status", "?") for r in records)
    ok = [r for r in records if r.get("status") == "ok"]
    flex = [r for r in ok if r.get("n_flexible_rings", 0) >= 1]
    multi_flex = [r for r in ok if r.get("n_flexible_rings", 0) >= 2]

    n_flex = len(flex)
    # COLLAPSE = every flexible ring frozen in one family across all frames
    n_collapsed = sum(1 for r in flex if r.get("all_rings_single_family"))
    n_multi_collapsed = sum(1 for r in multi_flex
                            if r.get("all_rings_single_family"))

    # diversity distribution (over flexible-ring complexes)
    div_dist: Counter = Counter()
    for r in flex:
        div_dist[r.get("n_realized_conformers", 0)] += 1

    mfpr = [r["mean_families_per_ring"] for r in flex
            if r.get("mean_families_per_ring") is not None]
    mean_families_per_ring = round(sum(mfpr) / len(mfpr), 3) if mfpr else None

    # per ring-size collapse stats (basin level)
    size_agg: Dict[str, dict] = {}
    for r in flex:
        for pr in r.get("per_ring", []):
            sz = str(pr["ring_size"])
            a = size_agg.setdefault(sz, {"n_rings": 0, "basin_sum": 0,
                                         "single_basin_rings": 0})
            a["n_rings"] += 1
            a["basin_sum"] += pr.get("n_basins_realized", 1)
            if pr.get("n_basins_realized", 1) == 1:
                a["single_basin_rings"] += 1
    ring_size_stats = {}
    for sz, a in sorted(size_agg.items()):
        nr = a["n_rings"] if a["n_rings"] else 1
        ring_size_stats[sz] = {
            "n_flexible_rings": a["n_rings"],
            "mean_basins_per_ring": round(a["basin_sum"] / nr, 3),
            "frac_single_basin": round(a["single_basin_rings"] / nr, 4),
        }

    # six-ring chair-reach stat: cyclohexyl-type rings that NEVER reach the
    # chair basin (the physically expected global min) across any frame.
    n6_total = sum(r.get("n_six_rings", 0) for r in flex)
    n6_chair = sum(r.get("n_six_rings_reaching_chair", 0) for r in flex)
    six_ring_chair_reach = {
        "n_six_rings": n6_total,
        "n_reaching_chair": n6_chair,
        "frac_never_reaching_chair": round(
            (n6_total - n6_chair) / n6_total, 4) if n6_total else None,
    }

    # worst classes (most collapsed) by chem class
    by_class: Dict[str, List[int]] = defaultdict(list)
    for r in flex:
        by_class[r.get("class", "?")].append(
            1 if r.get("all_rings_single_family") else 0)
    class_collapse = sorted(
        ({"class": k, "n": len(v),
          "frac_collapsed": round(sum(v) / len(v), 3)}
         for k, v in by_class.items()),
        key=lambda d: (-d["frac_collapsed"], -d["n"]))

    return {
        "archive": str(archive),
        "jsonl": str(output),
        "n_files": len(records),
        "status_counts": dict(status_counts),
        "n_ok": len(ok),
        "n_with_flexible_ring": n_flex,
        "n_with_multi_flexible_ring": len(multi_flex),
        # THE gap: fraction of flexible-ring complexes that are conformer-
        # collapsed (all flexible rings frozen in one pucker family).
        "n_conformer_collapsed": n_collapsed,
        "frac_flexible_collapsed": round(n_collapsed / n_flex, 4) if n_flex else None,
        "n_multi_flexible_collapsed": n_multi_collapsed,
        "frac_multi_flexible_collapsed": round(
            n_multi_collapsed / len(multi_flex), 4) if multi_flex else None,
        "mean_families_per_ring": mean_families_per_ring,
        "realized_conformer_count_distribution": dict(sorted(div_dist.items())),
        "ring_size_stats": ring_size_stats,
        "six_ring_chair_reach": six_ring_chair_reach,
        "class_collapse_ranking": class_collapse[:25],
    }


# ----------------------------------------------------------------------- #
# Collapse validation on one multi-frame file + self-test
# ----------------------------------------------------------------------- #
def validate_collapse(xyz_path: str) -> int:
    """Run the detector on ONE multi-frame XYZ (``--validate-collapse FILE``) and
    report whether a conformer collapse is caught.  Written for a reference
    complex with six cyclohexyl rings that the builder emitted frozen in a
    single pucker basin over all frames."""
    p = Path(xyz_path)
    if not p.exists():
        print(f"validation file not found at {p}", file=sys.stderr)
        return 2
    rec = analyse_complex(p, smiles=p.stem, class_str="conformer")
    print(f"=== {p.stem} conformer-coverage validation ===")
    for k in ["file", "status", "n_frames", "n_rings_total",
              "n_flexible_rings", "n_rings_aromatic_planar_skipped",
              "n_realized_conformers", "pucker_family_diversity",
              "all_rings_single_family", "n_rings_single_family",
              "frac_rings_single_family", "mean_basins_per_ring",
              "n_six_rings", "n_six_rings_reaching_chair", "ring_sizes"]:
        print(f"  {k:<32} {rec.get(k)}")
    print("  ring_type_breakdown (basin level):")
    for sz, d in rec.get("ring_type_breakdown", {}).items():
        print(f"      r{sz}: n_rings={d['n_rings']} "
              f"basins_seen={d['basins_seen']} "
              f"(fine families={d['families_seen']})")
    print("  per-ring basins realized:")
    for pr in rec.get("per_ring", []):
        print(f"      r{pr['ring_size']} idx{pr['atom_indices']} "
              f"-> basins={pr['basins_realized']} "
              f"(fine={pr['families_realized']}, "
              f"dominant={pr['dominant_label']})")
    print("  realized frame fingerprints (basin level):")
    for s in rec.get("realized_fingerprints", []):
        print(f"      {s}")
    # COLLAPSE: every flexible ring frozen in ONE pucker basin across all
    # frames.  For the six-cyclohexyl-ring reference complex the (chemically
    # real) collapse is into the boat-twistboat equatorial basin — the six
    # cyclohexyl rings essentially never reach the chair global minimum.
    collapse = (rec.get("status") == "ok"
                and rec.get("all_rings_single_family") is True
                and rec.get("n_flexible_rings", 0) >= 2
                and rec.get("n_realized_conformers") == 1)
    # Secondary, weaker signal that is ALSO a real failure even if one ring
    # twitches basin once: cyclohexyl rings overwhelmingly miss the chair min.
    n6 = rec.get("n_six_rings", 0)
    n6c = rec.get("n_six_rings_reaching_chair", 0)
    chair_miss = n6 > 0 and n6c <= max(1, n6 // 4)  # <=25% reach chair
    print(f"\n  all_rings_single_BASIN collapse "
          f"(1 realized conformer over {rec.get('n_frames')} frames): "
          f"{'YES' if collapse else 'no'}")
    print(f"  six-ring chair-miss (only {n6c}/{n6} cyclohexyl rings ever reach "
          f"the chair global min): {'YES' if chair_miss else 'no'}")
    caught = collapse or chair_miss
    print(f"  CONFORMER-COLLAPSE CAUGHT: {'PASS' if caught else 'FAIL'}")
    return 0 if caught else 1


def _write_toy_chair_boat(tmp: Path) -> Path:
    """Build a 2-frame cyclohexane toy: frame 1 ideal CHAIR, frame 2 BOAT.

    Ideal cyclohexane geometry from standard internal coordinates (C-C 1.54,
    tetrahedral).  Chair = D3d alternating; boat = C2v with two flagpoles.
    """
    # Ideal chair cyclohexane (Angstrom), carbons only (H omitted — ring
    # perception is heavy-atom; pucker is a carbon-skeleton property).
    # Standard chair coordinates.
    chair = np.array([
        [1.261,  0.728,  0.250],
        [1.261, -0.728, -0.250],
        [0.000, -1.456,  0.250],
        [-1.261, -0.728, -0.250],
        [-1.261,  0.728,  0.250],
        [0.000,  1.456, -0.250],
    ])
    # Boat: same xy hexagon, z pattern = two flagpoles up (atoms 0,3), rest
    # near plane -> C2v boat.
    boat = chair.copy()
    boat[:, 2] = np.array([0.50, -0.25, -0.25, 0.50, -0.25, -0.25])

    def _frame(coords, tag):
        lines = [str(len(coords)), f"toy cyclohexane {tag}"]
        for c in coords:
            lines.append(f"C  {c[0]:.4f}  {c[1]:.4f}  {c[2]:.4f}")
        return "\n".join(lines)

    txt = _frame(chair, "chair") + "\n" + _frame(boat, "boat") + "\n"
    out = tmp / "TOY_chair_boat.xyz"
    out.write_text(txt)
    return out


def zellen_selbsttest() -> int:
    """Proves the three properties on which the manifold cell hangs.  If one
    fails, the count is worthless -- and SILENTLY so, which is why the proof
    lives here and not in someone's head.

    1  SEPARATES conformers:  chair and boat of the same ring are TWO cells.
       (If that fails, the count collapses exactly what we want to build --
        the same mistake as the isomer label.)
    2  MERGES repetitions:  the same frame twice is ONE cell, and
       `redundant_frames` counts the repetition.
    3  NO RMSD, NO THRESHOLD:  a tiny displacement that changes NO basin does
       NOT change the cell -- an RMSD de-duplication would decide here one way
       or the other depending on the threshold."""
    print("=== self-test: the manifold cell ===")
    fehler = 0
    chair = np.array([[1.261, 0.728, 0.250], [1.261, -0.728, -0.250],
                      [0.000, -1.456, 0.250], [-1.261, -0.728, -0.250],
                      [-1.261, 0.728, 0.250], [0.000, 1.456, -0.250]])
    boat = chair.copy()
    boat[:, 2] = np.array([0.50, -0.25, -0.25, 0.50, -0.25, -0.25])
    _mk = lambda P: [("C", float(p[0]), float(p[1]), float(p[2])) for p in P]
    z_chair = manifold_cell(_mk(chair))
    z_boat = manifold_cell(_mk(boat))

    if z_chair is None or z_boat is None:
        print("  ✗ 1 SEPARATE: one cell is None -- the frame could not be evaluated"); fehler += 1
    elif z_chair == z_boat:
        print(f"  ✗ 1 SEPARATE: chair and boat have the SAME cell {z_chair}"); fehler += 1
    else:
        print(f"  ✓ 1 SEPARATE: chair != boat  ({z_chair[1]} vs {z_boat[1]})")

    r = manifold_cells([_mk(chair), _mk(chair), _mk(boat)])
    if r["cells_n"] != 2:
        print(f"  ✗ 2 MERGE: 3 frames (2x chair, 1x boat) -> cells_n={r['cells_n']}, expected 2"); fehler += 1
    elif r["redundant_frames"] != 1:
        print(f"  ✗ 2 MERGE: redundant_frames={r['redundant_frames']}, expected 1"); fehler += 1
    else:
        print(f"  ✓ 2 MERGE: 3 frames -> {r['cells_n']} cells, {r['redundant_frames']} genuinely redundant")

    # 3: displacement clearly BELOW any customary RMSD threshold (0.30 / 0.50 A),
    #    but without a basin change -> the same cell.  No threshold takes part.
    jitter = chair + np.array([0.02, -0.02, 0.01])
    z_j = manifold_cell(_mk(jitter))
    if z_j != z_chair:
        print("  ✗ 3 THRESHOLD-FREE: a 0.02-A displacement changed the cell"); fehler += 1
    else:
        print("  ✓ 3 THRESHOLD-FREE: 0.02-A displacement without basin change -> same cell")

    # 4: the crystal hit -- does the crystal cell lie in the manifold?
    r2 = manifold_cells([_mk(chair), _mk(boat)], crystal_atoms=_mk(boat))
    r3 = manifold_cells([_mk(chair)], crystal_atoms=_mk(boat))
    if not (r2["ccdc_cell_hit"] is True and r3["ccdc_cell_hit"] is False):
        print(f"  ✗ 4 CRYSTAL HIT: with boat {r2['ccdc_cell_hit']}, without {r3['ccdc_cell_hit']}"); fehler += 1
    else:
        print("  ✓ 4 CRYSTAL HIT: boat in the manifold -> True, without boat -> False")

    print(f"=== cell self-test: {'PASSED' if fehler == 0 else str(fehler) + ' FAILURES'} ===")
    return 1 if fehler else 0


def self_test() -> int:
    """Validate the CP classifier on ideal chair vs boat cyclohexane, and prove
    the detector distinguishes a sampled ring (diversity>1, not collapsed)."""
    import tempfile
    print("=== self-test: CP classifier on ideal cyclohexane ===")
    chair = np.array([
        [1.261,  0.728,  0.250],
        [1.261, -0.728, -0.250],
        [0.000, -1.456,  0.250],
        [-1.261, -0.728, -0.250],
        [-1.261,  0.728,  0.250],
        [0.000,  1.456, -0.250],
    ])
    boat = chair.copy()
    boat[:, 2] = np.array([0.50, -0.25, -0.25, 0.50, -0.25, -0.25])
    cp_c = cremer_pople(chair)
    cp_b = cremer_pople(boat)
    lab_c, fam_c = classify_pucker(cp_c)
    lab_b, fam_b = classify_pucker(cp_b)
    print(f"  chair: Q={cp_c['Q']:.3f} theta={cp_c.get('theta',0):.1f} "
          f"phi={cp_c.get('phi',0):.1f} -> {lab_c} / {fam_c}")
    print(f"  boat:  Q={cp_b['Q']:.3f} theta={cp_b.get('theta',0):.1f} "
          f"phi={cp_b.get('phi',0):.1f} -> {lab_b} / {fam_b}")
    cls_ok = (fam_c == "chair" and fam_b in ("boat", "twist-boat"))
    print(f"  classifier chair!=boat: {'PASS' if cls_ok else 'FAIL'}")

    print("\n=== self-test: 2-frame toy (chair frame + boat frame) ===")
    with tempfile.TemporaryDirectory() as td:
        toy = _write_toy_chair_boat(Path(td))
        rec = analyse_complex(toy, smiles="TOY", class_str="toy")
        print(f"  status={rec.get('status')} "
              f"n_flexible_rings={rec.get('n_flexible_rings')} "
              f"n_realized_conformers={rec.get('n_realized_conformers')} "
              f"all_rings_single_family={rec.get('all_rings_single_family')} "
              f"pucker_family_diversity={rec.get('pucker_family_diversity')}")
        for pr in rec.get("per_ring", []):
            print(f"    ring families={pr['families_realized']}")
        toy_ok = (rec.get("status") == "ok"
                  and rec.get("n_realized_conformers") == 2
                  and rec.get("all_rings_single_family") is False
                  and rec.get("pucker_family_diversity", 0) > 1)
    print(f"  detector distinguishes chair-frame from boat-frame "
          f"(diversity>1, NOT collapsed): {'PASS' if toy_ok else 'FAIL'}")
    return 0 if (cls_ok and toy_ok) else 1


# ----------------------------------------------------------------------- #
# CLI
# ----------------------------------------------------------------------- #
def main(argv: Optional[List[str]] = None) -> int:
    ap = argparse.ArgumentParser(
        description=__doc__,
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
    ap.add_argument("--validate-collapse", default=None, metavar="FILE",
                    help="run the collapse check on ONE multi-frame XYZ file "
                         "(e.g. a reference complex with several cyclohexyl rings)")
    ap.add_argument("--self-test", action="store_true")
    args = ap.parse_args(argv)

    if args.self_test:
        rc = self_test()
        return zellen_selbsttest() or rc
    if args.validate_collapse:
        return validate_collapse(args.validate_collapse)
    if not args.archive:
        ap.error("archive required (or --validate-collapse FILE / --self-test)")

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

    print("=== conformer-coverage summary ===")
    for k in ["archive", "n_files", "n_ok", "n_with_flexible_ring",
              "n_with_multi_flexible_ring", "n_conformer_collapsed",
              "frac_flexible_collapsed", "n_multi_flexible_collapsed",
              "frac_multi_flexible_collapsed", "mean_families_per_ring"]:
        print(f"  {k:<32} {summ.get(k)}")
    print(f"  status_counts: {summ.get('status_counts')}")
    print(f"  six_ring_chair_reach: {summ.get('six_ring_chair_reach')}")
    print(f"  realized_conformer_count_distribution: "
          f"{summ.get('realized_conformer_count_distribution')}")
    print("  ring_size_stats:")
    for sz, d in summ.get("ring_size_stats", {}).items():
        print(f"      r{sz}: n_rings={d['n_flexible_rings']:<5} "
              f"meanBasins={d['mean_basins_per_ring']:<5} "
              f"fracSingleBasin={d['frac_single_basin']}")
    print("  class_collapse_ranking (top 12):")
    for d in summ.get("class_collapse_ranking", [])[:12]:
        print(f"      {d['class']:<14} n={d['n']:<5} "
              f"fracCollapsed={d['frac_collapsed']}")
    print(f"  jsonl: {summ.get('_jsonl_path')}")
    print(f"  summary: {summ.get('_summary_path')}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
