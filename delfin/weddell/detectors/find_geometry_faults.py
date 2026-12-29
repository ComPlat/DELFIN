#!/usr/bin/env python
"""find_geometry_faults.py — Universal geometry-fault detector (both ends).

A single, element-universal, geometry-only detector that covers the two
failure ends the user named:

    A) COLLISIONS — atoms too close (the molecule got crushed / overlapped)
    B) BREAKS     — bonds too long, atoms detached, or the molecule
                    fragmented into pieces (the user's new "think about
                    breaks" ask)

Everything is pure geometry: NO SMILES, NO refcode, NO element-list
hardcode.  Works for H, transition + main-group metals, and every element
combination, using the Pyykkoe/Cordero covalent-radii table shared with
find_md_break.py / find_xh_integrity.py.

Definitions (all relative to Sigma = r_cov(i) + r_cov(j))
---------------------------------------------------------
COLLISION (A)
    A pair that is NOT a genuine bond but sits closer than
        max(COLLISION_FACTOR * Sigma, COLLISION_ABS_FLOOR).
    A "genuine bond" is any pair whose distance lies in the rough bonding
    window [BOND_MIN_FACTOR, BOND_MAX_FACTOR] * Sigma — we never flag a
    normal bond as a collision.  Anything below the absolute floor is a hard
    catch regardless of element pair (e.g. two atoms at 0.000 A).
    Categorized: hh / heavy_h / heavy_heavy / metal_x.

BREAKS (B)
  1. OVER-STRETCHED bond: a pair that SHOULD be bonded — they are each
     other's mutual nearest neighbour (or nearest-neighbour one way and
     inside a plausible window) AND inside the bonding-attempt window — but
     whose distance exceeds OVERSTRETCH_FACTOR * Sigma.  A stretched /
     breaking bond.
  2. ISOLATED atom: an atom whose NEAREST other atom is farther than
     ISOLATED_FACTOR * Sigma_nearest (and, for H, no parent within
     ISOLATED_H_ABS A).  A floating / detached atom.
  3. FRAGMENTATION: build the covalent-bond graph (pair bonded if
     d <= GRAPH_BOND_FACTOR * Sigma); count connected components.
     CONTEXT-AWARE (calibrated against 197 real CCDC crystals, 2026-06):
     a real crystal routinely has >1 heavy component — a metal complex
     plus a counter-ion / solvent, or two molecules in the asymmetric
     unit (Z'>=2, e.g. two equal Mo complexes, [57,57], [40,40] heavy).
     Those are LEGITIMATE and must NOT be flagged.  A structure is BROKEN
     only when the COMPLEX ITSELF fragmented: a ligand-sized (>= LARGE_FRAG
     heavy atoms) METAL-FREE fragment that sits in the near-contact band
     (GRAPH_BOND_FACTOR < d/Sigma <= NEAR_CONTACT_FACTOR) to a metal in
     another fragment — i.e. a piece that just slipped off the metal
     (decoordinated ligand) rather than a separate species at true
     ionic / van-der-Waals separation.  Counter-ions / solvent are small
     (<= 5 heavy) and/or sit at true separation (ratio > NEAR_CONTACT).
     When there is no metal anywhere (all-organic input), a split is
     called only if >= 2 LARGE heavy fragments exist (a single-SMILES
     organic that broke into comparable pieces).
     We report n_fragments + n_heavy_fragments_raw (raw component counts,
     diagnostic) AND the context-aware n_heavy_fragments (== 1 unless a
     genuine break is detected) + largest_fragment_size.

Determinism: sorted file + atom iteration, no randomness except the
reproducible --sample (fixed seed).  Never crashes: every per-frame /
per-file body is guarded; a parse failure yields a record with a
``n_bad_frames`` marker rather than an exception.  Multi-frame XYZ aware:
counts are summed across frames, worst-case extremes tracked, the examples
list comes from the most-defective frame.

Usage
-----
    python find_geometry_faults.py <archive_dir|xyz_file> [...] \
        [--output JSONL] [--sample N] [--seed S] [--quiet]

Output
------
    Per-file JSONL record (one per file):
        {file, header, n_frames, n_bad_frames,
         n_collision, n_collision_by_cat{hh,heavy_h,heavy_heavy,metal_x},
         n_overstretched, n_isolated, n_fragments, n_heavy_fragments,
         largest_fragment_size, worst_collision_dist, worst_stretch_ratio,
         examples[<=EXAMPLE_CAP]}
    Per-pool aggregate scalars (discriminative) printed as JSON summary on
    stdout (read by the run_all_detectors wrapper):
        geomfault_n_files, geomfault_n_collisions,
        geomfault_n_files_with_collision, geomfault_n_overstretched,
        geomfault_n_isolated, geomfault_n_files_fragmented,
        geomfault_pct_files_clean, geomfault_worst_collision_dist
"""
from __future__ import annotations

import argparse
import json
import math
import os
import random
import sys
from pathlib import Path
from typing import Dict, Iterator, List, Optional, Tuple

# -----------------------------------------------------------------------------
# Periodic-table data (indexed by atomic number Z) — kept byte-consistent with
# find_md_break.py / find_xh_integrity.py / delfin/_coord_angle_corrector.py.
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

# Pyykkoe 2009 single-bond covalent radii (A).  Same table as the sibling
# detectors.  Anything not present falls back to _COV_DEFAULT (universal).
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
_COV_DEFAULT = 1.50  # universal fallback for unknown / exotic symbols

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


def _rcov(sym: str) -> float:
    return _COV_RADII.get(sym, _COV_DEFAULT)


def _is_metal_sym(sym: str) -> bool:
    z = _SYMBOL_TO_Z.get(sym)
    return z is not None and z in _METAL_Z


# -----------------------------------------------------------------------------
# Calibrated thresholds (all relative to Sigma = r_cov_i + r_cov_j).
# -----------------------------------------------------------------------------

# --- Bonding windows ---
# Genuine-bond window (a pair this close-to-Sigma is treated as a real bond,
# never a collision).  Rough per the spec: roughly [0.5, 1.3] * Sigma.
BOND_MIN_FACTOR = 0.50
BOND_MAX_FACTOR = 1.30
# Plausible bonding-ATTEMPT window for the over-stretch check: a pair within
# this (wider) band is "trying to be a bond" so a too-long one is a stretch.
# Must sit ABOVE OVERSTRETCH_FACTOR so the stretched band
# (OVERSTRETCH_FACTOR, BOND_ATTEMPT_MAX_FACTOR] * Sigma is non-empty; pairs
# beyond this cap are handled by the isolated-atom check instead.
BOND_ATTEMPT_MAX_FACTOR = 1.90   # upper edge of "this pair wants to bond"

# --- A) Collisions ---
COLLISION_FACTOR = 0.70          # d < 0.70 * Sigma => too close
COLLISION_ABS_FLOOR = 0.80       # hard catch: d < 0.80 A regardless of pair

# --- B1) Over-stretched bond ---
OVERSTRETCH_FACTOR = 1.40        # bonded-pair d > 1.40 * Sigma => stretched

# --- B2) Isolated atom ---
ISOLATED_FACTOR = 1.60           # nearest neighbour farther than 1.60 * Sigma
ISOLATED_H_ABS = 1.50            # AND for H: no heavy/any parent within 1.50 A

# --- B3) Fragmentation (covalent-graph bond test) ---
GRAPH_BOND_FACTOR = 1.30         # pair bonded in graph if d <= 1.30 * Sigma
COORD_MAX = 2.95                 # atom within this of a metal = coordinated donor; two donors
                                 # sharing a metal are cis (not a stretched bond to each other)

# --- B3-context) Context-aware fragmentation / isolated calibration --------
# Calibrated against the 197 real CCDC reference crystals (2026-06).
#
# Fragmentation: a multi-component crystal is BROKEN only when a *ligand-sized*
# METAL-FREE fragment sits in the near-contact band to a metal in another
# fragment (a decoordinated ligand that just slipped off), or when an
# all-organic input split into >=2 large pieces.
#
# Derivation (CCDC reference, metal-free fragments by closest-to-metal ratio):
#   * legit counter-ions / solvent that sit close to a metal (ratio <= 1.6) are
#     all SMALL: max heavy size = 5 (two reference crystals: 4 and 5).  The smallest legit
#     LARGE (>=6 heavy) metal-free fragment approaches a metal no closer than
#     ratio 1.637 (one crystal, heavy=6) and another (heavy=17) at 1.639.
#   * the broken Mo-arene build's detached arene (heavy=14) sits at ratio 1.43.
#   * decoordinate-mutated CCDC ligands sit at ratio 1.32-1.55.
#   => LARGE_FRAG_HEAVY=6 and NEAR_CONTACT_FACTOR=1.55 cleanly separate every
#      genuine break from every legit counter-ion (zero CCDC false-positives,
#      margin 1.43 -> 1.55 -> 1.637).
LARGE_FRAG_HEAVY = 6        # a fragment is "ligand-sized" if it has >= 6 heavy
NEAR_CONTACT_FACTOR = 1.55  # metal-free frag this close to a metal = slipped-off
ALL_ORGANIC_SPLIT_HEAVY = 6  # all-organic: >=2 fragments each >= this -> split

# Isolated atom (context-aware): a lone counter-ion / solvent atom (a single
# Cl-/I-/Na+, a water O) at true ionic / vdW separation is NOT a defect.  An
# atom is only "isolated" (a defect) when it should be bonded but slipped just
# past the bond cutoff into the near-contact band — i.e. it detached from a
# fragment it belongs to.  Calibration (CCDC reference):
#   * 42 of 57 raw isolated atoms are terminal metal-hydrides (H whose nearest
#     neighbour is a metal at the M-H bond length 1.5-1.9 A, ratio <= 1.11) ->
#     the metal IS the parent; recognising it removes all 42.
#   * the remaining 15 are counter-ions / solvent (Cl/I/O) at ratio >= 1.69 ->
#     true separation, not a defect.
# So an atom is isolated iff its nearest neighbour sits in the near-contact
# band (GRAPH_BOND_FACTOR < ratio <= ISOLATED_NEAR_CONTACT): close enough that
# it *wants* to bond there but isn't.  Bonded (ratio <= GRAPH_BOND_FACTOR) and
# truly-separate (ratio > ISOLATED_NEAR_CONTACT) are both NOT isolated.
ISOLATED_NEAR_CONTACT = 1.60     # nearest-neighbour ratio ceiling for "detached"

# Counter-ion exemption (CCDC eye-validation 2026-06-11).  A single monatomic
# halide / alkali / alkaline-earth atom (zero covalent bonds) is, by chemical
# necessity, a non-coordinating counter-ion — a normal multi-component-crystal
# component, NOT a structural break — even when it sits in the near-contact band
# to an H-bond donor or another anion (one crystal's Br- nearest an H at ratio 1.56,
# another's Cl- nearest a Cl at ratio 1.35).  A slipped-off *ligand* is multi-atom
# and/or sits next to the METAL it fell from, so the exemption is withheld when
# the lone atom's nearest neighbour is a metal (then it is a real decoordination
# defect and stays flagged).  Element-based + nearest-is-metal gate => universal,
# never SMILES-specific; the Mo-arene build's isolated C/H/N/O complex atoms are unaffected.
_COUNTERION_ELEMS = frozenset({
    "F", "Cl", "Br", "I", "At",                  # halide anions
    "Li", "Na", "K", "Rb", "Cs",                  # alkali cations
    "Mg", "Ca", "Sr", "Ba",                       # alkaline-earth cations
})

# Cap on the per-file examples list.
EXAMPLE_CAP = 12


# -----------------------------------------------------------------------------
# XYZ parsing (multi-frame) — same contract as the sibling detectors.
# -----------------------------------------------------------------------------

def parse_multiframe_xyz(
    path: Path,
) -> Iterator[Tuple[str, List[Tuple[str, float, float, float]]]]:
    """Yield (header, atoms) for each frame.  Malformed frames are skipped."""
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
                atoms.append((parts[0], float(parts[1]),
                              float(parts[2]), float(parts[3])))
            except ValueError:
                continue
        if len(atoms) == natoms and natoms > 0:
            yield header, atoms
        i += 2 + natoms


# -----------------------------------------------------------------------------
# Geometry helpers
# -----------------------------------------------------------------------------

def _dist(a: Tuple[str, float, float, float],
          b: Tuple[str, float, float, float]) -> float:
    return math.sqrt((a[1] - b[1]) ** 2 + (a[2] - b[2]) ** 2 +
                     (a[3] - b[3]) ** 2)


def _pair_cat(si: str, sj: str) -> str:
    """Collision category for an element pair (deterministic)."""
    mi = _is_metal_sym(si)
    mj = _is_metal_sym(sj)
    if mi or mj:
        return "metal_x"
    hi = (si == "H")
    hj = (sj == "H")
    if hi and hj:
        return "hh"
    if hi or hj:
        return "heavy_h"
    return "heavy_heavy"


def _components(n: int, adj: List[List[int]]) -> List[List[int]]:
    """Connected components of an undirected graph given as adjacency lists.

    Iterative DFS (no recursion-depth risk), deterministic component order."""
    seen = [False] * n
    comps: List[List[int]] = []
    for start in range(n):
        if seen[start]:
            continue
        stack = [start]
        seen[start] = True
        comp: List[int] = []
        while stack:
            v = stack.pop()
            comp.append(v)
            for w in adj[v]:
                if not seen[w]:
                    seen[w] = True
                    stack.append(w)
        comp.sort()
        comps.append(comp)
    return comps


# -----------------------------------------------------------------------------
# Per-frame analysis
# -----------------------------------------------------------------------------

def organic_salt_on() -> bool:
    """The WEDDELL2_ORGANIC_SALT switch, read at call time.

    An ION PAIR (tosylate, besylate, picrate, tetraphenylborate ...) is two
    components by its SMILES, so the all-organic split rule must count the
    fragments the SMILES declares before it calls a metal-free structure broken.
    Default OFF: with it off every reading is the base's.
    """
    return os.environ.get("WEDDELL2_ORGANIC_SALT", "0").strip() == "1"


def smiles_fragment_sizes(smiles):
    """Heavy-atom count of each dot-separated fragment of the SMILES, or None.

    REUSES the eye's own SMILES heavy-graph reader
    (delfin.weddell.tools.eye_integrity.smiles_bond_graph, the same reader
    find_inter_ligand_clash.smiles_anchored_adjacency uses) instead of parsing a
    second time: the fragments are the connected components of its bond list,
    counted with this module's own _components.  None whenever no SMILES is known,
    RDKit is absent or the parse fails -- the caller then keeps today's rule.
    """
    if not smiles:
        return None
    try:
        from delfin.weddell.tools.eye_integrity import smiles_bond_graph
    except Exception:
        return None
    hs, bonds = smiles_bond_graph(smiles)
    if not hs or bonds is None:
        return None
    adj = [[] for _ in range(len(hs))]
    for a, b, _is_metal in bonds:
        adj[a].append(b)
        adj[b].append(a)
    comps = _components(len(hs), adj)
    return [len(c) for c in comps]


def analyze_frame(atoms: List[Tuple[str, float, float, float]],
                  smiles_fragments: Optional[List[int]] = None) -> Dict:
    """Analyse one frame.  Returns counts + an examples list.

    All three break checks and the collision check share a single O(N^2)
    distance pass over the upper triangle, so the cost is one pass per frame.
    """
    n = len(atoms)
    syms = [a[0] for a in atoms]
    rcov = [_rcov(s) for s in syms]

    # Per-atom nearest-neighbour bookkeeping for the isolated-atom check.
    nn_dist = [float("inf")] * n        # distance to nearest other atom
    nn_idx = [-1] * n                   # index of that nearest atom
    h_parent_dist = [float("inf")] * n  # for H: dist to nearest heavy parent
    h_parent_idx = [-1] * n             # for H: index of that nearest parent

    # Covalent-bond graph adjacency for fragmentation.
    adj: List[List[int]] = [[] for _ in range(n)]

    n_collision = 0
    cat_counts = {"hh": 0, "heavy_h": 0, "heavy_heavy": 0, "metal_x": 0}
    worst_collision: Optional[float] = None
    worst_collision_ex: Optional[Dict] = None

    overstretch_examples: List[Dict] = []
    n_overstretched = 0
    worst_stretch_ratio: Optional[float] = None
    worst_stretch_ex: Optional[Dict] = None

    collision_examples: List[Dict] = []

    # Mutual-nearest-neighbour bookkeeping: remember each pair's distance so
    # the over-stretch check can ask "are they each other's nearest?".
    # We compute nearest first, then a second cheap pass classifies stretch.
    # To stay single-pass + deterministic we cache per-pair geometry only for
    # pairs inside the bonding-attempt window (the only stretch candidates).
    stretch_candidates: List[Tuple[int, int, float, float]] = []  # i,j,d,sigma

    for i in range(n):
        si = syms[i]
        ai = atoms[i]
        ri = rcov[i]
        for j in range(i + 1, n):
            sj = syms[j]
            rj = rcov[j]
            d = _dist(ai, atoms[j])
            sigma = ri + rj
            # --- nearest-neighbour update (both directions) ---
            if d < nn_dist[i]:
                nn_dist[i] = d
                nn_idx[i] = j
            if d < nn_dist[j]:
                nn_dist[j] = d
                nn_idx[j] = i
            # H-parent distance (nearest non-H atom) for the H-isolated rule
            if si == "H" and sj != "H" and d < h_parent_dist[i]:
                h_parent_dist[i] = d
                h_parent_idx[i] = j
            if sj == "H" and si != "H" and d < h_parent_dist[j]:
                h_parent_dist[j] = d
                h_parent_idx[j] = i

            # --- covalent-bond graph edge ---
            if d <= GRAPH_BOND_FACTOR * sigma:
                adj[i].append(j)
                adj[j].append(i)

            # --- genuine-bond test (used by collision + stretch) ---
            in_bond_window = (BOND_MIN_FACTOR * sigma <= d
                              <= BOND_MAX_FACTOR * sigma)

            # --- A) collision ---
            coll_thresh = max(COLLISION_FACTOR * sigma, COLLISION_ABS_FLOOR)
            if d < coll_thresh and not in_bond_window:
                cat = _pair_cat(si, sj)
                cat_counts[cat] += 1
                n_collision += 1
                ex = {
                    "kind": "collision", "cat": cat,
                    "i": i, "j": j, "si": si, "sj": sj,
                    "d": round(d, 3), "sigma": round(sigma, 3),
                    "ratio": round(d / sigma, 3) if sigma > 0 else None,
                }
                if worst_collision is None or d < worst_collision:
                    worst_collision = d
                    worst_collision_ex = ex
                if len(collision_examples) < EXAMPLE_CAP:
                    collision_examples.append(ex)

            # --- stretch candidate (pair wants to bond but is over-far) ---
            # Inside the attempt window's lower half (they are clearly the
            # right kind of contact) but beyond the over-stretch factor.
            if d <= BOND_ATTEMPT_MAX_FACTOR * sigma:
                stretch_candidates.append((i, j, d, sigma))

    # --- B1) over-stretched bonds ---
    # A pair is a stretched bond when it is each other's MUTUAL nearest
    # neighbour (the spec's "they are each other's nearest neighbor" — a clear
    # "this is the bond" signal, immune to long non-bonded contacts that merely
    # fall in the wide attempt window) AND its distance exceeds the
    # over-stretch factor while still inside the bonding-attempt window.
    # Atoms whose mutual partner is beyond the attempt window are handled by
    # the isolated-atom check instead.
    seen_stretch = set()
    metal_idx = [k for k in range(n) if _is_metal_sym(syms[k])]
    for (i, j, d, sigma) in stretch_candidates:
        if sigma <= 0:
            continue
        ratio = d / sigma
        if ratio <= OVERSTRETCH_FACTOR:
            continue
        mutual = (nn_idx[i] == j and nn_idx[j] == i)
        if not mutual:
            continue
        # cis-donor / geminal exclusion (mirrors whole_system_anomaly): two donors on the SAME
        # metal (cis O-O ~2.1-2.9 on a high-CN lanthanide/actinide) or two atoms sharing a
        # covalent neighbour (geminal 1-3: nitrate O-O bonded to a common N, thiocyanate N-S via
        # a common C) are each other's mutual nearest but are NOT a stretched bond.
        if set(adj[i]) & set(adj[j]):                       # geminal (shared bonded neighbour)
            continue
        # cis / bridging donors on a metal framework: two atoms EACH coordinated to a metal -- the
        # SAME one (cis pair) OR DIFFERENT ones on a polynuclear core (adjacent bridging mu-O/OH,
        # ~2.2 A apart, geminal across the core) -- are NOT a breaking covalent bond.  (100% of clean
        # overstretch fires are this pattern: cluster mu-O-O on Gd/Ho/U at ~2.22 A -- FP audit 2026-07-15.)
        i_coord = any(_dist(atoms[i], atoms[m]) <= COORD_MAX for m in metal_idx)
        j_coord = any(_dist(atoms[j], atoms[m]) <= COORD_MAX for m in metal_idx)
        if i_coord and j_coord:                             # both metal-coordinated (cis / bridging)
            continue
        # An H-H mutual pair is never a covalent bond (H is monovalent): two
        # H whose mutual nearest is each other at 1.4-1.9*Sigma are detached
        # from their parents -> that is an isolated/clash situation, not a
        # "stretched bond".  Require at least one non-H partner so the
        # over-stretch count means a genuine breaking bond.
        if syms[i] == "H" and syms[j] == "H":
            continue
        key = (i, j)
        if key in seen_stretch:
            continue
        seen_stretch.add(key)
        n_overstretched += 1
        ex = {
            "kind": "overstretch",
            "i": i, "j": j, "si": syms[i], "sj": syms[j],
            "d": round(d, 3), "sigma": round(sigma, 3),
            "ratio": round(ratio, 3), "mutual_nn": bool(mutual),
        }
        if worst_stretch_ratio is None or ratio > worst_stretch_ratio:
            worst_stretch_ratio = ratio
            worst_stretch_ex = ex
        if len([e for e in overstretch_examples]) < EXAMPLE_CAP:
            overstretch_examples.append(ex)

    # --- B2) isolated atoms (CONTEXT-AWARE) ---
    # An atom is "isolated" (a defect) only if it should be bonded but slipped
    # just past the bond cutoff into the near-contact band — i.e. it detached
    # from a fragment it belongs to.  A bonded atom (nearest within the bond
    # window, ratio <= GRAPH_BOND_FACTOR, includes terminal metal-hydrides where
    # the metal is the parent) is NOT isolated; a lone counter-ion / solvent
    # atom at true ionic / vdW separation (ratio > ISOLATED_NEAR_CONTACT) is a
    # legitimate separate species and NOT a defect.
    n_isolated = 0
    isolated_examples: List[Dict] = []
    if n >= 2:
        for i in range(n):
            ni = nn_idx[i]
            if ni < 0:
                # No neighbour at all (only possible if n==1, guarded above).
                continue
            if syms[i] == "H":
                # H is monovalent: its rightful PARENT is the nearest HEAVY atom
                # (a metal counts — terminal M-H is a real bond), never another
                # H.  An H-H contact (geminal H's, ~0.9 A) is NOT a bond and
                # must not mask an H from this check.  Use the heavy-parent
                # distance, and the heavy parent's own sigma, for the ratio.
                pj = h_parent_idx[i]
                if pj < 0:
                    # No heavy atom anywhere -> use the nearest atom of any kind
                    # so a truly lone H in an all-H frame can still register.
                    pj = ni
                    hp = nn_dist[i]
                else:
                    hp = h_parent_dist[i]
                sigma_h = rcov[i] + rcov[pj]
                if sigma_h <= 0:
                    continue
                ratio = hp / sigma_h
                # Bonded to its heavy parent -> fine.
                if ratio <= GRAPH_BOND_FACTOR:
                    continue
                # Near-contact band: detached from the heavy atom it belongs to.
                if ratio <= ISOLATED_NEAR_CONTACT:
                    n_isolated += 1
                    if len(isolated_examples) < EXAMPLE_CAP:
                        isolated_examples.append({
                            "kind": "isolated", "i": i, "si": syms[i],
                            "nn_idx": pj, "nn_sym": syms[pj],
                            "nn_dist": round(hp, 3),
                            "ratio": round(ratio, 3),
                        })
                continue
            # An atom with ANY covalent bond (adj non-empty) is part of a fragment, NOT an
            # isolated/detached atom, even when its NEAREST atom is a closer non-bonded contact
            # (a cis-donor O on the same metal, or a geminal 1-3 neighbour).  A decoordinated
            # ligand keeps its internal bonds and is caught by the fragmentation check (B3).
            if adj[i]:
                continue
            # A METAL atom is never "isolated": large/heavy metals (Bi, lanthanides, Pb, Sb)
            # have long, variable coordinate bonds — a Bi crystal's Bi-S at 3.3 A is a real long Bi-S
            # contact, not a detached atom.  A metal's coordination completeness is judged by the
            # coordination-number axis, NOT the isolated-atom heuristic (which is tuned for a
            # light donor that slipped just past its covalent bond).  Universal, element-based.
            if _is_metal_sym(syms[i]):
                continue
            sigma = rcov[i] + rcov[ni]
            if sigma <= 0:
                continue
            ratio = nn_dist[i] / sigma
            # Bonded to its nearest neighbour (covalent-graph bond) -> fine.
            if ratio <= GRAPH_BOND_FACTOR:
                continue
            # Coordinated to a metal: an atom whose nearest neighbour is a METAL within
            # coordination distance is a (possibly Jahn-Teller-elongated) donor, NOT isolated
            # (a Cu crystal's Cu-O 2.65A is a real long Cu-O, not a slipped ligand).  A ligand that truly
            # slipped off sits > COORD_MAX from the metal and still fires.
            if _is_metal_sym(syms[ni]) and nn_dist[i] < COORD_MAX:
                continue
            # Counter-ion exemption: a lone monatomic halide / alkali / alkaline-
            # earth atom (it has zero covalent bonds, else it would not reach this
            # branch) is a non-coordinating counter-ion -> NOT a defect, UNLESS
            # its nearest neighbour is a metal (then it is a ligand that slipped
            # off the metal -> a real decoordination defect, kept flagged).
            if syms[i] in _COUNTERION_ELEMS and not _is_metal_sym(syms[ni]):
                continue
            # Near-contact band: it wants to bond there but is just past the
            # cutoff -> detached atom (a defect).  Beyond the ceiling it is a
            # genuinely separate counter-ion / solvent species -> NOT a defect.
            if ratio <= ISOLATED_NEAR_CONTACT:
                n_isolated += 1
                if len(isolated_examples) < EXAMPLE_CAP:
                    isolated_examples.append({
                        "kind": "isolated", "i": i, "si": syms[i],
                        "nn_idx": ni, "nn_sym": syms[ni],
                        "nn_dist": round(nn_dist[i], 3),
                        "ratio": round(ratio, 3),
                        "thresh": round(ISOLATED_NEAR_CONTACT * sigma, 3),
                    })

    # --- B3) fragmentation (CONTEXT-AWARE) ---
    comps = _components(n, adj) if n > 0 else []
    n_fragments = len(comps)
    heavy_comps = [c for c in comps
                   if any(syms[k] != "H" for k in c)]
    n_heavy_fragments_raw = len(heavy_comps)
    comp_sizes = sorted((len(c) for c in comps), reverse=True)
    largest_fragment_size = comp_sizes[0] if comp_sizes else 0
    heavy_comp_sizes = sorted(
        (sum(1 for k in c if syms[k] != "H") for c in heavy_comps),
        reverse=True,
    )

    # Per-atom component id (for the metal-proximity test below).
    comp_id = [-1] * n
    for cid, c in enumerate(comps):
        for k in c:
            comp_id[k] = cid
    # Heavy-atom count + metal-atom count per component.
    comp_heavy = [0] * len(comps)
    comp_metal = [0] * len(comps)
    for cid, c in enumerate(comps):
        comp_heavy[cid] = sum(1 for k in c if syms[k] != "H")
        comp_metal[cid] = sum(1 for k in c if _is_metal_sym(syms[k]))
    metal_idx = [i for i in range(n) if _is_metal_sym(syms[i])]
    any_metal = bool(metal_idx)

    # Decide: did the COMPLEX ITSELF fragment?  (Context-aware — see header.)
    #
    #   (a) metal-bearing input: a ligand-sized (>= LARGE_FRAG_HEAVY) METAL-FREE
    #       fragment that sits in the near-contact band (ratio <=
    #       NEAR_CONTACT_FACTOR) to a metal in ANOTHER fragment is a ligand that
    #       just slipped off the metal -> BROKEN.  Counter-ions / solvent are
    #       small and/or sit at true separation -> not flagged.
    #   (b) all-organic input (no metal anywhere): a single-SMILES organic that
    #       broke shows >= 2 LARGE heavy fragments of comparable size.
    fragmented = False
    frag_reason: Optional[Dict] = None
    if n_heavy_fragments_raw > 1:
        if any_metal:
            # Examine each metal-free, ligand-sized fragment.
            for cid, c in enumerate(comps):
                if comp_metal[cid] > 0 or comp_heavy[cid] < LARGE_FRAG_HEAVY:
                    continue
                # closest approach (min ratio) to any metal in another fragment
                best_ratio = None
                best_d = None
                best_pair = None
                for k in c:
                    rk = rcov[k]
                    ak = atoms[k]
                    for mi in metal_idx:
                        if comp_id[mi] == cid:
                            continue
                        d = _dist(ak, atoms[mi])
                        sigma = rk + rcov[mi]
                        if sigma <= 0:
                            continue
                        r = d / sigma
                        if best_ratio is None or r < best_ratio:
                            best_ratio = r
                            best_d = d
                            best_pair = (syms[k], syms[mi])
                # A metal-free fragment is DECOORDINATED only if it sits in the near-contact
                # band AND is genuinely NOT coordinated — its closest metal approach is beyond
                # the coordinate-bond ceiling (best_d > COORD_MAX).  A fragment with an atom
                # within COORD_MAX (2.95 A) of a metal IS coordinated via a (possibly long,
                # dative) M-L bond — triflate/sulfonate/aqua at 2.4-2.7 A, a metal-BRIDGED
                # ligand at 2.1 A — a real ligand, not a slipped-off one.  Without this gate the
                # detector fired sev-8 on PERFECT crystals (Zn-O 2.51, Cu-O 2.38,
                # a 6xHg-bridged perfluoroaryl at 2.08, each in a different crystal).  The Mo-arene build's true detached arene sits
                # at 3.07 A (> COORD_MAX) -> still flagged.  Same 2.95 A ceiling topoloss uses.
                if (best_ratio is not None and best_ratio <= NEAR_CONTACT_FACTOR
                        and best_d is not None and best_d > COORD_MAX):
                    fragmented = True
                    frag_reason = {
                        "kind": "fragmented", "mode": "decoord_ligand",
                        "frag_heavy": comp_heavy[cid],
                        "near_metal_ratio": round(best_ratio, 3),
                        "near_metal_dist": round(best_d, 3),
                        "pair": list(best_pair) if best_pair else None,
                    }
                    break
        else:
            # All-organic: split iff >= 2 fragments are each "large".
            n_large = sum(1 for cid in range(len(comps))
                          if comp_heavy[cid] >= ALL_ORGANIC_SPLIT_HEAVY)
            if organic_salt_on() and smiles_fragments is not None:
                # WEDDELL2_ORGANIC_SALT: an ION PAIR is two large components BY ITS
                # SMILES, so it is broken only when the frame has MORE large
                # components than the SMILES declares (one ion torn in half).
                n_expected = sum(1 for k in smiles_fragments
                                 if k >= ALL_ORGANIC_SPLIT_HEAVY)
                if n_large > n_expected:
                    fragmented = True
                    frag_reason = {
                        "kind": "fragmented", "mode": "organic_split",
                        "n_large_fragments": n_large,
                        "n_large_fragments_expected": n_expected,
                        "heavy_sizes": heavy_comp_sizes[:6],
                    }
            elif n_large >= 2:
                fragmented = True
                frag_reason = {
                    "kind": "fragmented", "mode": "organic_split",
                    "n_large_fragments": n_large,
                    "heavy_sizes": heavy_comp_sizes[:6],
                }

    # n_heavy_fragments keeps its field semantics for the consumers
    # (structure_intact / run_all_detectors test "> 1" == genuine breakage):
    # it is 2 only when the context-aware verdict says the complex split, else
    # 1 (legitimate multi-component crystal collapses to a single "intact"
    # count).  The RAW component count is preserved as n_heavy_fragments_raw.
    n_heavy_fragments = 2 if fragmented else min(1, n_heavy_fragments_raw)

    # Assemble examples: collisions first (they are the loudest), then the
    # break categories, then the fragmentation reason, capped overall.
    frag_examples: List[Dict] = [frag_reason] if frag_reason else []
    examples: List[Dict] = []
    for src in (collision_examples, overstretch_examples, isolated_examples,
                frag_examples):
        for e in src:
            if len(examples) >= EXAMPLE_CAP:
                break
            examples.append(e)

    return {
        "n_atoms": n,
        "n_collision": n_collision,
        "cat_counts": cat_counts,
        "n_overstretched": n_overstretched,
        "n_isolated": n_isolated,
        "n_fragments": n_fragments,
        "n_heavy_fragments": n_heavy_fragments,
        "n_heavy_fragments_raw": n_heavy_fragments_raw,
        "fragmented": bool(fragmented),
        "largest_fragment_size": largest_fragment_size,
        "heavy_fragment_sizes": heavy_comp_sizes[:6],
        "worst_collision_dist": (round(worst_collision, 3)
                                 if worst_collision is not None else None),
        "worst_stretch_ratio": (round(worst_stretch_ratio, 3)
                                if worst_stretch_ratio is not None else None),
        "examples": examples,
        "_defects": (n_collision + n_overstretched + n_isolated
                     + (1 if fragmented else 0)),
    }


# -----------------------------------------------------------------------------
# Per-file analysis (multi-frame aware)
# -----------------------------------------------------------------------------

def analyze_file(path: Path) -> Dict:
    """Per-file analysis.  One JSONL record per file.

    Counts are summed across frames; worst-case extremes are tracked; the
    examples list comes from the most-defective frame for localization.
    Never raises — a parse failure is recorded as ``n_bad_frames``.
    """
    n_frames = 0
    n_bad_frames = 0
    first_header: Optional[str] = None

    n_collision = 0
    cat_counts = {"hh": 0, "heavy_h": 0, "heavy_heavy": 0, "metal_x": 0}
    n_overstretched = 0
    n_isolated = 0
    # Fragmentation: report the worst (max) over frames — a single broken
    # frame is enough to call the file fragmented.
    max_n_fragments = 0
    max_n_heavy_fragments = 0          # context-aware (2 iff a frame broke)
    max_n_heavy_fragments_raw = 0      # raw component count (diagnostic)
    any_fragmented = False
    largest_fragment_size = 0
    worst_collision_dist: Optional[float] = None
    worst_stretch_ratio: Optional[float] = None

    best_frame_examples: List[Dict] = []
    best_frame_defects = -1

    try:
        for header, atoms in parse_multiframe_xyz(path):
            if first_header is None:
                first_header = header
            try:
                r = analyze_frame(atoms)
            except Exception:
                n_bad_frames += 1
                continue
            n_frames += 1
            n_collision += r["n_collision"]
            for k in cat_counts:
                cat_counts[k] += r["cat_counts"][k]
            n_overstretched += r["n_overstretched"]
            n_isolated += r["n_isolated"]
            if r["n_fragments"] > max_n_fragments:
                max_n_fragments = r["n_fragments"]
            if r["n_heavy_fragments"] > max_n_heavy_fragments:
                max_n_heavy_fragments = r["n_heavy_fragments"]
            if r["n_heavy_fragments_raw"] > max_n_heavy_fragments_raw:
                max_n_heavy_fragments_raw = r["n_heavy_fragments_raw"]
            if r["fragmented"]:
                any_fragmented = True
            if r["largest_fragment_size"] > largest_fragment_size:
                largest_fragment_size = r["largest_fragment_size"]
            if r["worst_collision_dist"] is not None:
                if (worst_collision_dist is None
                        or r["worst_collision_dist"] < worst_collision_dist):
                    worst_collision_dist = r["worst_collision_dist"]
            if r["worst_stretch_ratio"] is not None:
                if (worst_stretch_ratio is None
                        or r["worst_stretch_ratio"] > worst_stretch_ratio):
                    worst_stretch_ratio = r["worst_stretch_ratio"]
            if r["_defects"] > best_frame_defects:
                best_frame_defects = r["_defects"]
                best_frame_examples = r["examples"][:EXAMPLE_CAP]
    except Exception:
        n_bad_frames += 1

    return {
        "file": path.name,
        "header": first_header or "",
        "n_frames": n_frames,
        "n_bad_frames": n_bad_frames,
        "n_collision": n_collision,
        "n_collision_by_cat": cat_counts,
        "n_overstretched": n_overstretched,
        "n_isolated": n_isolated,
        "n_fragments": max_n_fragments,
        "n_heavy_fragments": max_n_heavy_fragments,
        "n_heavy_fragments_raw": max_n_heavy_fragments_raw,
        "fragmented": bool(any_fragmented),
        "largest_fragment_size": largest_fragment_size,
        "worst_collision_dist": worst_collision_dist,
        "worst_stretch_ratio": worst_stretch_ratio,
        "examples": best_frame_examples,
    }


# -----------------------------------------------------------------------------
# Archive scan + aggregate
# -----------------------------------------------------------------------------

def _iter_xyz_files(target: Path, sample: int, seed: int) -> List[Path]:
    if target.is_file():
        return [target]
    files = sorted(p for p in target.iterdir()
                   if p.suffix == ".xyz" and p.stat().st_size > 0)
    if sample and sample < len(files):
        rng = random.Random(seed)
        files = rng.sample(files, sample)
        files.sort()
    return files


def scan(target: Path, sample: int, seed: int, out_fp) -> Dict:
    files = _iter_xyz_files(target, sample, seed)
    n_files = len(files)

    n_collisions = 0
    n_files_with_collision = 0
    n_overstretched = 0
    n_isolated = 0
    n_files_fragmented = 0
    n_files_clean = 0
    worst_collision_dist: Optional[float] = None
    cat_totals = {"hh": 0, "heavy_h": 0, "heavy_heavy": 0, "metal_x": 0}
    worst_stretch_ratio: Optional[float] = None
    top: List[Tuple[str, int, Optional[float], Optional[float]]] = []

    for f in files:
        rec = analyze_file(f)
        n_collisions += rec["n_collision"]
        for k in cat_totals:
            cat_totals[k] += rec["n_collision_by_cat"][k]
        n_overstretched += rec["n_overstretched"]
        n_isolated += rec["n_isolated"]
        if rec["n_collision"] > 0:
            n_files_with_collision += 1
        # Fragmented = the COMPLEX ITSELF broke (context-aware verdict).  Legit
        # multi-component crystals (complex + counter-ion / solvent, or Z'>=2)
        # are NOT counted; only a decoordinated ligand-sized fragment or an
        # all-organic split.  The boolean already encodes this; the equivalent
        # "n_heavy_fragments > 1" test still holds (it is 2 iff broken).
        fragmented = bool(rec["fragmented"])
        if fragmented:
            n_files_fragmented += 1
        defects = (rec["n_collision"] + rec["n_overstretched"]
                   + rec["n_isolated"] + (1 if fragmented else 0))
        if defects == 0:
            n_files_clean += 1
        else:
            top.append((rec["file"], defects, rec["worst_collision_dist"],
                        rec["worst_stretch_ratio"]))
        if rec["worst_collision_dist"] is not None:
            if (worst_collision_dist is None
                    or rec["worst_collision_dist"] < worst_collision_dist):
                worst_collision_dist = rec["worst_collision_dist"]
        if rec["worst_stretch_ratio"] is not None:
            if (worst_stretch_ratio is None
                    or rec["worst_stretch_ratio"] > worst_stretch_ratio):
                worst_stretch_ratio = rec["worst_stretch_ratio"]
        if out_fp is not None:
            out_fp.write(json.dumps(rec) + "\n")

    top.sort(key=lambda t: (-t[1], t[0]))
    pct_clean = round(100.0 * n_files_clean / max(1, n_files), 2)

    return {
        "archive": str(target),
        # Discriminative per-pool aggregate scalars (read by the wrapper):
        "geomfault_n_files": n_files,
        "geomfault_n_collisions": n_collisions,
        "geomfault_n_files_with_collision": n_files_with_collision,
        "geomfault_n_overstretched": n_overstretched,
        "geomfault_n_isolated": n_isolated,
        "geomfault_n_files_fragmented": n_files_fragmented,
        "geomfault_pct_files_clean": pct_clean,
        "geomfault_worst_collision_dist": worst_collision_dist,
        # Supporting aggregates:
        "geomfault_worst_stretch_ratio": worst_stretch_ratio,
        "geomfault_collision_by_cat": cat_totals,
        "geomfault_n_files_clean": n_files_clean,
        "top_offenders": top[:10],
    }


# -----------------------------------------------------------------------------
# CLI
# -----------------------------------------------------------------------------

def main() -> int:
    ap = argparse.ArgumentParser(
        description="Universal geometry-fault detector "
                    "(collisions + breaks; geometry-only, element-universal)",
    )
    ap.add_argument("archives", nargs="+",
                    help="Archive directory(ies) or XYZ file(s)")
    ap.add_argument("--output", type=str, default=None,
                    help="Per-file JSONL output path (default: skip). "
                         "Only the FIRST archive's records are written when "
                         "multiple archives are given to one --output.")
    ap.add_argument("--sample", type=int, default=0,
                    help="Reproducible random sample of N files (default: all)")
    ap.add_argument("--seed", type=int, default=0)
    ap.add_argument("--quiet", action="store_true")
    args = ap.parse_args()

    out_fp = open(args.output, "w") if args.output else None
    rows: List[Dict] = []
    try:
        for arc in args.archives:
            p = Path(arc)
            if not p.exists():
                print(f"WARN: skip missing {arc}", file=sys.stderr)
                continue
            rows.append(scan(p, args.sample, args.seed, out_fp))
    finally:
        if out_fp is not None:
            out_fp.close()

    if not args.quiet:
        print(f"\n{'archive':<46} {'files':>6} {'%clean':>7} "
              f"{'coll':>6} {'fwcoll':>7} {'strch':>6} {'isol':>6} "
              f"{'frag':>6} {'wcoll':>7} {'wstrch':>7}")
        for r in rows:
            wc = r["geomfault_worst_collision_dist"]
            ws = r["geomfault_worst_stretch_ratio"]
            print(f"{Path(r['archive']).name:<46} "
                  f"{r['geomfault_n_files']:>6} "
                  f"{r['geomfault_pct_files_clean']:>6.2f}% "
                  f"{r['geomfault_n_collisions']:>6} "
                  f"{r['geomfault_n_files_with_collision']:>7} "
                  f"{r['geomfault_n_overstretched']:>6} "
                  f"{r['geomfault_n_isolated']:>6} "
                  f"{r['geomfault_n_files_fragmented']:>6} "
                  f"{(wc if wc is not None else float('nan')):>7.3f} "
                  f"{(ws if ws is not None else float('nan')):>7.3f}")
        print()
        for r in rows:
            if r["top_offenders"]:
                print(f"=== {Path(r['archive']).name} "
                      f"top-{len(r['top_offenders'])} ===")
                for name, ndef, wc, ws in r["top_offenders"]:
                    wcs = f"{wc:.3f}" if wc is not None else "n/a"
                    wss = f"{ws:.3f}" if ws is not None else "n/a"
                    print(f"  {name:<50} {ndef:>4} defects  "
                          f"worst_coll={wcs}  worst_stretch={wss}")

    # Machine-readable JSON summary (one object per archive) on stdout.
    summary = [
        {k: v for k, v in r.items() if k != "top_offenders"}
        for r in rows
    ]
    print("GEOMFAULT_SUMMARY=" + json.dumps(summary))

    return 0


if __name__ == "__main__":
    sys.exit(main())
