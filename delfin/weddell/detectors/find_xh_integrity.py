#!/usr/bin/env python
"""find_xh_integrity.py — Universal H-inclusive X-H bond-integrity detector.

Closes a confirmed BLINDSPOT in the DELFIN detector battery: every existing
bond/clash detector is "heavy-only" (skips hydrogen), so a C-H bond at
0.46 A (atom collision) and a C-H at 1.54 A (stretch) pass the entire
battery undetected.

This detector is geometry-only (NO SMILES, NO bond graph needed) and
universal (works for any element).  For every H atom it finds its bonded
parent = the nearest heavy (non-H) atom, then measures:

  1. X-H bond length vs the ideal covalent-radius-sum length for that
     element pair (C-H ~1.09, N-H ~1.01, O-H ~0.97, S-H ~1.34, ...):
       * collision : d < 0.75 * ideal  (hard floor: d < 0.90 A)
       * stretch   : d > 1.25 * ideal  (hard floor: d > 1.30 A)
  2. orphan H : nearest heavy atom is > 1.6 A away (no valid parent ->
     floating H).
  3. H-H clash : any H-H pair closer than a CALIBRATED floor (default
     1.50 A ~= 1.25 * the H-H contact distance).  Two H on the same CH2
     are normally ~1.7-1.8 A apart, so anything below the floor is a real
     clash regardless of shared parent.
  4. metal-hydride (M-H) : when the H's nearest heavy atom is a transition
     metal, the bond is recorded separately (M-H ideal ~1.5-1.8 A) and is
     NOT counted as an X-H stretch defect; only a gross M-H deviation is
     flagged.

Determinism: PYTHONHASHSEED=0 behaviour — sorted file/atom iteration, no
random except the optional reproducible --sample (fixed seed).

Usage
-----
    python find_xh_integrity.py <archive_dir|xyz_file> \
        [--output JSONL] [--sample N] [--seed S] [--quiet]

Output
------
    Per-file JSONL record (one per file) with:
        file, header, n_h, n_collision, n_stretch, n_orphan, n_hh_clash,
        worst_xh_min, worst_xh_max, clashes[<=10]{h_idx,parent_sym,
        parent_idx,d,kind}
    JSON summary to stdout (also a printed aggregate table) carrying the
    discriminative per-pool scalars the run_all_detectors wrapper reads:
        xh_n_h_total, xh_n_collision, xh_n_stretch, xh_n_orphan,
        xh_pct_files_with_defect, xh_per_1k_h, hh_n_clash, xh_worst_min
"""
from __future__ import annotations

import argparse
import json
import math
import random
import sys
from pathlib import Path
from typing import Dict, Iterator, List, Optional, Tuple

from delfin.crystaltables import table

# -----------------------------------------------------------------------------
# Periodic-table data (indexed by atomic number Z) — kept consistent with
# find_md_break.py / delfin/_coord_angle_corrector.py.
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

# Pyykkoe 2009 single-bond covalent radii (A).  Same table style as
# find_md_break.py.  H = 0.31.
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


# s-block (alkali/alkaline-earth) + f-block (lanthanide/actinide) do NOT form the terminal/bridging
# hydrides this M-H band targets; an H nearest such a metal is an ionic contact or a borohydride bridge
# (M...H 2.3-3.1A: a uranium borohydride crystal, 2.29-2.65).  Mirrors metric_h_axis's borohydride exclusion (FP audit).
_NON_HYDRIDE_METAL_Z = ({3, 11, 19, 37, 55, 87} | {4, 12, 20, 38, 56, 88}
                        | set(range(57, 72)) | set(range(89, 104)))
def _is_terminal_hydride_metal(sym: str) -> bool:
    z = _SYMBOL_TO_Z.get(sym)
    return z is not None and z in _METAL_Z and z not in _NON_HYDRIDE_METAL_Z


def _ideal_xh(parent_sym: str) -> float:
    """Ideal X-H length = r_cov(parent) + r_cov(H), with curated overrides
    for the common organic/main-group donors so the bands are tight.

    Curated values match standard equilibrium X-H bond lengths; anything not
    in the table falls back to the Pyykkoe covalent-radius sum (universal)."""
    curated = _IDEAL_XH_CURATED.get(parent_sym)
    if curated is not None:
        return curated
    return _COV_RADII.get(parent_sym, 0.80) + _COV_RADII["H"]


# Curated equilibrium X-H bond lengths (A).  Covalent-sum is close but these
# are the textbook values; used for the tight collision/stretch bands.
_IDEAL_XH_CURATED: Dict[str, float] = {
    "C": 1.09,
    "N": 1.01,
    "O": 0.97,
    "S": 1.34,
    "B": 1.19,
    "P": 1.42,
    "Si": 1.48,
    "F": 0.92,
    "Cl": 1.27,
    "Br": 1.41,
    "I": 1.61,
    "Se": 1.47,
}

# -----------------------------------------------------------------------------
# Calibrated thresholds (documented + overridable).
# -----------------------------------------------------------------------------

# X-H bond bands relative to the ideal length.
COLLISION_FACTOR = 0.75        # d < 0.75 * ideal  => collision
STRETCH_FACTOR = 1.25          # d > 1.25 * ideal  => stretch
# CALIBRATED against real CCDC crystals + user eye-validation (2026-06-11):
# X-ray locates electron density, not protons, so deposited X-H routinely
# refine SHORT (real C-H/O-H at 0.65-0.85 A — e.g. two clean crystals at 0.661 and 0.655).
# Those are NOT structural defects, only an X-ray H-placement artifact, and must
# NOT condemn a structure.  A genuinely-impossible contact (a crushed Mo-arene build, C-H at 0.46 A)
# stays caught.  So the absolute collision floor sits at 0.55 A: below it is
# physically impossible (real collision/recall), above it is X-ray-short and is
# still visible via worst_xh_min (precision — no false-positive on real crystals).
COLLISION_ABS_FLOOR = 0.55     # AND absolute d < 0.55 A (physically impossible)
STRETCH_ABS_FLOOR = 1.40       # AND absolute d > 1.40 A
                               # 2026-07-07: 1.30 -> 1.40.  A crystal O-H in a short/strong
                               # H-bond reaches ~1.30 A (one crystal: O-H 1.301) and is REAL; only a
                               # gross build stretch (a detaching C-H at 1.5-1.8 A, e.g. one build at
                               # 1.78) is a defect.  1.40 stays silent on crystal O-H, catches
                               # the build tail.

# Orphan: nearest heavy atom is farther than this (no valid parent).
ORPHAN_PARENT_MAX = 1.6        # A

# H-H clash floor.  CALIBRATED: do NOT use the known-bad 0.20 A.  A real
# geminal CH2 H-H sits at ~1.7-1.8 A, so 1.50 A (~1.25 * the H-H contact
# distance) flags only genuinely-clashing H pairs.  Overridable here.
HH_CLASH_FLOOR = 1.50          # A
#
# --- Honest ligand-H <-> ligand-H clash tiers (GATE-0 blindspot fix 2026-06-12)
# The H-H clash check must NOT condemn legitimate GEMINAL H (two H on the same
# carbon, ~1.7-1.8 A) — those share a parent and are excluded (mirrors the X-H
# parent logic).  Only DIFFERENT-PARENT (ligand-H <-> ligand-H) contacts are
# clashes.  Calibrated on the cf_ON pool: real different-parent H-H median
# ~2.36 A; one build's frame-0 colliding ligand protons sit at 0.793 A.
#   hard tier  : d < HH_HARD_FLOOR   (physically-impossible H-H overlap; the
#                Pyykkoe hard-overlap bound 0.75*(2*r_cov_H)=0.465 A, rounded up
#                to 0.90 A so that 0.793 A collision lands in 'hard').
#   steric tier: d < HH_STERIC_FLOOR (a softer steric clash, real different-
#                parent contacts only start ~1.4 A so 1.50 A is the steric edge).
HH_HARD_FLOOR = 0.90           # A  (different-parent only)
HH_STERIC_FLOOR = 1.50         # A  (different-parent only)

# Metal-hydride band.  Normal terminal M-H is ~1.5-1.8 A; bridging up to
# ~2.0 A.  Only a gross deviation outside [M_H_MIN, M_H_MAX] is flagged, and
# an M-H is never counted as an X-H "stretch" defect.
M_H_MIN = table("find_xh_integrity.M_H_MIN", default=1.00,
                generator={"cod": "delfin.weddell.detectors.find_xh_integrity",
                           "csd": None},
                source="CSD-legacy",
                what="terminal M-H lower band edge (A; clean crystal corpus hydride p0.01=1.00)")
M_H_MAX = table("find_xh_integrity.M_H_MAX", default=2.30,
                generator={"cod": "delfin.weddell.detectors.find_xh_integrity",
                           "csd": None},
                source="CSD-legacy",
                what="M-H upper band edge incl. d-block bridging-hydride tail (A)")
# WEDDELL_COD_RECAL (family "h"): M_H_MIN = p0.1 of the per-crystal shortest terminal d(M-H) on the COD
# (slot cod_recal.xh_m_h_min), never higher than the value above.
from delfin.weddell.detectors import _cod_recal as _CR  # noqa: E402
M_H_MIN = _CR.recal_scalar("xh_m_h_min", "h", M_H_MIN)


# -----------------------------------------------------------------------------
# XYZ parsing (multi-frame) — same contract as find_md_break.parse_multiframe_xyz
# -----------------------------------------------------------------------------

def parse_multiframe_xyz(
    path: Path,
) -> Iterator[Tuple[str, List[Tuple[str, float, float, float]]]]:
    """Yield (header, atoms) for each frame.  Malformed frames are skipped;
    the caller counts skips via the returned generator simply not yielding
    that frame (see analyze_file's bad-frame counter)."""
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
        # else: malformed frame — skip (counted by caller via _frame_ok)
        i += 2 + natoms


# -----------------------------------------------------------------------------
# Per-frame H-inclusive analysis
# -----------------------------------------------------------------------------

def _dist(a: Tuple[str, float, float, float],
          b: Tuple[str, float, float, float]) -> float:
    return math.sqrt((a[1] - b[1]) ** 2 + (a[2] - b[2]) ** 2 +
                     (a[3] - b[3]) ** 2)


def analyze_frame(
    atoms: List[Tuple[str, float, float, float]],
) -> Dict:
    """Analyse one frame.  Returns dict of counts + a clashes list.

    Every H finds its parent = nearest heavy (non-H) atom.  Classification:
      * orphan      : d_parent > ORPHAN_PARENT_MAX
      * (metal parent): recorded as m_hydride; gross deviation flagged, never
        counted as collision/stretch
      * collision   : d < COLLISION_FACTOR*ideal AND d < COLLISION_ABS_FLOOR
      * stretch     : d > STRETCH_FACTOR*ideal  AND d > STRETCH_ABS_FLOOR
    Plus H-H clash: any H-H pair < HH_CLASH_FLOOR.
    """
    heavy = [(i, a) for i, a in enumerate(atoms) if a[0] != "H"]
    h_atoms = [(i, a) for i, a in enumerate(atoms) if a[0] == "H"]

    n_h = len(h_atoms)
    n_collision = 0
    n_stretch = 0
    n_orphan = 0
    n_m_hydride = 0
    n_m_hydride_bad = 0
    clashes: List[Dict] = []
    worst_min: Optional[float] = None   # shortest classified X-H (non-orphan, non-metal)
    worst_max: Optional[float] = None   # longest classified X-H
    # Parent (= nearest heavy atom) index per H, captured for the H-H
    # same-parent (geminal) exclusion below.  None => no heavy parent found.
    h_parent: Dict[int, Optional[int]] = {}

    # --- X-H bond integrity (deterministic: h_atoms already in index order) ---
    for hi, h in h_atoms:
        if not heavy:
            # No heavy atom at all -> every H is an orphan.
            n_orphan += 1
            h_parent[hi] = None
            clashes.append({"h_idx": hi, "parent_sym": None,
                            "parent_idx": None, "d": None, "kind": "orphan"})
            continue
        # Nearest heavy = parent (sorted by distance, then index for ties).
        d_list = sorted(
            ((_dist(h, k), ki, k[0]) for ki, k in heavy),
            key=lambda t: (t[0], t[1]),
        )
        d_parent, parent_idx, parent_sym = d_list[0]
        # Record the parent for the H-H geminal exclusion (does not affect any
        # X-H count below — X-H behaviour stays byte-identical).
        h_parent[hi] = parent_idx

        # Metal parent FIRST: an M-H bond legitimately reaches ~2.2 A, so the
        # 1.6 A orphan cutoff must not pre-empt the metal-hydride branch.
        # M-H is recorded separately and is never an X-H stretch defect; only
        # a gross deviation outside [M_H_MIN, M_H_MAX] is flagged.
        if _is_metal_sym(parent_sym):
            n_m_hydride += 1
            if _is_terminal_hydride_metal(parent_sym) and not (M_H_MIN <= d_parent <= M_H_MAX):
                n_m_hydride_bad += 1
                clashes.append({"h_idx": hi, "parent_sym": parent_sym,
                                "parent_idx": parent_idx,
                                "d": round(d_parent, 3), "kind": "m_hydride"})
            continue

        if d_parent > ORPHAN_PARENT_MAX:
            n_orphan += 1
            clashes.append({"h_idx": hi, "parent_sym": parent_sym,
                            "parent_idx": parent_idx, "d": round(d_parent, 3),
                            "kind": "orphan"})
            continue

        ideal = _ideal_xh(parent_sym)
        # Track worst non-metal, non-orphan X-H extremes.
        if worst_min is None or d_parent < worst_min:
            worst_min = d_parent
        if worst_max is None or d_parent > worst_max:
            worst_max = d_parent

        if d_parent < COLLISION_FACTOR * ideal and d_parent < COLLISION_ABS_FLOOR:
            n_collision += 1
            clashes.append({"h_idx": hi, "parent_sym": parent_sym,
                            "parent_idx": parent_idx, "d": round(d_parent, 3),
                            "kind": "collision"})
        elif d_parent > STRETCH_FACTOR * ideal and d_parent > STRETCH_ABS_FLOOR:
            n_stretch += 1
            clashes.append({"h_idx": hi, "parent_sym": parent_sym,
                            "parent_idx": parent_idx, "d": round(d_parent, 3),
                            "kind": "stretch"})

    # --- H-H clash (deterministic: i<j over sorted H indices) ---
    # Ligand-H <-> ligand-H clash: only DIFFERENT-PARENT H pairs count.  Two H
    # on the same carbon (geminal CH2/CH3, ~1.7-1.8 A) share a parent and are
    # excluded — they are a legitimate sp3 arrangement, not a clash (a collapsed
    # geminal pair is a different defect, owned by the sp3/methyl detectors).
    # Two tiers:
    #   hard   : d < HH_HARD_FLOOR    (physically-impossible overlap)
    #   steric : HH_HARD_FLOOR <= d < HH_STERIC_FLOOR (soft steric clash)
    # n_hh_clash = hard+steric = total different-parent clashes (back-compatible
    # key; now geminal-excluded).  worst_hh_min = shortest different-parent H-H
    # contact seen in this frame (None if no H-H pair at all).
    n_hh_hard = 0
    n_hh_steric = 0
    worst_hh_min: Optional[float] = None
    for ai in range(len(h_atoms)):
        hi, h = h_atoms[ai]
        for bj in range(ai + 1, len(h_atoms)):
            hj, h2 = h_atoms[bj]
            # Same-parent (geminal) exclusion — mirrors the X-H parent logic.
            pi = h_parent.get(hi)
            pj = h_parent.get(hj)
            if pi is not None and pj is not None and pi == pj:
                continue
            d = _dist(h, h2)
            if worst_hh_min is None or d < worst_hh_min:
                worst_hh_min = d
            if d < HH_HARD_FLOOR:
                n_hh_hard += 1
                clashes.append({"h_idx": hi, "parent_sym": "H",
                                "parent_idx": hj, "d": round(d, 3),
                                "kind": "hh_hard"})
            elif d < HH_STERIC_FLOOR:
                n_hh_steric += 1
                clashes.append({"h_idx": hi, "parent_sym": "H",
                                "parent_idx": hj, "d": round(d, 3),
                                "kind": "hh_steric"})
    n_hh_clash = n_hh_hard + n_hh_steric

    return {
        "n_h": n_h,
        "n_collision": n_collision,
        "n_stretch": n_stretch,
        "n_orphan": n_orphan,
        "n_hh_clash": n_hh_clash,
        "n_hh_hard": n_hh_hard,
        "n_hh_steric": n_hh_steric,
        "worst_hh_min": (round(worst_hh_min, 3)
                         if worst_hh_min is not None else None),
        "n_m_hydride": n_m_hydride,
        "n_m_hydride_bad": n_m_hydride_bad,
        "worst_xh_min": (round(worst_min, 3) if worst_min is not None else None),
        "worst_xh_max": (round(worst_max, 3) if worst_max is not None else None),
        "clashes": clashes,
    }


def analyze_file(path: Path) -> Dict:
    """Per-file analysis (multi-frame aware).  One JSONL record per file.

    Aggregates the worst case across all frames.  Counts (collision/stretch/
    orphan/hh_clash) are summed across frames (so a defect present in every
    frame of an N-frame trajectory contributes N).  The clashes list is the
    union of the worst frame's clashes (capped at 10).
    """
    n_frames = 0
    n_bad_frames = 0
    n_h_total = 0
    n_collision = 0
    n_stretch = 0
    n_orphan = 0
    n_hh_clash = 0
    n_hh_hard = 0
    n_hh_steric = 0
    n_m_hydride = 0
    n_m_hydride_bad = 0
    worst_min: Optional[float] = None
    worst_max: Optional[float] = None
    worst_hh_min: Optional[float] = None       # shortest diff-parent H-H over all frames
    hh_per_frame: List[int] = []               # diff-parent H-H clashes per frame
    first_header: Optional[str] = None
    # Keep the clashes list from the most-defective frame for localization.
    best_frame_clashes: List[Dict] = []
    best_frame_defects = -1

    # Robustly iterate: parse_multiframe_xyz skips malformed frames; detect
    # them by comparing declared natoms to yielded frames is hard, so we just
    # guard analyze_frame in a try/except to never crash.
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
            n_h_total += r["n_h"]
            n_collision += r["n_collision"]
            n_stretch += r["n_stretch"]
            n_orphan += r["n_orphan"]
            n_hh_clash += r["n_hh_clash"]
            n_hh_hard += r.get("n_hh_hard", 0)
            n_hh_steric += r.get("n_hh_steric", 0)
            hh_per_frame.append(r["n_hh_clash"])
            if r.get("worst_hh_min") is not None:
                if worst_hh_min is None or r["worst_hh_min"] < worst_hh_min:
                    worst_hh_min = r["worst_hh_min"]
            n_m_hydride += r["n_m_hydride"]
            n_m_hydride_bad += r["n_m_hydride_bad"]
            if r["worst_xh_min"] is not None:
                if worst_min is None or r["worst_xh_min"] < worst_min:
                    worst_min = r["worst_xh_min"]
            if r["worst_xh_max"] is not None:
                if worst_max is None or r["worst_xh_max"] > worst_max:
                    worst_max = r["worst_xh_max"]
            defects = (r["n_collision"] + r["n_stretch"] + r["n_orphan"] +
                       r["n_hh_clash"] + r["n_m_hydride_bad"])
            if defects > best_frame_defects:
                best_frame_defects = defects
                best_frame_clashes = r["clashes"][:10]
    except Exception:
        # Whole-file parse failure — record as a single bad frame.
        n_bad_frames += 1

    return {
        "file": path.name,
        "header": first_header or "",
        "n_frames": n_frames,
        "n_bad_frames": n_bad_frames,
        "n_h": n_h_total,
        "n_collision": n_collision,
        "n_stretch": n_stretch,
        "n_orphan": n_orphan,
        "n_hh_clash": n_hh_clash,
        # NEW honest H-H keys (GATE-0 blindspot fix): two-tier, geminal-excluded,
        # with a per-frame list and the worst (shortest) diff-parent contact.
        "n_hh_hard": n_hh_hard,
        "n_hh_steric": n_hh_steric,
        "hh_per_frame": hh_per_frame,
        "worst_hh_min": worst_hh_min,
        "n_m_hydride": n_m_hydride,
        "n_m_hydride_bad": n_m_hydride_bad,
        "worst_xh_min": worst_min,
        "worst_xh_max": worst_max,
        "clashes": best_frame_clashes,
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


def scan(target: Path, sample: int, seed: int,
         out_fp) -> Dict:
    files = _iter_xyz_files(target, sample, seed)
    n_files = len(files)

    n_h_total = 0
    n_collision = 0
    n_stretch = 0
    n_orphan = 0
    n_hh_clash = 0
    n_hh_hard = 0
    n_hh_steric = 0
    n_files_hh = 0
    n_m_hydride = 0
    n_m_hydride_bad = 0
    n_bad_frames = 0
    n_files_with_defect = 0
    worst_min_global: Optional[float] = None
    worst_hh_min_global: Optional[float] = None
    top: List[Tuple[str, int, Optional[float]]] = []

    for f in files:
        rec = analyze_file(f)
        n_h_total += rec["n_h"]
        n_collision += rec["n_collision"]
        n_stretch += rec["n_stretch"]
        n_orphan += rec["n_orphan"]
        n_hh_clash += rec["n_hh_clash"]
        n_hh_hard += rec.get("n_hh_hard", 0)
        n_hh_steric += rec.get("n_hh_steric", 0)
        if rec["n_hh_clash"] > 0:
            n_files_hh += 1
        if rec.get("worst_hh_min") is not None:
            if (worst_hh_min_global is None
                    or rec["worst_hh_min"] < worst_hh_min_global):
                worst_hh_min_global = rec["worst_hh_min"]
        n_m_hydride += rec["n_m_hydride"]
        n_m_hydride_bad += rec["n_m_hydride_bad"]
        n_bad_frames += rec["n_bad_frames"]
        defects = (rec["n_collision"] + rec["n_stretch"] + rec["n_orphan"] +
                   rec["n_hh_clash"] + rec["n_m_hydride_bad"])
        if defects > 0:
            n_files_with_defect += 1
            top.append((rec["file"], defects, rec["worst_xh_min"]))
        if rec["worst_xh_min"] is not None:
            if worst_min_global is None or rec["worst_xh_min"] < worst_min_global:
                worst_min_global = rec["worst_xh_min"]
        if out_fp is not None:
            out_fp.write(json.dumps(rec) + "\n")

    top.sort(key=lambda t: (-t[1], t[0]))
    n_xh_defects = n_collision + n_stretch + n_orphan

    return {
        "archive": str(target),
        "n_files": n_files,
        # Discriminative per-pool aggregate scalars (read by the wrapper):
        "xh_n_h_total": n_h_total,
        "xh_n_collision": n_collision,
        "xh_n_stretch": n_stretch,
        "xh_n_orphan": n_orphan,
        "xh_pct_files_with_defect": round(
            100.0 * n_files_with_defect / max(1, n_files), 2),
        "xh_per_1k_h": round(1000.0 * n_xh_defects / max(1, n_h_total), 3),
        "hh_n_clash": n_hh_clash,
        # NEW honest H-H aggregate scalars (GATE-0 blindspot fix): two-tier,
        # geminal-excluded ligand-H<->ligand-H clash.  hh_n_clash == hard+steric.
        "hh_n_hard": n_hh_hard,
        "hh_n_steric": n_hh_steric,
        "hh_n_files": n_files_hh,
        "hh_pct_files": round(100.0 * n_files_hh / max(1, n_files), 2),
        "hh_worst_min": worst_hh_min_global,
        "xh_worst_min": worst_min_global,
        # Supporting aggregates:
        "xh_n_m_hydride": n_m_hydride,
        "xh_n_m_hydride_bad": n_m_hydride_bad,
        "xh_n_files_with_defect": n_files_with_defect,
        "xh_n_bad_frames": n_bad_frames,
        "top_offenders": top[:10],
    }


# -----------------------------------------------------------------------------
# CLI
# -----------------------------------------------------------------------------

def main() -> int:
    ap = argparse.ArgumentParser(
        description="Universal H-inclusive X-H bond-integrity detector",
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
        print(f"\n{'archive':<50} {'files':>6} {'%def':>7} "
              f"{'coll':>6} {'strch':>6} {'orph':>6} {'hh':>6} "
              f"{'/1kH':>8} {'wmin':>6}")
        for r in rows:
            print(f"{Path(r['archive']).name:<50} {r['n_files']:>6} "
                  f"{r['xh_pct_files_with_defect']:>6.2f}% "
                  f"{r['xh_n_collision']:>6} {r['xh_n_stretch']:>6} "
                  f"{r['xh_n_orphan']:>6} {r['hh_n_clash']:>6} "
                  f"{r['xh_per_1k_h']:>8.3f} "
                  f"{(r['xh_worst_min'] if r['xh_worst_min'] is not None else float('nan')):>6.3f}")
        print()
        for r in rows:
            if r["top_offenders"]:
                print(f"=== {Path(r['archive']).name} top-{len(r['top_offenders'])} ===")
                for name, ndef, wmin in r["top_offenders"]:
                    wm = f"{wmin:.3f}" if wmin is not None else "n/a"
                    print(f"  {name:<55} {ndef:>4} defects  worst_xh_min={wm}")

    # Machine-readable JSON summary (one object per archive) on stdout.
    summary = [
        {k: v for k, v in r.items() if k != "top_offenders"}
        for r in rows
    ]
    print("XH_INTEGRITY_SUMMARY=" + json.dumps(summary))

    return 0


if __name__ == "__main__":
    sys.exit(main())
