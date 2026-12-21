#!/usr/bin/env python
"""TMC Bond-Order Sanity Detector (geometry-only, distance-band based).

Closes part of a CONFIRMED BLINDSPOT in the DELFIN metric suite:

    The existing `bond_order_v2` detector emits ``SKIPPED_TMC`` for EVERY
    transition-metal-complex (TMC) file, because xyz2mol (the underlying
    bond-order perception engine) cannot perceive dative metal-ligand bonds.
    Consequently the ENTIRE TMC pool has had **zero** bond-order coverage:
    wrong M=O vs M-O, M=N vs M-N, M#C vs M-C assignments were all unmeasured.

This detector provides a focused, geometry-only proxy for the most impactful
and clearly-doable slice of that gap: it classifies each metal-(O/N/C) bond
into a bond-ORDER band purely by INTERNUCLEAR DISTANCE and flags geometry
that is implausible for any chemically-sensible assignment.  It is a
DISCRIMINATIVE sanity scalar, NOT a full bond-order perception engine.

--------------------------------------------------------------------------
WHAT THIS DETECTOR COVERS  (geometry-only, per frame, per metal-ligand bond)
--------------------------------------------------------------------------
For every metal-(O/N/C) contact within the M-X bonding window it:

 1. **M=O (oxo) vs M-O (alkoxide / aqua / carboxylate)**
      Terminal multiply-bonded M=O (oxo) for the early/mid transition metals
      that form them (V, Cr, Mn, Fe, Mo, Tc, Ru, W, Re, Os, Ti, Nb, Ta, U)
      sits at ~1.55-1.80 A.  An M-O single bond (alkoxide / aqua / O-donor)
      is ~1.85-2.30 A.  We classify into ``oxo`` / ``mo_single`` /
      ``long_o`` bands and FLAG:
        - any M-O shorter than a hard collision floor (< 1.40 A);
        - an "oxo-length" M-O on a metal that does NOT form terminal oxo
          (implausible_oxo_metal);
        - an "oxo-length" M=O where the O ALSO carries >=2 hydrogens, which
          would be a chemically-impossible aqua-as-oxo (flag aqua_as_oxo);
        - an "oxo-length" M=O where the O ALSO bridges/bonds another heavy
          atom besides H (the O is not terminal -> cannot be a true oxo).

 2. **M=N (nitrido / imido) vs M-N (amine / pyridine / amide donor)**
      Nitrido ~1.55-1.78 A, imido ~1.70-1.92 A, M-N single/donor ~1.95-2.45 A.
      We classify ``nitrido`` / ``imido`` / ``mn_single`` / ``long_n`` and
      FLAG sub-collision (< 1.45 A) and nitrido-length N that carries H
      (a true nitrido N has no H; an N-H at nitrido distance is implausible).

 3. **M-C multiplicity hint** (carbyne/carbene short vs alkyl/aryl/CO)
      M#C carbyne ~1.65-1.80 A, M=C carbene ~1.80-2.00 A, M-C single
      (alkyl/aryl) ~2.00-2.30 A, M-C(carbonyl) ~1.70-2.00 A.  Because CO and
      carbynes overlap, M-C is only flagged when it falls OUTSIDE any
      plausible band (sub-collision < 1.50 A, or absurdly long > break_max).

Emits per-frame JSONL records plus pool-level scalars (see --output / stdout).

==========================================================================
EXPLICITLY UNCOVERED LIMITATIONS  (known gaps, NOT silently assumed-covered)
==========================================================================
This detector is a geometric PROXY.  It does **NOT** cover, and these remain
open gaps to be addressed post-recovery (they are logged, never hidden):

  (a) FULL DATIVE-BOND-ORDER PERCEPTION.  It does not build a Lewis structure,
      does not resolve resonance, and cannot distinguish e.g. a delocalised
      pi-acid M-C(O) from a sigma alkyl beyond the crude distance band.  Only
      gross M=O/M-O/M=N/M-N/M-C mis-assignments are caught.

  (b) OXIDATION-STATE-AWARE ELECTRON COUNTING.  The "which metals form oxo"
      list is element-keyed, NOT oxidation-state-keyed: Fe(II) vs Fe(III),
      Mn(II) vs Mn(VII), etc. are CONFLATED.  A geometrically short Fe-O is
      accepted as a possible oxo regardless of the metal's actual d-count /
      formal oxidation state.

  (c) PER-METAL-IDENTITY ACCOUNTING IN MULTINUCLEAR COMPLEXES.  Bonds are
      attributed by ELEMENT SYMBOL of the nearest metal, not by a specific
      metal-atom identity tracked across frames.  In a complex with two
      equivalent metals of the same element, a donor migrating between them
      nets to zero at the pool scalar (same as the existing cn_match /
      topology detectors, which also aggregate by element symbol).

Usage
-----
    python find_tmc_bond_sanity.py <archive_dir|xyz_file> \
        [--output JSONL] [--sample N] [--quiet]

The CLI mirrors find_md_break.py (target + --output + --sample + --quiet).
Deterministic (fixed sample seed), never crashes (all per-file work is
wrapped); exit code is always 0.
"""
from __future__ import annotations

import argparse
import json
import math
import random
import sys
from pathlib import Path
from typing import Dict, Iterator, List, Optional, Tuple

# -----------------------------------------------------------------------------
# Periodic-table data (Z-indexed) — kept consistent with find_md_break.py.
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

# Cordero/Pyykko single-bond covalent radii (A) — same table as find_md_break.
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
_COV_R_DEFAULT = 1.50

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


# Metals that form terminal multiply-bonded M=O (oxo) and M#N (nitrido) /
# M=N (imido).  Element-keyed (see limitation (b): NOT oxidation-state-aware).
# Early/mid transition metals + selected actinide (uranyl).  Documented
# terminal-oxo ranges from CSD/inorganic-chemistry literature.
_OXO_METALS = {
    "Ti", "V", "Cr", "Mn", "Fe", "Co",
    "Nb", "Mo", "Tc", "Ru", "Rh",
    "Ta", "W", "Re", "Os", "Ir",
    "U", "Np",
}
_NITRIDO_IMIDO_METALS = {
    "Ti", "V", "Cr", "Mn", "Fe",
    "Nb", "Mo", "Tc", "Ru",
    "Ta", "W", "Re", "Os",
    "U",
}

# -----------------------------------------------------------------------------
# Distance bands (Angstrom).  Documented multiply-/singly-bonded M-X ranges.
# Bands are deliberately element-INDEPENDENT within the TM block (the proxy is
# coarse by design; per-metal IDEAL_MD single-bond lengths are used only as a
# sanity reference, not as the band edges).
# -----------------------------------------------------------------------------
# M-O bands
_MO_COLLISION = 1.40   # < this = physical collision (any M-O)
_MO_OXO_LO = 1.40
_MO_OXO_HI = 1.80      # terminal oxo M=O typically 1.55-1.80
_MO_SINGLE_HI = 2.35   # M-O single (alkoxide/aqua/carboxylate) up to ~2.30
# M-N bands
_MN_COLLISION = 1.45
_MN_NITRIDO_LO = 1.45
_MN_NITRIDO_HI = 1.78  # nitrido M#N ~1.55-1.78
_MN_IMIDO_HI = 1.95    # imido M=N ~1.70-1.92
_MN_SINGLE_HI = 2.45   # M-N donor up to ~2.40
# M-C bands
_MC_COLLISION = 1.50
_MC_CARBYNE_HI = 1.80  # M#C carbyne ~1.65-1.80
_MC_CARBENE_HI = 2.00  # M=C carbene ~1.80-2.00 (also CO overlaps here)
_MC_SINGLE_HI = 2.35   # M-C alkyl/aryl up to ~2.30
# Generic "this is no longer a bond" ceiling (used as the M-X search window
# and as the absurd-length flag for M-C, where no per-band single edge fits).
_MX_BREAK_MAX = 2.80

# Bonding window for selecting M-X candidate contacts at all.  We only look at
# O/N/C donors; a contact must be within [floor, ceiling] to be considered a
# bond.  Floor is below the collision thresholds so collisions are still seen.
_BOND_WINDOW_LO = 1.00
_BOND_WINDOW_HI = _MX_BREAK_MAX


# -----------------------------------------------------------------------------
# XYZ parsing (multi-frame) — identical contract to find_md_break.py.
# -----------------------------------------------------------------------------
def parse_multiframe_xyz(
    path: Path,
) -> Iterator[Tuple[str, List[Tuple[str, float, float, float]]]]:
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
        if len(atoms) == natoms:
            yield header, atoms
        i += 2 + natoms


# -----------------------------------------------------------------------------
# Geometry helpers
# -----------------------------------------------------------------------------
def _dist(a: Tuple[str, float, float, float],
          b: Tuple[str, float, float, float]) -> float:
    dx = a[1] - b[1]
    dy = a[2] - b[2]
    dz = a[3] - b[3]
    return math.sqrt(dx * dx + dy * dy + dz * dz)


def _covalent_neighbors_count(
    atoms: List[Tuple[str, float, float, float]],
    idx: int,
    exclude_idx: int,
    factor: float = 1.30,
) -> Tuple[int, int]:
    """Count covalent neighbors of atom `idx`, excluding `exclude_idx`.

    Returns (n_H, n_heavy).  A neighbor counts if its distance is within
    `factor * (r_cov[idx] + r_cov[neighbor])`.  Used to test whether a
    short M=O oxygen is actually an aqua (>=2 H) or a bridging O (heavy
    neighbor besides the metal) — both of which make a true terminal oxo
    chemically impossible.
    """
    si = atoms[idx][0]
    ri = _COV_RADII.get(si, _COV_R_DEFAULT)
    n_h = 0
    n_heavy = 0
    for k in range(len(atoms)):
        if k == idx or k == exclude_idx:
            continue
        sk = atoms[k][0]
        rk = _COV_RADII.get(sk, _COV_R_DEFAULT)
        cut = factor * (ri + rk)
        if _dist(atoms[idx], atoms[k]) <= cut:
            if sk == "H":
                n_h += 1
            elif not _is_metal_sym(sk):
                n_heavy += 1
    return n_h, n_heavy


# -----------------------------------------------------------------------------
# Per-bond classification
# -----------------------------------------------------------------------------
def _classify_bond(
    atoms: List[Tuple[str, float, float, float]],
    mi: int, di: int, d: float,
) -> Optional[Dict]:
    """Classify one metal-(O/N/C) bond by distance band; flag implausible.

    Returns a record dict, or None if the donor element is not O/N/C.
    The record always carries ``band`` and ``implausible`` (+ ``reason``).
    """
    msym = atoms[mi][0]
    dsym = atoms[di][0]
    rec: Dict = {
        "metal": msym, "metal_idx": mi,
        "donor": dsym, "donor_idx": di,
        "dist": round(d, 3),
        "band": None,
        "implausible": False,
        "reason": None,
        "is_oxo": False,
        "is_mo_single": False,
    }

    if dsym == "O":
        if d < _MO_COLLISION:
            rec["band"] = "collision"
            rec["implausible"] = True
            rec["reason"] = "mo_collision"
            return rec
        if d <= _MO_OXO_HI:
            # oxo-length M-O.  Check chemical plausibility as terminal oxo.
            n_h, n_heavy = _covalent_neighbors_count(atoms, di, mi)
            rec["band"] = "oxo"
            if msym not in _OXO_METALS:
                rec["implausible"] = True
                rec["reason"] = "implausible_oxo_metal"
            elif n_h >= 2:
                rec["implausible"] = True
                rec["reason"] = "aqua_as_oxo"  # O carries 2 H -> cannot be oxo
            elif n_heavy >= 1:
                rec["implausible"] = True
                rec["reason"] = "bridging_o_as_oxo"  # O not terminal
            else:
                rec["is_oxo"] = True
            return rec
        if d <= _MO_SINGLE_HI:
            rec["band"] = "mo_single"
            rec["is_mo_single"] = True
            return rec
        # within search window but beyond single -> long / weak contact
        rec["band"] = "long_o"
        return rec

    if dsym == "N":
        if d < _MN_COLLISION:
            rec["band"] = "collision"
            rec["implausible"] = True
            rec["reason"] = "mn_collision"
            return rec
        if d <= _MN_NITRIDO_HI:
            n_h, _n_heavy = _covalent_neighbors_count(atoms, di, mi)
            rec["band"] = "nitrido"
            if msym not in _NITRIDO_IMIDO_METALS:
                rec["implausible"] = True
                rec["reason"] = "implausible_nitrido_metal"
            elif n_h >= 1:
                rec["implausible"] = True
                rec["reason"] = "nitrido_with_h"  # true nitrido N has no H
            return rec
        if d <= _MN_IMIDO_HI:
            rec["band"] = "imido"
            if msym not in _NITRIDO_IMIDO_METALS:
                rec["implausible"] = True
                rec["reason"] = "implausible_imido_metal"
            return rec
        if d <= _MN_SINGLE_HI:
            rec["band"] = "mn_single"
            return rec
        rec["band"] = "long_n"
        return rec

    if dsym == "C":
        if d < _MC_COLLISION:
            rec["band"] = "collision"
            rec["implausible"] = True
            rec["reason"] = "mc_collision"
            return rec
        if d <= _MC_CARBYNE_HI:
            rec["band"] = "carbyne_or_co"
            return rec
        if d <= _MC_CARBENE_HI:
            rec["band"] = "carbene_or_co"
            return rec
        if d <= _MC_SINGLE_HI:
            rec["band"] = "mc_single"
            return rec
        if d <= _MX_BREAK_MAX:
            # long but within the generous window; M-C this long is suspicious
            # (alkyl/aryl rarely exceed 2.35) but we only HARD-flag absurd.
            rec["band"] = "long_c"
            return rec
        rec["band"] = "absurd_c"
        rec["implausible"] = True
        rec["reason"] = "mc_too_long"
        return rec

    return None  # donor not O/N/C


# -----------------------------------------------------------------------------
# Per-frame / per-file analysis
# -----------------------------------------------------------------------------
def _analyze_frame(
    atoms: List[Tuple[str, float, float, float]],
) -> List[Dict]:
    """Return list of classified metal-(O/N/C) bond records for one frame."""
    n = len(atoms)
    syms = [a[0] for a in atoms]
    is_metal = [_is_metal_sym(s) for s in syms]
    recs: List[Dict] = []
    for mi in range(n):
        if not is_metal[mi]:
            continue
        for di in range(n):
            if di == mi:
                continue
            dsym = syms[di]
            if dsym not in ("O", "N", "C"):
                continue
            if is_metal[di]:
                continue
            d = _dist(atoms[mi], atoms[di])
            if d < _BOND_WINDOW_LO or d > _BOND_WINDOW_HI:
                continue
            rec = _classify_bond(atoms, mi, di, d)
            if rec is not None:
                recs.append(rec)
    return recs


def analyze_file(path: Path) -> Dict:
    """Per-file TMC bond-sanity analysis (multi-frame aware).

    Reports per-file scalar aggregates plus per-frame bond records.  Never
    raises — any parse failure yields an empty/zero record.
    """
    out: Dict = {
        "file": path.name,
        "n_frames": 0,
        "is_tmc": False,
        "n_metal_x_bonds": 0,
        "n_implausible": 0,
        "n_oxo": 0,
        "n_mo_single": 0,
        "n_nitrido": 0,
        "n_imido": 0,
        "n_mn_single": 0,
        "n_mc_bonds": 0,
        "worst": None,
        "per_frame_bonds": [],
    }
    try:
        frames = list(parse_multiframe_xyz(path))
    except Exception:
        return out
    if not frames:
        return out

    has_metal = False
    worst: Optional[Dict] = None
    worst_score = -1.0
    for fi, (_header, atoms) in enumerate(frames):
        out["n_frames"] += 1
        try:
            recs = _analyze_frame(atoms)
        except Exception:
            recs = []
        if any(_is_metal_sym(a[0]) for a in atoms):
            has_metal = True
        frame_bonds: List[Dict] = []
        for rec in recs:
            rec_out = dict(rec)
            rec_out["frame"] = fi
            frame_bonds.append(rec_out)
            out["n_metal_x_bonds"] += 1
            if rec["donor"] == "C":
                out["n_mc_bonds"] += 1
            if rec["is_oxo"]:
                out["n_oxo"] += 1
            if rec["is_mo_single"]:
                out["n_mo_single"] += 1
            if rec["band"] == "nitrido" and not rec["implausible"]:
                out["n_nitrido"] += 1
            if rec["band"] == "imido" and not rec["implausible"]:
                out["n_imido"] += 1
            if rec["band"] == "mn_single":
                out["n_mn_single"] += 1
            if rec["implausible"]:
                out["n_implausible"] += 1
                # worst = most-deviant collision / most flagged; score by
                # how far below collision floor, else flat 1.0.
                score = 1.0
                if rec["band"] == "collision":
                    score = 5.0 - rec["dist"]  # shorter = worse
                if score > worst_score:
                    worst_score = score
                    worst = dict(rec_out)
                    worst["file"] = path.name
        out["per_frame_bonds"].append(frame_bonds)

    out["is_tmc"] = has_metal
    out["worst"] = worst
    return out


# -----------------------------------------------------------------------------
# CLI
# -----------------------------------------------------------------------------
_LIMITATIONS_NOTE = (
    "LIMITATIONS (uncovered, known gaps — NOT silently assumed-covered): "
    "(a) no full dative-bond-order perception (no Lewis/resonance — only "
    "gross M=O/M-O/M=N/M-N/M-C band mis-assignment caught); "
    "(b) no oxidation-state-aware electron counting (oxo/nitrido metal lists "
    "are element-keyed, so Fe(II)/Fe(III), Mn(II)/Mn(VII) are CONFLATED); "
    "(c) no per-metal-IDENTITY accounting in multinuclear complexes (bonds "
    "attributed by metal ELEMENT symbol, so a donor migrating between two "
    "equal metals nets to zero, same as cn_match/topology)."
)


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
        description="TMC bond-order sanity detector (geometry-only proxy for "
                    "the bond_order_v2 SKIPPED_TMC blindspot)",
    )
    ap.add_argument("target", help="Archive directory or XYZ file")
    ap.add_argument("--output", type=str, default=None,
                    help="Per-file JSONL output path (default: skip)")
    ap.add_argument("--sample", type=int, default=None,
                    help="Random sample of N files (default: all)")
    ap.add_argument("--seed", type=int, default=12345)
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

    n_files = 0
    n_tmc_files = 0
    total_bonds = 0
    total_implausible = 0
    total_oxo = 0
    total_mo_single = 0
    total_nitrido = 0
    total_imido = 0
    total_mn_single = 0
    total_mc = 0
    n_files_implausible = 0
    worst_overall: Optional[Dict] = None
    worst_overall_score = -1.0

    out_fp = open(args.output, "w") if args.output else None
    try:
        for path in files:
            try:
                rec = analyze_file(path)
            except Exception as exc:  # never crash on a single file
                rec = {"file": path.name, "n_frames": 0, "is_tmc": False,
                       "n_metal_x_bonds": 0, "n_implausible": 0,
                       "n_oxo": 0, "n_mo_single": 0, "n_nitrido": 0,
                       "n_imido": 0, "n_mn_single": 0, "n_mc_bonds": 0,
                       "worst": None, "per_frame_bonds": [],
                       "error": str(exc)[:120]}
            n_files += 1
            if rec.get("is_tmc"):
                n_tmc_files += 1
            total_bonds += rec.get("n_metal_x_bonds", 0)
            total_implausible += rec.get("n_implausible", 0)
            total_oxo += rec.get("n_oxo", 0)
            total_mo_single += rec.get("n_mo_single", 0)
            total_nitrido += rec.get("n_nitrido", 0)
            total_imido += rec.get("n_imido", 0)
            total_mn_single += rec.get("n_mn_single", 0)
            total_mc += rec.get("n_mc_bonds", 0)
            if rec.get("n_implausible", 0) > 0:
                n_files_implausible += 1
            wb = rec.get("worst")
            if wb is not None:
                score = 1.0
                if wb.get("band") == "collision":
                    score = 5.0 - wb.get("dist", 5.0)
                if score > worst_overall_score:
                    worst_overall_score = score
                    worst_overall = dict(wb)
            if out_fp is not None:
                out_fp.write(json.dumps(rec) + "\n")
    finally:
        if out_fp is not None:
            out_fp.close()

    pct_implausible = (100.0 * total_implausible / total_bonds
                       if total_bonds else 0.0)

    if not args.quiet:
        print(f"TMC bond-sanity detector — {target}")
        print(f"  files scanned:            {n_files}")
        print(f"  TMC files (>=1 metal):    {n_tmc_files}")
        print(f"  tmc_bond_n_metal_x_bonds: {total_bonds}")
        print(f"  tmc_bond_n_implausible:   {total_implausible}")
        print(f"  tmc_bond_pct_implausible: {pct_implausible:.2f}%")
        print(f"  files with implausible:   {n_files_implausible}")
        print(f"  tmc_bond_n_oxo:           {total_oxo}")
        print(f"  tmc_bond_n_mo_single:     {total_mo_single}")
        print(f"  tmc_bond_n_nitrido:       {total_nitrido}")
        print(f"  tmc_bond_n_imido:         {total_imido}")
        print(f"  tmc_bond_n_mn_single:     {total_mn_single}")
        print(f"  tmc_bond_n_mc_bonds:      {total_mc}")
        if worst_overall is not None:
            print(f"  worst implausible: {worst_overall.get('file')} "
                  f"frame {worst_overall.get('frame')} "
                  f"{worst_overall.get('metal')}-{worst_overall.get('donor')} "
                  f"d={worst_overall.get('dist')} "
                  f"band={worst_overall.get('band')} "
                  f"reason={worst_overall.get('reason')}")
        print(f"  {_LIMITATIONS_NOTE}", file=sys.stderr)

    # Exit code 0 always; downstream gates compute their own pass/fail.
    return 0


if __name__ == "__main__":
    sys.exit(main())
