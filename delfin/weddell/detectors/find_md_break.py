#!/usr/bin/env python
"""F26 — Metal-Donor Bond Intactness Detector (universal, geometry-only).

Iter-15 fix for catastrophic Iter-12+13+14 failure mode:
post-ETKDG rotation operations (B3 coord-angle-corrector + B4 pi-H-projector)
were silently breaking metal-donor bonds in 23-32% of generated XYZ files.
The coord_angle metric improved spuriously because it is existence-conditional
(only measured where the M-D bond geometrically exists). When the donor
detached, the bond disappeared and the violation count went down.

This detector flags any metal-donor bond that is stretched beyond a sane
multiple of Sigma_r_cov, indicating a broken / partially-detached donor.

Universal — NO refcode/SMILES/element-list hardcodes:
  - Metals identified by atomic-number range (transition + main-group)
  - Donor element is whatever sits within bonding range of a metal
  - Reference M-D length = Sigma covalent radii * 1.0 (standard single-bond)
  - Threshold: observed_d > threshold_factor * Sigma_r_cov  =>  broken

Usage
-----
    python find_md_break.py <archive_dir|xyz_file> \
        [--threshold 1.50] [--output JSONL] [--sample N]

Output:
    Per-file aggregate (stdout):
        n_files, n_files_with_break, fraction_broken
        worst per file: max delta over all M-D bonds in all frames
    Per-file JSONL records (if --output):
        {"file": ..., "n_frames": N, "n_md_bonds_broken": k,
         "worst_break": {"frame": i, "metal": "M", "donor": "D",
                         "expected": x, "observed": y, "ratio": y/x}, ...}
"""
from __future__ import annotations

import argparse
import json
import math
import random
import sys
from pathlib import Path
from typing import Dict, Iterator, List, Optional, Tuple

# Calibration-framework hook: detectors read overrides from
# config/detector_thresholds.yaml when present; default values are preserved
# when YAML is absent or lacks the corresponding key (backwards-compat).
_SCRIPTS_DIR = Path(__file__).resolve().parent
from delfin.weddell.detectors.calibration_framework import load_runtime_thresholds_for  # noqa: E402
from delfin.weddell.detectors._md_cutoff_table import md_cutoff as _md_cutoff_lookup, ideal_md as _md_ideal  # noqa: E402


def _runtime_thresholds(metric: str, chemistry_class: Optional[str] = None) -> dict:
    return load_runtime_thresholds_for("md_break", metric, chemistry_class)


def _t(metric: str, key: str, default, chemistry_class: Optional[str] = None):
    """Look up a scalar override in the canonical YAML.

    The YAML parser stores entries as
        detectors.<name>.<metric>.pair_thresholds["<key>"]: {"value": v, ...}
    so we accept either a scalar value, a dict with a 'value' field, or
    fall through to the default.

    When `chemistry_class` is provided, the per-class override (if any)
    wins over the global entry.  Otherwise the global entry is used.
    """
    val = _runtime_thresholds(metric, chemistry_class).get(key, default)
    if isinstance(val, dict):
        if "value" in val:
            return val["value"]
        return default
    return val

# -----------------------------------------------------------------------------
# Periodic-table data (indexed by atomic number Z) — kept consistent with
# delfin/_coord_angle_corrector.py and find_inter_ligand_clash.py.
# -----------------------------------------------------------------------------

# Symbols Z=0..103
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

# Pyykkoe 2009 single-bond covalent radii (A).  Same table as in
# delfin/_coord_angle_corrector.py and find_inter_ligand_clash.py.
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
# Chemistry-class extraction (for per-class YAML overrides)
# -----------------------------------------------------------------------------

import re as _re

_CLASS_PREFIX_RE_LOCAL = _re.compile(r"^(0?\d{1,3}|D\d+|X\d+)")


def _class_from_label(stem: str) -> str:
    """Mirror find_topology_loss.class_of: derive coarse chemistry class
    from a filename stem or smi-label prefix.  Universal — driven only by
    label structure (D-prefix = hapto, X10-prefix = sigma-default, numeric
    prefix = sigma/multi-sigma).

    Returns the new 5-class strings: ``no_metal``/``sigma``/``hapto``/
    ``multi-sigma``/``multi-hapto``.  X10 (synthetic 10k pool) defaults to
    ``sigma`` since most are σ-only."""
    if not stem:
        return "sigma"
    if stem.startswith("X10"):
        return "sigma"
    if stem.startswith("D"):
        return "hapto"
    m = _CLASS_PREFIX_RE_LOCAL.match(stem)
    if m:
        try:
            n = int(m.group(1))
            if 1 <= n <= 9:
                return "sigma"
            return "multi-sigma"
        except ValueError:
            return "sigma"
    return "sigma"


def _class_from_xyz(path: Path) -> str:
    """Resolve chemistry class from XYZ file.  Priority:
        1. header `class=<value>` field if present
        2. header `smi=<stem>` -> _class_from_label
        3. filename stem -> _class_from_label
    """
    # Try header of first frame
    try:
        for header, _atoms in parse_multiframe_xyz(path):
            # explicit class= field
            for tok in header.split():
                if tok.startswith("class="):
                    cls = tok.split("=", 1)[1].strip()
                    if cls:
                        return cls
            # smi=<stem>
            for tok in header.split():
                if tok.startswith("smi="):
                    stem = tok.split("=", 1)[1].strip()
                    if stem:
                        return _class_from_label(stem)
            break
    except Exception:
        pass
    return _class_from_label(path.stem)


# -----------------------------------------------------------------------------
# XYZ parsing (multi-frame)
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
# Per-frame M-D break analysis
# -----------------------------------------------------------------------------

def _intact_md_bonds_in_frame(
    atoms: List[Tuple[str, float, float, float]],
    intact_factor: float,
    use_pair_table: bool = True,
    min_factor: float = 0.85,
    max_factor: float = 1.20,
) -> set:
    """Return set of (metal_idx, donor_idx) pairs that are 'intact'.

    Two modes:
      * ``use_pair_table=True`` (default, Welle-5b-C): a pair is intact iff
        ``d_min(M,D) <= d <= d_max(M,D)`` where the per-element-pair table
        ``IDEAL_MD`` is consulted (falls back to (r_M+r_D)*[min_factor,max_factor]
        when the pair is missing).  ``intact_factor`` is ignored.
      * ``use_pair_table=False`` (legacy): a pair is intact iff
        ``d <= intact_factor * Sigma_r_cov``.  Used only when the
        ``DELFIN_DETECTOR_LEGACY_INTACT`` env-flag is set.

    A donor is any non-H, non-metal heavy atom.
    """
    n = len(atoms)
    syms = [a[0] for a in atoms]
    pos = [(a[1], a[2], a[3]) for a in atoms]
    is_metal = [_is_metal_sym(s) for s in syms]
    intact: set = set()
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
            dx, dy, dz = xi - xj, yi - yj, zi - zj
            d2 = dx * dx + dy * dy + dz * dz
            if use_pair_table:
                d_min, d_max, _src = _md_cutoff_lookup(
                    syms[i], sj, min_factor=min_factor, max_factor=max_factor,
                )
                if d_min * d_min <= d2 <= d_max * d_max:
                    intact.add((i, j))
            else:
                sigma = ri + rj
                d_max = intact_factor * sigma
                if d2 <= d_max * d_max:
                    intact.add((i, j))
    return intact


def _md_break_record(
    atoms: List[Tuple[str, float, float, float]],
    metal_idx: int,
    donor_idx: int,
) -> Dict:
    """Compute (metal, donor, expected, observed, ratio) for a (M, D) pair.

    'expected' = ideal M-D length from per-element-pair table if available,
    else Sigma_r_cov fallback.  'ratio' = observed / expected.
    """
    sm = atoms[metal_idx][0]
    sd = atoms[donor_idx][0]
    rm = _COV_RADII.get(sm, 1.5)
    rd = _COV_RADII.get(sd, 1.5)
    sigma_cov = rm + rd
    # Prefer ideal-table value; fall back to covalent-radius sum.
    ideal_pair = _md_ideal(sm, sd)
    if ideal_pair is None:
        expected = sigma_cov
        src = "cov_sum"
    else:
        expected = ideal_pair
        src = "ideal_table"
    dx = atoms[metal_idx][1] - atoms[donor_idx][1]
    dy = atoms[metal_idx][2] - atoms[donor_idx][2]
    dz = atoms[metal_idx][3] - atoms[donor_idx][3]
    d = math.sqrt(dx * dx + dy * dy + dz * dz)
    ratio = d / expected if expected > 0 else float("inf")
    return {
        "metal": sm,
        "metal_idx": metal_idx,
        "donor": sd,
        "donor_idx": donor_idx,
        "expected": round(expected, 3),
        "expected_src": src,
        "observed": round(d, 3),
        "ratio": round(ratio, 3),
        "deviation": round(d - expected, 3),
    }


# -----------------------------------------------------------------------------
# Per-file analysis (multi-frame aware)
# -----------------------------------------------------------------------------

def analyze_file(
    path: Path,
    threshold: Optional[float] = None,
    intact_factor: Optional[float] = None,
    chemistry_class: Optional[str] = None,
    threshold_low: Optional[float] = None,
) -> Dict:
    """Per-file M-D break analysis.

    Strategy: across all frames, compute the *reference* coordination
    topology = union of intact (M, D) pairs.  An (M, D) pair is intact in a
    frame if ``d_min(M,D) <= d <= d_max(M,D)`` using the per-element-pair
    cutoff table (Welle-5b-C; falls back to (r_M+r_D)*[0.85,1.20] for
    pairs missing from the table).

    Bidirectional break check (Welle-5b-C):
      * ``ratio > threshold`` (default 1.20) — bond too long (donor detached)
      * ``ratio < threshold_low`` (default 0.85) — bond too short (atom-overlap
        collapse, donor crushed into the metal)

    Both directions are reported as broken.  Per-frame breaks include a
    ``direction`` field ('too_long' / 'too_short').

    A file is "broken" if at least one frame has a broken bond.

    Per-class YAML override: if `chemistry_class` is set (or None and we
    auto-derive it from the XYZ header) and `detectors.md_break.threshold`
    has a `by_class.<class>` entry, the per-class value wins; otherwise we
    fall back to the flat (global) YAML entry, then to the hardcoded
    default.

    Returns dict with per-file aggregates plus per-frame, per-donor breakdown.
    """
    if chemistry_class is None:
        chemistry_class = _class_from_xyz(path)
    # Welle-5b-C defaults: per-element-pair ratio bounds 0.85..1.20.
    # YAML can override; CLI args win over both.
    if threshold is None:
        threshold = _t("threshold", "threshold", 1.20, chemistry_class)
    if threshold_low is None:
        threshold_low = _t("threshold", "threshold_low", 0.85, chemistry_class)
    if intact_factor is None:
        # Kept for backwards-compat / legacy mode.  Default raised to match
        # max_factor so the legacy path produces a comparable reference set.
        intact_factor = _t("threshold", "intact_factor", 1.20, chemistry_class)
    n_frames = 0
    per_frame_md_intact: List[set] = []
    per_frame_atoms: List[List[Tuple[str, float, float, float]]] = []
    for header, atoms in parse_multiframe_xyz(path):
        n_frames += 1
        intact = _intact_md_bonds_in_frame(
            atoms,
            intact_factor=intact_factor,
            use_pair_table=True,
            min_factor=threshold_low,
            max_factor=threshold,
        )
        per_frame_md_intact.append(intact)
        per_frame_atoms.append(atoms)

    if n_frames == 0:
        return {
            "file": path.name, "n_frames": 0,
            "n_reference_md_bonds": 0,
            "n_md_broken_total": 0, "n_frames_with_break": 0,
            "worst_break": None,
            "per_frame_breaks": [],
        }

    # Reference topology = union over all frames.  Atom indices are
    # consistent within a single XYZ file, so the union of (i, j) pairs
    # is well-defined.
    reference_md: set = set().union(*per_frame_md_intact)

    breaks_per_frame: List[List[Dict]] = []
    for fi, atoms in enumerate(per_frame_atoms):
        frame_breaks: List[Dict] = []
        for (mi, di) in reference_md:
            if mi >= len(atoms) or di >= len(atoms):
                continue  # frame atom-count differs (rare)
            rec = _md_break_record(atoms, mi, di)
            # Bidirectional: too-long OR too-short = broken.
            if rec["ratio"] > threshold:
                rec["direction"] = "too_long"
                frame_breaks.append(rec)
            elif rec["ratio"] < threshold_low:
                rec["direction"] = "too_short"
                frame_breaks.append(rec)
        breaks_per_frame.append(frame_breaks)

    total_breaks = sum(len(b) for b in breaks_per_frame)
    n_frames_with_break = sum(1 for b in breaks_per_frame if b)

    # Worst break across the file - by abs(deviation) to be direction-agnostic.
    worst: Optional[Dict] = None
    worst_dev = -1.0
    for fi, recs in enumerate(breaks_per_frame):
        for r in recs:
            d_abs = abs(r.get("deviation", 0.0))
            if worst is None or d_abs > worst_dev:
                worst = dict(r)
                worst["frame"] = fi
                worst_dev = d_abs

    # Per-donor JSONL: per (frame, metal, donor) — only for the reference set.
    per_frame_donors: List[List[Dict]] = []
    for fi, atoms in enumerate(per_frame_atoms):
        frame_donors: List[Dict] = []
        for (mi, di) in sorted(reference_md):
            if mi >= len(atoms) or di >= len(atoms):
                continue
            rec = _md_break_record(atoms, mi, di)
            in_range = threshold_low <= rec["ratio"] <= threshold
            rec["in_range"] = in_range
            frame_donors.append(rec)
        per_frame_donors.append(frame_donors)

    return {
        "file": path.name,
        "n_frames": n_frames,
        "n_reference_md_bonds": len(reference_md),
        "n_md_broken_total": total_breaks,
        "n_frames_with_break": n_frames_with_break,
        "worst_break": worst,
        "threshold_high": threshold,
        "threshold_low": threshold_low,
        "per_frame_donors": per_frame_donors,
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
        description="F26 metal-donor intactness detector",
    )
    ap.add_argument("target", help="Archive directory or XYZ file")
    ap.add_argument("--threshold", type=float,
                    default=_t("threshold", "threshold", 1.20),
                    help="Bond is broken when observed/expected > this ratio "
                         "(default 1.20, YAML-overridable, Welle-5b-C uses "
                         "per-element-pair ideal-length table)")
    ap.add_argument("--threshold-low", type=float,
                    default=_t("threshold", "threshold_low", 0.85),
                    help="Bond is broken (too-short collapse) when "
                         "observed/expected < this ratio (default 0.85)")
    ap.add_argument("--intact-factor", type=float,
                    default=_t("threshold", "intact_factor", 1.20),
                    help="Legacy reference-topology intact range "
                         "(default 1.20; only used in legacy mode)")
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

    n_files_with_break = 0
    total_md_broken = 0
    total_md_reference = 0
    total_frames = 0
    worst_overall: Optional[Dict] = None
    # CLI-supplied --threshold / --intact-factor override YAML on _every_
    # file uniformly.  When the user does NOT pass them (still at YAML/
    # default), we look them up _per file_ via the chemistry-class hook.
    cli_threshold_default = _t("threshold", "threshold", 1.20)
    cli_threshold_low_default = _t("threshold", "threshold_low", 0.85)
    cli_intact_default = _t("threshold", "intact_factor", 1.20)
    threshold_overridden = abs(args.threshold - cli_threshold_default) > 1e-12
    threshold_low_overridden = abs(args.threshold_low - cli_threshold_low_default) > 1e-12
    intact_overridden = abs(args.intact_factor - cli_intact_default) > 1e-12

    out_fp = open(args.output, "w") if args.output else None
    try:
        for path in files:
            cls = _class_from_xyz(path)
            rec = analyze_file(
                path,
                threshold=(args.threshold if threshold_overridden else None),
                threshold_low=(args.threshold_low if threshold_low_overridden else None),
                intact_factor=(args.intact_factor if intact_overridden else None),
                chemistry_class=cls,
            )
            if rec["n_md_broken_total"] > 0:
                n_files_with_break += 1
            total_md_broken += rec["n_md_broken_total"]
            total_md_reference += rec["n_reference_md_bonds"]
            total_frames += rec["n_frames"]
            wb = rec["worst_break"]
            if wb is not None:
                if worst_overall is None or wb["ratio"] > worst_overall["ratio"]:
                    worst_overall = dict(wb)
                    worst_overall["file"] = rec["file"]
            if out_fp is not None:
                out_fp.write(json.dumps(rec) + "\n")
    finally:
        if out_fp is not None:
            out_fp.close()

    n_total = len(files)
    rate_break = (n_files_with_break / n_total) if n_total else 0.0
    if not args.quiet:
        print(f"F26 metal-donor break detector — {target}")
        print(f"  threshold (high):    {args.threshold:.2f} * d_ideal(M,D)  (too-long)")
        print(f"  threshold (low):     {args.threshold_low:.2f} * d_ideal(M,D)  (too-short)")
        print(f"  intact-factor:       {args.intact_factor:.2f}  (legacy)")
        print(f"  files scanned:       {n_total}")
        print(f"  files with M-D break: {n_files_with_break} "
              f"({rate_break*100:.2f}%)")
        print(f"  total reference M-D bonds: {total_md_reference}")
        print(f"  total broken M-D bond-frames: {total_md_broken}")
        if worst_overall is not None:
            print(f"  worst break: {worst_overall.get('file')} "
                  f"frame {worst_overall.get('frame')} "
                  f"{worst_overall['metal']}-{worst_overall['donor']} "
                  f"expected {worst_overall['expected']:.2f} obs "
                  f"{worst_overall['observed']:.2f} "
                  f"ratio {worst_overall['ratio']:.2f}")

    # Exit code 0 always; precommit_xyz_gate computes its own pass/fail.
    return 0


if __name__ == "__main__":
    sys.exit(main())
