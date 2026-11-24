#!/usr/bin/env python
"""Frame-consistency detector for multi-frame XYZ trajectories.

Welle-5b Agent D — Data-integrity detector.

Pattern (the "silent corruption" class that no existing detector catches):
- Multi-frame XYZ files emitted by the DELFIN pipeline are supposed to
  encode the SAME molecule in different geometries (rot-001, rot-002, ...
  or different binding-mode isomers).
- The XYZ trajectory contract therefore requires ALL frames to share:
    1. The same atom-count N (HARD requirement)
    2. The same element-list in the same order (HARD requirement)
    3. A consistent bond-graph derived via the 1.3·Σr_cov criterion
       (SOFT — bond-graph drift is allowed across isomers but signals
       chemically-relevant topology change worth flagging)
- Violation example (a3edabe-welle4-vollpool / D-SYS0003_main_Sn_CN3.xyz):
  frame 0 = 54 atoms, frames 1-4 = 46 atoms.  Downstream detectors
  silently misalign the per-frame data and report nonsense.

Checks per file:
  - n_atoms consistent across frames
  - element-symbol list consistent (same atoms in same order)
  - bond-graph drift detection (1.3·Σr_cov per atom pair)
  - frame_count > 0

Output: per-file JSON record in <archive_basename>_frameconsist.jsonl
plus aggregated stats printed in tabular form (matching the convention
of find_h_clash / find_triangle_h).

Usage
-----
    python find_frame_consistency.py <archive>/<run>
    python find_frame_consistency.py <archive>/<run> --sample 500
    python find_frame_consistency.py <archive>/A <archive>/B
"""
from __future__ import annotations

import argparse
import json
import math
import random
import sys
from pathlib import Path
from typing import Dict, List, Tuple

from delfin.weddell.detectors.find_triangle_h import parse_multiframe_xyz  # noqa: E402

# Covalent radii (Å) — Pyykko/Atsumi single-bond table, plus 1.5 fallback
# for unknown elements.  We only need a coarse value because the 1.3·Σr
# criterion already tolerates ±15% bond stretch.
_COV_R: Dict[str, float] = {
    "H": 0.31, "He": 0.28,
    "Li": 1.28, "Be": 0.96, "B": 0.84, "C": 0.76, "N": 0.71, "O": 0.66,
    "F": 0.57, "Ne": 0.58,
    "Na": 1.66, "Mg": 1.41, "Al": 1.21, "Si": 1.11, "P": 1.07, "S": 1.05,
    "Cl": 1.02, "Ar": 1.06,
    "K": 2.03, "Ca": 1.76,
    "Sc": 1.70, "Ti": 1.60, "V": 1.53, "Cr": 1.39, "Mn": 1.39, "Fe": 1.32,
    "Co": 1.26, "Ni": 1.24, "Cu": 1.32, "Zn": 1.22,
    "Ga": 1.22, "Ge": 1.20, "As": 1.19, "Se": 1.20, "Br": 1.20, "Kr": 1.16,
    "Rb": 2.20, "Sr": 1.95,
    "Y": 1.90, "Zr": 1.75, "Nb": 1.64, "Mo": 1.54, "Tc": 1.47, "Ru": 1.46,
    "Rh": 1.42, "Pd": 1.39, "Ag": 1.45, "Cd": 1.44,
    "In": 1.42, "Sn": 1.39, "Sb": 1.39, "Te": 1.38, "I": 1.39, "Xe": 1.40,
    "Cs": 2.44, "Ba": 2.15,
    "La": 2.07, "Ce": 2.04, "Pr": 2.03, "Nd": 2.01, "Pm": 1.99, "Sm": 1.98,
    "Eu": 1.98, "Gd": 1.96, "Tb": 1.94, "Dy": 1.92, "Ho": 1.92, "Er": 1.89,
    "Tm": 1.90, "Yb": 1.87, "Lu": 1.87,
    "Hf": 1.75, "Ta": 1.70, "W": 1.62, "Re": 1.51, "Os": 1.44, "Ir": 1.41,
    "Pt": 1.36, "Au": 1.36, "Hg": 1.32,
    "Tl": 1.45, "Pb": 1.46, "Bi": 1.48, "Po": 1.40, "At": 1.50, "Rn": 1.50,
}
_COV_R_DEFAULT = 1.50
_BOND_FACTOR = 1.30  # standard cutoff (matches DELFIN topology pipeline)


def _atom_pair_bonded(
    sym_a: str, xa: float, ya: float, za: float,
    sym_b: str, xb: float, yb: float, zb: float,
) -> bool:
    """1.3·(r_a + r_b) cutoff bonding test."""
    ra = _COV_R.get(sym_a, _COV_R_DEFAULT)
    rb = _COV_R.get(sym_b, _COV_R_DEFAULT)
    cutoff = _BOND_FACTOR * (ra + rb)
    dx, dy, dz = xa - xb, ya - yb, za - zb
    d2 = dx * dx + dy * dy + dz * dz
    return d2 < cutoff * cutoff


def _bond_set(atoms: List[Tuple[str, float, float, float]]) -> frozenset:
    """Return a frozenset of bonded (i, j) index pairs (i < j) for one frame."""
    bonds = set()
    n = len(atoms)
    for i in range(n):
        si, xi, yi, zi = atoms[i]
        for j in range(i + 1, n):
            sj, xj, yj, zj = atoms[j]
            if _atom_pair_bonded(si, xi, yi, zi, sj, xj, yj, zj):
                bonds.add((i, j))
    return frozenset(bonds)


def analyze_file(path: Path, check_bonds: bool = True) -> dict:
    """Return per-file consistency record.

    Keys:
      file:                      filename
      n_frames:                  number of frames
      atom_count_consistent:     bool
      element_list_consistent:   bool
      bond_graph_consistent:     bool (only meaningful if all-N consistent)
      atom_counts:               sorted list of distinct atom-counts seen
      first_diff_frame_idx:      first frame index where N differs from frame 0
      bond_graph_drift_frames:   list of frame indices with different bond-set
    """
    frames: List[Tuple[str, List[Tuple[str, float, float, float]]]] = list(
        parse_multiframe_xyz(path)
    )
    n_frames = len(frames)
    rec: Dict = {
        "file": path.name,
        "n_frames": n_frames,
        "atom_count_consistent": True,
        "element_list_consistent": True,
        "bond_graph_consistent": True,
        "atom_counts": [],
        "first_diff_frame_idx": None,
        "bond_graph_drift_frames": [],
    }
    if n_frames == 0:
        rec["atom_count_consistent"] = False
        rec["element_list_consistent"] = False
        rec["bond_graph_consistent"] = False
        rec["zero_frames"] = True
        return rec

    counts = [len(atoms) for _, atoms in frames]
    distinct_counts = sorted(set(counts))
    rec["atom_counts"] = distinct_counts
    rec["n_atoms_frame0"] = counts[0]
    if len(distinct_counts) > 1:
        rec["atom_count_consistent"] = False
        rec["element_list_consistent"] = False  # implied
        rec["bond_graph_consistent"] = False
        for idx, c in enumerate(counts):
            if c != counts[0]:
                rec["first_diff_frame_idx"] = idx
                break
        return rec

    # All frames have the same N — check element-list ordering
    ref_elems = tuple(a[0] for a in frames[0][1])
    for idx in range(1, n_frames):
        elems = tuple(a[0] for a in frames[idx][1])
        if elems != ref_elems:
            rec["element_list_consistent"] = False
            rec["bond_graph_consistent"] = False
            rec["first_diff_frame_idx"] = idx
            return rec

    # All N + element list match — check bond-graph drift (soft)
    if not check_bonds:
        return rec
    ref_bonds = _bond_set(frames[0][1])
    drift = []
    for idx in range(1, n_frames):
        b = _bond_set(frames[idx][1])
        if b != ref_bonds:
            drift.append(idx)
    if drift:
        rec["bond_graph_consistent"] = False
        rec["bond_graph_drift_frames"] = drift
    return rec


def scan_archive(arch_dir: Path, sample: int = 0, seed: int = 0,
                 check_bonds: bool = True) -> dict:
    files = [f for f in arch_dir.glob("*.xyz") if f.stat().st_size > 0]
    n_total_files = len(files)
    if sample and sample < n_total_files:
        rng = random.Random(seed)
        files = rng.sample(files, sample)

    n_files_atom_count_mismatch = 0
    n_files_element_list_change = 0
    n_files_bond_graph_drift = 0
    n_files_zero_frames = 0
    top_offenders: List[Tuple[str, str]] = []  # (file, reason)
    out_path = arch_dir.parent / f"{arch_dir.name}_frameconsist.jsonl"
    pattern_counts: Dict[str, int] = {}

    with out_path.open("w") as out:
        for f in files:
            rec = analyze_file(f, check_bonds=check_bonds)
            problem = (
                not rec["atom_count_consistent"]
                or not rec["element_list_consistent"]
                or not rec["bond_graph_consistent"]
                or rec.get("zero_frames", False)
            )
            if problem:
                if rec.get("zero_frames"):
                    n_files_zero_frames += 1
                if not rec["atom_count_consistent"]:
                    n_files_atom_count_mismatch += 1
                    top_offenders.append(
                        (f.name, f"atom_count {rec['atom_counts']}")
                    )
                elif not rec["element_list_consistent"]:
                    n_files_element_list_change += 1
                    top_offenders.append((f.name, "element_list_change"))
                elif not rec["bond_graph_consistent"]:
                    n_files_bond_graph_drift += 1
                    top_offenders.append(
                        (f.name,
                         f"bond_graph_drift_{len(rec['bond_graph_drift_frames'])}f")
                    )
                # Pattern key: filename stem prefix up to first "_" — used
                # for forensik aggregation (sigma vs hapto vs multi-sigma).
                stem = f.stem
                # Strip leading digit prefix patterns like "01-", "042-"
                while stem and (stem[0].isdigit() or stem[0] in "-_"):
                    stem = stem[1:]
                # Use the first underscore-delimited segment as bucket
                bucket = stem.split("_")[0] if "_" in stem else stem[:8]
                pattern_counts[bucket] = pattern_counts.get(bucket, 0) + 1
                out.write(json.dumps(rec) + "\n")

    n_kept = len(files)
    top_offenders.sort()
    return {
        "archive": str(arch_dir),
        "n_files": n_kept,
        "n_total": n_total_files,
        "n_files_with_frame_atom_count_mismatch": n_files_atom_count_mismatch,
        "n_files_with_element_list_change": n_files_element_list_change,
        "n_files_with_bond_graph_drift": n_files_bond_graph_drift,
        "n_files_with_zero_frames": n_files_zero_frames,
        "pct_atom_count_mismatch": round(
            100.0 * n_files_atom_count_mismatch / max(1, n_kept), 3
        ),
        "pct_element_list_change": round(
            100.0 * n_files_element_list_change / max(1, n_kept), 3
        ),
        "pct_bond_graph_drift": round(
            100.0 * n_files_bond_graph_drift / max(1, n_kept), 3
        ),
        "top_offenders": top_offenders[:20],
        "top_patterns": sorted(
            pattern_counts.items(), key=lambda x: -x[1]
        )[:15],
        "jsonl_path": str(out_path),
    }


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("archives", nargs="+")
    ap.add_argument("--sample", type=int, default=0)
    ap.add_argument("--seed", type=int, default=0)
    ap.add_argument("--no-bonds", action="store_true",
                    help="Skip bond-graph drift check (faster)")
    args = ap.parse_args()
    rows = []
    for arc in args.archives:
        p = Path(arc)
        if not p.is_dir():
            print(f"WARN: skip {arc}", file=sys.stderr)
            continue
        rows.append(scan_archive(
            p, sample=args.sample, seed=args.seed,
            check_bonds=not args.no_bonds,
        ))
    print(f"\n{'archive':<55} {'files':>6} {'%atom_mis':>10} {'%elem_chg':>10} {'%bond_drift':>12}")
    for r in rows:
        print(
            f"{Path(r['archive']).name:<55} {r['n_files']:>6} "
            f"{r['pct_atom_count_mismatch']:>9.3f}% "
            f"{r['pct_element_list_change']:>9.3f}% "
            f"{r['pct_bond_graph_drift']:>11.3f}%"
        )
    print()
    for r in rows:
        if r["top_offenders"]:
            print(f"=== {Path(r['archive']).name} top offenders (max 20) ===")
            for name, reason in r["top_offenders"][:20]:
                print(f"  {name:<60} {reason}")
            if r["top_patterns"]:
                print(f"--- {Path(r['archive']).name} bucket histogram (top 15) ---")
                for bucket, n in r["top_patterns"]:
                    print(f"  {bucket:<30} {n}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
