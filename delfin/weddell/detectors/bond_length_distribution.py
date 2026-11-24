#!/usr/bin/env python3
"""F29 — Bond-Length Distribution detector.

For each (element_pair) in output XYZ, compute the distribution of bond
lengths and compare to a covalent-radius-derived reference (sigma = r_a + r_b).

Per-archive output
------------------
Per (sym_a, sym_b):
    n_bonds, n_outliers (>15% deviation from sigma), median, stdev,
    worst_outlier (file, frame, distance, ratio).

Aggregate:
    total_n_outliers, pct_outliers, n_pairs_observed, pairs_with_outliers

Universal — covalent radii only, no SMILES/element-list hardcodes.

CLI
---
    python bond_length_distribution.py <archive_dir> [--sample N]
        [--max-frames-per-file 4] [--outlier-tol 0.15]
"""
from __future__ import annotations

import argparse
import json
import math
import random
import statistics
import sys
from collections import defaultdict
from pathlib import Path
from typing import Dict, Iterator, List, Optional, Tuple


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

# Heavy halides — in TMC pool these are exclusively terminal halide ligands
# or substituents on organic ligands.  Halide-halide pairs (Br-Br, I-I, etc.)
# never form real bonds in TMC chemistry; when two halides happen to land
# inside the Σr_cov + bond_tol window it is *always* a catastrophic atom
# overlap (caught by find_severe_atom_overlap) and *never* a real bond.
# Skipping these pairs eliminates F29 false-positives like the Br-Br /
# I-I / Cl-Cl entries observed on Pool B (d ≈ 0.9–1.5 Å, ratio < 0.6).
_HALIDES_HEAVY = frozenset(("F", "Cl", "Br", "I"))


def parse_multiframe_xyz(path: Path) -> Iterator[Tuple[str, List[Tuple[str, float, float, float]]]]:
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
                atoms.append((parts[0], float(parts[1]), float(parts[2]), float(parts[3])))
            except ValueError:
                continue
        if len(atoms) == natoms:
            yield header, atoms
        i += 2 + natoms


def collect_bonds_in_frame(atoms: List[Tuple[str, float, float, float]],
                           bond_tol: float = 0.40) -> List[Tuple[str, str, float]]:
    """Return (sym_a, sym_b, distance) for all heavy-heavy bonds.

    A bond exists if d <= r_a + r_b + bond_tol.
    Excludes H atoms (we measure the heavy-atom skeleton).

    Halide-halide pairs (F/Cl/Br/I × F/Cl/Br/I) are skipped: in TMC chemistry
    these never form real bonds, so any short halide-halide distance is an
    atom overlap (already captured by find_severe_atom_overlap).  Without
    this filter, BondTOL produces spurious 'Br-Br outlier' entries from
    overlapped halide ligands at d ~ 0.9 Å (ratio ~ 0.4, dev ~ 0.6) — pure
    false-positives that distort the per-pair distribution.
    """
    n = len(atoms)
    out = []
    for i in range(n):
        si, xi, yi, zi = atoms[i]
        if si == "H":
            continue
        ri = _COV_RADII.get(si, 1.5)
        si_is_hal = si in _HALIDES_HEAVY
        for j in range(i + 1, n):
            sj, xj, yj, zj = atoms[j]
            if sj == "H":
                continue
            if si_is_hal and sj in _HALIDES_HEAVY:
                # Halide-halide: skip (no chemical bond exists in TMC pool)
                continue
            rj = _COV_RADII.get(sj, 1.5)
            sigma = ri + rj
            d = math.sqrt((xi - xj) ** 2 + (yi - yj) ** 2 + (zi - zj) ** 2)
            if d <= sigma + bond_tol:
                sa, sb = sorted([si, sj])
                out.append((sa, sb, d))
    return out


def scan_archive(archive_dir: Path,
                 sample: int, seed: int,
                 max_frames_per_file: int,
                 outlier_tol: float = 0.15,
                 bond_tol: float = 0.40) -> Dict:
    files = sorted(f for f in archive_dir.glob("*.xyz") if f.stat().st_size > 0)
    n_total = len(files)
    if sample and sample < n_total:
        rng = random.Random(seed)
        files = rng.sample(files, sample)

    out_path = archive_dir.parent / f"{archive_dir.name}_bondlen.jsonl"

    # Per-pair distribution
    dists: Dict[Tuple[str, str], List[float]] = defaultdict(list)
    worst_per_pair: Dict[Tuple[str, str], Dict] = {}
    n_frames = 0

    with open(out_path, "w") as out:
        for f in files:
            for fi, (hdr, atoms) in enumerate(parse_multiframe_xyz(f)):
                if max_frames_per_file and fi >= max_frames_per_file:
                    break
                bonds = collect_bonds_in_frame(atoms, bond_tol=bond_tol)
                n_frames += 1
                # Per-frame outlier count for jsonl
                n_out_in_frame = 0
                worst_frame = None
                for sa, sb, d in bonds:
                    sigma = _COV_RADII.get(sa, 1.5) + _COV_RADII.get(sb, 1.5)
                    ratio = d / sigma if sigma > 0 else 0.0
                    dev = abs(ratio - 1.0)
                    dists[(sa, sb)].append(d)
                    if dev > outlier_tol:
                        n_out_in_frame += 1
                        if worst_frame is None or dev > worst_frame["dev"]:
                            worst_frame = {"sa": sa, "sb": sb, "d": d,
                                           "ratio": ratio, "dev": dev}
                        # Track worst outlier per pair
                        prev = worst_per_pair.get((sa, sb))
                        if prev is None or dev > prev["dev"]:
                            worst_per_pair[(sa, sb)] = {
                                "file": f.name, "frame": fi,
                                "d": round(d, 3), "sigma": round(sigma, 3),
                                "ratio": round(ratio, 3),
                                "dev": round(dev, 3),
                            }
                out.write(json.dumps({
                    "file": f.name, "frame": fi,
                    "n_bonds": len(bonds),
                    "n_outliers": n_out_in_frame,
                    "worst": worst_frame,
                }) + "\n")

    # Per-pair stats
    per_pair = {}
    n_total_bonds = 0
    n_total_outliers = 0
    pairs_with_outliers = 0
    for pair, ds in dists.items():
        sigma = _COV_RADII.get(pair[0], 1.5) + _COV_RADII.get(pair[1], 1.5)
        if not ds:
            continue
        outs = sum(1 for d in ds if abs(d / sigma - 1.0) > outlier_tol)
        try:
            med = statistics.median(ds)
        except Exception:
            med = 0.0
        try:
            stdev = statistics.pstdev(ds) if len(ds) >= 2 else 0.0
        except Exception:
            stdev = 0.0
        per_pair[f"{pair[0]}-{pair[1]}"] = {
            "n_bonds": len(ds),
            "median": round(med, 3),
            "stdev": round(stdev, 3),
            "sigma_ref": round(sigma, 3),
            "n_outliers": outs,
            "pct_outliers": round(100.0 * outs / len(ds), 2),
            "worst_outlier": worst_per_pair.get(pair),
        }
        n_total_bonds += len(ds)
        n_total_outliers += outs
        if outs > 0:
            pairs_with_outliers += 1

    pct_outliers = (100.0 * n_total_outliers / n_total_bonds) if n_total_bonds else 0.0
    # Mean per-frame outlier rate
    mean_out_per_frame = (n_total_outliers / n_frames) if n_frames else 0.0

    return {
        "archive": str(archive_dir),
        "n_files_total": n_total,
        "n_frames": n_frames,
        "n_total_bonds": n_total_bonds,
        "n_total_outliers": n_total_outliers,
        "pct_outliers": round(pct_outliers, 3),
        "mean_outliers_per_frame": round(mean_out_per_frame, 3),
        "n_pairs_observed": len(per_pair),
        "n_pairs_with_outliers": pairs_with_outliers,
        "outlier_tol": outlier_tol,
        "per_pair": per_pair,
        "jsonl_path": str(out_path),
    }


def main() -> int:
    ap = argparse.ArgumentParser(description="F29 Bond-Length Distribution detector")
    ap.add_argument("archives", nargs="+")
    ap.add_argument("--sample", type=int, default=200)
    ap.add_argument("--seed", type=int, default=0)
    ap.add_argument("--max-frames-per-file", type=int, default=4)
    ap.add_argument("--outlier-tol", type=float, default=0.15,
                    help="Fractional deviation from sigma_r_cov above which a "
                         "bond is an outlier (default 0.15 = 15%%)")
    ap.add_argument("--bond-tol", type=float, default=0.40,
                    help="Tolerance for what counts as a bond (default 0.40 A)")
    args = ap.parse_args()

    rows: List[Dict] = []
    for arc in args.archives:
        path = Path(arc)
        if not path.is_dir():
            print(f"WARN: {arc} not a dir", file=sys.stderr)
            continue
        stats = scan_archive(path,
                             sample=args.sample, seed=args.seed,
                             max_frames_per_file=args.max_frames_per_file,
                             outlier_tol=args.outlier_tol,
                             bond_tol=args.bond_tol)
        rows.append(stats)

    print()
    print(f"{'archive':<35} {'frames':>7} {'n_bonds':>9} "
          f"{'%outliers':>10} {'pairs':>6} {'pairs_out':>10}")
    for r in rows:
        print(f"{Path(r['archive']).name:<35} "
              f"{r['n_frames']:>7} "
              f"{r['n_total_bonds']:>9} "
              f"{r['pct_outliers']:>9.3f}% "
              f"{r['n_pairs_observed']:>6} "
              f"{r['n_pairs_with_outliers']:>10}")

    print()
    for r in rows:
        print(f"=== {Path(r['archive']).name} top-10 worst pairs ===")
        # Sort by pct_outliers desc, but only pairs with >=20 bonds
        pairs = [(k, v) for k, v in r["per_pair"].items() if v["n_bonds"] >= 20]
        pairs.sort(key=lambda kv: -kv[1]["pct_outliers"])
        for k, v in pairs[:10]:
            wo = v.get("worst_outlier")
            wo_str = (f"{wo['file']} fr{wo['frame']} d={wo['d']:.2f} "
                      f"ratio={wo['ratio']:.2f}") if wo else "n/a"
            print(f"  {k:<8} n={v['n_bonds']:>5} med={v['median']:.2f} "
                  f"stdev={v['stdev']:.3f} %out={v['pct_outliers']:>5.2f}  "
                  f"worst: {wo_str}")

    return 0


if __name__ == "__main__":
    sys.exit(main())
