#!/usr/bin/env python
"""Triangle-H detector: flag H atoms positioned between 2 heavy atoms.

Universal, geometry-only check. NOT SMILES- or refcode-specific.

Definition
----------
For each H in a frame, find its two nearest non-H neighbours (by raw 3D distance).
Flag the H as "triangle-H" if BOTH conditions hold:
    - d1 in [0.85, 1.40] A   (looks like a real bond to a heavy atom)
    - d2 in [0.85, 1.40] A   (also looks like a bond to a 2nd heavy atom)
    - d2 / d1 < 1.5          (H sits roughly mid-way, not just along one bond)

Real terminal C-H: d1 ~1.09, d2 ~2.10  ->  d2/d1 ~1.93  ->  not flagged.
Pathological "H between two C": d1 ~0.95, d2 ~1.05  ->  d2/d1 ~1.10  ->  flagged.

Bridging hydrides (B-H-B, M-H-M) genuinely sit between two heavy atoms; they will
also be flagged. For coordination-complex SMILES that is rare and the rate against
typical organic SMILES dominates, so the detector is a reasonable proxy.

Usage
-----
Scan one directory of multi-frame XYZ:
    python find_triangle_h.py <archive-dir>

Random rotating sample (default 200 files per scan):
    python find_triangle_h.py <archive-dir> --sample 200

Compare two archives:
    python find_triangle_h.py <archive-dir-A> <archive-dir-B> --sample 300

Output: aggregate to stdout, per-file JSONL records to <archive_basename>_triangle.jsonl
"""

from __future__ import annotations

import argparse
import json
import math
import os
import random
import sys
from pathlib import Path
from typing import Iterator, List, Tuple


D_BOND_MIN = 0.85
D_BOND_MAX = 1.20      # strict: real bond range only
RATIO_MAX = 1.15       # strict: H must sit very close to mid-way
ANGLE_MIN_DEG = 100.0  # k1-H-k2 must be wide (true bridging, not normal aromatic ~72°)
D_K1K2_MIN = 1.70      # k1 and k2 must NOT be directly bonded to each other
                       # (excludes aromatic-ring artifacts where ring C's are ~1.4 A apart)


def parse_multiframe_xyz(path: Path) -> Iterator[Tuple[str, List[Tuple[str, float, float, float]]]]:
    """Yield (header, atoms) for each frame in a multi-frame XYZ file."""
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


def find_triangle_h_in_frame(atoms: List[Tuple[str, float, float, float]]) -> List[dict]:
    """Return list of triangle-H records for one frame.

    Strict criterion: H sits roughly mid-way between two heavy atoms with
    a wide k1-H-k2 angle (>100°). Normal aromatic C-H has d2~1.27, ratio
    ~1.16, angle ~72° — explicitly excluded. Real triangle-H has both
    distances <1.20, ratio <1.15, angle >100°.
    """
    heavy = [(i, a) for i, a in enumerate(atoms) if a[0] != "H"]
    hydrogens = [(i, a) for i, a in enumerate(atoms) if a[0] == "H"]
    flagged: List[dict] = []
    for hi, h in hydrogens:
        hx, hy, hz = h[1], h[2], h[3]
        d_list = []
        for ki, k in heavy:
            dx = hx - k[1]
            dy = hy - k[2]
            dz = hz - k[3]
            d = math.sqrt(dx * dx + dy * dy + dz * dz)
            d_list.append((d, ki, k[0], k[1], k[2], k[3]))
        if len(d_list) < 2:
            continue
        d_list.sort(key=lambda t: t[0])
        d1, k1_idx, k1_sym, k1x, k1y, k1z = d_list[0]
        d2, k2_idx, k2_sym, k2x, k2y, k2z = d_list[1]
        if not (D_BOND_MIN <= d1 <= D_BOND_MAX):
            continue
        if not (D_BOND_MIN <= d2 <= D_BOND_MAX):
            continue
        if d2 / d1 >= RATIO_MAX:
            continue
        # angle k1-H-k2 (vectors from H to each)
        v1x, v1y, v1z = k1x - hx, k1y - hy, k1z - hz
        v2x, v2y, v2z = k2x - hx, k2y - hy, k2z - hz
        m1 = math.sqrt(v1x*v1x + v1y*v1y + v1z*v1z)
        m2 = math.sqrt(v2x*v2x + v2y*v2y + v2z*v2z)
        if m1 < 1e-9 or m2 < 1e-9:
            continue
        cosang = (v1x*v2x + v1y*v2y + v1z*v2z) / (m1 * m2)
        cosang = max(-1.0, min(1.0, cosang))
        ang_deg = math.degrees(math.acos(cosang))
        if ang_deg < ANGLE_MIN_DEG:
            continue
        # k1-k2 distance: if they are bonded to each other (typical
        # aromatic ring C-C ~1.4 A, or covalent C-N ~1.4 A), the H is
        # most likely a normal terminal H whose 2nd-nearest heavy atom
        # is just the next ring atom — NOT a triangle bug. Real triangle-H
        # has k1 and k2 not directly bonded (distance >= 1.70 A).
        dk_x = k1x - k2x
        dk_y = k1y - k2y
        dk_z = k1z - k2z
        d_k1k2 = math.sqrt(dk_x*dk_x + dk_y*dk_y + dk_z*dk_z)
        if d_k1k2 < D_K1K2_MIN:
            continue
        flagged.append({
            "h_idx": hi,
            "d1": round(d1, 3),
            "d2": round(d2, 3),
            "ang": round(ang_deg, 1),
            "d_k1k2": round(d_k1k2, 3),
            "k1_sym": k1_sym,
            "k1_idx": k1_idx,
            "k2_sym": k2_sym,
            "k2_idx": k2_idx,
        })
    return flagged


def scan_archive(archive_dir: Path, sample: int = 0, rng_seed: int = 0) -> dict:
    """Scan all (or a random sample of) .xyz files in archive_dir.

    Returns aggregate stats + writes per-file JSONL to <archive>_triangle.jsonl.
    """
    files = sorted(archive_dir.glob("*.xyz"))
    files = [f for f in files if f.stat().st_size > 0]
    n_total_files = len(files)
    if sample and sample < n_total_files:
        rng = random.Random(rng_seed)
        files = rng.sample(files, sample)

    out_path = archive_dir.parent / f"{archive_dir.name}_triangle.jsonl"
    n_files_with_triangle = 0
    n_total_frames = 0
    n_frames_with_triangle = 0
    n_total_h = 0
    n_total_flagged = 0
    per_file_summary = []
    with out_path.open("w") as out:
        for f in files:
            file_flagged_total = 0
            file_frames = 0
            file_frames_flagged = 0
            file_h_total = 0
            for header, atoms in parse_multiframe_xyz(f):
                file_frames += 1
                file_h_total += sum(1 for a in atoms if a[0] == "H")
                flags = find_triangle_h_in_frame(atoms)
                if flags:
                    file_frames_flagged += 1
                    file_flagged_total += len(flags)
                    out.write(json.dumps({
                        "file": f.name,
                        "header": header,
                        "n_atoms": len(atoms),
                        "n_triangle_h": len(flags),
                        "triangles": flags,
                    }) + "\n")
            n_total_frames += file_frames
            n_total_h += file_h_total
            if file_flagged_total:
                n_files_with_triangle += 1
                n_frames_with_triangle += file_frames_flagged
                n_total_flagged += file_flagged_total
                per_file_summary.append((f.name, file_flagged_total, file_frames_flagged, file_frames))

    per_file_summary.sort(key=lambda t: t[1], reverse=True)
    return {
        "archive": str(archive_dir),
        "n_files_scanned": len(files),
        "n_files_total": n_total_files,
        "sample_used": sample if sample and sample < n_total_files else 0,
        "n_files_with_triangle": n_files_with_triangle,
        "pct_files_with_triangle": round(100.0 * n_files_with_triangle / max(1, len(files)), 2),
        "n_total_frames": n_total_frames,
        "n_frames_with_triangle": n_frames_with_triangle,
        "pct_frames_with_triangle": round(100.0 * n_frames_with_triangle / max(1, n_total_frames), 2),
        "n_total_h_atoms": n_total_h,
        "n_total_triangles": n_total_flagged,
        "rate_per_1000_h": round(1000.0 * n_total_flagged / max(1, n_total_h), 3),
        "top_offenders": per_file_summary[:10],
        "jsonl_path": str(out_path),
    }


def main() -> int:
    ap = argparse.ArgumentParser(description="Triangle-H detector")
    ap.add_argument("archives", nargs="+", help="One or more <archive>/<run> directories")
    ap.add_argument("--sample", type=int, default=0,
                    help="Random sample N files per archive (0 = all)")
    ap.add_argument("--seed", type=int, default=0, help="RNG seed for sampling")
    args = ap.parse_args()

    rows = []
    for arc in args.archives:
        path = Path(arc)
        if not path.is_dir():
            print(f"WARN: {arc} is not a directory, skipping", file=sys.stderr)
            continue
        stats = scan_archive(path, sample=args.sample, rng_seed=args.seed)
        rows.append(stats)

    print()
    print(f"{'archive':<55} {'files':>7} {'samp':>6} {'%files_tri':>11} {'%frames_tri':>12} {'tri/1k_H':>9}")
    for r in rows:
        print(f"{Path(r['archive']).name:<55} "
              f"{r['n_files_scanned']:>7} "
              f"{r['sample_used'] or '-':>6} "
              f"{r['pct_files_with_triangle']:>10.2f}% "
              f"{r['pct_frames_with_triangle']:>11.2f}% "
              f"{r['rate_per_1000_h']:>9.3f}")

    print()
    for r in rows:
        if r["top_offenders"]:
            print(f"=== {Path(r['archive']).name} top-10 offenders ===")
            for name, n_tri, n_fr_tri, n_fr in r["top_offenders"]:
                print(f"  {name:<60} {n_tri:>4} triangle-H in {n_fr_tri}/{n_fr} frames")

    print()
    for r in rows:
        print(f"per-file JSONL: {r['jsonl_path']}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
