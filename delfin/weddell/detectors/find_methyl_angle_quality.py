"""find_methyl_angle_quality — detect methyl groups with broken H-C-H angles.

User-flagged pattern #4 (memory feedback_user_failure_patterns.md):
methyl groups (especially on hapto-ligand substituents) sometimes have
H atoms practically overlapping — H-C-H angles 35° instead of 109.5°.

Example: D2-SYS0006_4d_Ru_CN6.xyz had H-C-H angles 35.7°, 147°, 168°
(should all be ~109.5° tetrahedral for sp3 methyl).

Method: For each carbon with exactly 3 H neighbors at ~1.09 Å (methyl),
compute all 3 H-C-H angles. Flag if any angle deviates >15° from 109.5°.

Usage:
    python find_methyl_angle_quality.py <archive>/<run>
"""
from __future__ import annotations
import argparse
import json
import sys
from collections import Counter
from pathlib import Path

import numpy as np


def parse_xyz_frames(path: Path):
    """Yield (label, atoms_list, coords_np) per frame."""
    text = path.read_text()
    lines = text.splitlines()
    i = 0
    while i < len(lines):
        if not lines[i].strip():
            i += 1
            continue
        try:
            n = int(lines[i].strip())
            i += 1
        except ValueError:
            i += 1
            continue
        if i >= len(lines):
            break
        header = lines[i].rstrip()
        i += 1
        atoms = []
        coords = []
        for _ in range(n):
            if i >= len(lines):
                break
            parts = lines[i].split()
            i += 1
            if len(parts) >= 4 and parts[0].isalpha():
                atoms.append(parts[0])
                try:
                    coords.append([float(parts[1]), float(parts[2]), float(parts[3])])
                except ValueError:
                    pass
        if len(atoms) == n:
            label = ""
            try:
                if "label=" in header:
                    parts = header.split("label=")[1].split()
                    if parts:
                        label = parts[0]
            except Exception:
                label = ""
            yield label, atoms, np.array(coords)


def detect_broken_methyls(atoms, coords, *, ch_max=1.30, angle_tolerance=25.0):  # was 15.0 -- re-calibrated
    # to p99.9=21.8 / p99.99=36.9 on 25k clean crystals: XRD riding-H gives uneven C-H 0.9-1.15A -> 15-23deg HCH
    # deviations that are refinement NOISE, not chemical collapse.  15deg fired 0.37% of files; 25deg = 0.047%.
    # A genuine methyl collapse (>30deg) still fires (FP audit 2026-07-15).
    """Find methyl C atoms (3 H neighbors) with H-C-H angles deviating from 109.5°."""
    n = len(atoms)
    violations = []
    n_methyl_total = 0
    for i, a in enumerate(atoms):
        if a != "C":
            continue
        # Find H neighbors within ch_max
        h_neighbors = []
        for j, b in enumerate(atoms):
            if j == i or b != "H":
                continue
            d = float(np.linalg.norm(coords[i] - coords[j]))
            if d < ch_max:
                h_neighbors.append((j, d))
        if len(h_neighbors) != 3:
            continue
        n_methyl_total += 1
        # Compute all H-C-H angles
        angles = []
        for k in range(3):
            for l in range(k + 1, 3):
                hk_idx = h_neighbors[k][0]
                hl_idx = h_neighbors[l][0]
                v1 = coords[hk_idx] - coords[i]
                v2 = coords[hl_idx] - coords[i]
                norm1 = np.linalg.norm(v1)
                norm2 = np.linalg.norm(v2)
                if norm1 < 1e-6 or norm2 < 1e-6:
                    continue
                cos_a = np.dot(v1, v2) / (norm1 * norm2)
                cos_a = max(-1.0, min(1.0, cos_a))
                angle = float(np.degrees(np.arccos(cos_a)))
                angles.append(angle)
        if not angles:
            continue
        # Check deviation from tetrahedral 109.47°
        max_dev = max(abs(a - 109.47) for a in angles)
        if max_dev > angle_tolerance:
            violations.append({
                "C_idx": i,
                "H_idx": [n[0] for n in h_neighbors],
                "angles": [round(a, 1) for a in angles],
                "max_dev_from_tetra": round(max_dev, 1),
            })
    return {
        "n_methyl_groups": n_methyl_total,
        "n_broken_methyls": len(violations),
        "violations": violations[:10],
    }


def scan_archive(archive_dir: Path):
    out_path = archive_dir.parent / f"{archive_dir.name}_methyl_angle.jsonl"
    files = sorted(archive_dir.glob("*.xyz"))
    files = [f for f in files if f.stat().st_size > 0]
    n_files_with_v = 0
    total_methyls = 0
    total_broken = 0
    total_frames = 0
    with out_path.open("w") as out:
        for f in files:
            file_violations = 0
            file_label = f.stem
            for label, atoms, coords in parse_xyz_frames(f):
                if len(atoms) == 0:
                    continue
                total_frames += 1
                r = detect_broken_methyls(atoms, coords)
                total_methyls += r["n_methyl_groups"]
                total_broken += r["n_broken_methyls"]
                file_violations += r["n_broken_methyls"]
                if r["n_broken_methyls"] > 0:
                    rec = {"file": file_label, "label": label, **r}
                    out.write(json.dumps(rec) + "\n")
            if file_violations > 0:
                n_files_with_v += 1
    pct = 100.0 * n_files_with_v / max(1, len(files))
    pct_methyl = 100.0 * total_broken / max(1, total_methyls)
    print(f"\n=== {archive_dir.name} methyl-angle-quality ===")
    print(f"files={len(files)} frames={total_frames} total_methyls={total_methyls}")
    print(f"broken: {total_broken}/{total_methyls} ({pct_methyl:.2f}% of methyls)")
    print(f"files affected: {n_files_with_v}/{len(files)} ({pct:.2f}%)")
    return {
        "archive": archive_dir.name,
        "n_files": len(files),
        "n_frames": total_frames,
        "total_methyls": total_methyls,
        "total_broken_methyls": total_broken,
        "pct_methyls_broken": round(pct_methyl, 2),
        "n_files_with_violation": n_files_with_v,
        "pct_files_with_violation": round(pct, 2),
    }


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("archive")
    args = ap.parse_args()
    archive_dir = Path(args.archive)
    if not archive_dir.is_dir():
        print(f"ERROR: not a directory: {archive_dir}", file=sys.stderr)
        sys.exit(1)
    result = scan_archive(archive_dir)
    print()
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
