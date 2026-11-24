"""find_nitrate_geometry — detect broken NO3- units (geometry-only).

User-flagged pattern #1 (memory feedback_user_failure_patterns.md):
nitrate groups (N + 3 O) often have wrong O-N-O angles or non-planar
geometry in DELFIN output.

Method: For each N atom with exactly 3 O neighbors at 1.10-1.50 Å (NO3 unit),
check:
  1. Trigonal-planar: out-of-plane distance of N from the 3-O plane < 0.10 A
  2. O-N-O angles ~120 +- 10 deg
  3. N-O bond lengths ~1.20-1.30 A (resonance-averaged)

Note: detects geometric NO3 units regardless of formal charge (NO3-, HNO3, etc.).

Usage:
    python find_nitrate_geometry.py <archive>/<run>
"""
from __future__ import annotations
import argparse
import json
import sys
from pathlib import Path

import numpy as np


def parse_xyz_frames(path: Path):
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
        atoms, coords = [], []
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


def detect_broken_nitrates(atoms, coords, *,
                            no_min=1.10, no_max=1.50,
                            angle_tol=10.0,
                            oop_max=0.10,
                            bond_min=1.15, bond_max=1.40):
    n = len(atoms)
    n_no3_total = 0
    violations = []
    for i, a in enumerate(atoms):
        if a != "N":
            continue
        o_neighbors = []
        for j, b in enumerate(atoms):
            if j == i or b != "O":
                continue
            d = float(np.linalg.norm(coords[i] - coords[j]))
            if no_min <= d <= no_max:
                o_neighbors.append((j, d))
        if len(o_neighbors) != 3:
            continue
        n_no3_total += 1
        o_idx = [k[0] for k in o_neighbors]
        bonds = [k[1] for k in o_neighbors]
        # angles O-N-O
        angles = []
        for kk in range(3):
            for ll in range(kk + 1, 3):
                v1 = coords[o_idx[kk]] - coords[i]
                v2 = coords[o_idx[ll]] - coords[i]
                n1 = np.linalg.norm(v1); n2 = np.linalg.norm(v2)
                if n1 < 1e-6 or n2 < 1e-6:
                    continue
                ca = np.dot(v1, v2) / (n1 * n2)
                ca = max(-1.0, min(1.0, ca))
                angles.append(float(np.degrees(np.arccos(ca))))
        # OOP: distance of N from plane of 3 O
        p1, p2, p3 = coords[o_idx[0]], coords[o_idx[1]], coords[o_idx[2]]
        normal = np.cross(p2 - p1, p3 - p1)
        nlen = np.linalg.norm(normal)
        oop_dist = float(abs(np.dot(coords[i] - p1, normal) / nlen)) if nlen > 1e-6 else 0.0
        # check thresholds
        max_angle_dev = max(abs(a - 120.0) for a in angles) if angles else 0.0
        bond_outliers = [b for b in bonds if not (bond_min <= b <= bond_max)]
        broken_reasons = []
        if max_angle_dev > angle_tol:
            broken_reasons.append("angle")
        if oop_dist > oop_max:
            broken_reasons.append("non_planar")
        if bond_outliers:
            broken_reasons.append("bond_len")
        if broken_reasons:
            violations.append({
                "N_idx": i,
                "O_idx": o_idx,
                "bonds": [round(b, 3) for b in bonds],
                "angles": [round(a, 1) for a in angles],
                "oop_dist": round(oop_dist, 3),
                "max_angle_dev": round(max_angle_dev, 1),
                "reasons": broken_reasons,
            })
    return {
        "n_no3_groups": n_no3_total,
        "n_broken_no3": len(violations),
        "violations": violations[:10],
    }


def scan_archive(archive_dir: Path):
    out_path = archive_dir.parent / f"{archive_dir.name}_nitrate.jsonl"
    files = sorted(archive_dir.glob("*.xyz"))
    files = [f for f in files if f.stat().st_size > 0]
    n_files_with_v = 0
    total_no3 = 0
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
                r = detect_broken_nitrates(atoms, coords)
                total_no3 += r["n_no3_groups"]
                total_broken += r["n_broken_no3"]
                file_violations += r["n_broken_no3"]
                if r["n_broken_no3"] > 0:
                    rec = {"file": file_label, "label": label, **r}
                    out.write(json.dumps(rec) + "\n")
            if file_violations > 0:
                n_files_with_v += 1
    pct = 100.0 * n_files_with_v / max(1, len(files))
    pct_no3 = 100.0 * total_broken / max(1, total_no3)
    print(f"\n=== {archive_dir.name} nitrate-geometry ===")
    print(f"files={len(files)} frames={total_frames} total_no3={total_no3}")
    print(f"broken: {total_broken}/{total_no3} ({pct_no3:.2f}% of NO3 groups)")
    print(f"files affected: {n_files_with_v}/{len(files)} ({pct:.2f}%)")
    return {
        "archive": archive_dir.name,
        "n_files": len(files),
        "n_frames": total_frames,
        "total_no3_groups": total_no3,
        "total_broken_no3": total_broken,
        "pct_no3_broken": round(pct_no3, 2),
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
