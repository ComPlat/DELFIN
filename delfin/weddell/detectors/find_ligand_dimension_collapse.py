"""find_ligand_dimension_collapse — detect σ-ligands collapsed to single plane.

User-flagged pattern #2 (memory feedback_user_failure_patterns.md):
σ-ligand atoms have very small spread along one axis (e.g. all x≈0),
meaning the entire ligand is quasi-2D-flat in same plane as metal.
Topology destroyed because atoms that should be far apart end up close.

Example: D2-SYS0005_4d_Ru_CN7.xyz — atoms 1-34 all have x ∈ [-0.27, +0.23]
while Cp + Cl have normal 3D distribution. Entire σ-aryl-pyridyl ligand
flattened to yz-plane.

Method: For each connected non-metal heavy-atom fragment with ≥5 atoms,
compute SVD of atom-coords. If min-eigenvalue < 0.5 Å, flag as collapsed.

Usage:
    python find_ligand_dimension_collapse.py <archive>/<run>
"""
from __future__ import annotations
import argparse
import json
import sys
from collections import Counter
from pathlib import Path

import numpy as np

_TRANSITION_METALS = {
    "Sc", "Ti", "V", "Cr", "Mn", "Fe", "Co", "Ni", "Cu", "Zn",
    "Y", "Zr", "Nb", "Mo", "Tc", "Ru", "Rh", "Pd", "Ag", "Cd",
    "La", "Hf", "Ta", "W", "Re", "Os", "Ir", "Pt", "Au", "Hg",
    "Th", "U",
}

_BOND_CUTOFF = 1.85  # Å — generous, catches most heavy-atom bonds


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


def fragment_components(atoms, coords, exclude_metal: bool = True, heavy_only: bool = True):
    """Return list of connected components (atom-index lists), excluding metals.

    Two atoms are bonded if dist < _BOND_CUTOFF and neither is excluded.
    """
    n = len(atoms)
    keep = []
    for i, a in enumerate(atoms):
        if heavy_only and a == "H":
            continue
        if exclude_metal and a in _TRANSITION_METALS:
            continue
        keep.append(i)
    keep_set = set(keep)

    # Build adjacency via distance
    adj = {i: [] for i in keep}
    for i_idx, i in enumerate(keep):
        for j in keep[i_idx + 1:]:
            d = float(np.linalg.norm(coords[i] - coords[j]))
            if d < _BOND_CUTOFF:
                adj[i].append(j)
                adj[j].append(i)

    # BFS components
    seen = set()
    components = []
    for start in keep:
        if start in seen:
            continue
        comp = []
        stack = [start]
        seen.add(start)
        while stack:
            cur = stack.pop()
            comp.append(cur)
            for nb in adj[cur]:
                if nb not in seen:
                    seen.add(nb)
                    stack.append(nb)
        components.append(comp)
    return components


def detect_collapse(atoms, coords, *, min_size: int = 5, eigenvalue_threshold: float = 0.5):
    """Find ligand-fragments collapsed to <eigenvalue_threshold> Å along any axis."""
    components = fragment_components(atoms, coords)
    violations = []
    for comp in components:
        if len(comp) < min_size:
            continue
        comp_coords = coords[comp]
        # SVD: get principal axes magnitudes
        c = comp_coords.mean(axis=0)
        centered = comp_coords - c
        try:
            _, sv, _ = np.linalg.svd(centered, full_matrices=False)
        except Exception:
            continue
        min_sv = float(sv[-1] / np.sqrt(max(1, len(comp) - 1)))  # min principal stddev
        if min_sv < eigenvalue_threshold:
            violations.append({
                "fragment_size": len(comp),
                "fragment_atoms": comp[:10],  # first 10 indices
                "min_principal_stddev": round(min_sv, 3),
                "eigenvalues": [round(float(s) / np.sqrt(max(1, len(comp) - 1)), 3) for s in sv],
            })
    return {
        "n_fragments_total": len(components),
        "n_fragments_evaluated": sum(1 for c in components if len(c) >= min_size),
        "n_collapse_violations": len(violations),
        "violations": violations[:10],  # cap output
    }


def scan_archive(archive_dir: Path):
    out_path = archive_dir.parent / f"{archive_dir.name}_ligand_collapse.jsonl"
    files = sorted(archive_dir.glob("*.xyz"))
    files = [f for f in files if f.stat().st_size > 0]

    n_files_with_violation = 0
    total_violations = 0
    total_frames = 0
    total_evaluable_frags = 0

    with out_path.open("w") as out:
        for f in files:
            file_violations = 0
            file_label = f.stem
            for label, atoms, coords in parse_xyz_frames(f):
                if len(atoms) == 0:
                    continue
                total_frames += 1
                r = detect_collapse(atoms, coords)
                file_violations += r["n_collapse_violations"]
                total_violations += r["n_collapse_violations"]
                total_evaluable_frags += r["n_fragments_evaluated"]
                if r["n_collapse_violations"] > 0:
                    rec = {"file": file_label, "label": label, **r}
                    out.write(json.dumps(rec) + "\n")
            if file_violations > 0:
                n_files_with_violation += 1

    pct_files = 100.0 * n_files_with_violation / max(1, len(files))

    print(f"\n=== {archive_dir.name} ligand-dimension-collapse ===")
    print(f"files={len(files)} frames={total_frames} fragments_eval={total_evaluable_frags}")
    print(f"violations: total={total_violations}, files_with={n_files_with_violation} ({pct_files:.1f}%)")
    print(f"output: {out_path}")
    return {
        "archive": archive_dir.name,
        "n_files": len(files),
        "n_frames": total_frames,
        "n_fragments_evaluated": total_evaluable_frags,
        "n_collapse_violations": total_violations,
        "n_files_with_violation": n_files_with_violation,
        "pct_files_with_violation": round(pct_files, 2),
    }


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("archive")
    ap.add_argument("--min-size", type=int, default=5, help="min fragment size to evaluate")
    ap.add_argument("--threshold", type=float, default=0.5, help="min principal stddev (Å)")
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
