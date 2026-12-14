#!/usr/bin/env python
"""H-clash detector: H atoms pointing INTO nearby non-bonded heavy atoms.

Pattern (the one users see as "completely unrealistic"):
- H is correctly bonded to its parent (d_parent ~1.09)
- BUT the H direction points at another nearby heavy atom (d_other < 2.5 Å, angle parent->H to parent->other < 30°)
- So the H is essentially clashing with that atom even though parent is correctly placed

Cause: VSEPR-snap functions (e.g. `_fix_h_geometry_universal`) place H at ideal
polar angles around an axis but don't choose the rotational phase to AVOID
nearby atoms. Methyl umbrella rotates randomly and can point into neighbours.

Usage:
    python find_h_clash.py <archive>/<run> [--sample N] [--seed S]
"""
from __future__ import annotations

import argparse
import json
import math
import random
import sys
from pathlib import Path
from typing import List, Tuple

from delfin.weddell.detectors.find_triangle_h import parse_multiframe_xyz  # noqa: E402

# --- Calibration-YAML wiring (canonical: config/detector_thresholds.yaml) ----
# Detector name: "h_clash"
# YAML key map (metric -> stat-key inside a pair-slot):
#   parent_range  / "*": p_low  (-> D_PARENT_MIN), p_high (-> D_PARENT_MAX)
#   other_dist    / "*": p_high (-> D_OTHER_MAX)
#   clash_angle   / "*": p_high (-> ANGLE_MAX_DEG)
from delfin.weddell.detectors.calibration_framework import load_runtime_thresholds_for  # noqa: E402

_DEFAULT_THRESHOLDS = {
    "h_clash": {
        "parent_range": {"*": {"p_low": 0.85, "p_high": 1.20}},
        "other_dist":   {"*": {"p_high": 2.50}},
        "clash_angle":  {"*": {"p_high": 30.0}},
    }
}

def _runtime_thresholds(metric: str) -> dict:
    """Returns YAML-overrides for this detector+metric, or {} if no YAML."""
    return load_runtime_thresholds_for("h_clash", metric)

def _t(metric: str, key: str, default):
    """Get threshold: YAML wins if present, else default.
    Returns the pair-slot dict (e.g. {p_low,p_high,...}) for `key`, or default."""
    return _runtime_thresholds(metric).get(key, default)


D_PARENT_MIN = 0.85
D_PARENT_MAX = 1.20
D_OTHER_MAX = 2.50      # H's d to nearby non-bonded heavy
ANGLE_MAX_DEG = 30.0    # if H direction points within 30° of a non-bonded heavy


def find_h_clash(atoms: List[Tuple[str, float, float, float]]) -> List[dict]:
    # Resolve thresholds (YAML overrides if present)
    _pr = _t("parent_range", "*", {})
    d_parent_min = _pr.get("p_low",  D_PARENT_MIN)
    d_parent_max = _pr.get("p_high", D_PARENT_MAX)
    d_other_max  = _t("other_dist",  "*", {}).get("p_high", D_OTHER_MAX)
    ang_max_deg  = _t("clash_angle", "*", {}).get("p_high", ANGLE_MAX_DEG)

    heavy = [(i, a) for i, a in enumerate(atoms) if a[0] != "H"]
    flagged: List[dict] = []
    for hi, h in enumerate(atoms):
        if h[0] != "H":
            continue
        hx, hy, hz = h[1], h[2], h[3]
        # Find parent (nearest heavy, in bond range)
        d_list = []
        for ki, k in heavy:
            d = math.sqrt((hx - k[1]) ** 2 + (hy - k[2]) ** 2 + (hz - k[3]) ** 2)
            d_list.append((d, ki, k))
        if not d_list:
            continue
        d_list.sort(key=lambda t: t[0])
        d_parent, parent_idx, parent_atom = d_list[0]
        if not (d_parent_min <= d_parent <= d_parent_max):
            continue

        # Direction parent -> H (normalized)
        px, py, pz = parent_atom[1], parent_atom[2], parent_atom[3]
        hd_x = (hx - px) / d_parent
        hd_y = (hy - py) / d_parent
        hd_z = (hz - pz) / d_parent

        # Check every other non-parent heavy: is H pointing at it?
        for d_other, other_idx, other_atom in d_list[1:]:
            if d_other > d_other_max:
                break  # sorted, others are even farther
            ox, oy, oz = other_atom[1], other_atom[2], other_atom[3]
            # Direction parent -> other (normalized)
            v_x = ox - px
            v_y = oy - py
            v_z = oz - pz
            v_mag = math.sqrt(v_x*v_x + v_y*v_y + v_z*v_z)
            if v_mag < 1e-6:
                continue
            v_x /= v_mag; v_y /= v_mag; v_z /= v_mag
            # Angle between H direction and parent->other direction
            cos_ang = hd_x*v_x + hd_y*v_y + hd_z*v_z
            cos_ang = max(-1.0, min(1.0, cos_ang))
            ang_deg = math.degrees(math.acos(cos_ang))
            if ang_deg < ang_max_deg:
                # H points toward this non-parent heavy
                flagged.append({
                    "h_idx": hi,
                    "parent_sym": parent_atom[0],
                    "parent_idx": parent_idx,
                    "d_parent": round(d_parent, 3),
                    "other_sym": other_atom[0],
                    "other_idx": other_idx,
                    "d_other": round(d_other, 3),
                    "angle_deg": round(ang_deg, 1),
                })
                break  # one offence per H is enough
    return flagged


def scan_archive(arch_dir: Path, sample: int = 0, seed: int = 0) -> dict:
    files = [f for f in arch_dir.glob("*.xyz") if f.stat().st_size > 0]
    n_total = len(files)
    if sample and sample < n_total:
        rng = random.Random(seed)
        files = rng.sample(files, sample)
    n_total_h = 0
    n_total_clash = 0
    n_files_clash = 0
    n_frames_total = 0
    n_frames_clash = 0
    out_path = arch_dir.parent / f"{arch_dir.name}_hclash.jsonl"
    per_file = []
    with out_path.open("w") as out:
        for f in files:
            file_clash = 0
            file_frames = 0
            file_h = 0
            for header, atoms in parse_multiframe_xyz(f):
                file_frames += 1
                file_h += sum(1 for a in atoms if a[0] == "H")
                flags = find_h_clash(atoms)
                if flags:
                    n_frames_clash += 1
                    file_clash += len(flags)
                    out.write(json.dumps({
                        "file": f.name,
                        "header": header,
                        "n_clash": len(flags),
                        "clashes": flags,
                    }) + "\n")
            n_total_h += file_h
            n_frames_total += file_frames
            n_total_clash += file_clash
            if file_clash:
                n_files_clash += 1
                per_file.append((f.name, file_clash, file_frames))
    per_file.sort(key=lambda r: r[1], reverse=True)
    return {
        "archive": str(arch_dir),
        "n_files": len(files),
        "n_total": n_total,
        "n_files_clash": n_files_clash,
        "pct_files_clash": round(100.0 * n_files_clash / max(1, len(files)), 2),
        "n_frames_total": n_frames_total,
        "n_frames_clash": n_frames_clash,
        "pct_frames_clash": round(100.0 * n_frames_clash / max(1, n_frames_total), 2),
        "n_total_h": n_total_h,
        "n_total_clash": n_total_clash,
        "clash_per_1k_h": round(1000.0 * n_total_clash / max(1, n_total_h), 3),
        "top_offenders": per_file[:10],
        "jsonl_path": str(out_path),
    }


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("archives", nargs="+")
    ap.add_argument("--sample", type=int, default=0)
    ap.add_argument("--seed", type=int, default=0)
    args = ap.parse_args()
    rows = []
    for arc in args.archives:
        p = Path(arc)
        if not p.is_dir():
            print(f"WARN: skip {arc}", file=sys.stderr)
            continue
        rows.append(scan_archive(p, sample=args.sample, seed=args.seed))
    print(f"\n{'archive':<55} {'files':>6} {'%clash':>8} {'%frames':>8} {'clash/1k_H':>11}")
    for r in rows:
        print(f"{Path(r['archive']).name:<55} {r['n_files']:>6} "
              f"{r['pct_files_clash']:>7.2f}% {r['pct_frames_clash']:>7.2f}% "
              f"{r['clash_per_1k_h']:>11.3f}")
    print()
    for r in rows:
        if r["top_offenders"]:
            print(f"=== {Path(r['archive']).name} top-10 ===")
            for name, n_cl, n_fr in r["top_offenders"]:
                print(f"  {name:<60} {n_cl:>4} clashes in {n_fr} frames")
    return 0


if __name__ == "__main__":
    sys.exit(main())
