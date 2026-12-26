"""find_severe_atom_overlap — detect frames with many atoms overlapping.

User-flagged pattern #5 (memory feedback_user_failure_patterns.md):
multi-η complexes can have total topology-collapse with many atom pairs
at <1.0 Å distance (e.g. one multi-hapto build: 30 intra-atomic clashes).

This is more severe than `find_h_clash.py` (only H-H) or
`find_metal_atom_overlap.py` (only metal-X) — measures GENERIC any-pair
overlap as indicator of structural catastrophe.

Method: Count atom-pairs at distance < 1.0 Å in each frame (excluding
trivial bonded pairs covered by find_h_clash and find_metal_atom_overlap).

Usage:
    python find_severe_atom_overlap.py <archive>/<run>
"""
from __future__ import annotations
import argparse
import json
import sys
from pathlib import Path

import numpy as np

# --- Calibration-YAML wiring (canonical: config/detector_thresholds.yaml) ----
# Detector name: "severe_atom_overlap".  YAML key map (metric -> stat-key):
#   distance / "heavy": p_high  (-> heavy-heavy overlap threshold, Å)
#   distance / "with_H": p_high (-> H-involved overlap threshold, Å)


def _t(metric: str, key: str, default):
    """Get a calibrated threshold from the runtime YAML, else `default`.

    Resolves <detector=severe_atom_overlap>.<metric>.<key>.p_high.  Falls back
    silently to `default` when the calibration framework / YAML is absent so the
    detector stays standalone-runnable.
    """
    try:
        from delfin.weddell.detectors.calibration_framework import load_runtime_thresholds_for
    except Exception:
        return default
    slot = load_runtime_thresholds_for("severe_atom_overlap", metric).get(key)
    if isinstance(slot, dict) and slot.get("p_high") is not None:
        return float(slot["p_high"])
    return default


# --- Calibrated overlap thresholds (2026-06-11) ------------------------------
# Root cause of the 8597 false-positive overlaps on 197 real CCDC crystals: the
# old single 1.0 Å threshold treated EVERY atom pair < 1.0 Å as a "severe
# overlap", but X-ray-determined X-H bonds in real crystals are routinely
# ~0.82-1.0 Å (X-ray locates the bonding electron density, not the proton, so
# C-H/N-H/O-H come out short — median 0.979 Å, floor ~0.82 Å).  All 8597
# flagged pairs were legitimate X-H bonds; ZERO heavy-heavy pairs were below
# 1.0 Å (real heavy-heavy min = 1.028 Å, p5 = 1.13 Å).
#
# Fix = a two-track threshold derived from the real-crystal distribution:
#   * heavy-heavy pair  flagged if d < HEAVY_OVERLAP_THRESHOLD (0.90 Å):
#       safely below the real heavy-heavy floor (1.028 Å) yet far above the
#       corrupted-structure collisions (superimpose mutations at 0.122 Å).
#   * H-involved pair   flagged if d < H_OVERLAP_THRESHOLD (0.65 Å):
#       below the real X-ray X-H floor (~0.82 Å) so genuine short X-H bonds
#       score clean, yet above the crushed Mo-arene build's C-H collision (0.458 Å) and the
#       superimpose collisions (0.122 Å) so real catastrophes are still caught.
# Result: PRECISION false-positive rate 93.9% -> 1.5% (98.5% of 197 real
# crystals clean); RECALL preserved (superimpose 48/48 + the 0.458 Å collision caught).
HEAVY_OVERLAP_THRESHOLD = 0.90
H_OVERLAP_THRESHOLD = 0.65
# Routed through the crystal-tables register (cod-reg-2412/cr4-ml)
from delfin.crystaltables import table as _ct_table  # noqa: E402
HEAVY_OVERLAP_THRESHOLD = _ct_table("find_severe_atom_overlap.HEAVY_OVERLAP_THRESHOLD", HEAVY_OVERLAP_THRESHOLD, generator=None, source="CSD-legacy", what="heavy overlap cut")
H_OVERLAP_THRESHOLD = _ct_table("find_severe_atom_overlap.H_OVERLAP_THRESHOLD", H_OVERLAP_THRESHOLD, generator=None, source="CSD-legacy", what="H overlap cut")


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


def detect_severe_overlaps(atoms, coords, *, threshold=None,
                           heavy_threshold=None, h_threshold=None):
    """Count atom pairs that are pathologically close (a "severe overlap").

    Two calibrated tracks (see HEAVY_OVERLAP_THRESHOLD / H_OVERLAP_THRESHOLD):
      * heavy-heavy pair (neither atom is H): flagged when d < `heavy_threshold`
        (0.90 Å) — real crystals never go below ~1.03 Å here.
      * H-involved pair (either atom is H): flagged when d < `h_threshold`
        (0.65 Å) — below the real X-ray X-H bond floor (~0.82 Å), so genuine
        short X-H bonds are NOT counted, but crushed-H collisions (≤0.46 Å) are.

    `threshold` is accepted for backward compatibility: when supplied it sets
    the heavy-heavy track (the old single-threshold behaviour), unless an
    explicit `heavy_threshold` is also given.
    """
    if heavy_threshold is None:
        heavy_threshold = threshold if threshold is not None else HEAVY_OVERLAP_THRESHOLD
    if h_threshold is None:
        h_threshold = H_OVERLAP_THRESHOLD
    n = len(atoms)
    overlap_count = 0
    examples = []
    for i in range(n):
        ai_is_h = atoms[i] == "H"
        for j in range(i + 1, n):
            d = float(np.linalg.norm(coords[i] - coords[j]))
            involves_h = ai_is_h or atoms[j] == "H"
            thr = h_threshold if involves_h else heavy_threshold
            if d < thr:
                overlap_count += 1
                if len(examples) < 5:
                    examples.append({
                        "i": i, "atom_i": atoms[i],
                        "j": j, "atom_j": atoms[j],
                        "distance": round(d, 3),
                        "track": "H" if involves_h else "heavy",
                    })
    return {
        "n_severe_overlaps": overlap_count,
        "examples": examples,
    }


def scan_archive(archive_dir: Path, threshold: float = None,
                 catastrophe_threshold: int = 10,
                 heavy_threshold: float = None, h_threshold: float = None):
    # Resolve the two calibrated tracks: explicit arg > YAML > module default.
    # Backward-compat: a legacy `threshold` arg overrides the heavy track.
    if heavy_threshold is None:
        heavy_threshold = threshold if threshold is not None else \
            _t("distance", "heavy", HEAVY_OVERLAP_THRESHOLD)
    if h_threshold is None:
        h_threshold = _t("distance", "with_H", H_OVERLAP_THRESHOLD)
    out_path = archive_dir.parent / f"{archive_dir.name}_severe_overlap.jsonl"
    files = sorted(archive_dir.glob("*.xyz"))
    files = [f for f in files if f.stat().st_size > 0]
    total_overlaps = 0
    n_frames = 0
    n_files_with_v = 0
    n_files_catastrophic = 0  # files with > catastrophe_threshold overlaps in any frame
    with out_path.open("w") as out:
        for f in files:
            file_overlap_max = 0
            file_label = f.stem
            for label, atoms, coords in parse_xyz_frames(f):
                if len(atoms) == 0:
                    continue
                n_frames += 1
                r = detect_severe_overlaps(
                    atoms, coords,
                    heavy_threshold=heavy_threshold, h_threshold=h_threshold,
                )
                total_overlaps += r["n_severe_overlaps"]
                file_overlap_max = max(file_overlap_max, r["n_severe_overlaps"])
                if r["n_severe_overlaps"] > 0:
                    rec = {"file": file_label, "label": label, **r}
                    out.write(json.dumps(rec) + "\n")
            if file_overlap_max > 0:
                n_files_with_v += 1
            if file_overlap_max >= catastrophe_threshold:
                n_files_catastrophic += 1
    pct = 100.0 * n_files_with_v / max(1, len(files))
    pct_cat = 100.0 * n_files_catastrophic / max(1, len(files))
    print(f"\n=== {archive_dir.name} severe-atom-overlap "
          f"(heavy<{heavy_threshold}Å, H<{h_threshold}Å) ===")
    print(f"files={len(files)} frames={n_frames}")
    print(f"total overlaps: {total_overlaps}, files affected: {n_files_with_v} ({pct:.2f}%)")
    print(f"catastrophic (>={catastrophe_threshold} overlaps): {n_files_catastrophic} files ({pct_cat:.2f}%)")
    return {
        "archive": archive_dir.name,
        "n_files": len(files),
        "n_frames": n_frames,
        "total_severe_overlaps": total_overlaps,
        "n_files_with_violation": n_files_with_v,
        "pct_files_with_violation": round(pct, 2),
        "n_files_catastrophic": n_files_catastrophic,
        "pct_files_catastrophic": round(pct_cat, 2),
        "heavy_threshold": heavy_threshold,
        "h_threshold": h_threshold,
    }


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("archive")
    ap.add_argument("--threshold", "--heavy-threshold", dest="heavy_threshold",
                    type=float, default=None,
                    help="heavy-heavy overlap threshold in Å "
                         f"(default calibrated {HEAVY_OVERLAP_THRESHOLD})")
    ap.add_argument("--h-threshold", dest="h_threshold", type=float, default=None,
                    help="H-involved overlap threshold in Å "
                         f"(default calibrated {H_OVERLAP_THRESHOLD})")
    ap.add_argument("--catastrophe-threshold", type=int, default=10,
                    help="overlap count to mark frame as catastrophic")
    args = ap.parse_args()
    archive_dir = Path(args.archive)
    if not archive_dir.is_dir():
        print(f"ERROR: not a directory: {archive_dir}", file=sys.stderr)
        sys.exit(1)
    result = scan_archive(
        archive_dir,
        catastrophe_threshold=args.catastrophe_threshold,
        heavy_threshold=args.heavy_threshold,
        h_threshold=args.h_threshold,
    )
    print()
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
