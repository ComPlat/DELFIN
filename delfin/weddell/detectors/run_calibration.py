#!/usr/bin/env python
"""Orchestrator: run calibration on CSD reference, save YAML, optionally
apply YAML to a target archive and emit re-classified anomalies.

Usage
-----

# Calibrate (collect distributions on CSD reference, save thresholds):

    python run_calibration.py \\
        --reference-dir ../CCDC_xyz \\
        --output ../config/detector_thresholds_2026-05-04.yaml \\
        --percentile-low 5 --percentile-high 99 --min-samples 20

# Apply (run detectors with calibrated thresholds + emit anomaly JSONL):

    python run_calibration.py \\
        --apply ../config/detector_thresholds_2026-05-04.yaml \\
        --target <archive>/<run> \\
        --output ../results/calibrated_anomalies_HEAD.jsonl
"""
from __future__ import annotations

import argparse
import datetime as _dt
import json
import sys
from collections import defaultdict
from pathlib import Path
from typing import Dict, List

from delfin.weddell.detectors.calibration_framework import (  # noqa: E402
    Anomaly,
    BondLenDetector,
    CalibrationCollector,
    MDistanceDetector,
    aggregate_recurring_patterns,
    attach_pair_types_to_hanomaly_jsonl,
    thresholds_from_yaml,
    thresholds_to_yaml,
)


# Detectors that participate in calibration (extensible — new detectors that
# implement `iter_measurements` are appended here).
DETECTOR_REGISTRY = [
    ("bondlen_calibrated",   BondLenDetector()),
    ("mdistance_calibrated", MDistanceDetector()),
]


def cmd_calibrate(args: argparse.Namespace) -> int:
    ref_dir = Path(args.reference_dir).resolve()
    out_path = Path(args.output).resolve()
    out_path.parent.mkdir(parents=True, exist_ok=True)

    print(f"[calibrate] reference: {ref_dir}", flush=True)
    files = sorted(ref_dir.glob("*.xyz"))
    print(f"[calibrate] {len(files)} reference files", flush=True)

    detectors_out: Dict[str, Dict[str, Dict]] = {}
    for det_name, det in DETECTOR_REGISTRY:
        print(f"[calibrate] running {det_name} ...", flush=True)
        col = det.calibrate(ref_dir, max_files=args.max_files)
        thr = col.compute_thresholds(
            percentile_low=args.percentile_low,
            percentile_high=args.percentile_high,
            min_samples=args.min_samples,
        )
        n_pairs_total = sum(len(v) for v in thr.values())
        n_meas = col.n_measurements()
        print(
            f"[calibrate]   {det_name}: n_meas={n_meas} "
            f"n_pair_distributions={col.n_pairs()} "
            f"n_pairs_passing_min_samples={n_pairs_total}",
            flush=True,
        )
        detectors_out[det_name] = thr

    metadata = {
        "date": _dt.date.today().isoformat(),
        "reference_dir": str(ref_dir),
        "csd_reference_n": len(files),
        "percentile_low": args.percentile_low,
        "percentile_high": args.percentile_high,
        "min_samples_per_pair": args.min_samples,
    }
    yaml_text = thresholds_to_yaml(metadata, detectors_out)
    out_path.write_text(yaml_text)
    print(f"[calibrate] wrote: {out_path}", flush=True)

    # Print top pairs by sample count for the headline metric
    print("\n[calibrate] Top calibrated pair_types (BondLenDetector):")
    bl = detectors_out.get("bondlen_calibrated", {}).get("bond_distance", {})
    rows = sorted(bl.items(), key=lambda kv: -kv[1]["n_samples"])[:10]
    for pair, stats in rows:
        print(
            f"  n={stats['n_samples']:5d}  mean={stats['mean']:.3f}  "
            f"std={stats['std']:.3f}  p_low={stats['p_low']:.3f}  "
            f"p_high={stats['p_high']:.3f}   {pair}"
        )
    return 0


def cmd_apply(args: argparse.Namespace) -> int:
    yaml_path = Path(args.apply).resolve()
    target = Path(args.target).resolve()
    out_path = Path(args.output).resolve()
    out_path.parent.mkdir(parents=True, exist_ok=True)

    yaml_text = yaml_path.read_text()
    metadata, detectors = thresholds_from_yaml(yaml_text)
    print(f"[apply] loaded thresholds: date={metadata.get('date')} "
          f"n_meta={len(metadata)} n_detectors={len(detectors)}", flush=True)

    if target.is_file() and target.suffix == ".xyz":
        files = [target]
    else:
        files = sorted(target.glob("*.xyz"))
    if args.max_files:
        files = files[: args.max_files]
    print(f"[apply] target: {target}  ({len(files)} files)", flush=True)

    all_anom: List[Anomaly] = []
    for det_name, det in DETECTOR_REGISTRY:
        thr_for_det = detectors.get(det_name, {}).get(det.metric, {})
        if not thr_for_det:
            print(f"[apply] no thresholds for {det_name}/{det.metric}, skip")
            continue
        for f in files:
            anom = det.detect_with_calibration(
                f, thr_for_det, z_score_flag=args.z_flag,
            )
            all_anom.extend(anom)
        print(f"[apply]   {det_name}: {len([a for a in all_anom if a.detector == det_name])} anomalies", flush=True)

    # Optional: also re-tag find_h_anomaly's JSONL output if present
    h_jsonl = target.parent / f"{target.name}_hanomaly.jsonl"
    if h_jsonl.exists() and "bondlen_calibrated" in detectors:
        h_thr = detectors["bondlen_calibrated"].get("bond_distance", {})
        h_anom = attach_pair_types_to_hanomaly_jsonl(h_jsonl, target, h_thr)
        all_anom.extend(h_anom)
        print(f"[apply]   h_anomaly_calibrated: {len(h_anom)} re-classified BOND_LEN", flush=True)

    # Write JSONL
    with out_path.open("w") as out:
        for a in all_anom:
            out.write(json.dumps(a.__dict__) + "\n")
    print(f"[apply] wrote {len(all_anom)} anomalies -> {out_path}", flush=True)

    # Aggregate top recurring patterns
    top = aggregate_recurring_patterns(all_anom, top_k=args.top_k)
    print(f"\n[apply] Top {len(top)} recurring violations:")
    for i, row in enumerate(top, 1):
        print(
            f"  {i:2d}. {row['pattern']}\n"
            f"      count={row['count']:5d}  files={row['n_files']:4d}  "
            f"mean_z={row['mean_z']:.2f}  max_z={row['max_z']:.2f}  "
            f"sum_z={row['total_severity']}"
        )
    pat_path = out_path.with_suffix(".patterns.json")
    pat_path.write_text(json.dumps(top, indent=2))
    print(f"[apply] wrote pattern summary -> {pat_path}", flush=True)
    return 0


def main(argv=None) -> int:
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = p.add_subparsers(dest="mode", required=False)

    # Backward-compat: also allow flag-based invocation without subcommand
    p.add_argument("--reference-dir", help="CSD reference XYZ dir (calibrate mode)")
    p.add_argument("--apply", help="YAML config to apply (apply mode)")
    p.add_argument("--target", help="Target XYZ archive (apply mode)")
    p.add_argument("--output", required=True, help="Output (YAML for calibrate, JSONL for apply)")
    p.add_argument("--percentile-low", type=float, default=5.0)
    p.add_argument("--percentile-high", type=float, default=99.0)
    p.add_argument("--min-samples", type=int, default=20)
    p.add_argument("--max-files", type=int, default=0,
                   help="Limit reference/target files for fast iteration; 0 = all")
    p.add_argument("--z-flag", type=float, default=3.0)
    p.add_argument("--top-k", type=int, default=20)

    args = p.parse_args(argv)
    if args.max_files == 0:
        args.max_files = None

    if args.apply:
        if not args.target:
            p.error("--apply requires --target")
        return cmd_apply(args)
    if args.reference_dir:
        return cmd_calibrate(args)

    p.error("Either --reference-dir (calibrate) or --apply+--target (apply) required")
    return 2


if __name__ == "__main__":
    sys.exit(main())
