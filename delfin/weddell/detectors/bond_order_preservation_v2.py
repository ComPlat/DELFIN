#!/usr/bin/env python3
"""F27 v2 — Bond-Order Preservation detector with TMC pre-filter.

Wraps ``bond_order_preservation.py`` with a TMC (transition-metal complex)
pre-filter that emits ``SKIPPED_TMC`` records for any XYZ whose first frame
contains a metal atom.

Rationale (Welle-5f-P, 2026-05-16)
----------------------------------
- RDKit's ``DetermineBonds`` (xyz2mol) chokes on dative / charged
  organometallic SMILES, producing meaningless "fraction_correct_order"
  scores (e.g. 18.75% for a perfectly built Ir(ppy)2(acac) — the dative
  bonds simply cannot round-trip through xyz2mol).
- ~98% of TMC archives are transition-metal complexes; running the slow
  perception path on them wastes wall-time (~30 s/task × tens of stuck
  tasks per pool) and biases the aggregate downward.
- The metric is genuinely informative on **organic-only** fragments —
  for those we still defer to v1.

v2 behaviour
------------
1. For each XYZ file: read first frame's element list. If any element is
   a metal (see ``_METAL_Z`` mirror of v1) → emit one JSONL record
   ``{"file": ..., "status": "SKIPPED_TMC"}`` and skip RDKit.
2. For non-TMC files: defer to v1's ``_process_one_file`` (same metric,
   same aggregation).
3. Per-task timeout reduced from 30 s → 10 s by default
   (``--per-task-timeout-s``) since organic fragments perceive fast.
4. Aggregate output table preserves v1's column layout for downstream
   ``run_all_detectors.py`` parsing compatibility.  ``SKIPPED_TMC``
   files are counted under ``n_files_skipped_tmc`` (a new column) and
   excluded from the percentage denominators.

Universal — element-symbols only, no SMILES / refcode hardcodes.
"""
from __future__ import annotations

import argparse
import json
import multiprocessing as _mp
import os
import random
import sys
import time as _time
from collections import Counter, defaultdict
from pathlib import Path
from typing import Dict, List, Optional, Tuple

_SCRIPTS_DIR = Path(__file__).resolve().parent

# Defer-import v1 to keep CLI snappy when only --help is requested.
from delfin.weddell.detectors import bond_order_preservation as _v1  # noqa: E402
from delfin.weddell import _config  # noqa: E402


def _first_frame_elements(path: Path, max_atoms: int = 2000) -> List[str]:
    """Read element symbols of the first frame without parsing coords.

    Returns [] on any parse error (treated as non-TMC; will fall through
    to v1 which has its own robust parser).
    """
    try:
        with open(path) as fh:
            line = fh.readline().strip()
            if not line:
                return []
            try:
                n_atoms = int(line)
            except ValueError:
                return []
            if n_atoms <= 0 or n_atoms > max_atoms:
                return []
            fh.readline()  # comment line
            syms: List[str] = []
            for _ in range(n_atoms):
                parts = fh.readline().split()
                if not parts:
                    break
                syms.append(parts[0])
            return syms
    except (OSError, UnicodeDecodeError):
        return []


def _has_metal(path: Path) -> bool:
    syms = _first_frame_elements(path)
    if not syms:
        return False
    pt = _v1.Chem.GetPeriodicTable()
    for s in syms:
        try:
            z = pt.GetAtomicNumber(s)
        except Exception:
            continue
        if _v1._is_metal_z(z):
            return True
    return False


def _skipped_tmc_record(fpath: Path) -> Dict:
    """JSONL placeholder for a TMC-skipped file (schema parallel to v1)."""
    return {
        "file": fpath.name,
        "status": "SKIPPED_TMC",
        "class": _v1.class_of(fpath.name, ""),
        "records": [{
            "file": fpath.name,
            "status": "SKIPPED_TMC",
            "reason": "transition-metal complex — xyz2mol perception "
                      "unreliable on dative/charged organometallic SMILES",
        }],
        "sums": {},
        "sum_correct": 0,
        "sum_total_exp": 0,
        "n_frames": 0,
        "n_perception_fail": 0,
    }


def scan_archive_v2(archive_dir: Path,
                    lookup: Dict[str, str],
                    sample: int,
                    seed: int,
                    max_frames_per_file: int,
                    workers: int = 1,
                    per_task_timeout_s: int = 10,
                    skip_tmc: bool = True) -> Dict:
    """v2 scanner — pre-filters TMC files before subprocess perception."""
    files = sorted(f for f in archive_dir.glob("*.xyz")
                   if f.stat().st_size > 0)
    n_total = len(files)
    if sample and sample < n_total:
        rng = random.Random(seed)
        files = rng.sample(files, sample)

    out_path = archive_dir.parent / f"{archive_dir.name}_bondorder.jsonl"

    # --- Phase 1: TMC pre-filter ---------------------------------------
    tmc_files: List[Path] = []
    organic_files: List[Path] = []
    if skip_tmc:
        for f in files:
            (tmc_files if _has_metal(f) else organic_files).append(f)
    else:
        organic_files = files

    # --- Phase 2: defer to v1 for non-TMC files ------------------------
    # We piggy-back on v1's worker logic via direct call to scan_archive.
    # To avoid re-globbing the full dir, we delegate by writing TMC
    # placeholders directly + invoking v1 only on the organic subset
    # using a temp filtered directory listing.

    # Build per-file SMILES lookup map up front (cheap header scan).
    org_tasks: List[Tuple[str, Optional[str]]] = [
        (str(f), _v1._resolve_smiles(f, lookup)) for f in organic_files
    ]

    n_files_done = 0
    n_files_unmapped = 0
    n_files_skipped_tmc = len(tmc_files)
    n_perception_fail = 0
    n_frames = 0
    sums: Dict[str, int] = defaultdict(int)
    per_class: Dict[str, Dict[str, int]] = defaultdict(lambda: {
        "n_frames": 0, "sum_correct": 0, "sum_total_exp": 0,
        "sum_perception_fail": 0, "n_files_skipped_tmc": 0,
    })

    def _accumulate(file_out: Dict) -> None:
        nonlocal n_files_done, n_files_unmapped, n_perception_fail, n_frames
        st = file_out.get("status")
        if st in ("unmapped", "parse_failed"):
            n_files_unmapped += 1
        elif st == "SKIPPED_TMC":
            pass  # already counted in n_files_skipped_tmc
        else:
            n_files_done += 1
        n_perception_fail += file_out.get("n_perception_fail", 0)
        n_frames += file_out.get("n_frames", 0)
        cls = file_out.get("class", "sigma")
        per_class[cls]["n_frames"] += file_out.get("n_frames", 0)
        per_class[cls]["sum_correct"] += file_out.get("sum_correct", 0)
        per_class[cls]["sum_total_exp"] += file_out.get("sum_total_exp", 0)
        per_class[cls]["sum_perception_fail"] += file_out.get(
            "n_perception_fail", 0)
        if st == "SKIPPED_TMC":
            per_class[cls]["n_files_skipped_tmc"] += 1
        for k, v in file_out.get("sums", {}).items():
            sums[k] += v

    with open(out_path, "w") as out:
        # Emit TMC placeholders first.
        for f in tmc_files:
            rec = _skipped_tmc_record(f)
            for r in rec["records"]:
                out.write(json.dumps(r) + "\n")
            _accumulate(rec)

        # Process organic files (v1's logic, slimmed: we always parallelize
        # if workers > 1 and use the same per-task-timeout placeholder).
        if not org_tasks:
            pass
        elif workers <= 1:
            for fpath_str, smi in org_tasks:
                file_out = _v1._process_one_file(
                    fpath_str, smi, max_frames_per_file)
                for r in file_out["records"]:
                    out.write(json.dumps(r) + "\n")
                _accumulate(file_out)
        else:
            ctx = _mp.get_context("fork")
            batch_size = max(1, workers * 8)
            i = 0
            n_tasks = len(org_tasks)
            while i < n_tasks:
                chunk = org_tasks[i:i + batch_size]
                proc = min(workers, len(chunk))
                pool = ctx.Pool(processes=proc, maxtasksperchild=1)
                try:
                    submissions = []
                    for k in range(len(chunk)):
                        ar = pool.apply_async(
                            _v1._process_one_file,
                            args=(chunk[k][0], chunk[k][1],
                                  max_frames_per_file))
                        submissions.append((k, ar, _time.time()))
                    pending = list(submissions)
                    while pending:
                        next_pending = []
                        progress = False
                        for k, ar, t_start in pending:
                            if ar.ready():
                                progress = True
                                try:
                                    file_out = ar.get(timeout=0)
                                except Exception as exc:
                                    file_out = {
                                        "file": Path(chunk[k][0]).name,
                                        "records": [{
                                            "file": Path(chunk[k][0]).name,
                                            "error": f"worker: {exc}",
                                        }],
                                        "sums": {}, "sum_correct": 0,
                                        "sum_total_exp": 0, "n_frames": 0,
                                        "n_perception_fail": 0,
                                        "status": "parse_failed",
                                        "class": _v1.class_of(
                                            Path(chunk[k][0]).name,
                                            chunk[k][1] or ""),
                                    }
                                for r in file_out["records"]:
                                    out.write(json.dumps(r) + "\n")
                                _accumulate(file_out)
                            elif (_time.time() - t_start) > per_task_timeout_s:
                                progress = True
                                file_out = {
                                    "file": Path(chunk[k][0]).name,
                                    "records": [{
                                        "file": Path(chunk[k][0]).name,
                                        "error": f"timeout after "
                                                 f"{per_task_timeout_s}s",
                                    }],
                                    "sums": {}, "sum_correct": 0,
                                    "sum_total_exp": 0, "n_frames": 0,
                                    "n_perception_fail": 1,
                                    "status": "parse_failed",
                                    "class": _v1.class_of(
                                        Path(chunk[k][0]).name,
                                        chunk[k][1] or ""),
                                }
                                for r in file_out["records"]:
                                    out.write(json.dumps(r) + "\n")
                                _accumulate(file_out)
                            else:
                                next_pending.append((k, ar, t_start))
                        pending = next_pending
                        if pending and not progress:
                            _time.sleep(0.1)
                finally:
                    try:
                        pool.terminate()
                    except Exception:
                        pass
                    try:
                        pool.join()
                    except Exception:
                        pass
                i += batch_size

    # --- Aggregate (identical schema to v1) ----------------------------
    total_exp = (sums["n_aromatic_expected"] + sums["n_double_expected"] +
                 sums["n_triple_expected"] + sums["n_single_expected"])
    total_correct = sums["n_bonds_correct_order"]
    pct_correct = (100.0 * total_correct / total_exp) if total_exp else 0.0
    pct_wrong_order = ((100.0 * sums["n_bonds_wrong_order"] / total_exp)
                       if total_exp else 0.0)

    def per_order_pct(order: str) -> float:
        exp = sums[f"n_{order}_expected"]
        cor = sums[f"n_{order}_correct"]
        return (100.0 * cor / exp) if exp else 0.0

    cls_summary = {}
    for cls, d in per_class.items():
        pct = ((100.0 * d["sum_correct"] / d["sum_total_exp"])
               if d["sum_total_exp"] else 0.0)
        cls_summary[cls] = {
            "n_frames": d["n_frames"],
            "pct_bonds_correct_order": round(pct, 2),
            "n_perception_fail": d["sum_perception_fail"],
            "n_files_skipped_tmc": d["n_files_skipped_tmc"],
        }

    # COVERAGE-HOLE DISCLOSURE (blindspot fix 2026-06-12): pct_bonds_correct_order
    # is computed ONLY over the organic (non-TMC) files that RDKit could perceive.
    # In a typical TMC archive ~98% of files are SKIPPED_TMC, so the headline
    # describes a ~2% remainder.  Surface the skipped fraction + the actual
    # coverage fraction prominently so the headline is never read as the whole
    # archive's bond-order quality.  (TMC bond sanity lives in find_tmc_bond_sanity.)
    pct_files_skipped_tmc = round(100.0 * n_files_skipped_tmc / max(1, n_total), 2)
    coverage_fraction = round(n_files_done / max(1, n_total), 4)
    return {
        "archive": str(archive_dir),
        "n_files_done": n_files_done,
        "n_files_unmapped": n_files_unmapped,
        "n_files_skipped_tmc": n_files_skipped_tmc,
        "pct_files_skipped_tmc": pct_files_skipped_tmc,
        "coverage_fraction": coverage_fraction,
        "n_files_total": n_total,
        "n_frames": n_frames,
        "n_perception_fail": n_perception_fail,
        "pct_bonds_correct_order": round(pct_correct, 2),
        "pct_bonds_wrong_order": round(pct_wrong_order, 2),
        "pct_aromatic_correct": round(per_order_pct("aromatic"), 2),
        "pct_double_correct": round(per_order_pct("double"), 2),
        "pct_triple_correct": round(per_order_pct("triple"), 2),
        "pct_single_correct": round(per_order_pct("single"), 2),
        "per_class": cls_summary,
        "jsonl_path": str(out_path),
    }


def main() -> int:
    ap = argparse.ArgumentParser(
        description="F27 v2 Bond-Order Preservation detector "
                    "(TMC-skipping wrapper around v1)")
    ap.add_argument("archives", nargs="+",
                    help="One or more <archive>/<run> dirs")
    ap.add_argument("--sample", type=int, default=200,
                    help="Random N files (0 = all)")
    ap.add_argument("--seed", type=int, default=0)
    ap.add_argument("--max-frames-per-file", type=int, default=4)
    ap.add_argument("--pool-files", default="",
                    help="Comma-sep SMILES pool files (LABEL|SMILES); "
                         "default: WEDDELL_SMILES_POOL")
    ap.add_argument("--workers", type=int, default=0,
                    help="Parallel worker processes "
                         "(0 = auto = min(cpu, 16))")
    ap.add_argument("--per-task-timeout-s", type=int, default=10,
                    help="Per-organic-file perception timeout (default 10s; "
                         "v1 used 30s). TMC files are skipped entirely.")
    ap.add_argument("--no-skip-tmc", action="store_true",
                    help="Disable TMC pre-filter — fall back to v1 behaviour. "
                         "Useful for forensics on organic-fragment scoring.")
    args = ap.parse_args()

    if args.workers == 0:
        try:
            n_cpu = os.cpu_count() or 4
        except Exception:
            n_cpu = 4
        args.workers = max(1, min(n_cpu, 16))

    if args.pool_files:
        pool_files = [Path(p) for p in args.pool_files.split(",")]
    else:
        pool = _config.smiles_pool()
        if not pool:
            print("ERROR: no SMILES pool: pass --pool-files or set "
                  "WEDDELL_SMILES_POOL", file=sys.stderr)
            return 2
        pool_files = [Path(pool)]
    lookup = _v1.load_pool(pool_files)
    print(f"loaded {len(lookup)} label->SMILES mappings", file=sys.stderr)

    rows: List[Dict] = []
    for arc in args.archives:
        path = Path(arc)
        if not path.is_dir():
            print(f"WARN: {arc} not a dir", file=sys.stderr)
            continue
        stats = scan_archive_v2(
            path, lookup,
            sample=args.sample, seed=args.seed,
            max_frames_per_file=args.max_frames_per_file,
            workers=args.workers,
            per_task_timeout_s=args.per_task_timeout_s,
            skip_tmc=(not args.no_skip_tmc),
        )
        rows.append(stats)

    # Header / row format MUST match v1 byte-for-byte so that
    # run_all_detectors.py's _parse_aggregate_table_row("%bond_ok") with
    # negative indexing (cols[-1] = percep_fail) continues to work.
    # The skip_tmc count is emitted on a SEPARATE annotation line above
    # the table — easy for humans to read, invisible to v1's parser.
    print()
    for r in rows:
        print(f"# {Path(r['archive']).name}: "
              f"skipped_tmc={r['n_files_skipped_tmc']} of "
              f"{r['n_files_total']} total files")
    print(f"{'archive':<35} {'files':>6} {'frames':>7} "
          f"{'%bond_ok':>9} {'%wrong':>8} "
          f"{'%arom':>7} {'%dbl':>6} {'%trp':>6} {'%sgl':>6} "
          f"{'percep_fail':>12}")
    for r in rows:
        print(f"{Path(r['archive']).name:<35} "
              f"{r['n_files_done']:>6} "
              f"{r['n_frames']:>7} "
              f"{r['pct_bonds_correct_order']:>8.2f}% "
              f"{r['pct_bonds_wrong_order']:>7.2f}% "
              f"{r['pct_aromatic_correct']:>6.2f}% "
              f"{r['pct_double_correct']:>5.2f}% "
              f"{r['pct_triple_correct']:>5.2f}% "
              f"{r['pct_single_correct']:>5.2f}% "
              f"{r['n_perception_fail']:>12}")

    return 0


if __name__ == "__main__":
    sys.exit(main())
