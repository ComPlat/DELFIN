#!/usr/bin/env python
"""Distinct-isomer / duplicate-frame detector for multi-frame XYZ files.

CONFIRMED BLINDSPOT (User-eye 2026-06-15)
-----------------------------------------
Every existing battery metric (isomer_coverage, polya_completeness,
conformational, ...) counts FRAMES, not DISTINCT structures.  When the
generator emits the same geometry twice (e.g. one system: frame 1==2,
3==4, 5==6 -> 6 raw frames but only 3 distinct), nothing flags it.  The
"isomer count" / "conformer coverage" looks fuller than it really is —
duplicate frames pad the count and MASK incomplete distinct-isomer
coverage.  This detector measures completeness HONESTLY: distinct
structures after dedup, not frame-padded counts.

What it does
------------
For each multi-frame XYZ file:
  * parse ALL frames (reusing parse_multiframe_xyz);
  * compute pairwise structural similarity as heavy-atom Kabsch RMSD
    (best-fit alignment removes translation + rotation; the metal-centred
    TMC needs no special handling because Kabsch centres on the heavy-atom
    centroid which, for a single-metal complex, sits on/near the metal);
  * classify each frame-pair DUPLICATE (RMSD <= threshold => same
    structure) vs DISTINCT (conformer or isomer => above it);
  * collapse duplicates with single-linkage clustering (transitive:
    A~B, B~C => one cluster) -> the DISTINCT count.

Per file we report raw frame-count, distinct count, % duplicate
(= 1 - distinct/raw).

RMSD threshold + justification (HONEST)
---------------------------------------
``DUP_RMSD_THR_A = 0.15`` Angstrom heavy-atom RMSD is the headline
"same-structure" cutoff, but the duplicate population is two-tiered and
the second tier is genuinely threshold-sensitive — so we report BOTH:

  TIER 1 — EXACT re-emissions (``STRICT_RMSD_THR_A = 0.02`` A).
    These are the unambiguous bug: the generator wrote the same geometry
    twice.  That system (frame 1==2 / 3==4 / 5==6) lands at ~1e-3 A, ~200x
    below 0.02 A; its true DISTINCT pairs are 2.5-4.7 A, i.e. >100x
    above.  Measured over a smoke pool, ~46% of all "duplicate-ish"
    (<=0.30 A) pairs are <=0.01 A — a sharp exact-copy spike.  The strict
    count is essentially threshold-INDEPENDENT and is the defensible
    "padding" number.

  TIER 2 — near-duplicate conformers (0.02 .. 0.15 A).
    Between the exact spike and ~0.30 A there is NO empty gap: duplicate-
    pair RMSDs form a continuum (smoke pool: 46% <=0.01, 62% <=0.10, 70%
    <=0.15, 100% <=0.30).  These are tiny conformational wiggles (a
    terminal group rotated a few degrees) that are arguably the SAME
    structure but not byte-identical.  Folding them in at 0.15 A is a
    defensible "same to within optimiser noise" call, but the headline
    %duplicate is therefore mildly threshold-dependent (smoke pool:
    22.4% at 0.10 A -> 24.3% at 0.15 A -> 28.8% at 0.30 A).  We expose
    ``--rmsd-thr`` and also emit the strict (Tier-1) numbers so a reader
    can separate the unambiguous re-emission padding from the soft tail.

A genuinely DISTINCT conformer / binding-mode isomer still moves atoms by
whole Angstroms (median nearest-distinct-pair RMSD ~1.5 A on the smoke
pool), so neither threshold ever merges a real isomer.

Output
------
Per-file JSON record -> ``<archive>_isomerdedup.jsonl`` and an aggregate
table on stdout (matching the find_h_clash / find_frame_consistency
convention).

Honest caveats
--------------
  * ORDERED RMSD only — frames of one DELFIN molecule share atom order, so
    no permutation search is needed (cheap + exact for this data).  If two
    frames carried the SAME geometry under a DIFFERENT atom permutation
    (label swap of symmetry-equivalent atoms) this detector would call
    them DISTINCT.  That is conservative: it can only UNDER-count
    duplicates, never over-count them, so the reported %duplicate is a
    lower bound on padding.
  * Heavy-atom only (H excluded) — H positions are noisy and a pure
    H-rotation (e.g. methyl spin) is not a chemically distinct isomer, so
    excluding H is the chemically correct similarity basis.  Frames that
    differ ONLY in H placement are (correctly) treated as duplicates.
  * Mixed atom-count / element-list frames (a frame-consistency violation)
    are treated as automatically DISTINCT from mismatching frames (cannot
    align) and counted separately via ``n_uncomparable_pairs``.

Usage
-----
    python find_isomer_dedup.py <archive_dir>
    python find_isomer_dedup.py <archive_dir> --sample 500
    python find_isomer_dedup.py <archive_dir> --output /path/out.jsonl
    python find_isomer_dedup.py <archive_dir> --rmsd-thr 0.2
"""
from __future__ import annotations

import argparse
import json
import random
import sys
from itertools import combinations
from pathlib import Path
from typing import Dict, List, Tuple

import numpy as np

from delfin.weddell.detectors.find_triangle_h import parse_multiframe_xyz  # noqa: E402

# Same-structure threshold (heavy-atom Kabsch RMSD, Angstrom).  See module
# docstring for the calibration rationale.
DUP_RMSD_THR_A = 0.15
# Strict EXACT-re-emission threshold (Tier 1): the unambiguous "wrote the same
# geometry twice" bug, essentially threshold-independent.
STRICT_RMSD_THR_A = 0.02


def _heavy_coords(atoms: List[Tuple[str, float, float, float]]):
    """Return (element_tuple, Nx3 ndarray) of heavy atoms (H excluded)."""
    elems: List[str] = []
    xyz: List[Tuple[float, float, float]] = []
    for sym, x, y, z in atoms:
        if sym == "H" or sym == "D":
            continue
        elems.append(sym)
        xyz.append((x, y, z))
    if not xyz:
        return tuple(), np.empty((0, 3))
    return tuple(elems), np.asarray(xyz, dtype=float)


def kabsch_rmsd(a: np.ndarray, b: np.ndarray) -> float:
    """Best-fit (translation + optimal-rotation) RMSD between two ordered
    point sets.  Returns +inf on shape mismatch / empty input."""
    if a.shape != b.shape or a.size == 0:
        return float("inf")
    ac = a - a.mean(axis=0)
    bc = b - b.mean(axis=0)
    h = ac.T @ bc
    try:
        u, _, vt = np.linalg.svd(h)
    except np.linalg.LinAlgError:
        return float("inf")
    d = np.sign(np.linalg.det(vt.T @ u.T))
    diag = np.diag([1.0, 1.0, d])
    r = vt.T @ diag @ u.T
    bc_rot = bc @ r.T
    diff = ac - bc_rot
    return float(np.sqrt((diff * diff).sum() / a.shape[0]))


def _cluster(n: int, dup_pairs: List[Tuple[int, int]]) -> List[List[int]]:
    """Single-linkage (transitive) clustering of indices 0..n-1 given the
    set of index-pairs deemed duplicates."""
    parent = list(range(n))

    def find(i: int) -> int:
        while parent[i] != i:
            parent[i] = parent[parent[i]]
            i = parent[i]
        return i

    for i, j in dup_pairs:
        ri, rj = find(i), find(j)
        if ri != rj:
            parent[max(ri, rj)] = min(ri, rj)
    clusters: Dict[int, List[int]] = {}
    for i in range(n):
        clusters.setdefault(find(i), []).append(i)
    return [sorted(v) for v in clusters.values()]


def analyze_file(path: Path, rmsd_thr: float = DUP_RMSD_THR_A,
                 strict_thr: float = STRICT_RMSD_THR_A) -> dict:
    """Per-file dedup record.

    Keys:
      file:                   filename
      n_frames:               raw frame count
      n_distinct:             distinct-structure count (headline threshold)
      n_duplicate_frames:     n_frames - n_distinct (redundant frames)
      pct_duplicate:          100 * (1 - n_distinct / n_frames)
      has_duplicate:          bool (any duplicate at headline threshold)
      duplicate_clusters:     list of frame-index lists with >1 member (headline)
      max_dup_cluster_size:   size of largest duplicate cluster (headline)
      n_distinct_strict:      distinct count at the STRICT exact-copy threshold
                              (Tier 1; essentially threshold-independent)
      n_duplicate_frames_strict / pct_duplicate_strict:
                              same, at the strict threshold
      has_duplicate_strict:   bool (any EXACT re-emission)
      n_uncomparable_pairs:   pairs that could not be aligned (atom/elem mismatch)
      min_distinct_rmsd:      smallest RMSD still classed DISTINCT at headline thr
                              (proximity of threshold to real data; None if <2
                              distinct structures)
    """
    frames = list(parse_multiframe_xyz(path))
    n = len(frames)
    rec: Dict = {
        "file": path.name,
        "n_frames": n,
        "n_distinct": n,
        "n_duplicate_frames": 0,
        "pct_duplicate": 0.0,
        "has_duplicate": False,
        "duplicate_clusters": [],
        "max_dup_cluster_size": 1,
        "n_distinct_strict": n,
        "n_duplicate_frames_strict": 0,
        "pct_duplicate_strict": 0.0,
        "has_duplicate_strict": False,
        "n_uncomparable_pairs": 0,
        "min_distinct_rmsd": None,
    }
    if n == 0:
        rec["n_distinct"] = 0
        rec["n_distinct_strict"] = 0
        rec["zero_frames"] = True
        return rec
    if n == 1:
        return rec

    heavy = [_heavy_coords(atoms) for _, atoms in frames]

    n_uncomparable = 0
    min_distinct_rmsd = None
    dup_pairs: List[Tuple[int, int]] = []          # headline threshold
    dup_pairs_strict: List[Tuple[int, int]] = []   # strict (exact) threshold
    for i, j in combinations(range(n), 2):
        ei, ci = heavy[i]
        ej, cj = heavy[j]
        if ei != ej or ci.shape != cj.shape or ci.size == 0:
            # element-list / atom-count mismatch -> cannot align -> DISTINCT
            n_uncomparable += 1
            continue
        r = kabsch_rmsd(ci, cj)
        if r <= rmsd_thr:
            dup_pairs.append((i, j))
        else:
            if min_distinct_rmsd is None or r < min_distinct_rmsd:
                min_distinct_rmsd = r
        if r <= strict_thr:
            dup_pairs_strict.append((i, j))

    cluster_lists = _cluster(n, dup_pairs)
    n_distinct = len(cluster_lists)
    dup_clusters = sorted(
        (c for c in cluster_lists if len(c) > 1), key=lambda c: (-len(c), c)
    )
    strict_lists = _cluster(n, dup_pairs_strict)
    n_distinct_strict = len(strict_lists)

    rec["n_distinct"] = n_distinct
    rec["n_duplicate_frames"] = n - n_distinct
    rec["pct_duplicate"] = round(100.0 * (1.0 - n_distinct / n), 3)
    rec["has_duplicate"] = bool(dup_clusters)
    rec["duplicate_clusters"] = dup_clusters
    rec["max_dup_cluster_size"] = (
        max((len(c) for c in cluster_lists), default=1)
    )
    rec["n_distinct_strict"] = n_distinct_strict
    rec["n_duplicate_frames_strict"] = n - n_distinct_strict
    rec["pct_duplicate_strict"] = round(100.0 * (1.0 - n_distinct_strict / n), 3)
    rec["has_duplicate_strict"] = n_distinct_strict < n
    rec["n_uncomparable_pairs"] = n_uncomparable
    rec["min_distinct_rmsd"] = (
        round(min_distinct_rmsd, 4) if min_distinct_rmsd is not None else None
    )
    return rec


def scan_archive(arch_dir: Path, sample: int = 0, seed: int = 0,
                 rmsd_thr: float = DUP_RMSD_THR_A,
                 out_path: Path | None = None) -> dict:
    files = [f for f in arch_dir.glob("*.xyz") if f.stat().st_size > 0]
    files.sort()
    n_total_files = len(files)
    if sample and sample < n_total_files:
        rng = random.Random(seed)
        files = sorted(rng.sample(files, sample))

    if out_path is None:
        out_path = arch_dir.parent / f"{arch_dir.name}_isomerdedup.jsonl"

    n_files = 0
    sum_frames = 0
    sum_distinct = 0
    sum_dup_frames = 0
    sum_distinct_strict = 0
    sum_dup_frames_strict = 0
    n_files_with_dup = 0
    n_files_with_dup_strict = 0
    n_multiframe_files = 0
    top_offenders: List[Tuple[str, int, int, float]] = []

    with out_path.open("w") as out:
        for f in files:
            rec = analyze_file(f, rmsd_thr=rmsd_thr)
            out.write(json.dumps(rec) + "\n")
            n_files += 1
            nf = rec["n_frames"]
            nd = rec["n_distinct"]
            sum_frames += nf
            sum_distinct += nd
            sum_dup_frames += rec["n_duplicate_frames"]
            sum_distinct_strict += rec["n_distinct_strict"]
            sum_dup_frames_strict += rec["n_duplicate_frames_strict"]
            if nf > 1:
                n_multiframe_files += 1
            if rec["has_duplicate"]:
                n_files_with_dup += 1
                top_offenders.append((f.name, nf, nd, rec["pct_duplicate"]))
            if rec["has_duplicate_strict"]:
                n_files_with_dup_strict += 1

    # %duplicate computed over the frame pool (frame-weighted): the headline
    # "how much of the isomer count is duplicate padding".
    pct_duplicate = round(100.0 * sum_dup_frames / max(1, sum_frames), 3)
    pct_files_with_dup = round(100.0 * n_files_with_dup / max(1, n_files), 3)
    pct_multiframe_files_with_dup = round(
        100.0 * n_files_with_dup / max(1, n_multiframe_files), 3
    )
    pct_duplicate_strict = round(
        100.0 * sum_dup_frames_strict / max(1, sum_frames), 3)
    top_offenders.sort(key=lambda t: (-t[3], -t[1], t[0]))

    return {
        "archive": str(arch_dir),
        "n_files": n_files,
        "n_total_files": n_total_files,
        "n_multiframe_files": n_multiframe_files,
        "rmsd_thr_A": rmsd_thr,
        "strict_rmsd_thr_A": STRICT_RMSD_THR_A,
        "dedup_total_frames": sum_frames,
        "dedup_total_distinct": sum_distinct,
        "dedup_total_duplicate_frames": sum_dup_frames,
        "dedup_mean_frames": round(sum_frames / max(1, n_files), 4),
        "dedup_mean_distinct": round(sum_distinct / max(1, n_files), 4),
        "dedup_pct_duplicate": pct_duplicate,
        "dedup_n_files_with_dup": n_files_with_dup,
        "dedup_pct_files_with_dup": pct_files_with_dup,
        "dedup_pct_multiframe_files_with_dup": pct_multiframe_files_with_dup,
        # strict (Tier-1, exact re-emission) — threshold-independent padding
        "dedup_total_distinct_strict": sum_distinct_strict,
        "dedup_total_duplicate_frames_strict": sum_dup_frames_strict,
        "dedup_pct_duplicate_strict": pct_duplicate_strict,
        "dedup_n_files_with_dup_strict": n_files_with_dup_strict,
        "top_offenders": top_offenders[:25],
        "jsonl_path": str(out_path),
    }


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("archives", nargs="+")
    ap.add_argument("--sample", type=int, default=0)
    ap.add_argument("--seed", type=int, default=0)
    ap.add_argument("--rmsd-thr", type=float, default=DUP_RMSD_THR_A,
                    help=f"same-structure heavy-atom RMSD threshold (A), "
                         f"default {DUP_RMSD_THR_A}")
    ap.add_argument("--output", type=str, default=None,
                    help="explicit JSONL output path (single-archive only)")
    args = ap.parse_args()

    rows = []
    for arc in args.archives:
        p = Path(arc)
        if not p.is_dir():
            print(f"WARN: skip {arc}", file=sys.stderr)
            continue
        out_path = Path(args.output) if (args.output and len(args.archives) == 1) else None
        rows.append(scan_archive(
            p, sample=args.sample, seed=args.seed,
            rmsd_thr=args.rmsd_thr, out_path=out_path,
        ))

    print(f"\n{'archive':<50} {'files':>6} {'mf':>5} {'frames':>7} "
          f"{'distinct':>8} {'%dup':>7} {'%dupX':>7} {'fdup%':>7}")
    for r in rows:
        print(
            f"{Path(r['archive']).name:<50} {r['n_files']:>6} "
            f"{r['n_multiframe_files']:>5} "
            f"{r['dedup_total_frames']:>7} {r['dedup_total_distinct']:>8} "
            f"{r['dedup_pct_duplicate']:>6.2f}% "
            f"{r['dedup_pct_duplicate_strict']:>6.2f}% "
            f"{r['dedup_pct_files_with_dup']:>6.2f}%"
        )
    print("  (%dup=headline @thr, %dupX=strict exact-copy @0.02A, "
          "fdup%=files-with-any-duplicate)")
    print()
    for r in rows:
        if r["top_offenders"]:
            print(f"=== {Path(r['archive']).name} top duplicate offenders "
                  f"(file: raw->distinct, %dup) ===")
            for name, nf, nd, pct in r["top_offenders"][:25]:
                print(f"  {name:<55} {nf:>3} -> {nd:<3} ({pct:.1f}%)")
    return 0


if __name__ == "__main__":
    sys.exit(main())
