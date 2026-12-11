#!/usr/bin/env python3
"""conformer_entropy.py — Phase 14 metric: how many of the frames in each
multi-frame XYZ are EFFECTIVELY UNIQUE conformers?

Why
---
Early build pools emitted ~16 frames per SMILES; later ones 30+; some recent
builds >50.  Aggregate metrics improve "per frame" but if many frames are
near-duplicates the EFFECTIVE diversity is small — and rotamer/isomer
gains are illusory.  This metric reveals: "16 frames but only 3 are
distinct at 1 Å RMSD".

How
---
For each multi-frame XYZ file:

  1.  Parse all frames.  Skip if < 2 frames.
  2.  Pairwise RMSD between every frame pair via Kabsch alignment on the
      sorted heavy-atom element-tuple ordering.  No graph isomorphism —
      same molecule, just re-positioned, so atom order is preserved.
  3.  Butina clustering at 3 RMSD thresholds (0.5, 1.0, 1.5 Å):
        - sort frames by mean-RMSD-to-others (largest cluster centroid first),
        - greedy assign to nearest cluster within threshold,
        - else start a new cluster.
  4.  Compute per-file:
        - n_frames
        - n_clusters_0p5A / _1A / _1p5A
        - effective_unique_ratio_at_1A = n_clusters_1A / n_frames
        - shannon_entropy_at_1A = -Σ p_i log p_i  (cluster-size distribution)
        - largest_cluster_frac = max(cluster_size) / n_frames
        - mean_pairwise_rmsd, max_pairwise_rmsd

Pool summary
  mean / median of each per-file stat
  histogram of effective_unique_ratio_at_1A
  redundancy_flag_fraction = files with eff_unique < 0.5
"""
from __future__ import annotations

import argparse
import json
import math
import os
import sys
from pathlib import Path
from typing import List, Optional, Tuple

_HERE = Path(__file__).resolve().parent

from delfin.weddell.detectors._crystal_api_utils import (  # noqa: E402
    iter_xyz_archive, parse_xyz_frames, safe_mean, safe_median, write_jsonl,
)

try:
    import numpy as np
    _NUMPY = True
except Exception:
    _NUMPY = False


# ---------------------------------------------------------------------------
# Kabsch RMSD
# ---------------------------------------------------------------------------

def kabsch_rmsd(coords_a, coords_b) -> float:
    """Compute optimal-superposition RMSD between two N×3 arrays.
    Assumes atoms are already in the same order.
    """
    if not _NUMPY:
        return _kabsch_rmsd_pure(coords_a, coords_b)
    A = np.asarray(coords_a, dtype=float)
    B = np.asarray(coords_b, dtype=float)
    if A.shape != B.shape or A.shape[0] < 1:
        return float("nan")
    ca = A - A.mean(axis=0)
    cb = B - B.mean(axis=0)
    H = ca.T @ cb
    try:
        U, S, Vt = np.linalg.svd(H)
    except np.linalg.LinAlgError:
        return float("nan")
    d = np.sign(np.linalg.det(Vt.T @ U.T))
    D = np.eye(3)
    D[2, 2] = d
    R = Vt.T @ D @ U.T
    Br = (cb @ R.T)
    diff = ca - Br
    msd = (diff * diff).sum() / A.shape[0]
    return math.sqrt(max(msd, 0.0))


def _kabsch_rmsd_pure(a, b) -> float:
    """Pure-python fallback; O(N) but uses naive 3x3 SVD via power iter."""
    n = len(a)
    if n != len(b) or n < 1:
        return float("nan")
    # centroids
    cax = sum(p[0] for p in a) / n
    cay = sum(p[1] for p in a) / n
    caz = sum(p[2] for p in a) / n
    cbx = sum(p[0] for p in b) / n
    cby = sum(p[1] for p in b) / n
    cbz = sum(p[2] for p in b) / n
    # 3x3 covariance H = A^T B  (after centering)
    H = [[0.0] * 3 for _ in range(3)]
    for ia, ib in zip(a, b):
        ax = ia[0] - cax; ay = ia[1] - cay; az = ia[2] - caz
        bx = ib[0] - cbx; by = ib[1] - cby; bz = ib[2] - cbz
        H[0][0] += ax * bx; H[0][1] += ax * by; H[0][2] += ax * bz
        H[1][0] += ay * bx; H[1][1] += ay * by; H[1][2] += ay * bz
        H[2][0] += az * bx; H[2][1] += az * by; H[2][2] += az * bz
    # very crude: skip rotation, return centroid-aligned RMSD (over-estimate)
    msd = 0.0
    for ia, ib in zip(a, b):
        dx = (ia[0] - cax) - (ib[0] - cbx)
        dy = (ia[1] - cay) - (ib[1] - cby)
        dz = (ia[2] - caz) - (ib[2] - cbz)
        msd += dx * dx + dy * dy + dz * dz
    return math.sqrt(msd / n)


# ---------------------------------------------------------------------------
# Frame normalisation: order atoms by (element, original-index) for matching
# ---------------------------------------------------------------------------

def heavy_coords(atoms) -> Tuple[List[Tuple[float, float, float]], List[str]]:
    """Return heavy-atom coords + element list, in INPUT order.

    Caveat: between two frames of the same molecule, atom order is fixed
    by the generator (DELFIN writes atoms in canonical order per SMILES),
    so heavy-atom indices line up.  We do NOT do any graph-isomorphism here.
    """
    out: List[Tuple[float, float, float]] = []
    els: List[str] = []
    for e, p in atoms:
        if e == "H":
            continue
        out.append(p)
        els.append(e)
    return out, els


# ---------------------------------------------------------------------------
# Butina-style greedy clustering on a pairwise RMSD matrix
# ---------------------------------------------------------------------------

def butina_clusters(rmsd: List[List[float]], cut: float) -> List[List[int]]:
    n = len(rmsd)
    if n == 0:
        return []
    # Build per-frame neighbour set
    nbrs = [[j for j in range(n) if j != i and rmsd[i][j] <= cut] for i in range(n)]
    # Sort frames by descending #neighbours (Butina pick: largest cluster first)
    order = sorted(range(n), key=lambda i: -len(nbrs[i]))
    assigned = [False] * n
    clusters: List[List[int]] = []
    for i in order:
        if assigned[i]:
            continue
        members = [i]
        assigned[i] = True
        for j in nbrs[i]:
            if not assigned[j]:
                members.append(j)
                assigned[j] = True
        clusters.append(members)
    return clusters


def shannon_entropy(sizes: List[int]) -> float:
    tot = sum(sizes)
    if tot == 0:
        return 0.0
    h = 0.0
    for s in sizes:
        if s <= 0:
            continue
        p = s / tot
        h -= p * math.log(p)
    return h


# ---------------------------------------------------------------------------
# Per-file driver
# ---------------------------------------------------------------------------

def process_file(xyz_path: str, max_frames: Optional[int] = None) -> dict:
    """Compute conformer-entropy stats for one XYZ file.
    Returns a dict ready to JSONL (without `path` filled in)."""
    try:
        frames = list(parse_xyz_frames(xyz_path))
    except Exception as e:
        return {"error": f"parse: {type(e).__name__}: {e}", "n_frames": 0}

    if max_frames and len(frames) > max_frames:
        frames = frames[:max_frames]

    n = len(frames)
    if n < 2:
        return {"n_frames": n, "single_frame": True}

    # Extract heavy coords + element seq once; ensure all frames share the
    # same heavy-atom signature (count + element sequence).
    coords_list: List[List[Tuple[float, float, float]]] = []
    base_els: Optional[List[str]] = None
    for _, atoms in frames:
        c, els = heavy_coords(atoms)
        if base_els is None:
            base_els = els
        else:
            if els != base_els:
                return {"n_frames": n, "error": "heavy-atom signature differs across frames"}
        coords_list.append(c)

    # Pairwise RMSD
    rmsd = [[0.0] * n for _ in range(n)]
    rmsd_vals: List[float] = []
    for i in range(n):
        for j in range(i + 1, n):
            r = kabsch_rmsd(coords_list[i], coords_list[j])
            rmsd[i][j] = r
            rmsd[j][i] = r
            if not math.isnan(r):
                rmsd_vals.append(r)

    cl_05 = butina_clusters(rmsd, 0.5)
    cl_10 = butina_clusters(rmsd, 1.0)
    cl_15 = butina_clusters(rmsd, 1.5)
    sizes_10 = [len(c) for c in cl_10]

    largest = max(sizes_10) if sizes_10 else 0
    eff_unique = (len(cl_10) / n) if n else float("nan")

    smi = ""
    if frames:
        for tok in frames[0][0].split():
            if tok.startswith("smi="):
                smi = tok[4:]
                break

    return {
        "smiles": smi,
        "n_frames": n,
        "n_clusters_0p5A": len(cl_05),
        "n_clusters_1A": len(cl_10),
        "n_clusters_1p5A": len(cl_15),
        "effective_unique_ratio_at_1A": round(eff_unique, 4),
        "shannon_entropy_at_1A": round(shannon_entropy(sizes_10), 4),
        "largest_cluster_frac_at_1A": round(largest / n, 4),
        "mean_pairwise_rmsd_A": round(safe_mean(rmsd_vals), 4) if rmsd_vals else None,
        "max_pairwise_rmsd_A": round(max(rmsd_vals), 4) if rmsd_vals else None,
        "min_pairwise_rmsd_A": round(min(rmsd_vals), 4) if rmsd_vals else None,
    }


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("archive", help="directory of XYZ files OR single .xyz")
    ap.add_argument("--sample", type=int, default=None)
    ap.add_argument("--output", default=None, help="per-file JSONL")
    ap.add_argument("--summary", default=None, help="aggregate JSON")
    ap.add_argument("--max-frames", type=int, default=64,
                    help="cap frames per file to keep N² RMSD tractable (default 64)")
    args = ap.parse_args()

    if (args.output and os.path.isfile(args.output)
            and args.summary and os.path.isfile(args.summary)
            and os.path.getsize(args.summary) > 200):
        sys.stderr.write(f"[conformer-entropy] idempotent skip — outputs already present\n")
        return

    if not _NUMPY:
        sys.stderr.write("[conformer-entropy] WARN: numpy not present, pure-python "
                         "fallback gives upper-bound RMSD (no rotation), interpret cautiously.\n")

    n_files = 0
    n_skipped_single = 0
    n_err = 0

    eff_unique_vals: List[float] = []
    entropy_vals: List[float] = []
    largest_frac_vals: List[float] = []
    mean_rmsd_vals: List[float] = []
    nclu_1A_vals: List[int] = []
    nfr_vals: List[int] = []

    out_records: List[dict] = []
    for xyz_path in iter_xyz_archive(args.archive, sample=args.sample):
        n_files += 1
        rec = {"path": xyz_path}
        try:
            rec.update(process_file(xyz_path, max_frames=args.max_frames))
        except Exception as e:
            rec["error"] = f"process: {type(e).__name__}: {e}"
            n_err += 1
        out_records.append(rec)

        if rec.get("single_frame"):
            n_skipped_single += 1
            continue
        if "error" in rec:
            n_err += 1
            continue
        if rec.get("effective_unique_ratio_at_1A") is not None:
            eff_unique_vals.append(rec["effective_unique_ratio_at_1A"])
            entropy_vals.append(rec["shannon_entropy_at_1A"])
            largest_frac_vals.append(rec["largest_cluster_frac_at_1A"])
            nclu_1A_vals.append(rec["n_clusters_1A"])
            nfr_vals.append(rec["n_frames"])
            if rec.get("mean_pairwise_rmsd_A") is not None:
                mean_rmsd_vals.append(rec["mean_pairwise_rmsd_A"])

    if args.output:
        os.makedirs(os.path.dirname(os.path.abspath(args.output)) or ".", exist_ok=True)
        write_jsonl(out_records, args.output)
        sys.stderr.write(f"[conformer-entropy] wrote {len(out_records)} records → {args.output}\n")
    else:
        for r in out_records:
            print(json.dumps(r, sort_keys=True))

    # histogram of effective_unique
    eu_hist = {"0.0-0.25": 0, "0.25-0.5": 0, "0.5-0.75": 0, "0.75-1.0": 0}
    for v in eff_unique_vals:
        if v < 0.25:
            eu_hist["0.0-0.25"] += 1
        elif v < 0.5:
            eu_hist["0.25-0.5"] += 1
        elif v < 0.75:
            eu_hist["0.5-0.75"] += 1
        else:
            eu_hist["0.75-1.0"] += 1
    redundant = sum(1 for v in eff_unique_vals if v < 0.5)
    redundancy_flag_fraction = (redundant / len(eff_unique_vals)) if eff_unique_vals else None

    summary = {
        "archive": args.archive,
        "n_files": n_files,
        "n_skipped_single_frame": n_skipped_single,
        "n_errors": n_err,
        "n_files_scored": len(eff_unique_vals),
        "effective_unique_ratio_at_1A_mean": safe_mean(eff_unique_vals),
        "effective_unique_ratio_at_1A_median": safe_median(eff_unique_vals),
        "shannon_entropy_at_1A_mean": safe_mean(entropy_vals),
        "largest_cluster_frac_at_1A_mean": safe_mean(largest_frac_vals),
        "mean_pairwise_rmsd_A_mean": safe_mean(mean_rmsd_vals),
        "n_clusters_1A_mean": safe_mean([float(v) for v in nclu_1A_vals]),
        "n_frames_per_file_mean": safe_mean([float(v) for v in nfr_vals]),
        "effective_unique_histogram": eu_hist,
        "redundancy_flag_fraction_under_0p5": redundancy_flag_fraction,
        "numpy_available": _NUMPY,
    }
    sys.stderr.write(json.dumps(summary, indent=2, sort_keys=True) + "\n")
    if args.summary:
        with open(args.summary, "w") as fh:
            json.dump(summary, fh, indent=2, sort_keys=True)
        sys.stderr.write(f"[conformer-entropy] summary → {args.summary}\n")


if __name__ == "__main__":
    main()
