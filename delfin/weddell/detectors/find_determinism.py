#!/usr/bin/env python
"""Determinism detector — engineering-quality test for reproducibility.

Question: For the SAME SMILES input, does DELFIN produce the SAME XYZ output
on a re-run?  If not, there is a non-deterministic dependency or random-seed
leak in the pipeline.

Three layers are evaluated for every SMILES, in increasing leniency:

    1. byte-identical    — both XYZ files identical byte-for-byte
    2. geometric         — same atom-set per frame, max Kabsch-RMSD < 0.001 A
    3. conformer-set     — set of (atoms, geometry) pairs equal modulo order

Two operating modes:

    Mode 1 (--smiles-pool):
        Re-runs pool_evaluator on a sample N times under unique commit-labels
        ("HEAD-determinism-run1", "...run2", ...), then loads + compares.
        Spawns subprocess(es) — disabled by default unless explicitly invoked.

    Mode 2 (--analyze-existing, default-safer):
        Compares already-archived runs from <archive-root>/<commit-label>/.
        100 % read-only — no DELFIN invocation.  Recommended for parallel
        pools that already exist.

The archive root comes from ``--archive-root`` or, when absent, from the
``WEDDELL_POOLS_DIR`` environment variable (see ``delfin.weddell._config``).  Mode 1
needs ``--shadir`` (the DELFIN checkout handed to pool_evaluator).  The JSONL
report defaults to ``determinism_<labels>_<timestamp>.jsonl`` in the current
directory.

Output:
    JSONL — one record per SMILES, plus an aggregate report on stdout.
"""
from __future__ import annotations

import argparse
import hashlib
import json
import math
import random
import subprocess
import sys
import time
from itertools import combinations
from pathlib import Path
from typing import Dict, List, Tuple

import numpy as np

from delfin.weddell import _config

SCRIPTS = Path(__file__).resolve().parent
sys.path.insert(0, str(SCRIPTS))
from delfin.weddell.detectors.find_triangle_h import parse_multiframe_xyz  # noqa: E402


# --------------------------------------------------------------------------
# Calibrated thresholds (engineering-quality reproducibility)
# --------------------------------------------------------------------------
RMSD_GEOMETRIC_THR_A = 1.0e-3      # <0.001 A => "geometric-deterministic"
RMSD_NUMERICAL_THR_A = 1.0e-5      # below this we treat as machine-precision
RMSD_NONDET_FLAG_A   = 0.10        # >0.10 A pairwise => listed as non-det
ATOM_COUNT_TOL       = 0           # any difference is severe
DEFAULT_XYZ_ARCHIVE  = _config.pools_dir()   # None unless WEDDELL_POOLS_DIR is set
DEFAULT_SHADIR       = None                  # mode 1 only; must be passed explicitly


# --------------------------------------------------------------------------
# Geometry helpers
# --------------------------------------------------------------------------
def _atoms_to_arrays(atoms):
    """Split atoms list into (elements_tuple, coords_np)."""
    elems = tuple(a[0] for a in atoms)
    coords = np.array([(a[1], a[2], a[3]) for a in atoms], dtype=float)
    return elems, coords


def kabsch_rmsd(a_coords: np.ndarray, b_coords: np.ndarray) -> float:
    """Optimal-rotation RMSD (no permutation search).

    Both inputs MUST already be in the same atom-order.  Returns +inf on
    shape mismatch (treated as severe non-determinism by callers).
    """
    if a_coords.shape != b_coords.shape or a_coords.size == 0:
        return float("inf")
    ac = a_coords - a_coords.mean(axis=0)
    bc = b_coords - b_coords.mean(axis=0)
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
    return float(np.sqrt((diff * diff).sum() / a_coords.shape[0]))


def frame_signature(atoms) -> str:
    """Hashable signature of a frame: rounded sorted coords + elements."""
    elems, coords = _atoms_to_arrays(atoms)
    rounded = np.round(coords, 4)
    pairs = sorted(zip(elems, map(tuple, rounded)))
    h = hashlib.sha1(repr(pairs).encode()).hexdigest()
    return h


# --------------------------------------------------------------------------
# Loading runs from the archive root
# --------------------------------------------------------------------------
def load_run(archive_root: Path, commit_label: str) -> Dict[str, Path]:
    """Map smiles_id -> xyz path for a given commit label sub-directory."""
    base = archive_root / commit_label
    if not base.is_dir():
        return {}
    out: Dict[str, Path] = {}
    for p in sorted(base.glob("*.xyz")):
        # File name is e.g. "042-<id>.xyz" or "X10-<id>_3d_Fe...xyz"
        sid = p.stem
        out[sid] = p
    return out


def load_frames(path: Path):
    """Return list[(label, atoms)] for one multi-frame XYZ file."""
    frames = []
    if not path.is_file():
        return frames
    for header, atoms in parse_multiframe_xyz(path):
        # extract label=... if present, fall back to header
        label = header
        if "label=" in header:
            label = header.split("label=", 1)[1].strip()
        frames.append((label, atoms))
    return frames


# --------------------------------------------------------------------------
# Per-SMILES comparison
# --------------------------------------------------------------------------
def compare_one_smiles(
    smiles_id: str,
    xyz_paths: List[Path],
    run_labels: List[str],
) -> dict:
    """Compute byte / geometric / set-determinism over N runs of one SMILES."""
    n_runs = len(xyz_paths)

    # 1. existence of every run
    existence = [p.is_file() for p in xyz_paths]
    if not all(existence):
        return {
            "smiles_id": smiles_id,
            "n_runs": n_runs,
            "run_labels": run_labels,
            "existence": existence,
            "deterministic": False,
            "reason": "one or more runs missing the XYZ file",
            "byte_identical": False,
            "geometric_deterministic": False,
            "set_deterministic": False,
        }

    # 2. byte-level digest
    digests = []
    for p in xyz_paths:
        digests.append(hashlib.sha1(p.read_bytes()).hexdigest())
    byte_identical = len(set(digests)) == 1

    # 3. parse frames per run
    runs = [load_frames(p) for p in xyz_paths]
    n_isomers_per_run = [len(r) for r in runs]
    n_atoms_per_run_per_frame = [
        [len(at) for _, at in r] for r in runs
    ]
    n_atoms_consistent = all(
        n_atoms_per_run_per_frame[0] == n_atoms_per_run_per_frame[i]
        for i in range(1, n_runs)
    ) if n_isomers_per_run and len(set(n_isomers_per_run)) == 1 else False
    n_isomers_consistent = len(set(n_isomers_per_run)) == 1

    # 4. ordered Kabsch-RMSD pairwise — only when isomer counts + atom counts match
    pairwise: Dict[str, float] = {}
    max_rmsd = 0.0
    geometric_deterministic = False
    if n_isomers_consistent and n_atoms_consistent and n_isomers_per_run[0] > 0:
        max_rmsd = 0.0
        for i, j in combinations(range(n_runs), 2):
            key = f"{run_labels[i]}_vs_{run_labels[j]}"
            frame_max = 0.0
            for (_, ai), (_, aj) in zip(runs[i], runs[j]):
                ei, ci = _atoms_to_arrays(ai)
                ej, cj = _atoms_to_arrays(aj)
                if ei != ej:
                    frame_max = float("inf")
                    break
                r = kabsch_rmsd(ci, cj)
                if r > frame_max:
                    frame_max = r
            pairwise[key] = (
                round(frame_max, 6) if frame_max != float("inf") else None
            )
            if frame_max > max_rmsd:
                max_rmsd = frame_max
        geometric_deterministic = max_rmsd < RMSD_GEOMETRIC_THR_A

    # 5. set-determinism: same MULTISET of frames irrespective of order
    sigs_per_run = [
        sorted(frame_signature(at) for _, at in r) for r in runs
    ]
    set_deterministic = all(
        sigs_per_run[0] == sigs_per_run[i] for i in range(1, n_runs)
    )

    deterministic = byte_identical or geometric_deterministic
    severity = "ok"
    if not n_atoms_consistent and n_isomers_consistent:
        severity = "atom_count_mismatch"
    if not n_isomers_consistent:
        severity = "isomer_count_mismatch"
    if max_rmsd > RMSD_NONDET_FLAG_A and not byte_identical:
        severity = "high_rmsd"

    return {
        "smiles_id": smiles_id,
        "n_runs": n_runs,
        "run_labels": run_labels,
        "n_isomers_per_run": n_isomers_per_run,
        "n_isomers_consistent": n_isomers_consistent,
        "n_atoms_consistent": n_atoms_consistent,
        "byte_identical": byte_identical,
        "kabsch_rmsd_pairwise": pairwise,
        "max_rmsd": (round(max_rmsd, 6) if max_rmsd != float("inf") else None),
        "geometric_deterministic": geometric_deterministic,
        "set_deterministic": set_deterministic,
        "deterministic": deterministic,
        "severity": severity,
        "digests": digests,
    }


# --------------------------------------------------------------------------
# Mode 1 — re-run pool_evaluator N times
# --------------------------------------------------------------------------
def mode1_run(
    smiles_pool: Path,
    sample_size: int,
    n_runs: int,
    shadir: str,
    parallel: int,
    archive_root: Path,
    seed: int,
) -> List[str]:
    """Spawn pool_evaluator N times under unique commit labels.  Returns the
    list of commit labels used."""
    # Pick a deterministic random sample (so the user can reproduce)
    lines = [
        ln for ln in smiles_pool.read_text().splitlines()
        if ln.strip() and not ln.startswith("#") and "|" in ln
    ]
    rnd = random.Random(seed)
    if sample_size < len(lines):
        sample = rnd.sample(lines, sample_size)
    else:
        sample = lines

    sample_pool = archive_root.parent / "pools" / f"_determinism_sample_seed{seed}.txt"
    sample_pool.parent.mkdir(parents=True, exist_ok=True)
    sample_pool.write_text("\n".join(sample) + "\n")
    print(f"[determinism] sample pool written: {sample_pool}", flush=True)

    labels: List[str] = []
    for r in range(1, n_runs + 1):
        label = f"HEAD-determinism-run{r}"
        labels.append(label)
        cmd = [
            sys.executable,
            str(SCRIPTS / "pool_evaluator.py"),
            str(sample_pool),
            "--shadir", shadir,
            "--parallel", str(parallel),
            "--xyz-archive", str(archive_root),
            "--commit-label", label,
        ]
        print(f"[determinism] run {r}/{n_runs}: {' '.join(cmd)}", flush=True)
        t0 = time.time()
        proc = subprocess.run(cmd, check=False)
        print(
            f"[determinism] run {r} done in {time.time()-t0:.1f}s rc={proc.returncode}",
            flush=True,
        )
    return labels


# --------------------------------------------------------------------------
# Comparison driver shared by both modes
# --------------------------------------------------------------------------
def collect_and_compare(
    archive_root: Path,
    commit_labels: List[str],
    smiles_id_filter: List[str] | None = None,
) -> List[dict]:
    runs = [load_run(archive_root, lbl) for lbl in commit_labels]
    # SMILES-IDs that exist in EVERY run
    common_ids = set(runs[0].keys())
    for r in runs[1:]:
        common_ids &= set(r.keys())
    if smiles_id_filter:
        common_ids &= set(smiles_id_filter)
    common_ids = sorted(common_ids)

    # also report SMILES that are missing from some run (conversion-instability)
    union_ids = set()
    for r in runs:
        union_ids |= set(r.keys())
    if smiles_id_filter:
        union_ids &= set(smiles_id_filter)
    missing_records = []
    for sid in sorted(union_ids - set(common_ids)):
        existence = [sid in r for r in runs]
        missing_records.append({
            "smiles_id": sid,
            "n_runs": len(runs),
            "run_labels": commit_labels,
            "existence": existence,
            "deterministic": False,
            "severity": "conversion_instability",
            "byte_identical": False,
            "geometric_deterministic": False,
            "set_deterministic": False,
            "reason": "SMILES converted in some runs but not all",
        })

    records = []
    for sid in common_ids:
        paths = [runs[i][sid] for i in range(len(runs))]
        rec = compare_one_smiles(sid, paths, commit_labels)
        records.append(rec)

    return records + missing_records


# --------------------------------------------------------------------------
# Aggregate report
# --------------------------------------------------------------------------
def aggregate_report(records: List[dict], commit_labels: List[str]) -> str:
    n = len(records)
    if n == 0:
        return "(no records — check archive_root / commit-labels)"

    n_byte = sum(1 for r in records if r.get("byte_identical"))
    n_geom = sum(1 for r in records if r.get("geometric_deterministic"))
    n_set  = sum(1 for r in records if r.get("set_deterministic"))
    n_det  = sum(1 for r in records if r.get("deterministic"))
    n_inst = sum(1 for r in records if r.get("severity") == "conversion_instability")
    n_atom = sum(1 for r in records if r.get("severity") == "atom_count_mismatch")
    n_iso  = sum(1 for r in records if r.get("severity") == "isomer_count_mismatch")

    # top non-deterministic — sorted by max_rmsd descending (None last)
    def _key(r):
        v = r.get("max_rmsd")
        return -1.0 if v is None else float(v)
    nd = [r for r in records if not r.get("deterministic")]
    nd.sort(key=_key, reverse=True)

    pct = lambda k, total=n: f"{k}/{total} ({100.0*k/total:.0f}%)"
    lines = []
    lines.append(f"## Determinism Report ({' vs '.join(commit_labels)})")
    lines.append(f"Sample: {n} SMILES, {len(commit_labels)} runs each")
    lines.append(f"- Byte-identical:                 {pct(n_byte)}")
    lines.append(f"- Geometric-deterministic (<{RMSD_GEOMETRIC_THR_A:.0e} A): {pct(n_geom)}")
    lines.append(f"- Set-deterministic (frames eq):  {pct(n_set)}")
    lines.append(f"- Overall deterministic:          {pct(n_det)}")
    lines.append(f"- Severity counts:")
    lines.append(f"    conversion_instability    : {n_inst}")
    lines.append(f"    atom_count_mismatch       : {n_atom}")
    lines.append(f"    isomer_count_mismatch     : {n_iso}")
    if nd:
        lines.append("")
        lines.append("### Top non-deterministic SMILES")
        for i, r in enumerate(nd[:10], 1):
            sev = r.get("severity", "?")
            mr = r.get("max_rmsd")
            mr_s = f"{mr:.4f} A" if isinstance(mr, (int, float)) else "n/a"
            lines.append(
                f"{i}. {r['smiles_id']}: max_rmsd {mr_s} — {sev}"
            )
    else:
        lines.append("")
        lines.append("All SMILES deterministic.")
    return "\n".join(lines)


# --------------------------------------------------------------------------
# CLI
# --------------------------------------------------------------------------
def main():
    ap = argparse.ArgumentParser(
        description="Determinism detector: compare DELFIN runs of identical SMILES.",
    )
    ap.add_argument(
        "--analyze-existing", action="store_true",
        help="Default safer mode: compare existing archive subdirs without re-running DELFIN.",
    )
    ap.add_argument(
        "--commits", nargs="+", default=None,
        help="Commit labels (archive-root sub-directory names) to compare in mode 2.",
    )
    ap.add_argument(
        "--smiles-pool", default=None,
        help="Mode 1: SMILES pool to sample from for re-runs.",
    )
    ap.add_argument("--sample-size", type=int, default=30)
    ap.add_argument("--n-runs", type=int, default=3)
    ap.add_argument("--seed", type=int, default=12345)
    ap.add_argument("--shadir", default=DEFAULT_SHADIR,
                    help="DELFIN checkout for pool_evaluator (mode 1 only; required there).")
    ap.add_argument("--parallel", type=int, default=4)
    ap.add_argument(
        "--archive-root", default=DEFAULT_XYZ_ARCHIVE,
        help="Root of the archive directory tree (default: WEDDELL_POOLS_DIR).",
    )
    ap.add_argument(
        "--output", default=None,
        help="Path to JSONL output (one record per SMILES). Aggregate report on stdout.",
    )
    ap.add_argument(
        "--smiles-ids", nargs="+", default=None,
        help="Optional whitelist of smiles_ids (filename stems) to compare.",
    )
    args = ap.parse_args()

    if not args.archive_root:
        ap.error("--archive-root is required (or set WEDDELL_POOLS_DIR).")
    archive_root = Path(args.archive_root)
    archive_root.mkdir(parents=True, exist_ok=True)

    # --- mode selection ---
    if args.analyze_existing or (args.commits and not args.smiles_pool):
        if not args.commits or len(args.commits) < 2:
            ap.error("--analyze-existing requires --commits with >=2 labels.")
        commit_labels = args.commits
    elif args.smiles_pool:
        smiles_pool = Path(args.smiles_pool)
        if not smiles_pool.is_file():
            ap.error(f"--smiles-pool not found: {smiles_pool}")
        if not args.shadir:
            ap.error("--shadir (the DELFIN checkout) is required in mode 1.")
        # Mode 1: spawn pool_evaluator N times
        commit_labels = mode1_run(
            smiles_pool=smiles_pool,
            sample_size=args.sample_size,
            n_runs=args.n_runs,
            shadir=args.shadir,
            parallel=args.parallel,
            archive_root=archive_root,
            seed=args.seed,
        )
    else:
        ap.error("Provide either --analyze-existing --commits ..., or --smiles-pool ...")
        return

    # --- compare ---
    print(f"[determinism] comparing labels: {commit_labels}", flush=True)
    records = collect_and_compare(
        archive_root=archive_root,
        commit_labels=commit_labels,
        smiles_id_filter=args.smiles_ids,
    )

    # --- output ---
    out_path = args.output
    if not out_path:
        ts = time.strftime("%Y%m%d_%H%M%S")
        suffix = "_vs_".join(commit_labels)[:60]
        out_path = f"determinism_{suffix}_{ts}.jsonl"
    Path(out_path).parent.mkdir(parents=True, exist_ok=True)
    with open(out_path, "w") as f:
        for rec in records:
            f.write(json.dumps(rec) + "\n")

    print()
    print(aggregate_report(records, commit_labels))
    print()
    print(f"[determinism] wrote {len(records)} records -> {out_path}")


if __name__ == "__main__":
    main()
