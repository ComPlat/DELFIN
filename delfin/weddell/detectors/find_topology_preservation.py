#!/usr/bin/env python
"""find_topology_preservation — per-isomer XYZ topology consistency.

Welle-5p-D detector (User-directive 2026-05-18).  Catches the failure mode
where post-ETKDG / refiner stages silently change the heavy-atom or
metal-donor connectivity between frames that share the same isomer-base
label.  E.g. `all-cis-conf4` and `all-cis-conf5` should encode the same
isomer; any difference in the M-X edge multiset OR heavy-heavy edge
multiset is a topology break.

Universal — graph + geometry only (no SMILES/refcode hardcodes).

Algorithm
---------
For one XYZ file (one SMILES, many frames):
  1) For each frame, compute a topology-hash:
        heavy_pairs : Counter[(sym_a, sym_b)]  (excluding M-X)
        ml_pairs    : Counter[(metal, donor)]
     Frame-hash = (sorted heavy_pairs, sorted ml_pairs).
  2) Group frames by isomer-base = `label.split("-conf")[0].split("_rotamer")[0]`.
     If no `-conf`/`_rotamer` token is present, the whole label is the base.
  3) Per isomer-base: count unique frame-hashes.  An isomer should have
     a single topology hash; >1 = topology drift inside the isomer.
  4) Also compute max M-D drift within an isomer:
        For each (metal, donor) pair present in any frame's ml_pairs, drift =
        max_count - min_count over the frames of that isomer.

Output JSONL (one record per file):
    {"file": str,
     "n_frames": int,
     "n_isomers": int,
     "n_isomers_with_drift": int,
     "max_md_drift_within_isomer": int,
     "isomer_topo_hashes": {isomer_base: n_unique_hashes, ...},
     "isomer_details": [
        {"base": "all-cis", "n_frames": 3, "n_hashes": 2,
         "md_pairs_first": {"Fe-N": 2, "Fe-C": 2, "Fe-S": 1},
         "md_pairs_changes": [...]}, ...],
     "n_amine_h_close": int}    # cross-coupling with detector 1: count of frames
                                # in this file where ANY amine-H is within 2.3 Å of M
                                # (computed via find_amine_h_orientation.find_amine_h_violations)

Stdout aggregate:
    archive                       files isomers  drift_files  topo_pres_pct
    drift_files = files where any isomer had n_hashes > 1
    topo_pres_pct = 100 * (files - drift_files) / files  (battery headline metric)

Usage:
    python find_topology_preservation.py <archive_dir> [--sample N]
"""
from __future__ import annotations

import argparse
import json
import math
import random
import sys
from collections import Counter, defaultdict
from pathlib import Path
from typing import Dict, Iterator, List, Optional, Tuple

_SCRIPTS_DIR = Path(__file__).resolve().parent

from delfin.weddell.detectors.find_triangle_h import parse_multiframe_xyz  # noqa: E402
from delfin.weddell.detectors.find_amine_h_orientation import (  # noqa: E402
    find_amine_h_violations,
    D_MH_CLOSE,
)

# ----- periodic table (same as find_amine_h_orientation) -----
_COV_RADII: Dict[str, float] = {
    "H": 0.31, "He": 0.28, "Li": 1.28, "Be": 0.96, "B": 0.84, "C": 0.76,
    "N": 0.71, "O": 0.66, "F": 0.57, "Ne": 0.58, "Na": 1.66, "Mg": 1.41,
    "Al": 1.21, "Si": 1.11, "P": 1.07, "S": 1.05, "Cl": 1.02, "Ar": 1.06,
    "K": 2.03, "Ca": 1.76, "Sc": 1.70, "Ti": 1.60, "V": 1.53, "Cr": 1.39,
    "Mn": 1.39, "Fe": 1.32, "Co": 1.26, "Ni": 1.24, "Cu": 1.32, "Zn": 1.22,
    "Ga": 1.22, "Ge": 1.20, "As": 1.19, "Se": 1.20, "Br": 1.20, "Kr": 1.16,
    "Rb": 2.20, "Sr": 1.95, "Y": 1.90, "Zr": 1.75, "Nb": 1.64, "Mo": 1.54,
    "Tc": 1.47, "Ru": 1.46, "Rh": 1.42, "Pd": 1.39, "Ag": 1.45, "Cd": 1.44,
    "In": 1.42, "Sn": 1.39, "Sb": 1.39, "Te": 1.38, "I": 1.39, "Xe": 1.40,
    "Cs": 2.44, "Ba": 2.15, "La": 2.07, "Ce": 2.04, "Pr": 2.03, "Nd": 2.01,
    "Sm": 1.98, "Eu": 1.98, "Gd": 1.96, "Tb": 1.94, "Dy": 1.92, "Ho": 1.92,
    "Er": 1.89, "Tm": 1.90, "Yb": 1.87, "Lu": 1.87, "Hf": 1.75, "Ta": 1.70,
    "W": 1.62, "Re": 1.51, "Os": 1.44, "Ir": 1.41, "Pt": 1.36, "Au": 1.36,
    "Hg": 1.32, "Tl": 1.45, "Pb": 1.46, "Bi": 1.48, "Th": 2.06, "U": 1.96,
}
_METALS = {
    "Sc", "Ti", "V", "Cr", "Mn", "Fe", "Co", "Ni", "Cu", "Zn",
    "Y", "Zr", "Nb", "Mo", "Tc", "Ru", "Rh", "Pd", "Ag", "Cd",
    "La", "Ce", "Pr", "Nd", "Sm", "Eu", "Gd", "Tb", "Dy", "Ho",
    "Er", "Tm", "Yb", "Lu",
    "Hf", "Ta", "W", "Re", "Os", "Ir", "Pt", "Au", "Hg",
    "Th", "U",
    "Li", "Na", "K", "Rb", "Cs", "Be", "Mg", "Ca", "Sr", "Ba",
    "Al", "Ga", "In", "Tl", "Sn", "Pb", "Bi",
}
_BOND_TOL_ORG = 0.40
_BOND_TOL_METAL = 0.60


def _frame_topology(
    atoms: List[Tuple[str, float, float, float]],
) -> Tuple[Counter, Counter]:
    """Compute (heavy_pairs, ml_pairs) Counters for one frame.

    Mirrors find_topology_loss.xyz_topology but local to keep this script
    self-contained.
    """
    heavy = [a for a in atoms if a[0] != "H"]
    n = len(heavy)
    heavy_pairs: Counter = Counter()
    ml_pairs: Counter = Counter()
    for i in range(n):
        sym_i, xi, yi, zi = heavy[i]
        ri = _COV_RADII.get(sym_i, 1.5)
        is_mi = sym_i in _METALS
        for j in range(i + 1, n):
            sym_j, xj, yj, zj = heavy[j]
            rj = _COV_RADII.get(sym_j, 1.5)
            is_mj = sym_j in _METALS
            tol = _BOND_TOL_METAL if (is_mi or is_mj) else _BOND_TOL_ORG
            d = math.sqrt((xi - xj) ** 2 + (yi - yj) ** 2 + (zi - zj) ** 2)
            if d <= (ri + rj + tol):
                if is_mi and is_mj:
                    ml_pairs[tuple(sorted([sym_i, sym_j]))] += 1
                elif is_mi or is_mj:
                    metal = sym_i if is_mi else sym_j
                    donor = sym_j if is_mi else sym_i
                    ml_pairs[(metal, donor)] += 1
                else:
                    heavy_pairs[tuple(sorted([sym_i, sym_j]))] += 1
    return heavy_pairs, ml_pairs


def _hash_counter(c: Counter) -> Tuple[Tuple, ...]:
    return tuple(sorted(c.items()))


def _label_from_header(header: str) -> str:
    for tok in header.split():
        if tok.startswith("label="):
            return tok[len("label="):]
    return ""


def _isomer_base(label: str) -> str:
    """Strip `-confN` and `_rotamer-K` suffixes to recover the isomer base.

    Examples:
      "all-cis"                   -> "all-cis"
      "all-cis-conf5"             -> "all-cis"
      "all-cis-conf5_rotamer-1"   -> "all-cis"
      "C-trans_rotamer-2"         -> "C-trans"
    """
    if not label:
        return "_unknown"
    base = label
    # Strip _rotamer-... first (suffix on a conf)
    if "_rotamer" in base:
        base = base.split("_rotamer", 1)[0]
    # Strip -confN
    if "-conf" in base:
        base = base.split("-conf", 1)[0]
    return base or "_unknown"


def analyze_file(
    fp: Path,
    *,
    count_amine_h_close: bool = True,
) -> Optional[Dict]:
    """Compute topology-preservation record for one XYZ file."""
    frames: List[Tuple[str, Counter, Counter, List]] = []
    for header, atoms in parse_multiframe_xyz(fp):
        if not atoms:
            continue
        label = _label_from_header(header)
        heavy_pairs, ml_pairs = _frame_topology(atoms)
        frames.append((label, heavy_pairs, ml_pairs, atoms))
    if not frames:
        return None

    # Group by isomer base
    iso_groups: Dict[str, List[int]] = defaultdict(list)
    for idx, (label, _, _, _) in enumerate(frames):
        iso_groups[_isomer_base(label)].append(idx)

    isomer_details = []
    isomer_topo_hashes: Dict[str, int] = {}
    n_isomers_with_drift = 0
    max_md_drift = 0

    for base, fidxs in iso_groups.items():
        hashes = set()
        # Collect ml_pairs across frames for drift computation
        per_pair_counts: Dict[Tuple[str, str], List[int]] = defaultdict(list)
        all_keys: set = set()
        for fi in fidxs:
            _, heavy_pairs, ml_pairs, _ = frames[fi]
            h = (_hash_counter(heavy_pairs), _hash_counter(ml_pairs))
            hashes.add(h)
            for k in ml_pairs:
                all_keys.add(k)
        # Fill per_pair_counts (with 0 for missing frames) to compute drift
        for k in all_keys:
            for fi in fidxs:
                per_pair_counts[k].append(frames[fi][2].get(k, 0))
        # Compute drift
        local_drift = 0
        pair_changes = []
        for k, counts in per_pair_counts.items():
            if not counts:
                continue
            d = max(counts) - min(counts)
            if d > 0:
                pair_changes.append({
                    "pair": f"{k[0]}-{k[1]}",
                    "min": min(counts),
                    "max": max(counts),
                    "drift": d,
                })
                if d > local_drift:
                    local_drift = d
        if local_drift > max_md_drift:
            max_md_drift = local_drift
        n_hashes = len(hashes)
        isomer_topo_hashes[base] = n_hashes
        if n_hashes > 1 or local_drift > 0:
            n_isomers_with_drift += 1
        if pair_changes or n_hashes > 1:
            # First-frame summary for context
            first = frames[fidxs[0]][2]
            md_first = {f"{k[0]}-{k[1]}": v for k, v in first.items()}
            isomer_details.append({
                "base": base,
                "n_frames": len(fidxs),
                "n_hashes": n_hashes,
                "md_pairs_first": md_first,
                "md_pair_changes": pair_changes,
            })

    # Amine-H close-to-M count (cross-coupling with detector 1)
    n_amine_h_close = 0
    if count_amine_h_close:
        for (label, _, _, atoms) in frames:
            recs = find_amine_h_violations(atoms)
            for r in recs:
                if r["min_mh_distance"] < D_MH_CLOSE:
                    n_amine_h_close += 1
                    break  # one count per frame is enough

    return {
        "file": fp.name,
        "n_frames": len(frames),
        "n_isomers": len(iso_groups),
        "n_isomers_with_drift": n_isomers_with_drift,
        "max_md_drift_within_isomer": max_md_drift,
        "isomer_topo_hashes": isomer_topo_hashes,
        "isomer_details": isomer_details[:10],
        "n_amine_h_close": n_amine_h_close,
    }


def scan_archive(arch_dir: Path, sample: int = 0, seed: int = 0) -> Dict:
    files = [f for f in sorted(arch_dir.glob("*.xyz")) if f.stat().st_size > 0]
    if sample and sample < len(files):
        rng = random.Random(seed)
        files = rng.sample(files, sample)

    out_path = arch_dir.parent / f"{arch_dir.name}_topopres.jsonl"

    n_drift_files = 0
    n_files_with_amine_close = 0
    n_isomers_total = 0
    n_isomers_drift = 0
    drift_max_global = 0
    per_file_drift: List[Tuple[str, int, int]] = []
    per_file_amine: List[Tuple[str, int]] = []

    with out_path.open("w") as out:
        for fp in files:
            rec = analyze_file(fp, count_amine_h_close=True)
            if rec is None:
                continue
            out.write(json.dumps(rec) + "\n")
            n_isomers_total += rec["n_isomers"]
            n_isomers_drift += rec["n_isomers_with_drift"]
            if rec["max_md_drift_within_isomer"] > drift_max_global:
                drift_max_global = rec["max_md_drift_within_isomer"]
            if rec["n_isomers_with_drift"] > 0:
                n_drift_files += 1
                per_file_drift.append((
                    fp.name,
                    rec["n_isomers_with_drift"],
                    rec["max_md_drift_within_isomer"],
                ))
            if rec["n_amine_h_close"] > 0:
                n_files_with_amine_close += 1
                per_file_amine.append((fp.name, rec["n_amine_h_close"]))

    per_file_drift.sort(key=lambda r: (r[1], r[2]), reverse=True)
    per_file_amine.sort(key=lambda r: r[1], reverse=True)
    n_files = len(files)
    topo_pres_pct = 100.0 * (n_files - n_drift_files) / max(1, n_files)
    return {
        "archive": str(arch_dir),
        "n_files": n_files,
        "n_drift_files": n_drift_files,
        # SELF-CONSISTENCY DISCLOSURE (blindspot fix 2026-06-12):
        # topology_preservation_pct_files measures INTRA-file hash consistency
        # (do all frames of one file share one topology hash) — it is NOT a check
        # against the SMILES-expected connectivity.  A structure that is
        # UNIFORMLY WRONG across all its frames scores 100% "preserved" here.
        # For true topology correctness vs SMILES use parse_xyz_topology /
        # find_topology_diagnostic (identity-aware).  This headline is preservation
        # = no intra-file drift, not correctness.
        "verdict_basis": "intra_file_self_consistency_not_vs_smiles",
        "topology_preservation_pct_files": round(topo_pres_pct, 2),
        "n_isomers_total": n_isomers_total,
        "n_isomers_with_drift": n_isomers_drift,
        "max_md_drift_global": drift_max_global,
        "n_files_with_amine_h_close": n_files_with_amine_close,
        "pct_files_with_amine_h_close": round(
            100.0 * n_files_with_amine_close / max(1, n_files), 2),
        "top_drift_files": per_file_drift[:10],
        "top_amine_close_files": per_file_amine[:10],
        "jsonl_path": str(out_path),
    }


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("archives", nargs="+")
    ap.add_argument("--sample", type=int, default=0)
    ap.add_argument("--seed", type=int, default=0)
    args = ap.parse_args()

    rows = []
    for arc in args.archives:
        p = Path(arc)
        if not p.is_dir():
            print(f"WARN: skip {arc} (not a directory)", file=sys.stderr)
            continue
        rows.append(scan_archive(p, sample=args.sample, seed=args.seed))

    print(
        f"\n{'archive':<55} {'files':>6} {'isomers':>8} "
        f"{'drift_files':>11} {'topo_pres_%':>11} {'%amine_close':>13}"
    )
    for r in rows:
        print(
            f"{Path(r['archive']).name:<55} {r['n_files']:>6} "
            f"{r['n_isomers_total']:>8} "
            f"{r['n_drift_files']:>11} "
            f"{r['topology_preservation_pct_files']:>10.2f}% "
            f"{r['pct_files_with_amine_h_close']:>12.2f}%"
        )
    print()
    for r in rows:
        if r["top_drift_files"]:
            print(f"=== {Path(r['archive']).name} top-10 topology-drift ===")
            for name, n_drift, max_d in r["top_drift_files"]:
                print(f"  {name:<60} drift_isomers={n_drift} max_md_drift={max_d}")
        if r["top_amine_close_files"]:
            print(f"=== {Path(r['archive']).name} top-10 amine-H close to M ===")
            for name, n in r["top_amine_close_files"]:
                print(f"  {name:<60} n_frames_amine_close={n}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
