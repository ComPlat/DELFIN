#!/usr/bin/env python3
"""cod_rmsd.py — Kabsch RMSD vs a folder of cleaned-COD XRD reference XYZs.

A locally prepared folder of cleaned COD structures (``<id>.xyz``, ~51k files
in the original set-up) is the XRD-derived validation set used by DELFIN's
COD-fragment metric battery.  This script does the heavy COMPLEMENT to
`crystal_validate.py` (which uses a small CCDC reference dir).

It does NOT require the CCDC API and therefore runs under system Python.

Algorithm
---------
1.  Build (once, optionally cached) a formula→id index over the COD folder.
    File header convention:
        line 1: <n_atoms>
        line 2: COD:<id> metal:<X> formula:<F> hapto:<h>
2.  For each XYZ in the input pool:
       - Parse first frame, derive Hill formula.
       - Look up COD candidates with the same formula.
       - For each candidate (cap at --max-candidates), parse, compute
         element-tuple greedy Kabsch RMSD (numpy SVD), keep best.
3.  Emit JSONL per (xyz, best_match_cod_id, rmsd).

The match is fundamentally heavier than the CCDC ref-dir match because the
COD index is ~770x larger (51k vs 66) — so we cap candidates per formula
to keep pool runs tractable.

USAGE
  python cod_rmsd.py <archive_dir|xyz> \\
      [--cod-dir <folder of cleaned COD xyz files>] \\
      [--cache PATH] [--sample N] [--output OUT.jsonl] [--summary OUT.json] \\
      [--max-candidates 5]

  --cod-dir defaults to the crystal folder of delfin.weddell._config (WEDDELL_CRYSTAL_DIR);
  without either the script refuses.  --cache names a JSON file for the formula
  index; without it the index is rebuilt on every run.

OUTPUT
  JSONL: path, frame_idx, smiles, formula, n_candidates,
         best_cod_id, best_rmsd, mean_rmsd_top3
  Summary: cod_rmsd_mean, cod_rmsd_median, cod_n_matched, cod_n_below_1A
"""
from __future__ import annotations

import argparse
import json
import math
import os
import re
import sys
from pathlib import Path
from collections import Counter
from typing import Dict, List, Tuple

from delfin.weddell import _config

_HERE = Path(__file__).resolve().parent

from delfin.weddell.detectors._crystal_api_utils import (  # noqa: E402
    parse_xyz_frames, iter_xyz_archive, safe_mean, safe_median,
)


DEFAULT_COD_DIR = _config.crystal_dir()   # None unless WEDDELL_CRYSTAL_DIR is set
DEFAULT_CACHE = None                      # no cache file unless --cache is given


# ----------------------------------------------------------------------------
# Hill-formula helpers
# ----------------------------------------------------------------------------

_HEADER_RE = re.compile(r"formula:([A-Za-z0-9]+)")


def hill_formula(atoms) -> str:
    """Return Hill formula from a list of (element, coord) tuples."""
    counts = Counter(e for e, _ in atoms)
    parts = []
    # Hill: C first, H second, then others alphabetical
    for el in ("C", "H"):
        if el in counts:
            n = counts.pop(el)
            parts.append(f"{el}{n if n > 1 else ''}")
    for el in sorted(counts):
        n = counts[el]
        parts.append(f"{el}{n if n > 1 else ''}")
    return "".join(parts)


def build_cod_index(cod_dir: str, cache: str, force: bool = False) -> Dict[str, List[str]]:
    """Build {formula: [cod_id, ...]} cache scanning COD-clean XYZ headers.

    Headers are 2 lines:  '<n>\\nCOD:<id> metal:<X> formula:<F> hapto:<h>'
    Cache is a JSON dict written to `cache` (skipped when `cache` is None).
    """
    if cache and os.path.isfile(cache) and not force:
        try:
            with open(cache) as fh:
                data = json.load(fh)
            if isinstance(data, dict) and data:
                return data
        except Exception:
            pass

    sys.stderr.write(f"[cod-rmsd] building formula index over {cod_dir} (one-time)...\n")
    idx: Dict[str, List[str]] = {}
    n = 0
    for f in sorted(os.listdir(cod_dir)):
        if not f.endswith(".xyz"):
            continue
        n += 1
        cod_id = f[:-4]
        path = os.path.join(cod_dir, f)
        try:
            with open(path) as fh:
                first_lines = [fh.readline(), fh.readline()]
        except Exception:
            continue
        if len(first_lines) < 2:
            continue
        m = _HEADER_RE.search(first_lines[1])
        if not m:
            continue
        formula = m.group(1)
        idx.setdefault(formula, []).append(cod_id)
        if n % 5000 == 0:
            sys.stderr.write(f"  scanned {n}, {len(idx)} unique formulas\n")
    sys.stderr.write(f"[cod-rmsd] indexed {n} files → {len(idx)} formulas\n")
    if cache:
        os.makedirs(os.path.dirname(os.path.abspath(cache)) or ".", exist_ok=True)
        with open(cache, "w") as fh:
            json.dump(idx, fh)
    return idx


# ----------------------------------------------------------------------------
# Greedy Kabsch via element-tuple matching
# ----------------------------------------------------------------------------

def _greedy_match(query_atoms, ref_atoms) -> Tuple[List[int], List[int]]:
    """Element-tuple greedy nearest-neighbour matching.  Returns two
    index-lists into query and ref of equal length.  Caller does the Kabsch.
    """
    # Group ref by element
    ref_by_el: Dict[str, List[int]] = {}
    for j, (e, _) in enumerate(ref_atoms):
        ref_by_el.setdefault(e, []).append(j)
    used = set()
    q_idx, r_idx = [], []
    for i, (e, p) in enumerate(query_atoms):
        cands = ref_by_el.get(e, [])
        # nearest unused
        best_j = -1
        best_d = 1e9
        for j in cands:
            if j in used:
                continue
            q = ref_atoms[j][1]
            d = ((p[0]-q[0])**2 + (p[1]-q[1])**2 + (p[2]-q[2])**2)
            if d < best_d:
                best_d = d
                best_j = j
        if best_j >= 0:
            q_idx.append(i)
            r_idx.append(best_j)
            used.add(best_j)
    return q_idx, r_idx


def kabsch_rmsd(query_atoms, ref_atoms) -> float:
    """Compute element-tuple greedy Kabsch RMSD."""
    try:
        import numpy as np
    except Exception:
        return float("nan")
    qi, ri = _greedy_match(query_atoms, ref_atoms)
    if len(qi) < 3:
        return float("nan")
    P = np.array([query_atoms[i][1] for i in qi])
    Q = np.array([ref_atoms[j][1] for j in ri])
    Pc = P - P.mean(axis=0)
    Qc = Q - Q.mean(axis=0)
    H = Pc.T @ Qc
    U, S, Vt = np.linalg.svd(H)
    d = float(np.linalg.det(Vt.T @ U.T))
    D = np.diag([1, 1, 1 if d > 0 else -1])
    R = Vt.T @ D @ U.T
    P_rot = Pc @ R.T
    diff = P_rot - Qc
    return float(((diff**2).sum(axis=1).mean()) ** 0.5)


def parse_cod(path: str):
    """Parse a single-frame COD XYZ.  Returns list of (el, (x,y,z))."""
    with open(path) as fh:
        lines = fh.read().splitlines()
    if len(lines) < 3:
        return []
    try:
        n = int(lines[0].strip())
    except Exception:
        return []
    atoms = []
    for ln in lines[2:2+n]:
        p = ln.split()
        if len(p) < 4:
            continue
        try:
            atoms.append((p[0], (float(p[1]), float(p[2]), float(p[3]))))
        except Exception:
            continue
    return atoms


def _smiles_from_comment(comment: str) -> str:
    if not comment:
        return ""
    for tok in comment.split():
        if tok.startswith("smi="):
            return tok[4:]
    return ""


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("archive")
    ap.add_argument("--cod-dir", default=DEFAULT_COD_DIR,
                    help="folder of cleaned COD <id>.xyz files (default: WEDDELL_CRYSTAL_DIR)")
    ap.add_argument("--cache", default=DEFAULT_CACHE,
                    help="JSON cache of the formula index (default: none, rebuilt each run)")
    ap.add_argument("--sample", type=int, default=None)
    ap.add_argument("--output", default=None)
    ap.add_argument("--summary", default=None)
    ap.add_argument("--max-candidates", type=int, default=5)
    ap.add_argument("--rebuild-cache", action="store_true")
    args = ap.parse_args()

    if not args.cod_dir or not os.path.isdir(args.cod_dir):
        sys.stderr.write("[cod-rmsd] ERROR: pass --cod-dir or set WEDDELL_CRYSTAL_DIR "
                         "to the folder of cleaned COD xyz files\n")
        return 2
    idx = build_cod_index(args.cod_dir, args.cache, force=args.rebuild_cache)

    records = []
    n_files = n_frames = n_matched = n_below_1A = 0
    rmsds: List[float] = []

    for xyz_path in iter_xyz_archive(args.archive, sample=args.sample):
        n_files += 1
        try:
            frames = list(parse_xyz_frames(xyz_path))
        except Exception as e:
            records.append({"path": xyz_path, "frame_idx": -1,
                            "error": f"parse: {type(e).__name__}: {e}"})
            continue
        for fi, (comment, atoms) in enumerate(frames):
            n_frames += 1
            formula = hill_formula(atoms)
            rec = {
                "path": xyz_path, "frame_idx": fi,
                "smiles": _smiles_from_comment(comment),
                "formula": formula,
            }
            cands = idx.get(formula, [])
            rec["n_candidates"] = len(cands)
            if not cands:
                records.append(rec)
                continue
            # Cap candidates to keep this tractable
            cands = cands[: args.max_candidates]
            per_cand = []
            for cod_id in cands:
                cod_path = os.path.join(args.cod_dir, f"{cod_id}.xyz")
                ref_atoms = parse_cod(cod_path)
                if not ref_atoms:
                    continue
                r = kabsch_rmsd(atoms, ref_atoms)
                if math.isfinite(r):
                    per_cand.append((cod_id, r))
            if per_cand:
                per_cand.sort(key=lambda x: x[1])
                rec["best_cod_id"] = per_cand[0][0]
                rec["best_rmsd"] = per_cand[0][1]
                top3 = [r for _, r in per_cand[:3]]
                rec["mean_rmsd_top3"] = safe_mean(top3)
                rmsds.append(per_cand[0][1])
                n_matched += 1
                if per_cand[0][1] < 1.0:
                    n_below_1A += 1
            records.append(rec)

    if args.output:
        os.makedirs(os.path.dirname(os.path.abspath(args.output)) or ".", exist_ok=True)
        with open(args.output, "w") as fh:
            for r in records:
                fh.write(json.dumps(r, sort_keys=True) + "\n")
        sys.stderr.write(f"[cod-rmsd] wrote {len(records)} records → {args.output}\n")

    summary = {
        "archive": args.archive,
        "n_files": n_files,
        "n_frames": n_frames,
        "cod_n_matched": n_matched,
        "cod_n_below_1A": n_below_1A,
        "cod_rmsd_mean": safe_mean(rmsds),
        "cod_rmsd_median": safe_median(rmsds),
    }
    sys.stderr.write(json.dumps(summary, indent=2, sort_keys=True) + "\n")
    if args.summary:
        with open(args.summary, "w") as fh:
            json.dump(summary, fh, indent=2, sort_keys=True)
        sys.stderr.write(f"[cod-rmsd] summary → {args.summary}\n")


if __name__ == "__main__":
    main()
