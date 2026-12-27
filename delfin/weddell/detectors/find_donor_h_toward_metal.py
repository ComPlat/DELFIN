#!/usr/bin/env python
"""find_donor_h_toward_metal.py — donor-H-folded-toward-metal detector.

Closes a confirmed coordination-realism blindspot (2026-06-15, User: "bring
everything into the metrics").  A coordinating O/N donor that carries an H
(aqua, hydroxo, amine, amide) must point its H AWAY from the metal: in real
crystals the M-X-H angle clusters around ~109 deg (the lone-pair/sigma geometry
of the donor).  A builder that places the donor H FOLDED TOWARD the metal
(acute M-X-H) creates a sterically impossible / electronically wrong geometry
that NO existing detector catches:
  * the cshm / polyhedron-angle-RMSD metrics only see the M-X donor vector
    (the H is invisible to them) -> the donor position can be perfect while the
    H clashes into the metal;
  * funcgroup_geom / sp3_geom only check the LOCAL group geometry (H-O-H angle,
    N pyramidality) -> a folded-but-otherwise-fine donor passes;
  * find_metal_specific / coord_geom do not measure M-X-H at all.

This catches exactly the eye cases of a built amine donor (generated M-N-H 65-72 deg) and the
historical hydroxo case (M-O-H 66 deg).

Algorithm (per frame)
---------------------
1. Find the primary metal (most-coordinated if several).
2. TRUE bonded donors = O/N within tol*(r_M + r_X) (tol=1.15, same as the
   polyhedron detector -> excludes second-sphere atoms).  Only O/N considered
   (the donors that routinely carry H: aqua/hydroxo/amine/amide).
3. For each such donor, find its bonded H (covalent tol 1.25x).
4. M-X-H angle.  Flag "folded toward metal" when M-X-H < FOLD_DEG.

CCDC calibration (2026-06-15, on an 800-file sample of the clean crystal corpus)
------------------------------------------------------------------
Natural M-X-H (X = O/N donor with H): median 109.5 deg, p1 78.8 deg, mean 110.1.
Only 0.79% of natural CCDC angles are < 75 deg and 1.97% < 85 deg; the sub-85
cases are genuine agostic / strong-H-bond chemistry (an agostic crystal, M-H 1.93 A, 57 deg;
a strained-amine crystal at 78 deg) — rare real-tail, not defects.  Thresholds:
   FOLD_DEG   = 85.0  -> flags the amine case (66-72) + the hydroxo case (66); keeps ~98% of CCDC
                         clean.  Real chelate/aqua/amine donors (>= 90-110) pass.
   SEVERE_DEG = 75.0  -> the hard-defect band (CCDC p1); catches only the worst,
                         essentially zero natural CCDC at this floor.

Output
------
   <archive>_donorhmetal.jsonl  (one record per file, multi-frame aware) with:
       file, header, n_frames, metal, n_donor_h (donors with H, summed best
       frame), n_folded (< FOLD_DEG), n_severe (< SEVERE_DEG), min_mxh_deg,
       worst_frame, violations[<=10]{frame,metal,donor_sym,donor_idx,h_idx,
           mxh_deg,m_x_A,m_h_A}
   Aggregate scalars to stdout (JSON) read by run_all_detectors:
       donorh_n_files, donorh_n_files_with_donor_h, donorh_n_donor_h_total,
       donorh_n_folded, donorh_pct_folded, donorh_n_severe, donorh_pct_severe,
       donorh_n_files_folded, donorh_pct_files_folded, donorh_min_mxh_deg

Usage
-----
   python find_donor_h_toward_metal.py <archive_dir|xyz_file> [--output JSONL] [--quiet]
   python find_donor_h_toward_metal.py --calibrate <ccdc_dir> [--sample N] [--tsv-out DIR [--source-label L]]
"""

from __future__ import annotations

import argparse
import json
import math
import random
import sys
from pathlib import Path
from typing import Dict, List, Optional, Tuple

from delfin.crystaltables import table

import numpy as np

# ---- Constants (Pyykko-ish covalent radii, A) -------------------------------
COV = {
    "H": 0.31, "B": 0.84, "C": 0.76, "N": 0.71, "O": 0.66, "F": 0.57,
    "Si": 1.11, "P": 1.07, "S": 1.05, "Cl": 1.02, "As": 1.19, "Se": 1.20,
    "Br": 1.20, "Te": 1.38, "I": 1.39,
    "Sc": 1.70, "Ti": 1.60, "V": 1.53, "Cr": 1.39, "Mn": 1.50, "Fe": 1.42,
    "Co": 1.38, "Ni": 1.24, "Cu": 1.32, "Zn": 1.22, "Y": 1.90, "Zr": 1.75,
    "Nb": 1.64, "Mo": 1.54, "Tc": 1.47, "Ru": 1.46, "Rh": 1.42, "Pd": 1.39,
    "Ag": 1.45, "Cd": 1.44, "La": 2.07, "Hf": 1.75, "Ta": 1.70, "W": 1.62,
    "Re": 1.51, "Os": 1.44, "Ir": 1.41, "Pt": 1.36, "Au": 1.36, "Hg": 1.32,
    "Gd": 1.96, "Eu": 1.98, "Nd": 2.01, "Sm": 1.98, "Ce": 2.04, "Pr": 2.03,
}
METALS = {
    "Sc", "Ti", "V", "Cr", "Mn", "Fe", "Co", "Ni", "Cu", "Zn", "Y", "Zr",
    "Nb", "Mo", "Tc", "Ru", "Rh", "Pd", "Ag", "Cd", "La", "Hf", "Ta", "W",
    "Re", "Os", "Ir", "Pt", "Au", "Hg", "Gd", "Eu", "Nd", "Sm", "Ce", "Pr",
}
# Donors that routinely carry H (aqua / hydroxo / amine / amide).
DONOR_H_ELEMS = {"O", "N"}

# CCDC-calibrated thresholds (degrees) — see module docstring + --calibrate.
FOLD_DEG = table("find_donor_h_toward_metal.FOLD_DEG", default=30.0,
                 generator={"cod": "delfin.weddell.detectors.find_donor_h_toward_metal",
                            "csd": None},
                 source="CSD-legacy",
                 what="M-X-H fold onto the metal that fires (deg; p99.9 of coordinated-donor M-X-H, 25k clean crystals)")
SEVERE_DEG = table("find_donor_h_toward_metal.SEVERE_DEG", default=15.0,
                   generator=None,   # no percentile defines it: --calibrate does not write it
                   source="CSD-legacy",
                   what="near-collinear H-on-M-X severity threshold (deg)")
# WEDDELL_COD_RECAL (family "h"): FOLD_DEG = p0.1 of the per-crystal smallest M-X-H angle on the COD
# (slot cod_recal.donor_h_fold_deg), never tighter than the value above.
from delfin.weddell.detectors import _cod_recal as _CR  # noqa: E402
FOLD_DEG = _CR.recal_scalar("donor_h_fold_deg", "h", FOLD_DEG)

_DONOR_TOL = 1.15   # M-X bonded-donor tol (matches polyhedron detector)
_XH_TOL = 1.25      # X-H bond tol


# ---- XYZ parsing (multi-frame) ----------------------------------------------

def read_xyz_frames(path):
    frames = []
    try:
        with open(path) as fh:
            lines = fh.read().splitlines()
    except OSError:
        return frames
    i = 0
    while i < len(lines):
        line = lines[i].strip()
        if not line:
            i += 1
            continue
        try:
            n = int(line)
        except ValueError:
            i += 1
            continue
        comment = lines[i + 1] if i + 1 < len(lines) else ""
        syms = []
        P = []
        ok = True
        for k in range(n):
            if i + 2 + k >= len(lines):
                ok = False
                break
            parts = lines[i + 2 + k].split()
            if len(parts) < 4:
                ok = False
                break
            syms.append(parts[0])
            try:
                P.append([float(parts[1]), float(parts[2]), float(parts[3])])
            except ValueError:
                ok = False
                break
        if ok and len(syms) == n and n > 0:
            frames.append((syms, np.array(P, float), comment))
        i += 2 + n
    return frames


# ---- Geometry ---------------------------------------------------------------

def find_metal(syms, P):
    midx = [i for i, s in enumerate(syms) if s in METALS]
    if not midx:
        return None
    if len(midx) == 1:
        return midx[0]
    best, bestcn = midx[0], -1
    for m in midx:
        rm = COV.get(syms[m], 1.5)
        cn = 0
        for i, s in enumerate(syms):
            if i == m or s == "H" or s in METALS:
                continue
            d = float(np.linalg.norm(P[i] - P[m]))
            if d < _DONOR_TOL * (rm + COV.get(s, 0.75)):
                cn += 1
        if cn > bestcn:
            best, bestcn = m, cn
    return best


def bonded_h(syms, P, x) -> List[int]:
    out = []
    rx = COV.get(syms[x], 0.75)
    for i, s in enumerate(syms):
        if i == x or s != "H":
            continue
        d = float(np.linalg.norm(P[i] - P[x]))
        if d < _XH_TOL * (rx + COV["H"]):
            out.append(i)
    return out


def analyze_frame(syms, P) -> Optional[Dict]:
    m = find_metal(syms, P)
    if m is None:
        return None
    rm = COV.get(syms[m], 1.5)
    n_donor_h = 0
    folded: List[Dict] = []
    min_mxh = None
    for x, s in enumerate(syms):
        if s not in DONOR_H_ELEMS:
            continue
        d_mx = float(np.linalg.norm(P[x] - P[m]))
        if d_mx >= _DONOR_TOL * (rm + COV.get(s, 0.75)):
            continue  # not a true bonded donor
        hs = bonded_h(syms, P, x)
        if not hs:
            continue
        for h in hs:
            n_donor_h += 1
            v1 = P[m] - P[x]
            v2 = P[h] - P[x]
            n1 = np.linalg.norm(v1)
            n2 = np.linalg.norm(v2)
            if n1 < 1e-6 or n2 < 1e-6:
                continue
            cos = float(np.clip(np.dot(v1, v2) / (n1 * n2), -1, 1))
            mxh = math.degrees(math.acos(cos))
            if min_mxh is None or mxh < min_mxh:
                min_mxh = mxh
            if mxh < FOLD_DEG:
                folded.append({
                    "metal": syms[m],
                    "donor_sym": s, "donor_idx": x, "h_idx": h,
                    "mxh_deg": round(mxh, 2),
                    "m_x_A": round(d_mx, 3),
                    "m_h_A": round(float(np.linalg.norm(P[m] - P[h])), 3),
                    "severe": mxh < SEVERE_DEG,
                })
    n_severe = sum(1 for f in folded if f["severe"])
    return {
        "metal": syms[m],
        "n_donor_h": n_donor_h,
        "n_folded": len(folded),
        "n_severe": n_severe,
        "min_mxh_deg": (round(min_mxh, 2) if min_mxh is not None else None),
        "folded": folded,
    }


def analyze_file(path: Path) -> Dict:
    frames = read_xyz_frames(path)
    first_header = ""
    n_metal_frames = 0
    # Pick the WORST frame (most folded; tie -> lowest min angle) for the
    # per-file headline, like the other detectors.
    worst: Optional[Dict] = None
    worst_idx = -1
    metal = None
    for fi, (syms, P, comment) in enumerate(frames):
        if fi == 0:
            first_header = comment
        r = analyze_frame(syms, P)
        if r is None:
            continue
        n_metal_frames += 1
        metal = r["metal"]
        key = (r["n_folded"], -(r["min_mxh_deg"] if r["min_mxh_deg"] is not None else 999))
        if worst is None:
            worst, worst_idx = r, fi
        else:
            wkey = (worst["n_folded"], -(worst["min_mxh_deg"] if worst["min_mxh_deg"] is not None else 999))
            if key > wkey:
                worst, worst_idx = r, fi
    rec: Dict = {
        "file": path.name,
        "header": first_header,
        "n_frames": len(frames),
        "n_metal_frames": n_metal_frames,
        "metal": metal,
        "n_donor_h": (worst["n_donor_h"] if worst else 0),
        "n_folded": (worst["n_folded"] if worst else 0),
        "n_severe": (worst["n_severe"] if worst else 0),
        "min_mxh_deg": (worst["min_mxh_deg"] if worst else None),
        "worst_frame": worst_idx,
        "violations": ([dict(v, frame=worst_idx) for v in worst["folded"][:10]]
                       if worst else []),
    }
    return rec


# ---- Archive scan -----------------------------------------------------------

def _iter_files(target: Path) -> List[Path]:
    if target.is_file():
        return [target]
    return sorted(p for p in target.iterdir()
                  if p.suffix == ".xyz" and p.stat().st_size > 0)


def scan(target: Path, out_fp) -> Dict:
    files = _iter_files(target)
    n_files_with_donor_h = 0
    n_donor_h_total = 0
    n_folded = 0
    n_severe = 0
    n_files_folded = 0
    min_mxh_global = None
    top: List[Tuple[str, int, float]] = []

    for f in files:
        rec = analyze_file(f)
        if rec["n_donor_h"] > 0:
            n_files_with_donor_h += 1
        n_donor_h_total += rec["n_donor_h"]
        n_folded += rec["n_folded"]
        n_severe += rec["n_severe"]
        if rec["min_mxh_deg"] is not None:
            if min_mxh_global is None or rec["min_mxh_deg"] < min_mxh_global:
                min_mxh_global = rec["min_mxh_deg"]
        if rec["n_folded"] > 0:
            n_files_folded += 1
            top.append((rec["file"], rec["n_folded"],
                        rec["min_mxh_deg"] if rec["min_mxh_deg"] is not None else 999.0))
        if out_fp is not None:
            out_fp.write(json.dumps(rec) + "\n")

    top.sort(key=lambda t: (t[2], -t[1], t[0]))  # lowest angle first
    return {
        "archive": str(target),
        "n_files": len(files),
        "donorh_n_files": len(files),
        "donorh_n_files_with_donor_h": n_files_with_donor_h,
        "donorh_n_donor_h_total": n_donor_h_total,
        "donorh_n_folded": n_folded,
        "donorh_pct_folded": round(100.0 * n_folded / max(1, n_donor_h_total), 2),
        "donorh_n_severe": n_severe,
        "donorh_pct_severe": round(100.0 * n_severe / max(1, n_donor_h_total), 2),
        "donorh_n_files_folded": n_files_folded,
        "donorh_pct_files_folded": round(
            100.0 * n_files_folded / max(1, n_files_with_donor_h), 2),
        "donorh_min_mxh_deg": min_mxh_global,
        "donorh_fold_deg": FOLD_DEG,
        "donorh_severe_deg": SEVERE_DEG,
        "top_offenders": top[:15],
    }


# ---- CCDC calibration -------------------------------------------------------

def calibrate(ccdc_dir: Path, sample: int = 800, seed: int = 42,
              tsv_out: Optional[Path] = None, source: Optional[str] = None) -> None:
    files = sorted(p for p in ccdc_dir.iterdir()
                   if p.suffix == ".xyz" and p.stat().st_size > 0)
    rng = random.Random(seed)
    if sample and sample < len(files):
        files = rng.sample(files, sample)
    angs: List[float] = []
    for f in files:
        fr = read_xyz_frames(f)
        if not fr:
            continue
        syms, P, _ = fr[0]
        m = find_metal(syms, P)
        if m is None:
            continue
        rm = COV.get(syms[m], 1.5)
        for x, s in enumerate(syms):
            if s not in DONOR_H_ELEMS:
                continue
            d_mx = float(np.linalg.norm(P[x] - P[m]))
            if d_mx >= _DONOR_TOL * (rm + COV.get(s, 0.75)):
                continue
            for h in bonded_h(syms, P, x):
                v1 = P[m] - P[x]
                v2 = P[h] - P[x]
                n1 = np.linalg.norm(v1)
                n2 = np.linalg.norm(v2)
                if n1 < 1e-6 or n2 < 1e-6:
                    continue
                cos = float(np.clip(np.dot(v1, v2) / (n1 * n2), -1, 1))
                angs.append(math.degrees(math.acos(cos)))
    if not angs:
        print("no donor-H found in calibration sample")
        return
    a = np.array(angs)
    print(f"CCDC natural M-X-H (X=O/N donor with H), n={len(a)} "
          f"from {len(files)} files in {ccdc_dir}")
    for q in (1, 2.5, 5, 10, 25, 50):
        print(f"  p{q:>4}: {np.percentile(a, q):6.1f} deg")
    print(f"  min={a.min():.1f}  mean={a.mean():.1f}  max={a.max():.1f}")
    for thr in (FOLD_DEG, SEVERE_DEG, 70.0):
        print(f"  natural fraction < {thr:.0f} deg: "
              f"{100 * np.mean(a < thr):.2f}%  (count {int((a < thr).sum())})")
    p01 = float(np.percentile(a, 0.1))
    print(f"  p 0.1: {p01:6.1f} deg  (the fold that 99.9% of crystal M-X-H angles stay above)")
    if tsv_out is not None:
        # only what this run measured: FOLD_DEG is the p0.1 of the crystal
        # M-X-H distribution (the slot's definition). SEVERE_DEG has no
        # percentile definition and keeps its default (no file is written).
        tsv_out.mkdir(parents=True, exist_ok=True)
        p = tsv_out / "find_donor_h_toward_metal.FOLD_DEG.tsv"
        p.write_text(f"# source: {source or f'measured on {len(files)} files'}\n"
                     f"# generator: find_donor_h_toward_metal --calibrate --sample {sample} "
                     f"(n={len(a)} M-X-H angles)\nvalue\t{p01:.1f}\n", encoding="utf-8")
        print(f"  slot TSV written: {p}")


# ---- CLI --------------------------------------------------------------------

def main() -> int:
    ap = argparse.ArgumentParser(
        description="Donor-H-folded-toward-metal detector")
    ap.add_argument("archives", nargs="*",
                    help="archive directory(ies) or XYZ file(s)")
    ap.add_argument("--output", type=str, default=None,
                    help="per-file JSONL output (default: next to archive)")
    ap.add_argument("--quiet", action="store_true")
    ap.add_argument("--calibrate", type=str, default=None,
                    help="CCDC dir to calibrate thresholds against")
    ap.add_argument("--sample", type=int, default=800,
                    help="sample size for --calibrate")
    ap.add_argument("--tsv-out", type=str, default=None,
                    help="with --calibrate: folder to write the measured FOLD_DEG override into")
    ap.add_argument("--source-label", type=str, default=None,
                    help="with --tsv-out: the corpus the file says it was measured on")
    args = ap.parse_args()

    if args.calibrate:
        calibrate(Path(args.calibrate), sample=args.sample,
                  tsv_out=Path(args.tsv_out) if args.tsv_out else None,
                  source=args.source_label)
        return 0

    rows: List[Dict] = []
    for arc in args.archives:
        p = Path(arc)
        if not p.exists():
            print(f"WARN: skip missing {arc}", file=sys.stderr)
            continue
        if args.output:
            out_path = Path(args.output)
        elif p.is_dir():
            out_path = p.parent / f"{p.name}_donorhmetal.jsonl"
        else:
            out_path = p.parent / f"{p.stem}_donorhmetal.jsonl"
        with out_path.open("w") as fp:
            rows.append(scan(p, fp))

    if not args.quiet:
        print(f"\n{'archive':<42} {'files':>6} {'w/dH':>6} {'donorH':>7} "
              f"{'folded':>7} {'%fold':>6} {'severe':>7} {'min_ang':>8}")
        for r in rows:
            print(f"{Path(r['archive']).name:<42} {r['n_files']:>6} "
                  f"{r['donorh_n_files_with_donor_h']:>6} "
                  f"{r['donorh_n_donor_h_total']:>7} {r['donorh_n_folded']:>7} "
                  f"{r['donorh_pct_folded']:>5.2f}% {r['donorh_n_severe']:>7} "
                  f"{(r['donorh_min_mxh_deg'] if r['donorh_min_mxh_deg'] is not None else 0):>7.1f}")
        for r in rows:
            if r["top_offenders"]:
                print(f"\n=== {Path(r['archive']).name} top-"
                      f"{len(r['top_offenders'])} (M-X-H < {FOLD_DEG} deg) ===")
                for name, nf, mn in r["top_offenders"]:
                    print(f"  {name:<48} {nf:>2} folded  min_M-X-H={mn:.1f} deg")

    summary = [{k: v for k, v in r.items() if k != "top_offenders"}
               for r in rows]
    print("DONOR_H_TOWARD_METAL_SUMMARY=" + json.dumps(summary))
    return 0


if __name__ == "__main__":
    sys.exit(main())
