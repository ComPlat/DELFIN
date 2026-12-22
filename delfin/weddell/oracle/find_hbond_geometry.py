#!/usr/bin/env python3
"""find_hbond_geometry.py — CCDC-extended detector #3 (H-bond geometry).

Uses `ccdc.molecule.Molecule.hbonds(HBondCriterion(path_length_range=(1, 999)))`
to score the geometry of every intramolecular hydrogen-bond candidate.

Caveats observed during build (CCDC 3.7.0):
  * `HBond.length` (H...A) and `HBond.angle` (D-H...A) are populated only when
    CCDC's bond perception traces a discrete donor-H-acceptor path; on raw
    obabel-MOL2 output this is often None even when hydrogens are present.
  * `HBond.da_distance` (donor-acceptor through-space distance) IS always
    populated and is the primary geometric quantity.

To get a robust angle estimate we therefore:
  1.  let CCDC enumerate every donor/acceptor pair whose D-A distance falls
      in the H-bond window (path_length_range=(1, 999), require_hydrogens=False),
  2.  identify the donor atom (`is_donor`) and the acceptor atom (`is_acceptor`)
      in our XYZ coordinate frame,
  3.  for the donor, scan our XYZ for any H atom bonded to that donor (covrad
      cutoff), then compute the D-H...A angle directly from coordinates.

Geometry score per H-bond:
    g = clamp((dha_angle - 120) / 60, 0, 1)  *  clamp((3.2 - HA_dist) / 1.0, 0, 1)
  → 1.0 for ideal linear short H-bond, 0 for bent/long.

Output JSONL (per XYZ frame):
    path, frame_idx, smiles
    n_hbonds, n_geom_outliers   (DHA < 120° OR H...A > 2.8 Å)
    mean_dha_angle              (°)
    mean_hbond_length           (Å, H...A)
    mean_da_distance            (Å, D...A)
    mean_geometry_score         (0–1)

Aggregate JSON:
    hbond_n_geom_outliers_per_frame  (mean across frames)
    hbond_mean_geometry_score        (mean across all hbonds in archive)
    hbond_total                      (overall count)

USAGE
    python find_hbond_geometry.py <archive_dir|xyz> \\
        [--sample N] [--output OUT.jsonl] [--summary OUT.json]
"""
from __future__ import annotations

import argparse
import json
import math
import os
import sys
import tempfile
from pathlib import Path
from typing import List, Optional, Tuple

_HERE = Path(__file__).resolve().parent

from delfin.weddell.detectors._crystal_api_utils import (  # noqa: E402
    COVRAD, COVRAD_DEFAULT, BOND_TOL,
    in_ccdc_env, iter_xyz_archive, parse_xyz_frames,
    reexec_in_ccdc_env, safe_mean, safe_median, xyz_to_mol2, _dist,
)


def _smiles_from_comment(comment: str) -> str:
    if not comment:
        return ""
    for tok in comment.split():
        if tok.startswith("smi="):
            return tok[4:]
    return ""


def _angle_deg(a, b, c) -> float:
    """Angle at vertex b given Cartesian points a, b, c (degrees)."""
    ux, uy, uz = a[0] - b[0], a[1] - b[1], a[2] - b[2]
    vx, vy, vz = c[0] - b[0], c[1] - b[1], c[2] - b[2]
    nu = math.sqrt(ux * ux + uy * uy + uz * uz)
    nv = math.sqrt(vx * vx + vy * vy + vz * vz)
    if nu < 1e-9 or nv < 1e-9:
        return float("nan")
    cos = (ux * vx + uy * vy + uz * vz) / (nu * nv)
    cos = max(-1.0, min(1.0, cos))
    return math.degrees(math.acos(cos))


def _bonded_h(donor_idx: int, atoms) -> List[int]:
    """Return indices of H atoms covalently bonded to atoms[donor_idx]."""
    ed, pd = atoms[donor_idx]
    rd = COVRAD.get(ed, COVRAD_DEFAULT)
    out = []
    for j, (e, p) in enumerate(atoms):
        if j == donor_idx or e != "H":
            continue
        rj = COVRAD.get(e, COVRAD_DEFAULT)
        cutoff = (rd + rj) * BOND_TOL
        if _dist(pd, p) <= cutoff:
            out.append(j)
    return out


def detect_one_frame(atoms) -> dict:
    from ccdc.io import MoleculeReader  # license-guard: allow
    from ccdc.molecule import Molecule  # license-guard: allow

    with tempfile.TemporaryDirectory(prefix="ccdc_hb_") as td:
        try:
            mol2 = xyz_to_mol2(atoms, td)
        except Exception as e:
            return {"error": f"obabel: {type(e).__name__}: {e}"}
        try:
            mol = MoleculeReader(mol2)[0]
        except Exception as e:
            return {"error": f"MoleculeReader: {type(e).__name__}: {e}"}

        hbc = Molecule.HBondCriterion()
        hbc.path_length_range = (1, 999)
        hbc.require_hydrogens = False       # see module docstring
        hbc.distance_range = (-1.0, 1.0)    # vdw-corrected window
        try:
            hbs = mol.hbonds(hbond_criterion=hbc)
        except Exception as e:
            return {"error": f"hbonds: {type(e).__name__}: {e}"}

    angles: List[float] = []
    ha_lens: List[float] = []
    da_lens: List[float] = []
    geom_scores: List[float] = []
    n_outliers = 0

    for h in hbs:
        a0, a1 = h.atoms[0], h.atoms[1]
        try:
            i0 = a0.index
            i1 = a1.index
        except Exception:
            continue
        if i0 < 0 or i1 < 0 or i0 >= len(atoms) or i1 >= len(atoms):
            continue
        # decide which is donor (is_donor or has bonded H)
        donor_idx, acc_idx = i0, i1
        if a1.is_donor and not a0.is_donor:
            donor_idx, acc_idx = i1, i0

        # Through-space D...A
        da = float(h.da_distance) if h.da_distance is not None else _dist(
            atoms[donor_idx][1], atoms[acc_idx][1])
        da_lens.append(da)

        # Find a bonded H on the donor
        h_candidates = _bonded_h(donor_idx, atoms)
        if not h_candidates:
            # no usable hydrogen — skip geometry, count as candidate hbond
            continue
        # Pick the H closest to the acceptor (most likely the actual H-bond H)
        best_h_idx = min(h_candidates, key=lambda hi: _dist(atoms[hi][1], atoms[acc_idx][1]))
        ha = _dist(atoms[best_h_idx][1], atoms[acc_idx][1])
        ang = _angle_deg(atoms[donor_idx][1], atoms[best_h_idx][1], atoms[acc_idx][1])
        if ha > 4.0:
            continue   # implausible — donor's H points the wrong way
        ha_lens.append(ha)
        angles.append(ang)
        # geometry score: linearity × shortness
        ang_score = max(0.0, min(1.0, (ang - 120.0) / 60.0))
        len_score = max(0.0, min(1.0, (3.2 - ha) / 1.0))
        g = ang_score * len_score
        geom_scores.append(g)
        if ang < 120.0 or ha > 2.8:
            n_outliers += 1

    return {
        "n_hbonds": len(hbs),
        "n_geom_outliers": n_outliers,
        "mean_dha_angle": safe_mean(angles),
        "mean_hbond_length": safe_mean(ha_lens),
        "mean_da_distance": safe_mean(da_lens),
        "mean_geometry_score": safe_mean(geom_scores),
        "n_hbonds_with_angle": len(angles),
    }


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("archive")
    ap.add_argument("--sample", type=int, default=None)
    ap.add_argument("--output", default=None)
    ap.add_argument("--summary", default=None)
    args = ap.parse_args()

    reexec_in_ccdc_env()
    if not in_ccdc_env():
        sys.stderr.write("FATAL: ccdc env unavailable\n")
        sys.exit(2)

    records = []
    n_files = n_frames = n_err = 0
    outlier_per_frame = []
    all_geom_scores = []
    total_hb = 0

    for xyz_path in iter_xyz_archive(args.archive, sample=args.sample):
        n_files += 1
        try:
            frames = list(parse_xyz_frames(xyz_path))
        except Exception as e:
            n_err += 1
            records.append({"path": xyz_path, "frame_idx": -1,
                            "error": f"parse: {type(e).__name__}: {e}"})
            continue
        for fi, (comment, atoms) in enumerate(frames):
            n_frames += 1
            rec = {"path": xyz_path, "frame_idx": fi,
                   "smiles": _smiles_from_comment(comment)}
            try:
                rec.update(detect_one_frame(atoms))
            except Exception as e:
                rec["error"] = f"detect: {type(e).__name__}: {e}"
                n_err += 1
            if "n_geom_outliers" in rec:
                outlier_per_frame.append(rec["n_geom_outliers"])
                total_hb += rec["n_hbonds"]
                if rec.get("mean_geometry_score") == rec.get("mean_geometry_score"):
                    g = rec.get("mean_geometry_score")
                    if g is not None and not math.isnan(g):
                        # weight by n_hbonds_with_angle
                        w = rec.get("n_hbonds_with_angle", 0)
                        for _ in range(w):
                            all_geom_scores.append(g)
            records.append(rec)

    if args.output:
        os.makedirs(os.path.dirname(os.path.abspath(args.output)) or ".", exist_ok=True)
        with open(args.output, "w") as fh:
            for r in records:
                fh.write(json.dumps(r, sort_keys=True) + "\n")
        sys.stderr.write(f"[hbond-geom] wrote {len(records)} records → {args.output}\n")
    else:
        for r in records:
            print(json.dumps(r, sort_keys=True))

    summary = {
        "archive": args.archive,
        "n_files": n_files,
        "n_frames": n_frames,
        "n_errors": n_err,
        "hbond_total": total_hb,
        "hbond_n_geom_outliers_per_frame": safe_mean(outlier_per_frame),
        "hbond_n_geom_outliers_median": safe_median(outlier_per_frame),
        "hbond_mean_geometry_score": safe_mean(all_geom_scores),
    }
    sys.stderr.write(json.dumps(summary, indent=2, sort_keys=True) + "\n")
    if args.summary:
        with open(args.summary, "w") as fh:
            json.dump(summary, fh, indent=2, sort_keys=True)
        sys.stderr.write(f"[hbond-geom] summary → {args.summary}\n")


if __name__ == "__main__":
    main()
