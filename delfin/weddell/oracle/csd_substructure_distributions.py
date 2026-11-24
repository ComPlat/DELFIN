#!/usr/bin/env python3
"""csd_substructure_distributions.py — Per-motif CSD-empirical distributions.

Uses `ccdc.search.SubstructureSearch.add_distance_measurement()` /
`add_angle_measurement()` to harvest CSD-wide empirical geometric
distributions for custom SMARTS patterns relevant to TMC builders.

Two roles
---------
  (A) BUILD MODE (default, --build):
      Run the substructure search ONCE against CSD for each predefined
      SMARTS template; cache the (mean, sd, n_obs) of each measurement to a
      JSON file.  This is expensive (~30-300 s per template) but only run
      once.

  (B) SCORE MODE (--archive):
      For each XYZ in an input pool, compute the same geometric quantity
      using local geometry (no CCDC call); emit a per-frame z-score and a
      per-pool aggregate "n_unusual" / "mean_abs_z".

Predefined TMC-relevant templates
---------------------------------
  csp3-csp3 distance       [C]-[C]              d
  csp2-csp2 distance       [c]-[c] (aromatic)   d
  csp3-N distance          [C]-[N]              d
  csp3-O distance          [C]-[O]              d
  acac CO distance         [C](=O)-[C]=[C]-[O]  d(C=O)
  pyridine CN distance     [c]:[n]:[c]          d(c-n)
  chelate-ring 5-bite      D-C-C-D' / 2 atoms apart  d_donor-donor
  M-N distance template    [#7]-[Sc,Ti,...]     d (M-N)

USAGE
  # 1) Build CSD distributions (one-time, ~5-30 min depending on motif count)
  python csd_substructure_distributions.py --build \\
      --cache PATH

  # 2) Score a pool against cached distributions
  python csd_substructure_distributions.py <archive> \\
      [--sample N] [--cache PATH] [--output OUT.jsonl] [--summary OUT.json]

OUTPUT (build):
  JSON cache `{template_name: {"mu": mean, "sd": sd, "n_obs": n, ...}}`

OUTPUT (score JSONL per (path, frame_idx)):
  path, frame_idx, smiles
  n_motifs_evaluated, n_unusual (|z|>2), mean_abs_z
  per_motif_summary: {template: {"n_observed": k, "mean_z": ...}}

OUTPUT (score summary JSON):
  substructure_n_unusual_per_frame, substructure_mean_abs_z,
  substructure_n_templates_used
"""
from __future__ import annotations

import argparse
import json
import math
import os
import sys
from pathlib import Path
from typing import Dict, List, Tuple

_HERE = Path(__file__).resolve().parent

from delfin.weddell import _config  # noqa: E402
from delfin.weddell.detectors._crystal_api_utils import (  # noqa: E402
    COVRAD, COVRAD_DEFAULT, BOND_TOL,
    in_ccdc_env, iter_xyz_archive, parse_xyz_frames,
    reexec_in_ccdc_env, safe_mean, safe_median, _dist,
)


# The cache is a locally generated calibration table: it lives in the user's
# calibration folder (WEDDELL_CALIBRATION_DIR) and is not part of the distribution.
DEFAULT_CACHE = os.path.join(_config.calibration_dir(), "csd_substructure_distributions.json")


# Each template: (name, SMARTS, kind, atom indices for measurement, max_hits)
# kind = "distance"  -> args (atom_a, atom_b)
# kind = "angle"     -> args (atom_a, vertex_b, atom_c)
# kind = "torsion"   -> args (atom_a, atom_b, atom_c, atom_d)
TEMPLATES = [
    # name,               SMARTS,        kind,       atoms,       max_hits
    ("csp3_csp3_d",       "[CX4]-[CX4]", "distance", (0, 1),      500),
    ("csp2_csp2_d",       "[c]-[c]",     "distance", (0, 1),      500),
    ("csp3_N_d",          "[CX4]-[NX3]", "distance", (0, 1),      500),
    ("csp3_O_d",          "[CX4]-[OX2]", "distance", (0, 1),      500),
    ("amide_CO_d",        "C(=O)N",      "distance", (0, 1),      500),
    ("pyridine_cn_d",     "[cH0]:[nX2]:[cH]", "distance", (0, 1), 500),
    ("aromatic_ring_dim", "c1ccccc1",    "distance", (0, 3),      300),  # para
    ("M_N_d_3d",          "[Mn,Fe,Co,Ni,Cu,Zn]-[N]", "distance", (0, 1), 500),
    ("M_O_d_3d",          "[Mn,Fe,Co,Ni,Cu,Zn]-[O]", "distance", (0, 1), 500),
    ("M_Cl_d_3d",         "[Mn,Fe,Co,Ni,Cu,Zn]-[Cl]", "distance", (0, 1), 500),
]


def _smiles_from_comment(comment: str) -> str:
    if not comment:
        return ""
    for tok in comment.split():
        if tok.startswith("smi="):
            return tok[4:]
    return ""


# ---------------------------------------------------------------------------
# Build mode — CSD search per template
# ---------------------------------------------------------------------------

def build_distributions(cache_path: str, max_hits_global: int = 500,
                        verbose: bool = True) -> dict:
    """Run SubstructureSearch for each template, harvest measurements,
    compute (mu, sd, n_obs); write JSON cache."""
    from ccdc.search import SubstructureSearch, SMARTSSubstructure  # license-guard: allow

    out: Dict[str, dict] = {}
    for name, smarts, kind, idxs, max_hits in TEMPLATES:
        if verbose:
            sys.stderr.write(f"[substr-build] {name}  SMARTS='{smarts}'  kind={kind}  "
                             f"max_hits={min(max_hits, max_hits_global)}\n")
        try:
            q = SMARTSSubstructure(smarts)
            sub = SubstructureSearch()
            sub.add_substructure(q)
            if kind == "distance":
                sub.add_distance_measurement("m", 0, idxs[0], 0, idxs[1])
            elif kind == "angle":
                sub.add_angle_measurement("m", 0, idxs[0], 0, idxs[1], 0, idxs[2])
            elif kind == "torsion":
                sub.add_torsion_angle_measurement("m", 0, idxs[0], 0, idxs[1],
                                                  0, idxs[2], 0, idxs[3])
            else:
                continue
            sub.settings.max_hit_structures = min(max_hits, max_hits_global)
            sub.settings.max_hits_per_structure = 1
            sub.settings.has_3d_coordinates = True
            sub.settings.no_disorder = True
            sub.settings.no_errors = True
            hits = sub.search()
        except Exception as e:
            sys.stderr.write(f"  FAIL: {type(e).__name__}: {e}\n")
            out[name] = {"error": f"{type(e).__name__}: {e}"}
            continue

        vals: List[float] = []
        for h in hits:
            try:
                m = h.measurements.get("m")
                if m is None:
                    continue
                v = float(m)
                if math.isfinite(v):
                    vals.append(v)
            except Exception:
                continue

        if not vals:
            out[name] = {"error": "no measurements harvested"}
            continue

        mu = sum(vals) / len(vals)
        var = sum((v - mu) ** 2 for v in vals) / max(len(vals) - 1, 1)
        sd = math.sqrt(var)
        out[name] = {
            "smarts": smarts,
            "kind": kind,
            "atom_indices": list(idxs),
            "mu": mu,
            "sd": sd,
            "n_obs": len(vals),
            "v_min": min(vals),
            "v_max": max(vals),
        }
        if verbose:
            sys.stderr.write(f"  -> mu={mu:.3f}, sd={sd:.3f}, n={len(vals)}\n")

    os.makedirs(os.path.dirname(os.path.abspath(cache_path)) or ".", exist_ok=True)
    with open(cache_path, "w") as fh:
        json.dump(out, fh, indent=2, sort_keys=True)
    sys.stderr.write(f"[substr-build] wrote cache → {cache_path}\n")
    return out


# ---------------------------------------------------------------------------
# Score mode — local geometry only (no CCDC call), z-scores per template
# ---------------------------------------------------------------------------

# Lightweight SMARTS matcher per template — purely heuristic, just enough to
# pick up "aromatic ring C-C" etc. from raw XYZ + obabel.  We don't actually
# call RDKit here to keep this CCDC-env-free for score mode.

def _build_local_graph(atoms):
    """Build bond list via covalent-radius heuristic + neighbour lists."""
    n = len(atoms)
    nbrs: List[List[int]] = [[] for _ in range(n)]
    for i in range(n):
        ei, pi = atoms[i]
        ri = COVRAD.get(ei, COVRAD_DEFAULT)
        for j in range(i + 1, n):
            ej, pj = atoms[j]
            rj = COVRAD.get(ej, COVRAD_DEFAULT)
            cutoff = (ri + rj) * BOND_TOL
            if _dist(pi, pj) <= cutoff:
                nbrs[i].append(j)
                nbrs[j].append(i)
    return nbrs


def _find_pairs(atoms, nbrs, el_a: List[str], el_b: List[str], min_d: float, max_d: float):
    """Find heavy-atom pairs i-j (bonded) where element[i] in el_a and
    element[j] in el_b.  Returns list of (i, j, distance)."""
    out = []
    for i, (ei, pi) in enumerate(atoms):
        if ei not in el_a:
            continue
        for j in nbrs[i]:
            ej, pj = atoms[j]
            if ej not in el_b:
                continue
            d = _dist(pi, pj)
            if min_d <= d <= max_d:
                out.append((i, j, d))
    return out


def _score_one_frame(atoms, cache: dict) -> dict:
    """Compute per-template z-scores using local geometry only."""
    nbrs = _build_local_graph(atoms)
    n_motifs = 0
    n_unusual = 0
    all_abs_z: List[float] = []
    per_motif: Dict[str, dict] = {}

    # --- distance templates (subset that's easy to detect locally) ---
    M_3D = ["Mn", "Fe", "Co", "Ni", "Cu", "Zn"]

    DETECTORS = [
        ("csp3_csp3_d", ["C"], ["C"], 1.30, 1.80),
        ("csp2_csp2_d", ["C"], ["C"], 1.30, 1.55),   # tighter for aromatic
        ("csp3_N_d", ["C"], ["N"], 1.30, 1.70),
        ("csp3_O_d", ["C"], ["O"], 1.30, 1.70),
        ("amide_CO_d", ["C"], ["O"], 1.15, 1.30),     # C=O
        ("M_N_d_3d", M_3D, ["N"], 1.80, 2.60),
        ("M_O_d_3d", M_3D, ["O"], 1.70, 2.50),
        ("M_Cl_d_3d", M_3D, ["Cl"], 2.00, 2.80),
    ]
    for name, el_a, el_b, dmin, dmax in DETECTORS:
        ref = cache.get(name)
        if not ref or "mu" not in ref:
            continue
        mu, sd = ref["mu"], ref["sd"]
        if sd <= 0:
            continue
        pairs = _find_pairs(atoms, nbrs, el_a, el_b, dmin, dmax)
        zs = []
        for _, _, d in pairs:
            z = (d - mu) / sd
            zs.append(z)
            n_motifs += 1
            all_abs_z.append(abs(z))
            if abs(z) > 2.0:
                n_unusual += 1
        if zs:
            per_motif[name] = {
                "n_observed": len(zs),
                "mean_z": safe_mean(zs),
                "mean_abs_z": safe_mean([abs(z) for z in zs]),
            }

    return {
        "n_motifs_evaluated": n_motifs,
        "n_unusual": n_unusual,
        "mean_abs_z": safe_mean(all_abs_z),
        "per_motif_summary": per_motif,
    }


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("archive", nargs="?", default=None,
                    help="(score mode) pool dir or single XYZ")
    ap.add_argument("--build", action="store_true",
                    help="Build CSD distributions and write cache (requires ccdc env)")
    ap.add_argument("--cache", default=DEFAULT_CACHE,
                    help="JSON cache of the harvested distributions (default: "
                         "csd_substructure_distributions.json in WEDDELL_CALIBRATION_DIR)")
    ap.add_argument("--sample", type=int, default=None)
    ap.add_argument("--output", default=None)
    ap.add_argument("--summary", default=None)
    ap.add_argument("--rebuild", action="store_true",
                    help="Force rebuild cache even if present")
    ap.add_argument("--max-hits", type=int, default=500)
    args = ap.parse_args()

    if args.build:
        reexec_in_ccdc_env()
        if not in_ccdc_env():
            sys.stderr.write("FATAL: ccdc env unavailable for --build\n")
            sys.exit(2)
        build_distributions(args.cache, max_hits_global=args.max_hits, verbose=True)
        sys.exit(0)

    # Score mode
    if not args.archive:
        sys.stderr.write("FATAL: archive required (score mode)\n")
        sys.exit(2)

    if not os.path.isfile(args.cache) or args.rebuild:
        sys.stderr.write(f"[substr-score] cache missing or --rebuild — building first\n")
        reexec_in_ccdc_env()
        if not in_ccdc_env():
            sys.stderr.write("FATAL: ccdc env required to build cache\n")
            sys.exit(2)
        build_distributions(args.cache, max_hits_global=args.max_hits, verbose=True)

    with open(args.cache) as fh:
        cache = json.load(fh)

    records = []
    n_files = n_frames = n_err = 0
    unusual: List[float] = []
    abs_zs: List[float] = []
    n_templates_used = sum(1 for v in cache.values() if "mu" in v)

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
                rec.update(_score_one_frame(atoms, cache))
            except Exception as e:
                rec["error"] = f"score: {type(e).__name__}: {e}"
                n_err += 1
            if "n_unusual" in rec:
                unusual.append(float(rec["n_unusual"]))
                az = rec.get("mean_abs_z")
                if az is not None and not (isinstance(az, float) and math.isnan(az)):
                    abs_zs.append(az)
            records.append(rec)

    if args.output:
        os.makedirs(os.path.dirname(os.path.abspath(args.output)) or ".", exist_ok=True)
        with open(args.output, "w") as fh:
            for r in records:
                fh.write(json.dumps(r, sort_keys=True) + "\n")
        sys.stderr.write(f"[substr-score] wrote {len(records)} records → {args.output}\n")

    summary = {
        "archive": args.archive,
        "n_files": n_files,
        "n_frames": n_frames,
        "n_errors": n_err,
        "n_templates_used": n_templates_used,
        "substructure_n_unusual_per_frame": safe_mean(unusual),
        "substructure_mean_abs_z": safe_mean(abs_zs),
    }
    sys.stderr.write(json.dumps(summary, indent=2, sort_keys=True) + "\n")
    if args.summary:
        with open(args.summary, "w") as fh:
            json.dump(summary, fh, indent=2, sort_keys=True)
        sys.stderr.write(f"[substr-score] summary → {args.summary}\n")


if __name__ == "__main__":
    main()
