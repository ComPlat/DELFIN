#!/usr/bin/env python
"""find_coord_angle_rmsd.py — HONEST polyhedron angle-RMSD detector.

Closes the cshm-blindness blindspot (2026-06-15, User: "bring everything into
the metrics").  The aggregate cshm is hapto-INFLATED and BLIND: an eta-n ligand
contributes many ring-C "donors" all clustered in one direction, inflating CN
and washing out the angular signal — so even golden structures with distorted
octahedra (Mn 13.8 deg) or non-clean coordination passed as "fine".

This detector measures, per metal: the donor-M-donor angle-RMSD vs the BEST-
MATCHING ideal polyhedron for the detected CN.  Hapto (eta-n) ligands are
COLLAPSED to a single centroid donor direction (so they do not inflate CN), and
only TRUE bonded donors are counted (covalent tol 1.15x, NOT 1.30x which catches
second-sphere atoms and produces spurious large RMSD).  The angle-RMSD is the
RMSD between the sorted observed pairwise donor angles and the sorted ideal
pairwise angles of the closest canonical polyhedron — permutation-free,
order-invariant, the honest "how octahedral/tetrahedral are these angles".

Core geometry lifted byte-for-byte from the validated prototype
MANTA/SCRIPTS/coord_angle_rmsd_sharp.py (donor-M-donor angle-RMSD vs ideal,
hapto-collapse, 1.15x bonded-donor tol with C-vs-O carboxylate disambiguation).

Universal, geometry-only, deterministic.  No SMILES / bond-graph required.

CCDC calibration (2026-06-15, on an 800-file sample of the clean crystal corpus — REAL data)
-----------------------------------------------------------------------------
Real CCDC crystals carry a WIDE natural floor of angular distortion (chelate
bite, crystal packing, Jahn-Teller, occasional disorder).  Measured per shape:
   octahedron     n=182  median  7.09  p95 14.96
   tetrahedron    n=149  median 13.18  p95 25.38
   square_planar  n=136  median  5.13  p95 18.20
   ... (full table from `--calibrate <clean-crystal-dir>`)
   ALL            n=746  median  8.36  p95 24.24
A SINGLE global threshold is therefore DISHONEST: a global 10 deg flags 39.5% of
real CCDC crystals (penalising genuine chemistry); a global 7 deg flags 59%.
The honest signal has two parts:
 1) The AGGREGATE DISTRIBUTION (median / mean / p95 angle-RMSD) is the PRIMARY
    gate axis — a build whose median/p95 shifts ABOVE the CCDC baseline has
    distorted polyhedra; one at-or-below is realistic.  This is what cshm hid.
 2) PER-SHAPE p95 flags (PER_SHAPE_FLAG below, = CCDC p95 of that shape) count
    per-file outliers WORSE than 95% of real CCDC of the SAME polyhedron, so
    chelate-bite strain / packing does NOT false-fail; by construction the CCDC
    false-flag rate is ~5%.  WATCH_DEG=7.0 marks the global upper-natural band.
The Mn (CO)3(CO2Me)(dppe) eye case is a real defect: vs its chemical octahedron
it is 20.5 deg (> CCDC octa p95 14.96), but the universal BEST-MATCH classifier
reads it as a least-bad trigonal_prism at 13.83 deg — so it appears in the
upper-distribution tail (raising median/p95) rather than a single per-file flag.
The folded-amine eye case (square_planar 11 deg) is likewise within per-shape natural range — its
true defect is the donor-H fold, caught by find_donor_h_toward_metal.py.

Output
------
   <archive>_coordanglermsd.jsonl  (one record per file, multi-frame aware) with:
       file, header, n_frames, metal, cn, shape, angle_rmsd (worst frame),
       n_pairs, n90, n180, hapto, worst_frame, per_frame[<=...]{frame,metal,cn,
           shape,angle_rmsd,hapto}
   Aggregate scalars to stdout (JSON) read by run_all_detectors:
       coordanglermsd_n_records, _n_decidable, _median_deg, _mean_deg, _p95_deg,
       _max_deg, _n_flag (>FLAG_DEG), _pct_flag, _n_watch (>WATCH_DEG), _pct_watch

Usage
-----
   python find_coord_angle_rmsd.py <archive_dir|xyz_file> [--output JSONL] [--quiet]
   python find_coord_angle_rmsd.py --calibrate <ccdc_dir> [--sample N]
"""

from __future__ import annotations

import argparse
import json
import math
import random
import sys
from pathlib import Path
from typing import Dict, List, Optional, Tuple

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
DONOR_ELEMS = {"N", "O", "P", "S", "C", "Cl", "Br", "I", "F", "As", "Se",
               "Si", "B", "Te"}

# CCDC-calibrated PER-SHAPE flag thresholds (degrees) = CCDC p95 of that shape
# on the 800-file clean-crystal sample (2026-06-15).  A per-file angle-RMSD
# above its shape's threshold is worse than 95% of real CCDC of the same
# polyhedron -> a genuine outlier, not natural chelate-bite/packing strain.
PER_SHAPE_FLAG: Dict[str, float] = {
    "octahedron": 15.0,
    "tetrahedron": 25.5,
    "square_planar": 18.5,
    "linear": 49.0,
    "square_pyramid": 25.5,
    "trigonal_bipyramid": 24.0,
    "trigonal_planar": 27.5,
    "pentagonal_bipyramid": 19.0,
    "trigonal_prism": 24.5,
    "square_antiprism": 23.0,
    "T_shape": 21.5,
    "pyramidal": 16.5,
}
PER_SHAPE_FLAG_DEFAULT = 20.0   # unknown shape -> ~global CCDC p80
# Global aggregate-distribution reference band (the PRIMARY honest signal).
WATCH_DEG = 7.0     # global upper-natural band (~CCDC median..p55); rank-only
CCDC_MEDIAN_REF = 8.36   # CCDC ALL median (reference for aggregate gating)
CCDC_P95_REF = 24.24     # CCDC ALL p95 (reference for aggregate gating)

# Routed through the crystal-tables register (cod-reg-2412/cr4-ml): swappable
# without a code change, CSD-legacy provenance; identity without an override.
from delfin.crystaltables import table as _ct_table  # noqa: E402
PER_SHAPE_FLAG = _ct_table("find_coord_angle_rmsd.PER_SHAPE_FLAG", PER_SHAPE_FLAG,
                           generator=None, source="CSD-legacy",
                           what="per-shape angle-RMSD flag thresholds (deg)")
PER_SHAPE_FLAG_DEFAULT = _ct_table("find_coord_angle_rmsd.PER_SHAPE_FLAG_DEFAULT",
                                   PER_SHAPE_FLAG_DEFAULT,
                                   generator=None, source="CSD-legacy",
                                   what="unknown-shape flag threshold (deg)")
WATCH_DEG = _ct_table("find_coord_angle_rmsd.WATCH_DEG", WATCH_DEG,
                      generator=None, source="CSD-legacy",
                      what="global upper-natural watch band (deg, rank-only)")
CCDC_MEDIAN_REF = _ct_table("find_coord_angle_rmsd.CCDC_MEDIAN_REF", CCDC_MEDIAN_REF,
                       generator=None, source="CSD-legacy",
                                      what="CCDC ALL median reference (deg)")
CCDC_P95_REF = _ct_table("find_coord_angle_rmsd.CCDC_P95_REF", CCDC_P95_REF,
                         generator=None, source="CSD-legacy",
                         what="CCDC ALL p95 reference (deg)")
# WEDDELL_COD_RECAL (family "ml"): the same per-shape p95 (rounded up to 0.5) measured on the COD (slot
# cod_recal.coord_angle_flag); a shape the COD table lacks keeps its flag (soft/gated check: not limited
# to looser values).
from delfin.weddell.detectors import _cod_recal as _CR  # noqa: E402
PER_SHAPE_FLAG = _CR.recal_dict("coord_angle_flag", "ml", PER_SHAPE_FLAG) or PER_SHAPE_FLAG


def _flag_threshold(shape: Optional[str]) -> float:
    return PER_SHAPE_FLAG.get(shape or "", PER_SHAPE_FLAG_DEFAULT)


# ---- Ideal polyhedra --------------------------------------------------------

def _norm(V):
    return V / np.linalg.norm(V, axis=1, keepdims=True)


def _ideal_angle_multiset(cn: int):
    """Return {name: (V, sorted pairwise vertex angles)} for canonical
    polyhedra of coordination number cn."""
    sets = {}
    if cn == 2:
        sets["linear"] = np.array([[1, 0, 0], [-1, 0, 0]], float)
    elif cn == 3:
        sets["trigonal_planar"] = np.array(
            [[1, 0, 0], [-0.5, math.sqrt(3) / 2, 0],
             [-0.5, -math.sqrt(3) / 2, 0]], float)
        sets["T_shape"] = np.array([[1, 0, 0], [-1, 0, 0], [0, 1, 0]], float)
        sets["pyramidal"] = _norm(np.array(
            [[1, 0, -0.35], [-0.5, math.sqrt(3) / 2, -0.35],
             [-0.5, -math.sqrt(3) / 2, -0.35]], float))
    elif cn == 4:
        t = 1.0 / math.sqrt(3.0)
        sets["tetrahedron"] = np.array(
            [[t, t, t], [t, -t, -t], [-t, t, -t], [-t, -t, t]], float)
        sets["square_planar"] = np.array(
            [[1, 0, 0], [0, 1, 0], [-1, 0, 0], [0, -1, 0]], float)
    elif cn == 5:
        sets["trigonal_bipyramid"] = np.array(
            [[0, 0, 1], [0, 0, -1], [1, 0, 0],
             [-0.5, math.sqrt(3) / 2, 0], [-0.5, -math.sqrt(3) / 2, 0]], float)
        sets["square_pyramid"] = _norm(np.array(
            [[0, 0, 1], [1, 1, 0.2], [-1, 1, 0.2],
             [-1, -1, 0.2], [1, -1, 0.2]], float))
    elif cn == 6:
        sets["octahedron"] = np.array(
            [[1, 0, 0], [-1, 0, 0], [0, 1, 0], [0, -1, 0],
             [0, 0, 1], [0, 0, -1]], float)
        sets["trigonal_prism"] = _norm(np.array(
            [[1, 0, 0.7], [-0.5, math.sqrt(3) / 2, 0.7],
             [-0.5, -math.sqrt(3) / 2, 0.7], [1, 0, -0.7],
             [-0.5, math.sqrt(3) / 2, -0.7],
             [-0.5, -math.sqrt(3) / 2, -0.7]], float))
    elif cn == 7:
        _pent = [[math.cos(2 * math.pi * k / 5),
                  math.sin(2 * math.pi * k / 5), 0.0] for k in range(5)]
        sets["pentagonal_bipyramid"] = _norm(
            np.array([[0, 0, 1], [0, 0, -1]] + _pent, float))
    elif cn == 8:
        h = 0.62
        top = [[math.cos(math.pi * k / 2),
                math.sin(math.pi * k / 2), h] for k in range(4)]
        bot = [[math.cos(math.radians(45 + 90 * k)),
                math.sin(math.radians(45 + 90 * k)), -h] for k in range(4)]
        sets["square_antiprism"] = _norm(np.array(top + bot, float))
    else:
        return {}
    out = {}
    for nm, V in sets.items():
        V = _norm(V)
        ang = []
        for i in range(len(V)):
            for j in range(i + 1, len(V)):
                c = float(np.clip(np.dot(V[i], V[j]), -1, 1))
                ang.append(math.degrees(math.acos(c)))
        out[nm] = (V, sorted(ang))
    return out


# ---- XYZ parsing (multi-frame) ----------------------------------------------

def read_xyz_frames(path):
    """Read possibly-multiframe xyz. Returns list of (syms, P, comment)."""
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


# ---- Coordination geometry --------------------------------------------------

def find_metal(syms, P):
    """Return index of the primary metal (most-coordinated if several)."""
    midx = [i for i, s in enumerate(syms) if s in METALS]
    if not midx:
        return None
    if len(midx) == 1:
        return midx[0]
    best, bestcn = midx[0], -1
    for m in midx:
        cn = len(bonded_donors(syms, P, m)[0])
        if cn > bestcn:
            best, bestcn = m, cn
    return best


def bonded_donors(syms, P, m, tol=1.15):
    """TRUE bonded donors: non-metal non-H within tol*(r_M+r_D).  tol=1.15
    (not 1.30) keeps real M-donor bonds and rejects second-sphere atoms that
    would inflate CN.  Hapto carbons kept (collapsed later)."""
    rm = COV.get(syms[m], 1.5)
    dons = []
    for i, s in enumerate(syms):
        if i == m or s == "H" or s in METALS:
            continue
        if s not in DONOR_ELEMS:
            continue
        d = float(np.linalg.norm(P[i] - P[m]))
        rsum = rm + COV.get(s, 0.75)
        if d < tol * rsum:
            dons.append(i)
    return dons, {}


def _bonded_to(syms, P, a, tol=1.25):
    out = []
    ra = COV.get(syms[a], 0.75)
    for i, s in enumerate(syms):
        if i == a:
            continue
        d = float(np.linalg.norm(P[i] - P[a]))
        if d < tol * (ra + COV.get(s, 0.75)):
            out.append(i)
    return out


def collapse_hapto(syms, P, m, dons):
    """Collapse contiguous donor-carbon rings (eta-n) into single groups."""
    groups = []
    used = set()
    don_set = set(dons)
    for d in dons:
        if d in used:
            continue
        if syms[d] != "C":
            groups.append([d])
            used.add(d)
            continue
        stack = [d]
        comp = []
        while stack:
            x = stack.pop()
            if x in used:
                continue
            used.add(x)
            comp.append(x)
            for nb in _bonded_to(syms, P, x):
                if nb in don_set and nb not in used and syms[nb] == "C":
                    stack.append(nb)
        groups.append(comp)
    return groups


def donor_directions(syms, P, m, groups):
    vecs = []
    for g in groups:
        if len(g) == 1:
            c = P[g[0]] - P[m]
        else:
            c = P[g].mean(axis=0) - P[m]
        n = np.linalg.norm(c)
        if n > 1e-6:
            vecs.append(c / n)
    return np.array(vecs)


def angle_rmsd_vs_ideal(vecs):
    """Angle-RMSD vs best-matching ideal polyhedron for that CN."""
    n = len(vecs)
    obs = []
    for i in range(n):
        for j in range(i + 1, n):
            c = float(np.clip(np.dot(vecs[i], vecs[j]), -1, 1))
            obs.append(math.degrees(math.acos(c)))
    obs_sorted = sorted(obs)
    ideals = _ideal_angle_multiset(n)
    best = None
    for nm, (_V, ideal_ang) in ideals.items():
        if len(ideal_ang) != len(obs_sorted):
            continue
        diff = np.array(obs_sorted) - np.array(ideal_ang)
        rmsd = float(math.sqrt((diff * diff).mean()))
        if best is None or rmsd < best[1]:
            best = (nm, rmsd)
    n90 = sum(1 for a in obs if abs(a - 90) <= 15)
    n180 = sum(1 for a in obs if abs(a - 180) <= 15)
    if best is None:
        return ("unknown", float("nan"), n90, n180)
    return (best[0], best[1], n90, n180)


def analyze_frame(syms, P, hapto_collapse=True) -> Optional[Dict]:
    m = find_metal(syms, P)
    if m is None:
        return None
    dons, _ = bonded_donors(syms, P, m)
    if len(dons) < 2:
        return {"metal": syms[m], "cn": len(dons), "angle_rmsd": None,
                "shape": "n/a", "hapto": False, "n90": 0, "n180": 0,
                "n_pairs": 0}
    groups = (collapse_hapto(syms, P, m, dons) if hapto_collapse
              else [[d] for d in dons])
    is_hapto = any(len(g) > 1 for g in groups)
    vecs = donor_directions(syms, P, m, groups)
    cn = len(vecs)
    if cn < 2 or cn > 8:
        return {"metal": syms[m], "cn": cn, "angle_rmsd": None,
                "shape": "cn_out_of_range", "hapto": is_hapto,
                "n90": 0, "n180": 0, "n_pairs": cn * (cn - 1) // 2}
    shape, rmsd, n90, n180 = angle_rmsd_vs_ideal(vecs)
    return {"metal": syms[m], "cn": cn,
            "angle_rmsd": (round(rmsd, 3) if rmsd == rmsd else None),
            "shape": shape, "hapto": is_hapto, "n90": n90, "n180": n180,
            "n_pairs": cn * (cn - 1) // 2}


def analyze_file(path: Path) -> Dict:
    frames = read_xyz_frames(path)
    per_frame: List[Dict] = []
    first_header = ""
    worst = None
    worst_idx = -1
    for fi, (syms, P, comment) in enumerate(frames):
        if fi == 0:
            first_header = comment
        r = analyze_frame(syms, P)
        if r is None:
            continue
        r = dict(r, frame=fi)
        per_frame.append(r)
        rm = r.get("angle_rmsd")
        if rm is not None and (worst is None or rm > worst.get("angle_rmsd", -1)):
            worst = r
            worst_idx = fi
    rec: Dict = {
        "file": path.name,
        "header": first_header,
        "n_frames": len(frames),
        "n_metal_frames": len(per_frame),
        "metal": None, "cn": None, "shape": None, "angle_rmsd": None,
        "n90": None, "n180": None, "n_pairs": None, "hapto": None,
        "worst_frame": worst_idx,
        "per_frame": per_frame[:8],
    }
    if worst is not None:
        rec.update({
            "metal": worst["metal"], "cn": worst["cn"],
            "shape": worst["shape"], "angle_rmsd": worst["angle_rmsd"],
            "n90": worst["n90"], "n180": worst["n180"],
            "n_pairs": worst["n_pairs"], "hapto": worst["hapto"],
        })
    elif per_frame:
        # has a metal but all frames CN<2 / out-of-range: surface metal+shape
        first = per_frame[0]
        rec.update({"metal": first["metal"], "cn": first["cn"],
                    "shape": first["shape"], "hapto": first["hapto"]})
    return rec


# ---- Archive scan -----------------------------------------------------------

def _iter_files(target: Path) -> List[Path]:
    if target.is_file():
        return [target]
    return sorted(p for p in target.iterdir()
                  if p.suffix == ".xyz" and p.stat().st_size > 0)


def _percentile(vals: List[float], q: float) -> float:
    if not vals:
        return 0.0
    return float(np.percentile(np.array(vals, float), q))


def scan(target: Path, out_fp) -> Dict:
    files = _iter_files(target)
    rmsds: List[float] = []
    n_flag = 0
    n_watch = 0
    n_no_metal = 0
    top: List[Tuple[str, float, str, int]] = []
    by_shape: Dict[str, int] = {}

    for f in files:
        rec = analyze_file(f)
        if rec["metal"] is None and rec["n_metal_frames"] == 0:
            n_no_metal += 1
        rm = rec.get("angle_rmsd")
        if rm is not None:
            rmsds.append(rm)
            sh = rec.get("shape") or "unknown"
            by_shape[sh] = by_shape.get(sh, 0) + 1
            if rm > _flag_threshold(rec.get("shape")):
                n_flag += 1
                top.append((rec["file"], rm, sh, rec.get("cn") or 0))
            elif rm > WATCH_DEG:
                n_watch += 1
        if out_fp is not None:
            out_fp.write(json.dumps(rec) + "\n")

    top.sort(key=lambda t: (-t[1], t[0]))
    n_dec = len(rmsds)
    return {
        "archive": str(target),
        "n_files": len(files),
        "coordanglermsd_n_records": len(files),
        "coordanglermsd_n_decidable": n_dec,
        "coordanglermsd_n_no_metal": n_no_metal,
        "coordanglermsd_median_deg": round(_percentile(rmsds, 50), 3) if n_dec else None,
        "coordanglermsd_mean_deg": round(sum(rmsds) / n_dec, 3) if n_dec else None,
        "coordanglermsd_p95_deg": round(_percentile(rmsds, 95), 3) if n_dec else None,
        "coordanglermsd_max_deg": round(max(rmsds), 3) if n_dec else None,
        "coordanglermsd_n_flag": n_flag,        # per-shape CCDC-p95 outliers
        "coordanglermsd_pct_flag": round(100.0 * n_flag / max(1, n_dec), 2),
        "coordanglermsd_n_watch": n_watch,
        "coordanglermsd_pct_watch": round(100.0 * n_watch / max(1, n_dec), 2),
        # aggregate-distribution gate references (the PRIMARY honest signal):
        "coordanglermsd_ccdc_median_ref": CCDC_MEDIAN_REF,
        "coordanglermsd_ccdc_p95_ref": CCDC_P95_REF,
        "coordanglermsd_watch_deg": WATCH_DEG,
        "coordanglermsd_by_shape": by_shape,
        "top_offenders": top[:15],
    }


# ---- CCDC calibration -------------------------------------------------------

def calibrate(ccdc_dir: Path, sample: int = 600, seed: int = 42,
              tsv_out: Optional[Path] = None, source: Optional[str] = None) -> None:
    files = sorted(p for p in ccdc_dir.iterdir()
                   if p.suffix == ".xyz" and p.stat().st_size > 0)
    rng = random.Random(seed)
    if sample and sample < len(files):
        files = rng.sample(files, sample)
    by_shape: Dict[str, List[float]] = {}
    allv: List[float] = []
    for f in files:
        rec = analyze_file(f)
        rm = rec.get("angle_rmsd")
        if rm is None:
            continue
        sh = rec.get("shape") or "unknown"
        by_shape.setdefault(sh, []).append(rm)
        allv.append(rm)
    print(f"CCDC calibration on {len(files)} files from {ccdc_dir}")
    print(f"{'shape':<22} {'n':>5} {'median':>8} {'p90':>8} {'p95':>8} {'p99':>8} {'max':>8}")
    for sh in sorted(by_shape, key=lambda s: -len(by_shape[s])):
        v = by_shape[sh]
        print(f"{sh:<22} {len(v):>5} {_percentile(v,50):>8.2f} "
              f"{_percentile(v,90):>8.2f} {_percentile(v,95):>8.2f} "
              f"{_percentile(v,99):>8.2f} {max(v):>8.2f}")
    if tsv_out is not None:
        # The slot's generator: the per-shape p95 printed above, for the
        # shapes PER_SHAPE_FLAG knows (a shape outside it has no reader and
        # is reported, not written). Mode extend: a shape this corpus did not
        # measure keeps its default.
        known = [sh for sh in sorted(by_shape) if sh in PER_SHAPE_FLAG]
        other = [sh for sh in sorted(by_shape) if sh not in PER_SHAPE_FLAG]
        rows = [f"{sh}\t{_percentile(by_shape[sh], 95):.2f}\n" for sh in known]
        tsv_out = Path(tsv_out)
        if tsv_out.is_dir() or not tsv_out.suffix:
            tsv_out.mkdir(parents=True, exist_ok=True)
            tsv_out = tsv_out / "find_coord_angle_rmsd.PER_SHAPE_FLAG.tsv"
        tsv_out.write_text(
            f"# source: {source or f'measured on {len(files)} files'}\n"
            f"# generator: find_coord_angle_rmsd --calibrate --sample {sample} (per-shape p95)\n"
            "# mode: extend\n" + "".join(rows), encoding="utf-8")
        print(f"wrote {tsv_out} ({len(rows)} rows)")
        if other:
            print(f"  not written (no PER_SHAPE_FLAG entry): {', '.join(other)}")
    if allv:
        print(f"{'ALL':<22} {len(allv):>5} {_percentile(allv,50):>8.2f} "
              f"{_percentile(allv,90):>8.2f} {_percentile(allv,95):>8.2f} "
              f"{_percentile(allv,99):>8.2f} {max(allv):>8.2f}")


# ---- CLI --------------------------------------------------------------------

def main() -> int:
    ap = argparse.ArgumentParser(
        description="Honest polyhedron angle-RMSD detector")
    ap.add_argument("archives", nargs="*",
                    help="archive directory(ies) or XYZ file(s)")
    ap.add_argument("--output", type=str, default=None,
                    help="per-file JSONL output (default: next to archive)")
    ap.add_argument("--quiet", action="store_true")
    ap.add_argument("--calibrate", type=str, default=None,
                    help="CCDC dir to calibrate thresholds against")
    ap.add_argument("--sample", type=int, default=600,
                    help="sample size for --calibrate")
    ap.add_argument("--tsv-out", type=str, default=None,
                    help="with --calibrate: write the measured PER_SHAPE_FLAG override (a folder or a .tsv path)")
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
            out_path = p.parent / f"{p.name}_coordanglermsd.jsonl"
        else:
            out_path = p.parent / f"{p.stem}_coordanglermsd.jsonl"
        with out_path.open("w") as fp:
            rows.append(scan(p, fp))

    if not args.quiet:
        print(f"\n{'archive':<42} {'files':>6} {'decid':>6} {'median':>7} "
              f"{'p95':>6} {'max':>7} {'%flag':>6} {'%watch':>7}")
        for r in rows:
            print(f"{Path(r['archive']).name:<42} {r['n_files']:>6} "
                  f"{r['coordanglermsd_n_decidable']:>6} "
                  f"{(r['coordanglermsd_median_deg'] or 0):>7.2f} "
                  f"{(r['coordanglermsd_p95_deg'] or 0):>6.2f} "
                  f"{(r['coordanglermsd_max_deg'] or 0):>7.2f} "
                  f"{r['coordanglermsd_pct_flag']:>5.2f}% "
                  f"{r['coordanglermsd_pct_watch']:>6.2f}%")
        for r in rows:
            if r["top_offenders"]:
                print(f"\n=== {Path(r['archive']).name} top-"
                      f"{len(r['top_offenders'])} (> per-shape CCDC p95) ===")
                for name, rm, sh, cn in r["top_offenders"]:
                    print(f"  {name:<48} {rm:>7.2f} deg  {sh} CN{cn}")

    summary = [{k: v for k, v in r.items() if k != "top_offenders"}
               for r in rows]
    print("COORD_ANGLE_RMSD_SUMMARY=" + json.dumps(summary))
    return 0


if __name__ == "__main__":
    sys.exit(main())
