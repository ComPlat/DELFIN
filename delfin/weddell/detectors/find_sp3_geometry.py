#!/usr/bin/env python
"""find_sp3_geometry.py — universal sp3 local-VSEPR geometry detector.

Closes a confirmed BLINDSPOT in the DELFIN detector battery (GATE-0 audit,
2026-06-12): a methyl group (sp3 carbon: 3 H + 1 C, four single bonds) can be
built SQUARE-PLANAR instead of tetrahedral and NO detector catches it.  The
existing ``find_methyl_angle_quality`` only inspects H-C-H angles of CH3 groups,
and ``find_sp3_carbon_donor_geometry`` only looks at sp3 carbons that coordinate
a metal (M-C-X linearisation).  Neither covers the general case: ANY sp3 centre
(C, N+, B, Si … with four sigma neighbours, no pi/aromatic, non-metal) whose
bond angles are NOT near-tetrahedral.

Universal, geometry-only, deterministic.  No SMILES / bond-graph required.

Algorithm (per frame, per candidate centre)
--------------------------------------------
1. Candidate elements: C, N, B, Si (sp3-capable second/third-row centres).
2. Neighbours = atoms within ``(r_cov(centre)+r_cov(nbr)) * BOND_FACTOR``.
   Require EXACTLY 4 neighbours and that NONE of them is a metal (a metal
   neighbour means this is a coordinated carbon -> handled by the dedicated
   sp3-donor detector, not here).
3. pi/sp2 exclusion: skip the centre if any C/N/O neighbour sits at a
   double-bond-short distance (C-C<1.38, C-N<1.32, C-O<1.30, N-O<1.28 A) — a
   carbonyl / imine / nitrile / aromatic centre is sp2, not sp3, and must NOT
   be judged against the tetrahedral ideal.
4. Geometry test on the 4 unit bond vectors:
     * max bond angle  : a clean tetrahedron caps at ~117 deg (distorted but
       real sp3 centres in the corpus top out ~117).  A planar / T-shape /
       square-planar centre carries a ~180 deg trans angle.  Flag if
       max_angle > MAX_ANGLE_FLOOR.
     * out-of-plane "volume" : |det| of any three of the four unit bond
       vectors.  A perfect tetrahedron gives ~0.79; a coplanar (square-planar
       / trigonal-with-4th-in-plane) centre gives ~0.  Flag if
       tetra_volume < VOLUME_FLOOR.
   Either condition flags the centre (they are complementary; a square-planar
   CH3 trips BOTH: max_angle 180, volume 0).

Calibration (cf_ON eye-pool, 2026-06-12)
----------------------------------------
   real tetrahedral sp3 (methyls of two clean systems): max_angle 109.8-116.4 deg,
       tetra_volume 0.77-0.86.
   the planar-CH3 build (the eye case): max_angle 180.0 deg, tetra_volume 0.0000.
Thresholds (MAX_ANGLE_FLOOR=135, VOLUME_FLOOR=0.15) sit with wide margin in
the gap so the planar CH3 is FLAGGED and the real tetrahedral methyls stay CLEAN.

Output
------
   <archive>_sp3geom.jsonl  (one record per file, multi-frame aware) with:
       file, header, n_frames, n_sp3_centers, n_sp3_bad, sp3_worst_max_angle,
       sp3_worst_min_volume, sp3_per_frame_bad (list per frame),
       sp3_worst_frame, violations[<=10]{frame,center_idx,center_sym,
           neighbors,max_angle,min_angle,tetra_volume,reason}
   Aggregate scalars to stdout (JSON) read by run_all_detectors:
       sp3_n_centers, sp3_n_bad, sp3_n_files_bad, sp3_pct_files_bad,
       sp3_per_1k_centers, sp3_worst_max_angle

Usage
-----
   python find_sp3_geometry.py <archive_dir|xyz_file> [--output JSONL] [--quiet]
"""

from __future__ import annotations

import argparse
import itertools
import json
import math
import sys
from pathlib import Path
from typing import Dict, Iterator, List, Optional, Tuple

# ---- Constants --------------------------------------------------------------

# Cordero/Pyykkoe covalent radii (A).
_COV_R: Dict[str, float] = {
    "H": 0.31, "B": 0.84, "C": 0.76, "N": 0.71, "O": 0.66, "F": 0.57,
    "Na": 1.66, "Mg": 1.41, "Al": 1.21, "Si": 1.11, "P": 1.07, "S": 1.05,
    "Cl": 1.02, "As": 1.19, "Se": 1.20, "Br": 1.20, "Te": 1.38, "I": 1.39,
}
_COV_R_DEFAULT = 0.77

# sp3-capable light centres we judge against the tetrahedral ideal.  (S/P are
# routinely hypervalent and O has lone pairs -> excluded to stay precise.)
SP3_ELEMS = frozenset({"C", "N", "B", "Si"})

_METALS = frozenset(
    "Li Na K Rb Cs Mg Ca Sr Ba "
    "Sc Ti V Cr Mn Fe Co Ni Cu Zn "
    "Y Zr Nb Mo Tc Ru Rh Pd Ag Cd "
    "Hf Ta W Re Os Ir Pt Au Hg "
    "Al Ga In Sn Tl Pb Bi "
    "La Ce Pr Nd Sm Eu Gd Tb Dy Ho Er Tm Yb Lu "
    "Th U".split()
)

BOND_FACTOR = 1.30          # neighbour = d < (r_i + r_j) * BOND_FACTOR
MAX_ANGLE_FLOOR = 135.0     # deg; >this => not tetrahedral (planar/T/sq-planar)
VOLUME_FLOOR = 0.15         # |det| of 3 of 4 unit bond vectors; <this => coplanar

# pi/sp2 double-bond-short cutoffs (A): a neighbour bond shorter than this means
# the centre is sp2 (carbonyl/imine/nitrile/aromatic) and is skipped.
_PI_SHORT: Dict[Tuple[str, str], float] = {
    ("C", "C"): 1.38, ("C", "N"): 1.32, ("C", "O"): 1.30,
    ("N", "N"): 1.28, ("N", "O"): 1.28, ("C", "S"): 1.65,
}


def _pi_short(s1: str, s2: str) -> Optional[float]:
    return _PI_SHORT.get((s1, s2)) or _PI_SHORT.get((s2, s1))


# ---- XYZ parsing (multi-frame) ----------------------------------------------

def parse_multiframe_xyz(
    path: Path,
) -> Iterator[Tuple[str, List[Tuple[str, float, float, float]]]]:
    try:
        text = path.read_text(errors="replace")
    except OSError:
        return
    lines = text.splitlines()
    i = 0
    n = len(lines)
    while i < n:
        line = lines[i].strip()
        if not line:
            i += 1
            continue
        try:
            natoms = int(line)
        except ValueError:
            i += 1
            continue
        if i + 1 >= n:
            break
        header = lines[i + 1]
        atoms: List[Tuple[str, float, float, float]] = []
        for j in range(natoms):
            ai = i + 2 + j
            if ai >= n:
                break
            parts = lines[ai].split()
            if len(parts) < 4:
                continue
            try:
                atoms.append((parts[0], float(parts[1]),
                              float(parts[2]), float(parts[3])))
            except ValueError:
                continue
        if len(atoms) == natoms and natoms > 0:
            yield header, atoms
        i += 2 + natoms


# ---- Geometry helpers -------------------------------------------------------

def _dist(a, b) -> float:
    return math.sqrt((a[1] - b[1]) ** 2 + (a[2] - b[2]) ** 2 +
                     (a[3] - b[3]) ** 2)


def _cov(sym: str) -> float:
    return _COV_R.get(sym, _COV_R_DEFAULT)


def _unit(center, atom) -> Tuple[float, float, float]:
    v = (atom[1] - center[1], atom[2] - center[2], atom[3] - center[3])
    m = math.sqrt(v[0] * v[0] + v[1] * v[1] + v[2] * v[2])
    if m < 1e-9:
        return (0.0, 0.0, 0.0)
    return (v[0] / m, v[1] / m, v[2] / m)


def _angle(u1, u2) -> float:
    cos = max(-1.0, min(1.0, u1[0] * u2[0] + u1[1] * u2[1] + u1[2] * u2[2]))
    return math.degrees(math.acos(cos))


def _det3(a, b, c) -> float:
    return (a[0] * (b[1] * c[2] - b[2] * c[1])
            - a[1] * (b[0] * c[2] - b[2] * c[0])
            + a[2] * (b[0] * c[1] - b[1] * c[0]))


# ---- Per-frame analysis -----------------------------------------------------

def analyze_frame(atoms: List[Tuple[str, float, float, float]]) -> Dict:
    n_centers = 0
    bad: List[Dict] = []
    worst_max_angle = 0.0
    worst_min_volume: Optional[float] = None

    for i, a in enumerate(atoms):
        sym = a[0]
        if sym not in SP3_ELEMS:
            continue
        # neighbours within covalent bonding range
        nbrs: List[int] = []
        for j, b in enumerate(atoms):
            if j == i:
                continue
            cutoff = (_cov(sym) + _cov(b[0])) * BOND_FACTOR
            if _dist(a, b) < cutoff:
                nbrs.append(j)
        if len(nbrs) != 4:
            continue
        # metal neighbour -> coordinated carbon, handled elsewhere
        if any(atoms[j][0] in _METALS for j in nbrs):
            continue
        # pi/sp2 exclusion: skip if any neighbour is at a double-bond-short
        # distance (carbonyl / imine / nitrile / aromatic centre).
        is_sp2 = False
        for j in nbrs:
            thr = _pi_short(sym, atoms[j][0])
            if thr is not None and _dist(a, atoms[j]) < thr:
                is_sp2 = True
                break
        if is_sp2:
            continue

        n_centers += 1
        units = [_unit(a, atoms[j]) for j in nbrs]
        angles = [_angle(units[x], units[y])
                  for x in range(4) for y in range(x + 1, 4)]
        max_angle = max(angles)
        min_angle = min(angles)
        # tetra volume = max |det| over the 4 choose-3 unit-vector triples.
        volume = max(abs(_det3(units[c0], units[c1], units[c2]))
                     for c0, c1, c2 in itertools.combinations(range(4), 3))

        if max_angle > worst_max_angle:
            worst_max_angle = max_angle
        if worst_min_volume is None or volume < worst_min_volume:
            worst_min_volume = volume

        reasons = []
        if max_angle > MAX_ANGLE_FLOOR:
            reasons.append(f"max_angle={max_angle:.1f}>{MAX_ANGLE_FLOOR:.0f}")
        if volume < VOLUME_FLOOR:
            reasons.append(f"coplanar(vol={volume:.3f}<{VOLUME_FLOOR})")
        if reasons:
            bad.append({
                "center_idx": i,
                "center_sym": sym,
                "neighbors": [(atoms[j][0], j) for j in nbrs],
                "max_angle": round(max_angle, 2),
                "min_angle": round(min_angle, 2),
                "tetra_volume": round(volume, 3),
                "reason": ";".join(reasons),
            })

    return {
        "n_sp3_centers": n_centers,
        "n_sp3_bad": len(bad),
        "max_angle": round(worst_max_angle, 2),
        "min_volume": (round(worst_min_volume, 3)
                       if worst_min_volume is not None else None),
        "bad": bad,
    }


def analyze_file(path: Path) -> Dict:
    n_frames = 0
    n_centers = 0
    n_bad = 0
    worst_max_angle = 0.0
    worst_min_volume: Optional[float] = None
    per_frame_bad: List[int] = []
    first_header: Optional[str] = None
    best_frame_idx = -1
    best_frame_bad = -1
    best_violations: List[Dict] = []

    for header, atoms in parse_multiframe_xyz(path):
        if first_header is None:
            first_header = header
        r = analyze_frame(atoms)
        n_centers += r["n_sp3_centers"]
        n_bad += r["n_sp3_bad"]
        per_frame_bad.append(r["n_sp3_bad"])
        if r["max_angle"] > worst_max_angle:
            worst_max_angle = r["max_angle"]
        if r["min_volume"] is not None:
            if worst_min_volume is None or r["min_volume"] < worst_min_volume:
                worst_min_volume = r["min_volume"]
        if r["n_sp3_bad"] > best_frame_bad:
            best_frame_bad = r["n_sp3_bad"]
            best_frame_idx = n_frames
            best_violations = [dict(v, frame=n_frames) for v in r["bad"][:10]]
        n_frames += 1

    return {
        "file": path.name,
        "header": first_header or "",
        "n_frames": n_frames,
        "n_sp3_centers": n_centers,
        "n_sp3_bad": n_bad,
        "sp3_worst_max_angle": worst_max_angle,
        "sp3_worst_min_volume": worst_min_volume,
        "sp3_per_frame_bad": per_frame_bad,
        "sp3_worst_frame": best_frame_idx,
        "violations": best_violations,
    }


# ---- Archive scan -----------------------------------------------------------

def _iter_files(target: Path) -> List[Path]:
    if target.is_file():
        return [target]
    return sorted(p for p in target.iterdir()
                  if p.suffix == ".xyz" and p.stat().st_size > 0)


def scan(target: Path, out_fp) -> Dict:
    files = _iter_files(target)
    n_centers = 0
    n_bad = 0
    n_files_bad = 0
    worst_max_angle = 0.0
    top: List[Tuple[str, int, float]] = []

    for f in files:
        rec = analyze_file(f)
        n_centers += rec["n_sp3_centers"]
        n_bad += rec["n_sp3_bad"]
        if rec["sp3_worst_max_angle"] > worst_max_angle:
            worst_max_angle = rec["sp3_worst_max_angle"]
        if rec["n_sp3_bad"] > 0:
            n_files_bad += 1
            top.append((rec["file"], rec["n_sp3_bad"],
                        rec["sp3_worst_max_angle"]))
        if out_fp is not None:
            out_fp.write(json.dumps(rec) + "\n")

    top.sort(key=lambda t: (-t[1], -t[2], t[0]))
    return {
        "archive": str(target),
        "n_files": len(files),
        "sp3_n_centers": n_centers,
        "sp3_n_bad": n_bad,
        "sp3_n_files_bad": n_files_bad,
        "sp3_pct_files_bad": round(100.0 * n_files_bad / max(1, len(files)), 2),
        "sp3_per_1k_centers": round(1000.0 * n_bad / max(1, n_centers), 3),
        "sp3_worst_max_angle": worst_max_angle,
        "top_offenders": top[:10],
    }


# ---- CLI --------------------------------------------------------------------

def main() -> int:
    ap = argparse.ArgumentParser(
        description="Universal sp3 local-VSEPR geometry detector")
    ap.add_argument("archives", nargs="+",
                    help="archive directory(ies) or XYZ file(s)")
    ap.add_argument("--output", type=str, default=None,
                    help="per-file JSONL output (default: next to archive)")
    ap.add_argument("--quiet", action="store_true")
    args = ap.parse_args()

    rows: List[Dict] = []
    for arc in args.archives:
        p = Path(arc)
        if not p.exists():
            print(f"WARN: skip missing {arc}", file=sys.stderr)
            continue
        if args.output:
            out_path = Path(args.output)
        elif p.is_dir():
            out_path = p.parent / f"{p.name}_sp3geom.jsonl"
        else:
            out_path = p.parent / f"{p.stem}_sp3geom.jsonl"
        with out_path.open("w") as fp:
            rows.append(scan(p, fp))

    if not args.quiet:
        print(f"\n{'archive':<46} {'files':>6} {'centers':>8} "
              f"{'bad':>6} {'%files':>7} {'/1k':>8} {'wmax_ang':>9}")
        for r in rows:
            print(f"{Path(r['archive']).name:<46} {r['n_files']:>6} "
                  f"{r['sp3_n_centers']:>8} {r['sp3_n_bad']:>6} "
                  f"{r['sp3_pct_files_bad']:>6.2f}% {r['sp3_per_1k_centers']:>8.2f} "
                  f"{r['sp3_worst_max_angle']:>8.1f}")
        for r in rows:
            if r["top_offenders"]:
                print(f"\n=== {Path(r['archive']).name} top-"
                      f"{len(r['top_offenders'])} ===")
                for name, nbad, wmax in r["top_offenders"]:
                    print(f"  {name:<50} {nbad:>3} bad  worst_max_angle={wmax:.1f}")

    summary = [{k: v for k, v in r.items() if k != "top_offenders"}
               for r in rows]
    print("SP3_GEOMETRY_SUMMARY=" + json.dumps(summary))
    return 0


if __name__ == "__main__":
    sys.exit(main())
