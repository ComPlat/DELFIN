#!/usr/bin/env python
"""find_amine_h_orientation — sp3-N donor H orientation vs metal.

Detector of the fifth wave (user directive 2026-05-18). Addresses the
pattern seen in a Cu(II)-amine build: an sp3-N amine donor (NH/NH2/NH3) coordinates to a metal with its
LONE pair (so its H atoms should swing AWAY from M). Pipeline bugs sometimes
leave one or more N-H bonds pointing TOWARD the metal — the H can be <2.3 Å
of M while the donor is correctly bonded.

Universal — geometry + graph features only:
  - Metal: any TM/lanthanide/actinide/main-group metal by atomic-number
  - sp3-N donor: a nitrogen that is (a) bonded to a metal and (b) has degree
                 (heavy + H) >= 3 (so it has at least one H to test) AND
                 the heavy-neighbor count != 0 (not isolated NH3+; even pure
                 NH3 has degree=3 with 3 H, no heavy — we include that case
                 too).
  - For each H bonded to such a donor we compute:
       d_MH    = distance(M, H)
       theta_MNH = angle  M -- N -- H   (vertex N)
  - Sp3 lone-pair toward M means the three other substituents (R + 2H or
    similar) sit on the opposite side of N from M, giving ideal
    theta_MNH ~ 109.5°.  H pointing TOWARD M would push theta below 90°.

FLAG criteria (per H, any one suffices):
  - theta_MNH < 60°            (H clearly on M-side of donor)
  - d_MH      < 1.4 Å          (atom overlap; non-physical)
  - 60° <= theta < 80° AND d_MH < 2.3 Å    (soft "pointing toward")

The 2.3 Å threshold matches the user-finding ("84/200 files have H<2.3 Å of M").

JSONL output (one record per (file, frame, metal, donor)):
    {"file": str, "frame_idx": int, "label": str,
     "metal": str, "metal_idx": int,
     "donor": str, "donor_idx": int,
     "n_h_on_donor": int, "h_records": [
        {"h_idx": int, "d_mh": float, "theta_mnh_deg": float,
         "kind": "ok"|"toward_m"|"overlap"|"soft_close"}
     ],
     "n_h_correct_orientation": int,
     "n_h_pointing_toward_m": int,
     "min_mh_distance": float,
     "worst_angle_deg": float}

Aggregate stdout (one row per archive):
    archive                 files frames donors n_correct n_toward %correct  worst_d worst_ang

Usage:
    python find_amine_h_orientation.py <archive_dir> [--sample N]
"""
from __future__ import annotations

import argparse
import json
import math
import random
import sys
from pathlib import Path
from typing import Dict, Iterator, List, Optional, Tuple

_SCRIPTS_DIR = Path(__file__).resolve().parent

from delfin.weddell.detectors.find_triangle_h import parse_multiframe_xyz  # noqa: E402

# ----- periodic table -----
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
    # main-group metals frequently appear as coord centres too
    "Li", "Na", "K", "Rb", "Cs", "Be", "Mg", "Ca", "Sr", "Ba",
    "Al", "Ga", "In", "Tl", "Sn", "Pb", "Bi",
}

# Bond tolerances (consistent with find_topology_loss.py)
_BOND_TOL_ORG = 0.40
_BOND_TOL_METAL = 0.60
_BOND_TOL_H = 0.30        # H is short; tighter
_MAX_NH = 1.30            # H bonded to N: cap

# Detection thresholds (geometry-only, universal)
ANGLE_HARD_DEG = 60.0     # below: H clearly toward M
ANGLE_SOFT_DEG = 80.0     # 60-80 + close = soft
D_MH_OVERLAP = 1.40       # below: atom overlap (no realistic M-H bond)
D_MH_CLOSE = 2.30         # user-found threshold (84 of 200 frames of the reference amine build)


def _dist(a, b) -> float:
    return math.sqrt((a[1] - b[1]) ** 2 + (a[2] - b[2]) ** 2 + (a[3] - b[3]) ** 2)


def _angle_at(c, a, b) -> float:
    """Angle a–c–b in degrees (vertex c)."""
    vax, vay, vaz = a[1] - c[1], a[2] - c[2], a[3] - c[3]
    vbx, vby, vbz = b[1] - c[1], b[2] - c[2], b[3] - c[3]
    na = math.sqrt(vax * vax + vay * vay + vaz * vaz)
    nb = math.sqrt(vbx * vbx + vby * vby + vbz * vbz)
    if na < 1e-9 or nb < 1e-9:
        return 0.0
    cos = (vax * vbx + vay * vby + vaz * vbz) / (na * nb)
    cos = max(-1.0, min(1.0, cos))
    return math.degrees(math.acos(cos))


def _is_bonded(a, b, tol: Optional[float] = None) -> bool:
    sa, sb = a[0], b[0]
    if "H" in (sa, sb):
        ra = _COV_RADII.get(sa, 0.7)
        rb = _COV_RADII.get(sb, 0.7)
        cut = min(_MAX_NH, ra + rb + _BOND_TOL_H)
        return _dist(a, b) <= cut
    ra = _COV_RADII.get(sa, 1.5)
    rb = _COV_RADII.get(sb, 1.5)
    if tol is None:
        is_m = (sa in _METALS) or (sb in _METALS)
        tol = _BOND_TOL_METAL if is_m else _BOND_TOL_ORG
    return _dist(a, b) <= (ra + rb + tol)


def find_amine_h_violations(
    atoms: List[Tuple[str, float, float, float]],
) -> List[Dict]:
    """Return one record per sp3-N donor of a metal that has H atoms.

    A donor counts as sp3-N donor if it:
      - is N
      - is bonded to at least one metal
      - has >= 1 H neighbour
    """
    n = len(atoms)
    if n == 0:
        return []

    metal_idxs = [i for i, a in enumerate(atoms) if a[0] in _METALS]
    if not metal_idxs:
        return []

    # Pre-index N atoms; for each N find its neighbours (heavy + H).
    n_records: List[Dict] = []
    for ni, a in enumerate(atoms):
        if a[0] != "N":
            continue
        heavy_nb: List[int] = []
        h_nb: List[int] = []
        m_nb: List[int] = []
        for j, b in enumerate(atoms):
            if j == ni:
                continue
            if not _is_bonded(a, b):
                continue
            if b[0] == "H":
                h_nb.append(j)
            elif b[0] in _METALS:
                m_nb.append(j)
                heavy_nb.append(j)
            else:
                heavy_nb.append(j)

        if not m_nb or not h_nb:
            continue

        # Use the CLOSEST bonded metal for the M-N-H angle (donor coordination
        # frame).  Other metals (bridging) are reported in 'other_metals'.
        m_dists = sorted(((_dist(a, atoms[mj]), mj) for mj in m_nb))
        d_mn, m_idx = m_dists[0]
        m_atom = atoms[m_idx]

        # Per-H records
        h_records: List[Dict] = []
        n_correct = 0
        n_toward = 0
        min_dmh = float("inf")
        worst_angle = 180.0  # closer to 0 is worse
        for hj in h_nb:
            h_atom = atoms[hj]
            d_mh = _dist(m_atom, h_atom)
            theta = _angle_at(a, m_atom, h_atom)  # vertex N
            if d_mh < min_dmh:
                min_dmh = d_mh
            if theta < worst_angle:
                worst_angle = theta
            if d_mh < D_MH_OVERLAP:
                kind = "overlap"
                n_toward += 1
            elif theta < ANGLE_HARD_DEG:
                kind = "toward_m"
                n_toward += 1
            elif theta < ANGLE_SOFT_DEG and d_mh < D_MH_CLOSE:
                kind = "soft_close"
                n_toward += 1
            else:
                kind = "ok"
                n_correct += 1
            h_records.append({
                "h_idx": hj,
                "d_mh": round(d_mh, 3),
                "theta_mnh_deg": round(theta, 1),
                "kind": kind,
            })

        n_records.append({
            "metal": m_atom[0],
            "metal_idx": m_idx,
            "donor": a[0],
            "donor_idx": ni,
            "n_heavy_neighbors": len(heavy_nb),
            "n_metal_neighbors": len(m_nb),
            "n_h_on_donor": len(h_nb),
            "h_records": h_records,
            "n_h_correct_orientation": n_correct,
            "n_h_pointing_toward_m": n_toward,
            "min_mh_distance": round(min_dmh, 3),
            "worst_angle_deg": round(worst_angle, 1),
            "d_mn": round(d_mn, 3),
        })
    return n_records


def _label_from_header(header: str) -> str:
    """Extract `label=...` token from XYZ header line."""
    for tok in header.split():
        if tok.startswith("label="):
            return tok[len("label="):]
    return ""


def scan_archive(arch_dir: Path, sample: int = 0, seed: int = 0) -> Dict:
    files = [f for f in sorted(arch_dir.glob("*.xyz")) if f.stat().st_size > 0]
    if sample and sample < len(files):
        rng = random.Random(seed)
        files = rng.sample(files, sample)

    out_path = arch_dir.parent / f"{arch_dir.name}_amine_h_orient.jsonl"

    n_files_with_donor = 0
    n_files_with_viol = 0
    n_frames_total = 0
    n_frames_with_donor = 0
    n_frames_with_viol = 0
    n_donors_total = 0
    n_h_total = 0
    n_h_correct = 0
    n_h_toward = 0
    per_file: List[Tuple[str, int, int]] = []  # (file, n_viol, n_donors)

    with out_path.open("w") as out:
        for fp in files:
            file_donors = 0
            file_h = 0
            file_correct = 0
            file_toward = 0
            file_has_donor = False
            file_has_viol = False
            for frame_idx, (header, atoms) in enumerate(parse_multiframe_xyz(fp)):
                n_frames_total += 1
                recs = find_amine_h_violations(atoms)
                if not recs:
                    continue
                file_has_donor = True
                n_frames_with_donor += 1
                label = _label_from_header(header)
                frame_viol = 0
                for r in recs:
                    n_donors_total += 1
                    file_donors += 1
                    file_h += r["n_h_on_donor"]
                    file_correct += r["n_h_correct_orientation"]
                    file_toward += r["n_h_pointing_toward_m"]
                    frame_viol += r["n_h_pointing_toward_m"]
                    out.write(json.dumps({
                        "file": fp.name,
                        "frame_idx": frame_idx,
                        "label": label,
                        **r,
                    }) + "\n")
                if frame_viol > 0:
                    n_frames_with_viol += 1
                    file_has_viol = True
            n_h_total += file_h
            n_h_correct += file_correct
            n_h_toward += file_toward
            if file_has_donor:
                n_files_with_donor += 1
            if file_has_viol:
                n_files_with_viol += 1
                per_file.append((fp.name, file_toward, file_donors))

    per_file.sort(key=lambda r: r[1], reverse=True)
    pct_correct = (100.0 * n_h_correct / max(1, n_h_correct + n_h_toward))
    pct_files_with_viol = 100.0 * n_files_with_viol / max(1, n_files_with_donor)
    return {
        "archive": str(arch_dir),
        "n_files": len(files),
        "n_files_with_donor": n_files_with_donor,
        "n_files_with_viol": n_files_with_viol,
        "pct_files_with_viol": round(pct_files_with_viol, 2),
        "n_frames_total": n_frames_total,
        "n_frames_with_donor": n_frames_with_donor,
        "n_frames_with_viol": n_frames_with_viol,
        "pct_frames_with_viol": round(
            100.0 * n_frames_with_viol / max(1, n_frames_with_donor), 2),
        "n_donors_total": n_donors_total,
        "n_h_total": n_h_correct + n_h_toward,
        "n_h_correct_orientation": n_h_correct,
        "n_h_pointing_toward_m": n_h_toward,
        "amine_h_correct_orientation_pct": round(pct_correct, 2),
        "top_offenders": per_file[:10],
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
        f"\n{'archive':<55} {'files':>6} {'donors':>7} {'%correct':>9} "
        f"{'%files_viol':>11} {'n_toward':>9}"
    )
    for r in rows:
        print(
            f"{Path(r['archive']).name:<55} {r['n_files']:>6} "
            f"{r['n_donors_total']:>7} "
            f"{r['amine_h_correct_orientation_pct']:>8.2f}% "
            f"{r['pct_files_with_viol']:>10.2f}% "
            f"{r['n_h_pointing_toward_m']:>9}"
        )
    print()
    for r in rows:
        if r["top_offenders"]:
            print(f"=== {Path(r['archive']).name} top-10 worst (n_toward, n_donors) ===")
            for name, n_viol, n_don in r["top_offenders"]:
                print(f"  {name:<60} viol={n_viol:>3} donors={n_don}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
