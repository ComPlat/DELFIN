"""find_methyl_angle_quality — detect methyl groups with broken H-C-H angles.

User-flagged pattern #4 (memory feedback_user_failure_patterns.md):
methyl groups (especially on hapto-ligand substituents) sometimes have
H atoms practically overlapping — H-C-H angles 35° instead of 109.5°.

Example: D2-SYS0006_4d_Ru_CN6.xyz had H-C-H angles 35.7°, 147°, 168°
(should all be ~109.5° tetrahedral for sp3 methyl).

Method: For each carbon with exactly 3 H neighbors at ~1.09 Å (methyl),
compute all 3 H-C-H angles. Flag if any angle deviates >15° from 109.5°.

WEDDELL2 W4 (paper 1, weakness: geometric-only methyl membership):
Membership above is decided GEOMETRICALLY (a carbon with exactly 3 H
neighbours within 1.30 A counts as a methyl), so a displaced hydrogen next
to a CH2 is counted as a methyl -- the detector both misses real methyl
defects and reports non-methyl ones (coordinator sample: 43 of 103 hits
were no methyl).  Behind ONE default-off switch WEDDELL_METHYL_BY_GRAPH
methyl membership comes from the molecular GRAPH the SMILES describes: a
methyl is a carbon bonded to exactly 3 hydrogens AND one heavy atom in the
molecular graph WEDDELL already reads, mapped onto the frame atoms the way
the other graph-based detectors map them (find_ml_bond_length._structure_mapping).
The geometric test still runs on that methyl's own H neighbours, so the
H positions are the measured ones and the angle check is unchanged.  The
geometric membership is the FALLBACK used only when no graph is available
(no SMILES, unparsable SMILES, or a structure the map cannot place); a
violation then records membership="geometry" instead of membership="graph".
With the switch off nothing changes: the detector is byte-identical to
weddell2/dev.

Usage:
    python find_methyl_angle_quality.py <archive>/<run>
"""
from __future__ import annotations
import argparse
import json
import os
import sys
from collections import Counter
from pathlib import Path

import numpy as np

from delfin.weddell.detectors.find_ml_bond_length import _structure_mapping

try:
    from rdkit import Chem
    from rdkit import RDLogger
    RDLogger.DisableLog("rdApp.*")
except Exception:  # pragma: no cover
    Chem = None

from delfin.weddell import _config
from delfin.crystaltables import table


def parse_xyz_frames(path: Path):
    """Yield (label, atoms_list, coords_np) per frame."""
    text = path.read_text()
    lines = text.splitlines()
    i = 0
    while i < len(lines):
        if not lines[i].strip():
            i += 1
            continue
        try:
            n = int(lines[i].strip())
            i += 1
        except ValueError:
            i += 1
            continue
        if i >= len(lines):
            break
        header = lines[i].rstrip()
        i += 1
        atoms = []
        coords = []
        for _ in range(n):
            if i >= len(lines):
                break
            parts = lines[i].split()
            i += 1
            if len(parts) >= 4 and parts[0].isalpha():
                atoms.append(parts[0])
                try:
                    coords.append([float(parts[1]), float(parts[2]), float(parts[3])])
                except ValueError:
                    pass
        if len(atoms) == n:
            label = ""
            try:
                if "label=" in header:
                    parts = header.split("label=")[1].split()
                    if parts:
                        label = parts[0]
            except Exception:
                label = ""
            yield label, atoms, np.array(coords)


# WEDDELL2 W4 (paper 1, weakness: geometric-only methyl membership).  ONE switch, default off.
# The membership of a methyl group -- which carbons ARE methyls -- is decided by the molecular graph
# the SMILES describes when this switch is on; off, the purely geometric membership below (a carbon
# with exactly 3 H neighbours within ch_max) runs unchanged, byte-identical to weddell2/dev.
METHYL_BY_GRAPH_SWITCH = "WEDDELL_METHYL_BY_GRAPH"


def _graph_methyl_frames(atoms, coords, smiles):
    """rdkit-idx -> frame-idx map for methyl carbons: a carbon bonded to exactly THREE hydrogens and
    ONE heavy atom in the molecular graph, mapped onto the frame atoms the way the other graph-based
    detectors map them (find_ml_bond_length._structure_mapping).  None when no graph is usable (no
    RDKit / no SMILES / unparsable SMILES / the structure cannot be mapped): the caller then falls
    back to the geometric membership instead of guessing which atom is which."""
    if Chem is None or not smiles:
        return None
    try:
        mol = Chem.MolFromSmiles(smiles)
    except Exception:
        return None
    if mol is None:
        return None
    cidx = []
    for a in mol.GetAtoms():
        if a.GetSymbol() != "C":
            continue
        n_h = sum(1 for nb in a.GetNeighbors() if nb.GetSymbol() == "H")
        n_heavy = sum(1 for nb in a.GetNeighbors() if nb.GetSymbol() != "H")
        # GetTotalNumHs covers implicit + explicit (e.g. [H]C([H])([H])C) hydrogens.
        if a.GetTotalNumHs() != 3 or n_h + n_heavy != 1:
            continue
        cidx.append(a.GetIdx())
    if not cidx:
        return None
    try:
        mp = _structure_mapping(list(atoms), np.asarray(coords, float), smiles, mol)
    except Exception:
        return None
    if not mp:
        return None
    out = {}
    for k in cidx:
        if k in mp:
            out[k] = mp[k]
    return out or None


angle_tolerance = table("find_methyl_angle_quality.angle_tolerance", default=25.0,
                   generator={"cod": "delfin.weddell.detectors.find_methyl_angle_quality",
                              "csd": None},
                   source="CSD-legacy",
                   what="H-C-H deviation from 109.5 that fires a broken methyl (deg; p99.9=21.8, p99.99=36.9 on 25k clean crystals)")
# The H-C-H tolerance in use.  WEDDELL_COD_RECAL (family "h"): the crystal-quota value of the COD table
# (p99.9 of the per-crystal worst; slot cod_recal.methyl_angle_tol), never tighter than angle_tolerance.
from delfin.weddell.detectors import _cod_recal as _CR  # noqa: E402
METHYL_ANGLE_TOL = _CR.recal_scalar("methyl_angle_tol", "h", angle_tolerance)


def detect_broken_methyls(atoms, coords, *, smiles=None, ch_max=1.30, angle_tolerance=METHYL_ANGLE_TOL):  # was 15.0 -- re-calibrated
    # to p99.9=21.8 / p99.99=36.9 on 25k clean crystals: XRD riding-H gives uneven C-H 0.9-1.15A -> 15-23deg HCH
    # deviations that are refinement NOISE, not chemical collapse.  15deg fired 0.37% of files; 25deg = 0.047%.
    # A genuine methyl collapse (>30deg) still fires (FP audit 2026-07-15).
    """Find methyl C atoms (3 H neighbors) with H-C-H angles deviating from 109.5°.

    WEDDELL2 W4: behind WEDDELL_METHYL_BY_GRAPH (default off) methyl MEMBERSHIP comes from the
    molecular graph (`smiles`): a carbon bonded to exactly 3 hydrogens and one heavy atom.  With the
    switch off the membership is the geometric test below -- a carbon with exactly 3 H neighbours
    within ch_max -- byte-identical to weddell2/dev.  When the graph is given but cannot be mapped
    (unparsable / non-isomorphic structure) the geometric membership is the FALLBACK and every
    violation is labelled membership="geometry" instead of membership="graph".
    ``angle_tolerance`` None = METHYL_ANGLE_TOL."""
    if angle_tolerance is None:
        angle_tolerance = METHYL_ANGLE_TOL
    n = len(atoms)
    violations = []
    n_methyl_total = 0
    by_graph = os.environ.get(METHYL_BY_GRAPH_SWITCH, "0").strip() == "1"
    if by_graph and smiles:
        gmap = _graph_methyl_frames(list(atoms), np.asarray(coords, float), smiles)
        membership = "graph" if gmap else "geometry"
    else:
        gmap = None
        membership = "geometry"
    for i, a in enumerate(atoms):
        if a != "C":
            continue
        if gmap is not None:
            # graph membership: this frame carbon must BE a graph methyl carbon
            if not any(gmap.get(k) == i for k in gmap):
                continue
        # Find H neighbors within ch_max
        h_neighbors = []
        for j, b in enumerate(atoms):
            if j == i or b != "H":
                continue
            d = float(np.linalg.norm(coords[i] - coords[j]))
            if d < ch_max:
                h_neighbors.append((j, d))
        if len(h_neighbors) != 3:
            continue
        n_methyl_total += 1
        # Compute all H-C-H angles
        angles = []
        for k in range(3):
            for l in range(k + 1, 3):
                hk_idx = h_neighbors[k][0]
                hl_idx = h_neighbors[l][0]
                v1 = coords[hk_idx] - coords[i]
                v2 = coords[hl_idx] - coords[i]
                norm1 = np.linalg.norm(v1)
                norm2 = np.linalg.norm(v2)
                if norm1 < 1e-6 or norm2 < 1e-6:
                    continue
                cos_a = np.dot(v1, v2) / (norm1 * norm2)
                cos_a = max(-1.0, min(1.0, cos_a))
                angle = float(np.degrees(np.arccos(cos_a)))
                angles.append(angle)
        if not angles:
            continue
        # Check deviation from tetrahedral 109.47°
        max_dev = max(abs(a - 109.47) for a in angles)
        if max_dev > angle_tolerance:
            violations.append({
                "C_idx": i,
                "H_idx": [n[0] for n in h_neighbors],
                "angles": [round(a, 1) for a in angles],
                "max_dev_from_tetra": round(max_dev, 1),
                # membership says WHY this carbon counts as a methyl: "graph" (the SMILES graph
                # decides it) or "geometry" (the fallback: 3 H within ch_max, no graph available).
                "membership": membership,
            })
    return {
        "n_methyl_groups": n_methyl_total,
        "n_broken_methyls": len(violations),
        "violations": violations[:10],
    }


def _smiles_for_file(file_stem: str):
    """SMILES for a scanned frame file, from the pool file (WEDDELL_SMILES_POOL; ``id|SMILES``,
    ``id;SMILES`` or ``id<TAB>SMILES`` lines, a COD prefix tolerated) or None when no pool is
    configured / the id is not in it.  Never raises: no SMILES means the detector falls back to
    geometric membership, which the finding records as membership="geometry"."""
    try:
        return _config.smiles_for(file_stem)
    except Exception:
        return None


def scan_archive(archive_dir: Path):
    out_path = archive_dir.parent / f"{archive_dir.name}_methyl_angle.jsonl"
    files = sorted(archive_dir.glob("*.xyz"))
    files = [f for f in files if f.stat().st_size > 0]
    by_graph = os.environ.get(METHYL_BY_GRAPH_SWITCH, "0").strip() == "1"
    n_files_with_v = 0
    total_methyls = 0
    total_broken = 0
    total_frames = 0
    with out_path.open("w") as out:
        for f in files:
            file_violations = 0
            file_label = f.stem
            smiles = _smiles_for_file(file_label) if by_graph else None
            for label, atoms, coords in parse_xyz_frames(f):
                if len(atoms) == 0:
                    continue
                total_frames += 1
                r = detect_broken_methyls(atoms, coords, smiles=smiles)
                total_methyls += r["n_methyl_groups"]
                total_broken += r["n_broken_methyls"]
                file_violations += r["n_broken_methyls"]
                if r["n_broken_methyls"] > 0:
                    rec = {"file": file_label, "label": label, **r}
                    out.write(json.dumps(rec) + "\n")
            if file_violations > 0:
                n_files_with_v += 1
    pct = 100.0 * n_files_with_v / max(1, len(files))
    pct_methyl = 100.0 * total_broken / max(1, total_methyls)
    print(f"\n=== {archive_dir.name} methyl-angle-quality ===")
    print(f"files={len(files)} frames={total_frames} total_methyls={total_methyls}")
    print(f"broken: {total_broken}/{total_methyls} ({pct_methyl:.2f}% of methyls)")
    print(f"files affected: {n_files_with_v}/{len(files)} ({pct:.2f}%)")
    return {
        "archive": archive_dir.name,
        "n_files": len(files),
        "n_frames": total_frames,
        "total_methyls": total_methyls,
        "total_broken_methyls": total_broken,
        "pct_methyls_broken": round(pct_methyl, 2),
        "n_files_with_violation": n_files_with_v,
        "pct_files_with_violation": round(pct, 2),
    }


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("archive")
    args = ap.parse_args()
    archive_dir = Path(args.archive)
    if not archive_dir.is_dir():
        print(f"ERROR: not a directory: {archive_dir}", file=sys.stderr)
        sys.exit(1)
    result = scan_archive(archive_dir)
    print()
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
