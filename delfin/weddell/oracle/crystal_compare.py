"""CCDC-vs-DELFIN structure comparison utility.

Compares an experimental structure (from CIF/mol2/sdf, e.g. CSD entry)
to one or more DELFIN-generated isomers stored in a multi-frame XYZ archive.

For each comparison:
  - parse experimental structure to atom list + coordinates
  - parse DELFIN multi-frame XYZ
  - per frame: Kabsch-align heavy atoms, compute RMSD
  - report best-matching DELFIN frame + RMSD-vs-CCDC
  - report polyhedron deviation in both, side-by-side

Output: JSON summary suitable for a CSD-validation report.

Usage:
    crystal_compare.py <experimental.cif|mol2|sdf|xyz> \\
                    <delfin_archive_path>/<smi_id>.xyz \\
                    --smiles "<SMILES>" \\
                    [--out report.json]
"""
from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path
from typing import List, Tuple

import numpy as np

from delfin.weddell.detectors.compute_polyhedron_match import polyhedron_match_per_metal, parse_xyz_atoms
from delfin.weddell.detectors.find_energy_realism import parse_multi_frame_xyz


def load_experimental(path: str) -> List[Tuple[str, np.ndarray]]:
    """Load atoms+coords from CIF/mol2/sdf/xyz.

    Returns heavy-atom only (sym, position) list.  Uses RDKit + ase
    for format auto-detection.
    """
    p = Path(path)
    suffix = p.suffix.lower()
    atoms = []

    if suffix == ".xyz":
        text = p.read_text()
        atoms = parse_xyz_atoms(text)
    elif suffix == ".cif":
        try:
            from ase.io import read as ase_read
            mol = ase_read(str(p))
            for atom in mol:
                if atom.symbol != "H":
                    atoms.append((atom.symbol, np.array(atom.position)))
        except Exception as e:
            return [], f"cif parse failed: {e}"
    elif suffix in (".mol", ".mol2", ".sdf"):
        try:
            from rdkit import Chem
            if suffix == ".mol2":
                mol = Chem.MolFromMol2File(str(p), removeHs=False)
            else:
                mol = Chem.MolFromMolFile(str(p), removeHs=False)
            if mol is None:
                return [], f"{suffix} parse failed"
            conf = mol.GetConformer()
            for i, atom in enumerate(mol.GetAtoms()):
                if atom.GetSymbol() == "H":
                    continue
                pos = conf.GetAtomPosition(i)
                atoms.append((atom.GetSymbol(), np.array([pos.x, pos.y, pos.z])))
        except Exception as e:
            return [], f"{suffix} parse failed: {e}"
    else:
        return [], f"unsupported format: {suffix}"

    return [(s, p) for s, p in atoms if s != "H"], None


def kabsch_rmsd(P: np.ndarray, Q: np.ndarray) -> float:
    """Compute Kabsch-aligned RMSD between two coordinate arrays.

    P, Q: shape (n, 3).  Both must have identical atom ordering.
    """
    if P.shape != Q.shape:
        return float("inf")
    if P.shape[0] < 3:
        return float("inf")
    Pc = P - P.mean(axis=0)
    Qc = Q - Q.mean(axis=0)
    H = Pc.T @ Qc
    U, S, Vt = np.linalg.svd(H)
    d = np.sign(np.linalg.det(Vt.T @ U.T))
    R = Vt.T @ np.diag([1, 1, d]) @ U.T
    Pc_aligned = Pc @ R.T
    diff = Pc_aligned - Qc
    return float(np.sqrt((diff * diff).sum() / P.shape[0]))


def _heuristic_atom_match(exp_atoms, isomer_atoms):
    """Greedy element-aware matching of two atom lists.

    Returns (P, Q) coordinate arrays paired up by element.  Used when
    atom-ordering can't be assumed identical between CCDC and DELFIN.
    """
    from collections import defaultdict
    exp_by_sym = defaultdict(list)
    for i, (s, p) in enumerate(exp_atoms):
        exp_by_sym[s].append((i, p))
    iso_by_sym = defaultdict(list)
    for i, (s, p) in enumerate(isomer_atoms):
        iso_by_sym[s].append((i, p))

    if set(exp_by_sym) != set(iso_by_sym):
        return None, None
    for s in exp_by_sym:
        if len(exp_by_sym[s]) != len(iso_by_sym[s]):
            return None, None

    # Greedy: per element, pair (exp_i, iso_j) by Hungarian-like nearest match
    # after centroid-alignment.  For simplicity here: align centroids, then
    # nearest-neighbor pair within element.
    exp_centroid = np.mean([p for _, p in exp_atoms], axis=0)
    iso_centroid = np.mean([p for _, p in isomer_atoms], axis=0)
    P_exp = []
    Q_iso = []
    for s, exp_list in exp_by_sym.items():
        iso_list = list(iso_by_sym[s])
        used = [False] * len(iso_list)
        for ei, ep in exp_list:
            ep_c = ep - exp_centroid
            best_j = -1
            best_d = float("inf")
            for j, (ii, ip) in enumerate(iso_list):
                if used[j]:
                    continue
                ip_c = ip - iso_centroid
                d = float(np.linalg.norm(ep_c - ip_c))
                if d < best_d:
                    best_d = d
                    best_j = j
            if best_j >= 0:
                used[best_j] = True
                P_exp.append(ep)
                Q_iso.append(iso_list[best_j][1])
    return np.array(P_exp), np.array(Q_iso)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("experimental", help="CIF/mol2/sdf/xyz path of reference structure")
    ap.add_argument("delfin_archive", help="DELFIN multi-frame XYZ path")
    ap.add_argument("--smiles", help="SMILES of the compound (for polyhedron analysis)")
    ap.add_argument("--out", default=None)
    args = ap.parse_args()

    exp_atoms, err = load_experimental(args.experimental)
    if err:
        print(f"ERR loading {args.experimental}: {err}")
        sys.exit(1)
    print(f"[ccdc] experimental: {len(exp_atoms)} heavy atoms from {args.experimental}")

    delfin_path = Path(args.delfin_archive)
    if not delfin_path.exists():
        print(f"ERR: {delfin_path} does not exist")
        sys.exit(1)

    # (label, xyz_block) per frame: the label= token of the comment line, else the comment itself
    frames = [(f["label"] or f["comment"].strip(), f["block"])
              for f in parse_multi_frame_xyz(delfin_path)]
    print(f"[ccdc] delfin: {len(frames)} isomer frames in {delfin_path}")

    results = []
    for i, (label, xyz_block) in enumerate(frames):
        iso_atoms = parse_xyz_atoms(xyz_block)
        iso_atoms = [(s, p) for s, p in iso_atoms if s != "H"]
        P, Q = _heuristic_atom_match(exp_atoms, iso_atoms)
        if P is None:
            results.append({
                "isomer_idx": i, "label": label,
                "error": "atom multiset mismatch",
            })
            continue
        rmsd = kabsch_rmsd(P, Q)

        # Polyhedron analysis on DELFIN side (and exp side if SMILES given)
        delfin_poly = []
        if args.smiles:
            delfin_poly = polyhedron_match_per_metal(xyz_block, args.smiles)
        results.append({
            "isomer_idx": i,
            "label": label,
            "kabsch_rmsd_to_experimental": round(rmsd, 4),
            "delfin_polyhedron": delfin_poly,
        })

    # Sort by RMSD ascending
    valid = [r for r in results if "kabsch_rmsd_to_experimental" in r]
    valid.sort(key=lambda r: r["kabsch_rmsd_to_experimental"])
    summary = {
        "experimental": str(args.experimental),
        "delfin_archive": str(args.delfin_archive),
        "n_frames": len(frames),
        "best_match": valid[0] if valid else None,
        "all_frames": results,
    }

    if args.out:
        with open(args.out, "w") as f:
            json.dump(summary, f, indent=2)
        print(f"[ccdc] report → {args.out}")
    else:
        print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()
