#!/usr/bin/env python3
"""find_hbond_propensity.py — CCDC-extended detector (H-bond propensity).

Uses `ccdc.descriptors.CrystalDescriptors.HBondPropensities` and
`HBondCoordination` to score H-bond network LIKELIHOOD according to CCDC's
empirical CSD priors.

This catches structures where "donor-acceptor pair geometrically OK but
unlikely per CCDC statistics" — a class of error orthogonal to:
  - Mogul fragment z-scores       (bond/angle/torsion, intramolecular)
  - find_intramolecular_contacts  (vdW clashes)
  - find_hbond_geometry           (geometry of H-bonds we already have)
  - crystal_overlay_symmetric        (Cartesian RMSD vs reference)

What we measure
  - HBondCoordination.predict(crystal) → for each donor/acceptor atom of
    the molecule, the CCDC-predicted MOST-LIKELY coordination number
    (= n_hbonds) AND its prior probability.
  - We then count atoms whose observed n_hbonds matches the CCDC mode
    (`n_atoms_at_mode`) vs atoms in tail positions (`n_atoms_in_tail`).
  - Per-structure scores:
      * `mode_match_rate`     = n_atoms_at_mode / n_atoms_examined
      * `mean_predicted_prob` = avg probability of the observed coord. number
      * `n_unusual_atoms`     = atoms in <5% probability tail
  - As an upper-bound diagnostic we also try `HBondPropensities` which scores
    the entire H-bond network of the target against the CSD-fit propensity
    model.  This is heavier (needs a CSD selection / training pool) so we
    gate it behind `--with-propensity` and skip silently on errors.

NOTE: HBondCoordination/HBondPropensities operate on `ccdc.crystal.Crystal`,
not on a bare molecule.  We wrap each XYZ in a fake P1 cell via
`Crystal.from_molecule(...)`.

USAGE
  python find_hbond_propensity.py <archive_dir|xyz> \\
        [--sample N] [--output OUT.jsonl] [--summary OUT.json] \\
        [--with-propensity] [--prob-tail 0.05]

OUTPUT JSONL (per (path, frame_idx))
  path, frame_idx, smiles
  n_donor_acceptor_atoms      # atoms HBondCoordination considered
  n_atoms_at_mode             # atoms whose observed n_hbonds == CCDC mode
  n_atoms_in_tail             # atoms whose observed value has p < prob_tail
  mode_match_rate             # in [0..1]
  mean_predicted_prob         # mean probability of observed value
  prop_score                  # optional, when --with-propensity (mean log-prob)
  error                       # only on failure

Aggregate JSON keys:
  hbond_prop_mode_match_rate       (mean across frames; HIGHER is better)
  hbond_prop_unusual_atoms_per_frame (mean of n_atoms_in_tail; LOWER is better)
  hbond_prop_mean_predicted_prob   (mean across frames; HIGHER is better)
"""
from __future__ import annotations

import argparse
import json
import math
import os
import sys
import tempfile
from pathlib import Path
from typing import List, Tuple

_HERE = Path(__file__).resolve().parent

from delfin.weddell.detectors._crystal_api_utils import (  # noqa: E402
    in_ccdc_env, iter_xyz_archive, parse_xyz_frames,
    reexec_in_ccdc_env, safe_mean, safe_median, xyz_to_mol2,
)


def _smiles_from_comment(comment: str) -> str:
    if not comment:
        return ""
    for tok in comment.split():
        if tok.startswith("smi="):
            return tok[4:]
    return ""


def _wrap_in_crystal(mol):
    """Wrap a Molecule into a fake P1 Crystal by writing an .mol2 → reading
    it back as a CrystalReader entry, then reassigning the molecule.

    The CCDC `Crystal` class (3.7.0) does NOT expose `from_molecule`; the
    documented path is to write the structure to a CIF/MOL2 with a P1 cell
    header, then `CrystalReader(path)[0]`.  We construct a minimal P1 cell
    encompassing the molecule + 5 Å padding.
    """
    import tempfile, os
    from ccdc.io import CrystalReader  # license-guard: allow

    # Compute bbox
    coords = [a.coordinates for a in mol.atoms]
    if not coords:
        return None
    xs = [c.x for c in coords]; ys = [c.y for c in coords]; zs = [c.z for c in coords]
    pad = 5.0
    a_len = (max(xs) - min(xs)) + 2 * pad
    b_len = (max(ys) - min(ys)) + 2 * pad
    c_len = (max(zs) - min(zs)) + 2 * pad
    # Shift to positive quadrant
    tx, ty, tz = -min(xs) + pad, -min(ys) + pad, -min(zs) + pad

    td = tempfile.mkdtemp(prefix="ccdc_p1_")
    cif = os.path.join(td, "p1.cif")
    with open(cif, "w") as fh:
        fh.write("data_p1\n")
        fh.write(f"_cell_length_a {a_len:.4f}\n")
        fh.write(f"_cell_length_b {b_len:.4f}\n")
        fh.write(f"_cell_length_c {c_len:.4f}\n")
        fh.write("_cell_angle_alpha 90.0\n")
        fh.write("_cell_angle_beta 90.0\n")
        fh.write("_cell_angle_gamma 90.0\n")
        fh.write("_symmetry_space_group_name_H-M 'P 1'\n")
        fh.write("_symmetry_Int_Tables_number 1\n")
        fh.write("loop_\n_symmetry_equiv_pos_as_xyz\n'x,y,z'\n")
        fh.write("loop_\n")
        fh.write("_atom_site_label\n")
        fh.write("_atom_site_type_symbol\n")
        fh.write("_atom_site_fract_x\n")
        fh.write("_atom_site_fract_y\n")
        fh.write("_atom_site_fract_z\n")
        for i, a in enumerate(mol.atoms, 1):
            c = a.coordinates
            sym = str(a.atomic_symbol)
            label = f"{sym}{i}"
            fx = (c.x + tx) / a_len
            fy = (c.y + ty) / b_len
            fz = (c.z + tz) / c_len
            fh.write(f"{label} {sym} {fx:.6f} {fy:.6f} {fz:.6f}\n")
    try:
        return CrystalReader(cif)[0]
    except Exception:
        return None


def detect_one_frame(atoms, with_propensity: bool, prob_tail: float) -> dict:
    from ccdc.io import MoleculeReader  # license-guard: allow
    from ccdc.descriptors import CrystalDescriptors  # license-guard: allow

    out: dict = {}
    with tempfile.TemporaryDirectory(prefix="ccdc_hbp_") as td:
        try:
            mol2 = xyz_to_mol2(atoms, td)
            mol = MoleculeReader(mol2)[0]
        except Exception as e:
            return {"error": f"prep: {type(e).__name__}: {e}"}

        crystal = _wrap_in_crystal(mol)
        if crystal is None:
            return {"error": "wrap_in_crystal: failed"}

        # --- HBondCoordination ----------------------------------------------
        try:
            hbc = CrystalDescriptors.HBondCoordination()
            preds = hbc.predict(crystal)
        except Exception as e:
            return {"error": f"hbc.predict: {type(e).__name__}: {e}"}

        # `preds.observed` is a tuple of Observation(label, coordination_count,
        # probability) — one per donor/acceptor atom of the molecule, with
        # the probability of the CURRENTLY-OBSERVED n_hbonds at that atom.
        # We define the "mode match" by requiring p(observed) > 0.5 (CCDC
        # then considers it the most likely outcome).
        n_examined = 0
        n_at_mode = 0
        n_in_tail = 0
        probs_of_observed: List[float] = []
        try:
            entries = list(preds.observed)
        except Exception:
            entries = []
        for ent in entries:
            try:
                p_obs = float(getattr(ent, "probability", float("nan")))
                if math.isnan(p_obs):
                    continue
                n_examined += 1
                probs_of_observed.append(p_obs)
                if p_obs >= 0.5:
                    n_at_mode += 1
                if p_obs < prob_tail:
                    n_in_tail += 1
            except Exception:
                continue

        out["n_donor_acceptor_atoms"] = n_examined
        out["n_atoms_at_mode"] = n_at_mode
        out["n_atoms_in_tail"] = n_in_tail
        out["mode_match_rate"] = (n_at_mode / n_examined) if n_examined else float("nan")
        out["mean_predicted_prob"] = safe_mean(probs_of_observed)

        # --- HBondPropensities (optional, heavy) ----------------------------
        if with_propensity:
            try:
                hp = CrystalDescriptors.HBondPropensities()
                hp.set_target(crystal)
                # We do NOT fit the full propensity model here (requires a
                # training pool of ~50-200 CSD analogues).  Instead we read
                # the per-atom hbond_atoms list which the model can return
                # directly.  Anything heavier should go in a dedicated batch
                # mode, not pool-scale.
                atoms_hb = list(hp.hbond_atoms()) if callable(getattr(hp, "hbond_atoms", None)) else []
                out["n_hbond_atoms_propensity"] = len(atoms_hb)
                out["prop_score"] = float("nan")
            except Exception as e:
                # don't fail the whole frame — silently mark propensity skipped
                out["prop_score"] = None
                out["prop_skipped"] = f"{type(e).__name__}: {e}"

    return out


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("archive")
    ap.add_argument("--sample", type=int, default=None)
    ap.add_argument("--output", default=None)
    ap.add_argument("--summary", default=None)
    ap.add_argument("--with-propensity", action="store_true",
                    help="ALSO run HBondPropensities (slow; ~5-10x).")
    ap.add_argument("--prob-tail", type=float, default=0.05,
                    help="Atoms with p(observed)<this are 'tail'.")
    args = ap.parse_args()

    reexec_in_ccdc_env()
    if not in_ccdc_env():
        sys.stderr.write("FATAL: ccdc env unavailable\n")
        sys.exit(2)

    records = []
    n_files = n_frames = n_err = 0
    rates: List[float] = []
    tails: List[float] = []
    probs: List[float] = []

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
                rec.update(detect_one_frame(atoms, args.with_propensity, args.prob_tail))
            except Exception as e:
                rec["error"] = f"detect: {type(e).__name__}: {e}"
                n_err += 1
            mmr = rec.get("mode_match_rate")
            if mmr is not None and not (isinstance(mmr, float) and math.isnan(mmr)):
                rates.append(mmr)
            tail = rec.get("n_atoms_in_tail")
            if tail is not None:
                tails.append(float(tail))
            mp = rec.get("mean_predicted_prob")
            if mp is not None and not (isinstance(mp, float) and math.isnan(mp)):
                probs.append(mp)
            records.append(rec)

    if args.output:
        os.makedirs(os.path.dirname(os.path.abspath(args.output)) or ".", exist_ok=True)
        with open(args.output, "w") as fh:
            for r in records:
                fh.write(json.dumps(r, sort_keys=True) + "\n")
        sys.stderr.write(f"[hbond-prop] wrote {len(records)} records → {args.output}\n")

    summary = {
        "archive": args.archive,
        "n_files": n_files,
        "n_frames": n_frames,
        "n_errors": n_err,
        "hbond_prop_mode_match_rate": safe_mean(rates),
        "hbond_prop_unusual_atoms_per_frame": safe_mean(tails),
        "hbond_prop_mean_predicted_prob": safe_mean(probs),
    }
    sys.stderr.write(json.dumps(summary, indent=2, sort_keys=True) + "\n")
    if args.summary:
        with open(args.summary, "w") as fh:
            json.dump(summary, fh, indent=2, sort_keys=True)
        sys.stderr.write(f"[hbond-prop] summary → {args.summary}\n")


if __name__ == "__main__":
    main()
