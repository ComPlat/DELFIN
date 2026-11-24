#!/usr/bin/env python3
"""crystal_overlay_symmetric.py — CCDC-extended detector #2 (symmetric RMSD).

Drop-in companion (NOT replacement) for `crystal_validate.py`:
this script uses `ccdc.descriptors.MolecularDescriptors.Overlay`, whose
atom_match algorithm understands chemical symmetry (Cp ring equivalents,
identical-donor positions in octahedra, etc.).  Greedy element-tuple matching
in `crystal_validate.py` mis-assigns those.

For each XYZ frame, we
  1.  convert to MOL2 (obabel),
  2.  CCDC-load and assign bond types,
  3.  for every CCDC reference .mol2 in the refdir whose stem matches the
      XYZ filename (case-insensitive, before-first-non-alnum), run
      `Overlay(xyz_mol, ref_mol, with_symmetry=True, match_elements=True)`,
  4.  also compute the legacy element-tuple Kabsch RMSD (numpy SVD) on the
      common heavy-atom subset, so we can directly report the delta.

OUTPUT (CSV, one row per matched XYZ + reference):
    refcode, xyz_path, frame_idx,
    n_atoms_matched, n_atoms_ref, n_atoms_query,
    rmsd_kabsch_greedy, rmsd_overlay_symmetric, delta_rmsd

A small JSON summary is also emitted.

USAGE
  python crystal_overlay_symmetric.py <archive_dir|xyz> \\
        --ref-dir <folder of reference .mol2 files> \\
        [--sample N] [--csv OUT.csv] [--summary OUT.json]

  --ref-dir defaults to the crystal folder of delfin.weddell._config (WEDDELL_CRYSTAL_DIR).

NOTES on refcode matching
  The CCDC reference dir holds files like `<REFCODE>.mol2`.  XYZ files in the
  archive are sometimes named like `042-<REFCODE>.xyz`.  We extract the LAST
  word-token of length >= 5 from the XYZ stem and match it (case-insensitive)
  against the reference stems; the first match wins.  If no match, the XYZ
  is skipped.
"""
from __future__ import annotations

import argparse
import csv
import json
import os
import re
import sys
import tempfile
from pathlib import Path
from typing import Iterator, List, Optional, Tuple

_HERE = Path(__file__).resolve().parent

from delfin.weddell import _config  # noqa: E402
from delfin.weddell.detectors._crystal_api_utils import (  # noqa: E402
    in_ccdc_env, iter_xyz_archive, parse_xyz_frames,
    reexec_in_ccdc_env, safe_mean, safe_median, xyz_to_mol2,
)


# ---------------------------------------------------------------------------
# Refcode matching helpers
# ---------------------------------------------------------------------------

_TOK_RE = re.compile(r"[A-Z][A-Z0-9]{4,}")


def extract_candidate_refcodes(xyz_stem: str) -> List[str]:
    """Find substrings of the XYZ filename that look like CCDC refcodes.

    A refcode is conventionally 6-8 uppercase alphanumeric chars.  We accept
    any token of length >= 5.  Returns longest-first so we prefer
    `XYZQABC1` over `XYZQABC`.
    """
    up = xyz_stem.upper()
    toks = _TOK_RE.findall(up)
    toks.sort(key=len, reverse=True)
    return toks


def build_refcode_index(ref_dir: str) -> dict:
    out = {}
    if not os.path.isdir(ref_dir):
        return out
    for f in sorted(os.listdir(ref_dir)):
        if not f.endswith(".mol2"):
            continue
        stem = f[:-5].upper()
        out[stem] = os.path.join(ref_dir, f)
    return out


# ---------------------------------------------------------------------------
# Legacy Kabsch (greedy element match) — same algorithm as crystal_validate.py
# but operating on ALL heavy atoms, not just the donor set.  Implemented here
# so the delta is apples-to-apples.
# ---------------------------------------------------------------------------

def _kabsch_rmsd(P, Q):
    import numpy as np
    Pa = np.asarray(P, float)
    Qa = np.asarray(Q, float)
    Pa = Pa - Pa.mean(0)
    Qa = Qa - Qa.mean(0)
    H = Pa.T @ Qa
    U, S, Vt = np.linalg.svd(H)
    d = 1.0 if (Pa.shape[0] >= 3 and float(__import__("numpy").linalg.det(Vt.T @ U.T)) >= 0) else -1.0
    D = __import__("numpy").diag([1.0, 1.0, d])
    R = Vt.T @ D @ U.T
    Pr = Pa @ R.T
    return float(((Pr - Qa) ** 2).sum(1).mean() ** 0.5)


def _greedy_pair_indices(xyz_atoms, ref_atoms) -> Tuple[List[int], List[int]]:
    """Return (idx_xyz, idx_ref) — element-aware greedy nearest-in-centroid-frame.

    Sort by centroid distance descending so outer atoms anchor first (stable
    for ring systems).  This is the same correspondence used by
    `greedy_kabsch_heavy`; exposing it lets the symmetric-overlay path build
    its CCDC atom pairs from the SAME correspondence, so the RMSD delta
    actually measures with-symmetry vs without-symmetry rather than
    pairing-strategy noise.
    """
    import numpy as np
    P_xyz = [(i, e, p) for i, (e, p) in enumerate(xyz_atoms) if e != "H"]
    P_ref = [(i, e, p) for i, (e, p) in enumerate(ref_atoms) if e != "H"]
    if not P_xyz or not P_ref:
        return [], []
    Pc = np.array([p for _, _, p in P_xyz], float)
    Qc = np.array([p for _, _, p in P_ref], float)
    Pc -= Pc.mean(0)
    Qc -= Qc.mean(0)
    used = [False] * len(P_ref)
    pairs_x, pairs_r = [], []
    order = sorted(range(len(P_xyz)),
                   key=lambda k: -(Pc[k][0] ** 2 + Pc[k][1] ** 2 + Pc[k][2] ** 2))
    for k in order:
        ei = P_xyz[k][1]
        pi = Pc[k]
        best_j, best_cost = -1, 1e9
        for j in range(len(P_ref)):
            if used[j]:
                continue
            ej = P_ref[j][1]
            pj = Qc[j]
            d = float(((pi[0] - pj[0]) ** 2 + (pi[1] - pj[1]) ** 2 + (pi[2] - pj[2]) ** 2) ** 0.5)
            cost = d + (0.0 if ej == ei else 5.0)
            if cost < best_cost:
                best_cost, best_j = cost, j
        if best_j >= 0:
            used[best_j] = True
            pairs_x.append(P_xyz[k][0])
            pairs_r.append(P_ref[best_j][0])
    return pairs_x, pairs_r


def greedy_kabsch_heavy(xyz_atoms, ref_atoms) -> Tuple[float, int]:
    """RMSD on heavy-atom subset, greedy element match by nearest pairing."""
    import numpy as np
    ix, ir = _greedy_pair_indices(xyz_atoms, ref_atoms)
    n = len(ix)
    if n < 3:
        return float("nan"), n
    P = np.array([xyz_atoms[i][1] for i in ix], float)
    Q = np.array([ref_atoms[i][1] for i in ir], float)
    P -= P.mean(0)
    Q -= Q.mean(0)
    return _kabsch_rmsd(P, Q), n


# ---------------------------------------------------------------------------
# Symmetric overlay via ccdc.descriptors.MolecularDescriptors.Overlay
# ---------------------------------------------------------------------------

def _largest_component(mol):
    """Return the largest connected component of `mol` (by heavy-atom count).
    Many CCDC entries contain a metal complex + counterion/solvent; the Overlay
    API rejects multi-component molecules outright, so we pre-filter."""
    comps = mol.components
    if not comps:
        return mol
    def _heavy(c):
        return sum(1 for a in c.atoms if a.atomic_symbol != "H")
    return max(comps, key=_heavy)


def _ccdc_pairs_from_coord_correspondence(m_xyz, m_ref):
    """Build (atom_xyz, atom_ref) pairs using the SAME element-aware nearest
    rule as the greedy Kabsch path, so the with-symmetry RMSD delta isolates
    the symmetry effect (not the pairing choice)."""
    heavy_xyz = [a for a in m_xyz.atoms if a.atomic_symbol != "H"]
    heavy_ref = [a for a in m_ref.atoms if a.atomic_symbol != "H"]
    if not heavy_xyz or not heavy_ref:
        return []
    xa = [(a.atomic_symbol, (a.coordinates.x, a.coordinates.y, a.coordinates.z))
          for a in heavy_xyz]
    ra = [(a.atomic_symbol, (a.coordinates.x, a.coordinates.y, a.coordinates.z))
          for a in heavy_ref]
    ix, ir = _greedy_pair_indices(xa, ra)
    return [(heavy_xyz[i], heavy_ref[j]) for i, j in zip(ix, ir)]


def symmetric_overlay_rmsd(xyz_mol2_path: str, ref_mol2_path: str) -> Tuple[float, int, str]:
    """Return (rmsd, n_matched, status).  rmsd=NaN on failure.

    Strategy: largest-component filter, build explicit heavy-atom pairs by
    THE SAME element-aware greedy nearest used in greedy_kabsch_heavy, then call
    `MolecularDescriptors.rmsd(m1, m2, atoms=pairs, overlay=True,
                                exclude_hydrogens=True, with_symmetry=True)`.

    `with_symmetry=True` lets CCDC swap chemically-equivalent atoms.  Using
    matched pairing strategies means delta_rmsd ≠ 0 is attributable to the
    symmetry swap (and to CCDC's optimal-rotation that may differ slightly
    from our Kabsch).
    """
    from ccdc.io import MoleculeReader  # license-guard: allow
    from ccdc.descriptors import MolecularDescriptors  # license-guard: allow
    try:
        m_xyz_full = MoleculeReader(xyz_mol2_path)[0]
        m_ref_full = MoleculeReader(ref_mol2_path)[0]
    except Exception as e:
        return float("nan"), 0, f"read-error: {type(e).__name__}: {e}"
    m_xyz = _largest_component(m_xyz_full)
    m_ref = _largest_component(m_ref_full)
    try:
        pairs = _ccdc_pairs_from_coord_correspondence(m_xyz, m_ref)
    except Exception as e:
        return float("nan"), 0, f"pair-error: {type(e).__name__}: {e}"
    if len(pairs) < 3:
        return float("nan"), len(pairs), f"too-few-pairs: {len(pairs)}"
    # We use `Overlay(..., atoms=pairs, with_symmetry=True)` which:
    #   (a) DOES perform Kabsch-style optimal superposition (verified),
    #   (b) attempts symmetry-aware swap of equivalent atoms when graph-iso
    #       between the two MOL2 inputs holds.  When the obabel-derived bond
    #       graph differs from the CCDC reference graph the with_symmetry
    #       branch raises; we then fall back to with_symmetry=False which
    #       performs the SAME Kabsch but skips the equivalence swap.
    # Note: `MolecularDescriptors.rmsd(..., overlay=True, with_symmetry=False)`
    # does NOT actually perform the Kabsch step (verified empirically).
    try:
        ov = MolecularDescriptors.Overlay(
            m_xyz, m_ref,
            atoms=pairs,
            with_symmetry=True,
            match_elements=True,
        )
        return float(ov.rmsd), len(pairs), "ok"
    except Exception as e_sym:
        try:
            ov = MolecularDescriptors.Overlay(
                m_xyz, m_ref,
                atoms=pairs,
                with_symmetry=False,
                match_elements=True,
            )
            return float(ov.rmsd), len(pairs), "ok-no-sym"
        except Exception as e2:
            return float("nan"), len(pairs), f"overlay-error: {type(e_sym).__name__}: {e_sym}"


# ---------------------------------------------------------------------------
# Main
# ---------------------------------------------------------------------------

def _parse_mol2_atoms(path: str):
    """Lightweight MOL2 parser (just the ATOM section), returns [(elem,(x,y,z))]."""
    out = []
    section = None
    with open(path) as fh:
        for line in fh:
            s = line.strip()
            if s.startswith("@<TRIPOS>"):
                section = s.split(">", 1)[1]
                continue
            if section != "ATOM" or not s or s.startswith("#"):
                continue
            parts = s.split()
            if len(parts) < 6:
                continue
            try:
                x, y, z = float(parts[2]), float(parts[3]), float(parts[4])
            except ValueError:
                continue
            sybyl = parts[5].split(".")[0]
            m = re.match(r"([A-Z][a-z]?)", sybyl)
            elem = m.group(1) if m else sybyl
            out.append((elem, (x, y, z)))
    return out


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("archive", help="dir of XYZ files OR a single .xyz")
    ap.add_argument("--ref-dir",
                    default=_config.crystal_dir(),
                    help="folder of reference crystal .mol2 files (default: WEDDELL_CRYSTAL_DIR)")
    ap.add_argument("--sample", type=int, default=None,
                    help="process at most N matching XYZ files")
    ap.add_argument("--csv", default=None, help="output CSV path")
    ap.add_argument("--summary", default=None, help="output JSON summary path")
    args = ap.parse_args()
    if not args.ref_dir:
        sys.exit("crystal_overlay_symmetric: no reference crystal folder (pass --ref-dir DIR or set WEDDELL_CRYSTAL_DIR)")

    reexec_in_ccdc_env()
    if not in_ccdc_env():
        sys.stderr.write("FATAL: ccdc env unavailable after reexec\n")
        sys.exit(2)

    ref_idx = build_refcode_index(args.ref_dir)
    if not ref_idx:
        sys.stderr.write(f"WARN: no .mol2 found in {args.ref_dir}\n")

    rows = []
    n_processed = 0
    n_matched_refcode = 0
    n_overlay_ok = 0

    for xyz_path in iter_xyz_archive(args.archive):
        if args.sample is not None and n_matched_refcode >= args.sample:
            break
        stem = Path(xyz_path).stem
        cands = extract_candidate_refcodes(stem)
        ref_path = None
        ref_stem = None
        for c in cands:
            if c in ref_idx:
                ref_path = ref_idx[c]
                ref_stem = c
                break
        if ref_path is None:
            continue                               # no CCDC ground truth for this XYZ
        n_matched_refcode += 1

        try:
            frames = list(parse_xyz_frames(xyz_path))
        except Exception as e:
            rows.append({"refcode": ref_stem, "xyz_path": xyz_path, "frame_idx": -1,
                         "error": f"parse: {type(e).__name__}: {e}"})
            continue

        ref_atoms = _parse_mol2_atoms(ref_path)
        n_atoms_ref = len(ref_atoms)

        # Compare ALL frames, then choose best (lowest symmetric RMSD).  For
        # multi-frame XYZ the archive may hold many isomers per refcode; we
        # match per-frame and the "best" gives a fair generator score.
        best = None
        for fi, (comment, atoms) in enumerate(frames):
            n_processed += 1
            row = {
                "refcode": ref_stem,
                "xyz_path": xyz_path,
                "frame_idx": fi,
                "n_atoms_ref": n_atoms_ref,
                "n_atoms_query": len(atoms),
            }
            with tempfile.TemporaryDirectory(prefix="ccdc_ov_") as td:
                try:
                    xyz_mol2 = xyz_to_mol2(atoms, td)
                except Exception as e:
                    row["error"] = f"obabel: {type(e).__name__}: {e}"
                    rows.append(row)
                    continue
                # legacy greedy Kabsch
                try:
                    rmsd_g, n_g = greedy_kabsch_heavy(atoms, ref_atoms)
                except Exception as e:
                    rmsd_g, n_g = float("nan"), 0
                    row["error_greedy"] = f"{type(e).__name__}: {e}"
                # symmetric overlay
                rmsd_s, n_s, status = symmetric_overlay_rmsd(xyz_mol2, ref_path)
                row["rmsd_kabsch_greedy"] = round(rmsd_g, 4) if rmsd_g == rmsd_g else None
                row["rmsd_overlay_symmetric"] = round(rmsd_s, 4) if rmsd_s == rmsd_s else None
                row["n_atoms_matched"] = max(n_g, n_s)
                row["overlay_status"] = status
                if rmsd_s == rmsd_s and rmsd_g == rmsd_g:
                    row["delta_rmsd"] = round(rmsd_g - rmsd_s, 4)
                    n_overlay_ok += 1
                else:
                    row["delta_rmsd"] = None
            rows.append(row)
            if rmsd_s == rmsd_s:
                if best is None or rmsd_s < best:
                    best = rmsd_s

    if args.csv:
        cols = ["refcode", "xyz_path", "frame_idx", "n_atoms_ref",
                "n_atoms_query", "n_atoms_matched",
                "rmsd_kabsch_greedy", "rmsd_overlay_symmetric", "delta_rmsd",
                "overlay_status", "error", "error_greedy"]
        os.makedirs(os.path.dirname(os.path.abspath(args.csv)) or ".", exist_ok=True)
        with open(args.csv, "w", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=cols, extrasaction="ignore")
            w.writeheader()
            for r in rows:
                w.writerow(r)
        sys.stderr.write(f"[ccdc-overlay-sym] wrote {len(rows)} rows → {args.csv}\n")
    else:
        for r in rows:
            print(json.dumps(r, sort_keys=True))

    g_vals = [r["rmsd_kabsch_greedy"] for r in rows if r.get("rmsd_kabsch_greedy") is not None]
    s_vals = [r["rmsd_overlay_symmetric"] for r in rows if r.get("rmsd_overlay_symmetric") is not None]
    d_vals = [r["delta_rmsd"] for r in rows if r.get("delta_rmsd") is not None]
    summary = {
        "archive": args.archive,
        "ref_dir": args.ref_dir,
        "n_refcodes_matched": n_matched_refcode,
        "n_frames_processed": n_processed,
        "n_overlay_ok": n_overlay_ok,
        "rmsd_kabsch_greedy_mean": safe_mean(g_vals),
        "rmsd_kabsch_greedy_median": safe_median(g_vals),
        "rmsd_overlay_symmetric_mean": safe_mean(s_vals),
        "rmsd_overlay_symmetric_median": safe_median(s_vals),
        "delta_rmsd_mean": safe_mean(d_vals),
        "delta_rmsd_median": safe_median(d_vals),
        "delta_rmsd_n_positive": sum(1 for v in d_vals if v > 0),
        "delta_rmsd_n_negative": sum(1 for v in d_vals if v < 0),
    }
    sys.stderr.write(json.dumps(summary, indent=2, sort_keys=True) + "\n")
    if args.summary:
        with open(args.summary, "w") as fh:
            json.dump(summary, fh, indent=2, sort_keys=True)
        sys.stderr.write(f"[ccdc-overlay-sym] summary → {args.summary}\n")


if __name__ == "__main__":
    main()
