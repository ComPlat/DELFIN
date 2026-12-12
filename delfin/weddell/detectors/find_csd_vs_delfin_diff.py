#!/usr/bin/env python3
"""find_csd_vs_delfin_diff.py — per-bond / per-angle Δ vs CSD reference.

Goal:
    Make the differences between DELFIN-generated and real (CSD/CCDC)
    structures tangible.  csd_rmsd_best_isomer reports an aggregate RMSD
    per refcode (e.g. 0.76 Å for one reference crystal), but that single number does NOT say
    *where* or *what* is wrong.  This detector localises the difference to
    individual bonds and angles, attaches a fine-grained atom-pair-type
    (L1-L5 from atom_type_classifier), and aggregates Δ-distributions over
    multiple refcodes so systematic biases become visible.

Methodology:
    1.  For each refcode, locate the matching DELFIN file (substring match
        on stem) and parse multi-frame XYZ.
    2.  Reuse `csd_rmsd_best_isomer.extract_metal_fragment` to drop CSD
        counter-ions / solvent / lattice waters.
    3.  Reuse `csd_rmsd_best_isomer.hungarian_kabsch_iter` to identify the
        best-matching DELFIN isomer.  Re-run a final Hungarian-Kabsch pass
        on heavy atoms to recover the actual atom-correspondence (idx_csd
        -> idx_delfin) and the rotated DELFIN coordinates.
    4.  Per bond (i,j) where BOTH atoms are matched and a covalent bond
        exists in CSD AND in DELFIN: record d_CSD, d_DELFIN, Δ, atom-pair
        type using `atom_type_classifier`.
    5.  Per angle (i-j-k): three atoms matched, j is the central atom, the
        bonds j-i and j-k both exist in CSD AND in DELFIN.  Record θ_CSD,
        θ_DELFIN, Δ.
    6.  Aggregate by canonical pair-type: distribution of Δ across ALL
        refcodes.

CLI:
    python scripts/find_csd_vs_delfin_diff.py \
        --csd-dir       <crystal-dir> \
        --delfin-archive <archive-dir> \
        --output        results/per_commit/<run>/csd_vs_delfin_diff.csv

Outputs (next to --output):
    <stem>.csv          per-bond Δ (one row per matched bond)
    <stem>_angles.csv   per-angle Δ (one row per matched angle)
    <stem>.md           per-pair-type aggregate + per-refcode highlights
    <stem>_overlay/     side-by-side 2-frame XYZ per refcode (rmsd<1.5)

Read-only on inputs.
"""
from __future__ import annotations

import argparse
import csv
import math
import os
import sys
import time
from collections import Counter, defaultdict
from pathlib import Path
from statistics import median
from typing import Dict, List, Optional, Sequence, Tuple

import numpy as np

# Make sibling modules importable.
SCRIPTS_DIR = Path(__file__).resolve().parent

from delfin.weddell.detectors.atom_type_classifier import (  # noqa: E402
    COV_R as ATC_COV_R,
    build_bond_graph,
    canonical_pair,
    classify_all,
)
from delfin.weddell.detectors.csd_rmsd_best_isomer import (  # noqa: E402
    COV_R,
    METALS,
    extract_metal_fragment,
    find_delfin_file,
    heavy_only,
    hungarian_kabsch_iter,
    parse_xyz_multiframe,
    parse_xyz_single,
)
from delfin.weddell.detectors.calibration_framework import load_runtime_thresholds_for  # noqa: E402


def _runtime_thresholds(metric: str) -> dict:
    return load_runtime_thresholds_for("csd_vs_delfin_diff", metric)


def _t(metric: str, key: str, default):
    return _runtime_thresholds(metric).get(key, default)


def _tv(metric: str, key: str, default):
    """Scalar variant: unwraps {"value": x} stats-dict overrides."""
    v = _t(metric, key, default)
    if isinstance(v, dict):
        return v.get("value", default)
    return v


# ---------------------------------------------------------------------------
# Calibration thresholds (documented in module docstring).
# ---------------------------------------------------------------------------

DIFF_THRESHOLDS = {
    "systemic_bias_min_n_samples": 20,
    "systemic_bias_significance_sigma": 2.0,    # |mean_delta| > 2*std → flag
    "recurring_pattern_min_pct_files": 0.30,    # pattern in >30% files = recurring
    "visualization_rmsd_threshold": 1.5,         # only emit overlay XYZ <= 1.5 Å
    "bond_good_max_abs_delta": 0.05,             # |Δ| (Å) ≤ 0.05 = good
    "bond_medium_max_abs_delta": 0.20,           # 0.05 < |Δ| ≤ 0.20 = medium
    "angle_good_max_abs_delta": 5.0,             # |Δ| (°) ≤ 5 = good
    "angle_medium_max_abs_delta": 15.0,          # 5 < |Δ| ≤ 15 = medium
}


def _diff_t(key: str) -> float:
    """Resolve a DIFF_THRESHOLDS key with optional YAML override.

    Convention: YAML pair_thresholds use the same key name with a single-
    field stats dict ``{"value": x}``. Returns the original constant when
    no YAML override exists (byte-identical default behaviour)."""
    return _tv("diff_thresholds", key, DIFF_THRESHOLDS[key])


# ---------------------------------------------------------------------------
# Geometry primitives
# ---------------------------------------------------------------------------

def _bond_distance(p_a: np.ndarray, p_b: np.ndarray) -> float:
    return float(np.linalg.norm(p_a - p_b))


def _bond_angle_deg(
    p_center: np.ndarray, p_a: np.ndarray, p_b: np.ndarray
) -> Optional[float]:
    """Angle a-center-b in degrees, or None if degenerate."""
    va = p_a - p_center
    vb = p_b - p_center
    na = float(np.linalg.norm(va))
    nb = float(np.linalg.norm(vb))
    if na < 1e-6 or nb < 1e-6:
        return None
    c = float(np.dot(va, vb) / (na * nb))
    c = max(-1.0, min(1.0, c))
    return math.degrees(math.acos(c))


def _atoms_to_classifier_form(
    atoms: Sequence[Tuple[str, np.ndarray]],
) -> List[Tuple[str, float, float, float]]:
    """atom_type_classifier expects (sym, x, y, z) tuples."""
    return [(s, float(p[0]), float(p[1]), float(p[2])) for s, p in atoms]


# ---------------------------------------------------------------------------
# Atom correspondence after best-isomer selection
# ---------------------------------------------------------------------------

def _atom_correspondence(
    csd_heavy: List[Tuple[str, np.ndarray]],
    delfin_heavy: List[Tuple[str, np.ndarray]],
) -> Optional[Dict]:
    """Run a final Hungarian-Kabsch and return the per-element pairing
    plus the rotated DELFIN coordinates.

    Returns dict with keys:
      pairs           list[(csd_heavy_idx, delfin_heavy_idx)]
      delfin_rotated  list[(sym, np.ndarray)] in original heavy index order,
                      coordinates rotated/translated onto CSD frame
      rmsd            final Kabsch RMSD over the matched pairs
    """
    if not csd_heavy or not delfin_heavy:
        return None

    # Group by element
    csd_by: Dict[str, List[Tuple[int, np.ndarray]]] = defaultdict(list)
    del_by: Dict[str, List[Tuple[int, np.ndarray]]] = defaultdict(list)
    for i, (s, p) in enumerate(csd_heavy):
        csd_by[s].append((i, p))
    for i, (s, p) in enumerate(delfin_heavy):
        del_by[s].append((i, p))

    common_syms = sorted(set(csd_by) & set(del_by))
    if not common_syms:
        return None

    # Use the iterated multi-seed result first to find the best rotation.
    # WEDDELL2_CORR_SEEDED=1 (WEDDELL2 K1): that rotation is the start of the
    # ICP below.  Default 0 = the historical ICP from identity, which depends
    # on the build's orientation: in the crystal's own frame the identity is by
    # accident the right start, rigidly moved it can lock into a wrong pairing
    # (identical geometry, different correspondence).
    seeded = os.environ.get("WEDDELL2_CORR_SEEDED", "0").strip() == "1"
    best = hungarian_kabsch_iter(csd_heavy, delfin_heavy, return_transform=seeded)
    if best is None:
        return None

    # Re-derive the correspondence + rotation deterministically using the
    # element-grouping technique mirrored from csd_rmsd_best_isomer (we need
    # the actual indices, not just stats).  We rerun ICP from identity (or,
    # seeded, from the best start's rotation) with more iterations to
    # converge robustly.
    csd_full = np.array([p for _, p in csd_heavy])
    del_full = np.array([p for _, p in delfin_heavy])
    csd_centroid = csd_full.mean(axis=0)
    del_centroid = del_full.mean(axis=0)

    csd_pts = {s: np.array([p for _, p in csd_by[s]]) for s in common_syms}
    del_pts = {s: np.array([p for _, p in del_by[s]]) for s in common_syms}
    csd_pts_c = {s: csd_pts[s] - csd_centroid for s in common_syms}
    del_pts_c = {s: del_pts[s] - del_centroid for s in common_syms}

    # The rotation part of a rigid motion does not depend on the centre it is
    # taken about, so the seed applies unchanged to these centroid frames.
    R = np.array(best["rotation"], float) if seeded else np.eye(3)
    prev_rmsd = float("inf")
    pairs_per_sym: Dict[str, List[Tuple[int, int]]] = {}
    final_rmsd = float("inf")
    for _ in range(15):
        del_pts_rot = {s: del_pts_c[s] @ R.T for s in common_syms}

        # Per-element Hungarian assignment.
        pairs_per_sym = {}
        P_rows = []
        Q_rows = []
        for s in common_syms:
            C = csd_pts_c[s]
            D = del_pts_rot[s]
            if C.shape[0] == 0 or D.shape[0] == 0:
                pairs_per_sym[s] = []
                continue
            cost = np.linalg.norm(C[:, None, :] - D[None, :, :], axis=-1)
            try:
                from scipy.optimize import linear_sum_assignment
                ri, ci = linear_sum_assignment(cost)
            except Exception:
                # Fallback greedy
                used = [False] * cost.shape[1]
                ri_l, ci_l = [], []
                for i in range(cost.shape[0]):
                    best_j = -1
                    best_d = float("inf")
                    for j in range(cost.shape[1]):
                        if used[j]:
                            continue
                        if cost[i, j] < best_d:
                            best_d = cost[i, j]
                            best_j = j
                    if best_j >= 0:
                        used[best_j] = True
                        ri_l.append(i)
                        ci_l.append(best_j)
                ri = np.array(ri_l)
                ci = np.array(ci_l)

            pairs_per_sym[s] = list(zip(ri.tolist(), ci.tolist()))
            for r, c in zip(ri, ci):
                P_rows.append(C[int(r)])
                Q_rows.append(D[int(c)])

        if not P_rows:
            return None

        P = np.array(P_rows)
        Q = np.array(Q_rows)
        # Kabsch: align Q onto P
        Hm = Q.T @ P
        U, _S, Vt = np.linalg.svd(Hm)
        d = float(np.sign(np.linalg.det(Vt.T @ U.T)))
        R_step = Vt.T @ np.diag([1.0, 1.0, d]) @ U.T
        # Update R cumulatively (R rotates del_pts_c onto csd_pts_c)
        R = R_step @ R

        # New RMSD
        Q_new = Q @ R_step.T
        diff = Q_new - P
        rmsd = float(np.sqrt((diff * diff).sum() / P.shape[0]))
        final_rmsd = rmsd
        if abs(prev_rmsd - rmsd) < 1e-4:
            break
        prev_rmsd = rmsd

    # Translate rotated DELFIN heavy atoms back into CSD frame.
    delfin_rotated: List[Optional[Tuple[str, np.ndarray]]] = [None] * len(delfin_heavy)
    for s in common_syms:
        D_rot = del_pts_c[s] @ R.T + csd_centroid  # global CSD frame
        for k, (orig_idx, _) in enumerate(del_by[s]):
            delfin_rotated[orig_idx] = (s, D_rot[k])
    # Atoms whose elements aren't shared still get original coords (for
    # downstream we won't reference them, but defensive default).
    for i, (s, p) in enumerate(delfin_heavy):
        if delfin_rotated[i] is None:
            delfin_rotated[i] = (s, p)

    # Build pairs in heavy-atom-index space.
    pairs_global: List[Tuple[int, int]] = []
    for s in common_syms:
        csd_indices = [orig for orig, _ in csd_by[s]]
        del_indices = [orig for orig, _ in del_by[s]]
        for ri, ci in pairs_per_sym.get(s, []):
            pairs_global.append((csd_indices[ri], del_indices[ci]))

    return {
        "pairs": pairs_global,
        "delfin_rotated": delfin_rotated,
        "rmsd": final_rmsd,
    }


# ---------------------------------------------------------------------------
# Per-refcode driver
# ---------------------------------------------------------------------------

def _classify_frame(
    atoms_heavy: Sequence[Tuple[str, np.ndarray]],
) -> Tuple[List[str], List[List[int]]]:
    """Run atom_type_classifier on a heavy-atom-only frame.

    Returns (type_strings, adjacency).  Adjacency is over heavy atoms only.
    """
    cls_atoms = _atoms_to_classifier_form(atoms_heavy)
    metas, adj, _rings, _metals = classify_all(cls_atoms)
    return [m.type_string for m in metas], adj


def _detect_bonds(
    atoms_heavy: Sequence[Tuple[str, np.ndarray]],
    cov_tol_organic: float = 1.18,
    cov_tol_metal: float = 1.30,
) -> List[Tuple[int, int]]:
    """Return list of (i, j) heavy-atom bond pairs (i < j).

    Two regimes mirror atom_type_classifier.build_bond_graph:
      - organic-organic: tolerance 1.18
      - metal-X: tolerance 1.30
    """
    bonds: List[Tuple[int, int]] = []
    n = len(atoms_heavy)
    for i in range(n):
        si, pi = atoms_heavy[i]
        ri = COV_R.get(si, 1.50)
        i_metal = si in METALS
        for j in range(i + 1, n):
            sj, pj = atoms_heavy[j]
            rj = COV_R.get(sj, 1.50)
            j_metal = sj in METALS
            tol = cov_tol_metal if (i_metal or j_metal) else cov_tol_organic
            d = _bond_distance(pi, pj)
            if 0.4 < d <= (ri + rj) * tol:
                bonds.append((i, j))
    return bonds


def process_refcode(
    refcode: str,
    csd_dir: Path,
    delfin_archive: Path,
    overlay_dir: Optional[Path],
    timeout_s: float = 60.0,
    verbose: bool = False,
) -> Dict:
    """Process one refcode → record dict + lists of per-bond / per-angle rows."""
    rec: Dict = {
        "refcode": refcode,
        "smiles_id": "",
        "rmsd_heavy": "",
        "n_bonds_compared": 0,
        "n_angles_compared": 0,
        "best_isomer_idx": -1,
        "best_label": "",
        "status": "init",
    }
    bond_rows: List[Dict] = []
    angle_rows: List[Dict] = []

    csd_path = csd_dir / f"{refcode}.xyz"
    if not csd_path.exists():
        rec["status"] = "MISSING_CSD"
        return {"rec": rec, "bonds": bond_rows, "angles": angle_rows}
    csd_atoms = parse_xyz_single(csd_path)
    if not csd_atoms:
        rec["status"] = "EMPTY_CSD"
        return {"rec": rec, "bonds": bond_rows, "angles": angle_rows}

    delfin_path = find_delfin_file(refcode, delfin_archive)
    if delfin_path is None:
        rec["status"] = "NO_DELFIN_FILE"
        return {"rec": rec, "bonds": bond_rows, "angles": angle_rows}
    rec["smiles_id"] = delfin_path.stem

    frames = list(parse_xyz_multiframe(delfin_path))
    if not frames:
        rec["status"] = "EMPTY_DELFIN"
        return {"rec": rec, "bonds": bond_rows, "angles": angle_rows}

    delfin_frame0_heavy = heavy_only(frames[0][1])
    if not delfin_frame0_heavy:
        rec["status"] = "NO_HEAVY_ATOMS"
        return {"rec": rec, "bonds": bond_rows, "angles": angle_rows}
    target_elems = Counter(s for s, _ in delfin_frame0_heavy)
    csd_frag = extract_metal_fragment(csd_atoms, target_elems)
    csd_heavy = heavy_only(csd_frag)
    if not csd_heavy:
        rec["status"] = "NO_CSD_HEAVY"
        return {"rec": rec, "bonds": bond_rows, "angles": angle_rows}

    # Per-frame: pick best-matching isomer.
    t0 = time.time()
    best_idx = -1
    best_rmsd = float("inf")
    best_label = ""
    best_heavy: Optional[List[Tuple[str, np.ndarray]]] = None
    for i, (label, fr_atoms) in enumerate(frames):
        if time.time() - t0 > timeout_s:
            break
        fr_heavy = heavy_only(fr_atoms)
        if not fr_heavy:
            continue
        result = hungarian_kabsch_iter(csd_heavy, fr_heavy)
        if result is None:
            continue
        if result["rmsd"] < best_rmsd:
            best_rmsd = result["rmsd"]
            best_idx = i
            best_label = label
            best_heavy = fr_heavy

    if best_heavy is None:
        rec["status"] = "NO_MATCH"
        return {"rec": rec, "bonds": bond_rows, "angles": angle_rows}

    rec["best_isomer_idx"] = best_idx
    rec["best_label"] = best_label
    rec["rmsd_heavy"] = round(best_rmsd, 4)

    # Final correspondence + rotated DELFIN coordinates.
    corr = _atom_correspondence(csd_heavy, best_heavy)
    if corr is None:
        rec["status"] = "NO_CORRESPONDENCE"
        return {"rec": rec, "bonds": bond_rows, "angles": angle_rows}
    pairs = corr["pairs"]            # [(csd_idx, delfin_heavy_idx), ...]
    delfin_rotated = corr["delfin_rotated"]

    # Build maps both directions.
    csd_to_delfin = {ci: di for ci, di in pairs}

    # Bonds — detect on each side, intersect on matched-atom-pair set.
    csd_bonds = set(_detect_bonds(csd_heavy))
    delfin_bonds = set(_detect_bonds(best_heavy))
    # Translate CSD bonds into "csd-index" canonical form, DELFIN bonds
    # into "csd-index" form using csd_to_delfin reverse-pair (delfin-idx
    # mapped back to its csd partner).
    delfin_to_csd = {di: ci for ci, di in pairs}
    delfin_bonds_in_csd_idx = set()
    for di, dj in delfin_bonds:
        if di in delfin_to_csd and dj in delfin_to_csd:
            ci = delfin_to_csd[di]
            cj = delfin_to_csd[dj]
            if ci != cj:
                delfin_bonds_in_csd_idx.add((min(ci, cj), max(ci, cj)))
    common_bonds = csd_bonds & delfin_bonds_in_csd_idx

    # Atom-type strings (computed on each side independently for L4/L5
    # context — this is intentional: DELFIN's local environment may differ
    # from CSD's, and we use the CSD typing as the "ground truth" for the
    # row).
    csd_types, _csd_adj = _classify_frame(csd_heavy)
    # DELFIN typing (for completeness — currently not emitted to keep CSV
    # human-readable; available if needed.)

    # Pre-build adjacency lists for angle enumeration.
    # On the CSD side, canonical angles use CSD adjacency.
    csd_adj_by_atom: Dict[int, List[int]] = defaultdict(list)
    for (i, j) in csd_bonds:
        csd_adj_by_atom[i].append(j)
        csd_adj_by_atom[j].append(i)

    # Per-bond rows.
    for (ci, cj) in sorted(common_bonds):
        di = csd_to_delfin[ci]
        dj = csd_to_delfin[cj]
        d_csd = _bond_distance(csd_heavy[ci][1], csd_heavy[cj][1])
        d_del = _bond_distance(best_heavy[di][1], best_heavy[dj][1])
        delta = d_del - d_csd
        sa = csd_heavy[ci][0]
        sb = csd_heavy[cj][0]
        ta = csd_types[ci]
        tb = csd_types[cj]
        pair = canonical_pair(ta, tb)
        direction = "longer" if delta > 0 else ("shorter" if delta < 0 else "equal")
        bond_rows.append({
            "refcode": refcode,
            "smiles_id": rec["smiles_id"],
            "atom_a_idx": ci,
            "atom_b_idx": cj,
            "atom_a_sym": sa,
            "atom_b_sym": sb,
            "pair_type": pair,
            "d_csd": round(d_csd, 4),
            "d_delfin": round(d_del, 4),
            "delta": round(delta, 4),
            "abs_delta": round(abs(delta), 4),
            "direction": direction,
        })
    rec["n_bonds_compared"] = len(bond_rows)

    # Per-angle rows: enumerate j-i-k triples using CSD adjacency, require
    # both bonds also exist in DELFIN.
    delfin_adj_by_atom: Dict[int, List[int]] = defaultdict(list)
    for (i, j) in delfin_bonds:
        delfin_adj_by_atom[i].append(j)
        delfin_adj_by_atom[j].append(i)

    for jc in csd_adj_by_atom:
        nbrs = sorted(csd_adj_by_atom[jc])
        if len(nbrs) < 2:
            continue
        if jc not in csd_to_delfin:
            continue
        jd = csd_to_delfin[jc]
        for x in range(len(nbrs)):
            for y in range(x + 1, len(nbrs)):
                ic = nbrs[x]
                kc = nbrs[y]
                if ic not in csd_to_delfin or kc not in csd_to_delfin:
                    continue
                id_ = csd_to_delfin[ic]
                kd = csd_to_delfin[kc]
                if id_ not in delfin_adj_by_atom.get(jd, []):
                    continue
                if kd not in delfin_adj_by_atom.get(jd, []):
                    continue
                ang_csd = _bond_angle_deg(
                    csd_heavy[jc][1], csd_heavy[ic][1], csd_heavy[kc][1]
                )
                ang_del = _bond_angle_deg(
                    best_heavy[jd][1], best_heavy[id_][1], best_heavy[kd][1]
                )
                if ang_csd is None or ang_del is None:
                    continue
                delta_a = ang_del - ang_csd
                pair_a = canonical_pair(csd_types[ic], csd_types[kc])
                triple_label = (
                    f"{csd_heavy[ic][0]}-{csd_heavy[jc][0]}-{csd_heavy[kc][0]}"
                )
                angle_rows.append({
                    "refcode": refcode,
                    "smiles_id": rec["smiles_id"],
                    "atom_i_idx": ic,
                    "atom_j_idx": jc,
                    "atom_k_idx": kc,
                    "triple_sym": triple_label,
                    "j_type": csd_types[jc],
                    "ik_pair_type": pair_a,
                    "theta_csd": round(ang_csd, 3),
                    "theta_delfin": round(ang_del, 3),
                    "delta": round(delta_a, 3),
                    "abs_delta": round(abs(delta_a), 3),
                })
    rec["n_angles_compared"] = len(angle_rows)
    rec["status"] = "OK"

    # Visualization overlay (only when match is reasonable).
    thr = _diff_t("visualization_rmsd_threshold")
    if (
        overlay_dir is not None
        and isinstance(rec["rmsd_heavy"], (int, float))
        and rec["rmsd_heavy"] <= thr
    ):
        try:
            overlay_dir.mkdir(exist_ok=True, parents=True)
            out = overlay_dir / f"{refcode}_overlay.xyz"
            with open(out, "w") as f:
                # Frame 1: CSD heavy
                n1 = len(csd_heavy)
                f.write(f"{n1}\n")
                f.write(
                    f"frame=CSD refcode={refcode} smiles={rec['smiles_id']} "
                    f"rmsd={rec['rmsd_heavy']:.3f}\n"
                )
                for s, p in csd_heavy:
                    f.write(
                        f"{s:>2s} {p[0]:>12.6f} {p[1]:>12.6f} {p[2]:>12.6f}\n"
                    )
                # Frame 2: DELFIN best heavy (rotated into CSD frame)
                n2 = len(delfin_rotated)
                f.write(f"{n2}\n")
                f.write(
                    f"frame=DELFIN refcode={refcode} isomer={best_idx} "
                    f"label={best_label}\n"
                )
                for s, p in delfin_rotated:
                    f.write(
                        f"{s:>2s} {p[0]:>12.6f} {p[1]:>12.6f} {p[2]:>12.6f}\n"
                    )
        except Exception as exc:  # noqa: BLE001
            sys.stderr.write(f"[overlay] {refcode}: {exc}\n")

    if verbose:
        sys.stderr.write(
            f"  {refcode:8s}  rmsd={rec['rmsd_heavy']}  "
            f"bonds={rec['n_bonds_compared']}  "
            f"angles={rec['n_angles_compared']}  "
            f"status={rec['status']}\n"
        )

    return {"rec": rec, "bonds": bond_rows, "angles": angle_rows}


# ---------------------------------------------------------------------------
# Aggregation + reporting
# ---------------------------------------------------------------------------

def _aggregate_by_pair_type(
    rows: List[Dict], delta_key: str = "delta"
) -> List[Dict]:
    """Group rows by 'pair_type' (or 'ik_pair_type' for angles)."""
    pair_key = "pair_type" if "pair_type" in (rows[0] if rows else {}) else "ik_pair_type"
    by_pair: Dict[str, List[Dict]] = defaultdict(list)
    for r in rows:
        by_pair[r[pair_key]].append(r)
    out: List[Dict] = []
    for pair, lst in by_pair.items():
        deltas = [float(r[delta_key]) for r in lst]
        d_csd = [float(r[delta_key.replace("delta", "d_csd")
                  if delta_key == "delta" and pair_key == "pair_type"
                  else "theta_csd"]) for r in lst]
        d_del = [float(r[delta_key.replace("delta", "d_delfin")
                  if delta_key == "delta" and pair_key == "pair_type"
                  else "theta_delfin"]) for r in lst]
        n = len(deltas)
        mean_d = sum(deltas) / n
        std_d = (sum((x - mean_d) ** 2 for x in deltas) / n) ** 0.5 if n > 0 else 0.0
        out.append({
            "pair_type": pair,
            "n_pairs": n,
            "mean_csd": sum(d_csd) / n,
            "mean_delfin": sum(d_del) / n,
            "mean_delta": mean_d,
            "median_delta": median(deltas),
            "std_delta": std_d,
            "n_refcodes": len({r["refcode"] for r in lst}),
        })
    out.sort(key=lambda x: -abs(x["mean_delta"]))
    return out


def _quality_buckets_bonds(rows: List[Dict]) -> Tuple[float, float, float]:
    if not rows:
        return 0.0, 0.0, 0.0
    g_thr = _diff_t("bond_good_max_abs_delta")
    m_thr = _diff_t("bond_medium_max_abs_delta")
    n = len(rows)
    n_g = sum(1 for r in rows if abs(float(r["delta"])) <= g_thr)
    n_m = sum(1 for r in rows if g_thr < abs(float(r["delta"])) <= m_thr)
    n_b = n - n_g - n_m
    return 100 * n_g / n, 100 * n_m / n, 100 * n_b / n


def _quality_buckets_angles(rows: List[Dict]) -> Tuple[float, float, float]:
    if not rows:
        return 0.0, 0.0, 0.0
    g_thr = _diff_t("angle_good_max_abs_delta")
    m_thr = _diff_t("angle_medium_max_abs_delta")
    n = len(rows)
    n_g = sum(1 for r in rows if abs(float(r["delta"])) <= g_thr)
    n_m = sum(1 for r in rows if g_thr < abs(float(r["delta"])) <= m_thr)
    n_b = n - n_g - n_m
    return 100 * n_g / n, 100 * n_m / n, 100 * n_b / n


def _per_refcode_highlights(rows: List[Dict], n_top: int = 5) -> List[Dict]:
    """Worst |delta| per refcode."""
    by_rc: Dict[str, List[Dict]] = defaultdict(list)
    for r in rows:
        by_rc[r["refcode"]].append(r)
    out = []
    for rc, lst in by_rc.items():
        lst_sorted = sorted(lst, key=lambda r: -abs(float(r["delta"])))
        out.append({
            "refcode": rc,
            "smiles_id": lst_sorted[0]["smiles_id"] if lst_sorted else "",
            "n_total": len(lst),
            "worst": lst_sorted[:n_top],
        })
    out.sort(key=lambda r: -abs(float(r["worst"][0]["delta"])) if r["worst"] else 0.0)
    return out


def _format_md(
    commit_label: str,
    records: List[Dict],
    bond_rows: List[Dict],
    angle_rows: List[Dict],
    overlay_dir: Optional[Path],
) -> str:
    lines: List[str] = []
    lines.append(f"# CSD vs DELFIN — Per-Atom-Pair-Type Δ Aggregate ({commit_label})\n")
    lines.append("Methodology: per-bond + per-angle Δ vs CCDC reference, atom-typing")
    lines.append("via L1-L5 (atom_type_classifier).  Geometry-only.\n")

    # Top-level counts.
    n_rc_ok = sum(1 for r in records if r["status"] == "OK")
    n_bonds = len(bond_rows)
    n_angles = len(angle_rows)
    g_b, m_b, b_b = _quality_buckets_bonds(bond_rows)
    g_a, m_a, b_a = _quality_buckets_angles(angle_rows)
    lines.append("## Aggregate quality\n")
    lines.append(f"- refcodes processed (OK): **{n_rc_ok} / {len(records)}**")
    lines.append(f"- bonds compared: **{n_bonds}**")
    lines.append(f"- angles compared: **{n_angles}**\n")
    bg_thr = _diff_t("bond_good_max_abs_delta")
    bm_thr = _diff_t("bond_medium_max_abs_delta")
    ag_thr = _diff_t("angle_good_max_abs_delta")
    am_thr = _diff_t("angle_medium_max_abs_delta")
    lines.append("**Bond Δ quality buckets**")
    lines.append(
        f"- good   |Δ| ≤ {bg_thr:.2f} Å : "
        f"**{g_b:.1f}%**"
    )
    lines.append(
        f"- medium {bg_thr:.2f} < |Δ| ≤ "
        f"{bm_thr:.2f} Å : **{m_b:.1f}%**"
    )
    lines.append(
        f"- bad    |Δ| > {bm_thr:.2f} Å : "
        f"**{b_b:.1f}%**\n"
    )
    lines.append("**Angle Δ quality buckets**")
    lines.append(
        f"- good   |Δ| ≤ {ag_thr:.1f}° : "
        f"**{g_a:.1f}%**"
    )
    lines.append(
        f"- medium {ag_thr:.1f} < |Δ| ≤ "
        f"{am_thr:.1f}° : **{m_a:.1f}%**"
    )
    lines.append(
        f"- bad    |Δ| > {am_thr:.1f}° : "
        f"**{b_a:.1f}%**\n"
    )

    # Top systemic biases (bonds).
    lines.append("## Top systemic bond biases (sorted by |mean_delta|)\n")
    lines.append(
        "| pair_type | n_pairs | n_refcodes | mean_d_csd | mean_d_delfin | "
        "mean_delta | std | flag |"
    )
    lines.append("|---|---:|---:|---:|---:|---:|---:|---|")
    agg_bonds = _aggregate_by_pair_type(bond_rows, delta_key="delta")
    n_min = _diff_t("systemic_bias_min_n_samples")
    sigma_thr = _diff_t("systemic_bias_significance_sigma")
    n_emitted = 0
    for entry in agg_bonds:
        if entry["n_pairs"] < n_min:
            continue
        flag = ""
        if abs(entry["mean_delta"]) > sigma_thr * (entry["std_delta"] or 1e-6):
            flag = "**systemic**"
        lines.append(
            f"| `{entry['pair_type']}` | {entry['n_pairs']} | "
            f"{entry['n_refcodes']} | {entry['mean_csd']:.3f} | "
            f"{entry['mean_delfin']:.3f} | {entry['mean_delta']:+.3f} | "
            f"{entry['std_delta']:.3f} | {flag} |"
        )
        n_emitted += 1
        if n_emitted >= 20:
            break
    if n_emitted == 0:
        lines.append(f"| (none with n ≥ {n_min}) | | | | | | | |")
    lines.append("")

    # Top systemic biases (angles).
    lines.append("## Top systemic angle biases (sorted by |mean_delta|)\n")
    lines.append(
        "| ik_pair_type | n_angles | n_refcodes | mean_θ_csd | mean_θ_delfin | "
        "mean_delta | std | flag |"
    )
    lines.append("|---|---:|---:|---:|---:|---:|---:|---|")
    agg_angles = _aggregate_by_pair_type(angle_rows, delta_key="delta")
    n_emitted = 0
    for entry in agg_angles:
        if entry["n_pairs"] < n_min:
            continue
        flag = ""
        if abs(entry["mean_delta"]) > sigma_thr * (entry["std_delta"] or 1e-6):
            flag = "**systemic**"
        lines.append(
            f"| `{entry['pair_type']}` | {entry['n_pairs']} | "
            f"{entry['n_refcodes']} | {entry['mean_csd']:.2f} | "
            f"{entry['mean_delfin']:.2f} | {entry['mean_delta']:+.2f} | "
            f"{entry['std_delta']:.2f} | {flag} |"
        )
        n_emitted += 1
        if n_emitted >= 20:
            break
    if n_emitted == 0:
        lines.append(f"| (none with n ≥ {n_min}) | | | | | | | |")
    lines.append("")

    # Per-refcode highlights.
    lines.append("## Per-Refcode Highlights\n")
    bond_hl = _per_refcode_highlights(bond_rows, n_top=3)
    angle_hl_by_rc = {h["refcode"]: h for h in _per_refcode_highlights(angle_rows, n_top=2)}
    for h in bond_hl[:15]:
        rc = h["refcode"]
        rec_entry = next((r for r in records if r["refcode"] == rc), None)
        rmsd_str = (
            f"{rec_entry['rmsd_heavy']:.3f}"
            if rec_entry and isinstance(rec_entry["rmsd_heavy"], (int, float))
            else "—"
        )
        lines.append(f"### {rc} ({h['smiles_id']}, RMSD {rmsd_str} Å)")
        lines.append(f"- bonds compared: {h['n_total']}")
        for w in h["worst"][:3]:
            lines.append(
                f"  - worst bond {w['atom_a_sym']}({w['atom_a_idx']})-"
                f"{w['atom_b_sym']}({w['atom_b_idx']}): "
                f"d_csd={w['d_csd']:.3f} d_delfin={w['d_delfin']:.3f} "
                f"Δ={float(w['delta']):+.3f} Å  ({w['pair_type']})"
            )
        ah = angle_hl_by_rc.get(rc)
        if ah and ah["worst"]:
            for w in ah["worst"][:2]:
                lines.append(
                    f"  - worst angle {w['triple_sym']} "
                    f"({w['atom_i_idx']}-{w['atom_j_idx']}-{w['atom_k_idx']}): "
                    f"θ_csd={w['theta_csd']:.1f}° θ_delfin={w['theta_delfin']:.1f}° "
                    f"Δ={float(w['delta']):+.1f}°"
                )
        lines.append("")

    # Visualization data.
    if overlay_dir is not None:
        thr = _diff_t("visualization_rmsd_threshold")
        overlays = sorted(overlay_dir.glob("*_overlay.xyz")) if overlay_dir.exists() else []
        lines.append("## Visualization overlays\n")
        lines.append(
            f"Side-by-side 2-frame XYZ files written for refcodes with "
            f"RMSD ≤ {thr:.2f} Å (frame 1 = CSD heavy, frame 2 = DELFIN "
            f"best-isomer heavy, Kabsch-aligned to CSD)."
        )
        lines.append(f"- directory: `{overlay_dir}`")
        lines.append(f"- files emitted: **{len(overlays)}**")
        for p in overlays[:8]:
            lines.append(f"  - `{p.name}`")
        lines.append("")

    # Calibration thresholds documentation.
    lines.append("## Calibration thresholds\n")
    lines.append("```python")
    lines.append("DIFF_THRESHOLDS = {")
    for k, v in DIFF_THRESHOLDS.items():
        lines.append(f"    {k!r}: {v!r},")
    lines.append("}")
    lines.append("```")

    return "\n".join(lines) + "\n"


# ---------------------------------------------------------------------------
# CSV writers
# ---------------------------------------------------------------------------

_BOND_FIELDS = [
    "refcode", "smiles_id", "atom_a_idx", "atom_b_idx",
    "atom_a_sym", "atom_b_sym", "pair_type",
    "d_csd", "d_delfin", "delta", "abs_delta", "direction",
]
_ANGLE_FIELDS = [
    "refcode", "smiles_id", "atom_i_idx", "atom_j_idx", "atom_k_idx",
    "triple_sym", "j_type", "ik_pair_type",
    "theta_csd", "theta_delfin", "delta", "abs_delta",
]


def _write_csv(path: Path, fields: List[str], rows: List[Dict], header_lines: List[str]) -> None:
    path.parent.mkdir(exist_ok=True, parents=True)
    with open(path, "w", newline="") as f:
        for hl in header_lines:
            f.write(f"# {hl}\n")
        writer = csv.DictWriter(f, fieldnames=fields)
        writer.writeheader()
        for r in rows:
            writer.writerow({k: r.get(k, "") for k in fields})


# ---------------------------------------------------------------------------
# CLI
# ---------------------------------------------------------------------------

def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument(
        "--csd-dir", required=True,
        help="Directory of CSD reference XYZs: <refcode>.xyz",
    )
    ap.add_argument(
        "--delfin-archive", required=True,
        help="Directory of DELFIN multi-frame XYZ archive",
    )
    ap.add_argument(
        "--output", default=None,
        help="CSV destination (default: results/per_commit/<commit>/csd_vs_delfin_diff.csv)",
    )
    ap.add_argument(
        "--timeout", type=float, default=60.0,
        help="Per-refcode best-isomer search budget (s).  Default 60.",
    )
    ap.add_argument("--verbose", action="store_true")
    args = ap.parse_args()

    csd_dir = Path(args.csd_dir).resolve()
    delfin_archive = Path(args.delfin_archive).resolve()
    if not csd_dir.is_dir():
        print(f"FATAL: --csd-dir {csd_dir} not a directory", file=sys.stderr)
        return 2
    if not delfin_archive.is_dir():
        print(f"FATAL: --delfin-archive {delfin_archive} not a directory", file=sys.stderr)
        return 2

    commit_label = delfin_archive.name
    if args.output is None:
        out_dir = (
            Path(__file__).resolve().parent.parent / "results"
            / "per_commit" / commit_label
        )
        out_dir.mkdir(exist_ok=True, parents=True)
        out_path = out_dir / "csd_vs_delfin_diff.csv"
    else:
        out_path = Path(args.output).resolve()
        out_path.parent.mkdir(exist_ok=True, parents=True)

    stem = out_path.with_suffix("")
    angles_path = stem.parent / (stem.name + "_angles.csv")
    md_path = stem.parent / (stem.name + ".md")
    overlay_dir = stem.parent / (stem.name + "_overlay")

    refcodes = sorted(p.stem for p in csd_dir.glob("*.xyz"))
    print(
        f"[csd-vs-delfin-diff] commit={commit_label}  refcodes={len(refcodes)}",
        file=sys.stderr,
    )

    records: List[Dict] = []
    bond_rows: List[Dict] = []
    angle_rows: List[Dict] = []
    for rc in refcodes:
        result = process_refcode(
            rc, csd_dir, delfin_archive,
            overlay_dir=overlay_dir,
            timeout_s=args.timeout,
            verbose=args.verbose,
        )
        records.append(result["rec"])
        bond_rows.extend(result["bonds"])
        angle_rows.extend(result["angles"])
        if not args.verbose:
            sys.stderr.write(
                f"  {rc:8s}  status={result['rec']['status']:14s}  "
                f"bonds={result['rec']['n_bonds_compared']}  "
                f"angles={result['rec']['n_angles_compared']}\n"
            )

    # Aggregate stats for header lines.
    g_b, m_b, b_b = _quality_buckets_bonds(bond_rows)
    g_a, m_a, b_a = _quality_buckets_angles(angle_rows)
    n_ok = sum(1 for r in records if r["status"] == "OK")

    bond_header = [
        f"find_csd_vs_delfin_diff  commit={commit_label}",
        f"refcodes_ok={n_ok}/{len(records)}  n_bonds={len(bond_rows)}  "
        f"n_angles={len(angle_rows)}",
        f"bond_quality good={g_b:.1f}%  medium={m_b:.1f}%  bad={b_b:.1f}%  "
        f"(thresholds: good ≤ {_diff_t('bond_good_max_abs_delta'):.2f} Å, "
        f"medium ≤ {_diff_t('bond_medium_max_abs_delta'):.2f} Å)",
        f"angle_quality good={g_a:.1f}%  medium={m_a:.1f}%  bad={b_a:.1f}%  "
        f"(thresholds: good ≤ {_diff_t('angle_good_max_abs_delta'):.1f}°, "
        f"medium ≤ {_diff_t('angle_medium_max_abs_delta'):.1f}°)",
    ]

    _write_csv(out_path, _BOND_FIELDS, bond_rows, bond_header)
    _write_csv(angles_path, _ANGLE_FIELDS, angle_rows, bond_header)

    md = _format_md(commit_label, records, bond_rows, angle_rows, overlay_dir)
    md_path.write_text(md)

    print(f"[csd-vs-delfin-diff] wrote {out_path}")
    print(f"[csd-vs-delfin-diff] wrote {angles_path}")
    print(f"[csd-vs-delfin-diff] wrote {md_path}")
    print(
        f"[csd-vs-delfin-diff] bond Δ : good={g_b:.1f}%  "
        f"medium={m_b:.1f}%  bad={b_b:.1f}%"
    )
    print(
        f"[csd-vs-delfin-diff] angle Δ: good={g_a:.1f}%  "
        f"medium={m_a:.1f}%  bad={b_a:.1f}%"
    )
    return 0


if __name__ == "__main__":
    sys.exit(main())
