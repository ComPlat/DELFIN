#!/usr/bin/env python3
"""csd_rmsd_best_isomer.py — best-isomer Kabsch-RMSD vs CSD references.

Goal:
    Per CSD refcode: find the DELFIN isomer/conformer with
    minimum Kabsch-RMSD vs the CSD reference.  The minimum-RMSD = quality
    score for that refcode.  Validates the user-formulated thesis that
    "if DELFIN's pool is truly complete (all coordination isomers + most
    important conformers) then ONE of them must be very close to CCDC".

Algorithm:
    1.  Parse CSD reference XYZ (single frame, OpenBabel-converted from
        mol2).  CSD often contains multiple molecules / counter-ions /
        solvent.
    2.  Parse DELFIN multi-frame XYZ (1 - 50 frames).
    3.  Reduce CSD to "metal-anchored fragment":  connected-component
        around the metal (covalent-radius graph) — drops counter-ions
        and isolated solvents.  If multiple metals, pick the fragment
        whose heavy-atom element multiset best matches DELFIN.
    4.  Heavy-atom only matching (drop H — X-ray hydrogen positions are
        unreliable / often missing).
    5.  Element-aware Hungarian assignment + Kabsch alignment, iterated
        3 - 5 times until convergence.  When the element multisets still
        don't match exactly (e.g. a crystal with 40 C where DELFIN has 34 C),
        we keep only the K closest atoms of each element on the larger
        side (the optimal subset assignment is exactly what the Hungarian
        rectangular assignment gives us).

Input:
    --csd-dir         CSD reference XYZs:  <refcode>.xyz, single frame
    --delfin-archive  DELFIN multi-frame archive: directory with files
                      whose stem contains the refcode anywhere.
    --output          CSV destination.  Optional.

Output:
    Markdown summary (stdout + CSV header), then CSV rows:
      refcode, smiles_id, n_csd_atoms, n_csd_frag_atoms, n_delfin_frames,
      best_isomer_idx, best_label, n_atoms_matched, rmsd_heavy,
      rmsd_after_subset, n_iter, status

Read-only on inputs.  Writes only the CSV file.
"""
from __future__ import annotations

import argparse
import csv
import os
import re
import sys
import time
from collections import Counter, defaultdict
from pathlib import Path
from typing import Dict, List, Optional, Sequence, Tuple

import numpy as np

try:
    from scipy.optimize import linear_sum_assignment
    _HAVE_SCIPY = True
except ImportError:
    _HAVE_SCIPY = False


# ------------------------------------------------------------------ #
# Constants
# ------------------------------------------------------------------ #

# Covalent radii (Cordero 2008, in A) — used for fragment detection.
COV_R = {
    "H": 0.31, "B": 0.84, "C": 0.76, "N": 0.71, "O": 0.66, "F": 0.57,
    "Si": 1.11, "P": 1.07, "S": 1.05, "Cl": 1.02, "As": 1.19, "Br": 1.20,
    "I": 1.39, "Se": 1.20,
    # Transition + main-group metals
    "Sc": 1.70, "Ti": 1.60, "V": 1.53, "Cr": 1.39, "Mn": 1.39, "Fe": 1.52,
    "Co": 1.50, "Ni": 1.24, "Cu": 1.32, "Zn": 1.22, "Y": 1.90, "Zr": 1.75,
    "Nb": 1.64, "Mo": 1.54, "Tc": 1.47, "Ru": 1.46, "Rh": 1.42, "Pd": 1.39,
    "Ag": 1.45, "Cd": 1.44, "Hf": 1.75, "Ta": 1.70, "W": 1.62, "Re": 1.51,
    "Os": 1.44, "Ir": 1.41, "Pt": 1.36, "Au": 1.36, "Hg": 1.32,
    "Mg": 1.41, "Ca": 1.76, "Sr": 1.95, "Ba": 2.15, "Al": 1.21, "Ga": 1.22,
    "In": 1.42, "Tl": 1.45, "Sn": 1.39, "Pb": 1.46, "Bi": 1.48, "Sb": 1.39,
    "La": 2.07, "Li": 1.28, "Na": 1.66, "K": 2.03, "Rb": 2.20, "Cs": 2.44,
}

# Symbols treated as metals for fragment anchoring.
METALS = {
    "Sc", "Ti", "V", "Cr", "Mn", "Fe", "Co", "Ni", "Cu", "Zn",
    "Y", "Zr", "Nb", "Mo", "Tc", "Ru", "Rh", "Pd", "Ag", "Cd",
    "Hf", "Ta", "W", "Re", "Os", "Ir", "Pt", "Au", "Hg",
    "La", "Mg", "Ca", "Sr", "Ba", "Al", "Ga", "In", "Tl",
    "Sn", "Pb", "Bi", "Sb",
}


# ------------------------------------------------------------------ #
# I/O helpers
# ------------------------------------------------------------------ #

_ATOM_RE = re.compile(
    r"^\s*([A-Z][a-z]?)\s+([\-+0-9.eE]+)\s+([\-+0-9.eE]+)\s+([\-+0-9.eE]+)"
)


def parse_xyz_single(path: Path) -> List[Tuple[str, np.ndarray]]:
    """Parse a single-frame XYZ file into [(symbol, np.array([x,y,z]))]."""
    lines = path.read_text().splitlines()
    if len(lines) < 3:
        return []
    try:
        n = int(lines[0].strip())
    except ValueError:
        return []
    out = []
    for line in lines[2 : 2 + n]:
        m = _ATOM_RE.match(line)
        if m:
            sym = m.group(1)
            # Strip CSD disorder marks if present, e.g. "C?"
            sym = sym.strip("?")
            out.append(
                (sym, np.array([float(m.group(2)), float(m.group(3)), float(m.group(4))]))
            )
    return out


def parse_xyz_multiframe(path: Path):
    """Yield (label, atoms) for each frame in a multi-frame XYZ."""
    with open(path) as f:
        lines = f.read().splitlines()
    i = 0
    while i < len(lines):
        try:
            n = int(lines[i].strip())
        except (IndexError, ValueError):
            break
        comment = lines[i + 1] if (i + 1) < len(lines) else ""
        atoms = []
        for line in lines[i + 2 : i + 2 + n]:
            m = _ATOM_RE.match(line)
            if m:
                atoms.append(
                    (m.group(1), np.array([float(m.group(2)), float(m.group(3)), float(m.group(4))]))
                )
        label = comment.split("label=", 1)[1].strip() if "label=" in comment else comment
        yield label, atoms
        i = i + 2 + n


def heavy_only(atoms: Sequence[Tuple[str, np.ndarray]]) -> List[Tuple[str, np.ndarray]]:
    return [(s, p) for s, p in atoms if s.upper() != "H"]


# ------------------------------------------------------------------ #
# Fragment extraction (metal-anchored)
# ------------------------------------------------------------------ #

def _connected_fragment(atoms, anchor_idx: int, tol: float = 1.30) -> List[int]:
    """Connected-component around `anchor_idx` using covalent-radius bonds.

    A bond exists between atoms i, j  iff
        ||p_i - p_j||  <  tol * (r_cov(i) + r_cov(j))

    Returns sorted indices of all reachable atoms.
    """
    n = len(atoms)
    visited = {anchor_idx}
    stack = [anchor_idx]
    while stack:
        cur = stack.pop()
        s_cur, p_cur = atoms[cur]
        rcur = COV_R.get(s_cur, 1.50)
        for j in range(n):
            if j in visited:
                continue
            s_j, p_j = atoms[j]
            rj = COV_R.get(s_j, 1.50)
            d = float(np.linalg.norm(p_cur - p_j))
            if d < (rcur + rj) * tol and d > 1e-3:
                visited.add(j)
                stack.append(j)
    return sorted(visited)


def extract_metal_fragment(
    csd_atoms: List[Tuple[str, np.ndarray]],
    target_elem_count: Counter,
) -> List[Tuple[str, np.ndarray]]:
    """Return the metal-anchored fragment whose heavy-atom element multiset
    is closest to `target_elem_count`.

    Closeness metric: total absolute element-count difference.
    Ties broken by larger-fragment first (more atoms to subset-match).

    If the CSD has no metals, return all atoms (defensive default).
    """
    metal_indices = [i for i, (s, _) in enumerate(csd_atoms) if s in METALS]
    if not metal_indices:
        return list(csd_atoms)

    # Try every distinct metal-anchored fragment.  Connected components
    # may be identical for multiple anchors; deduplicate by frozenset.
    seen = set()
    candidates = []
    for mi in metal_indices:
        frag = _connected_fragment(csd_atoms, mi)
        key = frozenset(frag)
        if key in seen:
            continue
        seen.add(key)
        atoms = [csd_atoms[i] for i in frag]
        heavy = heavy_only(atoms)
        elems = Counter(s for s, _ in heavy)
        # Total absolute element-count difference vs target.
        diff = 0
        for sym in set(elems) | set(target_elem_count):
            diff += abs(elems.get(sym, 0) - target_elem_count.get(sym, 0))
        candidates.append((diff, -len(atoms), atoms))

    if not candidates:
        return list(csd_atoms)
    candidates.sort(key=lambda x: (x[0], x[1]))  # smallest diff; ties → larger frag
    return candidates[0][2]


# ------------------------------------------------------------------ #
# Hungarian + Kabsch
# ------------------------------------------------------------------ #

def _kabsch_fit(P: np.ndarray, Q: np.ndarray) -> Tuple[np.ndarray, float]:
    """Compute optimal rotation R that aligns P (rows) onto Q (rows).

    Both P, Q are centered.  Returns (R, rmsd).
    """
    if P.shape[0] < 3:
        return np.eye(3), float("inf")
    H = P.T @ Q
    U, S, Vt = np.linalg.svd(H)
    d = float(np.sign(np.linalg.det(Vt.T @ U.T)))
    R = Vt.T @ np.diag([1.0, 1.0, d]) @ U.T
    Pa = P @ R.T
    diff = Pa - Q
    rmsd = float(np.sqrt((diff * diff).sum() / P.shape[0]))
    return R, rmsd


def _assign_per_element(
    csd_pts_by_sym: dict,
    delfin_pts_by_sym: dict,
) -> Tuple[List[int], List[int], Counter]:
    """Per-element Hungarian assignment producing a paired list.

    csd_pts_by_sym, delfin_pts_by_sym:  dict[sym] -> np.ndarray (n_sym, 3)

    For each element, K = min(n_csd[sym], n_delfin[sym]) pairs are
    selected (Hungarian rectangular assignment minimizes cost).

    Returns (csd_idx_global, delfin_idx_global, matched_per_elem).
    csd_idx_global / delfin_idx_global enumerate atoms in order
    [sym1-atoms, sym2-atoms, ...].  Caller can use them directly to
    index per-symbol coordinate arrays.
    """
    csd_idx_out = []
    delfin_idx_out = []
    matched = Counter()
    csd_offset = 0
    delfin_offset = 0
    for sym in sorted(set(csd_pts_by_sym) & set(delfin_pts_by_sym)):
        C = csd_pts_by_sym[sym]
        D = delfin_pts_by_sym[sym]
        if C.shape[0] == 0 or D.shape[0] == 0:
            csd_offset += C.shape[0]
            delfin_offset += D.shape[0]
            continue
        cost = np.linalg.norm(C[:, None, :] - D[None, :, :], axis=-1)
        if _HAVE_SCIPY:
            r_idx, c_idx = linear_sum_assignment(cost)
        else:
            r_idx, c_idx = _greedy_assign(cost)
        for ri, ci in zip(r_idx, c_idx):
            csd_idx_out.append(csd_offset + int(ri))
            delfin_idx_out.append(delfin_offset + int(ci))
        matched[sym] = len(r_idx)
        csd_offset += C.shape[0]
        delfin_offset += D.shape[0]
    return csd_idx_out, delfin_idx_out, matched


def _greedy_assign(cost: np.ndarray):
    """Fallback greedy assignment when scipy unavailable."""
    n, m = cost.shape
    used = [False] * m
    r_idx = []
    c_idx = []
    for i in range(n):
        best = -1
        bd = float("inf")
        for j in range(m):
            if used[j]:
                continue
            if cost[i, j] < bd:
                bd = cost[i, j]
                best = j
        if best >= 0:
            used[best] = True
            r_idx.append(i)
            c_idx.append(best)
    return np.array(r_idx), np.array(c_idx)


def _seed_rotations() -> List[np.ndarray]:
    """Return a small set of seed rotation matrices spanning SO(3).

    Multi-start Hungarian-Kabsch ICP: with only a centroid initial
    alignment, the iteration can get stuck in a local minimum (mirror
    or near-mirror of the true alignment).  We seed from identity plus
    eight orientations covering 90 deg rotations + a 180 deg flip.
    """
    seeds = [np.eye(3)]
    # 90 deg rotations around X, Y, Z, plus 180 deg
    for axis in range(3):
        for angle in (np.pi / 2.0, np.pi, -np.pi / 2.0):
            v = np.zeros(3)
            v[axis] = 1.0
            c, s = np.cos(angle), np.sin(angle)
            K = np.array([[0, -v[2], v[1]],
                          [v[2], 0, -v[0]],
                          [-v[1], v[0], 0]])
            R = np.eye(3) + s * K + (1 - c) * (K @ K)
            seeds.append(R)
    return seeds


def _principal_axis_starts(csd_c: np.ndarray, delfin_c: np.ndarray) -> List[np.ndarray]:
    """Four start rotations that move with the molecules, not with the lab frame (WEDDELL2 K1b).

    The fixed seeds of `_seed_rotations` sit in the LAB frame, so which of them reaches the best
    alignment depends on how the build happens to be oriented: a rigidly moved copy of a build can
    end in another local minimum than the same build in the crystal's frame.  These starts map the
    principal axes of the build (eigenvectors of the scatter matrix of the centred heavy atoms,
    largest eigenvalue first) onto those of the crystal.  Each axis gets a data-defined sign (sign
    of the third moment of the projections; kept as returned when that moment is ~0), and the four
    sign matrices S = diag(s1, s2, s3), (s1, s2) = (+,+), (+,-), (-,+), (-,-), s3 chosen for
    det = +1, give the proper rotations R = E_csd S E_delfin^T.  Rotating the build rotates these
    starts with it, so the alignment they lead to does not depend on the build's orientation
    (up to degenerate principal axes)."""
    def axes(X):
        _w, V = np.linalg.eigh(X.T @ X)
        V = V[:, ::-1].copy()
        for k in range(3):
            m3 = float(((X @ V[:, k]) ** 3).sum())
            if m3 < -1e-9:
                V[:, k] *= -1.0
        return V
    if csd_c.shape[0] < 3 or delfin_c.shape[0] < 3:
        return []
    Ec, Ed = axes(csd_c), axes(delfin_c)
    dd = float(np.sign(np.linalg.det(Ec) * np.linalg.det(Ed))) or 1.0
    out = []
    for s1, s2 in ((1.0, 1.0), (1.0, -1.0), (-1.0, 1.0), (-1.0, -1.0)):
        S = np.diag([s1, s2, s1 * s2 * dd])
        out.append(Ec @ S @ Ed.T)
    return out


def hungarian_kabsch_iter(
    csd_atoms: List[Tuple[str, np.ndarray]],
    delfin_atoms: List[Tuple[str, np.ndarray]],
    max_iter: int = 8,
    convergence_eps: float = 0.005,
    n_seeds: int = 10,
    return_transform: bool = False,
) -> Optional[dict]:
    """Iterative Hungarian + Kabsch alignment with multi-seed restarts.

    Both inputs are heavy-atom lists.  Atom counts may differ — we match
    only common atoms per element (Hungarian rectangular assignment).
    Multi-start: try `n_seeds` initial rotations to avoid local minima.

    Returns dict with keys:
      rmsd, n_matched, iters, matched_by_elem
    or None if matching is impossible (e.g. no common element).

    With ``return_transform=True`` the dict also carries the rigid motion of
    the best start (seed rotation composed with every ICP step):
      rotation     3x3 rotation R and translation t (3,) such that
      translation  ``delfin_xyz @ R.T + t`` lies on the CSD atoms.
    Best start = smallest final rmsd; on a tie the lower fixed seed index
    wins (strict ``<``), so the choice is deterministic.  The alignment
    itself is unchanged; the motion is only tracked alongside it.
    """
    if not csd_atoms or not delfin_atoms:
        return None

    # Group by element.
    csd_by = defaultdict(list)
    delfin_by = defaultdict(list)
    for s, p in csd_atoms:
        csd_by[s].append(p)
    for s, p in delfin_atoms:
        delfin_by[s].append(p)

    common_syms = set(csd_by) & set(delfin_by)
    if not common_syms:
        return None

    syms_sorted = sorted(common_syms)
    csd_pts_by_sym = {s: np.array(csd_by[s]) for s in syms_sorted}
    delfin_pts_by_sym = {s: np.array(delfin_by[s]) for s in syms_sorted}

    csd_full = np.vstack([csd_pts_by_sym[s] for s in syms_sorted])
    delfin_full = np.vstack([delfin_pts_by_sym[s] for s in syms_sorted])
    csd_centered_init = {
        s: csd_pts_by_sym[s] - csd_full.mean(axis=0) for s in syms_sorted
    }
    delfin_centered_init = {
        s: delfin_pts_by_sym[s] - delfin_full.mean(axis=0) for s in syms_sorted
    }

    seeds = _seed_rotations()[:n_seeds]
    # WEDDELL2_HKI_PRINCIPAL_STARTS=1 (WEDDELL2 K1b): four principal-axis starts come FIRST, then
    # the historical lab-frame seeds unchanged (a superset: the best rmsd can only stay or drop).
    # Default 0 = the historical seed list, byte-identical.
    if os.environ.get("WEDDELL2_HKI_PRINCIPAL_STARTS", "0").strip() == "1":
        seeds = _principal_axis_starts(np.vstack([csd_centered_init[s] for s in syms_sorted]),
                                       np.vstack([delfin_centered_init[s] for s in syms_sorted])) + seeds
    overall_best = None
    for seed_R in seeds:
        # Apply seed rotation to delfin (delfin is centered already).
        delfin_work = {s: delfin_centered_init[s] @ seed_R.T for s in syms_sorted}
        csd_centered = {s: csd_centered_init[s].copy() for s in syms_sorted}
        # Composite motion of this start on the centred frames: work = init @ M.T + v.
        M_acc = seed_R.copy()
        v_acc = np.zeros(3)

        prev_rmsd = float("inf")
        final_iter = 0
        final_matched = Counter()
        final_rmsd = float("inf")
        for it in range(1, max_iter + 1):
            final_iter = it
            csd_idx, del_idx, matched = _assign_per_element(csd_centered, delfin_work)
            final_matched = matched
            if not csd_idx:
                break

            csd_concat = np.vstack([csd_centered[s] for s in syms_sorted])
            del_concat = np.vstack([delfin_work[s] for s in syms_sorted])
            P = csd_concat[csd_idx]
            Q = del_concat[del_idx]

            P_cm = P.mean(axis=0)
            Q_cm = Q.mean(axis=0)
            Pc = P - P_cm
            Qc = Q - Q_cm
            R, rmsd = _kabsch_fit(Qc, Pc)
            final_rmsd = rmsd

            for s in syms_sorted:
                delfin_work[s] = (delfin_work[s] - Q_cm) @ R.T + P_cm
            if return_transform:
                M_acc = R @ M_acc
                v_acc = (v_acc - Q_cm) @ R.T + P_cm

            if abs(prev_rmsd - rmsd) < convergence_eps:
                break
            prev_rmsd = rmsd

        if final_matched and (overall_best is None or final_rmsd < overall_best["rmsd"]):
            overall_best = {
                "rmsd": final_rmsd,
                "n_matched": sum(final_matched.values()),
                "iters": final_iter,
                "matched_by_elem": dict(final_matched),
            }
            if return_transform:
                # global frame: delfin_xyz @ M.T + t with t = v + csd_mean - delfin_mean @ M.T
                overall_best["rotation"] = M_acc.copy()
                overall_best["translation"] = (v_acc + csd_full.mean(axis=0)
                                               - delfin_full.mean(axis=0) @ M_acc.T)

    return overall_best


# ------------------------------------------------------------------ #
# Filename matching
# ------------------------------------------------------------------ #

# CCDC refcodes are usually 6-letter ALL-CAPS tokens at the start, with an
# optional trailing digit (six upper-case letters plus up to two digits).  We restrict to
# 6-letter alpha tokens for safety.
_REFCODE_RE = re.compile(r"\b([A-Z]{6}\d?)\b")


def find_delfin_file(refcode: str, archive_dir: Path) -> Optional[Path]:
    """Locate a DELFIN file whose stem contains the refcode token."""
    pattern = refcode.upper()
    for p in sorted(archive_dir.glob("*.xyz")):
        if pattern in p.stem.upper():
            return p
    return None


def smiles_id_from_path(path: Path) -> str:
    return path.stem


# ------------------------------------------------------------------ #
# Per-refcode driver
# ------------------------------------------------------------------ #

def process_refcode(
    refcode: str,
    csd_dir: Path,
    delfin_archive: Path,
    timeout_s: float = 30.0,
    verbose: bool = False,
) -> dict:
    """Process one refcode.  Returns a record dict (always; populates fields
    with placeholders if matching fails)."""
    rec = {
        "refcode": refcode,
        "smiles_id": "",
        "n_csd_atoms": 0,
        "n_csd_frag_atoms": 0,
        "n_delfin_frames": 0,
        "best_isomer_idx": -1,
        "best_label": "",
        "n_atoms_matched": 0,
        "rmsd_heavy": "",
        "n_iter": 0,
        "status": "init",
    }
    csd_path = csd_dir / f"{refcode}.xyz"
    if not csd_path.exists():
        rec["status"] = "MISSING_CSD"
        return rec
    csd_atoms = parse_xyz_single(csd_path)
    rec["n_csd_atoms"] = len(csd_atoms)
    if not csd_atoms:
        rec["status"] = "EMPTY_CSD"
        return rec

    delfin_path = find_delfin_file(refcode, delfin_archive)
    if delfin_path is None:
        rec["status"] = "NO_DELFIN_FILE"
        return rec
    rec["smiles_id"] = smiles_id_from_path(delfin_path)

    # Multi-frame parse.
    frames = list(parse_xyz_multiframe(delfin_path))
    rec["n_delfin_frames"] = len(frames)
    if not frames:
        rec["status"] = "EMPTY_DELFIN"
        return rec

    # Use frame 0 to choose CSD fragment that best matches DELFIN element multiset.
    delfin_frame0_heavy = heavy_only(frames[0][1])
    if not delfin_frame0_heavy:
        rec["status"] = "NO_HEAVY_ATOMS"
        return rec
    target_elems = Counter(s for s, _ in delfin_frame0_heavy)
    csd_frag = extract_metal_fragment(csd_atoms, target_elems)
    csd_heavy = heavy_only(csd_frag)
    rec["n_csd_frag_atoms"] = len(csd_heavy)
    if not csd_heavy:
        rec["status"] = "NO_CSD_HEAVY"
        return rec

    # Per-frame match.
    # ANTI best-of-ensemble masking (blindspot fix 2026-06-12): we keep the MIN
    # (Pillar-1 XRD recall = "the manifold contains the crystal") but ALSO record
    # the full per-frame RMSD distribution so one good frame can no longer hide a
    # broken ensemble.  We additionally track atom-match COVERAGE (Hungarian drops
    # unmatched/extra atoms; a low-coverage RMSD is not a real fit).
    t0 = time.time()
    best = None
    best_idx = -1
    best_label = ""
    frame_rmsds: List[float] = []
    n_csd_heavy = len(csd_heavy)
    for i, (label, fr_atoms) in enumerate(frames):
        if time.time() - t0 > timeout_s:
            rec["status"] = "TIMEOUT"
            break
        fr_heavy = heavy_only(fr_atoms)
        if not fr_heavy:
            continue
        result = hungarian_kabsch_iter(csd_heavy, fr_heavy)
        if result is None:
            continue
        frame_rmsds.append(result["rmsd"])
        if best is None or result["rmsd"] < best["rmsd"]:
            best = result
            best_idx = i
            best_label = label

    if best is None:
        if rec["status"] == "init":
            rec["status"] = "NO_MATCH"
        return rec

    rec["best_isomer_idx"] = best_idx
    rec["best_label"] = best_label
    rec["n_atoms_matched"] = best["n_matched"]
    rec["rmsd_heavy"] = round(best["rmsd"], 4)   # MIN over frames (recall)
    rec["n_iter"] = best["iters"]
    # Per-refcode distribution over all comparable frames (anti-masking).
    # The per-isomer RMSD DISTRIBUTION (median / p95 / max / n) — one good isomer
    # (the min) can no longer hide a broken ensemble member.  Mirrors the honest-
    # distribution fix already applied to csd_vs_delfin_v2 / crystal_validate.
    if frame_rmsds:
        fr = sorted(frame_rmsds)
        rec["n_frames_compared"] = len(fr)
        rec["rmsd_heavy_worst"] = round(fr[-1], 4)          # = max over isomers
        rec["rmsd_heavy_max"] = round(fr[-1], 4)            # explicit alias
        rec["rmsd_heavy_median"] = round(float(np.median(fr)), 4)
        rec["rmsd_heavy_p95"] = round(float(np.percentile(fr, 95)), 4)
        rec["rmsd_heavy_mean"] = round(float(np.mean(fr)), 4)
        rec["n_frames_below_0p5A"] = sum(1 for x in fr if x < 0.5)
    # Atom-match coverage of the BEST frame vs the CSD heavy count: a min RMSD
    # over a small matched subset (dropped/extra atoms) is not a real fit.
    if n_csd_heavy:
        cov = best["n_matched"] / n_csd_heavy
        rec["n_csd_heavy"] = n_csd_heavy
        rec["match_coverage"] = round(cov, 4)
        rec["n_atoms_unmatched"] = max(0, n_csd_heavy - best["n_matched"])
        # Coverage-penalized RMSD: inflate by the missing-atom fraction so a
        # high-RMSD-but-low-coverage "good" min cannot hide. (>=1 means the fit
        # only covered part of the crystal.)
        rec["rmsd_coverage_penalized"] = (round(best["rmsd"] / cov, 4)
                                          if cov > 1e-9 else None)
    rec["status"] = "OK"
    if verbose:
        sys.stderr.write(
            f"  {refcode:8s}  rmsd={rec['rmsd_heavy']:.4f}  "
            f"worst={rec.get('rmsd_heavy_worst')}  "
            f"cov={rec.get('match_coverage')}  "
            f"frame={best_idx}  match={best['n_matched']}  iters={best['iters']}\n"
        )
    return rec


# ------------------------------------------------------------------ #
# Reporting
# ------------------------------------------------------------------ #

def write_csv_with_summary(records: List[dict], commit_label: str, out_path: Path):
    """Write CSV with markdown summary header (as `# `-prefixed lines).

    Anti best-of-ensemble masking (blindspot fix 2026-06-12): we report the
    distribution over the per-refcode BEST (min) RMSDs (Pillar-1 XRD recall) AND
    a second block over the per-refcode WORST-frame RMSDs + the median-of-
    per-refcode-medians, plus skipped/low-coverage tallies, so a pool that gets
    one frame right but the rest catastrophically wrong cannot look identical to
    a perfect pool.
    """
    ok = [r for r in records if r["status"] == "OK"
          and isinstance(r.get("rmsd_heavy"), (int, float))]
    rmsds = [r["rmsd_heavy"] for r in ok]               # per-refcode MIN (best)
    worst = [r.get("rmsd_heavy_worst") for r in ok
             if isinstance(r.get("rmsd_heavy_worst"), (int, float))]
    meds = [r.get("rmsd_heavy_median") for r in ok
            if isinstance(r.get("rmsd_heavy_median"), (int, float))]
    p95s = [r.get("rmsd_heavy_p95") for r in ok
            if isinstance(r.get("rmsd_heavy_p95"), (int, float))]
    n_total = len(records)
    n_ok = len(rmsds)
    # n_skipped = non-OK rows kept in the denominator as explicit non-matches.
    skip_breakdown: Dict[str, int] = {}
    for r in records:
        if r["status"] != "OK":
            skip_breakdown[r["status"]] = skip_breakdown.get(r["status"], 0) + 1
    n_skipped = n_total - n_ok
    # Low-coverage matches (best frame covered <90% of CSD heavy atoms).
    n_low_cov = sum(1 for r in ok
                    if isinstance(r.get("match_coverage"), (int, float))
                    and r["match_coverage"] < 0.90)

    def _pct(vals, thr):
        return (100.0 * sum(1 for x in vals if x < thr) / len(vals)) if vals else 0.0

    if rmsds:
        median_r = float(np.median(rmsds))
        mean_r = float(np.mean(rmsds))
        n_lt03 = sum(1 for r in rmsds if r < 0.30)
        n_lt05 = sum(1 for r in rmsds if r < 0.50)
        n_lt10 = sum(1 for r in rmsds if r < 1.00)
        pct_lt03 = 100.0 * n_lt03 / n_ok
        pct_lt05 = 100.0 * n_lt05 / n_ok
        pct_lt10 = 100.0 * n_lt10 / n_ok
    else:
        median_r = mean_r = float("nan")
        n_lt03 = n_lt05 = n_lt10 = 0
        pct_lt03 = pct_lt05 = pct_lt10 = 0.0

    # WORST-frame distribution (the anti-masking counterweight).
    worst_median = float(np.median(worst)) if worst else float("nan")
    worst_p95 = float(np.percentile(worst, 95)) if worst else float("nan")
    worst_max = float(np.max(worst)) if worst else float("nan")
    med_of_med = float(np.median(meds)) if meds else float("nan")
    med_p95 = float(np.percentile(meds, 95)) if meds else float("nan")
    p95_of_p95 = float(np.percentile(p95s, 95)) if p95s else float("nan")
    worst_pct_lt05 = _pct(worst, 0.50)

    # Aggregate per-isomer RMSD DISTRIBUTION keys (median / p95 / max / n),
    # mirroring csd_vs_delfin_v2's csd_rmsd_* schema, so a downstream consumer
    # can read the distribution directly without re-parsing the CSV.  These are
    # DERIVED statistics over already-computed heavy-atom RMSDs (no raw CCDC
    # coordinates) — the same license-OK aggregation applied in the HIGH pass.
    rmsd_dist = {
        "csd_rmsd_n_refcodes":        n_ok,
        "csd_rmsd_min_median":        round(median_r, 4) if rmsds else None,
        "csd_rmsd_min_mean":          round(mean_r, 4) if rmsds else None,
        # over per-refcode MEDIAN-isomer RMSDs
        "csd_rmsd_median_median":     round(med_of_med, 4) if meds else None,
        "csd_rmsd_median_p95":        round(med_p95, 4) if meds else None,
        # over per-refcode P95-isomer RMSDs
        "csd_rmsd_p95_p95":           round(p95_of_p95, 4) if p95s else None,
        # over per-refcode WORST(max)-isomer RMSDs
        "csd_rmsd_worst_median":      round(worst_median, 4) if worst else None,
        "csd_rmsd_worst_p95":         round(worst_p95, 4) if worst else None,
        "csd_rmsd_worst_max":         round(worst_max, 4) if worst else None,
    }

    # Stdout summary (markdown table) — BEST block + WORST block.
    print()
    print("| commit | n_refcodes | n_matched | n_skipped | n_low_cov | "
          "median_BEST | mean_BEST | <0.3A | <0.5A | <1.0A |")
    print("|---|---|---|---|---|---|---|---|---|---|")
    print(
        f"| {commit_label} | {n_total} | {n_ok} | {n_skipped} | {n_low_cov} | "
        f"{median_r:.3f} | {mean_r:.3f} | "
        f"{pct_lt03:.0f}% | {pct_lt05:.0f}% | {pct_lt10:.0f}% |"
    )
    print("| (anti-mask) | median-of-medians | worst-frame median | worst-frame p95 | "
          "worst-frame <0.5A |  |  |  |  |  |")
    print(
        f"| {commit_label} | {med_of_med:.3f} | {worst_median:.3f} | "
        f"{worst_p95:.3f} | {worst_pct_lt05:.0f}% |  |  |  |  |  |"
    )
    if skip_breakdown:
        print(f"  skip-breakdown: {dict(sorted(skip_breakdown.items()))}")
    print()

    # CSV with markdown summary as comment lines.
    fieldnames = [
        "refcode", "smiles_id", "n_csd_atoms", "n_csd_frag_atoms",
        "n_delfin_frames", "n_frames_compared", "best_isomer_idx", "best_label",
        "n_atoms_matched", "n_csd_heavy", "match_coverage", "n_atoms_unmatched",
        "rmsd_heavy", "rmsd_heavy_median", "rmsd_heavy_p95", "rmsd_heavy_worst",
        "rmsd_heavy_max", "rmsd_coverage_penalized", "n_frames_below_0p5A",
        "n_iter", "status",
    ]
    with open(out_path, "w", newline="") as f:
        f.write(f"# csd_rmsd_best_isomer  commit={commit_label}\n")
        f.write(f"# n_refcodes={n_total}  n_matched={n_ok}  n_skipped={n_skipped}  "
                f"n_low_coverage(<0.9)={n_low_cov}\n")
        f.write(f"# BEST(min): median_rmsd={median_r:.4f}  mean_rmsd={mean_r:.4f}  "
                f"<0.3A={n_lt03}({pct_lt03:.0f}%)  <0.5A={n_lt05}({pct_lt05:.0f}%)  "
                f"<1.0A={n_lt10}({pct_lt10:.0f}%)\n")
        f.write(f"# ANTI-MASK: median_of_medians={med_of_med:.4f}  "
                f"worst_frame_median={worst_median:.4f}  worst_frame_p95={worst_p95:.4f}  "
                f"worst_frame_<0.5A={worst_pct_lt05:.0f}%\n")
        f.write(f"# DIST(per-isomer): {dict((k, v) for k, v in rmsd_dist.items())}\n")
        f.write(f"# skip_breakdown={dict(sorted(skip_breakdown.items()))}\n")
        writer = csv.DictWriter(f, fieldnames=fieldnames)
        writer.writeheader()
        for r in records:
            row = {k: r.get(k, "") for k in fieldnames}
            writer.writerow(row)
    print(f"[csd-rmsd] wrote {out_path}")
    return rmsd_dist


# ------------------------------------------------------------------ #
# CLI
# ------------------------------------------------------------------ #

def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument(
        "--csd-dir", required=True,
        help="Directory of CSD reference XYZs: <refcode>.xyz",
    )
    ap.add_argument(
        "--delfin-archive", required=True,
        help="Directory of DELFIN multi-frame XYZs",
    )
    ap.add_argument(
        "--output", default=None,
        help="CSV destination (default: results/csd_rmsd_best_isomer_<commit>.csv)",
    )
    ap.add_argument(
        "--timeout", type=float, default=30.0,
        help="Per-refcode time budget (s).  Default 30.",
    )
    ap.add_argument("--verbose", action="store_true")
    ap.add_argument(
        "--skip-list", default=None,
        help="Path to text file with refcodes to skip (one per line). "
             "Default: results/pool_smiles_to_review_clean.txt if present.",
    )
    args = ap.parse_args()

    # Auto-load skip-list (atom-count mismatches whose CCDC-vs-DELFIN comparison
    # would be unfair).  Refcodes flagged as DELFIN_missing_heavy / extra_heavy.
    skip_set: set = set()
    skip_path = Path(args.skip_list) if args.skip_list else (
        Path(__file__).resolve().parent.parent
        / "results" / "pool_smiles_to_review_clean.txt"
    )
    if skip_path.is_file():
        skip_set = {ln.strip() for ln in skip_path.read_text().splitlines() if ln.strip()}
        if skip_set:
            print(f"[csd-rmsd] auto-skip {len(skip_set)} refcodes from {skip_path.name}: "
                  f"{sorted(skip_set)}", file=sys.stderr)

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
        out_dir = Path(__file__).resolve().parent.parent / "results"
        out_dir.mkdir(exist_ok=True, parents=True)
        out_path = out_dir / f"csd_rmsd_best_isomer_{commit_label}.csv"
    else:
        out_path = Path(args.output).resolve()
        out_path.parent.mkdir(exist_ok=True, parents=True)

    refcodes_all = sorted(p.stem for p in csd_dir.glob("*.xyz"))
    refcodes = [rc for rc in refcodes_all if rc not in skip_set]
    n_skipped = len(refcodes_all) - len(refcodes)
    print(f"[csd-rmsd] commit={commit_label}  refcodes={len(refcodes)}"
          f"{f' (+{n_skipped} skipped via skip-list)' if n_skipped else ''}",
          file=sys.stderr)
    records = []
    for rc in refcodes:
        rec = process_refcode(rc, csd_dir, delfin_archive,
                              timeout_s=args.timeout, verbose=args.verbose)
        records.append(rec)
        if not args.verbose:
            sys.stderr.write(
                f"  {rc:8s}  status={rec['status']:14s}  "
                f"rmsd={rec['rmsd_heavy']}  match={rec['n_atoms_matched']}\n"
            )

    write_csv_with_summary(records, commit_label, out_path)
    return 0


if __name__ == "__main__":
    sys.exit(main())
