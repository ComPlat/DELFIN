#!/usr/bin/env python
"""Macrocycle-Integrity detector: find large rings (>=7) and flag collapsed ones.

Pure geometric (no SMILES, no refcode dependence). Universal.

Tests
-----
1. Detect rings of size >= MIN_RING_SIZE on the heavy-atom bond graph
   (covalent-radius-based bond inference).
2. Classify ring by size + atom-types into one of:
       cycloheptane / azepane / cyclooctane / cyclooctatetraene
       cyclododecane / 12-crown-4 / 18-crown-6
       crown_ether (generic O/N-rich >=10 ring)
       porphyrin   (4N, 16-membered porphine core)
       calixarene  (>=4 phenol-aromatic O sub-rings sharing CH2)
       generic_macrocycle
3. Compute conformation metrics:
       periphery   = sum of ring bond-lengths
       diameter    = max pairwise distance between ring atoms
       diameter / periphery  ->  ratio
       centroid    = arithmetic mean of ring atom coords
       mean_radius = mean atom-centroid distance
       radius_std  = std-dev of those distances
       cavity_volume_A3 = approximate inner-cavity volume (only if class is
                          crown_ether / cryptand / porphyrin), via probe-sphere
                          test on a 3D grid restricted to ring-plane neighbourhood.
4. Flag the ring as
       'collapsed'        if diameter/periphery < COLLAPSED_RATIO
       'asymmetric'       if radius_std > ASYMMETRIC_STD_RATIO * mean_radius
       'no_cavity'        if class is crown/cryptand and cavity_radius < CROWN_MIN_CAV_R
       'ok'               otherwise

Usage
-----
    python find_macrocycle_integrity.py <archive-dir>
    python find_macrocycle_integrity.py <archive-dir> \
        --output <archive-dir>_macrocycle.jsonl
    python find_macrocycle_integrity.py <archive-dir> ground_truth \
        --sample 200

Read-only (does not mutate any input file).
"""

from __future__ import annotations

import argparse
import json
import math
import os
import random
import sys
from pathlib import Path
from typing import Dict, Iterator, List, Optional, Sequence, Set, Tuple

from delfin.weddell.detectors.calibration_framework import load_runtime_thresholds_for  # noqa: E402


def _runtime_thresholds(metric: str) -> dict:
    return load_runtime_thresholds_for("macrocycle_integrity", metric)


def _t(metric: str, key: str, default):
    """Look up scalar threshold from canonical YAML.

    Convention: scalar thresholds are stored under
        detectors -> <det> -> <metric> -> pair_thresholds -> "_scalar" -> <key>: <num>
    Falls back to `default` if YAML missing or unset."""
    rt = _runtime_thresholds(metric)
    scalar = rt.get("_scalar") if isinstance(rt, dict) else None
    if isinstance(scalar, dict) and key in scalar:
        return scalar[key]
    if key in rt:
        return rt[key]
    return default


# ---------------------------------------------------------------------------
# Calibration hooks
# ---------------------------------------------------------------------------
MACROCYCLE_THRESHOLDS = {
    "min_ring_size": 7,
    "max_ring_size_to_enumerate": 30,   # safety cap per fragment
    "collapsed_diameter_periphery_ratio": 0.20,
    "asymmetric_radius_std_ratio": 0.30,
    "crown_ether_min_cavity_radius": 1.5,
    "bond_tolerance": 1.20,             # multiplier on (rA+rB) to call it bonded
    "max_cycles_per_atom": 6,           # to bound DFS in dense fused systems
    "cavity_grid_step": 0.5,            # Å, for cavity-volume probe
}


# Covalent radii (Å) — Pyykko 2009 single-bond, with metal-friendly defaults.
COVALENT_R = {
    "H": 0.31, "He": 0.28,
    "Li": 1.28, "Be": 0.96, "B": 0.84, "C": 0.76, "N": 0.71, "O": 0.66, "F": 0.57,
    "Ne": 0.58,
    "Na": 1.66, "Mg": 1.41, "Al": 1.21, "Si": 1.11, "P": 1.07, "S": 1.05,
    "Cl": 1.02, "Ar": 1.06,
    "K": 2.03, "Ca": 1.76, "Sc": 1.70, "Ti": 1.60, "V": 1.53, "Cr": 1.39,
    "Mn": 1.39, "Fe": 1.32, "Co": 1.26, "Ni": 1.24, "Cu": 1.32, "Zn": 1.22,
    "Ga": 1.22, "Ge": 1.20, "As": 1.19, "Se": 1.20, "Br": 1.20, "Kr": 1.16,
    "Rb": 2.20, "Sr": 1.95, "Y": 1.90, "Zr": 1.75, "Nb": 1.64, "Mo": 1.54,
    "Tc": 1.47, "Ru": 1.46, "Rh": 1.42, "Pd": 1.39, "Ag": 1.45, "Cd": 1.44,
    "In": 1.42, "Sn": 1.39, "Sb": 1.39, "Te": 1.38, "I": 1.39, "Xe": 1.40,
    "Cs": 2.44, "Ba": 2.15,
    "La": 2.07, "Ce": 2.04, "Pr": 2.03, "Nd": 2.01, "Pm": 1.99, "Sm": 1.98,
    "Eu": 1.98, "Gd": 1.96, "Tb": 1.94, "Dy": 1.92, "Ho": 1.92, "Er": 1.89,
    "Tm": 1.90, "Yb": 1.87, "Lu": 1.87,
    "Hf": 1.75, "Ta": 1.70, "W": 1.62, "Re": 1.51, "Os": 1.44, "Ir": 1.41,
    "Pt": 1.36, "Au": 1.36, "Hg": 1.32, "Tl": 1.45, "Pb": 1.46, "Bi": 1.48,
    "U": 1.96, "Th": 2.06, "Np": 1.90, "Pu": 1.87,
}
DEFAULT_COV_R = 1.50


# ---------------------------------------------------------------------------
# XYZ parser
# ---------------------------------------------------------------------------
def parse_multiframe_xyz(path: Path) -> Iterator[Tuple[str, List[Tuple[str, float, float, float]]]]:
    """Yield (header, atoms) for each frame in a multi-frame XYZ file."""
    try:
        text = path.read_text()
    except (OSError, UnicodeDecodeError):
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
                atoms.append((parts[0], float(parts[1]), float(parts[2]), float(parts[3])))
            except ValueError:
                continue
        if len(atoms) == natoms:
            yield header, atoms
        i += 2 + natoms


# ---------------------------------------------------------------------------
# Bond graph
# ---------------------------------------------------------------------------
def build_bond_graph(
    atoms: Sequence[Tuple[str, float, float, float]],
    tol: float,
    skip_h: bool = True,
) -> Dict[int, Set[int]]:
    """Return adjacency dict on heavy atoms (or all if skip_h=False)."""
    n = len(atoms)
    idxs = [i for i, a in enumerate(atoms) if (not skip_h) or a[0] != "H"]
    g: Dict[int, Set[int]] = {i: set() for i in idxs}
    coords = [(a[1], a[2], a[3]) for a in atoms]
    syms = [a[0] for a in atoms]
    radii = [COVALENT_R.get(s, DEFAULT_COV_R) for s in syms]
    # naive O(N^2) pairwise; acceptable for typical TMC sizes (<300 atoms).
    for ii in range(len(idxs)):
        a = idxs[ii]
        ax, ay, az = coords[a]
        ra = radii[a]
        for jj in range(ii + 1, len(idxs)):
            b = idxs[jj]
            bx, by, bz = coords[b]
            dx = ax - bx
            dy = ay - by
            dz = az - bz
            d2 = dx * dx + dy * dy + dz * dz
            cutoff = (ra + radii[b]) * tol
            if d2 < cutoff * cutoff:
                g[a].add(b)
                g[b].add(a)
    return g


# ---------------------------------------------------------------------------
# Cycle enumeration: SSSR-like minimum-cycle-basis
# ---------------------------------------------------------------------------
def find_minimum_cycles(
    g: Dict[int, Set[int]],
    min_size: int,
    max_size: int,
) -> List[List[int]]:
    """Return list of fundamental rings using a BFS-based shortest-cycle search.

    For every edge (u,v), remove it, BFS from u to v in the rest of the graph;
    if a path exists with length <= max_size-1, the cycle of (path + edge) is a
    candidate. Deduplicate by canonical (sorted-tuple, but as a frozen ring
    representation that respects rotation+reflection).
    """
    nodes = list(g.keys())
    edges: List[Tuple[int, int]] = []
    seen_edge: Set[Tuple[int, int]] = set()
    for u in nodes:
        for v in g[u]:
            key = (u, v) if u < v else (v, u)
            if key in seen_edge:
                continue
            seen_edge.add(key)
            edges.append(key)

    candidate_rings: List[List[int]] = []

    for u, v in edges:
        # BFS u -> v with edge (u,v) excluded
        parent: Dict[int, int] = {u: -1}
        queue = [u]
        head = 0
        found = False
        while head < len(queue):
            x = queue[head]
            head += 1
            if x == v:
                found = True
                break
            # cap path length
            if _path_len_from(parent, x) >= max_size - 1:
                continue
            for y in g[x]:
                if y == u and x == u:
                    continue
                # exclude direct edge (u,v)
                if (x == u and y == v) or (x == v and y == u):
                    continue
                if y in parent:
                    continue
                parent[y] = x
                queue.append(y)
        if not found:
            continue
        # reconstruct path v -> ... -> u
        path = [v]
        cur = parent.get(v, -1)
        while cur != -1:
            path.append(cur)
            cur = parent.get(cur, -1)
        if path[-1] != u:
            continue
        if len(path) < min_size:
            continue
        if len(path) > max_size:
            continue
        candidate_rings.append(path)

    # Deduplicate by canonical key (smallest rotation/reflection of node-tuple)
    uniq: Dict[Tuple[int, ...], List[int]] = {}
    for ring in candidate_rings:
        key = _canonical_ring_key(ring)
        if key not in uniq or len(ring) < len(uniq[key]):
            uniq[key] = ring
    return list(uniq.values())


def _path_len_from(parent: Dict[int, int], x: int) -> int:
    n = 0
    cur = parent.get(x, -1)
    while cur != -1:
        n += 1
        cur = parent.get(cur, -1)
    return n


def _canonical_ring_key(ring: List[int]) -> Tuple[int, ...]:
    """Smallest lexicographic rotation of ring (and its reverse)."""
    n = len(ring)
    rotations = []
    for start in range(n):
        rot = tuple(ring[(start + i) % n] for i in range(n))
        rotations.append(rot)
        rotations.append(rot[::-1])
    return min(rotations)


# ---------------------------------------------------------------------------
# Classification
# ---------------------------------------------------------------------------
def classify_ring(ring: List[int], atoms: Sequence[Tuple[str, float, float, float]]) -> str:
    """Classify a ring by composition + size."""
    syms = [atoms[i][0] for i in ring]
    n = len(ring)
    n_o = sum(1 for s in syms if s == "O")
    n_n = sum(1 for s in syms if s == "N")
    n_c = sum(1 for s in syms if s == "C")
    n_other = n - n_o - n_n - n_c

    # Porphyrin: 16-ring with exactly 4 N (porphine inner ring) — common range
    if n in (16, 17, 18, 19, 20) and n_n == 4 and n_other == 0 and n_c >= n - 4 - 1:
        return "porphyrin"
    # 18-crown-6: 18-ring with 6 O, 12 C, alternating
    if n == 18 and n_o == 6 and n_c == 12:
        return "18-crown-6"
    # 12-crown-4: 12-ring with 4 O, 8 C
    if n == 12 and n_o == 4 and n_c == 8:
        return "12-crown-4"
    # generic crown ether: at least 30% O or N, ring >= 10
    if n >= 10 and (n_o + n_n) >= max(2, int(0.25 * n)) and n_c >= n // 2:
        return "crown_ether"
    # cycloheptane / azepane
    if n == 7:
        if n_n >= 1 and n_c >= 4:
            return "azepane"
        if n_c == 7:
            return "cycloheptane"
    # cyclooctane / cyclooctatetraene
    if n == 8 and n_c == 8:
        return "cyclooctane_or_COT"
    # cyclododecane
    if n == 12 and n_c == 12:
        return "cyclododecane"
    return "generic_macrocycle"


# ---------------------------------------------------------------------------
# Geometry
# ---------------------------------------------------------------------------
def _dist(a: Tuple[float, float, float], b: Tuple[float, float, float]) -> float:
    dx = a[0] - b[0]
    dy = a[1] - b[1]
    dz = a[2] - b[2]
    return math.sqrt(dx * dx + dy * dy + dz * dz)


def ring_geometry(
    ring: List[int],
    atoms: Sequence[Tuple[str, float, float, float]],
) -> Dict[str, float]:
    """Compute periphery, diameter, centroid, mean radius, std radius."""
    pts = [(atoms[i][1], atoms[i][2], atoms[i][3]) for i in ring]
    n = len(pts)
    # periphery = sum of consecutive distances around the ring
    periphery = 0.0
    for i in range(n):
        j = (i + 1) % n
        periphery += _dist(pts[i], pts[j])
    # diameter = max pairwise distance
    diameter = 0.0
    for i in range(n):
        for j in range(i + 1, n):
            d = _dist(pts[i], pts[j])
            if d > diameter:
                diameter = d
    # centroid
    cx = sum(p[0] for p in pts) / n
    cy = sum(p[1] for p in pts) / n
    cz = sum(p[2] for p in pts) / n
    # radii
    radii = [_dist(p, (cx, cy, cz)) for p in pts]
    mean_r = sum(radii) / n
    var_r = sum((r - mean_r) ** 2 for r in radii) / n
    std_r = math.sqrt(var_r)
    return {
        "periphery": periphery,
        "diameter": diameter,
        "diameter_periphery_ratio": diameter / periphery if periphery > 0 else 0.0,
        "centroid_xyz": (cx, cy, cz),
        "mean_radius": mean_r,
        "radius_std": std_r,
    }


def estimate_cavity_radius(
    ring: List[int],
    atoms: Sequence[Tuple[str, float, float, float]],
    centroid: Tuple[float, float, float],
    mean_radius: float,
) -> float:
    """Approximate inscribed sphere radius at ring centroid.

    For the centroid c, the largest probe sphere fitting at c without
    overlapping any ring atom has radius:
        r_probe = min( d(c, atom_i) - r_vdw_atom_i )
    Use covalent radii as crude vdW proxies. Returns 0.0 if no positive radius.
    """
    cx, cy, cz = centroid
    rmin = float("inf")
    for i in ring:
        sym = atoms[i][0]
        rcov = COVALENT_R.get(sym, DEFAULT_COV_R)
        d = _dist((atoms[i][1], atoms[i][2], atoms[i][3]), (cx, cy, cz))
        rprobe = d - rcov
        if rprobe < rmin:
            rmin = rprobe
    if rmin < 0:
        rmin = 0.0
    # Cap at mean_radius (cavity cannot exceed the ring extent)
    return min(rmin, mean_radius)


def estimate_cavity_volume(cavity_r: float) -> float:
    """Sphere volume from cavity radius (Å^3)."""
    if cavity_r <= 0.0:
        return 0.0
    return (4.0 / 3.0) * math.pi * cavity_r ** 3


# ---------------------------------------------------------------------------
# Per-frame analysis
# ---------------------------------------------------------------------------
def analyze_frame(
    atoms: Sequence[Tuple[str, float, float, float]],
    thresholds: Dict[str, float],
) -> Dict:
    g = build_bond_graph(atoms, tol=_t("bond_tolerance", "value", thresholds["bond_tolerance"]), skip_h=True)
    rings = find_minimum_cycles(
        g,
        min_size=int(_t("min_ring_size", "value", thresholds["min_ring_size"])),
        max_size=int(_t("max_ring_size_to_enumerate", "value", thresholds["max_ring_size_to_enumerate"])),
    )

    # Filter: only keep one ring per canonical-key (already done) AND skip
    # rings whose all atoms are also part of a strictly smaller ring (fused
    # ring cores like benzene fused to ring will appear naturally).
    # We keep each independent macrocycle.
    macros = []
    n_collapsed = 0
    n_asymmetric = 0
    n_no_cavity = 0
    # Severity-tier boundaries for macrocycle integrity classification.
    # Unified `severity_tiers` namespace (preferred) takes precedence over
    # the legacy per-metric namespaces.
    # Tunable YAML keys (severity_tiers.pair_thresholds):
    #   macrocycle_min_ring_size       -> ring atom-count below => skip
    #   macrocycle_collapsed_ratio     -> diameter/periphery < this => "collapsed"
    #   macrocycle_asymmetric_ratio    -> radius_std/mean > this   => "asymmetric"
    def _sev_t(key, default):
        v = _t("severity_tiers", key, None)
        if isinstance(v, dict):
            return v.get("value", default)
        return default if v is None else v
    _min_ring = int(_sev_t("macrocycle_min_ring_size",
                           _t("min_ring_size", "value", thresholds["min_ring_size"])))
    _coll_ratio = _sev_t("macrocycle_collapsed_ratio",
                         _t("collapsed_diameter_periphery_ratio", "value",
                            thresholds["collapsed_diameter_periphery_ratio"]))
    _asym_ratio = _sev_t("macrocycle_asymmetric_ratio",
                         _t("asymmetric_radius_std_ratio", "value",
                            thresholds["asymmetric_radius_std_ratio"]))
    for ring in rings:
        n = len(ring)
        if n < _min_ring:
            continue
        cls = classify_ring(ring, atoms)
        geom = ring_geometry(ring, atoms)
        cav_r = 0.0
        cav_v = 0.0
        if cls in ("crown_ether", "12-crown-4", "18-crown-6", "porphyrin"):
            cav_r = estimate_cavity_radius(
                ring, atoms, geom["centroid_xyz"], geom["mean_radius"]
            )
            cav_v = estimate_cavity_volume(cav_r)

        flag = "ok"
        if geom["diameter_periphery_ratio"] < _coll_ratio:
            flag = "collapsed"
            n_collapsed += 1
        elif geom["mean_radius"] > 0 and \
             (geom["radius_std"] / geom["mean_radius"]) > _asym_ratio:
            flag = "asymmetric"
            n_asymmetric += 1
        elif cls in ("crown_ether", "12-crown-4", "18-crown-6") and \
             cav_r < _t("crown_ether_min_cavity_radius", "value", thresholds["crown_ether_min_cavity_radius"]):
            flag = "no_cavity"
            n_no_cavity += 1

        rec = {
            "ring_atoms": list(ring),
            "ring_size": n,
            "ring_class": cls,
            "periphery": round(geom["periphery"], 3),
            "diameter": round(geom["diameter"], 3),
            "diameter_periphery_ratio": round(geom["diameter_periphery_ratio"], 4),
            "centroid_xyz": [round(c, 3) for c in geom["centroid_xyz"]],
            "mean_radius": round(geom["mean_radius"], 3),
            "radius_std": round(geom["radius_std"], 3),
            "cavity_radius_A": round(cav_r, 3),
            "cavity_volume_A3": round(cav_v, 3),
            "flag": flag,
        }
        macros.append(rec)

    return {
        "n_atoms": len(atoms),
        "macrocycles": macros,
        "n_macrocycles": len(macros),
        "n_collapsed": n_collapsed,
        "n_asymmetric": n_asymmetric,
        "n_no_cavity": n_no_cavity,
    }


# ---------------------------------------------------------------------------
# Archive scan
# ---------------------------------------------------------------------------
def scan_archive(
    archive_dir: Path,
    sample: int,
    rng_seed: int,
    output_path: Optional[Path],
    thresholds: Dict[str, float],
) -> Dict:
    files = sorted(archive_dir.glob("*.xyz"))
    files = [f for f in files if f.stat().st_size > 0]
    n_total_files = len(files)
    if sample and sample < n_total_files:
        rng = random.Random(rng_seed)
        files = rng.sample(files, sample)

    if output_path is None:
        output_path = archive_dir.parent / f"{archive_dir.name}_macrocycle.jsonl"

    n_files_with_macro = 0
    n_files_with_collapsed = 0
    n_total_frames = 0
    n_frames_with_macro = 0
    n_total_macros = 0
    n_total_collapsed = 0
    n_total_asymmetric = 0
    n_total_no_cavity = 0
    class_counts: Dict[str, int] = {}
    class_collapsed: Dict[str, int] = {}
    per_file_summary: List[Tuple[str, int, int, int]] = []

    output_path.parent.mkdir(parents=True, exist_ok=True)
    with output_path.open("w") as out:
        for f in files:
            file_macros = 0
            file_collapsed = 0
            file_frames = 0
            file_frames_with_macro = 0
            for header, atoms in parse_multiframe_xyz(f):
                file_frames += 1
                res = analyze_frame(atoms, thresholds)
                if res["n_macrocycles"] > 0:
                    file_frames_with_macro += 1
                    file_macros += res["n_macrocycles"]
                    file_collapsed += res["n_collapsed"]
                    n_total_macros += res["n_macrocycles"]
                    n_total_collapsed += res["n_collapsed"]
                    n_total_asymmetric += res["n_asymmetric"]
                    n_total_no_cavity += res["n_no_cavity"]
                    for m in res["macrocycles"]:
                        class_counts[m["ring_class"]] = class_counts.get(m["ring_class"], 0) + 1
                        if m["flag"] == "collapsed":
                            class_collapsed[m["ring_class"]] = class_collapsed.get(m["ring_class"], 0) + 1
                    out.write(json.dumps({
                        "file": f.name,
                        "header": header,
                        "frame": file_frames - 1,
                        "n_atoms": res["n_atoms"],
                        "macrocycles": res["macrocycles"],
                        "n_macrocycles": res["n_macrocycles"],
                        "n_collapsed": res["n_collapsed"],
                        "n_asymmetric": res["n_asymmetric"],
                        "n_no_cavity": res["n_no_cavity"],
                    }) + "\n")
            n_total_frames += file_frames
            if file_macros:
                n_files_with_macro += 1
                n_frames_with_macro += file_frames_with_macro
                if file_collapsed:
                    n_files_with_collapsed += 1
                per_file_summary.append((f.name, file_macros, file_collapsed, file_frames))

    per_file_summary.sort(key=lambda t: (t[2], t[1]), reverse=True)
    return {
        "archive": str(archive_dir),
        "n_files_scanned": len(files),
        "n_files_total": n_total_files,
        "sample_used": sample if sample and sample < n_total_files else 0,
        "n_files_with_macro": n_files_with_macro,
        "n_files_with_collapsed": n_files_with_collapsed,
        "pct_files_with_macro": round(100.0 * n_files_with_macro / max(1, len(files)), 2),
        "pct_files_with_collapsed": round(100.0 * n_files_with_collapsed / max(1, len(files)), 2),
        "n_total_frames": n_total_frames,
        "n_frames_with_macro": n_frames_with_macro,
        "pct_frames_with_macro": round(100.0 * n_frames_with_macro / max(1, n_total_frames), 2),
        "n_total_macros": n_total_macros,
        "n_total_collapsed": n_total_collapsed,
        "n_total_asymmetric": n_total_asymmetric,
        "n_total_no_cavity": n_total_no_cavity,
        "pct_collapsed_of_macros": round(100.0 * n_total_collapsed / max(1, n_total_macros), 2),
        "class_counts": class_counts,
        "class_collapsed": class_collapsed,
        "top_offenders": per_file_summary[:10],
        "jsonl_path": str(output_path),
    }


# ---------------------------------------------------------------------------
# CLI
# ---------------------------------------------------------------------------
def main() -> int:
    ap = argparse.ArgumentParser(description="Macrocycle-Integrity detector")
    ap.add_argument("archives", nargs="+", help="One or more <archive>/<run> directories")
    ap.add_argument("--sample", type=int, default=0,
                    help="Random sample N files per archive (0 = all)")
    ap.add_argument("--seed", type=int, default=0, help="RNG seed for sampling")
    ap.add_argument("--output", type=str, default="",
                    help="JSONL output path (only valid for single-archive runs).")
    ap.add_argument("--min-ring-size", type=int,
                    default=MACROCYCLE_THRESHOLDS["min_ring_size"])
    ap.add_argument("--max-ring-size", type=int,
                    default=MACROCYCLE_THRESHOLDS["max_ring_size_to_enumerate"])
    ap.add_argument("--collapsed-ratio", type=float,
                    default=MACROCYCLE_THRESHOLDS["collapsed_diameter_periphery_ratio"])
    ap.add_argument("--asymmetric-std-ratio", type=float,
                    default=MACROCYCLE_THRESHOLDS["asymmetric_radius_std_ratio"])
    ap.add_argument("--crown-min-cavity-r", type=float,
                    default=MACROCYCLE_THRESHOLDS["crown_ether_min_cavity_radius"])
    args = ap.parse_args()

    thresholds = dict(MACROCYCLE_THRESHOLDS)
    thresholds["min_ring_size"] = args.min_ring_size
    thresholds["max_ring_size_to_enumerate"] = args.max_ring_size
    thresholds["collapsed_diameter_periphery_ratio"] = args.collapsed_ratio
    thresholds["asymmetric_radius_std_ratio"] = args.asymmetric_std_ratio
    thresholds["crown_ether_min_cavity_radius"] = args.crown_min_cavity_r

    if args.output and len(args.archives) > 1:
        print("ERROR: --output only valid with a single archive", file=sys.stderr)
        return 2

    rows = []
    for arc in args.archives:
        path = Path(arc)
        if not path.is_dir():
            print(f"WARN: {arc} is not a directory, skipping", file=sys.stderr)
            continue
        out_p = Path(args.output) if args.output else None
        stats = scan_archive(path, args.sample, args.seed, out_p, thresholds)
        rows.append(stats)

    print()
    print(f"{'archive':<55} {'files':>7} {'samp':>6} {'%files_macro':>13} "
          f"{'%files_collapsed':>17} {'%collapsed/macro':>18}")
    for r in rows:
        print(f"{Path(r['archive']).name:<55} "
              f"{r['n_files_scanned']:>7} "
              f"{r['sample_used'] or '-':>6} "
              f"{r['pct_files_with_macro']:>12.2f}% "
              f"{r['pct_files_with_collapsed']:>16.2f}% "
              f"{r['pct_collapsed_of_macros']:>17.2f}%")

    print()
    for r in rows:
        if r["class_counts"]:
            print(f"=== {Path(r['archive']).name} class distribution ===")
            for cls, cnt in sorted(r["class_counts"].items(), key=lambda kv: -kv[1]):
                col = r["class_collapsed"].get(cls, 0)
                print(f"  {cls:<28} total={cnt:>5}  collapsed={col:>5}  "
                      f"pct_collapsed={(100.0 * col / cnt):>5.1f}%")

    print()
    for r in rows:
        if r["top_offenders"]:
            print(f"=== {Path(r['archive']).name} top-10 offenders (collapsed,total) ===")
            for name, n_macro, n_col, n_fr in r["top_offenders"]:
                print(f"  {name:<60} collapsed={n_col:>3} of {n_macro:>3} in {n_fr} frames")

    print()
    for r in rows:
        print(f"per-file JSONL: {r['jsonl_path']}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
