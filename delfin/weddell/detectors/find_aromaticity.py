#!/usr/bin/env python
"""Aromaticity detector — geometric quantification of ring aromaticity.

Universal, geometry-only, no SMILES/refcode/element-listing hardcodes.

Three quantitative aromaticity descriptors per ring:

  1. HOMA  : Krygowski's Harmonic Oscillator Model of Aromaticity.
             HOMA = 1 - alpha/n * sum_bonds (R_opt - R_i)^2
             Per-bond R_opt and alpha are bond-type specific
             (C-C = 1.388 / 257.7, C-N = 1.334 / 93.52, C-O = 1.265 / 157.38).
             For bond types not parametrized (e.g. C-S, N-N) we use a generic
             aromatic-bond model (R_opt taken from observed average; alpha 100).
             HOMA ~ 1.0 = perfect aromatic; HOMA ~ 0.5 = partial; <0 = non-aromatic.

  2. BLA   : Bond-Length-Alternation = max(R_i) - min(R_i) over ring bonds.
             Aromatic ~ 0.00 - 0.05 Å; > 0.05 Å suggests Kekulé alternation
             or coordination-distortion.

  3. max_OOP : maximum out-of-plane displacement of any ring atom from the
             best-fit plane (SVD-based, via reused max_oop_distance helper).
             < 0.05 Å = perfectly planar; > 0.20 Å = significantly bent.

Each ring also gets a chemistry-aware ring_type label based on its
heteroatom composition and metal coordination, plus a binary
is_aromatic verdict and a string flag describing the failure mode
(if any).

Output JSONL to <archive>_aromaticity.jsonl. Aggregate stats to stdout.
"""
from __future__ import annotations

import argparse
import json
import math
import os
import random
import sys
from pathlib import Path
from typing import Dict, List, Optional, Sequence, Tuple

# Reuse XYZ parser
from delfin.weddell.detectors.find_triangle_h import parse_multiframe_xyz  # noqa: E402
from delfin.weddell.detectors._frame_invariant import invariant_plane_fit as _frame_invariant_plane  # noqa: E402
from delfin.weddell.detectors.calibration_framework import load_runtime_thresholds_for  # noqa: E402


def _runtime_thresholds(metric: str) -> dict:
    return load_runtime_thresholds_for("aromaticity", metric)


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


# ---- Aromaticity thresholds & HOMA parameters ------------------------------

AROMATICITY_THRESHOLDS: Dict[str, float] = {
    "HOMA_aromatic_min": 0.50,
    "BLA_aromatic_max": 0.05,
    "OOP_aromatic_max_A": 0.10,
    # HOMA reference bond-lengths (Å) and normalization constants (alpha)
    "R_opt_C_C": 1.388, "alpha_C_C": 257.7,
    "R_opt_C_N": 1.334, "alpha_C_N": 93.52,
    "R_opt_C_O": 1.265, "alpha_C_O": 157.38,
    # Generic fallback (used for C-S, N-N, N-O, S-N, ...)
    "R_opt_generic": 1.40, "alpha_generic": 100.0,
    # Classification of "very planar" vs "very non-planar"
    "OOP_perfect_max_A": 0.05,
    "OOP_strong_distortion_A": 0.20,
}

# Per-bond-type HOMA parameters. Key is sorted tuple of element symbols.
HOMA_PARAMS: Dict[Tuple[str, str], Tuple[float, float]] = {
    ("C", "C"): (1.388, 257.7),
    ("C", "N"): (1.334, 93.52),
    ("C", "O"): (1.265, 157.38),
}

# Approximate covalent radii (Å) for bond-graph construction
COV_R: Dict[str, float] = {
    "H": 0.31, "Li": 1.28, "Be": 0.96, "B": 0.84, "C": 0.76, "N": 0.71,
    "O": 0.66, "F": 0.57, "Na": 1.66, "Mg": 1.41, "Al": 1.21, "Si": 1.11,
    "P": 1.07, "S": 1.05, "Cl": 1.02, "K": 2.03, "Ca": 1.76, "Sc": 1.70,
    "Ti": 1.60, "V": 1.53, "Cr": 1.39, "Mn": 1.39, "Fe": 1.32, "Co": 1.26,
    "Ni": 1.24, "Cu": 1.32, "Zn": 1.22, "Ga": 1.22, "Ge": 1.20, "As": 1.19,
    "Se": 1.20, "Br": 1.20, "Y": 1.90, "Zr": 1.75, "Nb": 1.64, "Mo": 1.54,
    "Tc": 1.47, "Ru": 1.46, "Rh": 1.42, "Pd": 1.39, "Ag": 1.45, "Cd": 1.44,
    "In": 1.42, "Sn": 1.39, "Sb": 1.39, "Te": 1.38, "I": 1.39, "La": 2.07,
    "Hf": 1.75, "Ta": 1.70, "W": 1.62, "Re": 1.51, "Os": 1.44, "Ir": 1.41,
    "Pt": 1.36, "Au": 1.36, "Hg": 1.32, "Tl": 1.45, "Pb": 1.46, "Bi": 1.48,
}
COV_R_DEFAULT = 1.50
BOND_FACTOR = 1.30

METALS = {
    "Li", "Be", "Na", "Mg", "Al", "K", "Ca", "Sc", "Ti", "V", "Cr", "Mn",
    "Fe", "Co", "Ni", "Cu", "Zn", "Ga", "Ge", "As", "Y", "Zr", "Nb", "Mo",
    "Tc", "Ru", "Rh", "Pd", "Ag", "Cd", "In", "Sn", "Sb", "La", "Hf", "Ta",
    "W", "Re", "Os", "Ir", "Pt", "Au", "Hg", "Tl", "Pb", "Bi",
}


# ---- Geometry helpers -------------------------------------------------------

Vec3 = Tuple[float, float, float]


def _dist(a: Vec3, b: Vec3) -> float:
    return math.sqrt(
        (a[0] - b[0]) ** 2 + (a[1] - b[1]) ** 2 + (a[2] - b[2]) ** 2
    )


def _centroid(points: Sequence[Vec3]) -> Vec3:
    n = len(points)
    cx = sum(p[0] for p in points) / n
    cy = sum(p[1] for p in points) / n
    cz = sum(p[2] for p in points) / n
    return (cx, cy, cz)


def _least_squares_plane(points: Sequence[Vec3]) -> Optional[Tuple[Vec3, Vec3]]:
    """Return (centroid, unit-normal) of the best-fit plane via power iteration
    on the 3x3 covariance matrix M = sum (p-c)(p-c)^T. The normal is the
    eigenvector with smallest eigenvalue. We compute the largest eigenvector
    via power iteration on (trace*I - M) which inverts the spectrum.
    """
    if len(points) < 3:
        return None
    if os.environ.get("WEDDELL2_ORIENT_INVARIANT", "0") == "1":
        # WEDDELL2 W29: the invariant centred-SVD fit; the seed-vector selection
        # below is anchored to the frame's axes and re-ties under a rigid transform.
        centroid, normal = _frame_invariant_plane(points)
        if centroid is None or normal is None:
            return None
        return centroid, tuple(normal)
    c = _centroid(points)
    # Build covariance matrix
    m00 = m01 = m02 = m11 = m12 = m22 = 0.0
    for p in points:
        x, y, z = p[0] - c[0], p[1] - c[1], p[2] - c[2]
        m00 += x * x
        m01 += x * y
        m02 += x * z
        m11 += y * y
        m12 += y * z
        m22 += z * z
    # Inverted spectrum: A = trace*I - M, so smallest eigenvec of M = largest of A
    tr = m00 + m11 + m22
    a00 = tr - m00
    a11 = tr - m11
    a22 = tr - m22
    a01 = -m01
    a02 = -m02
    a12 = -m12
    # Try multiple seed vectors and keep the one that converges to largest |Av|
    best_v: Optional[Vec3] = None
    best_lam = -1.0
    seeds = [(1.0, 0.0, 0.0), (0.0, 1.0, 0.0), (0.0, 0.0, 1.0),
             (1.0, 1.0, 1.0)]
    for seed in seeds:
        v = seed
        for _ in range(40):
            vx = a00 * v[0] + a01 * v[1] + a02 * v[2]
            vy = a01 * v[0] + a11 * v[1] + a12 * v[2]
            vz = a02 * v[0] + a12 * v[1] + a22 * v[2]
            n = math.sqrt(vx * vx + vy * vy + vz * vz)
            if n < 1e-12:
                v = None
                break
            v = (vx / n, vy / n, vz / n)
        if v is None:
            continue
        # Compute Rayleigh quotient on M (not A) to gauge eigenvalue of M
        mvx = m00 * v[0] + m01 * v[1] + m02 * v[2]
        mvy = m01 * v[0] + m11 * v[1] + m12 * v[2]
        mvz = m02 * v[0] + m12 * v[1] + m22 * v[2]
        lam_M = v[0] * mvx + v[1] * mvy + v[2] * mvz
        # We want smallest eigenvalue of M; pick smallest lam_M across seeds
        if best_v is None or lam_M < best_lam:
            best_v = v
            best_lam = lam_M
    if best_v is None:
        return None
    return c, best_v


def _max_oop(points: Sequence[Vec3]) -> Tuple[float, int]:
    """Return (max_out_of_plane_distance, index_into_points_of_worst_atom)."""
    plane = _least_squares_plane(points)
    if plane is None:
        return 0.0, 0
    c, n = plane
    worst = 0.0
    worst_i = 0
    for i, p in enumerate(points):
        d = abs(n[0] * (p[0] - c[0]) + n[1] * (p[1] - c[1]) + n[2] * (p[2] - c[2]))
        if d > worst:
            worst = d
            worst_i = i
    return worst, worst_i


# ---- Bond graph + ring perception ------------------------------------------

def build_bond_graph(
    atoms: List[Tuple[str, float, float, float]]
) -> Tuple[List[List[int]], List[Vec3], List[str]]:
    n = len(atoms)
    coords: List[Vec3] = [(a[1], a[2], a[3]) for a in atoms]
    syms = [a[0] for a in atoms]
    radii = [COV_R.get(s, COV_R_DEFAULT) for s in syms]
    adj: List[List[int]] = [[] for _ in range(n)]
    for i in range(n):
        ci = coords[i]
        ri = radii[i]
        for j in range(i + 1, n):
            cj = coords[j]
            d2 = (ci[0] - cj[0]) ** 2 + (ci[1] - cj[1]) ** 2 + (ci[2] - cj[2]) ** 2
            cutoff = (ri + radii[j]) * BOND_FACTOR
            if d2 < cutoff * cutoff:
                adj[i].append(j)
                adj[j].append(i)
    return adj, coords, syms


def find_rings(adj: List[List[int]], max_size: int = 6) -> List[List[int]]:
    """Find all simple rings of size 3..max_size as ordered cycles
    (consecutive entries are bonded; first and last are bonded).
    Each ring returned exactly once (canonicalized by lowest start index).
    """
    n = len(adj)
    seen: set = set()
    out: List[List[int]] = []
    # restrict DFS to non-H heavy atoms (ring perception is over heavy graph
    # already, since adj here may include H). To keep behavior predictable for
    # arbitrary callers, we filter by degree>=2 to skip terminal atoms.
    for start in range(n):
        if len(adj[start]) < 2:
            continue
        # DFS up to max_size, ordered path -> only close back to start
        stack: List[Tuple[int, List[int]]] = [(start, [start])]
        while stack:
            cur, path = stack.pop()
            if len(path) > max_size:
                continue
            for nb in adj[cur]:
                if nb == start and len(path) >= 3:
                    key = tuple(sorted(path))
                    if key not in seen:
                        seen.add(key)
                        out.append(list(path))
                elif nb not in path and nb > start and len(adj[nb]) >= 2:
                    stack.append((nb, path + [nb]))
    return out


# ---- Ring classification ---------------------------------------------------

def classify_ring(
    ring: List[int],
    syms: List[str],
    adj: List[List[int]],
) -> str:
    """Return a chemistry-aware ring-type label."""
    rs = set(ring)
    elements = [syms[i] for i in ring]
    n_size = len(ring)
    n_c = elements.count("C")
    n_n = elements.count("N")
    n_o = elements.count("O")
    n_s = elements.count("S")

    # Metal-coordinated arene/Cp: any metal bonded to >= 3 ring atoms
    metal_coord = False
    for i, sym in enumerate(syms):
        if sym not in METALS:
            continue
        bonded_ring = sum(1 for r in ring if r in adj[i])
        if bonded_ring >= 3:
            metal_coord = True
            break

    # Benzofusion: any atom in the ring is a junction with another size-6 ring
    # (heuristic: atom has >=2 heavy ring neighbours in another ring). For
    # simplicity, flag if any ring atom has heavy degree >= 3.
    benzofused = any(
        sum(1 for nb in adj[r] if syms[nb] != "H") >= 3 for r in ring
    )

    if metal_coord:
        if n_size == 5 and n_c == 5:
            return "Cp_M"
        if n_size == 6 and n_c == 6:
            return "arene_M"
        return f"M_coord_{n_size}ring"

    if n_size == 6:
        if n_n == 0 and n_c == 6:
            return "benzofused" if benzofused else "benzene"
        if n_n == 1 and n_c == 5:
            return "pyridine"
        if n_n == 2 and n_c == 4:
            return "diazine"
        if n_n == 3 and n_c == 3:
            return "triazine"
        if n_o == 1 and n_c == 5:
            return "pyran"
        return f"6ring_C{n_c}N{n_n}O{n_o}S{n_s}"
    if n_size == 5:
        if n_n == 1 and n_c == 4:
            return "pyrrol"
        if n_n == 2 and n_c == 3:
            return "imidazole"
        if n_o == 1 and n_c == 4:
            return "furan"
        if n_s == 1 and n_c == 4:
            return "thiophene"
        if n_n == 1 and n_o == 1 and n_c == 3:
            return "oxazole"
        if n_n == 1 and n_s == 1 and n_c == 3:
            return "thiazole"
        return f"5ring_C{n_c}N{n_n}O{n_o}S{n_s}"
    return f"{n_size}ring_C{n_c}N{n_n}O{n_o}S{n_s}"


def ring_is_aromatic_candidate(ring: List[int], syms: List[str]) -> bool:
    """Only run aromaticity scoring on rings that COULD be aromatic.

    Heuristic: ring size 5 or 6, all atoms in {C, N, O, S, B, P, Se}.
    Excludes metals and non-aromatic heteroatoms. We do NOT exclude rings
    with metals from being PART of the molecule, but we don't try to compute
    HOMA on a ring containing a metal — those are handled by ring_type
    classification only and assigned HOMA=None.
    """
    if len(ring) not in (5, 6):
        return False
    allowed = {"C", "N", "O", "S", "B", "P", "Se"}
    return all(syms[i] in allowed for i in ring)


# ---- HOMA / BLA computation ------------------------------------------------

def homa_for_ring(
    cyc: List[int],
    syms: List[str],
    coords: List[Vec3],
) -> Tuple[Optional[float], float, List[float]]:
    """Compute (HOMA, BLA, ring_bond_lengths) for an ordered cycle.

    HOMA = 1 - (1/n) * sum_bonds  alpha_bond * (R_opt_bond - R_i)^2
    Returns (None, BLA, bond_lengths) if any bond type is unparametrized
    AND we'd silently lie — instead we DO score it with generic params and
    return that, since the calibration thresholds account for that.
    """
    n = len(cyc)
    bond_lens: List[float] = []
    contrib_sum = 0.0
    used_generic = False
    for i in range(n):
        a = cyc[i]
        b = cyc[(i + 1) % n]
        d = _dist(coords[a], coords[b])
        bond_lens.append(d)
        key = tuple(sorted((syms[a], syms[b])))
        if key in HOMA_PARAMS:
            r_opt, alpha = HOMA_PARAMS[key]
        else:
            r_opt = _t("R_opt_generic", "value", AROMATICITY_THRESHOLDS["R_opt_generic"])
            alpha = _t("alpha_generic", "value", AROMATICITY_THRESHOLDS["alpha_generic"])
            used_generic = True
        contrib_sum += alpha * (r_opt - d) ** 2
    homa = 1.0 - contrib_sum / n
    bla = max(bond_lens) - min(bond_lens)
    return homa, bla, bond_lens


# ---- Per-frame analysis ----------------------------------------------------

def analyze_frame(
    atoms: List[Tuple[str, float, float, float]]
) -> dict:
    """Return dict with rings analysis for one frame."""
    adj, coords, syms = build_bond_graph(atoms)
    # Build heavy-only adjacency for ring perception (exclude H)
    n = len(atoms)
    adj_heavy: List[List[int]] = [[] for _ in range(n)]
    for i in range(n):
        if syms[i] == "H":
            continue
        for j in adj[i]:
            if syms[j] != "H":
                adj_heavy[i].append(j)

    rings_unordered = find_rings(adj_heavy, max_size=6)
    # Order each ring as a cycle. Filter out tiny chelate cycles (size 3 or 4)
    # that contain a metal — those are coordination bites, not chemistry rings.
    ordered_rings: List[List[int]] = []
    for r in rings_unordered:
        if len(r) < 5:
            # Skip 3- and 4-membered cycles unless they're carbon-only (epoxide,
            # cyclobutane etc.). Those are rare in TMCs and the current detector
            # focuses on aromatic-candidate (size 5/6) rings anyway.
            if any(syms[i] in METALS for i in r):
                continue
        cyc = _order_cycle(r, adj_heavy)
        if cyc is not None:
            ordered_rings.append(cyc)

    out_rings: List[dict] = []
    n_pass = 0
    n_fail = 0
    for cyc in ordered_rings:
        ring_type = classify_ring(cyc, syms, adj)
        elements = "".join(syms[i] for i in cyc)
        ring_pts = [coords[i] for i in cyc]
        max_oop_v, worst_i = _max_oop(ring_pts)
        worst_atom = cyc[worst_i] if 0 <= worst_i < len(cyc) else cyc[0]

        if ring_is_aromatic_candidate(cyc, syms):
            homa, bla, bond_lens = homa_for_ring(cyc, syms, coords)
        else:
            homa, bla, bond_lens = None, 0.0, [
                _dist(coords[cyc[i]], coords[cyc[(i + 1) % len(cyc)]])
                for i in range(len(cyc))
            ]
            if bond_lens:
                bla = max(bond_lens) - min(bond_lens)

        # Aromaticity verdict
        flag_parts: List[str] = []
        if homa is None:
            # Ring has metals or unsupported atoms; we skip aromatic verdict
            # but still report planarity. Mark as 'metal_or_special'.
            is_aromatic = False
            flag_parts.append("metal_or_special")
        else:
            ok_homa = homa >= _t("HOMA_aromatic_min", "value", AROMATICITY_THRESHOLDS["HOMA_aromatic_min"])
            ok_bla = bla <= _t("BLA_aromatic_max", "value", AROMATICITY_THRESHOLDS["BLA_aromatic_max"])
            ok_oop = max_oop_v <= _t("OOP_aromatic_max_A", "value", AROMATICITY_THRESHOLDS["OOP_aromatic_max_A"])
            is_aromatic = ok_homa and ok_bla and ok_oop
            if not ok_homa:
                flag_parts.append("low_homa")
            if not ok_bla:
                flag_parts.append("high_bla")
            if not ok_oop:
                flag_parts.append("non_planar")
        flag = "ok" if not flag_parts else ",".join(flag_parts)

        if homa is not None:
            if is_aromatic:
                n_pass += 1
            else:
                n_fail += 1

        rec: dict = {
            "ring_atoms": list(cyc),
            "ring_size": len(cyc),
            "ring_type": ring_type,
            "elements": elements,
            "homa": round(homa, 3) if homa is not None else None,
            "bla": round(bla, 3),
            "max_oop": round(max_oop_v, 3),
            "max_oop_atom": worst_atom,
            "bond_lens": [round(d, 3) for d in bond_lens],
            "is_aromatic": bool(is_aromatic),
            "flag": flag,
        }
        out_rings.append(rec)

    return {
        "rings": out_rings,
        "n_rings": len(out_rings),
        "n_aromatic_pass": n_pass,
        "n_aromatic_fail": n_fail,
    }


def _order_cycle(ring: List[int], adj: List[List[int]]) -> Optional[List[int]]:
    """Order ring atoms along the cycle. Return None if cycle is broken."""
    if not ring:
        return None
    rs = set(ring)
    out = [ring[0]]
    used = {ring[0]}
    cur = ring[0]
    while len(out) < len(ring):
        nxt = None
        for nb in adj[cur]:
            if nb in rs and nb not in used:
                nxt = nb
                break
        if nxt is None:
            return None
        out.append(nxt)
        used.add(nxt)
        cur = nxt
    if out[0] not in adj[out[-1]]:
        return None
    return out


# ---- Archive scanning -------------------------------------------------------

def scan_archive(
    arch_dir: Path,
    sample: int = 0,
    seed: int = 0,
    output: Optional[Path] = None,
) -> dict:
    files = [f for f in arch_dir.glob("*.xyz") if f.stat().st_size > 0]
    n_total = len(files)
    if sample and sample < n_total:
        rng = random.Random(seed)
        files = rng.sample(files, sample)
    if output is None:
        output = arch_dir.parent / f"{arch_dir.name}_aromaticity.jsonl"

    n_files = len(files)
    n_files_with_fail = 0
    n_frames_total = 0
    n_frames_with_fail = 0
    n_rings_total = 0
    n_rings_pass = 0
    n_rings_fail = 0
    by_type: Dict[str, Dict[str, int]] = {}  # ring_type -> {pass, fail}
    by_flag: Dict[str, int] = {}
    homa_values: List[float] = []
    bla_values: List[float] = []
    oop_values: List[float] = []
    per_file: List[Tuple[str, int, int]] = []
    # Top examples of "should-be-aromatic but failed"
    distorted_examples: List[Tuple[float, str, dict]] = []

    with output.open("w") as out:
        for f in files:
            file_fails = 0
            file_frames = 0
            for header, atoms in parse_multiframe_xyz(f):
                file_frames += 1
                n_frames_total += 1
                rec = analyze_frame(atoms)
                rings = rec["rings"]
                n_rings_total += len(rings)
                n_rings_pass += rec["n_aromatic_pass"]
                n_rings_fail += rec["n_aromatic_fail"]
                if rec["n_aromatic_fail"] > 0:
                    n_frames_with_fail += 1
                    file_fails += rec["n_aromatic_fail"]
                for r in rings:
                    t = r["ring_type"]
                    by_type.setdefault(t, {"pass": 0, "fail": 0})
                    if r["homa"] is not None:
                        if r["is_aromatic"]:
                            by_type[t]["pass"] += 1
                        else:
                            by_type[t]["fail"] += 1
                            # Track distorted-but-canonical-aromatic examples
                            if t in ("benzene", "pyridine", "pyrrol", "thiophene",
                                     "furan", "imidazole", "diazine", "benzofused"):
                                distorted_examples.append(
                                    (r["homa"], f.name, r)
                                )
                        homa_values.append(r["homa"])
                    bla_values.append(r["bla"])
                    oop_values.append(r["max_oop"])
                    by_flag[r["flag"]] = by_flag.get(r["flag"], 0) + 1
                out.write(json.dumps({
                    "file": f.name,
                    "header": header,
                    "n_atoms": len(atoms),
                    **rec,
                }) + "\n")
            if file_fails:
                n_files_with_fail += 1
                per_file.append((f.name, file_fails, file_frames))

    per_file.sort(key=lambda r: r[1], reverse=True)
    distorted_examples.sort(key=lambda t: t[0])  # lowest HOMA first

    def _stats(vs: List[float]) -> Dict[str, float]:
        if not vs:
            return {"n": 0, "min": 0.0, "max": 0.0, "mean": 0.0, "median": 0.0}
        s = sorted(vs)
        n = len(s)
        mid = n // 2
        median = s[mid] if n % 2 == 1 else 0.5 * (s[mid - 1] + s[mid])
        return {
            "n": n,
            "min": round(s[0], 3),
            "max": round(s[-1], 3),
            "mean": round(sum(vs) / n, 3),
            "median": round(median, 3),
        }

    return {
        "archive": str(arch_dir),
        "n_files": n_files,
        "n_files_total": n_total,
        "n_files_with_fail": n_files_with_fail,
        "pct_files_with_fail": round(100.0 * n_files_with_fail / max(1, n_files), 2),
        "n_frames_total": n_frames_total,
        "n_frames_with_fail": n_frames_with_fail,
        "pct_frames_with_fail": round(100.0 * n_frames_with_fail / max(1, n_frames_total), 2),
        "n_rings_total": n_rings_total,
        "n_rings_pass": n_rings_pass,
        "n_rings_fail": n_rings_fail,
        "pct_rings_aromatic": round(100.0 * n_rings_pass / max(1, n_rings_pass + n_rings_fail), 2),
        "by_type": {t: {**v, "pct_aromatic": round(
            100.0 * v["pass"] / max(1, v["pass"] + v["fail"]), 1
        )} for t, v in by_type.items()},
        "by_flag": by_flag,
        "homa_stats": _stats(homa_values),
        "bla_stats": _stats(bla_values),
        "oop_stats": _stats(oop_values),
        "top_distorted_canonical_aromatic": [
            {"file": fn, "homa": h, "ring_type": r["ring_type"],
             "ring_atoms": r["ring_atoms"], "bla": r["bla"], "max_oop": r["max_oop"],
             "flag": r["flag"]}
            for h, fn, r in distorted_examples[:10]
        ],
        "top_offenders": per_file[:10],
        "thresholds": AROMATICITY_THRESHOLDS,
        "jsonl_path": str(output),
    }


# ---- CLI -------------------------------------------------------------------

def main() -> int:
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("archive", type=Path, nargs="*",
                   help="Archive directory(ies) of multi-frame XYZ files.")
    p.add_argument("--sample", type=int, default=0,
                   help="Random sample of N files (0 = all)")
    p.add_argument("--seed", type=int, default=0)
    p.add_argument("--output", type=Path, default=None,
                   help="Output JSONL path (only valid for single archive)")
    p.add_argument("--single-file", type=Path, default=None,
                   help="Analyze a single XYZ file (overrides archive)")
    args = p.parse_args()

    if args.single_file is not None:
        # Single-file mode: print frame-by-frame analysis
        for header, atoms in parse_multiframe_xyz(args.single_file):
            rec = analyze_frame(atoms)
            print(json.dumps({"file": args.single_file.name, "header": header,
                              **rec}, indent=2))
        return 0

    if args.output is not None and len(args.archive) > 1:
        print("ERROR: --output only valid with a single archive", file=sys.stderr)
        return 2

    for arch in args.archive:
        if not arch.is_dir():
            print(f"ERROR: not a directory: {arch}", file=sys.stderr)
            continue
        result = scan_archive(arch, sample=args.sample, seed=args.seed,
                              output=args.output)
        print(json.dumps(result, indent=2))
    return 0


if __name__ == "__main__":
    sys.exit(main())
