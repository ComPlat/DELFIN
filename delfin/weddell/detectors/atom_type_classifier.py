#!/usr/bin/env python
"""Fine-grained atom typing (L1-L5) for context-specific calibration.

Levels:
  L1 — Element symbol (C, N, O, ...)
  L2 — Hybridization (sp, sp2, sp3) for C/N/O/S/P
  L3 — Ring membership (ring5, ring6, ...) + aromaticity flag (arom)
  L4 — Local environment: directly metal-coordinated heavy atom (M-coord)
  L5 — Extended environment: ortho-to-M-coordinated atom (ortho-M-<sym>)

H atoms are typed as "{parent_type}-H" so their context inherits parent identity.

Used by `calibration_framework.py` to bucket distance/angle measurements by
(type_a, type_b) pair so detector thresholds can be calibrated per pair.

Universal: NO refcode/SMILES/named-ligand-pattern hardcodes. Geometry-only.
"""
from __future__ import annotations

import math
from dataclasses import dataclass, field
from typing import Dict, List, Optional, Sequence, Set, Tuple


# Approx covalent radii (Å) — superset, mirrors find_h_anomaly.py / find_triangle_h.py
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

# Geometry-only set of elements considered transition / heavy metals — used
# only to recognise metal-centres in absence of charge/oxidation info.
_METAL_SYMS: Set[str] = {
    "Sc", "Ti", "V", "Cr", "Mn", "Fe", "Co", "Ni", "Cu", "Zn",
    "Y", "Zr", "Nb", "Mo", "Tc", "Ru", "Rh", "Pd", "Ag", "Cd",
    "Hf", "Ta", "W", "Re", "Os", "Ir", "Pt", "Au", "Hg",
    "La", "Ce", "Pr", "Nd", "Sm", "Eu", "Gd", "Tb", "Dy", "Ho",
    "Er", "Tm", "Yb", "Lu",
    "Mg", "Ca", "Sr", "Ba",  # alkaline-earth coordination chemistry
    "Li", "Na", "K", "Rb", "Cs",
    "Al", "Ga", "In", "Tl", "Sn", "Pb", "Bi",
}

PNICTOGEN_HALOGEN = {"F", "Cl", "Br", "I"}

# ---------------------------------------------------------------------------
# Geometry helpers
# ---------------------------------------------------------------------------

def _dist(a: Sequence, b: Sequence) -> float:
    return math.sqrt((a[1] - b[1]) ** 2 + (a[2] - b[2]) ** 2 + (a[3] - b[3]) ** 2)


def _vec(a: Sequence, b: Sequence) -> Tuple[float, float, float]:
    return (b[1] - a[1], b[2] - a[2], b[3] - a[3])


def _norm(v: Tuple[float, float, float]) -> Tuple[Optional[Tuple[float, float, float]], float]:
    m = math.sqrt(v[0] * v[0] + v[1] * v[1] + v[2] * v[2])
    if m < 1e-9:
        return None, 0.0
    return (v[0] / m, v[1] / m, v[2] / m), m


def _dot(a, b) -> float:
    return a[0] * b[0] + a[1] * b[1] + a[2] * b[2]


def _cross(a, b):
    return (
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    )


def _angle_at(center, a, b) -> Optional[float]:
    va = _vec(center, a)
    vb = _vec(center, b)
    na, _ = _norm(va)
    nb, _ = _norm(vb)
    if na is None or nb is None:
        return None
    c = max(-1.0, min(1.0, _dot(na, nb)))
    return math.degrees(math.acos(c))


# ---------------------------------------------------------------------------
# Bond graph builder
# ---------------------------------------------------------------------------

def build_bond_graph(
    atoms: Sequence[Tuple[str, float, float, float]],
    cov_tol_organic: float = 1.18,
    cov_tol_metal: float = 1.30,
) -> List[List[int]]:
    """Build adjacency list using sum of covalent radii * cov_tol.

    Two regimes:
      * organic-organic (no metal involved): tolerance 1.18 — tight enough to
        avoid spurious cross-ring bonds (e.g. 1,3-C-C in Cp at ~2.3 Å).
      * metal-X (any bond touching a metal): tolerance 1.30 — accommodates
        longer M-L distances and η-coordination patterns.

    Symmetric, includes H atoms. atoms is list of (sym, x, y, z) tuples.
    """
    n = len(atoms)
    adj: List[List[int]] = [[] for _ in range(n)]
    for i in range(n):
        ai = atoms[i]
        ri = COV_R.get(ai[0], 1.50)
        i_is_metal = ai[0] in _METAL_SYMS
        for j in range(i + 1, n):
            aj = atoms[j]
            rj = COV_R.get(aj[0], 1.50)
            j_is_metal = aj[0] in _METAL_SYMS
            tol = cov_tol_metal if (i_is_metal or j_is_metal) else cov_tol_organic
            cutoff = (ri + rj) * tol
            d = _dist(ai, aj)
            if d <= cutoff and d > 0.4:  # avoid duplicate-coord pathology
                adj[i].append(j)
                adj[j].append(i)
    return adj


def find_metals(atoms: Sequence[Tuple[str, float, float, float]]) -> List[int]:
    return [i for i, a in enumerate(atoms) if a[0] in _METAL_SYMS]


# ---------------------------------------------------------------------------
# Ring detection (BFS-based small ring enumeration up to size 7)
# ---------------------------------------------------------------------------

def _enumerate_rings(
    adj: List[List[int]],
    atoms: Optional[Sequence[Tuple[str, float, float, float]]] = None,
    metals: Optional[Set[int]] = None,
    max_size: int = 7,
    min_size: int = 4,
) -> List[List[int]]:
    """Return unique small rings (each as a list of vertex indices).

    Restrictions:
      * Excludes H atoms (only heavy atoms can be ring members).
      * Excludes metal centres (η²/η³/η⁵-coordination would create spurious
        triangles otherwise).
      * `min_size` defaults to 4: 3-rings (cyclopropyl) are real but rare and
        often spurious in geometry-only graphs; flip to 3 if you want them.
    """
    n = len(adj)
    skip: Set[int] = set()
    if atoms is not None:
        for i, a in enumerate(atoms):
            if a[0] == "H":
                skip.add(i)
    if metals:
        skip |= metals

    seen: Set[Tuple[int, ...]] = set()
    rings: List[List[int]] = []
    for start in range(n):
        if start in skip:
            continue

        def dfs(node: int, path: List[int]) -> None:
            if len(path) > max_size:
                return
            for nb in adj[node]:
                if nb in skip:
                    continue
                if len(path) >= min_size and nb == start:
                    cyc = tuple(sorted(path))
                    if cyc not in seen:
                        seen.add(cyc)
                        rings.append(list(path))
                    continue
                if nb in path:
                    continue
                if nb < start:
                    continue
                dfs(nb, path + [nb])

        dfs(start, [start])
    return rings


def detect_ring_membership(
    atom_idx: int,
    rings: List[List[int]],
) -> Tuple[bool, Optional[int]]:
    """Return (in_ring, smallest_ring_size) for atom_idx.

    'Smallest' across all rings the atom appears in — gives the SSSR-like
    classification where, e.g., a fused bicyclic atom labels as ring5 (not
    ring9) because it sits in a 5-ring.
    """
    sizes = [len(r) for r in rings if atom_idx in r]
    if not sizes:
        return False, None
    return True, min(sizes)


# ---------------------------------------------------------------------------
# Hybridization detection (geometry-based)
# ---------------------------------------------------------------------------

def detect_hybridization(
    atom_idx: int,
    atoms: Sequence[Tuple[str, float, float, float]],
    adj: List[List[int]],
) -> Optional[str]:
    """Detect sp / sp2 / sp3 based on heavy-neighbour geometry only.

    Conventions (geometry-only, ignoring lone pairs):
      sp3  — 4 heavy/H neighbours, OR 3 with sum-of-angles ~ 328-340° (pyramidal)
      sp2  — 3 neighbours with sum-of-angles >= 350° (planar)
      sp   — 2 neighbours with angle ~ 175-180°
      else — None (assigned 'sp_other')
    """
    sym = atoms[atom_idx][0]
    if sym not in {"C", "N", "O", "S", "P", "B", "Si"}:
        return None
    neighbors = adj[atom_idx]
    n_n = len(neighbors)
    if n_n == 4:
        return "sp3"
    if n_n == 3:
        # sum of three angles a-X-b
        total = 0.0
        n_pairs = 0
        for i in range(3):
            for j in range(i + 1, 3):
                ang = _angle_at(atoms[atom_idx], atoms[neighbors[i]], atoms[neighbors[j]])
                if ang is not None:
                    total += ang
                    n_pairs += 1
        if n_pairs < 3:
            return "sp3"  # fallback
        if total >= 350.0:
            return "sp2"
        return "sp3"  # pyramidal NH3 / OR3 / SR3
    if n_n == 2:
        ang = _angle_at(atoms[atom_idx], atoms[neighbors[0]], atoms[neighbors[1]])
        if ang is None:
            return "sp3"
        if ang >= 165.0:
            return "sp"
        if ang >= 110.0 and sym in {"O", "S", "N"}:
            # bent O/N: still sp2-like for typing purposes
            return "sp2"
        return "sp3"
    if n_n == 1:
        # terminal (e.g. C in CN-, C=O), often sp/sp2 — call 'sp1term'
        return "sp"
    return None


# ---------------------------------------------------------------------------
# Aromaticity detection (geometric Hueckel-lite)
# ---------------------------------------------------------------------------

def is_aromatic_ring(
    ring: Sequence[int],
    atoms: Sequence[Tuple[str, float, float, float]],
    adj: List[List[int]],
) -> bool:
    """Geometric aromaticity test: ring of size 5/6, all members sp2,
    and max out-of-plane displacement of any ring member < 0.10 Å.
    Skip Hueckel electron-count (lacks SMILES context); use planarity
    + sp2-only as proxy.
    """
    n = len(ring)
    if n not in (5, 6):
        return False
    for idx in ring:
        if atoms[idx][0] == "H":
            return False
        hyb = detect_hybridization(idx, atoms, adj)
        if hyb != "sp2":
            return False
    # Planarity: fit plane via 3 atoms, check max distance of all ring atoms from plane
    a = atoms[ring[0]]
    b = atoms[ring[1]]
    c = atoms[ring[2]]
    va = _vec(a, b)
    vb = _vec(a, c)
    nrm = _cross(va, vb)
    nn, _ = _norm(nrm)
    if nn is None:
        return False
    max_oop = 0.0
    for idx in ring:
        v = _vec(a, atoms[idx])
        oop = abs(_dot(v, nn))
        if oop > max_oop:
            max_oop = oop
    return max_oop < 0.30  # 0.30 Å — slightly looser than 0.10 to allow ring puckering


# ---------------------------------------------------------------------------
# Classifier (main entry point)
# ---------------------------------------------------------------------------

@dataclass
class AtomTypeMeta:
    element: str
    hybridization: Optional[str] = None
    in_ring: bool = False
    ring_size: Optional[int] = None
    aromatic: bool = False
    metal_coord: bool = False  # directly bonded to a metal
    ortho_to_metal_via: Optional[str] = None  # symbol of the M-coord neighbour
    parent_type: Optional[str] = None  # for H atoms
    type_string: str = ""


def classify_atom(
    atom_idx: int,
    atoms: Sequence[Tuple[str, float, float, float]],
    adj: List[List[int]],
    rings: List[List[int]],
    metals: Set[int],
) -> AtomTypeMeta:
    """Compute fine-grained atom type using L1-L5 levels."""
    sym = atoms[atom_idx][0]
    neighbors = adj[atom_idx]

    # H atoms: classify by their parent atom
    if sym == "H":
        # Prefer a heavy neighbour as parent. If only-H neighbours exist
        # (pathological / disordered file), call it H2-fragment to avoid
        # recursion.
        heavy_neighbors = [n for n in neighbors if atoms[n][0] != "H"]
        if not heavy_neighbors:
            meta = AtomTypeMeta(element="H", type_string="H_orphan")
            return meta
        parent_idx = min(heavy_neighbors, key=lambda j: _dist(atoms[atom_idx], atoms[j]))
        parent_meta = classify_atom(parent_idx, atoms, adj, rings, metals)
        meta = AtomTypeMeta(
            element="H",
            parent_type=parent_meta.type_string,
            type_string=f"{parent_meta.type_string}-H",
        )
        return meta

    parts: List[str] = [sym]
    meta = AtomTypeMeta(element=sym)

    # L2: hybridization
    hyb = detect_hybridization(atom_idx, atoms, adj)
    meta.hybridization = hyb
    if hyb:
        parts.append(hyb)

    # L3: ring membership + aromaticity
    in_ring, ring_size = detect_ring_membership(atom_idx, rings)
    meta.in_ring = in_ring
    meta.ring_size = ring_size
    if in_ring and ring_size:
        parts.append(f"ring{ring_size}")
        # aromaticity: any ring containing this atom that is aromatic?
        for r in rings:
            if atom_idx in r and len(r) == ring_size and is_aromatic_ring(r, atoms, adj):
                meta.aromatic = True
                parts.append("arom")
                break

    # L4: directly metal-coordinated?
    metal_neighbors = [n for n in neighbors if n in metals]
    if metal_neighbors:
        meta.metal_coord = True
        parts.append("M-coord")
        # also tag the metal symbol
        m_sym = atoms[metal_neighbors[0]][0]
        parts.append(f"M-{m_sym}")

    # L5: ortho-to-metal? (a heavy neighbour is metal-coord)
    # Skip if THIS atom is itself a metal (avoid self-loops M -> M-coord-C -> ortho-M-C).
    if not meta.metal_coord and atom_idx not in metals:
        for n in neighbors:
            if atoms[n][0] == "H":
                continue
            n_metal_neighbors = [k for k in adj[n] if k in metals and k != atom_idx]
            if n_metal_neighbors:
                m_sym = atoms[n_metal_neighbors[0]][0]
                neighbor_sym = atoms[n][0]
                meta.ortho_to_metal_via = neighbor_sym
                parts.append(f"ortho-{m_sym}-{neighbor_sym}")
                break

    meta.type_string = "_".join(parts)
    return meta


def classify_all(
    atoms: Sequence[Tuple[str, float, float, float]],
    adj: Optional[List[List[int]]] = None,
) -> Tuple[List[AtomTypeMeta], List[List[int]], List[List[int]], Set[int]]:
    """Classify every atom in a frame; return (metas, adj, rings, metals)."""
    if adj is None:
        adj = build_bond_graph(atoms)
    metals = set(find_metals(atoms))
    rings = _enumerate_rings(adj, atoms=atoms, metals=metals, max_size=7)
    metas = [classify_atom(i, atoms, adj, rings, metals) for i in range(len(atoms))]
    return metas, adj, rings, metals


def canonical_pair(type_a: str, type_b: str) -> str:
    """Sorted pair name for distance bucketing."""
    a, b = sorted([type_a, type_b])
    return f"{a} | {b}"


# ---------------------------------------------------------------------------
# CLI demo
# ---------------------------------------------------------------------------

def _demo(xyz_path: str, max_atoms: int = 12) -> None:
    """Print L1-L5 types for first `max_atoms` atoms of a frame."""
    from delfin.weddell.detectors.find_triangle_h import parse_multiframe_xyz
    from pathlib import Path
    p = Path(xyz_path)
    for header, atoms in parse_multiframe_xyz(p):
        print(f"\n=== {p.name} :: {header[:60]} ===")
        metas, adj, rings, metals = classify_all(atoms)
        print(f"  n_atoms={len(atoms)}  n_rings={len(rings)}  n_metals={len(metals)}")
        for i, m in enumerate(metas[:max_atoms]):
            sym = atoms[i][0]
            print(f"  [{i:3d}] {sym:>2s}  -> {m.type_string}")
        break


if __name__ == "__main__":
    import sys
    if len(sys.argv) < 2:
        print("usage: atom_type_classifier.py <xyz_file> [max_atoms]")
        sys.exit(1)
    _demo(sys.argv[1], int(sys.argv[2]) if len(sys.argv) > 2 else 12)
