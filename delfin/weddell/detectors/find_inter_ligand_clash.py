#!/usr/bin/env python
"""F26 — Inter-ligand clash detector (universal, geometry-only).

Detects when atoms of *separate ligand fragments* approach each other below
sum_vdW(elements) * tolerance. Distinguishes from intra-ligand clashes (already
covered by F4 nonbonded_vdw_check) by clustering atoms into ligand fragments
via the heavy-atom bond graph after metal-ligand bonds are removed.

Universal: NO refcode/element/SMILES hardcodes. Uses periodic-table vdW radii
indexed by atomic number, transition-metal detection by atomic-number range,
and connected-components for ligand identification.

Algorithm
---------
1. Parse XYZ → atoms + positions (multi-frame supported).
2. Infer bonds from interatomic distances + covalent radii (similar to
   parse_xyz_topology.derive_xyz_bonds).
3. Identify metal atoms by atomic number:
     transition: {21..30, 39..48, 57..80}
     actinide:   {89..103}
     main-group metals included for completeness (Li/Na/K/Rb/Cs, Be/Mg/Ca/Sr/Ba,
     Al/Ga/In/Tl, Sn/Pb, Bi).
4. Build ligand fragments: connected components of the heavy-atom bond graph
   AFTER all metal-ligand bonds are removed. Each fragment = one ligand.
5. For each pair of distinct fragments (L_i, L_j), iterate atom-atom and find
   all (a, b) where d(a, b) < tolerance * (vdW(a) + vdW(b)).
6. Per-frame report: list of clashing pairs with d, sum_vdW, ratio = d/sum_vdW.
   Ratio < 1.0 → vdW-overlap; smaller = worse.

Default tolerance = 0.85 (atoms must be < 85% of summed vdW to be flagged).
Tunable via --threshold.

Universal — NO:
- Element-specific lists (vdW radii indexed by atomic number)
- Refcode pattern matching
- SMILES strings
- Ligand-name detection

CLI
---
    python find_inter_ligand_clash.py <archive_dir|xyz_file> \\
        [--threshold 0.85] [--output JSONL]

Output:
    Per-XYZ aggregate: total clashes, n_frames_with_clash, fraction_frames,
    worst_ratio, list of top-10 worst clashes.
    Per-frame JSONL line if --output supplied.
"""
from __future__ import annotations

import argparse
import json
import math
import os
import sys
from pathlib import Path
from typing import Dict, Iterator, List, Optional, Tuple

# Calibration-framework hook: detectors read overrides from
# config/detector_thresholds.yaml when present; default values are preserved
# when YAML is absent or lacks the corresponding key (backwards-compat).
_SCRIPTS_DIR = Path(__file__).resolve().parent
from delfin.weddell.detectors.calibration_framework import load_runtime_thresholds_for  # noqa: E402


def _runtime_thresholds(metric: str) -> dict:
    return load_runtime_thresholds_for("inter_ligand_clash", metric)


def _t(metric: str, key: str, default):
    """Look up a scalar override in the canonical YAML.

    The YAML parser stores entries as
        detectors.<name>.<metric>.pair_thresholds["<key>"]: {"value": v, ...}
    so we accept either a scalar value, a dict with a 'value' field, or
    fall through to the default.
    """
    val = _runtime_thresholds(metric).get(key, default)
    if isinstance(val, dict):
        if "value" in val:
            return val["value"]
        return default
    return val

# ---------------------------------------------------------------------------
# Periodic table data (indexed by atomic number Z)
# ---------------------------------------------------------------------------

# Element symbols by atomic number (Z=1..103)
_ELEMENTS = [
    "",  # Z=0 placeholder
    "H", "He", "Li", "Be", "B", "C", "N", "O", "F", "Ne",
    "Na", "Mg", "Al", "Si", "P", "S", "Cl", "Ar", "K", "Ca",
    "Sc", "Ti", "V", "Cr", "Mn", "Fe", "Co", "Ni", "Cu", "Zn",
    "Ga", "Ge", "As", "Se", "Br", "Kr", "Rb", "Sr", "Y", "Zr",
    "Nb", "Mo", "Tc", "Ru", "Rh", "Pd", "Ag", "Cd", "In", "Sn",
    "Sb", "Te", "I", "Xe", "Cs", "Ba", "La", "Ce", "Pr", "Nd",
    "Pm", "Sm", "Eu", "Gd", "Tb", "Dy", "Ho", "Er", "Tm", "Yb",
    "Lu", "Hf", "Ta", "W", "Re", "Os", "Ir", "Pt", "Au", "Hg",
    "Tl", "Pb", "Bi", "Po", "At", "Rn", "Fr", "Ra", "Ac", "Th",
    "Pa", "U", "Np", "Pu", "Am", "Cm", "Bk", "Cf", "Es", "Fm",
    "Md", "No", "Lr",
]
_SYMBOL_TO_Z = {s: i for i, s in enumerate(_ELEMENTS) if s}

# Bondi van-der-Waals radii (Å) extended with consensus values (Alvarez 2013)
# for elements without Bondi values. Indexed by symbol; defaults to 1.7 if missing.
_VDW_RADII = {
    "H": 1.20, "He": 1.40, "Li": 1.82, "Be": 1.53, "B": 1.92, "C": 1.70,
    "N": 1.55, "O": 1.52, "F": 1.47, "Ne": 1.54, "Na": 2.27, "Mg": 1.73,
    "Al": 1.84, "Si": 2.10, "P": 1.80, "S": 1.80, "Cl": 1.75, "Ar": 1.88,
    "K": 2.75, "Ca": 2.31, "Sc": 2.11, "Ti": 1.95, "V": 1.92, "Cr": 1.89,
    "Mn": 1.97, "Fe": 1.94, "Co": 1.92, "Ni": 1.84, "Cu": 1.86, "Zn": 2.10,
    "Ga": 1.87, "Ge": 2.11, "As": 1.85, "Se": 1.90, "Br": 1.83, "Kr": 2.02,
    "Rb": 3.03, "Sr": 2.49, "Y": 2.32, "Zr": 2.23, "Nb": 2.18, "Mo": 2.17,
    "Tc": 2.16, "Ru": 2.13, "Rh": 2.10, "Pd": 2.10, "Ag": 2.11, "Cd": 2.18,
    "In": 1.93, "Sn": 2.17, "Sb": 2.06, "Te": 2.06, "I": 1.98, "Xe": 2.16,
    "Cs": 3.43, "Ba": 2.68, "La": 2.43, "Ce": 2.42, "Pr": 2.40, "Nd": 2.39,
    "Pm": 2.38, "Sm": 2.36, "Eu": 2.35, "Gd": 2.34, "Tb": 2.33, "Dy": 2.31,
    "Ho": 2.30, "Er": 2.29, "Tm": 2.27, "Yb": 2.26, "Lu": 2.24, "Hf": 2.23,
    "Ta": 2.22, "W": 2.18, "Re": 2.16, "Os": 2.16, "Ir": 2.13, "Pt": 2.13,
    "Au": 2.14, "Hg": 2.23, "Tl": 1.96, "Pb": 2.02, "Bi": 2.07,
}

# Covalent radii (Å) — Pyykko 2009 single-bond covalent radii (heavy elements
# already in parse_xyz_topology, repeated here so this script is self-contained).
_COV_RADII = {
    "H": 0.31, "He": 0.28, "Li": 1.28, "Be": 0.96, "B": 0.84, "C": 0.76,
    "N": 0.71, "O": 0.66, "F": 0.57, "Ne": 0.58, "Na": 1.66, "Mg": 1.41,
    "Al": 1.21, "Si": 1.11, "P": 1.07, "S": 1.05, "Cl": 1.02, "Ar": 1.06,
    "K": 2.03, "Ca": 1.76, "Sc": 1.70, "Ti": 1.60, "V": 1.53, "Cr": 1.39,
    "Mn": 1.39, "Fe": 1.32, "Co": 1.26, "Ni": 1.24, "Cu": 1.32, "Zn": 1.22,
    "Ga": 1.22, "Ge": 1.20, "As": 1.19, "Se": 1.20, "Br": 1.20, "Kr": 1.16,
    "Rb": 2.20, "Sr": 1.95, "Y": 1.90, "Zr": 1.75, "Nb": 1.64, "Mo": 1.54,
    "Tc": 1.47, "Ru": 1.46, "Rh": 1.42, "Pd": 1.39, "Ag": 1.45, "Cd": 1.44,
    "In": 1.42, "Sn": 1.39, "Sb": 1.39, "Te": 1.38, "I": 1.39, "Xe": 1.40,
    "Cs": 2.44, "Ba": 2.15, "La": 2.07, "Hf": 1.75, "Ta": 1.70, "W": 1.62,
    "Re": 1.51, "Os": 1.44, "Ir": 1.41, "Pt": 1.36, "Au": 1.36, "Hg": 1.32,
    "Tl": 1.45, "Pb": 1.46, "Bi": 1.48,
}

# Metal atomic numbers (transition metals + main-group metals). NOT element-
# specific — uses Z range. Transition: groups 3-12 (Z=21..30, 39..48, 57..80).
# Actinides: 89..103. Plus main-group metals.
_TRANSITION_Z = set(range(21, 31)) | set(range(39, 49)) | set(range(57, 81))
_ACTINIDE_Z = set(range(89, 104))
_MAIN_GROUP_METAL_Z = {
    3, 11, 19, 37, 55,        # alkali (Li, Na, K, Rb, Cs)
    4, 12, 20, 38, 56,        # alkaline earth (Be, Mg, Ca, Sr, Ba)
    13, 31, 49, 81,           # group 13 metals (Al, Ga, In, Tl)
    50, 82,                   # group 14 metals (Sn, Pb)
    51, 83,                   # group 15 metalloid/metal (Sb, Bi)
    52, 84,                   # heavier group 16 (Te, Po) — borderline
}
_METAL_Z = _TRANSITION_Z | _ACTINIDE_Z | _MAIN_GROUP_METAL_Z


# ---------------------------------------------------------------------------
# XYZ parsing (multi-frame)
# ---------------------------------------------------------------------------

def parse_multiframe_xyz(path: Path) -> Iterator[Tuple[str, List[Tuple[str, float, float, float]]]]:
    """Yield (header, atoms) tuples for each frame in a multi-frame XYZ file."""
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
# Bond inference (consistent with parse_xyz_topology.derive_xyz_bonds)
# ---------------------------------------------------------------------------

def is_metal_symbol(sym: str) -> bool:
    z = _SYMBOL_TO_Z.get(sym)
    return z is not None and z in _METAL_Z


def derive_bonds(atoms: List[Tuple[str, float, float, float]],
                 metal_extra_tol: Optional[float] = None,
                 organic_tol: Optional[float] = None,
                 ) -> List[Tuple[int, int, float]]:
    """Return list of (i, j, d) for atom pairs within bond range."""
    if metal_extra_tol is None:
        metal_extra_tol = _t("bond_tol", "metal_extra", 0.45)
    if organic_tol is None:
        organic_tol = _t("bond_tol", "organic", 0.40)
    n = len(atoms)
    bonds: List[Tuple[int, int, float]] = []
    syms = [a[0] for a in atoms]
    pos = [(a[1], a[2], a[3]) for a in atoms]
    radii = [_COV_RADII.get(s, 1.5) for s in syms]
    is_metal = [is_metal_symbol(s) for s in syms]
    for i in range(n):
        ri, (xi, yi, zi) = radii[i], pos[i]
        mi = is_metal[i]
        for j in range(i + 1, n):
            rj = radii[j]
            xj, yj, zj = pos[j]
            tol = metal_extra_tol if (mi or is_metal[j]) else organic_tol
            d2_max = (ri + rj + tol) ** 2
            dx, dy, dz = xi - xj, yi - yj, zi - zj
            d2 = dx * dx + dy * dy + dz * dz
            if d2 <= d2_max:
                bonds.append((i, j, math.sqrt(d2)))
    return bonds


# ---------------------------------------------------------------------------
# Ligand fragmentation
# ---------------------------------------------------------------------------

def _connected_components(n: int, adjacency: List[List[int]]) -> List[int]:
    """Standard CC labeling. Returns list of component-ids per node, -1 = isolated."""
    comp = [-1] * n
    cid = 0
    for start in range(n):
        if comp[start] != -1:
            continue
        comp[start] = cid
        stack = [start]
        while stack:
            u = stack.pop()
            for v in adjacency[u]:
                if comp[v] == -1:
                    comp[v] = cid
                    stack.append(v)
        cid += 1
    return comp


def smiles_anchored_adjacency(atoms, smi):
    """Ligand adjacency taken from the SMILES graph instead of from geometry, or None.

    Why this exists (2026-07-29).  Fragments were built from GEOMETRIC bond perception, so a ligand
    that TORE apart in the build fell into two connected components -- two "ligands" -- and its own
    intra-ligand clash was then reported as an INTER-ligand one.  Measured: intclash_pair fires on
    81.8 % of systems that carry a torn bond against 30.6 % of the torn-free ones, so a large part of
    the headline 77 % is relabelled intra-defect.

    The SMILES graph cannot tear: it says which atoms BELONG to one ligand regardless of where the
    build put them.  Same principle that fixed the build self-gate (converter_backend's graph anchor)
    and the eye's torn axis (eye_integrity.smiles_bond_graph) -- perceive topology from the graph,
    measure geometry against it.

    Returns per-atom adjacency over the full atom list, or None when the SMILES cannot be grounded on
    this frame (element sequence mismatch), in which case the caller keeps its geometric behaviour.
    """
    if not smi:
        return None
    try:
        import sys as _sys, os as _os
        _t = _os.path.join(_os.path.dirname(_os.path.dirname(_os.path.abspath(__file__))), "tools")
        if _t not in _sys.path:
            _sys.path.insert(0, _t)
        from delfin.weddell.tools.eye_integrity import smiles_bond_graph          # type: ignore
    except Exception:
        return None
    hs, sbonds = smiles_bond_graph(smi)
    if not hs or sbonds is None:
        return None
    syms = [a[0] for a in atoms]
    heavy_idx = [i for i in range(len(syms)) if syms[i] != "H"]
    if [syms[i] for i in heavy_idx] != list(hs):
        return None                                          # identity map invalid -- do not guess
    adj: List[List[int]] = [[] for _ in range(len(atoms))]
    for a, b, is_metal_bond in sbonds:
        if is_metal_bond:
            continue                                         # the coordination sphere is not a ligand bond
        i, j = heavy_idx[a], heavy_idx[b]
        adj[i].append(j)
        adj[j].append(i)
    # Hydrogens are not in the SMILES heavy graph -- attach each to its nearest heavy atom so it
    # travels with its own ligand instead of forming a fragment of its own.
    for i in range(len(atoms)):
        if syms[i] != "H":
            continue
        best, bd2 = None, None
        for j in heavy_idx:
            d2 = ((atoms[i][1] - atoms[j][1]) ** 2 + (atoms[i][2] - atoms[j][2]) ** 2
                  + (atoms[i][3] - atoms[j][3]) ** 2)
            if bd2 is None or d2 < bd2:
                best, bd2 = j, d2
        if best is not None:
            adj[i].append(best)
            adj[best].append(i)
    return adj


def identify_ligand_fragments(
    atoms: List[Tuple[str, float, float, float]],
    bonds: List[Tuple[int, int, float]],
    smi: str = None,
) -> Tuple[List[int], List[int], List[int]]:
    """Cluster atoms into ligand fragments after removing metal-ligand bonds.

    Returns
    -------
    metal_indices : list[int]
        Atom indices of all detected metal atoms.
    fragment_id : list[int]
        Per-atom fragment id (-1 for metal atoms; >=0 for ligand atoms).
    fragment_sizes : list[int]
        Sizes of each ligand fragment by id.
    """
    n = len(atoms)
    syms = [a[0] for a in atoms]
    metal_set = {i for i in range(n) if is_metal_symbol(syms[i])}

    # SMILES-ANCHORED fragments (2026-07-29, env, default OFF).  With the flag set and a groundable
    # SMILES, ligand membership comes from the GRAPH, so a torn ligand stays one ligand and its own
    # clash is no longer relabelled as inter-ligand.  Falls back to geometry whenever the SMILES
    # cannot be grounded, so behaviour is unchanged wherever the anchor is unavailable.
    adj = None
    if os.environ.get("WEDDELL_CLASH_SMILES_FRAGMENTS", "0") == "1":
        adj = smiles_anchored_adjacency(atoms, smi)
    if adj is None:
        # Build adjacency excluding bonds touching any metal atom.
        adj = [[] for _ in range(n)]
        for i, j, _ in bonds:
            if i in metal_set or j in metal_set:
                continue
            adj[i].append(j)
            adj[j].append(i)

    comp = _connected_components(n, adj)

    # Re-label ligand fragments: skip metals, give each ligand-component a
    # contiguous id starting at 0.
    raw_to_lig: Dict[int, int] = {}
    fragment_id = [-1] * n
    sizes: List[int] = []
    for i in range(n):
        if i in metal_set:
            fragment_id[i] = -1
            continue
        raw = comp[i]
        if raw not in raw_to_lig:
            raw_to_lig[raw] = len(raw_to_lig)
            sizes.append(0)
        lid = raw_to_lig[raw]
        fragment_id[i] = lid
        sizes[lid] += 1

    return sorted(metal_set), fragment_id, sizes


# ---------------------------------------------------------------------------
# Inter-ligand clash detection
# ---------------------------------------------------------------------------

def find_inter_ligand_clashes(
    atoms: List[Tuple[str, float, float, float]],
    threshold: Optional[float] = None,
    min_fragment_size: Optional[int] = None,
    smi: Optional[str] = None,
) -> Dict:
    """Detect atom pairs from distinct ligands closer than threshold * sum_vdW.

    Parameters
    ----------
    atoms : list of (sym, x, y, z)
    threshold : float
        Clash threshold; pair is flagged when d / sum_vdW < threshold.
    min_fragment_size : int
        Skip ligand fragments smaller than this many heavy atoms (filters
        spurious singletons from bond-inference noise; default 2 to keep
        small ligands like CN-, H2O, NH3 if they have at least 2 heavy atoms;
        set to 1 to include monatomic ligands like halides).

    Returns
    -------
    dict with keys:
        n_atoms, n_metals, n_ligands, ligand_sizes,
        clashes : list of {atom_a, atom_b, sym_a, sym_b, lig_a, lig_b,
                          d, sum_vdW, ratio}
        n_clashes, worst_ratio, mean_ratio
    """
    if threshold is None:
        threshold = _t("clash", "threshold", 0.85)
    if min_fragment_size is None:
        min_fragment_size = _t("clash", "min_fragment_size", 2)
    n = len(atoms)
    if n < 2:
        return {
            "n_atoms": n, "n_metals": 0, "n_ligands": 0, "ligand_sizes": [],
            "clashes": [], "n_clashes": 0, "worst_ratio": None,
            "mean_ratio": None,
        }
    bonds = derive_bonds(atoms)
    metal_idxs, frag_id, frag_sizes = identify_ligand_fragments(atoms, bonds, smi)

    # Build per-fragment atom lists (only fragments with size >= min_fragment_size).
    n_lig = len(frag_sizes)
    keep_lig = [k for k in range(n_lig) if frag_sizes[k] >= min_fragment_size]
    lig_atoms: Dict[int, List[int]] = {k: [] for k in keep_lig}
    for ai in range(n):
        lid = frag_id[ai]
        if lid in lig_atoms:
            lig_atoms[lid].append(ai)

    # Pairwise clash search (heavy-atom + H, since H clashes also matter).
    syms = [a[0] for a in atoms]
    pos = [(a[1], a[2], a[3]) for a in atoms]
    vdw = [_VDW_RADII.get(s, 1.7) for s in syms]

    # HYDROGEN-BOND exclusion: a polar H (bonded to N/O/F) pointing at an acceptor (N/O/F/S/Cl)
    # at >=1.40 A is a hydrogen bond (N-H...O, O-H...O), NOT a vdW clash — real crystals are full
    # of inter-ligand H-bonds (clean crystals: N-H...O 1.90, O-H...O 1.65).  A buried H (<1.40) is a
    # real clash and stays flagged.  Precompute each H's covalent-parent element once.
    _ACCEPTORS = {"N", "O", "F", "S", "Cl"}
    h_parent = [None] * n
    for ai in range(n):
        if syms[ai] != "H":
            continue
        best_d2 = 1.35 * 1.35; pe = None
        xa, ya, za = pos[ai]
        for k in range(n):
            if k == ai or syms[k] == "H":
                continue
            dk2 = (xa - pos[k][0]) ** 2 + (ya - pos[k][1]) ** 2 + (za - pos[k][2]) ** 2
            if dk2 < best_d2:
                best_d2 = dk2; pe = syms[k]
        h_parent[ai] = pe

    def _is_hbond(a, b, d):
        if d < 1.40:
            return False
        for h, acc in ((a, b), (b, a)):
            if syms[h] == "H" and h_parent[h] in ("N", "O", "F") and syms[acc] in _ACCEPTORS:
                return True
        return False

    # CIS-DONOR exclusion: two donors coordinated to the SAME metal are CIS (not two clashing
    # ligands) — the metal-removed ligand partition puts them in different fragments, so cis M-C
    # carbons (clean crystals: Mo-C/Mo-C 2.32, Cr-C/Cr-C 2.35) look inter-ligand.  Precompute each
    # atom's coordinated metals (within 2.95 A) and skip pairs that share one.
    _COORD_MAX = 2.95
    coord_m = [set() for _ in range(n)]
    for ai in range(n):
        # include H (was skipped): a metal-coordinated H (terminal/agostic M-H, or an H riding a
        # coordinated donor) is CIS to that metal's other ligands, so an H...C(O) contact to a cis
        # carbonyl on the SAME metal is an intramolecular cis arrangement, not an inter-ligand packing
        # clash (a Mo crystal: Cp-H...CO on Mo).  coord_m[H] lets _is_cis_donor exclude it -- FP audit 2026-07-15.
        xa, ya, za = pos[ai]
        for mi in metal_idxs:
            if mi == ai:
                continue
            dm2 = (xa - pos[mi][0]) ** 2 + (ya - pos[mi][1]) ** 2 + (za - pos[mi][2]) ** 2
            if dm2 < _COORD_MAX * _COORD_MAX:
                coord_m[ai].add(mi)

    def _is_cis_donor(a, b):
        return bool(coord_m[a] & coord_m[b])

    clashes: List[Dict] = []
    ratios: List[float] = []

    keep_lig_sorted = sorted(lig_atoms.keys())
    for ii in range(len(keep_lig_sorted)):
        li = keep_lig_sorted[ii]
        atoms_i = lig_atoms[li]
        for jj in range(ii + 1, len(keep_lig_sorted)):
            lj = keep_lig_sorted[jj]
            atoms_j = lig_atoms[lj]
            for a in atoms_i:
                xa, ya, za = pos[a]
                ra = vdw[a]
                for b in atoms_j:
                    xb, yb, zb = pos[b]
                    sum_v = ra + vdw[b]
                    thr_d = threshold * sum_v
                    dx, dy, dz = xa - xb, ya - yb, za - zb
                    d2 = dx * dx + dy * dy + dz * dz
                    if d2 < thr_d * thr_d:
                        d = math.sqrt(d2)
                        if _is_hbond(a, b, d):     # inter-ligand H-bond, not a clash
                            continue
                        if _is_cis_donor(a, b):    # two donors on the same metal (cis), not a clash
                            continue
                        ratio = d / sum_v
                        clashes.append({
                            "atom_a": a, "atom_b": b,
                            "sym_a": syms[a], "sym_b": syms[b],
                            "lig_a": li, "lig_b": lj,
                            "d": round(d, 3), "sum_vdW": round(sum_v, 3),
                            "ratio": round(ratio, 3),
                        })
                        ratios.append(ratio)

    clashes.sort(key=lambda c: c["ratio"])  # worst first

    return {
        "n_atoms": n,
        "n_metals": len(metal_idxs),
        "metal_idxs": metal_idxs,
        "n_ligands": len(keep_lig),
        "ligand_sizes": [frag_sizes[k] for k in keep_lig],
        "clashes": clashes,
        "n_clashes": len(clashes),
        "worst_ratio": min(ratios) if ratios else None,
        "mean_ratio": (sum(ratios) / len(ratios)) if ratios else None,
    }


# ---------------------------------------------------------------------------
# Archive scanning
# ---------------------------------------------------------------------------

def scan_xyz_file(path: Path, threshold: float, output_jsonl=None) -> Dict:
    """Scan all frames of one XYZ file."""
    n_frames = 0
    n_frames_clash = 0
    total_clashes = 0
    worst_ratio_overall: Optional[float] = None
    per_frame_records: List[Dict] = []
    for header, atoms in parse_multiframe_xyz(path):
        n_frames += 1
        rep = find_inter_ligand_clashes(atoms, threshold=threshold)
        if rep["n_clashes"] > 0:
            n_frames_clash += 1
            total_clashes += rep["n_clashes"]
            wr = rep["worst_ratio"]
            if wr is not None and (worst_ratio_overall is None or wr < worst_ratio_overall):
                worst_ratio_overall = wr
            rec = {
                "file": path.name,
                "header": header,
                "n_clashes": rep["n_clashes"],
                "n_ligands": rep["n_ligands"],
                "worst_ratio": rep["worst_ratio"],
                "clashes": rep["clashes"][:10],  # cap to top-10 per frame
            }
            per_frame_records.append(rec)
            if output_jsonl is not None:
                output_jsonl.write(json.dumps(rec) + "\n")
    return {
        "file": path.name,
        "n_frames": n_frames,
        "n_frames_clash": n_frames_clash,
        "total_clashes": total_clashes,
        "worst_ratio": worst_ratio_overall,
        "frac_frames_clash": (n_frames_clash / n_frames) if n_frames else 0.0,
        "records": per_frame_records,
    }


def scan_archive(arch_dir: Path, threshold: float, output_path: Optional[Path] = None) -> Dict:
    files = sorted(f for f in arch_dir.glob("*.xyz") if f.stat().st_size > 0)
    n_files = len(files)
    n_frames_total = 0
    n_frames_clash_total = 0
    n_clashes_total = 0
    n_files_clash = 0
    worst_ratio_overall: Optional[float] = None
    per_file: List[Tuple[str, int, int, float]] = []

    out_fh = open(output_path, "w") if output_path else None
    try:
        for f in files:
            rep = scan_xyz_file(f, threshold=threshold, output_jsonl=out_fh)
            n_frames_total += rep["n_frames"]
            n_frames_clash_total += rep["n_frames_clash"]
            n_clashes_total += rep["total_clashes"]
            if rep["total_clashes"] > 0:
                n_files_clash += 1
                wr = rep["worst_ratio"]
                if wr is not None and (worst_ratio_overall is None or wr < worst_ratio_overall):
                    worst_ratio_overall = wr
                per_file.append((f.name, rep["total_clashes"], rep["n_frames_clash"],
                                 rep["worst_ratio"] if rep["worst_ratio"] is not None else 1.0))
    finally:
        if out_fh is not None:
            out_fh.close()

    per_file.sort(key=lambda r: (r[1], -r[3]), reverse=True)
    return {
        "archive": str(arch_dir),
        "threshold": threshold,
        "n_files": n_files,
        "n_files_clash": n_files_clash,
        "pct_files_clash": round(100.0 * n_files_clash / max(1, n_files), 2),
        "n_frames_total": n_frames_total,
        "n_frames_clash": n_frames_clash_total,
        "pct_frames_clash": round(100.0 * n_frames_clash_total / max(1, n_frames_total), 2),
        "n_clashes_total": n_clashes_total,
        "clashes_per_1k_frames": round(1000.0 * n_clashes_total / max(1, n_frames_total), 3),
        "worst_ratio": worst_ratio_overall,
        "top_offenders": per_file[:10],
        "jsonl_path": str(output_path) if output_path else None,
    }


# ---------------------------------------------------------------------------
# CLI
# ---------------------------------------------------------------------------

def main() -> int:
    ap = argparse.ArgumentParser(
        description="Detect inter-ligand atom-atom clashes (universal).",
    )
    ap.add_argument("targets", nargs="+",
                    help="One or more archive directories or single XYZ files.")
    ap.add_argument("--threshold", type=float,
                    default=_t("clash", "threshold", 0.85),
                    help="Flag pair when d / sum_vdW < threshold "
                         "(default 0.85, YAML-overridable).")
    ap.add_argument("--output", type=str, default=None,
                    help="Write per-frame JSONL records to this path.")
    args = ap.parse_args()

    out_path = Path(args.output) if args.output else None
    rows: List[Dict] = []
    for tgt in args.targets:
        p = Path(tgt)
        if p.is_dir():
            # If multiple archives + single output, append per-archive suffix.
            if out_path and len(args.targets) > 1:
                arch_out = out_path.parent / f"{out_path.stem}_{p.name}{out_path.suffix}"
            else:
                arch_out = out_path
            rows.append(scan_archive(p, threshold=args.threshold, output_path=arch_out))
        elif p.is_file():
            out_fh = open(out_path, "w") if out_path else None
            try:
                rep = scan_xyz_file(p, threshold=args.threshold, output_jsonl=out_fh)
            finally:
                if out_fh is not None:
                    out_fh.close()
            rows.append({
                "archive": str(p),
                "threshold": args.threshold,
                "n_files": 1,
                "n_files_clash": 1 if rep["total_clashes"] > 0 else 0,
                "pct_files_clash": 100.0 if rep["total_clashes"] > 0 else 0.0,
                "n_frames_total": rep["n_frames"],
                "n_frames_clash": rep["n_frames_clash"],
                "pct_frames_clash": round(100.0 * rep["n_frames_clash"] / max(1, rep["n_frames"]), 2),
                "n_clashes_total": rep["total_clashes"],
                "clashes_per_1k_frames": round(1000.0 * rep["total_clashes"] / max(1, rep["n_frames"]), 3),
                "worst_ratio": rep["worst_ratio"],
                "top_offenders": [(p.name, rep["total_clashes"], rep["n_frames_clash"],
                                   rep["worst_ratio"] if rep["worst_ratio"] is not None else 1.0)],
                "jsonl_path": str(out_path) if out_path else None,
            })
        else:
            print(f"WARN: skip {tgt} (not a file or directory)", file=sys.stderr)

    print(f"\n{'archive':<55} {'files':>6} {'%files':>8} {'%frames':>8} "
          f"{'clash/1k_frames':>16} {'worst_ratio':>13}")
    for r in rows:
        wr = r["worst_ratio"]
        wr_s = f"{wr:.3f}" if wr is not None else "n/a"
        print(f"{Path(r['archive']).name:<55} {r['n_files']:>6} "
              f"{r['pct_files_clash']:>7.2f}% {r['pct_frames_clash']:>7.2f}% "
              f"{r['clashes_per_1k_frames']:>16.3f} {wr_s:>13}")

    print()
    for r in rows:
        if r["top_offenders"]:
            print(f"=== {Path(r['archive']).name} top-10 offenders ===")
            for name, n_cl, n_fr, wr in r["top_offenders"]:
                print(f"  {name:<60} {n_cl:>4} clashes / {n_fr:>4} frames / worst_ratio={wr:.3f}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
