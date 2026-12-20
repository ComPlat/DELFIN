#!/usr/bin/env python
"""find_bridging_hapticity.py — Bridging-Mode + Hapticity-Drift +
Cyclometallation + Chelate-Geometry detector.

Read-only: parses <archive>/<run>/<file>.xyz, expects
`commit=... smi=<LABEL> ...` headers, and looks up the SMILES via the
configured SMILES pool file (WEDDELL_SMILES_POOL) the
same way find_topology_loss.py does.

Per file the following four detection layers are emitted:

1. **Bridging-mode**  μ¹/μ²/μ³/μ⁴/...
   For every donor-atom (heavy non-metal that is XYZ-bonded to ≥1 metal)
   we count how many distinct metal centres it contacts (covalent-radius
   * 1.30).  μ²/μ³ donors are reported individually.  Expectation comes
   from SMILES connectivity (count distinct metal neighbours).

2. **Hapticity-drift**
   For every η-block (≥3 contiguous metal-bonded carbons forming a
   ring, sourced from RDKit's ring perception on the SMILES graph) we
   count the metal-carbon contacts at frame 0 and at frame N-1.  Drop
   in count = drift.  Sandwich rings are flagged but not penalised when
   both rings remain ≥ η³.

3. **Cyclometallation**
   For every metal that has a M-C bond to an aryl C, we walk the
   aryl ring and check whether any other ring atom (one bond away in
   the ring) carries a directly-bonded heteroatom that is itself
   M-bonded — i.e. the canonical 5-ring metallacycle M-Cα-Cβ-Z-X-M.

4. **Chelate-ring geometry**
   For every pair of donors of the same ligand fragment that both
   bind the same metal, we walk the shortest connecting heavy-atom
   path (excluding the metal) and report ring size, bite angle
   D-M-D, ring conformation (planar/envelope/half-chair/twist/chair/
   boat) using a Cremer–Pople-style puckering amplitude Q.  Expected
   ranges:
     5-ring (en): 78-85°
     6-ring (acac/dien): 88-95°

Output format
-------------
  JSONL — one JSON object per file with keys:
    file, header, n_metals, smiles, error,
    bridging[],   (donor_idx, n_metals, metal_indices, mode, expected)
    hapticity_drift[],  (ring_atoms, expected_eta, observed_eta_frame0,
                         observed_eta_final, drift)
    cyclometallation[], (metal_idx, ortho_C_idx, ring_atoms[5])
    chelates[],   (donor1_idx, donor2_idx, ring_size, bite_angle,
                   ring_conformation, puckering_Q)
"""
from __future__ import annotations

import argparse
import json
import math
import os
import re
import sys
from collections import Counter, defaultdict, deque
from itertools import combinations
from pathlib import Path
from typing import Dict, Iterator, List, Optional, Tuple

from delfin.weddell import _config
from delfin.weddell.detectors._frame_invariant import (
    invariant_smallest_eigvec as _frame_invariant_eigvec,
)

try:
    from rdkit import Chem
    from rdkit import RDLogger
    RDLogger.DisableLog("rdApp.*")
except ImportError:
    print("ERROR: RDKit required (pip install rdkit)", file=sys.stderr)
    sys.exit(2)


# ----------------------------------------------------------------------
#  Constants (Pauling-derived covalent radii + metal set, kept consistent
#  with find_topology_loss.py so detector results compose cleanly.)
# ----------------------------------------------------------------------

_COV_RADII: Dict[str, float] = {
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

METAL_SET = {
    "Sc", "Ti", "V", "Cr", "Mn", "Fe", "Co", "Ni", "Cu", "Zn",
    "Y", "Zr", "Nb", "Mo", "Tc", "Ru", "Rh", "Pd", "Ag", "Cd",
    "La", "Hf", "Ta", "W", "Re", "Os", "Ir", "Pt", "Au", "Hg",
    "Al", "Ga", "In", "Tl", "Sn", "Pb", "Bi",
    "Li", "Na", "K", "Rb", "Cs", "Be", "Mg", "Ca", "Sr", "Ba",
}

_BOND_TOL_ORG = 0.40
_BOND_TOL_METAL = 0.55
_HAPTO_FACTOR = 1.30  # bonded if d <= (r_a + r_b) * 1.30 — used for
                       # bridging + hapticity counts.  Slightly tighter
                       # than topology because we want crisp counts.

# --- Calibration-YAML wiring (canonical: config/detector_thresholds.yaml) ----
# Detector name: "bridging_hapticity"
# YAML key map (metric -> stat-key inside a pair-slot):
#   hapto_factor    / "*":      p_high (-> _HAPTO_FACTOR override, default 1.30)
#   bite_angle_norm / "ring5":  p_low/p_high (-> 78/95)
#   bite_angle_norm / "ring6":  p_low/p_high (-> 82/100)
import sys as _sys
from pathlib import Path as _Path
_sys.path.insert(0, str(_Path(__file__).resolve().parent))

def _runtime_thresholds(metric: str) -> dict:
    """Returns YAML-overrides for this detector+metric, or {} if no YAML."""
    from delfin.weddell.detectors.calibration_framework import load_runtime_thresholds_for  # noqa: E402
    return load_runtime_thresholds_for("bridging_hapticity", metric)

def _t(metric: str, key: str, default):
    """Get threshold: YAML wins if present, else default."""
    return _runtime_thresholds(metric).get(key, default)

_MU_NAME = {1: "mu1", 2: "mu2", 3: "mu3", 4: "mu4", 5: "mu5", 6: "mu6"}


# ----------------------------------------------------------------------
#  XYZ + pool I/O
# ----------------------------------------------------------------------

def parse_multiframe_xyz(path: Path) -> Iterator[Tuple[str, List[Tuple[str, float, float, float]]]]:
    """Yield (header, [(elem, x, y, z), ...]) per frame."""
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
                atoms.append((parts[0], float(parts[1]),
                              float(parts[2]), float(parts[3])))
            except ValueError:
                continue
        if len(atoms) == natoms:
            yield header, atoms
        i += 2 + natoms


def _sanitize(s: str) -> str:
    return re.sub(r"[^A-Za-z0-9]", "_", s)


def load_pool(pool_files: List[Path]) -> Dict[str, str]:
    out: Dict[str, str] = {}
    for pf in pool_files:
        if not pf.exists():
            continue
        for line in pf.read_text().splitlines():
            if "|" not in line:
                continue
            label, smi = line.split("|", 1)
            label, smi = label.strip(), smi.strip()
            if not label or not smi:
                continue
            key = _sanitize(label)
            if key not in out:
                out[key] = smi
            if label not in out:
                out[label] = smi
    return out


def label_from_filename(fname: str) -> str:
    stem = fname[:-4] if fname.endswith(".xyz") else fname
    return _sanitize(stem)


def label_from_header(header: str) -> Optional[str]:
    m = re.search(r"smi=([^ \t]+)", header)
    if not m:
        return None
    return _sanitize(m.group(1))


# ----------------------------------------------------------------------
#  XYZ-graph helpers (heavy-atom, covalent-radius based)
# ----------------------------------------------------------------------

def build_xyz_graph(atoms: List[Tuple[str, float, float, float]],
                    factor_metal: float = _HAPTO_FACTOR,
                    factor_org: float = _HAPTO_FACTOR
                    ) -> Tuple[List[int], Dict[int, List[int]]]:
    """Return (heavy_atom_indices, adjacency in HEAVY-INDEX space).

    The adjacency dict's keys are the HEAVY indices (0..n_heavy-1) so it
    matches the heavy_syms / heavy_pos arrays used elsewhere in this
    module.
    """
    heavy: List[Tuple[int, str, float, float, float]] = [
        (i, s, x, y, z) for i, (s, x, y, z) in enumerate(atoms) if s != "H"
    ]
    n = len(heavy)
    adj: Dict[int, List[int]] = defaultdict(list)
    for i in range(n):
        _, si, xi, yi, zi = heavy[i]
        ri = _COV_RADII.get(si, 1.5)
        is_mi = si in METAL_SET
        for j in range(i + 1, n):
            _, sj, xj, yj, zj = heavy[j]
            rj = _COV_RADII.get(sj, 1.5)
            is_mj = sj in METAL_SET
            d = math.sqrt((xi - xj) ** 2 + (yi - yj) ** 2 + (zi - zj) ** 2)
            cutoff = (ri + rj) * (factor_metal if (is_mi or is_mj) else factor_org)
            if d <= cutoff:
                adj[i].append(j)
                adj[j].append(i)
    return [t[0] for t in heavy], adj


# ----------------------------------------------------------------------
#  SMILES helpers
# ----------------------------------------------------------------------

def _smi_heavy(mol) -> Tuple[List[int], Dict[int, int], List[str]]:
    """Return (heavy_smi_indices, smi_idx -> heavy_local_idx, heavy_syms)."""
    heavy_smi: List[int] = []
    heavy_syms: List[str] = []
    smi_to_local: Dict[int, int] = {}
    for atom in mol.GetAtoms():
        if atom.GetAtomicNum() <= 1:
            continue
        smi_to_local[atom.GetIdx()] = len(heavy_smi)
        heavy_smi.append(atom.GetIdx())
        heavy_syms.append(atom.GetSymbol())
    return heavy_smi, smi_to_local, heavy_syms


def map_smiles_to_xyz_heavy(mol, xyz_heavy_syms: List[str]
                            ) -> Optional[List[int]]:
    """Map SMILES-heavy-local-idx -> XYZ-heavy-local-idx by element-wise
    symbol matching (preserves rdkit canonical order vs xyz order).
    Returns None if counts don't match.
    """
    smi_heavy, smi_to_local, smi_syms = _smi_heavy(mol)

    sym_to_smi: Dict[str, List[int]] = defaultdict(list)
    for li, sym in enumerate(smi_syms):
        sym_to_smi[sym].append(li)
    sym_to_xyz: Dict[str, List[int]] = defaultdict(list)
    for li, sym in enumerate(xyz_heavy_syms):
        sym_to_xyz[sym].append(li)

    if set(sym_to_smi) != set(sym_to_xyz):
        return None
    for sym, smi_idxs in sym_to_smi.items():
        if len(smi_idxs) != len(sym_to_xyz[sym]):
            return None

    smi_to_xyz: List[int] = [-1] * len(smi_heavy)
    for sym, smi_idxs in sym_to_smi.items():
        for si, xi in zip(smi_idxs, sym_to_xyz[sym]):
            smi_to_xyz[si] = xi
    return smi_to_xyz


# ----------------------------------------------------------------------
#  1) Bridging-mode detection
# ----------------------------------------------------------------------

def detect_bridging(heavy_syms: List[str], adj: Dict[int, List[int]],
                    xyz_pos: List[Tuple[float, float, float]]
                    ) -> Tuple[List[Dict], int]:
    """Per donor (heavy non-metal with ≥1 metal neighbour) report n_metals.

    Returns (records, n_metals_total).
    """
    metal_idxs = [i for i, s in enumerate(heavy_syms) if s in METAL_SET]
    n_metals = len(metal_idxs)
    records: List[Dict] = []
    for i, sym in enumerate(heavy_syms):
        if sym in METAL_SET:
            continue
        m_nbrs = [j for j in adj.get(i, []) if heavy_syms[j] in METAL_SET]
        if not m_nbrs:
            continue
        if len(m_nbrs) >= 2:  # μ²+ are interesting; μ¹ is the norm
            records.append({
                "donor_idx": i,
                "donor_sym": sym,
                "n_metals": len(m_nbrs),
                "metal_indices": sorted(m_nbrs),
                "mode": _MU_NAME.get(len(m_nbrs), f"mu{len(m_nbrs)}"),
            })
    return records, n_metals


def expected_bridging_from_smiles(mol, smi_to_xyz: List[int]
                                   ) -> Dict[int, int]:
    """Returns smi_local_idx -> n_metal_neighbours (from SMILES graph)."""
    smi_heavy, smi_to_local, smi_syms = _smi_heavy(mol)
    out: Dict[int, int] = {}
    for atom in mol.GetAtoms():
        if atom.GetAtomicNum() <= 1:
            continue
        li = smi_to_local[atom.GetIdx()]
        if smi_syms[li] in METAL_SET:
            continue
        m_nbrs = [n for n in atom.GetNeighbors()
                  if n.GetSymbol() in METAL_SET]
        if m_nbrs:
            out[li] = len(set(n.GetIdx() for n in m_nbrs))
    return out


# ----------------------------------------------------------------------
#  2) Hapticity-drift
# ----------------------------------------------------------------------

def find_smiles_hapto_blocks(mol) -> List[Tuple[int, List[int]]]:
    """Find η-blocks per metal: contiguous metal-bonded C atoms ≥ 3.

    Connectivity = C-C bonds in SMILES (NOT through the metal).  No
    SSSR/ring-info dependency — many of our SMILES strings encode the
    arene as bonded C+ chain whose SSSR returns 3-membered metal-loops
    instead of the 6-arene; relying on SSSR misses those.

    Returns [(metal_smi_idx, [c_smi_idx, ...]), ...].
    """
    blocks: List[Tuple[int, List[int]]] = []
    for atom in mol.GetAtoms():
        if atom.GetSymbol() not in METAL_SET:
            continue
        m_idx = atom.GetIdx()
        c_neighbors = [n.GetIdx() for n in atom.GetNeighbors()
                       if n.GetAtomicNum() == 6]
        if len(c_neighbors) < 3:
            continue
        # Connected components (carbon-carbon edges, NOT through the metal)
        adj: Dict[int, set] = defaultdict(set)
        for ci in c_neighbors:
            for cj in c_neighbors:
                if ci == cj:
                    continue
                if mol.GetBondBetweenAtoms(ci, cj) is not None:
                    adj[ci].add(cj)
        visited: set = set()
        for ci in c_neighbors:
            if ci in visited:
                continue
            queue = [ci]
            comp: set = set()
            while queue:
                u = queue.pop()
                if u in visited:
                    continue
                visited.add(u)
                comp.add(u)
                for v in adj.get(u, set()):
                    if v not in visited:
                        queue.append(v)
            if len(comp) >= 3:
                blocks.append((m_idx, sorted(comp)))
    return blocks


def count_metal_contacts(metal_xyz_idx: int, ring_xyz_idxs: List[int],
                         heavy_pos: List[Tuple[float, float, float]],
                         heavy_syms: List[str]) -> int:
    """How many ring carbons sit within (r_M + r_C) * 1.30 of the metal."""
    sm = heavy_syms[metal_xyz_idx]
    rm = _COV_RADII.get(sm, 1.5)
    mx, my, mz = heavy_pos[metal_xyz_idx]
    n = 0
    for ci in ring_xyz_idxs:
        sc = heavy_syms[ci]
        rc = _COV_RADII.get(sc, 1.5)
        cx, cy, cz = heavy_pos[ci]
        d = math.sqrt((mx - cx) ** 2 + (my - cy) ** 2 + (mz - cz) ** 2)
        _hf = _t("hapto_factor", "*", {}).get("p_high", _HAPTO_FACTOR)
        if d <= (rm + rc) * _hf:
            n += 1
    return n


def detect_hapticity_drift(mol,
                           smi_to_xyz: List[int],
                           heavy_syms_first: List[str],
                           heavy_pos_first: List[Tuple[float, float, float]],
                           heavy_syms_last: List[str],
                           heavy_pos_last: List[Tuple[float, float, float]],
                           ) -> List[Dict]:
    """Compare frame-0 and frame-N hapticity counts per η-block."""
    blocks = find_smiles_hapto_blocks(mol)
    records: List[Dict] = []
    smi_heavy, smi_to_local, _ = _smi_heavy(mol)
    for m_smi_idx, c_smi_idxs in blocks:
        m_local = smi_to_local.get(m_smi_idx, -1)
        if m_local < 0:
            continue
        m_xyz = smi_to_xyz[m_local]
        c_xyzs: List[int] = []
        for csi in c_smi_idxs:
            cl = smi_to_local.get(csi, -1)
            if cl < 0:
                continue
            cx = smi_to_xyz[cl]
            if cx >= 0:
                c_xyzs.append(cx)
        if m_xyz < 0 or not c_xyzs:
            continue
        n_eta_expected = len(c_smi_idxs)
        n_first = count_metal_contacts(m_xyz, c_xyzs,
                                       heavy_pos_first, heavy_syms_first)
        n_last = count_metal_contacts(m_xyz, c_xyzs,
                                      heavy_pos_last, heavy_syms_last)
        drift = n_last - n_first
        records.append({
            "ring_atoms": c_xyzs,
            "metal_idx": m_xyz,
            "expected_eta": n_eta_expected,
            "observed_eta_frame0": n_first,
            "observed_eta_final": n_last,
            "drift": drift,
            "is_drift": (drift != 0)
                        or (n_first < n_eta_expected)
                        or (n_last < n_eta_expected),
            # Localization: which expected ring atoms lost contact
            "lost_atoms_final": [
                ci for ci in c_xyzs
                if _atom_lost_contact(m_xyz, ci, heavy_pos_last, heavy_syms_last)
            ],
        })
    return records


def _atom_lost_contact(m_xyz: int, c_xyz: int,
                       heavy_pos: List[Tuple[float, float, float]],
                       heavy_syms: List[str]) -> bool:
    sm, sc = heavy_syms[m_xyz], heavy_syms[c_xyz]
    rm = _COV_RADII.get(sm, 1.5)
    rc = _COV_RADII.get(sc, 1.5)
    mx, my, mz = heavy_pos[m_xyz]
    cx, cy, cz = heavy_pos[c_xyz]
    d = math.sqrt((mx - cx) ** 2 + (my - cy) ** 2 + (mz - cz) ** 2)
    _hf = _t("hapto_factor", "*", {}).get("p_high", _HAPTO_FACTOR)
    return d > (rm + rc) * _hf


# ----------------------------------------------------------------------
#  3) Cyclometallation detection
# ----------------------------------------------------------------------

def detect_cyclometallation(heavy_syms: List[str],
                            adj: Dict[int, List[int]]
                            ) -> List[Dict]:
    """Find canonical 5-ring metallacycle:  M-Cα-Cβ-Z-X-M.

    Algorithm: for every metal atom M and every carbon Cα that M binds,
    walk the carbon ring (Cα ∈ aromatic ring) and look for the
    1-step-ortho carbon Cβ.  Cβ in turn must connect to some Z (typical:
    N, O, P, C) which connects to a heteroatom X that is itself bonded
    to the same metal M.  We require the closure path length to be 5
    (yielding a 5-membered metallacycle).

    η-block carbons (aryl/Cp where ≥3 ring carbons all bond the same
    metal) are excluded as Cα — the metal coordinates the whole ring,
    not a single sigma-bonded ortho-CH.
    """
    records: List[Dict] = []
    metal_idxs = [i for i, s in enumerate(heavy_syms) if s in METAL_SET]
    # For each metal, identify its η-block carbon set in XYZ space.
    eta_block: Dict[int, set] = defaultdict(set)
    for m in metal_idxs:
        c_nb = [c for c in adj.get(m, []) if heavy_syms[c] == "C"]
        if len(c_nb) < 3:
            continue
        # Build C-C connectivity (no metal edges)
        sub_adj: Dict[int, set] = defaultdict(set)
        for ci in c_nb:
            for cj in c_nb:
                if ci != cj and cj in adj.get(ci, []):
                    sub_adj[ci].add(cj)
        # Connected components ≥ 3 → η-block
        seen_c: set = set()
        for ci in c_nb:
            if ci in seen_c:
                continue
            stack = [ci]
            comp: set = set()
            while stack:
                u = stack.pop()
                if u in seen_c:
                    continue
                seen_c.add(u)
                comp.add(u)
                for v in sub_adj.get(u, set()):
                    if v not in seen_c:
                        stack.append(v)
            if len(comp) >= 3:
                eta_block[m] |= comp
    seen: set = set()
    HET = ("N", "O", "P", "S")
    for m in metal_idxs:
        c_neighbors = [c for c in adj.get(m, [])
                       if heavy_syms[c] == "C"
                       and c not in eta_block.get(m, set())]
        for c_alpha in c_neighbors:
            # Cα should be aryl-like: ≥2 carbon neighbours (sp2 chain).
            c_alpha_c_nbrs = [n for n in adj.get(c_alpha, [])
                              if heavy_syms[n] == "C" and n not in metal_idxs]
            if len(c_alpha_c_nbrs) < 2:
                continue
            for c_beta in c_alpha_c_nbrs:
                if c_beta == m or c_beta in metal_idxs:
                    continue
                # Cβ should have a HETEROatom neighbour Z (the canonical
                # cyclometallation has e.g. -CH=N- or -CH-O- linking
                # the aryl back to the metal).
                for z in adj.get(c_beta, []):
                    if z in (c_alpha, m) or z in metal_idxs:
                        continue
                    if heavy_syms[z] not in HET:
                        continue
                    # 4-ring: M-Cα-Cβ-Z-M
                    if m in adj.get(z, []):
                        ring_atoms = [m, c_alpha, c_beta, z]
                        key = tuple(sorted(ring_atoms))
                        if key not in seen:
                            seen.add(key)
                            records.append({
                                "metal_idx": m,
                                "ortho_C_idx": c_alpha,
                                "ring_atoms": ring_atoms + [m],
                                "ring_size": 4,
                            })
                    # 5-ring: M-Cα-Cβ-Z-X-M
                    for y in adj.get(z, []):
                        if y in (c_beta, m, c_alpha):
                            continue
                        if y in metal_idxs:
                            continue
                        if heavy_syms[y] not in HET + ("C",):
                            continue
                        if m in adj.get(y, []):
                            ring_atoms = [m, c_alpha, c_beta, z, y]
                            key = tuple(sorted(ring_atoms))
                            if key in seen:
                                continue
                            seen.add(key)
                            records.append({
                                "metal_idx": m,
                                "ortho_C_idx": c_alpha,
                                "ring_atoms": ring_atoms + [m],
                                "ring_size": 5,
                            })
    return records


# ----------------------------------------------------------------------
#  4) Chelate-ring geometry
# ----------------------------------------------------------------------

def _shortest_path(adj: Dict[int, List[int]], src: int, dst: int,
                   forbid: set) -> Optional[List[int]]:
    """BFS shortest path in adj from src to dst, never visiting `forbid`."""
    if src == dst:
        return [src]
    q = deque([(src, [src])])
    visited = {src}
    while q:
        u, path = q.popleft()
        for v in adj.get(u, []):
            if v in visited or v in forbid:
                continue
            if v == dst:
                return path + [v]
            visited.add(v)
            q.append((v, path + [v]))
    return None


def _angle_deg(p_a: Tuple[float, float, float],
               p_b: Tuple[float, float, float],
               p_c: Tuple[float, float, float]) -> float:
    ax, ay, az = p_a
    bx, by, bz = p_b
    cx, cy, cz = p_c
    vx1, vy1, vz1 = ax - bx, ay - by, az - bz
    vx2, vy2, vz2 = cx - bx, cy - by, cz - bz
    n1 = math.sqrt(vx1 * vx1 + vy1 * vy1 + vz1 * vz1)
    n2 = math.sqrt(vx2 * vx2 + vy2 * vy2 + vz2 * vz2)
    if n1 < 1e-9 or n2 < 1e-9:
        return 0.0
    cos = (vx1 * vx2 + vy1 * vy2 + vz1 * vz2) / (n1 * n2)
    cos = max(-1.0, min(1.0, cos))
    return math.degrees(math.acos(cos))


def _planarity_oop_max(ring_pos: List[Tuple[float, float, float]]) -> float:
    """Max out-of-plane deviation (Å) for a ring described by 3D coords.

    Plane = best-fit plane through points (Procrustes-style via SVD).
    """
    n = len(ring_pos)
    if n < 4:
        return 0.0
    cx = sum(p[0] for p in ring_pos) / n
    cy = sum(p[1] for p in ring_pos) / n
    cz = sum(p[2] for p in ring_pos) / n
    # Centred coords
    pts = [(p[0] - cx, p[1] - cy, p[2] - cz) for p in ring_pos]
    # 3x3 covariance
    xx = sum(p[0] * p[0] for p in pts)
    yy = sum(p[1] * p[1] for p in pts)
    zz = sum(p[2] * p[2] for p in pts)
    xy = sum(p[0] * p[1] for p in pts)
    xz = sum(p[0] * p[2] for p in pts)
    yz = sum(p[1] * p[2] for p in pts)
    # Plane normal = eigvector of smallest eigenvalue of covariance.
    # Use power-iteration on (trace*I - cov) as a 3x3-symmetric heuristic.
    # For robustness (numpy not strictly required, but the upstream
    # detectors use it) we delegate to a tiny manual SVD via jacobi-like
    # updates on the 3x3 matrix.
    cov = [[xx, xy, xz], [xy, yy, yz], [xz, yz, zz]]
    if os.environ.get("WEDDELL2_ORIENT_INVARIANT", "0") == "1":
        # WEDDELL2 W29: invariant smallest-eigenvector (centred covariance, eigh,
        # canonical sign); the Cardano fallback below returns the absolute z axis.
        nx, ny, nz = _frame_invariant_eigvec(cov)
        norm = math.sqrt(nx * nx + ny * ny + nz * nz) or 1.0
        nx, ny, nz = nx / norm, ny / norm, nz / norm
        return max(abs(nx * p[0] + ny * p[1] + nz * p[2]) for p in pts)
    nx, ny, nz = _smallest_eigvec_3x3(cov)
    norm = math.sqrt(nx * nx + ny * ny + nz * nz) or 1.0
    nx, ny, nz = nx / norm, ny / norm, nz / norm
    return max(abs(nx * p[0] + ny * p[1] + nz * p[2]) for p in pts)


def _smallest_eigvec_3x3(m: List[List[float]]) -> Tuple[float, float, float]:
    """Tiny 3x3 symmetric eigvector for smallest eigenvalue.

    Uses Cardano-style closed form for a 3x3 symmetric matrix.  Pure
    Python — avoids numpy dependency for puckering math.
    """
    a, b, c = m[0]
    _, d, e = m[1]
    _, _, f = m[2]
    # Characteristic polynomial: λ^3 - p1 λ^2 + p2 λ - p3 = 0
    p1 = a + d + f
    p2 = a * d + a * f + d * f - b * b - c * c - e * e
    p3 = a * (d * f - e * e) - b * (b * f - c * e) + c * (b * e - c * d)
    # Solve via Cardano
    # Convert to depressed cubic y^3 + py + q = 0 with λ = y + p1/3
    p = p2 - p1 * p1 / 3.0
    q = (2 * p1 ** 3) / 27.0 - (p1 * p2) / 3.0 + p3
    disc = (q / 2.0) ** 2 + (p / 3.0) ** 3
    eigs: List[float] = []
    if disc > 1e-12:
        # Single real root + complex pair — degenerate, fallback to
        # smallest-trace direction
        return 0.0, 0.0, 1.0
    # Three real roots via trig form
    r = math.sqrt(max(-(p / 3.0) ** 3, 0.0))
    if r < 1e-12:
        eigs = [p1 / 3.0] * 3
    else:
        cos_arg = max(-1.0, min(1.0, -q / (2.0 * r)))
        phi = math.acos(cos_arg) / 3.0
        m_amp = 2.0 * (r ** (1.0 / 3.0))
        for k in range(3):
            yk = m_amp * math.cos(phi - 2.0 * math.pi * k / 3.0)
            eigs.append(yk + p1 / 3.0)
    eigs.sort()
    lam = eigs[0]
    # Solve (M - lam*I) v = 0; find a non-trivial null direction
    aa = a - lam
    dd = d - lam
    ff = f - lam
    # Cross product of two rows usually gives the null vector
    # row0 = (aa, b, c), row1 = (b, dd, e)
    nx = b * e - c * dd
    ny = c * b - aa * e
    nz = aa * dd - b * b
    if abs(nx) + abs(ny) + abs(nz) < 1e-9:
        # row0 x row2
        nx = b * f - c * e
        ny = c * c - aa * f
        nz = aa * e - b * c
    if abs(nx) + abs(ny) + abs(nz) < 1e-9:
        return 0.0, 0.0, 1.0
    return nx, ny, nz


def _ring_conformation(ring_size: int, oop_max: float) -> str:
    """Heuristic ring-conformation classification from max-OOP deviation."""
    if oop_max <= 0.10:
        return "planar"
    if ring_size == 5:
        return "envelope" if oop_max <= 0.50 else "twist"
    if ring_size == 6:
        if oop_max <= 0.30:
            return "half-chair"
        return "chair" if oop_max <= 0.70 else "boat"
    return "puckered" if oop_max <= 0.50 else "twist"


def _puckering_amplitude_Q(ring_pos: List[Tuple[float, float, float]]
                           ) -> float:
    """Cremer–Pople puckering amplitude Q (Å).

    Q = sqrt( sum_j z_j**2 ), where z_j is each atom's signed distance
    to the best-fit plane through the ring centroid.
    """
    n = len(ring_pos)
    if n < 4:
        return 0.0
    cx = sum(p[0] for p in ring_pos) / n
    cy = sum(p[1] for p in ring_pos) / n
    cz = sum(p[2] for p in ring_pos) / n
    pts = [(p[0] - cx, p[1] - cy, p[2] - cz) for p in ring_pos]
    xx = sum(p[0] * p[0] for p in pts)
    yy = sum(p[1] * p[1] for p in pts)
    zz = sum(p[2] * p[2] for p in pts)
    xy = sum(p[0] * p[1] for p in pts)
    xz = sum(p[0] * p[2] for p in pts)
    yz = sum(p[1] * p[2] for p in pts)
    cov = [[xx, xy, xz], [xy, yy, yz], [xz, yz, zz]]
    nx, ny, nz = _smallest_eigvec_3x3(cov)
    nrm = math.sqrt(nx * nx + ny * ny + nz * nz) or 1.0
    nx, ny, nz = nx / nrm, ny / nrm, nz / nrm
    sq = sum((nx * p[0] + ny * p[1] + nz * p[2]) ** 2 for p in pts)
    return math.sqrt(sq)


def detect_chelates(mol,
                    smi_to_xyz: List[int],
                    heavy_syms: List[str],
                    heavy_pos: List[Tuple[float, float, float]],
                    adj_xyz: Dict[int, List[int]]
                    ) -> List[Dict]:
    """For every (D1, D2) donor pair from the same SMILES fragment that
    both bind the same metal, walk the SMILES heavy-graph to determine
    the chelate ring size, then measure bite-angle and Cremer–Pople Q.

    η-block donors are skipped — donors that belong to a multi-C
    contiguous metal-contact set (η²+ alkene/Cp/arene) are NOT chelate
    donors in the classical sense; counting M-C-C-M as a "3-ring
    chelate" would over-fire on every η-block edge.
    """
    smi_heavy, smi_to_local, smi_syms = _smi_heavy(mol)

    # Mark all SMILES-local atoms that participate in an η-block (per
    # metal).  Used to filter chelate donor pairs.
    eta_block_atoms_by_metal: Dict[int, set] = defaultdict(set)
    for m_smi, c_smis in find_smiles_hapto_blocks(mol):
        m_li = smi_to_local.get(m_smi, -1)
        if m_li < 0:
            continue
        for c_smi in c_smis:
            cl = smi_to_local.get(c_smi, -1)
            if cl >= 0:
                eta_block_atoms_by_metal[m_li].add(cl)

    # Build SMILES adjacency among heavy atoms (excluding metal edges so
    # the path stays in the ligand fragment).
    smi_adj: Dict[int, List[int]] = defaultdict(list)
    for bond in mol.GetBonds():
        a = bond.GetBeginAtom()
        b = bond.GetEndAtom()
        if a.GetAtomicNum() <= 1 or b.GetAtomicNum() <= 1:
            continue
        sa, sb = a.GetSymbol(), b.GetSymbol()
        if sa in METAL_SET or sb in METAL_SET:
            continue
        la = smi_to_local[a.GetIdx()]
        lb = smi_to_local[b.GetIdx()]
        smi_adj[la].append(lb)
        smi_adj[lb].append(la)

    # Per-metal donor list (SMILES level)
    metal_donors: Dict[int, List[int]] = defaultdict(list)  # m_smi -> [d_smi]
    for atom in mol.GetAtoms():
        if atom.GetSymbol() not in METAL_SET:
            continue
        m_li = smi_to_local[atom.GetIdx()]
        for n in atom.GetNeighbors():
            if n.GetAtomicNum() <= 1:
                continue
            if n.GetSymbol() in METAL_SET:
                continue
            d_li = smi_to_local[n.GetIdx()]
            metal_donors[m_li].append(d_li)

    records: List[Dict] = []
    for m_li, donors in metal_donors.items():
        if len(donors) < 2:
            continue
        m_xyz = smi_to_xyz[m_li] if m_li < len(smi_to_xyz) else -1
        if m_xyz < 0:
            continue
        eta_set = eta_block_atoms_by_metal.get(m_li, set())
        for d1, d2 in combinations(sorted(set(donors)), 2):
            # Skip pairs where BOTH donors belong to the same η-block
            # (that's an η-edge, not a classical chelate).
            if d1 in eta_set and d2 in eta_set:
                continue
            # SMILES-level shortest path (without going through any metal)
            forbid = {m_li}
            # also forbid OTHER metals
            for li, sym in enumerate(smi_syms):
                if sym in METAL_SET and li != m_li:
                    forbid.add(li)
            path = _shortest_path(smi_adj, d1, d2, forbid)
            if path is None or len(path) < 2:
                continue
            ring_size = len(path) + 1  # +1 for the metal closure
            if ring_size < 4:
                # 3-ring (M-C-C-M) is an η-edge, not a real chelate
                continue
            # Map the ring atoms to XYZ
            ring_xyz: List[int] = [m_xyz]
            for li in path:
                xi = smi_to_xyz[li] if li < len(smi_to_xyz) else -1
                if xi < 0:
                    ring_xyz = []
                    break
                ring_xyz.append(xi)
            if not ring_xyz:
                continue
            d1_xyz, d2_xyz = ring_xyz[1], ring_xyz[-1]
            # Bite-angle
            bite = _angle_deg(heavy_pos[d1_xyz], heavy_pos[m_xyz],
                              heavy_pos[d2_xyz])
            # Verify the ring is XYZ-bonded all the way (otherwise it's
            # not a real ring in this geometry)
            ring_intact = True
            for i in range(len(ring_xyz) - 1):
                if ring_xyz[i + 1] not in adj_xyz.get(ring_xyz[i], []):
                    ring_intact = False
                    break
            if ring_intact and ring_xyz[-1] not in adj_xyz.get(ring_xyz[0], []):
                ring_intact = False
            ring_pos = [heavy_pos[xi] for xi in ring_xyz]
            oop = _planarity_oop_max(ring_pos)
            Q = _puckering_amplitude_Q(ring_pos)
            conf = _ring_conformation(ring_size, oop)
            # Bite-angle norm flags
            bite_ok = None
            if ring_size == 5:
                _r5 = _t("bite_angle_norm", "ring5", {})
                _r5_lo = _r5.get("p_low", 78.0)
                _r5_hi = _r5.get("p_high", 95.0)
                bite_ok = (_r5_lo <= bite <= _r5_hi)  # widened around 78-85 norm
            elif ring_size == 6:
                _r6 = _t("bite_angle_norm", "ring6", {})
                _r6_lo = _r6.get("p_low", 82.0)
                _r6_hi = _r6.get("p_high", 100.0)
                bite_ok = (_r6_lo <= bite <= _r6_hi)  # widened around 88-95 norm
            records.append({
                "donor1_idx": d1_xyz,
                "donor2_idx": d2_xyz,
                "metal_idx": m_xyz,
                "ring_size": ring_size,
                "ring_atoms": ring_xyz,
                "ring_intact": ring_intact,
                "bite_angle": round(bite, 2),
                "bite_in_norm": bite_ok,
                "ring_conformation": conf,
                "ring_planarity_oop_A": round(oop, 3),
                "puckering_Q_A": round(Q, 3),
            })
    return records


# ----------------------------------------------------------------------
#  Per-file orchestration
# ----------------------------------------------------------------------

def analyse_file(path: Path, lookup: Dict[str, str]) -> List[Dict]:
    """Return list of JSONL-ready dicts (one per file frame, plus an
    aggregated drift record across frame 0 vs frame N-1)."""
    frames = list(parse_multiframe_xyz(path))
    if not frames:
        return [{"file": path.name, "error": "no frames"}]

    # SMILES lookup: try header smi=, then filename
    header0 = frames[0][0]
    smi: Optional[str] = None
    lab_h = label_from_header(header0)
    if lab_h:
        smi = lookup.get(lab_h)
    if smi is None:
        smi = lookup.get(label_from_filename(path.name))
    if smi is None:
        return [{"file": path.name, "header": header0,
                 "error": "smiles not found"}]

    try:
        mol = Chem.MolFromSmiles(smi, sanitize=False)
        if mol is None:
            return [{"file": path.name, "header": header0,
                     "smiles": smi, "error": "smiles parse failed"}]
        Chem.SanitizeMol(mol, sanitizeOps=Chem.SANITIZE_SETAROMATICITY
                         | Chem.SANITIZE_SETHYBRIDIZATION
                         | Chem.SANITIZE_SYMMRINGS)
    except Exception as exc:
        return [{"file": path.name, "header": header0, "smiles": smi,
                 "error": f"smiles sanitize failed: {exc}"}]

    out_rows: List[Dict] = []
    # Build frame-0 / frame-N-1 references for hapticity-drift
    h0_atoms = frames[0][1]
    hN_atoms = frames[-1][1]

    # Helper for one frame's heavy structures
    _hf_runtime = _t("hapto_factor", "*", {}).get("p_high", _HAPTO_FACTOR)
    def per_frame(atoms):
        heavy_idxs, adj = build_xyz_graph(
            atoms, factor_metal=_hf_runtime, factor_org=_hf_runtime)
        heavy_syms = [atoms[i][0] for i in heavy_idxs]
        heavy_pos = [(atoms[i][1], atoms[i][2], atoms[i][3])
                     for i in heavy_idxs]
        return heavy_syms, heavy_pos, adj

    syms0, pos0, adj0 = per_frame(h0_atoms)
    symsN, posN, adjN = per_frame(hN_atoms)

    # SMILES-to-XYZ index map — derived from frame 0 (consistent across
    # frames because the atom order in the file is fixed).
    smi_to_xyz = map_smiles_to_xyz_heavy(mol, syms0)
    if smi_to_xyz is None:
        return [{"file": path.name, "header": header0, "smiles": smi,
                 "error": "smi→xyz heavy-symbol map failed"}]

    # Per-frame analysis
    for fidx, (header, atoms) in enumerate(frames):
        syms, pos, adj = per_frame(atoms)
        bridging, n_metals = detect_bridging(syms, adj, pos)
        cyclo = detect_cyclometallation(syms, adj)
        chel = detect_chelates(mol, smi_to_xyz, syms, pos, adj)

        # Hapticity-drift only computed once (frame 0 vs final), but
        # we still emit per-frame hapticity counts so callers can
        # compute drift differently if needed.
        if fidx == 0:
            hapto_drift = detect_hapticity_drift(
                mol, smi_to_xyz,
                syms0, pos0, symsN, posN,
            )
        else:
            hapto_drift = []

        # Sandwich-class detection: if 2+ η-blocks both ≥ 3 in frame 0
        # and ≥ 3 in final frame → not "drift" even if exact count
        # differs by 1
        sandwich = False
        eta_first = [r["observed_eta_frame0"] for r in hapto_drift]
        eta_final = [r["observed_eta_final"] for r in hapto_drift]
        if (sum(1 for v in eta_first if v >= 3) >= 2
                and sum(1 for v in eta_final if v >= 3) >= 2):
            sandwich = True
            for r in hapto_drift:
                # Mark drift as benign for sandwich rings
                if r["observed_eta_final"] >= 3:
                    r["is_drift"] = False

        out_rows.append({
            "file": path.name,
            "frame_idx": fidx,
            "n_frames": len(frames),
            "header": header,
            "smiles": smi,
            "n_metals": n_metals,
            "n_atoms_heavy": len(syms),
            "bridging": bridging,
            "hapticity_drift": hapto_drift,
            "sandwich_class": sandwich,
            "cyclometallation": cyclo,
            "chelates": chel,
        })
    return out_rows


# ----------------------------------------------------------------------
#  CLI
# ----------------------------------------------------------------------

def scan_archive(archive: Path, lookup: Dict[str, str], output: Path,
                 sample: int = 0, rng_seed: int = 0
                 ) -> Dict[str, int]:
    files = sorted(archive.glob("*.xyz"))
    files = [f for f in files if f.stat().st_size > 0]
    if sample and sample < len(files):
        import random
        rng = random.Random(rng_seed)
        files = rng.sample(files, sample)

    n_files = 0
    n_unmapped = 0
    n_bridging_frames = 0
    n_drift_frames = 0
    n_cyclo_frames = 0
    n_chel_frames = 0
    bridging_modes: Counter = Counter()
    chel_ring_sizes: Counter = Counter()

    output.parent.mkdir(parents=True, exist_ok=True)
    with output.open("w") as out:
        for f in files:
            rows = analyse_file(f, lookup)
            for row in rows:
                out.write(json.dumps(row) + "\n")
                if "error" in row:
                    if row["error"].startswith("smiles") or "no frames" in row["error"]:
                        n_unmapped += 1
                    continue
                n_files += 1
                if row.get("bridging"):
                    n_bridging_frames += 1
                    for b in row["bridging"]:
                        bridging_modes[b["mode"]] += 1
                if any(r.get("is_drift") for r in row.get("hapticity_drift", [])):
                    n_drift_frames += 1
                if row.get("cyclometallation"):
                    n_cyclo_frames += 1
                if row.get("chelates"):
                    n_chel_frames += 1
                    for c in row["chelates"]:
                        chel_ring_sizes[c["ring_size"]] += 1

    return {
        "n_files_or_frames_scanned": n_files,
        "n_files_unmapped": n_unmapped,
        "n_frames_with_bridging": n_bridging_frames,
        "n_frames_with_hapto_drift": n_drift_frames,
        "n_frames_with_cyclometallation": n_cyclo_frames,
        "n_frames_with_chelates": n_chel_frames,
        "bridging_modes": dict(bridging_modes),
        "chelate_ring_sizes": dict(chel_ring_sizes),
        "jsonl_path": str(output),
    }


def main() -> int:
    ap = argparse.ArgumentParser(
        description="Bridging-mode + Hapticity-drift + Cyclometallation + "
                    "Chelate-geometry detector")
    ap.add_argument("archive", help="<archive>/<run> directory")
    ap.add_argument("--output", "-o", required=True,
                    help="Output JSONL path")
    ap.add_argument("--sample", type=int, default=0,
                    help="Random-sample N files (default: all)")
    ap.add_argument("--seed", type=int, default=0)
    ap.add_argument("--pool-files", default="",
                    help="Comma-separated SMILES pool files (LABEL|SMILES)")
    args = ap.parse_args()

    # The SMILES pool file is configured through delfin.weddell._config (WEDDELL_SMILES_POOL).
    _pool = _config.smiles_pool()
    default_pools = [Path(_pool)] if _pool else []
    pool_files = ([Path(p) for p in args.pool_files.split(",")]
                  if args.pool_files else default_pools)
    if not pool_files:
        print("ERROR: no SMILES pool file: pass --pool-files or set WEDDELL_SMILES_POOL",
              file=sys.stderr)
        return 2
    lookup = load_pool(pool_files)
    print(f"loaded {len(lookup)} label->SMILES mappings", file=sys.stderr)

    archive = Path(args.archive)
    if not archive.is_dir():
        print(f"ERROR: {archive} is not a directory", file=sys.stderr)
        return 2

    stats = scan_archive(archive, lookup, Path(args.output),
                         sample=args.sample, rng_seed=args.seed)
    print(json.dumps(stats, indent=2))
    return 0


if __name__ == "__main__":
    sys.exit(main())
