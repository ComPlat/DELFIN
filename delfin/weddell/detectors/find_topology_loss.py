#!/usr/bin/env python
"""Topology-Preservation detector — measures whether output XYZ preserves the
SMILES-implied heavy-atom connectivity graph.

Universal: covalent-radius-based bond inference, no SMILES/refcode hardcodes.

Per-frame metrics
-----------------
- n_bonds_expected (heavy-atom bonds from SMILES, excluding M-L)
- n_bonds_observed (heavy-atom bonds from XYZ via covalent-radius)
- n_bonds_missing  (SMILES element-pair-multiset entries not seen in XYZ)
- n_bonds_extra    (XYZ pairs not in SMILES expectation)
- n_M_L_bonds_expected (metal-ligand bonds from SMILES)
- n_M_L_bonds_observed (M-X within 1.10 x (r_M + r_X) cutoff in XYZ)
- topology_match  (bool: bonds_missing == 0 AND M_L_intactness == 1.0)
- M_L_intactness  (n_M_L_observed / n_M_L_expected)

CLI
---
    python find_topology_loss.py <archive_dir> [<archive_dir> ...] \
        [--sample N] [--seed S] [--pool-files file1,file2]
"""
from __future__ import annotations

import argparse
import json
import math
import os
import random
import re
import sys
from collections import Counter, defaultdict
from pathlib import Path
from typing import Dict, List, Optional, Tuple

try:
    from rdkit import Chem
    from rdkit import RDLogger
    RDLogger.DisableLog("rdApp.*")
except ImportError:
    print("ERROR: RDKit required (pip install rdkit)", file=sys.stderr)
    sys.exit(2)

# Calibration-framework hook: detectors read overrides from
# config/detector_thresholds.yaml when present; default values are preserved
# when YAML is absent or lacks the corresponding key (backwards-compat).
_SCRIPTS_DIR = Path(__file__).resolve().parent
from delfin.weddell.detectors.calibration_framework import load_runtime_thresholds_for  # noqa: E402
from delfin.weddell import _config  # noqa: E402


def _runtime_thresholds(metric: str, chemistry_class: Optional[str] = None) -> dict:
    return load_runtime_thresholds_for("topology_loss", metric, chemistry_class)


def _t(metric: str, key: str, default, chemistry_class: Optional[str] = None):
    """Look up a scalar override in the canonical YAML.

    The YAML parser stores entries as
        detectors.<name>.<metric>.pair_thresholds["<key>"]: {"value": v, ...}
    so we accept either a scalar value, a dict with a 'value' field, or
    fall through to the default.

    When `chemistry_class` is provided, per-class overrides
    (`<key>.by_class.<class>`) win over flat global entries.
    """
    val = _runtime_thresholds(metric, chemistry_class).get(key, default)
    if isinstance(val, dict):
        if "value" in val:
            return val["value"]
        return default
    return val


# Pauling-derived covalent radii (Å)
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

# Atomic numbers 21-30, 39-48, 57, 72-80 + main-group metals (B, Al, Ga, In, Tl,
# Sn, Pb, Bi) + alkali/alkaline-earth.  Z=21..30, 39..48, 57, 72..80 covered by
# element symbols; we keep a string set to align with the XYZ symbol lookup.
_METALS = {
    "Sc", "Ti", "V", "Cr", "Mn", "Fe", "Co", "Ni", "Cu", "Zn",
    "Y", "Zr", "Nb", "Mo", "Tc", "Ru", "Rh", "Pd", "Ag", "Cd",
    "La", "Hf", "Ta", "W", "Re", "Os", "Ir", "Pt", "Au", "Hg",
    "Al", "Ga", "In", "Tl", "Sn", "Pb", "Bi",
    "Li", "Na", "K", "Rb", "Cs", "Be", "Mg", "Ca", "Sr", "Ba",
}

# Distance cutoff for considering a M-X contact a coordinative bond.
# Slightly more permissive than organic bonds because dative bonds stretch.
# YAML-overridable: detectors.topology_loss.bond_tol.{organic,metal}
_BOND_TOL_ORG = _t("bond_tol", "organic", 0.40)
_BOND_TOL_METAL = _t("bond_tol", "metal", 0.55)
# Absolute coordinate-bond ceiling for M-L (2026-07-07, clean-CCDC FP root fix).
# Dative M-L bonds are LONG: a Zn-O(triflate) = 2.51 A, Cu-O(triflate/aqua) 2.4-2.7 A,
# nitrate/sulfonate/weak-N donors reach ~2.9 A.  With only the additive tol (r_M+r_X+0.55
# ~= 2.43 A for Zn-O) these REAL coordinate bonds read as "M-L bond lost" -> topoloss fired
# on PERFECT crystals (a Zn-triflate crystal with Zn-O 2.51, a Cu-O one).  A metal contact within this ceiling
# IS a coordinate bond.  Same 2.95 A the sibling find_geometry_faults uses (COORD_MAX) =>
# the two detectors share one coordinate model.  A donor BEYOND this is genuinely lost
# (topoloss still fires); the SMILES-aware mdbreak catches strong-donor STRETCH separately.
_COORD_MAX_ABS = 2.95
# Routed through the crystal-tables register (cod-reg-2412/cr4-ml)
from delfin.crystaltables import table as _ct_table  # noqa: E402
_COORD_MAX_ABS = _ct_table("find_topology_loss._COORD_MAX_ABS", _COORD_MAX_ABS, generator=None, source="CSD-legacy", what="coordinate bond absolute cut")


def parse_multiframe_xyz(path: Path):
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
                atoms.append((parts[0], float(parts[1]), float(parts[2]), float(parts[3])))
            except ValueError:
                continue
        if len(atoms) == natoms:
            yield header, atoms
        i += 2 + natoms


def _sanitize(s: str) -> str:
    """Match the archive's filename sanitization: () -> _, keep [-A-Za-z0-9_]."""
    return re.sub(r"[^A-Za-z0-9]", "_", s)


def load_pool(pool_files: List[Path]) -> Dict[str, str]:
    """Build lookup: sanitized-label -> SMILES.

    Pool format per line: LABEL|SMILES.
    """
    out: Dict[str, str] = {}
    for pf in pool_files:
        if not pf.exists():
            continue
        for line in pf.read_text().splitlines():
            if "|" not in line:
                continue
            label, smi = line.split("|", 1)
            label = label.strip()
            smi = smi.strip()
            if not label or not smi:
                continue
            key = _sanitize(label)
            if key not in out:
                out[key] = smi
            # Also try original label as alternate key
            if label not in out:
                out[label] = smi
    return out


def label_from_filename(fname: str) -> str:
    """Strip .xyz then sanitize."""
    stem = fname[:-4] if fname.endswith(".xyz") else fname
    return _sanitize(stem)


def label_from_header(header: str) -> Optional[str]:
    """Extract `smi=<LABEL>` token from the XYZ comment line.

    Returns the sanitized label or None if not found.  Note: in this archive,
    `smi=` actually carries the LABEL (not the canonical SMILES string).
    """
    m = re.search(r"smi=([^ \t]+)", header)
    if not m:
        return None
    return _sanitize(m.group(1))


def smiles_topology(smi: str) -> Optional[Dict]:
    """Build expected topology from SMILES.

    Returns dict with:
      heavy_syms: list of element symbols (RDKit canonical heavy-atom order)
      heavy_pairs: Counter[(sym_a, sym_b)] for heavy-heavy bonds excluding metal
      ml_pairs: Counter[(metal_sym, donor_sym)] for metal-heavy bonds
      n_bonds_expected: sum(heavy_pairs.values())
      n_M_L_bonds_expected: sum(ml_pairs.values())
    """
    try:
        mol = Chem.MolFromSmiles(smi, sanitize=False)
        if mol is None:
            return None
    except Exception:
        return None

    heavy_idx_to_local: Dict[int, int] = {}
    heavy_syms: List[str] = []
    for atom in mol.GetAtoms():
        if atom.GetAtomicNum() > 1:
            heavy_idx_to_local[atom.GetIdx()] = len(heavy_syms)
            heavy_syms.append(atom.GetSymbol())

    heavy_pairs: Counter = Counter()
    ml_pairs: Counter = Counter()
    for bond in mol.GetBonds():
        a, b = bond.GetBeginAtomIdx(), bond.GetEndAtomIdx()
        if a not in heavy_idx_to_local or b not in heavy_idx_to_local:
            continue
        sa = mol.GetAtomWithIdx(a).GetSymbol()
        sb = mol.GetAtomWithIdx(b).GetSymbol()
        is_ma = sa in _METALS
        is_mb = sb in _METALS
        if is_ma and is_mb:
            # M-M bonds: count as M_L for accounting (rare)
            ml_pairs[tuple(sorted([sa, sb]))] += 1
        elif is_ma or is_mb:
            metal = sa if is_ma else sb
            donor = sb if is_ma else sa
            ml_pairs[(metal, donor)] += 1
        else:
            heavy_pairs[tuple(sorted([sa, sb]))] += 1

    return {
        "heavy_syms": heavy_syms,
        "heavy_pairs": heavy_pairs,
        "ml_pairs": ml_pairs,
        "n_bonds_expected": sum(heavy_pairs.values()),
        "n_M_L_bonds_expected": sum(ml_pairs.values()),
    }


def xyz_topology(atoms: List[Tuple[str, float, float, float]]) -> Dict:
    """Derive heavy-atom topology from XYZ.

    Returns dict:
      heavy_pairs: Counter[(sym_a, sym_b)] for heavy-heavy bonds excluding M-X
      ml_pairs:    Counter[(metal_sym, donor_sym)] for metal-X contacts
    """
    heavy: List[Tuple[str, float, float, float]] = [a for a in atoms if a[0] != "H"]
    n = len(heavy)
    heavy_pairs: Counter = Counter()
    ml_pairs: Counter = Counter()
    for i in range(n):
        sym_i, xi, yi, zi = heavy[i]
        ri = _COV_RADII.get(sym_i, 1.5)
        is_mi = sym_i in _METALS
        for j in range(i + 1, n):
            sym_j, xj, yj, zj = heavy[j]
            rj = _COV_RADII.get(sym_j, 1.5)
            is_mj = sym_j in _METALS
            is_ml = is_mi or is_mj
            d = math.sqrt((xi - xj) ** 2 + (yi - yj) ** 2 + (zi - zj) ** 2)
            # M-L uses an absolute coordinate ceiling (long dative bonds); heavy-heavy stays covalent.
            cutoff = max(ri + rj + _BOND_TOL_METAL, _COORD_MAX_ABS) if is_ml else (ri + rj + _BOND_TOL_ORG)
            if d <= cutoff:
                if is_mi and is_mj:
                    ml_pairs[tuple(sorted([sym_i, sym_j]))] += 1
                elif is_mi or is_mj:
                    metal = sym_i if is_mi else sym_j
                    donor = sym_j if is_mi else sym_i
                    ml_pairs[(metal, donor)] += 1
                else:
                    heavy_pairs[tuple(sorted([sym_i, sym_j]))] += 1
    return {"heavy_pairs": heavy_pairs, "ml_pairs": ml_pairs}


def compare_topology(smi_topo: Dict, xyz_topo: Dict) -> Dict:
    """Compute per-frame metrics."""
    sp = smi_topo["heavy_pairs"]
    xp = xyz_topo["heavy_pairs"]
    sm = smi_topo["ml_pairs"]
    xm = xyz_topo["ml_pairs"]

    # Heavy-atom bond multiset comparison
    n_missing = 0
    n_extra = 0
    for key in set(sp) | set(xp):
        diff = sp.get(key, 0) - xp.get(key, 0)
        if diff > 0:
            n_missing += diff
        elif diff < 0:
            n_extra += -diff

    # M-L bond multiset comparison
    n_ml_missing = 0
    n_ml_extra = 0
    for key in set(sm) | set(xm):
        diff = sm.get(key, 0) - xm.get(key, 0)
        if diff > 0:
            n_ml_missing += diff
        elif diff < 0:
            n_ml_extra += -diff

    n_bonds_expected = smi_topo["n_bonds_expected"]
    n_bonds_observed = sum(xp.values())
    n_ml_expected = smi_topo["n_M_L_bonds_expected"]
    n_ml_observed = sum(xm.values())

    if n_ml_expected > 0:
        ml_intactness = min(n_ml_observed, n_ml_expected) / n_ml_expected
        # Reduce intactness if observed M-L pair-multiset deviates from expected
        if n_ml_missing > 0:
            ml_intactness = max(0.0, 1.0 - n_ml_missing / n_ml_expected)
    else:
        ml_intactness = 1.0 if n_ml_observed == 0 else 0.0

    topology_match = (n_missing == 0 and n_ml_missing == 0
                      and n_extra == 0 and n_ml_extra == 0)

    # ---- New metrics (Iter-15 expansion) ----
    # 1. Isomorphism score: |intersection| / |union| over (sym_a, sym_b)
    #    multiset.  Robust to small over- or under-perception that bond-count
    #    matches don't catch.  Combined for heavy + M-L.
    inter_size = 0
    union_size = 0
    for key in set(sp) | set(xp):
        inter_size += min(sp.get(key, 0), xp.get(key, 0))
        union_size += max(sp.get(key, 0), xp.get(key, 0))
    for key in set(sm) | set(xm):
        inter_size += min(sm.get(key, 0), xm.get(key, 0))
        union_size += max(sm.get(key, 0), xm.get(key, 0))
    iso_score = (inter_size / union_size) if union_size > 0 else 1.0

    return {
        "n_bonds_expected": n_bonds_expected,
        "n_bonds_observed": n_bonds_observed,
        "n_bonds_missing": n_missing,
        "n_bonds_extra": n_extra,
        "n_M_L_bonds_expected": n_ml_expected,
        "n_M_L_bonds_observed": n_ml_observed,
        "n_M_L_bonds_missing": n_ml_missing,
        "n_M_L_bonds_extra": n_ml_extra,
        "M_L_intactness": round(ml_intactness, 4),
        "topology_match": topology_match,
        "iso_score": round(iso_score, 4),
    }


def count_detached_donors(atoms: List[Tuple[str, float, float, float]],
                           detach_factor: Optional[float] = None,
                           reference_intact_factor: Optional[float] = None,
                           chemistry_class: Optional[str] = None,
                           ) -> int:
    """Count donors that have d > detach_factor * sigma_r_cov from the
    nearest metal in the molecule.

    Donor identification (universal): an atom is treated as a "donor
    candidate" if it is the closest non-metal heavy atom along its
    1st-shell M-direction — i.e. it is bonded to the metal in *some*
    plausible coordination geometry — AND its actual distance now
    exceeds detach_factor * sigma_r_cov.

    Concretely: for each non-metal non-H atom we check its nearest
    metal; if d_min ≤ reference_intact_factor * sigma it is intact (not
    counted), if reference_intact_factor*sigma < d_min ≤ detach_factor*
    sigma it is "stretched but bonded" (not counted), if d_min >
    detach_factor*sigma but it is in the *first donor shell*
    (i.e. d_min ≤ 3.0 Å absolute) it is counted as detached.

    Returns 0 if no metal in the frame.
    """
    if detach_factor is None:
        detach_factor = _t("detach", "detach_factor", 1.5, chemistry_class)
    if reference_intact_factor is None:
        reference_intact_factor = _t("detach", "reference_intact_factor", 1.30,
                                      chemistry_class)
    metal_idxs = [i for i, a in enumerate(atoms) if a[0] in _METALS]
    if not metal_idxs:
        return 0
    n_detached = 0
    for i, (sym, x, y, z) in enumerate(atoms):
        if sym == "H" or sym in _METALS:
            continue
        r_d = _COV_RADII.get(sym, 1.5)
        d_min = float("inf")
        sigma_min = 0.0
        for mi in metal_idxs:
            ms, mx, my, mz = atoms[mi]
            r_m = _COV_RADII.get(ms, 1.5)
            d = math.sqrt((x - mx) ** 2 + (y - my) ** 2 + (z - mz) ** 2)
            if d < d_min:
                d_min = d
                sigma_min = r_d + r_m
        # Tight: only flag atoms in 1st donor shell (≤ 3.0 Å absolute)
        # whose d > detach_factor*sigma.  This is the geometric
        # signature of a "broken M-D bond": the atom was in donor range
        # but is now stretched beyond the threshold.
        if (d_min <= 3.0 and d_min > detach_factor * sigma_min):
            n_detached += 1
    return n_detached


def per_fragment_topology(atoms: List[Tuple[str, float, float, float]]) -> Dict:
    """Group heavy-atom atoms into connected components (excluding M-X
    contacts) and report per-fragment bond count.

    Returns:
        n_fragments, sizes (list of fragment heavy-atom counts).

    Useful to detect ligand fragmentation / disintegration that is not
    caught by total bond-count.
    """
    heavy = [(i, a) for i, a in enumerate(atoms) if a[0] != "H"]
    n = len(heavy)
    if n == 0:
        return {"n_fragments": 0, "sizes": []}
    # Build adjacency excluding M-X (we want LIGAND fragments)
    parent = list(range(n))

    def find(x):
        while parent[x] != x:
            parent[x] = parent[parent[x]]
            x = parent[x]
        return x

    def union(a, b):
        ra, rb = find(a), find(b)
        if ra != rb:
            parent[ra] = rb

    for i in range(n):
        idx_i, (sym_i, xi, yi, zi) = heavy[i]
        if sym_i in _METALS:
            continue
        ri = _COV_RADII.get(sym_i, 1.5)
        for j in range(i + 1, n):
            idx_j, (sym_j, xj, yj, zj) = heavy[j]
            if sym_j in _METALS:
                continue
            rj = _COV_RADII.get(sym_j, 1.5)
            d = math.sqrt((xi - xj) ** 2 + (yi - yj) ** 2 + (zi - zj) ** 2)
            if d <= (ri + rj + _BOND_TOL_ORG):
                union(i, j)
    # Group into clusters
    clusters: Dict[int, List[int]] = defaultdict(list)
    for i in range(n):
        # skip metals from sizes (they are typically singleton anyway)
        if heavy[i][1][0] in _METALS:
            continue
        clusters[find(i)].append(i)
    sizes = sorted([len(v) for v in clusters.values()], reverse=True)
    return {"n_fragments": len(sizes), "sizes": sizes}


_CLASS_PREFIX_RE = re.compile(r"^(0?\d{1,3}|D\d+|X\d+)")


# Universal d-block + f-block + heavy main-group symbols treated as "metal"
_CHEM_METAL_SYMBOLS = frozenset({
    "Sc", "Ti", "V", "Cr", "Mn", "Fe", "Co", "Ni", "Cu", "Zn",
    "Y", "Zr", "Nb", "Mo", "Tc", "Ru", "Rh", "Pd", "Ag", "Cd",
    "Hf", "Ta", "W", "Re", "Os", "Ir", "Pt", "Au", "Hg",
    "La", "Ce", "Pr", "Nd", "Pm", "Sm", "Eu", "Gd", "Tb", "Dy",
    "Ho", "Er", "Tm", "Yb", "Lu",
    "Ac", "Th", "Pa", "U", "Np", "Pu",
    "Al", "Ga", "In", "Sn", "Tl", "Pb", "Bi",
})
_SMI_BRACKET_RE = re.compile(r"\[([A-Z][a-z]?)[^\]]*\]")
_RING_DIGITS_RE = re.compile(r"\[([A-Z][a-z]?)[^\]]*\]([\d%]+)")


def _count_metals_smi(smi: str) -> int:
    if not smi:
        return 0
    return sum(1 for m in _SMI_BRACKET_RE.finditer(smi) if m.group(1) in _CHEM_METAL_SYMBOLS)


def _count_hapto_metals_smi(smi: str) -> int:
    """Chemically correct η-coordination test via RDKit.

    A metal is η-coordinated iff ≥2 of its direct neighbours are themselves
    directly bonded (e.g. Cp η⁵, ethylene η², arene η⁶). Multi-dentate
    σ-chelate (cyclam, EDTA, salen, phthalocyanine) does NOT count: each
    donor bonds the metal individually, donors are not directly bonded.
    """
    if not smi:
        return 0
    try:
        mol = Chem.MolFromSmiles(smi, sanitize=False)
        if mol is None:
            return 0
    except Exception:
        return 0
    n = 0
    for atom in mol.GetAtoms():
        if atom.GetSymbol() not in _CHEM_METAL_SYMBOLS:
            continue
        nbrs = [nb.GetIdx() for nb in atom.GetNeighbors()]
        if len(nbrs) < 2:
            continue
        is_hapto = False
        for i, ni in enumerate(nbrs):
            for nj in nbrs[i + 1:]:
                if mol.GetBondBetweenAtoms(ni, nj) is not None:
                    is_hapto = True
                    break
            if is_hapto:
                break
        if is_hapto:
            n += 1
    return n


def chemistry_class(smi: str, fname: str = "") -> str:
    """SMILES-based 5-class coarse system: no_metal | sigma | hapto | multi-sigma | multi-hapto."""
    n = _count_metals_smi(smi or "")
    n_h = _count_hapto_metals_smi(smi or "")
    if n == 0:
        return "no_metal"
    if n == 1:
        return "hapto" if n_h else "sigma"
    return "multi-hapto" if n_h else "multi-sigma"


def chemistry_class_fine(smi: str, fname: str = "") -> str:
    """Fine composition string ``<n_total>_<n_hapto>h<n_sigma>s`` for multi-metal."""
    n = _count_metals_smi(smi or "")
    if n == 0:
        return "no_metal"
    n_h = _count_hapto_metals_smi(smi or "")
    n_s = n - n_h
    if n == 1:
        return "hapto" if n_h else "sigma"
    return f"{n}_{n_h}h{n_s}s"


def class_of(filename: str, smi: str = "") -> str:
    """Coarse chemistry class.

    Preferred path: pass ``smi`` (SMILES from XYZ header) → SMILES-based 5-class
    classification (``no_metal``/``sigma``/``hapto``/``multi-sigma``/``multi-hapto``).

    Filename-only fallback (legacy path, less accurate):
    - ``D-``/``D2-``/``D3-`` curated hapto cohorts → ``hapto``
    - ``X10-`` synthetic 10k pool → ``sigma`` (most are σ-only, but heuristic)
    - numeric ``01-..09-`` → ``sigma`` (early curated mono-metal σ)
    - numeric ``010-`` and higher → ``multi-sigma`` (curated multi-metal cohorts)
    - else → ``sigma`` (universal default — never returns the legacy ``X10`` /
      ``mono`` / ``multi`` / ``other`` strings, which conflated pool-source
      with chemistry).
    """
    if smi:
        return chemistry_class(smi, filename)
    stem = filename[:-4] if filename.endswith(".xyz") else filename
    if stem.startswith(("D-", "D2-", "D3-")):
        return "hapto"
    if stem.startswith("X10"):
        return "sigma"
    m = _CLASS_PREFIX_RE.match(stem)
    if m:
        try:
            n = int(m.group(1))
            if 1 <= n <= 9:
                return "sigma"
            return "multi-sigma"
        except ValueError:
            return "sigma"
    return "sigma"


def scan_archive(archive_dir: Path, lookup: Dict[str, str], sample: int = 0,
                 rng_seed: int = 0) -> Dict:
    """Scan archive, write per-file JSONL, return aggregate stats."""
    files = sorted(archive_dir.glob("*.xyz"))
    files = [f for f in files if f.stat().st_size > 0]
    n_total_files = len(files)
    if sample and sample < n_total_files:
        rng = random.Random(rng_seed)
        files = rng.sample(files, sample)

    out_path = archive_dir.parent / f"{archive_dir.name}_topology.jsonl"

    n_files_scanned = 0
    n_files_unmapped = 0
    n_total_frames = 0
    n_topology_match = 0
    sum_ml_intactness = 0.0
    n_ml_frames = 0
    sum_n_missing = 0
    sum_n_extra = 0
    sum_iso = 0.0
    sum_detached = 0
    sum_n_fragments = 0
    n_frames_with_extra_fragment = 0

    per_class: Dict[str, Dict] = defaultdict(lambda: {
        "n_frames": 0, "n_match": 0, "sum_ml": 0.0, "n_ml_frames": 0,
        "sum_missing": 0, "sum_extra": 0,
        "sum_iso": 0.0, "sum_detached": 0,
        "sum_fragments": 0, "n_extra_frag": 0,
    })

    with out_path.open("w") as out:
        for f in files:
            # Resolve SMILES via header `smi=` first, fall back to filename stem
            file_label_fname = label_from_filename(f.name)
            smi: Optional[str] = lookup.get(file_label_fname)

            if smi is None:
                # Try header-based lookup on first frame
                for header, _atoms in parse_multiframe_xyz(f):
                    lab_h = label_from_header(header)
                    if lab_h:
                        smi = lookup.get(lab_h)
                    break
            # Chemistry-correct class (uses SMILES when available; falls back to filename)
            cls = class_of(f.name, smi or "")
            if smi is None:
                n_files_unmapped += 1
                out.write(json.dumps({"file": f.name, "class": cls, "error": "smiles not found"}) + "\n")
                continue

            smi_topo = smiles_topology(smi)
            if smi_topo is None:
                n_files_unmapped += 1
                out.write(json.dumps({"file": f.name, "smiles": smi,
                                     "error": "smiles parse failed"}) + "\n")
                continue

            n_files_scanned += 1
            # Determine SMILES expected ligand-fragment count, defined as:
            # number of connected heavy-atom components in the SMILES
            # graph AFTER removing all M-X bonds.  This matches how the
            # XYZ-side per_fragment_topology counts components (drops
            # M-X bonds before union-find).
            try:
                _smi_mol_for_frags = Chem.MolFromSmiles(smi, sanitize=False)
                _expected_lig = 1
                if _smi_mol_for_frags is not None:
                    # Remove M-X bonds, then count fragments via DFS over
                    # the remaining bond graph (only heavy atoms, exclude
                    # metals).
                    _n_atoms_smi = _smi_mol_for_frags.GetNumAtoms()
                    _adj: Dict[int, List[int]] = {i: []
                                                   for i in range(_n_atoms_smi)}
                    for b in _smi_mol_for_frags.GetBonds():
                        a = b.GetBeginAtom()
                        c = b.GetEndAtom()
                        if a.GetSymbol() in _METALS or c.GetSymbol() in _METALS:
                            continue
                        if a.GetAtomicNum() <= 1 or c.GetAtomicNum() <= 1:
                            continue
                        _adj[a.GetIdx()].append(c.GetIdx())
                        _adj[c.GetIdx()].append(a.GetIdx())
                    # Count components over heavy non-metal atoms only
                    _seen = set()
                    _expected_lig = 0
                    for atm in _smi_mol_for_frags.GetAtoms():
                        if atm.GetAtomicNum() <= 1:
                            continue
                        if atm.GetSymbol() in _METALS:
                            continue
                        if atm.GetIdx() in _seen:
                            continue
                        _expected_lig += 1
                        # BFS
                        stack = [atm.GetIdx()]
                        while stack:
                            v = stack.pop()
                            if v in _seen:
                                continue
                            _seen.add(v)
                            stack.extend(_adj[v])
                    if _expected_lig == 0:
                        _expected_lig = 1
            except Exception:
                _expected_lig = 1
            for header, atoms in parse_multiframe_xyz(f):
                xyz_topo = xyz_topology(atoms)
                metrics = compare_topology(smi_topo, xyz_topo)
                # Iter-15 expansion: detached donors + per-fragment topology
                n_detached = count_detached_donors(atoms, chemistry_class=cls)
                frag_info = per_fragment_topology(atoms)
                extra_frag = max(0, frag_info["n_fragments"] - _expected_lig)
                metrics["n_detached_donors"] = n_detached
                metrics["n_ligand_fragments_obs"] = frag_info["n_fragments"]
                metrics["n_extra_fragments"] = extra_frag
                rec = {
                    "file": f.name,
                    "header": header,
                    "class": cls,
                    "smiles": smi,
                    **metrics,
                }
                out.write(json.dumps(rec) + "\n")

                n_total_frames += 1
                per_class[cls]["n_frames"] += 1
                if metrics["topology_match"]:
                    n_topology_match += 1
                    per_class[cls]["n_match"] += 1
                if metrics["n_M_L_bonds_expected"] > 0:
                    sum_ml_intactness += metrics["M_L_intactness"]
                    n_ml_frames += 1
                    per_class[cls]["sum_ml"] += metrics["M_L_intactness"]
                    per_class[cls]["n_ml_frames"] += 1
                sum_n_missing += metrics["n_bonds_missing"]
                sum_n_extra += metrics["n_bonds_extra"]
                per_class[cls]["sum_missing"] += metrics["n_bonds_missing"]
                per_class[cls]["sum_extra"] += metrics["n_bonds_extra"]
                sum_iso += metrics["iso_score"]
                sum_detached += n_detached
                sum_n_fragments += frag_info["n_fragments"]
                if extra_frag > 0:
                    n_frames_with_extra_fragment += 1
                per_class[cls]["sum_iso"] += metrics["iso_score"]
                per_class[cls]["sum_detached"] += n_detached
                per_class[cls]["sum_fragments"] += frag_info["n_fragments"]
                if extra_frag > 0:
                    per_class[cls]["n_extra_frag"] += 1

    # Aggregates
    pct_match = (100.0 * n_topology_match / n_total_frames) if n_total_frames else 0.0
    mean_ml = (sum_ml_intactness / n_ml_frames) if n_ml_frames else 0.0
    mean_missing = (sum_n_missing / n_total_frames) if n_total_frames else 0.0
    mean_extra = (sum_n_extra / n_total_frames) if n_total_frames else 0.0

    mean_iso = (sum_iso / n_total_frames) if n_total_frames else 0.0
    mean_detached = (sum_detached / n_total_frames) if n_total_frames else 0.0
    mean_fragments = (sum_n_fragments / n_total_frames) if n_total_frames else 0.0
    pct_extra_frag = (100.0 * n_frames_with_extra_fragment / n_total_frames
                      ) if n_total_frames else 0.0

    cls_summary = {}
    for cls, d in per_class.items():
        nf = max(1, d["n_frames"])
        cls_summary[cls] = {
            "n_frames": d["n_frames"],
            "pct_topology_match": round(100.0 * d["n_match"] / nf, 2),
            "mean_M_L_intactness": round(d["sum_ml"] / max(1, d["n_ml_frames"]), 4),
            "mean_n_bonds_missing": round(d["sum_missing"] / nf, 3),
            "mean_n_bonds_extra": round(d["sum_extra"] / nf, 3),
            "mean_iso_score": round(d["sum_iso"] / nf, 4),
            "mean_n_detached_donors": round(d["sum_detached"] / nf, 3),
            "mean_n_fragments": round(d["sum_fragments"] / nf, 3),
            "pct_extra_fragment": round(100.0 * d["n_extra_frag"] / nf, 2),
        }

    return {
        "archive": str(archive_dir),
        "n_files_scanned": n_files_scanned,
        "n_files_unmapped": n_files_unmapped,
        "n_files_total": n_total_files,
        "sample_used": sample if sample and sample < n_total_files else 0,
        "n_total_frames": n_total_frames,
        "n_topology_match": n_topology_match,
        "pct_topology_match": round(pct_match, 2),
        "mean_M_L_intactness": round(mean_ml, 4),
        "mean_n_bonds_missing": round(mean_missing, 3),
        "mean_n_bonds_extra": round(mean_extra, 3),
        "mean_iso_score": round(mean_iso, 4),
        "mean_n_detached_donors": round(mean_detached, 3),
        "mean_n_fragments": round(mean_fragments, 3),
        "pct_frames_extra_fragment": round(pct_extra_frag, 2),
        "per_class": cls_summary,
        "jsonl_path": str(out_path),
    }


def main() -> int:
    ap = argparse.ArgumentParser(description="Topology-Preservation detector")
    ap.add_argument("archives", nargs="+", help="One or more <archive>/<run> dirs")
    ap.add_argument("--sample", type=int, default=0, help="Random sample N files")
    ap.add_argument("--seed", type=int, default=0, help="RNG seed")
    ap.add_argument("--pool-files", default="", help="Comma-sep SMILES pool files (LABEL|SMILES)")
    args = ap.parse_args()

    # The SMILES pool file is configured through delfin.weddell._config (WEDDELL_SMILES_POOL).
    _pool = _config.smiles_pool()
    default_pools = [Path(_pool)] if _pool else []
    if args.pool_files:
        pool_files = [Path(p) for p in args.pool_files.split(",")]
    else:
        pool_files = default_pools
    if not pool_files:
        print("ERROR: no SMILES pool file: pass --pool-files or set WEDDELL_SMILES_POOL",
              file=sys.stderr)
        return 2
    lookup = load_pool(pool_files)
    print(f"loaded {len(lookup)} label->SMILES mappings", file=sys.stderr)

    rows: List[Dict] = []
    for arc in args.archives:
        path = Path(arc)
        if not path.is_dir():
            print(f"WARN: {arc} is not a directory, skipping", file=sys.stderr)
            continue
        stats = scan_archive(path, lookup, sample=args.sample, rng_seed=args.seed)
        rows.append(stats)

    print()
    print(f"{'archive':<35} {'files':>6} {'unmap':>6} {'frames':>7} "
          f"{'%match':>7} {'M_L':>7} {'miss':>7} {'extra':>7} "
          f"{'iso':>7} {'detach':>7} {'%xfrag':>7}")
    for r in rows:
        print(f"{Path(r['archive']).name:<35} "
              f"{r['n_files_scanned']:>6} "
              f"{r['n_files_unmapped']:>6} "
              f"{r['n_total_frames']:>7} "
              f"{r['pct_topology_match']:>6.2f}% "
              f"{r['mean_M_L_intactness']:>7.3f} "
              f"{r['mean_n_bonds_missing']:>7.3f} "
              f"{r['mean_n_bonds_extra']:>7.3f} "
              f"{r['mean_iso_score']:>7.4f} "
              f"{r['mean_n_detached_donors']:>7.3f} "
              f"{r['pct_frames_extra_fragment']:>6.2f}%")

    print()
    for r in rows:
        print(f"=== {Path(r['archive']).name} per-class ===")
        for cls in ("no_metal", "sigma", "hapto", "multi-sigma", "multi-hapto"):
            if cls in r["per_class"]:
                d = r["per_class"][cls]
                print(f"  {cls:<7} frames={d['n_frames']:>5} "
                      f"%match={d['pct_topology_match']:>6.2f}% "
                      f"M_L={d['mean_M_L_intactness']:>6.3f} "
                      f"miss={d['mean_n_bonds_missing']:>6.3f} "
                      f"extra={d['mean_n_bonds_extra']:>6.3f}")

    out_summary = Path("topology_summary.json")
    out_summary.write_text(json.dumps(rows, indent=2))
    print(f"\naggregate summary: {out_summary.resolve()}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
