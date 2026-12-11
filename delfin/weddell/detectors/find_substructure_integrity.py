#!/usr/bin/env python
"""Substructure-Integrity detector.

Verifies that every chemistry-relevant SMARTS pattern present in the SMILES
input is also present (intact, with the same multiplicity) in the 3D bond
graph derived from the XYZ output.

Pure analytical / geometric. No QM. No SMILES-specific or refcode-specific
shortcuts: the SMARTS library below is universal organometallic chemistry.

Per-pattern logic
-----------------
For every pattern P in SUBSTRUCTURE_PATTERNS:
  1. n_expected = number of unique heavy-atom matches of P in the SMILES Mol
     (RDKit GetSubstructMatches, uniquify=True).
  2. n_observed = number of unique heavy-atom matches of P against a
     bond-perception Mol built from the XYZ via covalent-radius bonding +
     RDKit DetermineBondOrders (with sanitization fallbacks). Metal atoms
     are stripped from the perception mol so that aromatic rings dative-
     bonded to metals can still be matched (we only care about the *organic*
     substructure being intact).
  3. flag:
       - "ok"      if n_observed == n_expected
       - "broken"  if n_observed <  n_expected   (missing >= 1)
       - "extra"   if n_observed >  n_expected   (rare, e.g. tautomerization)
A pattern is reported only when n_expected >= 1 (skip patterns that don't
appear in this SMILES).

Aggregate "integrity_score" = n_intact / n_patterns_total. 1.0 = perfect.

Tolerance for metal coordination
--------------------------------
- Aromatic ring patterns (pyridine, benzene, ...): we do NOT require the
  donor lone pair to be exactly sp2; we only require the heavy-atom ring
  closed and the right element multiset. Bond-perception mol is built from
  covalent-radius graph -> the C-C / C-N / C-O bonds inside the ring are
  always recovered if the ring is intact, regardless of how the donor atom
  bends toward the metal.
- Pattern matching is run on the perception mol AFTER metals are deleted.
  This avoids RDKit refusing to find aromatic patterns through coordinative
  N->M bonds (which break aromaticity perception).

Hard guarantees
---------------
- Skips files where SMILES is not parseable.
- Skips files where atom count mismatches between SMILES heavy-atom count
  and XYZ heavy-atom count (partial-write XYZ).
- All numeric outputs are rounded to 4 decimals.

CLI
---
    python find_substructure_integrity.py <archive_dir> [<archive_dir> ...] \
        [--sample N] [--seed S] [--pool-files file1,file2] \
        [--output PATH]
"""
from __future__ import annotations

import argparse
import json
import math
import random
import re
import sys
from collections import Counter, defaultdict
from pathlib import Path
from typing import Dict, List, Optional, Tuple

try:
    from rdkit import Chem
    from rdkit import RDLogger
    from rdkit.Chem import AllChem  # noqa: F401  (registers BondOrder utils)
    RDLogger.DisableLog("rdApp.*")
except ImportError:
    print("ERROR: RDKit required (pip install rdkit)", file=sys.stderr)
    sys.exit(2)


# Reuse XYZ parser
from delfin.weddell.detectors.find_topology_loss import (  # noqa: E402
    parse_multiframe_xyz,
    label_from_filename,
    label_from_header,
    load_pool,
    class_of,
    _METALS,
    _COV_RADII,
)
from delfin.weddell.detectors.calibration_framework import load_runtime_thresholds_for  # noqa: E402
from delfin.weddell import _config  # noqa: E402


def _runtime_thresholds(metric: str) -> dict:
    return load_runtime_thresholds_for("substructure_integrity", metric)


def _t(metric: str, key: str, default):
    return _runtime_thresholds(metric).get(key, default)


def _tv(metric: str, key: str, default):
    """Scalar variant of _t: unwraps a YAML stats-dict ({"value": x}) to the
    scalar override or returns ``default`` if the key is absent."""
    v = _t(metric, key, default)
    if isinstance(v, dict):
        return v.get("value", default)
    return v


# ---------------------------------------------------------------------------
# SMARTS library — universal organometallic substructure patterns.
# Notes:
#   - Use heavy-atom-only patterns where possible (don't require explicit H).
#   - Use lowercase atoms (aromatic) for arenes; uppercase for sp2/sp3.
#   - The SMARTS run AGAINST the SMILES (canonical input) AND against the
#     metal-stripped perception mol; both halves use the same SMARTS, so
#     any divergence is a real defect, not a SMARTS-match asymmetry.
# ---------------------------------------------------------------------------
#
# All ring patterns use any-bond ('~') connectors and heavy-atom-only
# atom specs ([#6], [#7], ...). Rationale: RDKit aromaticity perception
# is fragile when the input SMILES uses Kekulé form with [N+] charges
# (typical for coordinated pyridine), and even more fragile when the
# perception mol is built from XYZ coordinates with covalent-radius
# bond orders. Heavy-atom + any-bond patterns are robust to:
#   - aromatic vs Kekulé representations
#   - protonation / charge state of donors
#   - bond-order assignment errors in 3D-derived mols
# The integrity check is then purely topological: "is the heavy-atom
# substructure present, with the right element multiset?"
#
# Functional groups still use bond-typed SMARTS (e.g. C=O for carbonyl)
# because those are *chemistry* signatures, not just connectivity.
#
SUBSTRUCTURE_PATTERNS: Dict[str, str] = {
    # --- Aromatic / heteroaromatic rings (heavy-atom topology) ---
    "benzene":          "[#6]1~[#6]~[#6]~[#6]~[#6]~[#6]~1",
    "pyridine":         "[#7]1~[#6]~[#6]~[#6]~[#6]~[#6]~1",
    "pyridazine":       "[#7]1~[#7]~[#6]~[#6]~[#6]~[#6]~1",
    "pyrimidine":       "[#7]1~[#6]~[#7]~[#6]~[#6]~[#6]~1",
    "pyrazine":         "[#7]1~[#6]~[#6]~[#7]~[#6]~[#6]~1",
    "triazine":         "[#7]1~[#6]~[#7]~[#6]~[#7]~[#6]~1",
    "pyran":            "[#8]1~[#6]~[#6]~[#6]~[#6]~[#6]~1",
    "pyrrole_5":        "[#7]1~[#6]~[#6]~[#6]~[#6]~1",
    "furan_5":          "[#8]1~[#6]~[#6]~[#6]~[#6]~1",
    "thiophene_5":      "[#16]1~[#6]~[#6]~[#6]~[#6]~1",
    "imidazole_5":      "[#7]1~[#6]~[#7]~[#6]~[#6]~1",
    "pyrazole_5":       "[#7]1~[#7]~[#6]~[#6]~[#6]~1",
    "oxazole_5":        "[#8]1~[#6]~[#7]~[#6]~[#6]~1",
    "thiazole_5":       "[#16]1~[#6]~[#7]~[#6]~[#6]~1",
    "triazole_5":       "[#7]1~[#7]~[#7]~[#6]~[#6]~1",
    # --- Fused / poly-aromatic systems (heavy-atom topology) ---
    "naphthalene":      "[#6]1~[#6]~[#6]~[#6]~[#6]2~[#6]~1~[#6]~[#6]~[#6]~[#6]~2",
    "quinoline":        "[#7]1~[#6]~[#6]~[#6]~[#6]2~[#6]~1~[#6]~[#6]~[#6]~[#6]~2",
    "indole":           "[#7]1~[#6]~[#6]~[#6]2~[#6]~1~[#6]~[#6]~[#6]~[#6]~2",
    "biphenyl":         "[#6]1~[#6]~[#6]~[#6]~[#6]~[#6]~1~[#6]1~[#6]~[#6]~[#6]~[#6]~[#6]~1",
    # --- Cp / arene (heavy-atom topology) ---
    "cyclopentadienyl_5C": "[#6]1~[#6]~[#6]~[#6]~[#6]~1",
    # --- Functional groups (chemistry-signature SMARTS, bond-types matter) ---
    "amide":            "[#6](=O)[#7]",
    "carboxylate":      "[#6](=O)[O-]",
    "carboxyl_acid":    "[#6](=O)[OX2H]",
    "ester":            "[#6](=O)O[#6]",
    "ether":            "[#6][OX2]([#6])",
    "ketone":           "[#6][CX3](=O)[#6]",
    "aldehyde":         "[CX3H1](=O)",
    "primary_amine":    "[NX3;H2;!$(N=*);!$(N#*)][#6]",
    "tertiary_amine":   "[NX3;H0]([#6])([#6])[#6]",
    "hydroxyl":         "[OX2H]",
    "nitrile":          "[#6]#[NX1]",
    # --- Inorganic ligands / counter-ions (chemistry-signature) ---
    "carbonyl_CO":      "[C-]#[O+]",
    "perchlorate":      "[Cl](=O)(=O)(=O)[O-]",
    "perchlorate_v2":   "[Cl](~[O])(~[O])(~[O])~[O]",  # any-bond fallback
    "sulfate":          "[S](=O)(=O)([O-])[O-]",
    "nitrate":          "[N+](=O)([O-])[O-]",
    "phosphate":        "[P](=O)([OX2])([OX2])[OX2]",
    "phosphine":        "[P;X3]([#6])([#6])[#6]",
    "phosphite":        "[P;X3]([OX2])([OX2])[OX2]",
    "thiocyanate":      "[S]~[C]#[N]",
    "cyanide":          "[C-]#[N]",
    "azide":            "[N]=[N+]=[N-]",
    "hydroxide":        "[OH-]",
    "water":            "[OH2]",
    # --- N-heterocyclic carbene (5-ring with two N flanking carbene C) ---
    "NHC_5ring":        "[#7]1~[#6]~[#7]~[#6]~[#6]~1",  # same as imidazole topology
    # --- Acetylacetonate beta-diketonate skeleton ---
    "acac_skeleton":    "[#6](=O)[#6][#6](=O)",
    # --- Diamine chelate backbones ---
    "ethylenediamine":  "[#7]~[#6]~[#6]~[#7]",
    "propylenediamine": "[#7]~[#6]~[#6]~[#6]~[#7]",
}


# ---------------------------------------------------------------------------
# SMARTS pre-compilation (skip patterns that fail to parse).
# ---------------------------------------------------------------------------
def _compile_patterns(raw: Dict[str, str]) -> Dict[str, "Chem.Mol"]:
    out: Dict[str, "Chem.Mol"] = {}
    for name, sma in raw.items():
        try:
            m = Chem.MolFromSmarts(sma)
        except Exception:
            m = None
        if m is None:
            continue  # silently drop un-parseable patterns
        out[name] = m
    return out


_COMPILED_PATTERNS: Dict[str, "Chem.Mol"] = _compile_patterns(SUBSTRUCTURE_PATTERNS)


# ---------------------------------------------------------------------------
# Mol construction from XYZ
# ---------------------------------------------------------------------------
_BOND_TOL_ORG = 0.40
_BOND_TOL_METAL = 0.55

# Bond-length thresholds for promoting SINGLE -> DOUBLE / TRIPLE bond orders.
# Without this step, bond-typed SMARTS patterns (amide [#6](=O)[#7],
# ketone [#6][CX3](=O)[#6], aldehyde [CX3H1](=O), nitrile [#6]#[NX1],
# nitrate, sulfate, phosphate, ...) can never match a 3D-derived perception
# mol, since the covalent-radius graph contains only single bonds.
# Values were calibrated 2026-05-04 from CCDC/HEAD-iter16wt amide/ketone
# /nitrile geometries (5th-95th percentile) plus textbook reference data:
#   C=O  carbonyl       1.20-1.25 typical, up to 1.40 if coordinated/charged
#   C-O  ether/hydroxyl 1.40-1.45
#   C#N  nitrile        1.14-1.18
#   C=N  imine          1.26-1.32
#   C-N  amine          1.45-1.50
#   N=O  nitro/oxime    1.20-1.25
#   N-O  hydroxylamine  1.40-1.45
#   P=O  phosphoryl     1.45-1.55
#   P-O  phosphate-OR   1.58-1.65
#   S=O  sulfonyl       1.42-1.48
#   S-O  sulfate-OR     1.55-1.65
# To resolve the C=O / C-O ambiguity we additionally require the carbon to
# be 3-coordinate (sp2-ish) — single-bonded ether C is sp3 (degree 4).
_DOUBLE_BOND_MAX: Dict[Tuple[str, str], float] = {
    ("C", "O"): 1.32,   # carbonyl; sp2-C gate widens this in practice
    ("C", "N"): 1.32,   # imine
    ("N", "O"): 1.30,   # nitro / oxime / N-oxide
    ("P", "O"): 1.55,   # phosphoryl
    ("S", "O"): 1.55,   # sulfonyl
    ("N", "N"): 1.30,   # azo / azide central
}
# C=C and N=N (non-azide) are intentionally omitted: no pattern in the
# library requires explicit C=C or non-hetero N=N (rings use any-bond '~'),
# and including them mis-promotes geometrically-shortened C-C bonds in
# strained / mis-built scaffolds (observed in HEAD-iter16wt 2026-05-04).
_TRIPLE_BOND_MAX: Dict[Tuple[str, str], float] = {
    ("C", "N"): 1.22,   # nitrile / cyanide
    ("C", "O"): 1.20,   # carbonyl_CO ligand [C-]#[O+]
}
# Carbonyl C=O carve-out: when C is 3-coordinate (sp2) and O has at most one
# heavy neighbor, accept up to 1.50 A. Threshold widened 2026-05-04 from 1.32
# (covered only ideal C=O ~1.21) to 1.50 to also cover metal-coordinated and
# resonance-stretched carbonyl-O found in TMC archives (e.g. M-O=C-N in
# coordinated amides where the C=O can reach ~1.45-1.48 A). Single-bonded
# ether/alcohol C-O is ~1.41 A but always has degree-2 O AND degree-4 C, so
# it is excluded by the degree gate. Validated against amide-broken records
# in HEAD-iter16wt (C=O 1.30-1.48) and CCDC reference set.
_CARBONYL_C_DEG3_MAX: float = 1.50


def _promote_bond_orders(
    rw: "Chem.RWMol",
    coords: List[Tuple[float, float, float]],
    syms: List[str],
) -> None:
    """Promote SINGLE bonds to DOUBLE / TRIPLE in-place using bond-length
    thresholds (see _DOUBLE_BOND_MAX / _TRIPLE_BOND_MAX). Universal: only
    element pair + distance + degree are used; no SMILES-specific or
    refcode-specific shortcuts."""
    # Build adjacency degree (heavy-atom only — H is not in this mol)
    deg: List[int] = [0] * rw.GetNumAtoms()
    for b in rw.GetBonds():
        deg[b.GetBeginAtomIdx()] += 1
        deg[b.GetEndAtomIdx()] += 1
    # Collect candidates and pick the SHORTEST per atom (avoid double-promoting
    # one atom's two bonds to two double bonds, which would over-saturate).
    promoted_at: set = set()
    cand: List[Tuple[float, int, int, str, str, "Chem.BondType"]] = []
    carbonyl_max = _tv("carbonyl_c_deg3_max", "_global", _CARBONYL_C_DEG3_MAX)
    for b in rw.GetBonds():
        i = b.GetBeginAtomIdx(); j = b.GetEndAtomIdx()
        si, sj = syms[i], syms[j]
        key = tuple(sorted((si, sj)))
        pair_str = f"{key[0]}|{key[1]}"
        xi, yi, zi = coords[i]; xj, yj, zj = coords[j]
        d = math.sqrt((xi - xj) ** 2 + (yi - yj) ** 2 + (zi - zj) ** 2)
        # triple first (shortest distances)
        if key in _TRIPLE_BOND_MAX:
            t_max = _tv("triple_bond_max", pair_str, _TRIPLE_BOND_MAX[key])
            if d <= t_max:
                cand.append((d, i, j, si, sj, Chem.BondType.TRIPLE))
                continue
        if key in _DOUBLE_BOND_MAX:
            d_max = _tv("double_bond_max", pair_str, _DOUBLE_BOND_MAX[key])
            if d <= d_max:
                cand.append((d, i, j, si, sj, Chem.BondType.DOUBLE))
                continue
        # Carbonyl C=O carve-out: bond up to carbonyl_max if C is
        # 3-coordinate (sp2) AND O is terminal (degree 1, i.e. no other
        # heavy/H neighbor). Terminal-O gate excludes hydroxyl/enol/ether
        # mis-promotion (those have degree-2 O bonded to C and H/C).
        if key == ("C", "O") and d <= carbonyl_max:
            c_idx = i if si == "C" else j
            o_idx = j if si == "C" else i
            if deg[c_idx] == 3 and deg[o_idx] == 1:
                cand.append((d, i, j, si, sj, Chem.BondType.DOUBLE))
    cand.sort()  # shortest first; assign greedily
    for d, i, j, si, sj, bt in cand:
        if i in promoted_at or j in promoted_at:
            continue
        b = rw.GetBondBetweenAtoms(i, j)
        if b is None:
            continue
        b.SetBondType(bt)
        promoted_at.add(i)
        promoted_at.add(j)


def _build_mol_from_xyz(
    atoms: List[Tuple[str, float, float, float]],
    drop_metals: bool = True,
) -> Optional["Chem.Mol"]:
    """Build an RDKit RWMol from atomic coordinates using covalent-radius
    bond perception. Metals are *removed* before perception (so the organic
    substructure aromaticity can be detected). After connectivity, single
    bonds are promoted to DOUBLE / TRIPLE based on bond-length thresholds
    so that bond-typed SMARTS patterns (amide, ketone, nitrile, ...) can
    match against the 3D-derived mol.

    Returns a sanitized Mol or None if construction fails.
    """
    if drop_metals:
        kept = [(s, x, y, z) for s, x, y, z in atoms if s not in _METALS]
    else:
        kept = list(atoms)
    if not kept:
        return None

    mol = Chem.RWMol()
    idx_map: List[int] = []
    for sym, _x, _y, _z in kept:
        try:
            ai = mol.AddAtom(Chem.Atom(sym))
        except Exception:
            return None
        idx_map.append(ai)

    n = len(kept)
    bond_tol_org = _tv("bond_tol_org", "_global", _BOND_TOL_ORG)
    for i in range(n):
        sym_i, xi, yi, zi = kept[i]
        ri = _COV_RADII.get(sym_i, 1.5)
        for j in range(i + 1, n):
            sym_j, xj, yj, zj = kept[j]
            rj = _COV_RADII.get(sym_j, 1.5)
            d = math.sqrt((xi - xj) ** 2 + (yi - yj) ** 2 + (zi - zj) ** 2)
            if d <= (ri + rj + bond_tol_org):
                try:
                    mol.AddBond(idx_map[i], idx_map[j], Chem.BondType.SINGLE)
                except Exception:
                    pass

    # Promote SINGLE -> DOUBLE / TRIPLE based on bond lengths (universal,
    # element-pair + distance + degree). See _DOUBLE_BOND_MAX / _TRIPLE_BOND_MAX.
    coords = [(x, y, z) for _, x, y, z in kept]
    syms = [s for s, _, _, _ in kept]
    _promote_bond_orders(mol, coords, syms)

    raw = mol.GetMol()
    # Try sanitization with full aromaticity perception. Fall back to
    # partial sanitization if it fails (e.g. valence violations).
    try:
        Chem.SanitizeMol(
            raw,
            sanitizeOps=Chem.SanitizeFlags.SANITIZE_ALL ^ Chem.SanitizeFlags.SANITIZE_PROPERTIES,
        )
        Chem.SetAromaticity(raw, Chem.AromaticityModel.AROMATICITY_RDKIT)
        return raw
    except Exception:
        pass
    try:
        # Last-ditch: skip aromaticity, return graph-only mol.
        Chem.SanitizeMol(
            raw,
            sanitizeOps=Chem.SanitizeFlags.SANITIZE_FINDRADICALS
                        | Chem.SanitizeFlags.SANITIZE_SETHYBRIDIZATION
                        | Chem.SanitizeFlags.SANITIZE_ADJUSTHS
                        | Chem.SanitizeFlags.SANITIZE_SYMMRINGS,
        )
    except Exception:
        return None
    return raw


def _build_mol_from_smiles(smi: str, drop_metals: bool = True) -> Optional["Chem.Mol"]:
    """Build (and sanitize) an RDKit Mol from SMILES. Metals are removed
    after parsing so the SMARTS counts target the organic substructures
    only — exactly mirroring the XYZ-side mol.
    """
    try:
        mol = Chem.MolFromSmiles(smi, sanitize=False)
    except Exception:
        return None
    if mol is None:
        return None

    if drop_metals:
        # Build editable copy and drop metal atoms (preserves aromaticity
        # in the rest of the molecule).
        rw = Chem.RWMol(mol)
        to_del = sorted(
            (a.GetIdx() for a in rw.GetAtoms() if a.GetSymbol() in _METALS),
            reverse=True,
        )
        for ai in to_del:
            rw.RemoveAtom(ai)
        mol = rw.GetMol()

    try:
        Chem.SanitizeMol(mol)
    except Exception:
        try:
            Chem.SanitizeMol(
                mol,
                sanitizeOps=Chem.SanitizeFlags.SANITIZE_FINDRADICALS
                            | Chem.SanitizeFlags.SANITIZE_SETHYBRIDIZATION
                            | Chem.SanitizeFlags.SANITIZE_ADJUSTHS
                            | Chem.SanitizeFlags.SANITIZE_SYMMRINGS,
            )
        except Exception:
            return None
    return mol


# ---------------------------------------------------------------------------
# Substructure counting
# ---------------------------------------------------------------------------
def _count_unique_matches(mol: "Chem.Mol", patt: "Chem.Mol") -> int:
    """Count unique heavy-atom matches of patt in mol. Uses uniquify=True;
    returns 0 if mol is None or any RDKit error occurs."""
    if mol is None or patt is None:
        return 0
    try:
        matches = mol.GetSubstructMatches(patt, uniquify=True)
    except Exception:
        return 0
    return len(matches)


def compare_substructures(
    smi_mol: "Chem.Mol",
    xyz_mol: "Chem.Mol",
) -> Tuple[List[Dict], int, int]:
    """For every compiled SMARTS pattern, compare match-count between SMILES
    and XYZ-perception mols.

    Returns:
        per_pattern: list of dicts (only patterns where n_expected >= 1)
        n_total: total expected pattern instances
        n_intact: total pattern instances where n_observed == n_expected
    """
    per_pattern: List[Dict] = []
    n_total = 0
    n_intact = 0
    for name, patt in _COMPILED_PATTERNS.items():
        n_exp = _count_unique_matches(smi_mol, patt)
        if n_exp == 0:
            continue
        n_obs = _count_unique_matches(xyz_mol, patt)
        if n_obs == n_exp:
            flag = "ok"
            match = True
            n_intact += 1
        elif n_obs < n_exp:
            flag = "broken"
            match = False
        else:
            flag = "extra"
            match = False
        per_pattern.append({
            "name": name,
            "n_expected": n_exp,
            "n_observed": n_obs,
            "missing": max(0, n_exp - n_obs),
            "extra": max(0, n_obs - n_exp),
            "match": match,
            "flag": flag,
        })
        n_total += 1
    return per_pattern, n_total, n_intact


# ---------------------------------------------------------------------------
# Per-archive scan
# ---------------------------------------------------------------------------
def scan_archive(
    archive_dir: Path,
    lookup: Dict[str, str],
    sample: int = 0,
    rng_seed: int = 0,
    output: Optional[Path] = None,
) -> Dict:
    files = sorted(archive_dir.glob("*.xyz"))
    files = [f for f in files if f.stat().st_size > 0]
    n_total_files = len(files)
    if sample and sample < n_total_files:
        rng = random.Random(rng_seed)
        files = rng.sample(files, sample)

    if output is None:
        output = archive_dir.parent / f"{archive_dir.name}_substructure.jsonl"

    n_files_scanned = 0
    n_files_unmapped = 0
    n_files_skipped = 0
    n_total_frames = 0
    n_frames_all_intact = 0
    sum_integrity = 0.0
    pattern_stats: Dict[str, Dict[str, int]] = defaultdict(
        lambda: {"expected": 0, "observed": 0, "n_files_present": 0,
                 "n_files_broken": 0, "n_files_intact": 0}
    )
    per_class: Dict[str, Dict[str, float]] = defaultdict(
        lambda: {"n_frames": 0, "n_all_intact": 0, "sum_integrity": 0.0,
                 "sum_n_total": 0, "sum_n_intact": 0}
    )
    # Sampled detection examples: 1 intact, 1 broken per pattern
    detect_examples: Dict[str, Dict[str, Optional[Dict]]] = defaultdict(
        lambda: {"intact": None, "broken": None}
    )
    # Files / frames with at least one broken pattern (top offenders)
    file_brokens: List[Tuple[str, int, int]] = []  # (file, n_broken_pat, n_total_pat)

    with output.open("w") as out:
        for f in files:
            file_label_fname = label_from_filename(f.name)
            smi: Optional[str] = lookup.get(file_label_fname)

            # Header-based fallback resolution
            first_header: Optional[str] = None
            first_atoms: Optional[List[Tuple[str, float, float, float]]] = None
            for header, atoms in parse_multiframe_xyz(f):
                first_header = header
                first_atoms = atoms
                break
            if smi is None and first_header is not None:
                lab_h = label_from_header(first_header)
                if lab_h:
                    smi = lookup.get(lab_h)

            # Chemistry-correct class — uses SMILES (5-class) when available,
            # falls back to filename heuristic (also 5-class) otherwise.
            cls = class_of(f.name, smi or "")

            if smi is None:
                n_files_unmapped += 1
                out.write(json.dumps({"file": f.name, "error": "smiles_not_found"}) + "\n")
                continue
            if first_atoms is None:
                n_files_skipped += 1
                out.write(json.dumps({"file": f.name, "smiles": smi,
                                      "error": "no_frames"}) + "\n")
                continue

            smi_mol = _build_mol_from_smiles(smi, drop_metals=True)
            if smi_mol is None:
                n_files_skipped += 1
                out.write(json.dumps({"file": f.name, "smiles": smi,
                                      "error": "smiles_parse_failed"}) + "\n")
                continue

            # Heavy-atom count check (per-frame, but here the SMILES heavy
            # count is computed once and compared against each frame).
            n_smi_heavy = sum(1 for a in smi_mol.GetAtoms() if a.GetAtomicNum() > 1)

            n_files_scanned += 1
            file_n_broken_total = 0
            file_n_pat_total = 0
            for frame_i, (header, atoms) in enumerate(parse_multiframe_xyz(f)):
                n_xyz_heavy = sum(1 for a in atoms
                                  if a[0] != "H" and a[0] not in _METALS)
                if n_xyz_heavy != n_smi_heavy:
                    out.write(json.dumps({
                        "file": f.name,
                        "smiles": smi,
                        "frame": frame_i,
                        "error": "heavy_atom_mismatch",
                        "n_smi_heavy": n_smi_heavy,
                        "n_xyz_heavy": n_xyz_heavy,
                    }) + "\n")
                    continue

                xyz_mol = _build_mol_from_xyz(atoms, drop_metals=True)
                if xyz_mol is None:
                    out.write(json.dumps({
                        "file": f.name,
                        "smiles": smi,
                        "frame": frame_i,
                        "error": "xyz_mol_build_failed",
                    }) + "\n")
                    continue

                per_pat, n_total_pat, n_intact = compare_substructures(smi_mol, xyz_mol)
                integrity = (n_intact / n_total_pat) if n_total_pat > 0 else 1.0

                rec = {
                    "file": f.name,
                    "header": header,
                    "class": cls,
                    "smiles": smi,
                    "frame": frame_i,
                    "patterns_expected": per_pat,
                    "n_patterns_total": n_total_pat,
                    "n_patterns_intact": n_intact,
                    "n_patterns_broken": n_total_pat - n_intact,
                    "integrity_score": round(integrity, 4),
                }
                out.write(json.dumps(rec) + "\n")

                # Aggregate
                n_total_frames += 1
                if n_intact == n_total_pat and n_total_pat > 0:
                    n_frames_all_intact += 1
                # Defensive: integrity_score is 1.0 also when no patterns
                # are expected (edge-case: pure metal-halide complex). Count
                # those as "all intact" too, since vacuously true.
                elif n_total_pat == 0:
                    n_frames_all_intact += 1
                sum_integrity += integrity
                per_class[cls]["n_frames"] += 1
                if n_intact == n_total_pat:
                    per_class[cls]["n_all_intact"] += 1
                per_class[cls]["sum_integrity"] += integrity
                per_class[cls]["sum_n_total"] += n_total_pat
                per_class[cls]["sum_n_intact"] += n_intact

                file_n_pat_total += n_total_pat
                file_n_broken_total += (n_total_pat - n_intact)

                for p in per_pat:
                    name = p["name"]
                    pattern_stats[name]["expected"] += p["n_expected"]
                    pattern_stats[name]["observed"] += p["n_observed"]
                    pattern_stats[name]["n_files_present"] += 1
                    if p["match"]:
                        pattern_stats[name]["n_files_intact"] += 1
                        if detect_examples[name]["intact"] is None:
                            detect_examples[name]["intact"] = {
                                "file": f.name, "frame": frame_i,
                                "n_expected": p["n_expected"],
                                "n_observed": p["n_observed"],
                            }
                    else:
                        pattern_stats[name]["n_files_broken"] += 1
                        if detect_examples[name]["broken"] is None:
                            detect_examples[name]["broken"] = {
                                "file": f.name, "frame": frame_i,
                                "n_expected": p["n_expected"],
                                "n_observed": p["n_observed"],
                                "flag": p["flag"],
                            }

            if file_n_broken_total > 0:
                file_brokens.append(
                    (f.name, file_n_broken_total, file_n_pat_total)
                )

    file_brokens.sort(key=lambda r: r[1], reverse=True)

    pct_all_intact = (100.0 * n_frames_all_intact / n_total_frames
                      ) if n_total_frames else 0.0
    mean_integrity = (sum_integrity / n_total_frames) if n_total_frames else 0.0

    # Top broken patterns: rank by n_files_broken / n_files_present (ratio)
    pattern_rank: List[Dict] = []
    for name, d in pattern_stats.items():
        npres = d["n_files_present"]
        if npres == 0:
            continue
        pct_broken = 100.0 * d["n_files_broken"] / npres
        pattern_rank.append({
            "pattern": name,
            "n_frames_present": npres,
            "n_frames_intact": d["n_files_intact"],
            "n_frames_broken": d["n_files_broken"],
            "pct_broken": round(pct_broken, 2),
            "expected_total": d["expected"],
            "observed_total": d["observed"],
            "recovery_ratio": round(
                d["observed"] / max(1, d["expected"]), 4
            ),
        })
    pattern_rank.sort(key=lambda r: (-r["pct_broken"], -r["n_frames_present"]))

    cls_summary: Dict[str, Dict] = {}
    for cls, d in per_class.items():
        nf = max(1, d["n_frames"])
        cls_summary[cls] = {
            "n_frames": d["n_frames"],
            "pct_all_intact": round(100.0 * d["n_all_intact"] / nf, 2),
            "mean_integrity": round(d["sum_integrity"] / nf, 4),
            "mean_patterns_per_frame": round(d["sum_n_total"] / nf, 3),
            "mean_intact_per_frame": round(d["sum_n_intact"] / nf, 3),
        }

    return {
        "archive": str(archive_dir),
        "n_files_total": n_total_files,
        "n_files_scanned": n_files_scanned,
        "n_files_unmapped": n_files_unmapped,
        "n_files_skipped": n_files_skipped,
        "sample_used": sample if sample and sample < n_total_files else 0,
        "n_total_frames": n_total_frames,
        "n_frames_all_intact": n_frames_all_intact,
        "pct_frames_all_intact": round(pct_all_intact, 2),
        "mean_integrity_score": round(mean_integrity, 4),
        "per_class": cls_summary,
        "top_broken_patterns": pattern_rank[:15],
        "all_pattern_stats": pattern_rank,
        "top_offender_files": [
            {"file": fn, "n_broken_patterns": nb, "n_total_patterns": nt,
             "frac_broken": round(nb / max(1, nt), 4)}
            for fn, nb, nt in file_brokens[:10]
        ],
        "detection_examples": {
            name: {"intact": ex["intact"], "broken": ex["broken"]}
            for name, ex in detect_examples.items()
        },
        "n_smarts_patterns_in_library": len(_COMPILED_PATTERNS),
        "jsonl_path": str(output),
    }


# ---------------------------------------------------------------------------
# CLI
# ---------------------------------------------------------------------------
def main() -> int:
    ap = argparse.ArgumentParser(description="Substructure-Integrity detector")
    ap.add_argument("archives", nargs="*",
                    help="One or more <archive>/<run> dirs")
    ap.add_argument("--sample", type=int, default=0,
                    help="Random sample N files (0 = all)")
    ap.add_argument("--seed", type=int, default=0, help="RNG seed")
    ap.add_argument("--pool-files", default="",
                    help="Comma-sep SMILES pool files (LABEL|SMILES)")
    ap.add_argument("--output", type=Path, default=None,
                    help="Output JSONL path (only valid for single archive)")
    ap.add_argument("--single-file", type=Path, default=None,
                    help="Analyze a single XYZ file (overrides archive)")
    ap.add_argument("--single-smiles", type=str, default=None,
                    help="SMILES for --single-file (overrides pool lookup)")
    args = ap.parse_args()

    # The SMILES pool file is configured through delfin.weddell._config (WEDDELL_SMILES_POOL).
    _pool = _config.smiles_pool()
    default_pools = [Path(_pool)] if _pool else []
    if args.pool_files:
        pool_files = [Path(p) for p in args.pool_files.split(",") if p.strip()]
    else:
        pool_files = default_pools
    if not pool_files and args.single_smiles is None:
        print("ERROR: no SMILES pool file: pass --pool-files, --single-smiles or set WEDDELL_SMILES_POOL",
              file=sys.stderr)
        return 2
    lookup = load_pool(pool_files)
    print(f"loaded {len(lookup)} label->SMILES mappings", file=sys.stderr)
    print(f"compiled {len(_COMPILED_PATTERNS)} SMARTS patterns", file=sys.stderr)

    if args.single_file is not None:
        smi = args.single_smiles
        if smi is None:
            lab = label_from_filename(args.single_file.name)
            smi = lookup.get(lab)
            if smi is None:
                # Try header fallback
                for header, _atoms in parse_multiframe_xyz(args.single_file):
                    lab_h = label_from_header(header)
                    if lab_h:
                        smi = lookup.get(lab_h)
                    break
        if smi is None:
            print("ERROR: no SMILES found for single-file", file=sys.stderr)
            return 2
        smi_mol = _build_mol_from_smiles(smi, drop_metals=True)
        if smi_mol is None:
            print("ERROR: SMILES parse failed", file=sys.stderr)
            return 2
        for frame_i, (header, atoms) in enumerate(parse_multiframe_xyz(args.single_file)):
            xyz_mol = _build_mol_from_xyz(atoms, drop_metals=True)
            per_pat, n_tot, n_int = compare_substructures(smi_mol, xyz_mol)
            integrity = (n_int / n_tot) if n_tot > 0 else 1.0
            print(json.dumps({
                "file": args.single_file.name,
                "header": header,
                "frame": frame_i,
                "smiles": smi,
                "patterns_expected": per_pat,
                "n_patterns_total": n_tot,
                "n_patterns_intact": n_int,
                "integrity_score": round(integrity, 4),
            }, indent=2))
        return 0

    if args.output is not None and len(args.archives) > 1:
        print("ERROR: --output only valid with a single archive", file=sys.stderr)
        return 2

    rows: List[Dict] = []
    for arc in args.archives:
        path = Path(arc)
        if not path.is_dir():
            print(f"WARN: {arc} is not a directory, skipping", file=sys.stderr)
            continue
        stats = scan_archive(path, lookup, sample=args.sample,
                             rng_seed=args.seed, output=args.output)
        rows.append(stats)

    print()
    print(f"{'archive':<35} {'files':>6} {'unmap':>6} {'skip':>5} "
          f"{'frames':>7} {'%intact':>7} {'meanI':>7}")
    for r in rows:
        print(f"{Path(r['archive']).name:<35} "
              f"{r['n_files_scanned']:>6} "
              f"{r['n_files_unmapped']:>6} "
              f"{r['n_files_skipped']:>5} "
              f"{r['n_total_frames']:>7} "
              f"{r['pct_frames_all_intact']:>6.2f}% "
              f"{r['mean_integrity_score']:>7.4f}")

    print()
    for r in rows:
        print(f"=== {Path(r['archive']).name} per-class ===")
        for cls in ("no_metal", "sigma", "hapto", "multi-sigma", "multi-hapto"):
            if cls in r["per_class"]:
                d = r["per_class"][cls]
                print(f"  {cls:<7} frames={d['n_frames']:>5} "
                      f"%intact={d['pct_all_intact']:>6.2f}% "
                      f"meanI={d['mean_integrity']:>6.4f} "
                      f"pat/frame={d['mean_patterns_per_frame']:>5.2f}")
        print(f"--- {Path(r['archive']).name} top broken patterns ---")
        for p in r["top_broken_patterns"][:10]:
            print(f"  {p['pattern']:<22} present={p['n_frames_present']:>5} "
                  f"broken={p['n_frames_broken']:>5} "
                  f"%broken={p['pct_broken']:>6.2f}% "
                  f"recovery={p['recovery_ratio']:>6.4f}")

    if not args.output:
        out_summary = Path("substructure_summary.json")
        out_summary.write_text(json.dumps(rows, indent=2))
        print(f"\naggregate summary: {out_summary.resolve()}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
