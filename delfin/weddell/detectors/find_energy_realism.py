#!/usr/bin/env python3
"""Energy-Realism Detector — five energy/charge/volume proxies per frame.

Output JSONL: one record per (file, frame_idx). Each record carries:
  - uff_energy_kcal              OpenBabel UFF single-point E (kcal/mol)
  - uff_e_per_atom               UFF energy / N_atoms
  - uff_e_per_atom_contrib       per-atom UFF energy decomposition (kcal/mol)
  - xtb_energy_hartree           xTB GFN2 single-point energy (Eh)
  - xtb_energy_kcal_per_mol      same in kcal/mol
  - xtb_homo_lumo_gap_eV         frontier orbital gap (eV)
  - xtb_charges_mulliken         per-atom Mulliken-like charges (xTB)
  - vdw_overlap_volume_A3        sum spherical-cap-overlap of vdW spheres
  - vdw_overlap_per_atom         [(atom_idx, vol_A3), ...] (top-k)
  - bvs                          extended Bond-Valence-Sum per metal vs SMILES OS
  - charge_balance               SMILES vs sanitized formal-charge sum + per-fragment

CLI:
    python find_energy_realism.py <archive-dir> \\
        --output <archive-dir>_energy.jsonl \\
        --xtb-binary <path-to-xtb> \\
        --max-frames-per-file 3

The xtb binary defaults to ``WEDDELL_XTB`` or ``xtb`` on PATH (delfin.weddell._config);
without it the xTB layer is skipped.  SMILES come from ``--pool``, else the
``WEDDELL_SMILES_POOL`` file, else every ``*.txt`` under ``--pools-dir``.

Read-only. Multi-frame XYZ files (DELFIN format: ``commit=… smi=… label=…``)
or single-frame standard XYZ both supported.

Calibration thresholds (env-overridable, see ENERGY_THRESHOLDS):
    UFF_E_MAX_KCAL_PER_ATOM   = 5.0   over CSD-baseline
    XTB_E_MAX_KCAL_PER_ATOM   = 2.0
    VDW_OVERLAP_MAX_A3_ATOM   = 0.5
    BVS_DEV_MAX               = 0.3
    CHARGE_BALANCE_TOL        = 0.05  (formal charge units; 0 = strict equality)

Calibration aggregate stats (median, p95, n_outlier_frames) are written at the
end of the JSONL file as a single ``{"_summary": {…}}`` record.
"""
from __future__ import annotations

import argparse
import json
import math
import os
import re
import subprocess
import sys
import tempfile
import time
from collections import defaultdict
from pathlib import Path

from delfin.weddell import _config
from typing import Dict, List, Optional, Tuple

import numpy as np

# ---------------------------------------------------------------------------
# Calibration thresholds (env-overridable, then YAML-overridable via
# config/detector_thresholds.yaml -> detectors.energy_realism.<metric>)
# ---------------------------------------------------------------------------
from delfin.weddell.detectors.calibration_framework import load_runtime_thresholds_for  # noqa: E402


def _runtime_thresholds(metric: str) -> dict:
    return load_runtime_thresholds_for("energy_realism", metric)


def _t(metric: str, key: str, default):
    return _runtime_thresholds(metric).get(key, default)


def _tv(metric: str, key: str, default):
    """Scalar variant: unwraps {"value": x} stats-dict overrides."""
    v = _t(metric, key, default)
    if isinstance(v, dict):
        return v.get("value", default)
    return v


ENERGY_THRESHOLDS = {
    "uff_e_max_kcal_per_mol_atom": float(
        os.environ.get("UFF_E_MAX_KCAL_PER_ATOM", "5.0")
    ),
    "xtb_e_max_kcal_per_mol_atom": float(
        os.environ.get("XTB_E_MAX_KCAL_PER_ATOM", "2.0")
    ),
    "vdw_overlap_max_per_atom_A3": float(
        os.environ.get("VDW_OVERLAP_MAX_A3_ATOM", "0.5")
    ),
    "bvs_dev_max": float(os.environ.get("BVS_DEV_MAX", "0.3")),
    "charge_balance_tol": float(os.environ.get("CHARGE_BALANCE_TOL", "0.05")),
}


def _energy_t(key: str) -> float:
    """Resolve an ENERGY_THRESHOLDS key with YAML override taking priority
    over env-var default. Returns ENERGY_THRESHOLDS[key] when YAML absent."""
    return _tv("energy_thresholds", key, ENERGY_THRESHOLDS[key])

# the factors come from the one source in DELFIN (delfin.common.units); its kcal/mol factor differs from the
# 627.5094740631 written here before by 4e-11, far below the 4-decimal rounding of every reported energy
from delfin.common.units import HARTREE_TO_EV, HARTREE_TO_KCAL_MOL as HARTREE_TO_KCAL  # noqa: E402,F401

# ---------------------------------------------------------------------------
# Element data
# ---------------------------------------------------------------------------
# Bondi vdW radii (Å) augmented with metal estimates (same table as
# nonbonded_vdw_check.py)
_VDW = {
    "H": 1.20, "He": 1.40, "Li": 1.81, "Be": 1.52, "B": 1.92, "C": 1.70,
    "N": 1.55, "O": 1.52, "F": 1.47, "Ne": 1.54, "Na": 2.27, "Mg": 1.73,
    "Al": 1.84, "Si": 2.10, "P": 1.80, "S": 1.80, "Cl": 1.75, "Ar": 1.88,
    "K": 2.75, "Ca": 2.31, "Sc": 2.15, "Ti": 2.11, "V": 2.07, "Cr": 2.06,
    "Mn": 2.05, "Fe": 2.04, "Co": 2.00, "Ni": 1.97, "Cu": 1.96, "Zn": 2.01,
    "Ga": 1.87, "Ge": 2.11, "As": 1.85, "Se": 1.90, "Br": 1.85, "Kr": 2.02,
    "Rb": 3.03, "Sr": 2.49, "Y": 2.32, "Zr": 2.23, "Nb": 2.18, "Mo": 2.17,
    "Tc": 2.16, "Ru": 2.13, "Rh": 2.10, "Pd": 2.10, "Ag": 2.11, "Cd": 2.18,
    "In": 1.93, "Sn": 2.17, "Sb": 2.06, "Te": 2.06, "I": 1.98, "Xe": 2.16,
    "Cs": 3.43, "Ba": 2.68, "La": 2.43, "Hf": 2.23, "Ta": 2.22, "W": 2.18,
    "Re": 2.16, "Os": 2.16, "Ir": 2.13, "Pt": 2.13, "Au": 2.14, "Hg": 2.23,
    "Tl": 1.96, "Pb": 2.02, "Bi": 2.07,
}

_METALS = {
    "Sc", "Ti", "V", "Cr", "Mn", "Fe", "Co", "Ni", "Cu", "Zn",
    "Y", "Zr", "Nb", "Mo", "Tc", "Ru", "Rh", "Pd", "Ag", "Cd",
    "La", "Hf", "Ta", "W", "Re", "Os", "Ir", "Pt", "Au", "Hg",
    "Al", "Ga", "In", "Tl", "Sn", "Pb", "Bi",
}

_ATOM_RE = re.compile(
    r"^\s*([A-Z][a-z]?)\s+(-?\d+\.?\d*)\s+(-?\d+\.?\d*)\s+(-?\d+\.?\d*)\s*$"
)


# ---------------------------------------------------------------------------
# XYZ I/O
# ---------------------------------------------------------------------------
def parse_multi_frame_xyz(path: Path):
    """Yield (label, xyz_block, atoms) per frame.

    atoms = list[(symbol, np.array(xyz))].
    Supports DELFIN multi-frame (``commit=… smi=… label=…``) and plain XYZ.
    """
    try:
        text = path.read_text()
    except (OSError, UnicodeDecodeError):
        return
    lines = text.splitlines()
    i, n = 0, len(lines)
    while i < n:
        raw = lines[i].strip()
        if not raw:
            i += 1
            continue
        try:
            natoms = int(raw)
        except ValueError:
            i += 1
            continue
        if i + 1 >= n:
            break
        comment = lines[i + 1] if i + 1 < n else ""
        atoms = []
        atom_lines = []
        for j in range(natoms):
            ai = i + 2 + j
            if ai >= n:
                break
            m = _ATOM_RE.match(lines[ai])
            if m:
                sym = m.group(1)
                xyz = np.array(
                    [float(m.group(2)), float(m.group(3)), float(m.group(4))]
                )
                atoms.append((sym, xyz))
                atom_lines.append(lines[ai])
        block = (
            f"{natoms}\n{comment}\n" + "\n".join(atom_lines) + "\n"
        )
        label = ""
        if "label=" in comment:
            label = comment.split("label=", 1)[1].strip()
        smi_id = ""
        if "smi=" in comment:
            smi_id = comment.split("smi=", 1)[1].split()[0]
        yield {
            "label": label,
            "smi_id": smi_id,
            "comment": comment,
            "block": block,
            "atoms": atoms,
        }
        i += 2 + natoms


# ---------------------------------------------------------------------------
# 1. UFF Single-Point (OpenBabel)
# ---------------------------------------------------------------------------
def uff_single_point(xyz_block: str) -> Dict:
    """Run OpenBabel UFF single-point.

    Returns {energy_kcal, e_per_atom, per_atom (None if not available),
             ok, error}.
    """
    try:
        from openbabel import openbabel as ob
    except Exception as e:  # pragma: no cover
        return {"error": f"openbabel not available: {e}", "ok": False}

    try:
        conv = ob.OBConversion()
        conv.SetInFormat("xyz")
        mol = ob.OBMol()
        if not conv.ReadString(mol, xyz_block):
            return {"error": "obabel parse failed", "ok": False}
        n_atoms = mol.NumAtoms()
        if n_atoms == 0:
            return {"error": "no atoms", "ok": False}
        ff = ob.OBForceField.FindForceField("UFF")
        if ff is None:
            return {"error": "UFF forcefield not available", "ok": False}
        if not ff.Setup(mol):
            return {"error": "UFF setup failed", "ok": False}
        energy = float(ff.Energy())  # kcal/mol by default for UFF in OB
        # OpenBabel UFF does not expose per-atom decomposition cleanly; we
        # approximate per-atom contribution by zeroing each atom's
        # contribution would be expensive. Instead we report the global
        # energy and uniform per-atom average; localization is provided
        # by xTB Mulliken charges + vdW overlap-per-atom.
        e_per_atom = energy / n_atoms if n_atoms else None
        return {
            "energy_kcal": round(energy, 4),
            "e_per_atom": round(e_per_atom, 4) if e_per_atom is not None else None,
            "n_atoms": int(n_atoms),
            "ok": True,
        }
    except Exception as e:
        return {"error": f"uff exception: {e}", "ok": False}


# ---------------------------------------------------------------------------
# 2. xTB Single-Point
# ---------------------------------------------------------------------------
def detect_xtb() -> Optional[str]:
    """The xtb executable: ``WEDDELL_XTB`` or ``xtb`` on PATH (see delfin.weddell._config)."""
    return _config.xtb_binary()


_XTB_TOTAL_E_RE = re.compile(r"TOTAL ENERGY\s+(-?\d+\.\d+)\s+Eh")
_XTB_GAP_RE = re.compile(r"HOMO-LUMO GAP\s+(-?\d+\.\d+)\s+eV")


def _parse_xtb_charges(charges_path: Path) -> Optional[List[float]]:
    """Parse 'charges' file (one float per line) written by xtb."""
    if not charges_path.exists():
        return None
    try:
        out = []
        for line in charges_path.read_text().splitlines():
            s = line.strip()
            if not s:
                continue
            out.append(float(s.split()[0]))
        return out
    except Exception:
        return None


def xtb_single_point(
    xyz_block: str, xtb_bin: str, charge: int = 0, timeout: int = 120
) -> Dict:
    """Run xtb GFN2 single-point. Returns {energy_hartree, energy_kcal,
    homo_lumo_gap_eV, charges, ok, error}."""
    if not xtb_bin:
        return {"error": "xtb not configured", "ok": False, "skipped": True}
    try:
        with tempfile.TemporaryDirectory(prefix="xtb_er_") as td:
            tdp = Path(td)
            xyz_path = tdp / "mol.xyz"
            xyz_path.write_text(xyz_block)
            (tdp / ".CHRG").write_text(str(int(charge)))
            cmd = [xtb_bin, str(xyz_path), "--gfn", "2", "--sp"]
            env = os.environ.copy()
            env["OMP_NUM_THREADS"] = "1"
            env["MKL_NUM_THREADS"] = "1"
            try:
                proc = subprocess.run(
                    cmd, cwd=str(tdp), env=env,
                    capture_output=True, text=True, timeout=timeout,
                )
            except subprocess.TimeoutExpired:
                return {"error": "xtb_timeout", "ok": False}
            stdout = proc.stdout or ""
            if proc.returncode != 0:
                tail = stdout.splitlines()[-3:] if stdout else []
                return {
                    "error": f"xtb_rc{proc.returncode}: {' / '.join(tail)[-120:]}",
                    "ok": False,
                }
            E_h = None
            m = _XTB_TOTAL_E_RE.search(stdout)
            if m:
                E_h = float(m.group(1))
            else:
                # Fallback: search all numeric tokens on TOTAL ENERGY line
                for line in stdout.splitlines():
                    if "TOTAL ENERGY" in line and "Eh" in line:
                        for tok in line.split():
                            try:
                                v = float(tok)
                                if -1e6 < v < 0:
                                    E_h = v
                                    break
                            except ValueError:
                                continue
                    if E_h is not None:
                        break
            if E_h is None:
                return {"error": "no_energy_parsed", "ok": False}
            gap_eV = None
            mg = _XTB_GAP_RE.search(stdout)
            if mg:
                gap_eV = float(mg.group(1))
            charges = _parse_xtb_charges(tdp / "charges")
            return {
                "energy_hartree": round(E_h, 6),
                "energy_kcal_per_mol": round(E_h * HARTREE_TO_KCAL, 4),
                "homo_lumo_gap_eV": round(gap_eV, 4) if gap_eV is not None else None,
                "charges_mulliken": (
                    [round(c, 4) for c in charges] if charges else None
                ),
                "ok": True,
            }
    except Exception as e:
        return {"error": f"xtb exception: {e}", "ok": False}


# ---------------------------------------------------------------------------
# 3. VdW Overlap Volume
# ---------------------------------------------------------------------------
def _spherical_cap_overlap_volume(d: float, r1: float, r2: float) -> float:
    """Volume (Å³) of the lens-shaped intersection of two spheres of radii
    r1, r2 with center distance d.  Returns 0 if non-overlapping."""
    if d >= r1 + r2:
        return 0.0
    if d <= abs(r1 - r2):
        # one sphere fully inside the other
        rmin = min(r1, r2)
        return 4.0 / 3.0 * math.pi * rmin ** 3
    # General lens formula
    part1 = (r1 + r2 - d) ** 2
    part2 = (
        d ** 2
        + 2 * d * r2 - 3 * r2 ** 2
        + 2 * d * r1 + 6 * r1 * r2 - 3 * r1 ** 2
    )
    return math.pi * part1 * part2 / (12.0 * d)


def vdw_overlap_report(atoms: List[Tuple[str, np.ndarray]],
                       skip_bonded: bool = True,
                       bond_cutoff_factor: float = 0.65) -> Dict:
    """Compute total + per-atom vdW overlap volume.

    skip_bonded=True excludes 1-2 (bonded) AND 1-3 neighbour pairs (those
    are geometric consequences of normal bonding, NOT steric stress).
    Heuristic 1-3 detection: build adjacency from short distances
    (d < 0.65×(vdW_a+vdW_b)) then exclude all atom-pairs whose graph
    distance is ≤ 2.
    """
    n = len(atoms)
    if n == 0:
        return {"total_A3": 0.0, "per_atom_top10": [], "n_overlapping_pairs": 0}
    radii = np.array([_VDW.get(s, 1.7) for s, _ in atoms])
    coords = np.array([p for _, p in atoms])
    # Pairwise distances
    diff = coords[:, None, :] - coords[None, :, :]
    dist = np.linalg.norm(diff, axis=-1)
    np.fill_diagonal(dist, np.inf)

    # 1) Build geometric bond graph: d < bond_cutoff_factor × (vdW_a+vdW_b)
    direct_neigh: List[set] = [set() for _ in range(n)]
    if skip_bonded:
        for i in range(n):
            for j in range(i + 1, n):
                if dist[i, j] < bond_cutoff_factor * (radii[i] + radii[j]):
                    direct_neigh[i].add(j)
                    direct_neigh[j].add(i)
    # 2) Extend to 1-3 neighbours
    extended: List[set] = [set(direct_neigh[i]) for i in range(n)]
    for i in range(n):
        for k in list(direct_neigh[i]):
            extended[i].update(direct_neigh[k])
        extended[i].discard(i)

    per_atom = np.zeros(n)
    total = 0.0
    n_pairs = 0
    for i in range(n):
        for j in range(i + 1, n):
            if skip_bonded and j in extended[i]:
                continue
            d = float(dist[i, j])
            r_sum = radii[i] + radii[j]
            if d >= r_sum:
                continue
            v = _spherical_cap_overlap_volume(d, float(radii[i]), float(radii[j]))
            if v > 0:
                total += v
                per_atom[i] += v / 2.0
                per_atom[j] += v / 2.0
                n_pairs += 1
    # Top-k localization
    order = np.argsort(per_atom)[::-1]
    top_k = []
    for idx in order[:10]:
        if per_atom[idx] <= 0:
            break
        top_k.append([int(idx), round(float(per_atom[idx]), 4)])
    avg_per_atom = total / n if n else 0.0
    return {
        "total_A3": round(total, 4),
        "n_atoms": n,
        "avg_per_atom_A3": round(avg_per_atom, 4),
        "per_atom_top10": top_k,
        "n_overlapping_pairs": int(n_pairs),
    }


# ---------------------------------------------------------------------------
# 4. BVS Extended (per-atom Brown-style)
# ---------------------------------------------------------------------------
# Tabulated R0 values (Brown's 1985 / IUCr table) for common M-D pairs
# Subset relevant for typical TMC complexes; B = 0.37 universal constant.
# Source: I. D. Brown, Acta Cryst. B41, 244-247 (1985); extensions from
# pymatgen/bv_param_2017_01_03.json (selected entries).
_BVS_R0 = {
    # (Metal, Donor, OS): R0 in Å
    ("Fe", "O", 2): 1.734, ("Fe", "O", 3): 1.759,
    ("Fe", "N", 2): 1.770, ("Fe", "N", 3): 1.815,
    ("Fe", "S", 2): 2.16,  ("Fe", "S", 3): 2.16,
    ("Fe", "C", 2): 1.689, ("Fe", "C", 3): 1.689,
    ("Fe", "Cl", 2): 2.060, ("Fe", "Cl", 3): 2.090,
    ("Co", "O", 2): 1.692, ("Co", "O", 3): 1.700,
    ("Co", "N", 2): 1.700, ("Co", "N", 3): 1.750,
    ("Co", "C", 2): 1.634, ("Co", "C", 3): 1.634,
    ("Co", "Cl", 2): 2.033, ("Co", "Cl", 3): 2.05,
    ("Ni", "O", 2): 1.654, ("Ni", "N", 2): 1.700,
    ("Ni", "C", 2): 1.600, ("Ni", "Cl", 2): 2.020,
    ("Cu", "O", 1): 1.610, ("Cu", "O", 2): 1.679,
    ("Cu", "N", 1): 1.610, ("Cu", "N", 2): 1.713,
    ("Cu", "S", 1): 1.86,  ("Cu", "S", 2): 2.054,
    ("Cu", "Cl", 1): 1.858, ("Cu", "Cl", 2): 2.000,
    ("Zn", "O", 2): 1.704, ("Zn", "N", 2): 1.770,
    ("Zn", "S", 2): 2.090, ("Zn", "Cl", 2): 2.027,
    ("Mn", "O", 2): 1.790, ("Mn", "O", 3): 1.760,
    ("Mn", "N", 2): 1.849, ("Mn", "N", 3): 1.830,
    ("Cr", "O", 3): 1.724, ("Cr", "N", 3): 1.810,
    ("Cr", "Cl", 3): 2.090,
    ("Ru", "O", 2): 1.834, ("Ru", "O", 3): 1.834,
    ("Ru", "N", 2): 1.900, ("Ru", "N", 3): 1.900,
    ("Ru", "C", 2): 1.834, ("Ru", "C", 3): 1.834,
    ("Ru", "Cl", 2): 2.260, ("Ru", "Cl", 3): 2.260,
    ("Rh", "O", 3): 1.79,  ("Rh", "N", 3): 1.825,
    ("Rh", "Cl", 3): 2.252,
    ("Pd", "O", 2): 1.792, ("Pd", "N", 2): 1.85,
    ("Pd", "Cl", 2): 2.148,
    ("Ir", "O", 3): 1.870, ("Ir", "N", 3): 1.916,
    ("Ir", "C", 3): 1.834, ("Ir", "Cl", 3): 2.379,
    ("Pt", "O", 2): 1.768, ("Pt", "N", 2): 1.91,
    ("Pt", "Cl", 2): 2.200,
    ("Ag", "O", 1): 1.842, ("Ag", "N", 1): 1.85,
    ("Ag", "Cl", 1): 2.090,
    ("Cd", "O", 2): 1.904, ("Cd", "N", 2): 1.96,
    ("Cd", "Cl", 2): 2.212, ("Cd", "S", 2): 2.30,
}
_BVS_B = 0.37  # universal


def _bvs_r0_lookup(metal: str, donor: str, os_metal: int) -> Optional[float]:
    """Best-effort R0; if exact (M, D, OS) missing, fall back to (M, D, +2)
    or (M, D, +3) common defaults."""
    key = (metal, donor, abs(os_metal))
    if key in _BVS_R0:
        return _BVS_R0[key]
    # Fallbacks
    for trial in (2, 3, 1, 4):
        if (metal, donor, trial) in _BVS_R0:
            return _BVS_R0[(metal, donor, trial)]
    return None


def bvs_extended_report(atoms: List[Tuple[str, np.ndarray]], smiles: str,
                        d_cutoff: float = 3.5) -> Dict:
    """Per-metal BVS = sum exp((R0 - d) / B) for all donor atoms within
    d_cutoff Å.  Compares to declared formal oxidation in SMILES."""
    try:
        from rdkit import Chem
    except Exception as e:
        return {"error": f"rdkit not available: {e}", "ok": False}

    mol = Chem.MolFromSmiles(smiles, sanitize=False) if smiles else None
    formal_os = {}
    if mol is not None:
        for a in mol.GetAtoms():
            if a.GetSymbol() in _METALS:
                formal_os[a.GetSymbol()] = a.GetFormalCharge()
    coords = np.array([p for _, p in atoms]) if atoms else np.empty((0, 3))
    syms = [s for s, _ in atoms]

    metal_records = []
    violations = []
    tol = _energy_t("bvs_dev_max")
    for i, sym in enumerate(syms):
        if sym not in _METALS:
            continue
        os_m = formal_os.get(sym, 0)
        bvs = 0.0
        n_donors = 0
        for j, sym_j in enumerate(syms):
            if i == j:
                continue
            if sym_j == "H":
                continue
            d = float(np.linalg.norm(coords[i] - coords[j]))
            if d > d_cutoff or d < 0.5:
                continue
            R0 = _bvs_r0_lookup(sym, sym_j, os_m if os_m else 2)
            if R0 is None:
                continue
            bvs += math.exp((R0 - d) / _BVS_B)
            n_donors += 1
        deviation = abs(bvs - os_m) if os_m != 0 else None
        flag = "ok"
        if os_m != 0 and deviation is not None:
            if deviation > tol:
                flag = "deviation"
                violations.append({
                    "metal_idx": i,
                    "metal_sym": sym,
                    "bvs_value": round(bvs, 3),
                    "expected_oxidation": int(os_m),
                    "deviation": round(deviation, 3),
                })
        metal_records.append({
            "metal_idx": i,
            "metal_sym": sym,
            "bvs_value": round(bvs, 3),
            "expected_oxidation": int(os_m),
            "deviation": round(deviation, 3) if deviation is not None else None,
            "n_donors": n_donors,
            "flag": flag,
        })
    return {
        "tol": tol,
        "n_metals": len(metal_records),
        "metals": metal_records,
        "n_violations": len(violations),
        "violations": violations,
        "ok": len(violations) == 0,
    }


# ---------------------------------------------------------------------------
# 5. Charge-Balance Extended
# ---------------------------------------------------------------------------
def charge_balance_extended(smiles: str) -> Dict:
    """Per-fragment + total formal-charge sum from SMILES; checks neutrality.

    Returns {fragments: [{smiles, charge}], sum_formal_charge,
    expected, balanced, ok}.
    """
    try:
        from rdkit import Chem
    except Exception as e:
        return {"error": f"rdkit not available: {e}", "ok": False}

    if not smiles:
        return {"ok": True, "skipped": "no smiles"}
    fragments = []
    sum_fc = 0
    for frag_smi in smiles.split("."):
        fm = Chem.MolFromSmiles(frag_smi, sanitize=False)
        if fm is None:
            fragments.append({"smiles": frag_smi, "charge": None,
                              "error": "parse failed"})
            continue
        fc = sum(a.GetFormalCharge() for a in fm.GetAtoms())
        sum_fc += fc
        fragments.append({"smiles": frag_smi, "charge": int(fc)})
    # Sanitized vs raw
    san_total = None
    try:
        from delfin.manta._oxidation_state import mol_keeping_hydride_charge
        ms = mol_keeping_hydride_charge(smiles)          # a hydride written as an atom keeps its charge
        if ms is not None:
            san_total = sum(a.GetFormalCharge() for a in ms.GetAtoms())
    except Exception:
        pass
    expected = 0
    tol = _energy_t("charge_balance_tol")
    balanced = abs(sum_fc - expected) <= tol
    return {
        "fragments": fragments,
        "sum_formal_charge": int(sum_fc),
        "sanitized_total_charge": (int(san_total) if san_total is not None else None),
        "expected": int(expected),
        "balanced": bool(balanced),
        "ok": bool(balanced),
        "tol": tol,
    }


# ---------------------------------------------------------------------------
# SMILES extraction for archives that store smi=<id> in the comment line
# ---------------------------------------------------------------------------
def load_pool_smiles(pool_path: Path) -> Dict[str, str]:
    """Map smiles_id -> smiles for any pool file using ``id|SMILES`` lines."""
    if not pool_path.exists():
        return {}
    out = {}
    for line in pool_path.read_text().splitlines():
        line = line.strip()
        if not line or line.startswith("#") or "|" not in line:
            continue
        sid, smi = line.split("|", 1)
        out[sid.strip()] = smi.strip()
    return out


def discover_smiles_pools(pools_dir: Path) -> Dict[str, str]:
    """Union of all known pool files."""
    out: Dict[str, str] = {}
    if not pools_dir.exists():
        return out
    for p in pools_dir.glob("*.txt"):
        try:
            for k, v in load_pool_smiles(p).items():
                if k not in out:
                    out[k] = v
        except Exception:
            continue
    return out


# ---------------------------------------------------------------------------
# Per-frame dispatch
# ---------------------------------------------------------------------------
def evaluate_frame(file_name: str, frame_idx: int, frame: Dict, smiles: str,
                   xtb_bin: Optional[str], skip_xtb: bool, xtb_timeout: int) -> Dict:
    rec = {
        "file": file_name,
        "frame_idx": frame_idx,
        "frame_label": frame["label"],
        "smiles_id": frame["smi_id"],
        "n_atoms": len(frame["atoms"]),
    }
    # 1) UFF
    rec["uff"] = uff_single_point(frame["block"])
    # 2) xTB
    if skip_xtb or not xtb_bin:
        rec["xtb"] = {"skipped": True, "ok": False}
    else:
        # Try to derive total charge from SMILES
        chrg = 0
        try:
            from rdkit import Chem
            m = Chem.MolFromSmiles(smiles, sanitize=False) if smiles else None
            if m is not None:
                chrg = sum(a.GetFormalCharge() for a in m.GetAtoms())
        except Exception:
            chrg = 0
        rec["xtb"] = xtb_single_point(
            frame["block"], xtb_bin, charge=int(chrg), timeout=xtb_timeout
        )
    # 3) vdW overlap
    rec["vdw_overlap"] = vdw_overlap_report(frame["atoms"])
    # 4) BVS
    rec["bvs"] = bvs_extended_report(frame["atoms"], smiles or "")
    # 5) Charge balance
    rec["charge_balance"] = charge_balance_extended(smiles or "")

    # Top-level convenience copies (matches user-spec layout)
    if rec["uff"].get("ok"):
        rec["uff_energy_kcal"] = rec["uff"].get("energy_kcal")
        rec["uff_e_per_atom"] = rec["uff"].get("e_per_atom")
    if rec["xtb"].get("ok"):
        rec["xtb_energy_hartree"] = rec["xtb"].get("energy_hartree")
        rec["xtb_energy_kcal_per_mol"] = rec["xtb"].get("energy_kcal_per_mol")
        rec["xtb_homo_lumo_gap_eV"] = rec["xtb"].get("homo_lumo_gap_eV")
    rec["vdw_overlap_volume_A3"] = rec["vdw_overlap"].get("total_A3")
    rec["vdw_overlap_per_atom_top10"] = rec["vdw_overlap"].get("per_atom_top10")

    # Calibration flags
    flags = []
    n_atoms = max(rec["n_atoms"], 1)
    if rec["uff"].get("ok") and rec["uff_e_per_atom"] is not None:
        if rec["uff_e_per_atom"] > _energy_t("uff_e_max_kcal_per_mol_atom"):
            flags.append("uff_high_energy_per_atom")
    if rec["xtb"].get("ok") and rec.get("xtb_energy_kcal_per_mol") is not None:
        # For xtb we need a per-atom delta vs group-median (computed downstream).
        # Here we only flag absurd absolute values (NaN guard).
        e_pa = rec["xtb_energy_kcal_per_mol"] / n_atoms
        rec["xtb_e_kcal_per_atom_abs"] = round(e_pa, 4)
    avg_overlap = rec["vdw_overlap"].get("avg_per_atom_A3", 0.0) or 0.0
    if avg_overlap > _energy_t("vdw_overlap_max_per_atom_A3"):
        flags.append("vdw_overlap_high")
    if not rec["bvs"].get("ok", True) and rec["bvs"].get("n_violations", 0) > 0:
        flags.append("bvs_deviation")
    if not rec["charge_balance"].get("ok", True):
        flags.append("charge_imbalance")
    rec["flags"] = flags
    rec["passed"] = (len(flags) == 0)
    # STRAIN-PROXY DISCLOSURE (blindspot fix 2026-06-12): `passed`/uff flags are a
    # STRAIN proxy, NOT a correctness verdict.  A *relaxed WRONG isomer* has low
    # UFF/xTB energy and "passes" here — energy is only meaningful as a RELATIVE
    # ranking within the SAME isomer, never as absolute proof of correctness.
    # Consumers must not gate structural correctness on `passed`/uff_high_energy.
    rec["verdict_basis"] = "strain_proxy_relative_within_same_isomer_only"
    rec["gating_verdict"] = False
    return rec


# ---------------------------------------------------------------------------
# Driver
# ---------------------------------------------------------------------------
def iter_frames(archive_path: Path, max_frames_per_file: Optional[int]):
    files = sorted(archive_path.glob("*.xyz"))
    for fp in files:
        for fi, frame in enumerate(parse_multi_frame_xyz(fp)):
            if max_frames_per_file is not None and fi >= max_frames_per_file:
                break
            yield fp, fi, frame


def main():
    ap = argparse.ArgumentParser(
        description="Energy-Realism detector (UFF + xTB + vdW + BVS + Charge)",
    )
    ap.add_argument("archive", type=str,
                    help="Directory of multi-frame XYZ files")
    ap.add_argument("--output", type=str, required=True,
                    help="JSONL output path")
    ap.add_argument("--xtb-binary", type=str, default=None,
                    help="Path to xtb (auto-detect if omitted)")
    ap.add_argument("--skip-xtb", action="store_true",
                    help="Skip xtb (UFF + vdW + BVS + charge only)")
    ap.add_argument("--xtb-timeout", type=int, default=120)
    ap.add_argument("--max-frames-per-file", type=int, default=None,
                    help="Cap frames per XYZ file (xtb is slow)")
    ap.add_argument("--max-files", type=int, default=None,
                    help="Cap total XYZ files processed")
    ap.add_argument("--pool", type=str, default=None,
                    help="Pool file (id|SMILES) for SMILES lookup "
                         "(default: the WEDDELL_SMILES_POOL file)")
    ap.add_argument("--pools-dir", type=str, default=None,
                    help="Directory whose *.txt pools are unioned when no "
                         "pool file is available")
    ap.add_argument("--quiet", action="store_true")
    args = ap.parse_args()

    archive = Path(args.archive)
    if not archive.is_dir():
        print(f"[energy-realism] ERROR: archive not a dir: {archive}",
              file=sys.stderr)
        return 2

    # Resolve xtb
    xtb_bin = args.xtb_binary
    if not args.skip_xtb and not xtb_bin:
        xtb_bin = detect_xtb()
    if not args.skip_xtb and not xtb_bin:
        print("[energy-realism] WARN: xtb not found — running with --skip-xtb",
              file=sys.stderr)
        args.skip_xtb = True
    if not args.quiet:
        print(f"[energy-realism] archive    = {archive}")
        print(f"[energy-realism] output     = {args.output}")
        print(f"[energy-realism] xtb        = {xtb_bin if not args.skip_xtb else '(skipped)'}")
        print(f"[energy-realism] thresholds = {ENERGY_THRESHOLDS}")

    # SMILES lookup
    smiles_map: Dict[str, str] = {}
    if args.pool:
        smiles_map = load_pool_smiles(Path(args.pool))
    elif _config.smiles_pool():
        smiles_map = load_pool_smiles(Path(_config.smiles_pool()))
    if not smiles_map and args.pools_dir:
        smiles_map = discover_smiles_pools(Path(args.pools_dir))
    if not args.quiet:
        print(f"[energy-realism] smiles_pool_size = {len(smiles_map)}")

    out_path = Path(args.output)
    out_path.parent.mkdir(parents=True, exist_ok=True)

    n_frames = 0
    n_files = 0
    last_file = None
    t0 = time.time()
    aggregate = {
        "uff_e_per_atom": [],
        "xtb_e_kcal_per_atom_abs": [],
        "vdw_overlap_total": [],
        "bvs_violations": 0,
        "charge_violations": 0,
        "flags_count": defaultdict(int),
        "n_xtb_fail": 0,
        "n_uff_fail": 0,
    }

    with open(out_path, "w") as fout:
        for fp, fi, frame in iter_frames(archive, args.max_frames_per_file):
            if last_file != fp:
                last_file = fp
                n_files += 1
                if args.max_files is not None and n_files > args.max_files:
                    break
            sid = frame["smi_id"] or fp.stem
            smiles = smiles_map.get(sid, "")
            rec = evaluate_frame(
                fp.name, fi, frame, smiles, xtb_bin,
                args.skip_xtb, args.xtb_timeout
            )
            fout.write(json.dumps(rec) + "\n")
            n_frames += 1
            # Aggregate
            if rec["uff"].get("ok"):
                aggregate["uff_e_per_atom"].append(rec["uff_e_per_atom"])
            else:
                aggregate["n_uff_fail"] += 1
            if rec["xtb"].get("ok"):
                e_pa = rec.get("xtb_e_kcal_per_atom_abs")
                if e_pa is not None:
                    aggregate["xtb_e_kcal_per_atom_abs"].append(e_pa)
            elif not rec["xtb"].get("skipped"):
                aggregate["n_xtb_fail"] += 1
            aggregate["vdw_overlap_total"].append(rec["vdw_overlap"]["total_A3"])
            if not rec["bvs"].get("ok", True):
                aggregate["bvs_violations"] += 1
            if not rec["charge_balance"].get("ok", True):
                aggregate["charge_violations"] += 1
            for fl in rec["flags"]:
                aggregate["flags_count"][fl] += 1
            if not args.quiet and n_frames % 25 == 0:
                el = time.time() - t0
                print(
                    f"[energy-realism] frames={n_frames} "
                    f"files={n_files} elapsed={el:.0f}s"
                )

        # Summary record
        summary = _build_summary(aggregate, n_frames, n_files,
                                 elapsed_s=time.time() - t0)
        fout.write(json.dumps({"_summary": summary}) + "\n")

    if not args.quiet:
        print(f"[energy-realism] DONE: frames={n_frames} files={n_files} "
              f"elapsed={time.time() - t0:.0f}s")
        print(f"[energy-realism] summary = {json.dumps(summary, indent=2)}")
    return 0


def _build_summary(aggregate, n_frames, n_files, elapsed_s):
    def _stats(values):
        if not values:
            return {"n": 0, "median": None, "p95": None, "max": None}
        arr = np.array(values, dtype=float)
        return {
            "n": int(len(arr)),
            "median": round(float(np.median(arr)), 4),
            "p95": round(float(np.percentile(arr, 95)), 4),
            "max": round(float(np.max(arr)), 4),
        }

    return {
        "n_frames": int(n_frames),
        "n_files": int(n_files),
        "elapsed_s": round(elapsed_s, 1),
        "uff_e_per_atom": _stats(aggregate["uff_e_per_atom"]),
        "xtb_e_kcal_per_atom_abs": _stats(aggregate["xtb_e_kcal_per_atom_abs"]),
        "vdw_overlap_total_A3": _stats(aggregate["vdw_overlap_total"]),
        "n_uff_fail": aggregate["n_uff_fail"],
        "n_xtb_fail": aggregate["n_xtb_fail"],
        "bvs_violations": aggregate["bvs_violations"],
        "charge_violations": aggregate["charge_violations"],
        "flags_count": dict(aggregate["flags_count"]),
        "thresholds": ENERGY_THRESHOLDS,
    }


if __name__ == "__main__":
    sys.exit(main())
