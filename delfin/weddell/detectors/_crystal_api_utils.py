"""Shared utilities for CCDC-extended metric scripts.

This module is the only place that owns the wrapper-invocation logic, the
XYZ→MOL2 conversion (via obabel), the metal-detection table, and the JSONL/CSV
emitters.  Each public detector script (find_intramolecular_contacts.py,
crystal_overlay_symmetric.py, find_hbond_geometry.py) imports from here.

Two execution modes are supported:

  1. "system mode"   — the script was launched by the user with system Python
     (which CANNOT import ccdc).  Calling reexec_in_ccdc_env() will re-launch
     the same script with the same argv under the CCDC wrapper, then exit.

  2. "ccdc mode"     — the script is already running under the CCDC wrapper.
     Calling reexec_in_ccdc_env() is a no-op.

Detection: we try `import ccdc.io` once; success ⇒ ccdc mode, ImportError ⇒
system mode.

The wrapper is the `run_csd_python_api` script of the CSD install; see
`_resolve_ccdc_wrapper()` for how it is located (environment variable, PATH,
common install roots).

Doctrinal constraints (see MEMORY.md "CCDC Legal-Separation Doctrine"):
  - These scripts NEVER write into delfin/.
  - They are pure measurement-layer code: input = XYZ archive, output = JSONL.
  - No CCDC import path leaks into anything downstream.
"""
from __future__ import annotations

import json
import os
import re
import subprocess
import sys
import tempfile
from pathlib import Path
from typing import Dict, Iterable, Iterator, List, Optional, Tuple

# ---------------------------------------------------------------------------
# Wrapper / interpreter detection
# ---------------------------------------------------------------------------

def _resolve_ccdc_wrapper() -> Optional[str]:
    """UNIVERSAL, machine-independent resolver for the CCDC `run_csd_python_api` wrapper.

    Baked into the code so the loop NEVER loses it (user 2026-07-06: "everything must be fixed in the
    code, otherwise the loop does not hold") and so ANY machine with a CSD install can drive Mogul (user:
    "universal, so that other machines can do it too").  Search order:
      1. explicit env override  CCDC_WRAPPER / CSD_RUN_PYTHON_API
      2. `run_csd_python_api` on PATH
      3. CSD_HOME env root, then the common install roots (Linux/macOS/Windows), newest CSD_* first
    Returns None (graceful) if no CSD install is present -> the Mogul axis then degrades to no-op.
    """
    import glob
    from delfin.tool_registry import find_tool
    for env in ("CCDC_WRAPPER", "CSD_RUN_PYTHON_API"):
        p = os.environ.get(env)
        if p and os.path.isfile(p):
            return p
    w = find_tool("run_csd_python_api", scope="path")
    if w:
        return w
    home = os.path.expanduser("~")
    roots = [os.environ.get("CSD_HOME", ""), os.environ.get("CCDC_ROOT", ""),
             f"{home}/CCDC", f"{home}/ccdc", "/opt/CCDC", "/opt/ccdc",
             "/Applications/CCDC", "/usr/local/CCDC", "C:/Program Files/CCDC"]
    for r in roots:
        if not r:
            continue
        hits = glob.glob(f"{r}/CSD_*/ccdc-software/csd-python-api/run_csd_python_api")
        hits += glob.glob(f"{r}/**/run_csd_python_api", recursive=True)
        for hit in sorted(set(hits), reverse=True):        # newest CSD_20xx first
            if os.path.isfile(hit):
                return hit
    return None


CCDC_WRAPPER = _resolve_ccdc_wrapper()
# The CCDC-bundled miniconda python lives next to the wrapper; derive it (never hardcode a machine).
CCDC_PYTHON = (os.path.join(os.path.dirname(CCDC_WRAPPER), "miniconda", "bin", "python3")
               if CCDC_WRAPPER else None)


def in_ccdc_env() -> bool:
    """Return True if the current interpreter can import ccdc."""
    try:
        import ccdc.io  # noqa: F401  # license-guard: allow
        return True
    except Exception:
        return False


def reexec_in_ccdc_env() -> None:
    """If we are NOT in a ccdc-capable interpreter, re-launch via the wrapper
    with the SAME argv (script path + args), then exit the current process.

    On success this function never returns.
    Raises FileNotFoundError if the wrapper is missing.
    """
    if in_ccdc_env():
        return
    if not os.path.isfile(CCDC_WRAPPER):
        raise FileNotFoundError(f"CCDC wrapper not found: {CCDC_WRAPPER}")
    # sys.argv[0] is the script path; preserve all argv exactly.
    cmd = [CCDC_WRAPPER, sys.argv[0], *sys.argv[1:]]
    # Forward env (PYTHONHASHSEED=0 etc. respected); no stdin.
    sys.stderr.write(f"[ccdc-utils] re-exec via {CCDC_WRAPPER}\n")
    proc = subprocess.run(cmd, env=os.environ.copy())
    sys.exit(proc.returncode)


# ---------------------------------------------------------------------------
# Element / metal tables (kept tiny & local — no dependency on delfin)
# ---------------------------------------------------------------------------

METALS = {
    "Li", "Be", "Na", "Mg", "Al", "K", "Ca", "Sc", "Ti", "V", "Cr", "Mn",
    "Fe", "Co", "Ni", "Cu", "Zn", "Ga", "Ge", "Rb", "Sr", "Y", "Zr", "Nb",
    "Mo", "Tc", "Ru", "Rh", "Pd", "Ag", "Cd", "In", "Sn", "Sb", "Cs", "Ba",
    "La", "Ce", "Pr", "Nd", "Sm", "Eu", "Gd", "Tb", "Dy", "Ho", "Er", "Tm",
    "Yb", "Lu", "Hf", "Ta", "W", "Re", "Os", "Ir", "Pt", "Au", "Hg", "Tl",
    "Pb", "Bi", "Po", "Th", "U",
}

# Bondi/Alvarez vdW (Å); fallback 1.7
VDW = {
    "H": 1.20, "He": 1.40, "Li": 1.82, "Be": 1.53, "B": 1.92, "C": 1.70,
    "N": 1.55, "O": 1.52, "F": 1.47, "Ne": 1.54, "Na": 2.27, "Mg": 1.73,
    "Al": 1.84, "Si": 2.10, "P": 1.80, "S": 1.80, "Cl": 1.75, "Ar": 1.88,
    "K": 2.75, "Ca": 2.31, "Sc": 2.11, "Ti": 1.95, "V": 1.92, "Cr": 1.89,
    "Mn": 1.97, "Fe": 1.94, "Co": 1.92, "Ni": 1.84, "Cu": 1.86, "Zn": 2.10,
    "Ga": 1.87, "Ge": 2.11, "As": 1.85, "Se": 1.90, "Br": 1.83, "Kr": 2.02,
    "Rb": 3.03, "Sr": 2.49, "Y": 2.32, "Zr": 2.23, "Nb": 2.18, "Mo": 2.17,
    "Tc": 2.16, "Ru": 2.13, "Rh": 2.10, "Pd": 2.10, "Ag": 2.11, "Cd": 2.18,
    "In": 1.93, "Sn": 2.17, "Sb": 2.06, "Te": 2.06, "I": 1.98, "Xe": 2.16,
    "Cs": 3.43, "Ba": 2.68, "La": 2.43, "Hf": 2.23, "Ta": 2.22, "W": 2.18,
    "Re": 2.16, "Os": 2.16, "Ir": 2.13, "Pt": 2.13, "Au": 2.14, "Hg": 2.23,
    "Tl": 1.96, "Pb": 2.02, "Bi": 2.07, "U": 1.86,
}
VDW_DEFAULT = 1.7

# Covalent radii (Å); used only for the cheap ligand-fragment connectivity
# fallback when we want to identify "atoms belong to different ligands".
COVRAD = {
    "H": 0.31, "B": 0.84, "C": 0.76, "N": 0.71, "O": 0.66, "F": 0.57,
    "Si": 1.11, "P": 1.07, "S": 1.05, "Cl": 1.02, "As": 1.19, "Se": 1.20,
    "Br": 1.20, "Te": 1.38, "I": 1.39, "Sc": 1.70, "Ti": 1.60, "V": 1.53,
    "Cr": 1.39, "Mn": 1.50, "Fe": 1.42, "Co": 1.38, "Ni": 1.24, "Cu": 1.32,
    "Zn": 1.22, "Y": 1.90, "Zr": 1.75, "Nb": 1.64, "Mo": 1.54, "Ru": 1.46,
    "Rh": 1.42, "Pd": 1.39, "Ag": 1.45, "Cd": 1.44, "Hf": 1.75, "Ta": 1.70,
    "W": 1.62, "Re": 1.51, "Os": 1.44, "Ir": 1.41, "Pt": 1.36, "Au": 1.36,
    "Hg": 1.32, "Pb": 1.46, "Sn": 1.39, "Al": 1.21, "Mg": 1.41, "Ca": 1.76,
    "Na": 1.66, "K": 2.03, "U": 1.96,
}
COVRAD_DEFAULT = 1.5
BOND_TOL = 1.30


# ---------------------------------------------------------------------------
# XYZ multi-frame parser (mirrors the DELFIN convention)
# ---------------------------------------------------------------------------

_ELEM_RE = re.compile(r"^([A-Z][a-z]?)")


def _elem_from_token(tok: str) -> str:
    """Extract bare element symbol from a label like 'C12' or 'O.3'."""
    s = tok.split(".")[0]
    m = _ELEM_RE.match(s)
    return m.group(1) if m else s


def parse_xyz_frames(path: str) -> Iterator[Tuple[str, List[Tuple[str, Tuple[float, float, float]]]]]:
    """Yield (comment, atoms) per frame.

    Supports BOTH the strict XYZ (count line + comment + N atoms) and the
    DELFIN headerless block emitted by fffree's `_xyz()` converter (atoms start
    on line 0, no count or comment line — entire file is one frame).

    `atoms` is a list of (element, (x, y, z)).
    """
    with open(path) as fh:
        lines = fh.read().splitlines()
    i = 0
    n = len(lines)
    seen_strict = False
    while i < n:
        line = lines[i].strip()
        if not line:
            i += 1
            continue
        # Try to read a strict-XYZ count line
        parts = line.split()
        if len(parts) == 1 and parts[0].isdigit():
            cnt = int(parts[0])
            comment = lines[i + 1] if i + 1 < n else ""
            atoms: List[Tuple[str, Tuple[float, float, float]]] = []
            j = i + 2
            for _ in range(cnt):
                if j >= n:
                    break
                p = lines[j].split()
                j += 1
                if len(p) < 4:
                    continue
                try:
                    x, y, z = float(p[1]), float(p[2]), float(p[3])
                except ValueError:
                    continue
                atoms.append((_elem_from_token(p[0]), (x, y, z)))
            if atoms:
                seen_strict = True
                yield comment, atoms
            i = j
            continue
        # headerless fallback: only ever yield ONE frame in this mode
        if seen_strict:
            i += 1
            continue
        comment = ""
        atoms = []
        # the first non-empty line might be a "comment=..." header used by the
        # fffree converter; treat it as comment iff it does NOT parse as atom.
        first = lines[i].split()
        try:
            float(first[1]); float(first[2]); float(first[3])
            is_atom = bool(_ELEM_RE.match(first[0]))
        except (IndexError, ValueError):
            is_atom = False
        if not is_atom:
            comment = lines[i]
            i += 1
        for k in range(i, n):
            p = lines[k].split()
            if len(p) < 4:
                continue
            try:
                x, y, z = float(p[1]), float(p[2]), float(p[3])
            except ValueError:
                continue
            if not _ELEM_RE.match(p[0]):
                continue
            atoms.append((_elem_from_token(p[0]), (x, y, z)))
        if atoms:
            yield comment, atoms
        return  # headerless mode yields ONE frame


def write_xyz_single(atoms: List[Tuple[str, Tuple[float, float, float]]], path: str,
                     comment: str = "") -> None:
    """Write a strict-XYZ for one frame (used as obabel input)."""
    with open(path, "w") as fh:
        fh.write(f"{len(atoms)}\n{comment}\n")
        for e, (x, y, z) in atoms:
            fh.write(f"{e:2s} {x:14.6f} {y:14.6f} {z:14.6f}\n")


# ---------------------------------------------------------------------------
# XYZ → MOL2 conversion via obabel.  We need MOL2 because CCDC's
# MoleculeReader infers connectivity & atom types reliably from MOL2 (and we
# want bond perception consistent with what Mercury would show).
# ---------------------------------------------------------------------------

_OBABEL = None


def obabel_path() -> str:
    """Locate the `obabel` executable: the WEDDELL_OBABEL environment variable first, then PATH."""
    global _OBABEL
    if _OBABEL is None:
        for cand in (os.environ.get("WEDDELL_OBABEL"), "obabel"):
            if not cand:
                continue
            try:
                r = subprocess.run([cand, "-V"], capture_output=True, timeout=5)
                if r.returncode == 0:
                    _OBABEL = cand
                    break
            except Exception:
                continue
        if _OBABEL is None:
            raise FileNotFoundError("obabel not found on PATH")
    return _OBABEL


def xyz_to_mol2(atoms: List[Tuple[str, Tuple[float, float, float]]],
                tmp_dir: Optional[str] = None) -> str:
    """Write atoms to a temp XYZ, run obabel → MOL2, return MOL2 path.
    Caller is responsible for cleanup (use a tempfile.TemporaryDirectory)."""
    if tmp_dir is None:
        tmp_dir = tempfile.mkdtemp(prefix="ccdc_ext_")
    xyz_path = os.path.join(tmp_dir, "frame.xyz")
    mol2_path = os.path.join(tmp_dir, "frame.mol2")
    write_xyz_single(atoms, xyz_path)
    cmd = [obabel_path(), "-ixyz", xyz_path, "-omol2", "-O", mol2_path]
    r = subprocess.run(cmd, capture_output=True, timeout=60)
    if r.returncode != 0 or not os.path.isfile(mol2_path) or os.path.getsize(mol2_path) == 0:
        raise RuntimeError(f"obabel failed (rc={r.returncode}): {r.stderr.decode()[:200]}")
    return mol2_path


# ---------------------------------------------------------------------------
# Connected-component "ligand" fragmenter (heavy-atom graph, metal removed)
# Used by intramolecular-contact script to label clashes inter- vs intra-ligand.
# ---------------------------------------------------------------------------

def _dist(a: Tuple[float, float, float], b: Tuple[float, float, float]) -> float:
    return ((a[0] - b[0]) ** 2 + (a[1] - b[1]) ** 2 + (a[2] - b[2]) ** 2) ** 0.5


def heavy_bond_graph(atoms: List[Tuple[str, Tuple[float, float, float]]]) -> List[List[int]]:
    """Return adjacency: per-atom list of bonded heavy-atom indices.
    Metals are present but treated as nodes; the caller can choose to skip
    metal edges to partition into ligand fragments.
    """
    n = len(atoms)
    adj: List[List[int]] = [[] for _ in range(n)]
    for i in range(n):
        ei, pi = atoms[i]
        if ei == "H":
            continue
        ri = COVRAD.get(ei, COVRAD_DEFAULT)
        for j in range(i + 1, n):
            ej, pj = atoms[j]
            if ej == "H":
                continue
            rj = COVRAD.get(ej, COVRAD_DEFAULT)
            cutoff = (ri + rj) * BOND_TOL
            if _dist(pi, pj) <= cutoff:
                adj[i].append(j)
                adj[j].append(i)
    return adj


def ligand_fragments(atoms: List[Tuple[str, Tuple[float, float, float]]]) -> List[int]:
    """Return per-atom ligand label (0..K-1) after removing metal edges.
    Hydrogens inherit the label of their connected heavy parent (or -1 if
    isolated). Metal atoms get label -1.
    """
    n = len(atoms)
    adj = heavy_bond_graph(atoms)
    metals = {i for i, (e, _) in enumerate(atoms) if e in METALS}
    # remove metal edges
    adj2 = [[] for _ in range(n)]
    for i in range(n):
        if i in metals:
            continue
        for j in adj[i]:
            if j in metals:
                continue
            adj2[i].append(j)
    # BFS over heavy non-metal atoms
    label = [-1] * n
    cur = 0
    for s in range(n):
        if s in metals or atoms[s][0] == "H" or label[s] != -1:
            continue
        stack = [s]
        while stack:
            v = stack.pop()
            if label[v] != -1:
                continue
            label[v] = cur
            for w in adj2[v]:
                if label[w] == -1:
                    stack.append(w)
        cur += 1
    # H atoms: attach to nearest heavy non-metal labelled atom
    for i, (e, p) in enumerate(atoms):
        if e != "H":
            continue
        best_d = 1e9
        best_lab = -1
        for j, (ej, pj) in enumerate(atoms):
            if j == i or ej == "H" or label[j] == -1:
                continue
            d = _dist(p, pj)
            if d < best_d:
                best_d, best_lab = d, label[j]
        label[i] = best_lab
    return label


def metal_indices(atoms: List[Tuple[str, Tuple[float, float, float]]]) -> List[int]:
    return [i for i, (e, _) in enumerate(atoms) if e in METALS]


# ---------------------------------------------------------------------------
# JSONL / aggregate helpers
# ---------------------------------------------------------------------------

def write_jsonl(records: Iterable[dict], path: str) -> int:
    n = 0
    with open(path, "w") as fh:
        for r in records:
            fh.write(json.dumps(r, sort_keys=True) + "\n")
            n += 1
    return n


def iter_xyz_archive(arc: str, sample: Optional[int] = None) -> Iterator[str]:
    """Yield XYZ paths from a directory archive (alphabetical).  If `sample`
    is given, return only the first `sample` files (deterministic prefix)."""
    p = Path(arc)
    if p.is_file() and p.suffix.lower() == ".xyz":
        yield str(p)
        return
    files = sorted(f for f in p.iterdir() if f.suffix.lower() == ".xyz")
    if sample is not None and sample > 0:
        files = files[:sample]
    for f in files:
        yield str(f)


def safe_mean(v: List[float]) -> float:
    return sum(v) / len(v) if v else float("nan")


def safe_median(v: List[float]) -> float:
    if not v:
        return float("nan")
    s = sorted(v)
    n = len(s)
    return s[n // 2] if n % 2 else 0.5 * (s[n // 2 - 1] + s[n // 2])
