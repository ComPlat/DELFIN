#!/usr/bin/env python3
"""F27 — Bond-Order Preservation detector.

Universal — RDKit perception only, no element/refcode/SMILES hardcodes.

For each XYZ frame: derive bond order from 3D geometry via RDKit's
DetermineBonds (xyz2mol), and compare against the expected bond-order
multiset built from the input SMILES.

Per-frame metrics
-----------------
- n_bonds_correct_order : count of (elem_a, elem_b, order) triples present in
  observed AND expected
- n_bonds_wrong_order   : present in observed AND expected as (elem_a, elem_b)
  but with mis-matching order
- n_aromatic_correct, n_double_correct, n_triple_correct, n_single_correct :
  per-bond-type tallies
- n_aromatic_expected, n_double_expected, n_triple_expected, n_single_expected
- per_class_pct_correct  : when reduced over an archive

Universal: no element-name lookup, no SMILES patterns hardcoded.  We rely on
RDKit's bond perception + multiset comparison.

CLI
---
    python bond_order_preservation.py <archive_dir> [--sample N]
        [--max-frames-per-file 4] [--output JSONL]
"""
from __future__ import annotations

import argparse
import json
import math
import multiprocessing as _mp
import os
import random
import re
import sys
from collections import Counter, defaultdict
from concurrent.futures import ProcessPoolExecutor, as_completed
from pathlib import Path
from typing import Dict, Iterator, List, Optional, Tuple

try:
    from rdkit import Chem
    from rdkit.Chem import rdDetermineBonds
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


def _runtime_thresholds(metric: str) -> dict:
    return load_runtime_thresholds_for("bond_order", metric)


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


import contextlib
import os as _os


@contextlib.contextmanager
def _suppress_stderr_fd():
    """Suppress C-level stderr (RDKit prints suspicious-distance warnings
    directly to fd 2 via printf, not via Python sys.stderr)."""
    try:
        old_fd = _os.dup(2)
    except OSError:
        # Already detached / redirected
        yield
        return
    devnull_fd = _os.open(_os.devnull, _os.O_WRONLY)
    try:
        _os.dup2(devnull_fd, 2)
        yield
    finally:
        _os.dup2(old_fd, 2)
        _os.close(devnull_fd)
        _os.close(old_fd)


# Bond-order categories — RDKit BondType enum mapped to a stable string
_ORDER_NAMES = {
    Chem.BondType.SINGLE: "single",
    Chem.BondType.DOUBLE: "double",
    Chem.BondType.TRIPLE: "triple",
    Chem.BondType.AROMATIC: "aromatic",
    Chem.BondType.DATIVE: "dative",
}


def _bond_order_str(bt) -> str:
    return _ORDER_NAMES.get(bt, "other")


# Periodic-table for is-metal detection (geometry / bond-perception fallback).
_METAL_Z = (set(range(21, 31)) | set(range(39, 49)) | set(range(57, 81))
            | set(range(89, 104)) |
            {3, 4, 11, 12, 13, 19, 20, 31, 37, 38, 49,
             50, 51, 55, 56, 81, 82, 83})


def _is_metal_z(z: int) -> bool:
    return z in _METAL_Z


def parse_multiframe_xyz(path: Path) -> Iterator[Tuple[str, List[Tuple[str, float, float, float]]]]:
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


def _frame_to_xyz_block(atoms: List[Tuple[str, float, float, float]]) -> str:
    lines = [str(len(atoms)), ""]
    for s, x, y, z in atoms:
        lines.append(f"{s} {x:.6f} {y:.6f} {z:.6f}")
    return "\n".join(lines)


def smiles_bond_multiset(smi: str) -> Optional[Dict]:
    """Build expected bond-order multiset from SMILES.

    Returns dict {
        "all": Counter[(sym_a, sym_b, order_str)],
        "by_order": Counter[order_str],
        "n_total_heavy_bonds": int (excluding metal bonds),
    }
    Metal-X bonds are tracked separately (typically dative / explicit anionic,
    SMILES order varies wildly so we down-weight them in the metric).
    """
    try:
        mol = Chem.MolFromSmiles(smi)
        if mol is None:
            return None
    except Exception:
        return None

    all_ms: Counter = Counter()
    by_order: Counter = Counter()
    ml_ms: Counter = Counter()
    for bond in mol.GetBonds():
        a = bond.GetBeginAtom()
        b = bond.GetEndAtom()
        sa, sb = a.GetSymbol(), b.GetSymbol()
        za, zb = a.GetAtomicNum(), b.GetAtomicNum()
        if za == 1 or zb == 1:
            continue
        order = _bond_order_str(bond.GetBondType())
        is_ma = _is_metal_z(za)
        is_mb = _is_metal_z(zb)
        sa_s, sb_s = sorted([sa, sb])
        key = (sa_s, sb_s, order)
        if is_ma or is_mb:
            ml_ms[key] += 1
        else:
            all_ms[key] += 1
            by_order[order] += 1
    return {
        "all": all_ms,
        "by_order": by_order,
        "ml": ml_ms,
        "n_total_heavy_bonds": sum(all_ms.values()),
    }


# YAML-overridable: detectors.bond_order.perception.timeout_s
_PERFRAME_TIMEOUT_S = _t("perception", "timeout_s", 10.0)

# Hueckel is O(N^3+) in C++ and can hang for tens of seconds on large
# fused-ring systems.  Above this organic-fragment size we skip Hueckel
# and use DetermineBonds(useHueckel=False), which still emits correct
# bond orders for the common single/double/triple/aromatic Kekule cases
# we measure.  Configurable via YAML for forensik.
#
# 2026-05-13 calibration: even sub-30-heavy-atom fragments occasionally
# hang the Hueckel solver indefinitely (RDKit C++ holds the GIL so Python
# SIGALRM cannot interrupt).  The bond-order multiset metric we emit is
# defined on (elem_a, elem_b, order) triples, which Kekule-detection via
# the cheaper DetermineBonds(useHueckel=False) recovers correctly for the
# vast majority of TMC ligands.  Default cap = 0 → Hueckel disabled
# globally; raise via YAML if a forensik wave needs the slower path.
_HUECKEL_MAX_ATOMS = int(_t("perception", "hueckel_max_atoms", 0))

# Hard per-frame wall-clock cap (seconds).  When exceeded the frame is
# marked perception_failed and the worker moves on.  SIGALRM-based —
# inside RDKit C++ it only fires once we return to Python, so this is
# a soft upper bound; the real protection is _HUECKEL_MAX_ATOMS above.
_PERFRAME_HARD_CAP_S = float(_t("perception", "perframe_hard_cap_s",
                                _PERFRAME_TIMEOUT_S))


def _alarm_handler(signum, frame):
    raise TimeoutError("bond perception timeout")


import signal as _signal


def xyz_bond_multiset(atoms: List[Tuple[str, float, float, float]],
                      total_charge: int = 0,
                      use_hueckel: Optional[bool] = None) -> Optional[Dict]:
    """Derive a bond-order multiset from XYZ via RDKit DetermineBonds.

    RDKit's xyz2mol (DetermineBonds) chokes on transition metals.  When a
    metal is present we strip the metal atoms before perception, which
    captures organic-fragment bond orders correctly (the metal-ligand
    bonds themselves are out-of-scope for this detector — they are
    covered by find_md_break).

    Hueckel use is auto-disabled above `_HUECKEL_MAX_ATOMS` heavy atoms in
    the organic fragment — it is O(N^3+) in C++ and can hang for tens of
    seconds on large fused-ring systems where the Python SIGALRM cannot
    interrupt the call.  Pass `use_hueckel=True/False` to force.
    """
    syms = [a[0] for a in atoms]
    try:
        zs = [Chem.PeriodicTable.GetAtomicNumber(Chem.GetPeriodicTable(), s)
              for s in syms]
    except Exception:
        return None
    has_metal = any(_is_metal_z(z) for z in zs)

    # Build XYZ excluding metals (organic fragment perception)
    org_atoms: List[Tuple[str, float, float, float]] = []
    for s, a in zip(syms, atoms):
        if not _is_metal_z(Chem.PeriodicTable.GetAtomicNumber(
                Chem.GetPeriodicTable(), s)):
            org_atoms.append(a)
    if not org_atoms:
        return {
            "all": Counter(), "by_order": Counter(),
            "n_total_heavy_bonds": 0, "perception_failed": False,
        }

    # Decide Hueckel use: auto-disable above the size cap.
    if use_hueckel is None:
        n_heavy = sum(1 for s, _x, _y, _z in org_atoms if s != "H")
        use_hueckel = (n_heavy <= _HUECKEL_MAX_ATOMS)

    block = _frame_to_xyz_block(org_atoms)
    # Per-frame timeout via SIGALRM (POSIX only) — soft (cannot interrupt
    # C code while it holds the GIL, but still useful as a backstop).
    _has_alarm = hasattr(_signal, "SIGALRM")
    _prev_handler = None
    if _has_alarm:
        try:
            _prev_handler = _signal.signal(_signal.SIGALRM, _alarm_handler)
            _signal.alarm(max(1, int(_PERFRAME_HARD_CAP_S)))
        except Exception:
            _has_alarm = False
    try:
        with _suppress_stderr_fd():
            mol = Chem.MolFromXYZBlock(block)
            if mol is None:
                return {"all": Counter(), "by_order": Counter(),
                        "n_total_heavy_bonds": 0, "perception_failed": True}
            try:
                rdDetermineBonds.DetermineBonds(mol, charge=0,
                                                useHueckel=use_hueckel,
                                                embedChiral=False)
            except (TimeoutError, Exception):
                try:
                    rdDetermineBonds.DetermineConnectivity(mol)
                except Exception:
                    return {"all": Counter(), "by_order": Counter(),
                            "n_total_heavy_bonds": 0,
                            "perception_failed": True}
    except TimeoutError:
        return {"all": Counter(), "by_order": Counter(),
                "n_total_heavy_bonds": 0, "perception_failed": True}
    except Exception:
        return {"all": Counter(), "by_order": Counter(),
                "n_total_heavy_bonds": 0, "perception_failed": True}
    finally:
        if _has_alarm:
            try:
                _signal.alarm(0)
                if _prev_handler is not None:
                    _signal.signal(_signal.SIGALRM, _prev_handler)
            except Exception:
                pass

    all_ms: Counter = Counter()
    by_order: Counter = Counter()
    for bond in mol.GetBonds():
        a = bond.GetBeginAtom()
        b = bond.GetEndAtom()
        if a.GetAtomicNum() == 1 or b.GetAtomicNum() == 1:
            continue
        sa, sb = a.GetSymbol(), b.GetSymbol()
        order = _bond_order_str(bond.GetBondType())
        sa_s, sb_s = sorted([sa, sb])
        all_ms[(sa_s, sb_s, order)] += 1
        by_order[order] += 1
    return {
        "all": all_ms,
        "by_order": by_order,
        "n_total_heavy_bonds": sum(all_ms.values()),
        "perception_failed": False,
    }


def compare_bonds(expected: Dict, observed: Dict) -> Dict:
    """Multiset-difference per (elem_a, elem_b, order) and per order."""
    if observed.get("perception_failed"):
        return {
            "perception_failed": True,
            "n_bonds_correct_order": 0,
            "n_bonds_wrong_order": 0,
            "n_bonds_missing": expected["n_total_heavy_bonds"],
            "n_bonds_extra": 0,
            "n_aromatic_correct": 0, "n_aromatic_expected": expected["by_order"].get("aromatic", 0),
            "n_double_correct": 0, "n_double_expected": expected["by_order"].get("double", 0),
            "n_triple_correct": 0, "n_triple_expected": expected["by_order"].get("triple", 0),
            "n_single_correct": 0, "n_single_expected": expected["by_order"].get("single", 0),
            "fraction_correct_order": 0.0,
        }

    exp_full = expected["all"]
    obs_full = observed["all"]

    # By-(elem-pair) only — used to detect "right pair, wrong order"
    exp_pair: Counter = Counter()
    for (a, b, _o), n in exp_full.items():
        exp_pair[(a, b)] += n
    obs_pair: Counter = Counter()
    for (a, b, _o), n in obs_full.items():
        obs_pair[(a, b)] += n

    n_correct_full = 0
    for k in set(exp_full) & set(obs_full):
        n_correct_full += min(exp_full[k], obs_full[k])

    n_correct_pair = 0
    for k in set(exp_pair) & set(obs_pair):
        n_correct_pair += min(exp_pair[k], obs_pair[k])

    # "wrong order" = pair matches but order doesn't
    n_wrong_order = max(0, n_correct_pair - n_correct_full)

    n_missing = max(0, sum(exp_full.values()) - n_correct_pair)
    n_extra = max(0, sum(obs_full.values()) - n_correct_pair)

    # Per-order
    def per_order_correct(order: str) -> int:
        c = 0
        for k in set(exp_full) & set(obs_full):
            if k[2] == order:
                c += min(exp_full[k], obs_full[k])
        return c

    n_total_exp = expected["n_total_heavy_bonds"]
    frac = (n_correct_full / n_total_exp) if n_total_exp > 0 else 1.0

    return {
        "perception_failed": False,
        "n_bonds_correct_order": n_correct_full,
        "n_bonds_wrong_order": n_wrong_order,
        "n_bonds_missing": n_missing,
        "n_bonds_extra": n_extra,
        "n_aromatic_correct": per_order_correct("aromatic"),
        "n_aromatic_expected": expected["by_order"].get("aromatic", 0),
        "n_double_correct": per_order_correct("double"),
        "n_double_expected": expected["by_order"].get("double", 0),
        "n_triple_correct": per_order_correct("triple"),
        "n_triple_expected": expected["by_order"].get("triple", 0),
        "n_single_correct": per_order_correct("single"),
        "n_single_expected": expected["by_order"].get("single", 0),
        "fraction_correct_order": round(frac, 4),
    }


# ---------------------------------------------------------------------------
# SMILES-pool resolution
# ---------------------------------------------------------------------------

def _sanitize(s: str) -> str:
    return re.sub(r"[^A-Za-z0-9]", "_", s)


def load_pool(pool_files: List[Path]) -> Dict[str, str]:
    out: Dict[str, str] = {}
    for pf in pool_files:
        if not pf.exists():
            continue
        for line in pf.read_text().splitlines():
            if "|" not in line or line.startswith("#"):
                continue
            label, smi = line.split("|", 1)
            label = label.strip()
            smi = smi.strip()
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
    if m:
        return _sanitize(m.group(1))
    return None


_CLASS_PREFIX_RE = re.compile(r"^(0?\d{1,3}|D\d+|X\d+)")


def class_of(filename: str, smi: str = "") -> str:
    """Coarse chemistry class — 5-class system.

    Mirrors ``find_topology_loss.class_of``.  Returns one of
    ``no_metal``/``sigma``/``hapto``/``multi-sigma``/``multi-hapto``.
    Pass ``smi`` for accurate (SMILES-based) classification — falls back
    to filename heuristic otherwise.
    """
    if smi:
        try:
            from delfin.weddell.detectors.find_topology_loss import class_of as _topo_class_of
            return _topo_class_of(filename, smi)
        except Exception:
            pass
    stem = filename[:-4] if filename.endswith(".xyz") else filename
    if stem.startswith("X10"):
        return "sigma"
    if stem.startswith("D"):
        return "hapto"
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


# ---------------------------------------------------------------------------
# Main scan
# ---------------------------------------------------------------------------

# Worker function — executed in a child process per XYZ file.
# Returns a dict with all records + aggregate counters so the main process
# can stream JSONL + accumulate totals without further synchronization.
def _process_one_file(
    fpath_str: str,
    lookup_smi: Optional[str],
    max_frames_per_file: int,
) -> Dict:
    """Compute bond-order metrics for a single XYZ file.

    `lookup_smi` is the pre-resolved SMILES (None if not found in pool/header).
    Returns:
        {
          'file': name,
          'class': cls,
          'status': 'ok'|'unmapped'|'parse_failed',
          'records': List[Dict]   (JSONL rows),
          'sums':    Dict[str,int],
          'sum_total_exp': int,
          'n_frames': int,
          'n_perception_fail': int,
        }
    """
    f = Path(fpath_str)
    out: Dict = {
        "file": f.name,
        "records": [],
        "sums": defaultdict(int),
        "sum_correct": 0,
        "sum_total_exp": 0,
        "n_frames": 0,
        "n_perception_fail": 0,
        "status": "ok",
    }

    smi = lookup_smi
    if smi is None:
        # Header lookup is best-effort and was attempted upstream when the
        # caller had access to the pool; here we just mark unmapped.
        out["status"] = "unmapped"
        out["class"] = class_of(f.name, "")
        out["records"].append({"file": f.name, "error": "smiles not found"})
        return out

    out["class"] = class_of(f.name, smi)

    exp = smiles_bond_multiset(smi)
    if exp is None:
        out["status"] = "parse_failed"
        out["records"].append(
            {"file": f.name, "smiles": smi, "error": "smiles parse failed"})
        return out

    cls = out["class"]
    for fi, (hdr, atoms) in enumerate(parse_multiframe_xyz(f)):
        if max_frames_per_file and fi >= max_frames_per_file:
            break
        obs = xyz_bond_multiset(atoms)
        if obs is None:
            continue
        metrics = compare_bonds(exp, obs)
        if metrics.get("perception_failed"):
            out["n_perception_fail"] += 1
        rec = {
            "file": f.name, "frame": fi, "class": cls, "smiles": smi,
            **metrics,
        }
        out["records"].append(rec)
        out["n_frames"] += 1
        out["sum_correct"] += metrics["n_bonds_correct_order"]
        out["sum_total_exp"] += exp["n_total_heavy_bonds"]
        for k in ("n_bonds_correct_order", "n_bonds_wrong_order",
                  "n_bonds_missing", "n_bonds_extra",
                  "n_aromatic_correct", "n_aromatic_expected",
                  "n_double_correct", "n_double_expected",
                  "n_triple_correct", "n_triple_expected",
                  "n_single_correct", "n_single_expected"):
            out["sums"][k] += metrics.get(k, 0)
    # ProcessPoolExecutor pickles results → convert defaultdict to plain dict
    out["sums"] = dict(out["sums"])
    return out


def _resolve_smiles(f: Path, lookup: Dict[str, str]) -> Optional[str]:
    """Pool-then-header SMILES lookup for one XYZ file (main-process side)."""
    smi = lookup.get(label_from_filename(f.name))
    if smi is None:
        for hdr, _atoms in parse_multiframe_xyz(f):
            lab_h = label_from_header(hdr)
            if lab_h:
                smi = lookup.get(lab_h)
            break
    return smi


def scan_archive(archive_dir: Path, lookup: Dict[str, str],
                 sample: int, seed: int,
                 max_frames_per_file: int,
                 workers: int = 1) -> Dict:
    files = sorted(f for f in archive_dir.glob("*.xyz") if f.stat().st_size > 0)
    n_total = len(files)
    if sample and sample < n_total:
        rng = random.Random(seed)
        files = rng.sample(files, sample)

    out_path = archive_dir.parent / f"{archive_dir.name}_bondorder.jsonl"

    n_files_done = 0
    n_files_unmapped = 0
    n_perception_fail = 0
    n_frames = 0
    sums: Dict[str, int] = defaultdict(int)
    per_class: Dict[str, Dict[str, int]] = defaultdict(lambda: {
        "n_frames": 0, "sum_correct": 0, "sum_total_exp": 0,
        "sum_perception_fail": 0,
    })

    # Pre-resolve SMILES on the main process (header parse is cheap; lets us
    # ship just a string to each worker instead of the full pool dict).
    tasks: List[Tuple[str, Optional[str]]] = [
        (str(f), _resolve_smiles(f, lookup)) for f in files
    ]

    def _accumulate(file_out: Dict) -> None:
        nonlocal n_files_done, n_files_unmapped, n_perception_fail, n_frames
        st = file_out.get("status")
        if st in ("unmapped", "parse_failed"):
            n_files_unmapped += 1
        else:
            n_files_done += 1
        n_perception_fail += file_out.get("n_perception_fail", 0)
        n_frames += file_out.get("n_frames", 0)
        cls = file_out.get("class", "sigma")
        per_class[cls]["n_frames"] += file_out.get("n_frames", 0)
        per_class[cls]["sum_correct"] += file_out.get("sum_correct", 0)
        per_class[cls]["sum_total_exp"] += file_out.get("sum_total_exp", 0)
        per_class[cls]["sum_perception_fail"] += file_out.get(
            "n_perception_fail", 0)
        for k, v in file_out.get("sums", {}).items():
            sums[k] += v

    with open(out_path, "w") as out:
        if workers <= 1:
            for fpath_str, smi in tasks:
                file_out = _process_one_file(
                    fpath_str, smi, max_frames_per_file)
                for rec in file_out["records"]:
                    out.write(json.dumps(rec) + "\n")
                _accumulate(file_out)
        else:
            # mp.Pool with maxtasksperchild=1 + ready-first harvesting.
            # We submit ALL tasks at once, then drain `AsyncResult`s in the
            # order they finish (ready() true), retrying after short sleeps.
            # Any task that exceeds `per_task_timeout_s` is marked as a
            # perception_failure placeholder so the pool isn't blocked by a
            # single C-code hang.  This way fast tasks aren't stuck behind
            # a slow one in submission order.
            per_task_timeout_s = max(
                int(_PERFRAME_HARD_CAP_S),
                int(_t("perception", "per_task_timeout_s", 30)),
            )
            ctx = _mp.get_context("fork")
            import time as _time

            def _placeholder(fpath_str: str, smi: Optional[str],
                             err_msg: str, n_fail: int) -> Dict:
                return {
                    "file": Path(fpath_str).name,
                    "records": [{
                        "file": Path(fpath_str).name,
                        "error": err_msg,
                    }],
                    "sums": {},
                    "sum_correct": 0,
                    "sum_total_exp": 0,
                    "n_frames": 0,
                    "n_perception_fail": n_fail,
                    "status": "parse_failed",
                    "class": class_of(Path(fpath_str).name, smi or ""),
                }

            n_tasks = len(tasks)
            # Process in batches of `workers * 8` so a single C-code hang only
            # delays a small slice of the work, and recycling the pool gives
            # the OS a chance to reclaim memory.  Each batch reuses the same
            # `_placeholder` recovery path.
            batch_size = max(1, workers * 8)
            i = 0
            while i < n_tasks:
                chunk = tasks[i:i + batch_size]
                proc = min(workers, len(chunk))
                pool = ctx.Pool(processes=proc, maxtasksperchild=1)
                try:
                    # Submit all tasks in this batch.
                    submissions: List[Tuple[int, "any", float]] = []
                    for k in range(len(chunk)):
                        ar = pool.apply_async(
                            _process_one_file,
                            args=(chunk[k][0], chunk[k][1],
                                  max_frames_per_file))
                        submissions.append((k, ar, _time.time()))

                    pending = list(submissions)
                    while pending:
                        # Harvest all currently-ready results first (fast path).
                        next_pending: List[Tuple[int, "any", float]] = []
                        progress = False
                        for k, ar, t_start in pending:
                            if ar.ready():
                                progress = True
                                try:
                                    file_out = ar.get(timeout=0)
                                except Exception as exc:
                                    file_out = _placeholder(
                                        chunk[k][0], chunk[k][1],
                                        f"worker: {exc}", 0)
                                for rec in file_out["records"]:
                                    out.write(json.dumps(rec) + "\n")
                                _accumulate(file_out)
                            elif (_time.time() - t_start) > per_task_timeout_s:
                                # This task is stuck; record placeholder and
                                # drop it.  The underlying C call will continue
                                # in the pool but will be killed when we
                                # pool.terminate() below.
                                progress = True
                                file_out = _placeholder(
                                    chunk[k][0], chunk[k][1],
                                    f"timeout after {per_task_timeout_s}s", 1)
                                for rec in file_out["records"]:
                                    out.write(json.dumps(rec) + "\n")
                                _accumulate(file_out)
                            else:
                                next_pending.append((k, ar, t_start))
                        pending = next_pending
                        if pending and not progress:
                            _time.sleep(0.1)
                finally:
                    try:
                        pool.terminate()
                    except Exception:
                        pass
                    try:
                        pool.join()
                    except Exception:
                        pass
                i += batch_size

    # Aggregate
    total_exp = sums["n_aromatic_expected"] + sums["n_double_expected"] + \
                sums["n_triple_expected"] + sums["n_single_expected"]
    total_correct = sums["n_bonds_correct_order"]
    pct_correct = (100.0 * total_correct / total_exp) if total_exp else 0.0
    pct_wrong_order = (100.0 * sums["n_bonds_wrong_order"] / total_exp) if total_exp else 0.0

    def per_order_pct(order: str) -> float:
        exp = sums[f"n_{order}_expected"]
        cor = sums[f"n_{order}_correct"]
        return (100.0 * cor / exp) if exp else 0.0

    cls_summary = {}
    for cls, d in per_class.items():
        pct = (100.0 * d["sum_correct"] / d["sum_total_exp"]) if d["sum_total_exp"] else 0.0
        cls_summary[cls] = {
            "n_frames": d["n_frames"],
            "pct_bonds_correct_order": round(pct, 2),
            "n_perception_fail": d["sum_perception_fail"],
        }

    return {
        "archive": str(archive_dir),
        "n_files_done": n_files_done,
        "n_files_unmapped": n_files_unmapped,
        "n_files_total": n_total,
        "n_frames": n_frames,
        "n_perception_fail": n_perception_fail,
        "pct_bonds_correct_order": round(pct_correct, 2),
        "pct_bonds_wrong_order": round(pct_wrong_order, 2),
        "pct_aromatic_correct": round(per_order_pct("aromatic"), 2),
        "pct_double_correct": round(per_order_pct("double"), 2),
        "pct_triple_correct": round(per_order_pct("triple"), 2),
        "pct_single_correct": round(per_order_pct("single"), 2),
        "per_class": cls_summary,
        "jsonl_path": str(out_path),
    }


def main() -> int:
    ap = argparse.ArgumentParser(description="F27 Bond-Order Preservation detector")
    ap.add_argument("archives", nargs="+", help="One or more <archive>/<run> dirs")
    ap.add_argument("--sample", type=int, default=200, help="Random N files (0 = all)")
    ap.add_argument("--seed", type=int, default=0)
    ap.add_argument("--max-frames-per-file", type=int, default=4)
    ap.add_argument("--pool-files", default="",
                    help="Comma-sep SMILES pool files (LABEL|SMILES); "
                         "default: WEDDELL_SMILES_POOL")
    ap.add_argument("--workers", type=int, default=0,
                    help="Parallel worker processes (0 = auto = min(cpu, 16); "
                         "1 = sequential). Each worker runs xyz2mol "
                         "DetermineBonds on one XYZ at a time.")
    args = ap.parse_args()

    # Auto-detect workers when not specified.  Bond-order perception
    # (DetermineBonds w/ Hueckel) is ~0.5s per frame on average, so even
    # modest pools (10k files × 4 frames ≈ 20000 frames) need >>1 process
    # to fit a 1800s detector timeout budget.
    if args.workers == 0:
        try:
            n_cpu = os.cpu_count() or 4
        except Exception:
            n_cpu = 4
        args.workers = max(1, min(n_cpu, 16))

    if args.pool_files:
        pool_files = [Path(p) for p in args.pool_files.split(",")]
    else:
        pool = _config.smiles_pool()
        if not pool:
            print("ERROR: no SMILES pool: pass --pool-files or set "
                  "WEDDELL_SMILES_POOL", file=sys.stderr)
            return 2
        pool_files = [Path(pool)]
    lookup = load_pool(pool_files)
    print(f"loaded {len(lookup)} label->SMILES mappings", file=sys.stderr)

    rows: List[Dict] = []
    for arc in args.archives:
        path = Path(arc)
        if not path.is_dir():
            print(f"WARN: {arc} not a dir", file=sys.stderr)
            continue
        stats = scan_archive(path, lookup,
                             sample=args.sample, seed=args.seed,
                             max_frames_per_file=args.max_frames_per_file,
                             workers=args.workers)
        rows.append(stats)

    print()
    print(f"{'archive':<35} {'files':>6} {'frames':>7} "
          f"{'%bond_ok':>9} {'%wrong':>8} "
          f"{'%arom':>7} {'%dbl':>6} {'%trp':>6} {'%sgl':>6} {'percep_fail':>12}")
    for r in rows:
        print(f"{Path(r['archive']).name:<35} "
              f"{r['n_files_done']:>6} "
              f"{r['n_frames']:>7} "
              f"{r['pct_bonds_correct_order']:>8.2f}% "
              f"{r['pct_bonds_wrong_order']:>7.2f}% "
              f"{r['pct_aromatic_correct']:>6.2f}% "
              f"{r['pct_double_correct']:>5.2f}% "
              f"{r['pct_triple_correct']:>5.2f}% "
              f"{r['pct_single_correct']:>5.2f}% "
              f"{r['n_perception_fail']:>12}")

    return 0


if __name__ == "__main__":
    sys.exit(main())
