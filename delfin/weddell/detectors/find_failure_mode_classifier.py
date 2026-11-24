#!/usr/bin/env python
"""Failure-Mode Classifier — categorize DELFIN conversion failures into 8 classes.

Universal, geometry/log-based, no SMILES/refcode hardcodes. Pure analytical
(no QM/DFT). Combines pool_evaluator log evidence with XYZ-geometry signals.

Failure-mode classes (in disambiguation priority order)
-------------------------------------------------------
  1. PARSE_ERROR       SMILES not parseable (RDKit MolFromSmiles fail)
                       evidence: pool error contains 'parse'/'smiles'/'rdkit'/None mol
                       evidence: NO XYZ in archive AND error references SMILES
  2. TIMEOUT           pool error == 'timeout' OR ms_elapsed >= 1800000 (1800 s wall)
  3. ETKDG_FAIL        pool error mentions 'embed'/'ETKDG'/'conformer' OR
                       n_isomers_returned == 0 with error containing 'embed'
                       evidence: NO XYZ AND not timeout AND not parse
  4. UFF_FAIL          pool error mentions 'uff'/'force field'/'energy minim'/
                       'openbabel' OR NaN/Inf coordinates in XYZ
  5. EMPTY_OUTPUT      XYZ file exists but n_atoms == 0
  6. TOPOLOGY_BROKEN   XYZ exists but topology jsonl shows
                       n_M_L_bonds_observed == 0 (metal isolated) OR
                       all isomers of a sid have M_L_intactness == 0
  7. CONVERSION_NONSENSE  XYZ exists, atoms physically impossible:
                          min(d_HH) < 0.5 Å OR max(d_M-D) > 5.0 Å OR
                          any atom has |coord| > 100 Å (escaped to infinity)
  8. OK_BUT_INCOMPLETE n_isomers_observed < expected (heuristic: expected >=3)
                       AND no other failure flag set
  --                  OK         success, no failure flagged
  --                  UNKNOWN    no pool jsonl entry AND no XYZ in archive

Disambiguation order (first match wins; produces primary_class):
  PARSE_ERROR > TIMEOUT > ETKDG_FAIL > UFF_FAIL > EMPTY_OUTPUT >
  TOPOLOGY_BROKEN > CONVERSION_NONSENSE > OK_BUT_INCOMPLETE > OK > UNKNOWN

CLI
---
    python find_failure_mode_classifier.py \
        --pool-jsonl results/old_pool_runs/iter16_smoke_500__*.jsonl \
        --archive-dir <archive-dir> \
        --output <archive-dir>_failuremode.jsonl

Multiple --pool-jsonl arguments are accepted (later ones override earlier).
If no --pool-jsonl, only XYZ-based heuristics are applied.

Output JSONL (one record per smiles_id processed):
    {smiles_id, smiles, status (raw pool status), ms_elapsed, error_msg,
     n_atoms_observed, n_isomers_expected, n_isomers_observed,
     primary_class, secondary_signal, recurring_pattern, has_xyz}

Aggregate Markdown table printed to stdout.

Constraints honoured
--------------------
  - READ-ONLY on existing data
  - Pure analytical/geometric (no QM)
  - Universal: no refcode/SMILES/element hardcodes for failure detection
"""
from __future__ import annotations

import argparse
import glob
import json
import math
import os
import re
import sys
from collections import Counter, defaultdict
from pathlib import Path
from typing import Optional

# YAML-overridable thresholds (canonical config: detector_thresholds.yaml)
from delfin.weddell.detectors.calibration_framework import load_runtime_thresholds_for  # noqa: E402


def _runtime_thresholds(metric: str) -> dict:
    return load_runtime_thresholds_for("failure_mode_classifier", metric)


def _t(metric: str, key: str, default):
    return _runtime_thresholds(metric).get(key, default)


def _tv(metric: str, key: str, default):
    """Scalar variant: unwraps {"value": x} stats-dict overrides."""
    v = _t(metric, key, default)
    if isinstance(v, dict):
        return v.get("value", default)
    return v


# Module-level magic-number defaults (overridable via YAML; backwards-
# compatible byte-identical when YAML absent).
_TIMEOUT_MS_DEFAULT = 1_800_000          # ms_elapsed >= 1800 s -> TIMEOUT
_HH_MIN_DEFAULT = 0.5                    # min(d_HH) < 0.5 Å -> CONVERSION_NONSENSE
_MD_MAX_DEFAULT = 5.0                    # max(d_M-D) > 5.0 Å -> CONVERSION_NONSENSE
_COORD_EXTREME_ABS_DEFAULT = 100.0       # |coord| > 100 Å -> escaped
_INCOMPLETE_MIN_EXPECTED_DEFAULT = 3     # expected isomers >=3 -> can be flagged

# Atomic numbers / vdW radii reused for transition-metal detection
_TM_Z = set(range(21, 31)) | set(range(39, 49)) | set(range(57, 81))
_LANTH_Z = set(range(57, 72))
_ACT_Z = set(range(89, 104))
_METAL_Z = _TM_Z | _ACT_Z | {3, 11, 12, 19, 20, 37, 38, 55, 56, 4, 13, 31, 49, 50, 81, 82, 83}

# minimal element->Z lookup
_SYMBOLS = (
    "H He Li Be B C N O F Ne Na Mg Al Si P S Cl Ar K Ca "
    "Sc Ti V Cr Mn Fe Co Ni Cu Zn Ga Ge As Se Br Kr Rb Sr Y Zr "
    "Nb Mo Tc Ru Rh Pd Ag Cd In Sn Sb Te I Xe Cs Ba La Ce Pr Nd "
    "Pm Sm Eu Gd Tb Dy Ho Er Tm Yb Lu Hf Ta W Re Os Ir Pt Au Hg "
    "Tl Pb Bi Po At Rn Fr Ra Ac Th Pa U Np Pu Am Cm Bk Cf Es Fm "
    "Md No Lr"
).split()
_SYM_TO_Z = {s: i + 1 for i, s in enumerate(_SYMBOLS)}


# ---------------------------------------------------------------------------
# XYZ parsing — accept multi-frame, return first frame (we only need geometry
# evidence, not isomer-level breakdown for THIS detector).
# ---------------------------------------------------------------------------
def parse_xyz_first_frame(path: str) -> Optional[tuple[list[str], list[tuple[float, float, float]]]]:
    """Return (symbols, coords) of first frame, or None on failure."""
    try:
        with open(path, "r", encoding="utf-8", errors="replace") as f:
            lines = f.readlines()
    except OSError:
        return None
    if len(lines) < 2:
        return None
    try:
        nat = int(lines[0].strip())
    except ValueError:
        return None
    if nat <= 0:
        return [], []
    if len(lines) < 2 + nat:
        return None
    syms: list[str] = []
    coords: list[tuple[float, float, float]] = []
    for i in range(2, 2 + nat):
        parts = lines[i].split()
        if len(parts) < 4:
            return None
        try:
            x, y, z = float(parts[1]), float(parts[2]), float(parts[3])
        except ValueError:
            return None
        syms.append(parts[0])
        coords.append((x, y, z))
    return syms, coords


def _all_frames_n_atoms(path: str) -> list[int]:
    """Walk the file, return list of n_atoms for each frame; [] if unparseable."""
    try:
        with open(path, "r", encoding="utf-8", errors="replace") as f:
            lines = f.readlines()
    except OSError:
        return []
    out: list[int] = []
    i = 0
    while i < len(lines):
        s = lines[i].strip()
        if s.isdigit():
            try:
                n = int(s)
            except ValueError:
                break
            out.append(n)
            i += 2 + n
        else:
            i += 1
    return out


# ---------------------------------------------------------------------------
# Geometric heuristics for CONVERSION_NONSENSE
# ---------------------------------------------------------------------------
def _dist(a, b) -> float:
    return math.sqrt((a[0] - b[0]) ** 2 + (a[1] - b[1]) ** 2 + (a[2] - b[2]) ** 2)


def _has_extreme_coords(coords) -> bool:
    cap = _tv("coord_extreme", "abs_max", _COORD_EXTREME_ABS_DEFAULT)
    for c in coords:
        if any((not math.isfinite(v)) or abs(v) > cap for v in c):
            return True
    return False


def _min_HH(coords, syms) -> Optional[float]:
    h_idx = [i for i, s in enumerate(syms) if s == "H"]
    if len(h_idx) < 2:
        return None
    m = float("inf")
    for ai in range(len(h_idx)):
        for bi in range(ai + 1, len(h_idx)):
            d = _dist(coords[h_idx[ai]], coords[h_idx[bi]])
            if d < m:
                m = d
    return m if math.isfinite(m) else None


def _max_M_donor(coords, syms) -> Optional[float]:
    """For each metal atom, find nearest non-metal neighbour (the 'donor candidate')
    and return the largest such M-D distance across all metals. >5 Å is suspicious.
    """
    metal_idx = [i for i, s in enumerate(syms) if _SYM_TO_Z.get(s, 0) in _METAL_Z]
    if not metal_idx:
        return None
    worst = -1.0
    for mi in metal_idx:
        nearest = float("inf")
        for j, sj in enumerate(syms):
            if j == mi:
                continue
            if sj == "H":
                continue
            if _SYM_TO_Z.get(sj, 0) in _METAL_Z:
                continue
            d = _dist(coords[mi], coords[j])
            if d < nearest:
                nearest = d
        if math.isfinite(nearest) and nearest > worst:
            worst = nearest
    return worst if worst > 0 else None


# ---------------------------------------------------------------------------
# Topology jsonl reader — sid -> list of {file, n_M_L_bonds_observed, M_L_intactness}
# ---------------------------------------------------------------------------
def load_topology_jsonl(path: str) -> dict[str, list[dict]]:
    """Map smiles_id -> list of per-isomer dicts (n_M_L_bonds_observed,
    M_L_intactness, topology_match). sid is derived from the file column by
    stripping .xyz and isomer-suffix patterns (none in this archive layout —
    file == sid.xyz)."""
    out: dict[str, list[dict]] = defaultdict(list)
    if not os.path.exists(path):
        return {}
    with open(path, "r", encoding="utf-8", errors="replace") as f:
        for line in f:
            try:
                j = json.loads(line)
            except Exception:
                continue
            fname = j.get("file", "")
            if not fname:
                continue
            sid = fname[:-4] if fname.endswith(".xyz") else fname
            out[sid].append(
                dict(
                    n_M_L_bonds_observed=j.get("n_M_L_bonds_observed", -1),
                    n_M_L_bonds_expected=j.get("n_M_L_bonds_expected", -1),
                    M_L_intactness=j.get("M_L_intactness", -1.0),
                    topology_match=bool(j.get("topology_match", False)),
                )
            )
    return out


# ---------------------------------------------------------------------------
# Pool jsonl loader
# ---------------------------------------------------------------------------
def load_pool_jsonl(paths: list[str]) -> dict[str, dict]:
    """Map smiles_id -> latest pool record across all given paths."""
    out: dict[str, dict] = {}
    for p in paths:
        if not os.path.exists(p):
            print(f"[WARN] pool jsonl not found: {p}", file=sys.stderr)
            continue
        with open(p, "r", encoding="utf-8", errors="replace") as f:
            for line in f:
                try:
                    j = json.loads(line)
                except Exception:
                    continue
                sid = j.get("smiles_id")
                if sid:
                    out[sid] = j
    return out


# ---------------------------------------------------------------------------
# Pattern extraction — derive recurring grouping key from sid
# ---------------------------------------------------------------------------
_SID_PATTERN_RE = re.compile(
    r"^(?:X10|D|D2)-[A-Z0-9]+_(\d[dfp]?)_([A-Z][a-z]?)_CN(\d+)"
)


def sid_pattern_key(sid: str) -> Optional[str]:
    """Extract '<row>_<element>_CN<n>' from sid like 'X10-SYS0002_3d_Co_CN3_hetero'."""
    m = _SID_PATTERN_RE.match(sid)
    if m:
        return f"{m.group(1)}_{m.group(2)}_CN{m.group(3)}"
    # Fallback: try other shapes
    m2 = re.match(r"^[^-]+-[A-Z0-9]+_(.+?)(?:_homo|_hetero|$)", sid)
    if m2:
        return m2.group(1)
    return None


def _ml_intact_zero(topo_records: list[dict]) -> bool:
    if not topo_records:
        return False
    return all((r.get("n_M_L_bonds_observed") == 0) for r in topo_records)


# ---------------------------------------------------------------------------
# Classification core
# ---------------------------------------------------------------------------
_RGX_PARSE = re.compile(r"\b(parse|smiles|rdkit|MolFromSmiles|valenc|sanitiz)", re.I)
_RGX_TIMEOUT = re.compile(r"\btimeout\b", re.I)
_RGX_EMBED = re.compile(r"\b(embed|etkdg|conformer|distance.geom)", re.I)
_RGX_UFF = re.compile(r"\b(uff|force.?field|openbabel|obff|minimi[sz]e|energy.minim)", re.I)


def classify_one(
    sid: str,
    pool_rec: Optional[dict],
    archive_dir: Optional[str],
    topo_map: dict[str, list[dict]],
) -> dict:
    out: dict = {
        "smiles_id": sid,
        "smiles": pool_rec.get("smiles", "") if pool_rec else "",
        "status": "ok" if (pool_rec and pool_rec.get("error") is None) else (
            (str(pool_rec.get("error"))[:120] if pool_rec else "no_pool_entry")
        ),
        "ms_elapsed": int(round((pool_rec.get("t_total", 0.0) or 0.0) * 1000)) if pool_rec else 0,
        "error_msg": str(pool_rec.get("error"))[:200] if (pool_rec and pool_rec.get("error") is not None) else "",
        "n_atoms_observed": 0,
        "n_isomers_expected": 0,
        "n_isomers_observed": int(pool_rec.get("n_isomers_returned", 0)) if pool_rec else 0,
        "primary_class": "OK",
        "secondary_signal": "",
        "recurring_pattern": "",
        "has_xyz": False,
    }

    # Expected isomers heuristic: pool returns theoretical_count
    if pool_rec:
        tc = (pool_rec.get("theoretical_coverage") or {}).get("theoretical_count", 0)
        out["n_isomers_expected"] = int(tc) if tc else max(out["n_isomers_observed"], 0)

    # Locate XYZ
    xyz_path = None
    if archive_dir:
        cand = os.path.join(archive_dir, sid + ".xyz")
        if os.path.exists(cand):
            xyz_path = cand
            out["has_xyz"] = True

    # Geometry signals (default None / 0)
    n_atoms = 0
    extreme = False
    min_hh: Optional[float] = None
    max_md: Optional[float] = None
    if xyz_path:
        per_frame_nat = _all_frames_n_atoms(xyz_path)
        n_atoms = per_frame_nat[0] if per_frame_nat else 0
        out["n_atoms_observed"] = n_atoms
        if n_atoms > 0:
            parsed = parse_xyz_first_frame(xyz_path)
            if parsed is not None:
                syms, coords = parsed
                if coords:
                    extreme = _has_extreme_coords(coords)
                    min_hh = _min_HH(coords, syms)
                    max_md = _max_M_donor(coords, syms)

    # Topology evidence
    topo_recs = topo_map.get(sid, [])
    topo_zero = _ml_intact_zero(topo_recs) if topo_recs else False

    err = (pool_rec.get("error") if pool_rec else None)
    err_str = str(err) if err is not None else ""
    ms = out["ms_elapsed"]

    # Disambiguation order ---------------------------------------------------
    # 1. PARSE_ERROR: explicit SMILES/RDKit failure AND no XYZ produced
    if err and _RGX_PARSE.search(err_str) and not xyz_path:
        out["primary_class"] = "PARSE_ERROR"
        out["secondary_signal"] = f"pool error: {err_str[:60]}"
    # 2. TIMEOUT: explicit timeout or ms >= timeout_ms threshold
    elif (err and _RGX_TIMEOUT.search(err_str)) or ms >= _tv(
        "timeout", "ms", _TIMEOUT_MS_DEFAULT
    ):
        out["primary_class"] = "TIMEOUT"
        out["secondary_signal"] = f"ms_elapsed={ms}, error={err_str[:60]}"
    # 3. ETKDG_FAIL: embed/conformer message OR (no XYZ AND n_isomers==0 AND not timeout)
    elif err and _RGX_EMBED.search(err_str):
        out["primary_class"] = "ETKDG_FAIL"
        out["secondary_signal"] = f"pool error: {err_str[:60]}"
    elif (not xyz_path) and out["n_isomers_observed"] == 0 and pool_rec is not None and err is not None:
        # Fallback: any error without XYZ that isn't UFF or parse goes here
        if not _RGX_UFF.search(err_str):
            out["primary_class"] = "ETKDG_FAIL"
            out["secondary_signal"] = f"no XYZ + n_iso=0; pool error: {err_str[:60]}"
        else:
            out["primary_class"] = "UFF_FAIL"
            out["secondary_signal"] = f"pool error: {err_str[:60]}"
    # 4. UFF_FAIL: explicit UFF/openbabel signal OR Inf/NaN coordinates
    elif (err and _RGX_UFF.search(err_str)) or extreme:
        out["primary_class"] = "UFF_FAIL"
        out["secondary_signal"] = (
            "extreme coords (>100 Å or NaN)" if extreme else f"pool error: {err_str[:60]}"
        )
    # 5. EMPTY_OUTPUT: XYZ exists, n_atoms == 0
    elif xyz_path and n_atoms == 0:
        out["primary_class"] = "EMPTY_OUTPUT"
        out["secondary_signal"] = "XYZ file present but 0 atoms"
    # 6. TOPOLOGY_BROKEN: all isomers metal-isolated
    elif topo_zero:
        out["primary_class"] = "TOPOLOGY_BROKEN"
        out["secondary_signal"] = (
            f"all {len(topo_recs)} topology entries: n_M_L_bonds_observed=0"
        )
    # 7. CONVERSION_NONSENSE: extreme HH or extreme M-D distances
    elif (min_hh is not None and min_hh < _tv(
        "nonsense", "hh_min", _HH_MIN_DEFAULT
    )) or (max_md is not None and max_md > _tv(
        "nonsense", "md_max", _MD_MAX_DEFAULT
    )):
        hh_min_t = _tv("nonsense", "hh_min", _HH_MIN_DEFAULT)
        md_max_t = _tv("nonsense", "md_max", _MD_MAX_DEFAULT)
        out["primary_class"] = "CONVERSION_NONSENSE"
        sigs = []
        if min_hh is not None and min_hh < hh_min_t:
            sigs.append(f"min(d_HH)={min_hh:.3f} Å (<{hh_min_t})")
        if max_md is not None and max_md > md_max_t:
            sigs.append(f"max(d_M-D)={max_md:.3f} Å (>{md_max_t})")
        out["secondary_signal"] = "; ".join(sigs)
    # 8. OK_BUT_INCOMPLETE: success but fewer isomers than expected
    elif (
        pool_rec is not None
        and err is None
        and out["n_isomers_expected"] >= _tv(
            "incomplete", "min_expected", _INCOMPLETE_MIN_EXPECTED_DEFAULT
        )
        and out["n_isomers_observed"] < out["n_isomers_expected"]
    ):
        out["primary_class"] = "OK_BUT_INCOMPLETE"
        out["secondary_signal"] = (
            f"got {out['n_isomers_observed']}/{out['n_isomers_expected']} expected isomers"
        )
    elif pool_rec is None and not xyz_path:
        out["primary_class"] = "UNKNOWN"
        out["secondary_signal"] = "no pool entry and no XYZ in archive"
    else:
        out["primary_class"] = "OK"

    # Recurring pattern key (filled in second pass)
    return out


# ---------------------------------------------------------------------------
# Aggregate / pattern second pass
# ---------------------------------------------------------------------------
def annotate_recurring(records: list[dict]) -> None:
    """Populate recurring_pattern: '<count>/<total> such SIDs in same pattern key'."""
    pattern_total: Counter = Counter()
    pattern_class: dict[tuple[str, str], int] = defaultdict(int)
    for r in records:
        key = sid_pattern_key(r["smiles_id"]) or "OTHER"
        pattern_total[key] += 1
        pattern_class[(key, r["primary_class"])] += 1

    for r in records:
        if r["primary_class"] in ("OK",):
            continue
        key = sid_pattern_key(r["smiles_id"]) or "OTHER"
        n_class = pattern_class[(key, r["primary_class"])]
        n_total = pattern_total[key]
        if n_total >= 3:
            r["recurring_pattern"] = (
                f"{key}: {n_class}/{n_total} ({100.0 * n_class / n_total:.0f}%) "
                f"of this pattern flagged {r['primary_class']}"
            )
        else:
            r["recurring_pattern"] = ""


def render_aggregate(records: list[dict]) -> str:
    cnt: Counter = Counter()
    by_class_pattern: dict[str, Counter] = defaultdict(Counter)
    for r in records:
        cnt[r["primary_class"]] += 1
        key = sid_pattern_key(r["smiles_id"]) or "OTHER"
        by_class_pattern[r["primary_class"]][key] += 1
    total = sum(cnt.values())

    lines = ["| Failure Mode | Count | % | Top affected pattern |",
             "|---|---:|---:|---|"]
    for cls, n in cnt.most_common():
        pct = 100.0 * n / total if total else 0.0
        top_pat = by_class_pattern[cls].most_common(1)
        if top_pat:
            pat_key, pat_n = top_pat[0]
            top_str = f"{pat_key} ({pat_n}/{n})"
        else:
            top_str = ""
        lines.append(f"| {cls} | {n} | {pct:.1f} | {top_str} |")
    lines.append(f"| **TOTAL** | {total} | 100.0 | |")
    return "\n".join(lines)


# ---------------------------------------------------------------------------
# Main
# ---------------------------------------------------------------------------
def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--pool-jsonl", action="append", default=[],
                    help="pool_evaluator JSONL (may pass multiple times; supports glob).")
    ap.add_argument("--archive-dir", required=True, help="<archive>/<run> directory")
    ap.add_argument("--topology-jsonl", default=None,
                    help="auto-derived as <archive>_topology.jsonl if not given")
    ap.add_argument("--output", required=True, help="output failuremode JSONL path")
    ap.add_argument("--include-ok", action="store_true",
                    help="include OK entries in output JSONL (default: failures only)")
    args = ap.parse_args()

    # Expand pool-jsonl globs
    pool_paths: list[str] = []
    for p in args.pool_jsonl:
        matches = sorted(glob.glob(p))
        if matches:
            pool_paths.extend(matches)
        elif os.path.exists(p):
            pool_paths.append(p)
        else:
            print(f"[WARN] no pool jsonl matches glob: {p}", file=sys.stderr)

    pool_map = load_pool_jsonl(pool_paths)

    if not os.path.isdir(args.archive_dir):
        print(f"[ERR] archive dir missing: {args.archive_dir}", file=sys.stderr)
        return 2

    topo_path = args.topology_jsonl or (args.archive_dir.rstrip("/") + "_topology.jsonl")
    topo_map = load_topology_jsonl(topo_path)

    # SIDs to process: union of pool sids + archive xyz sids
    arc_sids = set()
    for fn in os.listdir(args.archive_dir):
        if fn.endswith(".xyz"):
            arc_sids.add(fn[:-4])
    pool_sids = set(pool_map.keys())
    all_sids = sorted(pool_sids | arc_sids)

    print(
        f"[INFO] pool jsonls: {len(pool_paths)} ({len(pool_sids)} sids). "
        f"archive: {len(arc_sids)} XYZ files. "
        f"topology jsonl: {'yes' if topo_map else 'no'} ({len(topo_map)} sids). "
        f"total sids to classify: {len(all_sids)}",
        file=sys.stderr,
    )

    records: list[dict] = []
    for sid in all_sids:
        rec = classify_one(sid, pool_map.get(sid), args.archive_dir, topo_map)
        records.append(rec)

    annotate_recurring(records)

    # Write JSONL
    os.makedirs(os.path.dirname(os.path.abspath(args.output)) or ".", exist_ok=True)
    with open(args.output, "w", encoding="utf-8") as f:
        for r in records:
            if (not args.include_ok) and r["primary_class"] == "OK":
                continue
            f.write(json.dumps(r, ensure_ascii=False) + "\n")

    # Aggregate to stdout
    print()
    print(f"# Failure-Mode Distribution — {os.path.basename(args.archive_dir)}")
    print()
    print(render_aggregate(records))
    print()

    # Top recurring patterns
    print("# Top Recurring Patterns (per failure class, ≥3 SIDs)")
    print()
    by_class_pattern: dict[str, Counter] = defaultdict(Counter)
    for r in records:
        if r["primary_class"] in ("OK",):
            continue
        key = sid_pattern_key(r["smiles_id"]) or "OTHER"
        by_class_pattern[r["primary_class"]][key] += 1
    for cls in sorted(by_class_pattern.keys()):
        tops = [(k, n) for k, n in by_class_pattern[cls].most_common(5) if n >= 3]
        if not tops:
            continue
        print(f"  {cls}:")
        for k, n in tops:
            print(f"    {k}: {n}")
    print()
    return 0


if __name__ == "__main__":
    sys.exit(main())
