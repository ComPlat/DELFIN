#!/usr/bin/env python3
"""
aggregate_all_results.py — Single comprehensive aggregate.json per commit.

Reads ALL test artefacts (~28 detector JSONLs + per-commit summaries +
cross-commit ranking matrix) and emits one structured JSON optimized for
AI/agent consumption.

Output schema is documented in Schema-block at top of this file.

Usage
-----
# Single commit:
python aggregate_all_results.py --commit <run> \\
    --output results/per_commit/<run>/aggregate.json

# All commits found in the archive folder:
python aggregate_all_results.py --all-commits \\
    --output-dir results/per_commit/

Data layout: a data root (WEDDELL_DATA_ROOT or --data-root, default: the
current directory) holding ``archive/`` (``<commit>/*.xyz`` plus the
``<commit>_<suffix>.jsonl`` detector outputs) and ``results/`` (per-commit
summaries, cross-commit ranking matrix).

Read-only on existing data; only produces new aggregate JSONs.
"""
from __future__ import annotations

import argparse
import csv
import json
import math
import os
import re
import statistics
import sys
import time
from collections import Counter, defaultdict
from datetime import datetime, timezone
from pathlib import Path
from typing import Any, Dict, Iterable, List, Optional, Tuple

SCHEMA_VERSION = "1.0"

# --------------------------------------------------------------------------
# Paths
# --------------------------------------------------------------------------
SCRIPT_DIR = Path(__file__).resolve().parent
ROOT = Path(os.environ.get("WEDDELL_DATA_ROOT") or Path.cwd())  # data root (see module docstring)
XYZ_ARCHIVE = ROOT / "archive"
RESULTS = ROOT / "results"
PER_COMMIT = RESULTS / "per_commit"
CROSS_COMMIT = RESULTS / "cross_commit"
RANKING_MATRIX_CSV = CROSS_COMMIT / "per_class_metric_ranking_matrix.csv"
RANKS_CSV = CROSS_COMMIT / "per_class_metric_ranks.csv"


def _set_data_root(root: str) -> None:
    """Re-point every data path at ``root`` (used by ``--data-root``)."""
    global ROOT, XYZ_ARCHIVE, RESULTS, PER_COMMIT, CROSS_COMMIT, RANKING_MATRIX_CSV, RANKS_CSV
    ROOT = Path(root).resolve()
    XYZ_ARCHIVE = ROOT / "archive"
    RESULTS = ROOT / "results"
    PER_COMMIT = RESULTS / "per_commit"
    CROSS_COMMIT = RESULTS / "cross_commit"
    RANKING_MATRIX_CSV = CROSS_COMMIT / "per_class_metric_ranking_matrix.csv"
    RANKS_CSV = CROSS_COMMIT / "per_class_metric_ranks.csv"


# Code-location attribution (best-effort private helper, not shipped; degrades to empty list).
try:
    from code_hint_lookup import (  # type: ignore  # noqa: E402
        load_hint_map,
        lookup_hints,
    )
    _CODE_HINT_MAP = load_hint_map()
except Exception:  # noqa: BLE001
    _CODE_HINT_MAP = []
    def lookup_hints(*_a, **_kw):  # type: ignore
        return []

# Detector suffixes -> canonical detector key
DETECTOR_SUFFIXES: Dict[str, str] = {
    "hclash": "h_clash",
    "triangle": "triangle_h",
    "intclash": "inter_clash",
    "topology": "topology",
    "mdbreak": "md_break",
    "coordgeom": "coord_geom",
    "bondlen": "bond_length",
    "bondorder": "bond_order",
    "cnmatch": "cn_match",
    "hanomaly": "h_anomaly",
    "hrealism_ext": "h_realism_extended",
    "stereo": "stereo_correctness",
    "aromaticity": "aromaticity",
    "bridginghapto": "bridging_hapto",
    "confanalysis": "conformational_analysis",
    "energy": "energy",
    "failuremode": "failure_mode",
    "ligspecific": "ligand_specific",
    "metalspecific": "metal_specific",
    "symmetry": "symmetry",
    # Welle-5p-D Tier-1 — universal-fundamental detectors (2026-05-18)
    "amine_h_orient": "amine_h_orient",
    "topopres": "topo_pres",
}

# --------------------------------------------------------------------------
# Numeric helpers
# --------------------------------------------------------------------------
def _safe_float(x: Any) -> Optional[float]:
    if x is None:
        return None
    if isinstance(x, (int, float)) and not (isinstance(x, float) and math.isnan(x)):
        return float(x)
    if isinstance(x, str):
        if x == "" or x.lower() == "nan":
            return None
        try:
            return float(x)
        except ValueError:
            return None
    return None


def _safe_int(x: Any) -> Optional[int]:
    f = _safe_float(x)
    if f is None:
        return None
    return int(round(f))


def _median(vals: Iterable[float]) -> Optional[float]:
    arr = [v for v in vals if v is not None]
    if not arr:
        return None
    return float(statistics.median(arr))


def _mean(vals: Iterable[float]) -> Optional[float]:
    arr = [v for v in vals if v is not None]
    if not arr:
        return None
    return float(statistics.fmean(arr))


def _tail(vals: Iterable[float], severe_thr: Optional[float] = None
          ) -> Dict[str, Any]:
    """Anti-masking tail stats (blindspot fix 2026-06-12): a median over
    thousands of files hides a single catastrophic file.  Return p99 / max
    (worst) + n_files_with_severe alongside any median so the tail is visible
    and gate-able.  ``severe_thr`` (if given) counts files at/above it."""
    arr = sorted(v for v in vals if v is not None)
    if not arr:
        return {"p99": None, "max": None, "n_severe": None}
    idx = max(0, min(len(arr) - 1, int(math.ceil(0.99 * len(arr))) - 1))
    out: Dict[str, Any] = {"p99": _round(arr[idx], 4), "max": _round(arr[-1], 4)}
    if severe_thr is not None:
        out["n_severe"] = sum(1 for v in arr if v >= severe_thr)
    return out


def _round(x: Optional[float], n: int = 4) -> Optional[float]:
    if x is None:
        return None
    return round(x, n)


def _pct(num: int, denom: int) -> Optional[float]:
    if denom <= 0:
        return None
    return round(100.0 * num / denom, 3)


# --------------------------------------------------------------------------
# JSONL streaming reader (memory-bounded)
# --------------------------------------------------------------------------
def iter_jsonl(path: Path) -> Iterable[dict]:
    if not path.exists():
        return
    with path.open("r", encoding="utf-8") as fh:
        for ln, line in enumerate(fh, 1):
            line = line.strip()
            if not line:
                continue
            try:
                yield json.loads(line)
            except json.JSONDecodeError:
                # Skip malformed line, do not crash
                continue


# --------------------------------------------------------------------------
# Detector aggregation functions — each returns dict[str, scalar|null]
# --------------------------------------------------------------------------
def _agg_hclash(rows: List[dict]) -> Dict[str, Any]:
    n_files = len(rows)
    if n_files == 0:
        return {"n_files": 0, "median_clashes": None, "mean_clashes": None,
                "pct_files_with_clash": None, "max_clashes": None}
    counts = [_safe_int(r.get("n_clash")) or 0 for r in rows]
    n_with = sum(1 for c in counts if c > 0)
    return {
        "n_files": n_files,
        "median_clashes": _round(_median(counts), 2),
        "mean_clashes": _round(_mean(counts), 3),
        "pct_files_with_clash": _pct(n_with, n_files),
        "max_clashes": max(counts) if counts else None,
    }


def _agg_triangle(rows: List[dict]) -> Dict[str, Any]:
    n_files = len(rows)
    if n_files == 0:
        return {"n_files": 0, "median_triangle_h": None, "pct_files_with_triangle": None,
                "max_triangle_h": None}
    counts = [_safe_int(r.get("n_triangle_h")) or 0 for r in rows]
    n_with = sum(1 for c in counts if c > 0)
    return {
        "n_files": n_files,
        "median_triangle_h": _round(_median(counts), 2),
        "pct_files_with_triangle": _pct(n_with, n_files),
        "max_triangle_h": max(counts) if counts else None,
    }


def _agg_intclash(rows: List[dict]) -> Dict[str, Any]:
    n_files = len(rows)
    if n_files == 0:
        return {"n_files": 0, "median_clashes": None, "pct_files_with_clash": None,
                "min_worst_ratio": None}
    counts = [_safe_int(r.get("n_clashes")) or 0 for r in rows]
    n_with = sum(1 for c in counts if c > 0)
    worst = [_safe_float(r.get("worst_ratio")) for r in rows if r.get("worst_ratio") is not None]
    return {
        "n_files": n_files,
        "median_clashes": _round(_median(counts), 2),
        "pct_files_with_clash": _pct(n_with, n_files),
        "min_worst_ratio": _round(min(worst) if worst else None, 4),
    }


def _agg_topology(rows: List[dict]) -> Dict[str, Any]:
    n = len(rows)
    if n == 0:
        return {"n_files": 0, "median_M_L_intactness": None, "pct_topology_match": None,
                "median_iso_score": None, "mean_n_detached_donors": None,
                "mean_n_extra_fragments": None}
    intact = [_safe_float(r.get("M_L_intactness")) for r in rows]
    iso = [_safe_float(r.get("iso_score")) for r in rows]
    detached = [_safe_int(r.get("n_detached_donors")) or 0 for r in rows]
    extra = [_safe_int(r.get("n_extra_fragments")) or 0 for r in rows]
    matches = sum(1 for r in rows if r.get("topology_match") is True)
    return {
        "n_files": n,
        "median_M_L_intactness": _round(_median(intact), 4),
        "pct_topology_match": _pct(matches, n),
        "median_iso_score": _round(_median(iso), 4),
        "mean_n_detached_donors": _round(_mean(detached), 4),
        "mean_n_extra_fragments": _round(_mean(extra), 4),
    }


def _agg_mdbreak(rows: List[dict]) -> Dict[str, Any]:
    n = len(rows)
    if n == 0:
        return {"n_files": 0, "n_files_with_break": 0, "pct_files_with_break": None,
                "total_md_broken": None, "total_reference_md_bonds": None,
                "pct_md_bonds_broken": None}
    n_files_break = sum(1 for r in rows if (_safe_int(r.get("n_frames_with_break")) or 0) > 0)
    total_broken = sum(_safe_int(r.get("n_md_broken_total")) or 0 for r in rows)
    total_ref = sum(_safe_int(r.get("n_reference_md_bonds")) or 0 for r in rows)
    return {
        "n_files": n,
        "n_files_with_break": n_files_break,
        "pct_files_with_break": _pct(n_files_break, n),
        "total_md_broken": total_broken,
        "total_reference_md_bonds": total_ref,
        "pct_md_bonds_broken": _pct(total_broken, total_ref) if total_ref else None,
    }


def _agg_coordgeom(rows: List[dict]) -> Dict[str, Any]:
    n = len(rows)
    if n == 0:
        return {"n_records": 0, "median_n_violations": None, "median_max_dev_angle": None,
                "median_mean_abs_dev": None, "pct_records_with_violations": None}
    viols = [_safe_int(r.get("n_violations")) or 0 for r in rows]
    max_dev = [abs(_safe_float(r.get("max_dev_angle")) or 0.0) for r in rows]
    mean_abs = [_safe_float(r.get("mean_abs_dev")) for r in rows]
    n_with = sum(1 for v in viols if v > 0)
    # Realism verdict (blindspot fix 2026-06-12): the per-pair `n_violations`
    # count was silenced by a 79 deg angle_tol auto-calib; `realism_flag` is the
    # independent CShM-like pass/flag that catches unrealistic coordination
    # geometry regardless of angle_tol.  Surface it so the aggregate is honest.
    n_realism = sum(1 for r in rows if r.get("realism_flag"))
    # Anti-masking tail (blindspot fix 2026-06-12): the median angle deviation
    # backs the "matches XRD coordination geometry" claim — surface the worst /
    # p99 file + count of severely-deviated files (>=30 deg) so one broken
    # polyhedron cannot be averaged away.
    dev_tail = _tail(max_dev, severe_thr=30.0)
    return {
        "n_records": n,
        "median_n_violations": _round(_median(viols), 2),
        "median_max_dev_angle": _round(_median(max_dev), 3),
        "p99_max_dev_angle": dev_tail["p99"],
        "worst_max_dev_angle": dev_tail["max"],
        "n_files_severe_dev_angle": dev_tail["n_severe"],
        "median_mean_abs_dev": _round(_median(mean_abs), 3),
        "pct_records_with_violations": _pct(n_with, n),
        "n_records_realism_flagged": n_realism,
        "pct_records_realism_flagged": _pct(n_realism, n),
    }


def _agg_bondlen(rows: List[dict]) -> Dict[str, Any]:
    n = len(rows)
    if n == 0:
        return {"n_records": 0, "median_n_outliers": None, "mean_n_outliers": None,
                "pct_records_with_outliers": None}
    outs = [_safe_int(r.get("n_outliers")) or 0 for r in rows]
    n_with = sum(1 for v in outs if v > 0)
    return {
        "n_records": n,
        "median_n_outliers": _round(_median(outs), 2),
        "mean_n_outliers": _round(_mean(outs), 3),
        "pct_records_with_outliers": _pct(n_with, n),
    }


def _agg_bondorder(rows: List[dict]) -> Dict[str, Any]:
    n = len(rows)
    if n == 0:
        return {"n_records": 0, "pct_perception_failed": None,
                "fraction_correct_order": None}
    fail = sum(1 for r in rows if r.get("perception_failed") is True)
    correct = []
    for r in rows:
        c = _safe_int(r.get("n_bonds_correct_order"))
        w = _safe_int(r.get("n_bonds_wrong_order"))
        if c is None or w is None:
            continue
        denom = c + w
        if denom > 0:
            correct.append(c / denom)
    # COVERAGE-HOLE DISCLOSURE (blindspot fix 2026-06-12): fraction_correct_order
    # is computed only over files RDKit could perceive bond orders for — TMC files
    # (~98% of a typical archive) are perception-failed/skipped and excluded from
    # the denominator.  Surface n_scored vs n_records so the headline is never
    # mistaken for the whole archive.  (TMC bond sanity = find_tmc_bond_sanity.)
    n_skipped_tmc = sum(1 for r in rows if r.get("status") == "SKIPPED_TMC")
    return {
        "n_records": n,
        "n_scored_for_order": len(correct),
        "n_files_skipped_tmc": n_skipped_tmc,
        "coverage_fraction": _round(len(correct) / n, 4) if n else None,
        "pct_perception_failed": _pct(fail, n),
        "fraction_correct_order": _round(_mean(correct), 4),
    }


def _agg_cnmatch(rows: List[dict]) -> Dict[str, Any]:
    n = len(rows)
    if n == 0:
        return {"n_records": 0, "median_intactness_ratio": None,
                "pct_fully_intact": None, "mean_missing_donors": None,
                "mean_extra_donors": None}
    intact = [_safe_float(r.get("intactness_ratio")) for r in rows]
    missing = [_safe_int(r.get("missing_donors")) or 0 for r in rows]
    extra = [_safe_int(r.get("extra_donors")) or 0 for r in rows]
    fully = sum(1 for v in intact if v is not None and v >= 0.9999)
    return {
        "n_records": n,
        "median_intactness_ratio": _round(_median(intact), 4),
        "pct_fully_intact": _pct(fully, n),
        "mean_missing_donors": _round(_mean(missing), 4),
        "mean_extra_donors": _round(_mean(extra), 4),
    }


def _agg_hanomaly(rows: List[dict]) -> Dict[str, Any]:
    n = len(rows)
    if n == 0:
        return {"n_files": 0, "median_n_anomalies": None,
                "pct_files_with_anomaly": None, "by_class": {}}
    counts = [_safe_int(r.get("n_anomalies")) or 0 for r in rows]
    n_with = sum(1 for v in counts if v > 0)
    klass = Counter()
    for r in rows:
        for k, v in (r.get("by_class") or {}).items():
            klass[k] += int(v)
    return {
        "n_files": n,
        "median_n_anomalies": _round(_median(counts), 2),
        "mean_n_anomalies": _round(_mean(counts), 3),
        "pct_files_with_anomaly": _pct(n_with, n),
        "by_class": dict(sorted(klass.items(), key=lambda kv: -kv[1])),
    }


def _agg_hrealism_ext(rows: List[dict]) -> Dict[str, Any]:
    n = len(rows)
    if n == 0:
        return {"n_files": 0, "mean_h_h_clashes": None, "mean_pi_oop": None,
                "mean_ch3_umbrella": None, "mean_vinyl_h": None}
    keys = ["h_h_clashes", "pi_heavy_oop", "ch3_umbrella", "ch2_symmetry",
            "vinyl_h", "intra_h_bond", "h_bisector_off"]
    out: Dict[str, Any] = {"n_files": n}
    for k in keys:
        out[f"mean_{k}"] = _round(_mean([len(r.get(k) or []) for r in rows]), 3)
    return out


def _agg_stereo(rows: List[dict]) -> Dict[str, Any]:
    n = len(rows)
    if n == 0:
        return {"n_files": 0, "n_match_true": 0, "n_match_false": 0,
                "n_match_null": 0, "pct_match": None, "n_violations_total": 0,
                "violation_types": {}}
    t = sum(1 for r in rows if r.get("match") is True)
    f = sum(1 for r in rows if r.get("match") is False)
    null = n - t - f
    viol_types = Counter()
    n_viol = 0
    for r in rows:
        for v in (r.get("violations") or []):
            n_viol += 1
            viol_types[v.get("type") or "unknown"] += 1
    denom = t + f
    return {
        "n_files": n,
        "n_match_true": t,
        "n_match_false": f,
        "n_match_null": null,
        "pct_match": _round(100.0 * t / denom, 3) if denom else None,
        "n_violations_total": n_viol,
        "violation_types": dict(sorted(viol_types.items(), key=lambda kv: -kv[1])),
    }


def _agg_aromaticity(rows: List[dict]) -> Dict[str, Any]:
    """Group rings by ring_type; report fraction aromatic + median HOMA."""
    by_type: Dict[str, Dict[str, Any]] = defaultdict(lambda: {
        "n_rings": 0, "n_aromatic": 0, "homa_vals": [], "max_oop_vals": [],
    })
    n_files = len(rows)
    total_rings = 0
    total_arom = 0
    homa_all: List[float] = []
    for r in rows:
        for ring in (r.get("rings") or []):
            total_rings += 1
            rt = ring.get("ring_type") or "unknown"
            slot = by_type[rt]
            slot["n_rings"] += 1
            if ring.get("is_aromatic") is True:
                slot["n_aromatic"] += 1
                total_arom += 1
            h = _safe_float(ring.get("homa"))
            if h is not None:
                slot["homa_vals"].append(h)
                homa_all.append(h)
            o = _safe_float(ring.get("max_oop"))
            if o is not None:
                slot["max_oop_vals"].append(o)
    by_type_clean: Dict[str, Dict[str, Any]] = {}
    for rt, s in by_type.items():
        by_type_clean[rt] = {
            "n_rings": s["n_rings"],
            "n_aromatic": s["n_aromatic"],
            "fraction_aromatic": _round(s["n_aromatic"] / s["n_rings"], 4) if s["n_rings"] else None,
            "median_homa": _round(_median(s["homa_vals"]), 3),
            "median_max_oop": _round(_median(s["max_oop_vals"]), 4),
        }
    return {
        "n_files": n_files,
        "n_rings_total": total_rings,
        "n_aromatic_rings": total_arom,
        "fraction_aromatic_overall": _round(total_arom / total_rings, 4) if total_rings else None,
        "median_homa_overall": _round(_median(homa_all), 3),
        "by_ring_type": by_type_clean,
    }


def _agg_bridginghapto(rows: List[dict]) -> Dict[str, Any]:
    n = len(rows)
    if n == 0:
        return {"n_records": 0, "n_bridging_total": 0, "n_hapticity_drift_total": 0,
                "n_sandwich_records": 0, "n_cyclometallation_total": 0, "n_chelates_total": 0}
    bridg = sum(len(r.get("bridging") or []) for r in rows)
    drift = sum(len(r.get("hapticity_drift") or []) for r in rows)
    sand = sum(1 for r in rows if r.get("sandwich_class"))
    cyclo = sum(len(r.get("cyclometallation") or []) for r in rows)
    chel = sum(len(r.get("chelates") or []) for r in rows)
    return {
        "n_records": n,
        "n_bridging_total": bridg,
        "n_hapticity_drift_total": drift,
        "n_sandwich_records": sand,
        "n_cyclometallation_total": cyclo,
        "n_chelates_total": chel,
    }


def _agg_confanalysis(rows: List[dict]) -> Dict[str, Any]:
    n = len(rows)
    if n == 0:
        return {"n_files": 0, "mean_n_frames": None, "mean_n_rotamers_per_frame": None}
    frames = [_safe_int(r.get("n_frames")) or 0 for r in rows]
    rot_counts: List[float] = []
    for r in rows:
        for fr in (r.get("frames") or []):
            rot_counts.append(len(fr.get("rotamers") or []))
    return {
        "n_files": n,
        "mean_n_frames": _round(_mean(frames), 3),
        "mean_n_rotamers_per_frame": _round(_mean(rot_counts), 3),
    }


def _agg_energy(rows: List[dict]) -> Dict[str, Any]:
    n = len(rows)
    if n == 0:
        return {"n_records": 0, "uff_ok_pct": None, "median_uff_kcal_per_atom": None,
                "xtb_n_records": 0, "median_xtb_homo_lumo_eV": None}
    uff_ok = sum(1 for r in rows
                 if isinstance(r.get("uff"), dict) and r["uff"].get("ok") is True)
    uff_pa = []
    for r in rows:
        u = r.get("uff") or {}
        v = _safe_float(u.get("e_per_atom"))
        if v is not None:
            uff_pa.append(v)
    xtb = [r for r in rows if isinstance(r.get("xtb"), dict)]
    gaps = [_safe_float((r.get("xtb") or {}).get("homo_lumo_gap_eV")) for r in xtb]
    return {
        "n_records": n,
        "uff_ok_pct": _pct(uff_ok, n),
        "median_uff_kcal_per_atom": _round(_median(uff_pa), 3),
        "xtb_n_records": len(xtb),
        "median_xtb_homo_lumo_eV": _round(_median(gaps), 4),
    }


def _agg_failuremode(rows: List[dict]) -> Dict[str, Any]:
    n = len(rows)
    if n == 0:
        return {"n_smiles": 0, "by_primary_class": {}, "by_status": {},
                "isomer_completeness": {}}
    cls = Counter(r.get("primary_class") or "UNKNOWN" for r in rows)
    stat = Counter(r.get("status") or "UNKNOWN" for r in rows)
    exp_total = 0
    obs_total = 0
    full = 0
    incomplete = 0
    for r in rows:
        e = _safe_int(r.get("n_isomers_expected")) or 0
        o = _safe_int(r.get("n_isomers_observed")) or 0
        exp_total += e
        obs_total += o
        if e > 0:
            if o >= e:
                full += 1
            else:
                incomplete += 1
    return {
        "n_smiles": n,
        "by_primary_class": dict(sorted(cls.items(), key=lambda kv: -kv[1])),
        "by_status": dict(sorted(stat.items(), key=lambda kv: -kv[1])),
        "isomer_completeness": {
            "n_isomers_expected_total": exp_total,
            "n_isomers_observed_total": obs_total,
            "n_smiles_complete": full,
            "n_smiles_incomplete": incomplete,
            "completeness_ratio": _round(obs_total / exp_total, 4) if exp_total else None,
        },
    }


def _agg_ligspecific(rows: List[dict]) -> Dict[str, Any]:
    n = len(rows)
    if n == 0:
        return {"n_records": 0, "n_nhc": 0, "n_nhc_flagged": 0,
                "n_carbonyl": 0, "n_carbonyl_flagged": 0}
    nhc = 0
    nhc_bad = 0
    co = 0
    co_bad = 0
    for r in rows:
        for x in (r.get("nhc") or []):
            nhc += 1
            if x.get("flag") and x.get("flag") != "ok":
                nhc_bad += 1
        for x in (r.get("carbonyl") or []):
            co += 1
            if x.get("flag") and x.get("flag") != "ok":
                co_bad += 1
    return {
        "n_records": n,
        "n_nhc": nhc,
        "n_nhc_flagged": nhc_bad,
        "n_carbonyl": co,
        "n_carbonyl_flagged": co_bad,
    }


def _agg_metalspecific(rows: List[dict]) -> Dict[str, Any]:
    n = len(rows)
    if n == 0:
        return {"n_records": 0, "median_cn": None,
                "electron_count_mean_abs_delta": None,
                "n_jahn_teller_applicable": 0}
    cns = [_safe_int(r.get("cn")) for r in rows]
    deltas = []
    jt = 0
    for r in rows:
        ec = r.get("electron_count") or {}
        if ec.get("applicable"):
            d = _safe_float(ec.get("delta"))
            if d is not None:
                deltas.append(abs(d))
        if (r.get("jahn_teller") or {}).get("applicable"):
            jt += 1
    return {
        "n_records": n,
        "median_cn": _round(_median(cns), 2),
        "electron_count_mean_abs_delta": _round(_mean(deltas), 3),
        "n_jahn_teller_applicable": jt,
    }


def _agg_symmetry(rows: List[dict]) -> Dict[str, Any]:
    n = len(rows)
    if n == 0:
        return {"n_records": 0, "median_symmetry_score": None, "by_top": {},
                "n_match_true": 0, "n_match_false": 0, "n_match_null": 0}
    scores = [_safe_float(r.get("symmetry_score")) for r in rows]
    tops = Counter(r.get("top") or "unknown" for r in rows)
    t = sum(1 for r in rows if r.get("match") is True)
    f = sum(1 for r in rows if r.get("match") is False)
    null = n - t - f
    return {
        "n_records": n,
        "median_symmetry_score": _round(_median(scores), 4),
        "by_top": dict(sorted(tops.items(), key=lambda kv: -kv[1])),
        "n_match_true": t,
        "n_match_false": f,
        "n_match_null": null,
    }


def _agg_amine_h_orient(rows: List[dict]) -> Dict[str, Any]:
    """Welle-5p-D — amine-H orientation aggregator."""
    n = len(rows)
    if n == 0:
        return {
            "n_records": 0, "n_donors": 0,
            "n_h_correct_orientation": 0, "n_h_pointing_toward_m": 0,
            "amine_h_correct_orientation_pct": None,
        }
    n_correct = sum(_safe_int(r.get("n_h_correct_orientation")) or 0 for r in rows)
    n_toward = sum(_safe_int(r.get("n_h_pointing_toward_m")) or 0 for r in rows)
    n_donors = n
    files_with_viol: set = set()
    for r in rows:
        if (_safe_int(r.get("n_h_pointing_toward_m")) or 0) > 0:
            f = r.get("file")
            if f:
                files_with_viol.add(f)
    return {
        "n_records": n,
        "n_donors": n_donors,
        "n_h_correct_orientation": n_correct,
        "n_h_pointing_toward_m": n_toward,
        "amine_h_correct_orientation_pct": _pct(n_correct, n_correct + n_toward),
        "n_files_with_viol": len(files_with_viol),
    }


def _agg_topo_pres(rows: List[dict]) -> Dict[str, Any]:
    """Welle-5p-D — topology-preservation aggregator (per-file records)."""
    n = len(rows)
    if n == 0:
        return {
            "n_files": 0, "n_drift_files": 0,
            "topology_preservation_pct_files": None,
            "n_files_with_amine_h_close": 0,
            "max_md_drift_global": 0,
        }
    n_drift = sum(1 for r in rows if (_safe_int(r.get("n_isomers_with_drift")) or 0) > 0)
    n_close = sum(1 for r in rows if (_safe_int(r.get("n_amine_h_close")) or 0) > 0)
    max_drift = max((_safe_int(r.get("max_md_drift_within_isomer")) or 0) for r in rows)
    return {
        "n_files": n,
        "n_drift_files": n_drift,
        "topology_preservation_pct_files": _pct(n - n_drift, n),
        "n_files_with_amine_h_close": n_close,
        "pct_files_with_amine_h_close": _pct(n_close, n),
        "max_md_drift_global": max_drift,
    }


# Detector key -> aggregator
DETECTOR_AGGREGATORS = {
    "h_clash": _agg_hclash,
    "triangle_h": _agg_triangle,
    "inter_clash": _agg_intclash,
    "topology": _agg_topology,
    "md_break": _agg_mdbreak,
    "coord_geom": _agg_coordgeom,
    "bond_length": _agg_bondlen,
    "bond_order": _agg_bondorder,
    "cn_match": _agg_cnmatch,
    "h_anomaly": _agg_hanomaly,
    "h_realism_extended": _agg_hrealism_ext,
    "stereo_correctness": _agg_stereo,
    "aromaticity": _agg_aromaticity,
    "bridging_hapto": _agg_bridginghapto,
    "conformational_analysis": _agg_confanalysis,
    "energy": _agg_energy,
    "failure_mode": _agg_failuremode,
    "ligand_specific": _agg_ligspecific,
    "metal_specific": _agg_metalspecific,
    "symmetry": _agg_symmetry,
    # Welle-5p-D Tier-1 — amine-H orientation + topology preservation
    "amine_h_orient": _agg_amine_h_orient,
    "topo_pres": _agg_topo_pres,
}


# --------------------------------------------------------------------------
# Per-commit summary file readers
# --------------------------------------------------------------------------
def _read_all_metrics_json(commit: str) -> Dict[str, Any]:
    p = PER_COMMIT / commit / "all_metrics.json"
    if not p.exists():
        return {"present": False, "metrics": {}, "detector_status": {}}
    try:
        data = json.loads(p.read_text(encoding="utf-8"))
    except Exception:
        return {"present": False, "metrics": {}, "detector_status": {}}
    return {
        "present": True,
        "n_files_total": _safe_int(data.get("n_files_total")),
        "started_at": data.get("started_at"),
        "elapsed_total_s": _safe_float(data.get("elapsed_total")),
        "metrics": data.get("metrics") or {},
        "detector_status": data.get("detector_status") or {},
        "perframe_meta": data.get("perframe_meta") or {},
    }


def _read_csd_rmsd_csv(commit: str) -> Dict[str, Any]:
    p = PER_COMMIT / commit / "csd_rmsd_best_isomer.csv"
    if not p.exists():
        return {"present": False}
    rows: List[dict] = []
    header_meta: Dict[str, Any] = {}
    with p.open("r", encoding="utf-8") as fh:
        reader_lines = fh.readlines()
    # Comment header lines start with "#"
    data_lines: List[str] = []
    for ln in reader_lines:
        if ln.startswith("#"):
            # Try to extract median_rmsd, mean_rmsd, n_matched
            for key in ("n_refcodes", "n_matched", "median_rmsd", "mean_rmsd"):
                m = re.search(rf"{key}=([0-9.]+)", ln)
                if m:
                    header_meta[key] = float(m.group(1)) if "." in m.group(1) else int(m.group(1))
        else:
            data_lines.append(ln)
    if not data_lines:
        return {"present": True, **header_meta}
    reader = csv.DictReader(data_lines)
    for row in reader:
        rows.append(row)
    rmsd_vals = [_safe_float(r.get("rmsd_heavy")) for r in rows]
    rmsd_vals = [v for v in rmsd_vals if v is not None]
    n_total = len(rows)
    n_matched = len(rmsd_vals)

    def _frac_under(thresh: float) -> Optional[float]:
        if not rmsd_vals:
            return None
        return round(sum(1 for v in rmsd_vals if v < thresh) / len(rmsd_vals), 4)

    statuses = Counter((r.get("status") or "UNKNOWN").strip() for r in rows)
    return {
        "present": True,
        "n_refcodes": header_meta.get("n_refcodes", n_total),
        "n_matched": n_matched,
        "median_rmsd_heavy": _round(_median(rmsd_vals), 4),
        "mean_rmsd_heavy": _round(_mean(rmsd_vals), 4),
        "fraction_under_0.3A": _frac_under(0.3),
        "fraction_under_0.5A": _frac_under(0.5),
        "fraction_under_1.0A": _frac_under(1.0),
        "fraction_under_2.0A": _frac_under(2.0),
        "by_status": dict(sorted(statuses.items(), key=lambda kv: -kv[1])),
    }


def _read_per_smiles_compare_csv(commit: str) -> Dict[str, Any]:
    """Reads per_smiles_compare.csv and reports champion summary FROM PERSPECTIVE OF THIS commit."""
    p = PER_COMMIT / commit / "per_smiles_compare.csv"
    if not p.exists():
        return {"present": False}
    n_rows = 0
    n_regressed = 0
    n_champion_is_self = 0
    n_champion_is_other = 0
    smiles = set()
    metrics = set()
    with p.open("r", encoding="utf-8") as fh:
        reader = csv.DictReader(fh)
        for row in reader:
            n_rows += 1
            smiles.add(row.get("smiles_id"))
            metrics.add(row.get("metric_name"))
            if row.get("regressed") in ("1", 1, True, "True"):
                n_regressed += 1
            champ = (row.get("champion_best_name") or "").strip()
            if champ:
                if champ == commit:
                    n_champion_is_self += 1
                else:
                    n_champion_is_other += 1
    return {
        "present": True,
        "n_rows": n_rows,
        "n_distinct_smiles": len(smiles),
        "n_distinct_metrics": len(metrics),
        "n_regressed_rows": n_regressed,
        "n_champion_self_rows": n_champion_is_self,
        "n_champion_other_rows": n_champion_is_other,
    }


def _read_ranking_matrix(commit: str) -> Dict[str, Any]:
    """Extract this commit's row from the cross-commit ranking matrix."""
    if not RANKING_MATRIX_CSV.exists() or not RANKS_CSV.exists():
        return {"present": False}

    # Load the rank table — each cell holds the actual VALUE
    val_row: Optional[Dict[str, str]] = None
    with RANKING_MATRIX_CSV.open("r", encoding="utf-8") as fh:
        reader = csv.DictReader(fh)
        for r in reader:
            if r.get("archive") == commit:
                val_row = r
                break

    rank_row: Optional[Dict[str, str]] = None
    with RANKS_CSV.open("r", encoding="utf-8") as fh:
        reader = csv.DictReader(fh)
        for r in reader:
            if r.get("archive") == commit:
                rank_row = r
                break

    if not val_row and not rank_row:
        return {"present": False, "reason": f"commit '{commit}' not in matrix"}

    # Parse the cell key "metric|class" into rank_in_class[metric][class] = rank
    cells: Dict[str, Dict[str, Any]] = {}
    n_rank_1 = 0
    n_top_3 = 0
    rank_1_cells: List[Dict[str, Any]] = []
    keys = list((rank_row or val_row or {}).keys())
    for key in keys:
        if key == "archive" or key.startswith("n|"):
            continue
        if "|" not in key:
            continue
        metric, klass = key.split("|", 1)
        rank_str = (rank_row or {}).get(key, "") if rank_row else ""
        val_str = (val_row or {}).get(key, "") if val_row else ""
        rank = _safe_int(rank_str)
        val = _safe_float(val_str)
        if rank is None and val is None:
            continue
        cells.setdefault(metric, {})[klass] = {
            "rank": rank,
            "value": _round(val, 6) if val is not None else None,
        }
        if rank == 1:
            n_rank_1 += 1
            rank_1_cells.append({"metric": metric, "class": klass,
                                 "value": _round(val, 6) if val is not None else None})
        if rank is not None and rank <= 3:
            n_top_3 += 1
    return {
        "present": True,
        "n_rank_1_cells": n_rank_1,
        "n_top_3_cells": n_top_3,
        "rank_1_cells": rank_1_cells,
        "cells": cells,
    }


def _read_calibration_patterns(commit: str) -> Dict[str, Any]:
    p = PER_COMMIT / commit / "calibrated_anomalies_demo.patterns.json"
    if not p.exists():
        return {"present": False, "is_calibrated": False, "patterns": []}
    try:
        data = json.loads(p.read_text(encoding="utf-8"))
    except Exception:
        return {"present": False, "is_calibrated": False, "patterns": []}
    return {
        "present": True,
        "is_calibrated": True,
        "n_patterns": len(data) if isinstance(data, list) else 0,
        "top_patterns": data[:10] if isinstance(data, list) else [],
    }


# --------------------------------------------------------------------------
# Anomaly extraction (top problems for AI consumption)
# --------------------------------------------------------------------------
def _top_anomalies(commit: str, hclash: List[dict], intclash: List[dict],
                   stereo: List[dict], failure: List[dict],
                   topology: List[dict], hanom: List[dict]) -> Dict[str, Any]:
    # Severity proxy: combine per-file h_clash + intclash + topology break
    sev: Dict[str, Dict[str, Any]] = {}
    for r in hclash:
        f = r.get("file") or "?"
        s = sev.setdefault(f, {"file": f, "n_h_clash": 0, "n_int_clash": 0,
                               "n_h_anomaly": 0, "stereo_match": None,
                               "topology_match": None, "n_detached_donors": 0})
        s["n_h_clash"] = _safe_int(r.get("n_clash")) or 0
    for r in intclash:
        f = r.get("file") or "?"
        s = sev.setdefault(f, {"file": f, "n_h_clash": 0, "n_int_clash": 0,
                               "n_h_anomaly": 0, "stereo_match": None,
                               "topology_match": None, "n_detached_donors": 0})
        s["n_int_clash"] = _safe_int(r.get("n_clashes")) or 0
    for r in hanom:
        f = r.get("file") or "?"
        s = sev.setdefault(f, {"file": f, "n_h_clash": 0, "n_int_clash": 0,
                               "n_h_anomaly": 0, "stereo_match": None,
                               "topology_match": None, "n_detached_donors": 0})
        s["n_h_anomaly"] = _safe_int(r.get("n_anomalies")) or 0
    for r in stereo:
        f = r.get("file") or "?"
        s = sev.setdefault(f, {"file": f, "n_h_clash": 0, "n_int_clash": 0,
                               "n_h_anomaly": 0, "stereo_match": None,
                               "topology_match": None, "n_detached_donors": 0})
        s["stereo_match"] = r.get("match")
    for r in topology:
        f = r.get("file") or "?"
        s = sev.setdefault(f, {"file": f, "n_h_clash": 0, "n_int_clash": 0,
                               "n_h_anomaly": 0, "stereo_match": None,
                               "topology_match": None, "n_detached_donors": 0})
        s["topology_match"] = r.get("topology_match")
        s["n_detached_donors"] = _safe_int(r.get("n_detached_donors")) or 0

    def _severity_score(rec: Dict[str, Any]) -> int:
        score = 0
        score += 5 * (rec.get("n_h_clash") or 0)
        score += 1 * (rec.get("n_int_clash") or 0)
        score += 3 * (rec.get("n_h_anomaly") or 0)
        score += 25 * (rec.get("n_detached_donors") or 0)
        if rec.get("stereo_match") is False:
            score += 20
        if rec.get("topology_match") is False:
            score += 15
        return score

    ranked = sorted(sev.values(), key=_severity_score, reverse=True)
    top = []
    for rec in ranked[:25]:
        sc = _severity_score(rec)
        if sc <= 0:
            break
        top.append({**rec, "severity_score": sc})

    # Missing isomers (from failuremode)
    missing = []
    for r in failure:
        e = _safe_int(r.get("n_isomers_expected")) or 0
        o = _safe_int(r.get("n_isomers_observed")) or 0
        if e > 0 and o < e:
            missing.append({
                "smiles_id": r.get("smiles_id"),
                "n_isomers_expected": e,
                "n_isomers_observed": o,
                "primary_class": r.get("primary_class"),
            })
    missing.sort(key=lambda x: x["n_isomers_expected"] - x["n_isomers_observed"], reverse=True)

    # Stereo violations
    stereo_violations = []
    for r in stereo:
        if r.get("match") is False:
            v = r.get("violations") or []
            types = [x.get("type") for x in v if x.get("type")]
            stereo_violations.append({
                "file": r.get("file"),
                "n_violations": len(v),
                "violation_types": types[:5],
            })
    stereo_violations.sort(key=lambda x: x["n_violations"], reverse=True)

    return {
        "top_severity_files": top,
        "missing_isomers": missing[:25],
        "stereo_violations": stereo_violations[:25],
    }


# --------------------------------------------------------------------------
# Main per-commit aggregation
# --------------------------------------------------------------------------
def discover_commits() -> List[str]:
    """All commits that have at least one detector jsonl in the archive folder."""
    if not XYZ_ARCHIVE.exists():
        return []
    seen: set = set()
    pat = re.compile(r"^(?P<commit>.+?)_(?P<suffix>[a-z_]+)\.jsonl$")
    for p in XYZ_ARCHIVE.glob("*.jsonl"):
        m = pat.match(p.name)
        if not m:
            continue
        suffix = m.group("suffix")
        if suffix in DETECTOR_SUFFIXES:
            seen.add(m.group("commit"))
    return sorted(seen)


def aggregate_commit(commit: str) -> Dict[str, Any]:
    started = time.time()
    commit_dir = XYZ_ARCHIVE / commit
    n_files_in_archive: Optional[int] = None
    if commit_dir.is_dir():
        n_files_in_archive = sum(1 for _ in commit_dir.glob("*.xyz"))

    # 1) Aggregate every detector
    detectors_summary: Dict[str, Any] = {}
    raw_data: Dict[str, List[dict]] = {}
    files_with_data: set = set()

    for suffix, key in DETECTOR_SUFFIXES.items():
        jsonl_path = XYZ_ARCHIVE / f"{commit}_{suffix}.jsonl"
        if not jsonl_path.exists():
            detectors_summary[key] = {"present": False}
            continue
        rows = list(iter_jsonl(jsonl_path))
        raw_data[key] = rows
        for r in rows:
            f = r.get("file") or r.get("smiles_id")
            if f:
                files_with_data.add(f)
        agg_func = DETECTOR_AGGREGATORS.get(key)
        try:
            d = agg_func(rows) if agg_func else {"n_records": len(rows)}
        except Exception as exc:  # noqa: BLE001
            d = {"error": f"aggregation_failed: {exc.__class__.__name__}: {exc}"}
        d["present"] = True
        d["jsonl_path"] = str(jsonl_path.relative_to(ROOT))
        d["n_records_jsonl"] = len(rows)
        detectors_summary[key] = d

    # 2) Per-commit summaries
    metrics_block = _read_all_metrics_json(commit)
    csd_block = _read_csd_rmsd_csv(commit)
    smiles_compare_block = _read_per_smiles_compare_csv(commit)
    ranking_block = _read_ranking_matrix(commit)
    calibration_block = _read_calibration_patterns(commit)

    # 3) Top anomalies
    anomalies = _top_anomalies(
        commit,
        raw_data.get("h_clash") or [],
        raw_data.get("inter_clash") or [],
        raw_data.get("stereo_correctness") or [],
        raw_data.get("failure_mode") or [],
        raw_data.get("topology") or [],
        raw_data.get("h_anomaly") or [],
    )

    # 3b) Code-location attribution: rank likely_function suggestions
    # across all detector records.  Empty list when YAML missing.
    code_hints_block = _build_code_hints_block(detectors_summary, raw_data)

    # 4) Champion data
    champion_data = {
        "is_rank_1_in_n_cells": ranking_block.get("n_rank_1_cells", 0)
        if ranking_block.get("present") else 0,
        "is_top_3_in_n_cells": ranking_block.get("n_top_3_cells", 0)
        if ranking_block.get("present") else 0,
        "rank_1_cells": ranking_block.get("rank_1_cells", []) if ranking_block.get("present") else [],
    }

    # 5) Top-level summary
    summary: Dict[str, Any] = {
        "n_files_in_archive": n_files_in_archive,
        "n_files_with_data": len(files_with_data),
        "n_detectors_present": sum(1 for v in detectors_summary.values() if v.get("present")),
        "n_detectors_total": len(DETECTOR_SUFFIXES),
        "csd_rmsd_median_heavy": csd_block.get("median_rmsd_heavy") if csd_block.get("present") else None,
        "csd_rmsd_pct_under_0.3A": (csd_block.get("fraction_under_0.3A") * 100
                                    if csd_block.get("present")
                                    and csd_block.get("fraction_under_0.3A") is not None
                                    else None),
        "csd_rmsd_pct_under_0.5A": (csd_block.get("fraction_under_0.5A") * 100
                                    if csd_block.get("present")
                                    and csd_block.get("fraction_under_0.5A") is not None
                                    else None),
        "csd_rmsd_pct_under_1.0A": (csd_block.get("fraction_under_1.0A") * 100
                                    if csd_block.get("present")
                                    and csd_block.get("fraction_under_1.0A") is not None
                                    else None),
        "h_clash_pct_files": detectors_summary.get("h_clash", {}).get("pct_files_with_clash"),
        "topology_pct_match": detectors_summary.get("topology", {}).get("pct_topology_match"),
        "topology_median_M_L_intactness": detectors_summary.get("topology", {})
            .get("median_M_L_intactness"),
        "stereo_pct_match": detectors_summary.get("stereo_correctness", {}).get("pct_match"),
        "md_break_pct_files": detectors_summary.get("md_break", {}).get("pct_files_with_break"),
        "n_rank_1_cells_in_matrix": ranking_block.get("n_rank_1_cells", 0)
            if ranking_block.get("present") else None,
        "n_top_3_cells_in_matrix": ranking_block.get("n_top_3_cells", 0)
            if ranking_block.get("present") else None,
    }

    out = {
        "schema_version": SCHEMA_VERSION,
        "commit": commit,
        "generated_at": datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
        "elapsed_aggregation_s": round(time.time() - started, 3),
        "data_root": str(ROOT),
        "summary": summary,
        "all_metrics": metrics_block,
        "csd_rmsd": csd_block,
        "per_smiles_compare": smiles_compare_block,
        "ranking_matrix": ranking_block,
        "calibration_status": calibration_block,
        "detectors": detectors_summary,
        "top_anomalies": anomalies,
        "code_hints": code_hints_block,
        "champion_data": champion_data,
    }
    return out


def _build_code_hints_block(detectors_summary: Dict[str, Any],
                            raw_data: Dict[str, List[dict]]) -> Dict[str, Any]:
    """Rank likely_function suggestions across all detector JSONL records.

    Returns:
      {
        "n_hints_loaded":     int,
        "n_records_scanned":  int,
        "n_records_matched":  int,
        "ranked_functions":   [
           {"likely_function": ..., "file": ...,
            "confidence": ..., "match_count": int,
            "hit_detectors": [str, ...],
            "example_hint_id": ...,
            "example_rationale": ...},
           ...
        ],
        "ranked_hints": [
           {"hint_id": ..., "match_count": int, "detectors": [...]},
           ...
        ]
      }

    When the YAML is missing/empty, returns the same shape with empty lists
    (backwards-compat: callers must tolerate an empty section).
    """
    if not _CODE_HINT_MAP:
        return {"n_hints_loaded": 0, "n_records_scanned": 0,
                "n_records_matched": 0, "ranked_functions": [],
                "ranked_hints": []}

    # YAML detector-key may differ from JSONL key; map detectors_summary
    # keys to YAML detector tags where they diverge.
    det_yaml_map = {
        "h_clash":             "h_clash",
        "inter_clash":         "inter_ligand_clash",
        "stereo_correctness":  "stereo_correctness",
        "topology":            "topology",
        "h_anomaly":           "h_anomaly",
        "coord_geometry":      "coord_geometry_realism",
        "coordgeom":           "coord_geometry_realism",
        "md_break":            "md_break",
        "ligand_specific":     "ligand_specific",
        "metal_specific":      "metal_specific",
        "aromaticity":         "aromaticity",
        "macrocycle":          "macrocycle_integrity",
        "bridginghapto":       "bridging_hapticity",
        "h_realism_extended":  "h_realism_extended",
        "hrealism_ext":        "h_realism_extended",
        "bond_length":         "bond_length",
        "bondlen":             "bond_length",
        "symmetry":            "symmetry",
        "substructure":        "substructure_integrity",
        "isocoverage":         "isomer_coverage_gap",
        "failure_mode":        "isomer_coverage_gap",
        "triangle":            "triangle_h",
        "bondorder":           "bond_order_preservation",
        "stereo":              "stereo_correctness",
    }

    fn_counter: Counter = Counter()
    fn_meta: Dict[str, Dict[str, Any]] = {}
    hint_counter: Counter = Counter()
    hint_meta: Dict[str, Dict[str, Any]] = {}
    n_scanned = 0
    n_matched = 0

    # Detector-specific records expand into multiple anomaly views.  For
    # detectors whose JSONL row is a per-file *summary* with a list of
    # nested anomalies, we synthesise an anomaly-dict for each entry so
    # every per-violation row gets attribution.
    def _expand_record(det_key: str, r: Dict[str, Any]) -> List[Dict[str, Any]]:
        out: List[Dict[str, Any]] = []
        if det_key in ("coordgeom", "coord_geometry"):
            for v in (r.get("violations") or []):
                out.append({
                    "anomaly_class": "angle_dev",
                    "observed": v.get("dev"),
                    "ideal_class": v.get("ideal_class"),
                    "d1_sym": v.get("d1_sym"),
                    "d2_sym": v.get("d2_sym"),
                    "metal": r.get("metal_sym"),
                })
        elif det_key in ("intclash", "inter_clash"):
            for c in (r.get("clashes") or []):
                ratio = c.get("ratio") or r.get("worst_ratio")
                grade = c.get("severity") or c.get("grade") or "moderate"
                out.append({
                    "anomaly_class": grade,
                    "observed": ratio,
                })
            if not out and r.get("n_clashes"):
                out.append({"anomaly_class": "inter_lig_clash",
                            "observed": r.get("worst_ratio")})
        elif det_key in ("h_clash", "hclash"):
            for c in (r.get("clashes") or []):
                out.append({"anomaly_class": "h_clash",
                            "observed": c.get("distance")})
            if not out and r.get("n_clash"):
                out.append({"anomaly_class": "h_clash"})
        elif det_key in ("md_break", "mdbreak"):
            for c in (r.get("breaks") or []):
                out.append({"anomaly_class": "md_break",
                            "observed": c.get("distance")})
            if not out and (r.get("n_breaks") or r.get("n_detached_donors")):
                out.append({"anomaly_class": "md_break"})
        elif det_key in ("triangle",):
            for c in (r.get("triangles") or r.get("anomalies") or []):
                out.append({"anomaly_class": "triangle_h"})
            if not out and r.get("n_anomalies"):
                out.append({"anomaly_class": "triangle_h"})
        elif det_key in ("h_anomaly", "hanomaly"):
            for c in (r.get("anomalies") or []):
                cls = c.get("class") or c.get("type") or c.get("kind") or ""
                out.append({"anomaly_class": str(cls).lower(),
                            "pattern": str(cls).lower()})
            if not out and r.get("n_anomalies"):
                out.append({"anomaly_class": "h_anomaly"})
        elif det_key in ("h_realism_extended", "hrealism_ext"):
            for c in (r.get("anomalies") or r.get("violations") or []):
                cls = c.get("class") or c.get("type") or ""
                out.append({"anomaly_class": str(cls).lower()})
        elif det_key in ("ligand_specific",):
            for tag in ("perchlorate", "carbonyl", "nhc", "nitrate",
                        "sulfate", "carbonate", "chlorate"):
                sub = r.get(tag)
                if not sub:
                    continue
                # sub may be a dict or list-of-dicts; try both shapes.
                if isinstance(sub, dict):
                    out.append({"pattern": tag, "anomaly_class": tag,
                                **{k: v for k, v in sub.items()
                                   if isinstance(v, (int, float, str))}})
                elif isinstance(sub, list):
                    for s in sub:
                        if isinstance(s, dict):
                            out.append({"pattern": tag, "anomaly_class": tag,
                                        **{k: v for k, v in s.items()
                                           if isinstance(v, (int, float, str))}})
        elif det_key in ("stereo_correctness", "stereo"):
            for v in (r.get("violations") or []):
                cls = v.get("type") or v.get("class") or "stereo"
                out.append({"anomaly_class": str(cls).lower(),
                            "observed": v.get("observed_angle")})
        elif det_key in ("topology",):
            if r.get("topology_match") is False or r.get("n_detached_donors"):
                out.append({"anomaly_class": "bridge_donor_lost",
                            "lost_atoms_count": r.get("n_detached_donors") or 0})
        elif det_key in ("aromaticity",):
            for ring in (r.get("rings") or r.get("aromatic_rings") or []):
                if isinstance(ring, dict):
                    out.append({"anomaly_class": "homa_low",
                                "ring_size": ring.get("size"),
                                "pattern": ring.get("kind") or ring.get("label")})
        if not out:
            # last-ditch: pass through the original record so helper can
            # still match on top-level fields like `pattern`.
            out.append(r)
        return out

    for det_key, rows in raw_data.items():
        yaml_det = det_yaml_map.get(det_key, det_key)
        for r in rows:
            anomalies_view = _expand_record(det_key, r)
            for av in anomalies_view:
                n_scanned += 1
                try:
                    hits = lookup_hints(yaml_det, av,
                                        hint_map=_CODE_HINT_MAP, max_results=1)
                except Exception:  # noqa: BLE001
                    hits = []
                if not hits:
                    continue
                n_matched += 1
                top = hits[0]
                fn = top.get("likely_function") or "?"
                fn_counter[fn] += 1
                fm = fn_meta.setdefault(fn, {
                    "likely_function": fn,
                    "file": top.get("file", "delfin/smiles_converter.py"),
                    "confidence": top.get("confidence", "low"),
                    "hit_detectors": set(),
                    "example_hint_id": top.get("id"),
                    "example_rationale": top.get("rationale", "")[:240],
                })
                fm["hit_detectors"].add(yaml_det)
                # Promote to highest confidence seen for the same function.
                cur_rank = {"high": 3, "medium": 2, "low": 1}.get(
                    str(fm["confidence"]).lower(), 1)
                new_rank = {"high": 3, "medium": 2, "low": 1}.get(
                    str(top.get("confidence", "low")).lower(), 1)
                if new_rank > cur_rank:
                    fm["confidence"] = top.get("confidence", "low")

                hid = top.get("id") or "?"
                hint_counter[hid] += 1
                hm = hint_meta.setdefault(hid, {
                    "hint_id": hid,
                    "likely_function": fn,
                    "confidence": top.get("confidence", "low"),
                    "detectors": set(),
                })
                hm["detectors"].add(yaml_det)

    ranked_functions = []
    for fn, n in fn_counter.most_common():
        meta = fn_meta[fn]
        ranked_functions.append({
            "likely_function": meta["likely_function"],
            "file":            meta["file"],
            "confidence":      meta["confidence"],
            "match_count":     n,
            "hit_detectors":   sorted(meta["hit_detectors"]),
            "example_hint_id": meta["example_hint_id"],
            "example_rationale": meta["example_rationale"],
        })
    ranked_hints = []
    for hid, n in hint_counter.most_common():
        meta = hint_meta[hid]
        ranked_hints.append({
            "hint_id":         meta["hint_id"],
            "likely_function": meta["likely_function"],
            "confidence":      meta["confidence"],
            "match_count":     n,
            "detectors":       sorted(meta["detectors"]),
        })

    return {
        "n_hints_loaded":    len(_CODE_HINT_MAP),
        "n_records_scanned": n_scanned,
        "n_records_matched": n_matched,
        "ranked_functions":  ranked_functions,
        "ranked_hints":      ranked_hints,
    }


# --------------------------------------------------------------------------
# CLI
# --------------------------------------------------------------------------
def _resolve_output(commit: str, output: Optional[str], output_dir: Optional[str]) -> Path:
    if output:
        return Path(output)
    base = Path(output_dir) if output_dir else (PER_COMMIT / commit)
    if not base.is_absolute():
        base = (Path.cwd() / base).resolve()
    if base.name == commit:
        target = base / "aggregate.json"
    elif output_dir:
        target = base / commit / "aggregate.json"
    else:
        target = base / "aggregate.json"
    return target


def _write_json(target: Path, data: Dict[str, Any]) -> None:
    target.parent.mkdir(parents=True, exist_ok=True)
    target.write_text(json.dumps(data, indent=2, ensure_ascii=False), encoding="utf-8")


def main(argv: Optional[List[str]] = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    g = ap.add_mutually_exclusive_group(required=True)
    g.add_argument("--commit", help="single commit/archive name (a sub-folder of the archive folder)")
    g.add_argument("--all-commits", action="store_true",
                   help="aggregate every commit found in the archive folder")
    ap.add_argument("--output", help="output file path (single-commit only)")
    ap.add_argument("--output-dir", help="output directory (default: results/per_commit/<commit>/)")
    ap.add_argument("--list", action="store_true",
                    help="just list discovered commits and exit")
    ap.add_argument("--verbose", "-v", action="store_true",
                    help="echo each aggregate file written")
    ap.add_argument("--data-root", default=None,
                    help="data root holding archive/ and results/ (default: WEDDELL_DATA_ROOT or the current directory)")
    args = ap.parse_args(argv)
    if args.data_root:
        _set_data_root(args.data_root)

    if args.list:
        for c in discover_commits():
            print(c)
        return 0

    rc = 0
    if args.commit:
        commits = [args.commit]
    else:
        commits = discover_commits()
        if not commits:
            print(f"[aggregate] no commits with detector data found under {XYZ_ARCHIVE}",
                  file=sys.stderr)
            return 1

    for commit in commits:
        try:
            data = aggregate_commit(commit)
        except Exception as exc:  # noqa: BLE001
            print(f"[aggregate] FAIL {commit}: {exc.__class__.__name__}: {exc}", file=sys.stderr)
            rc = 2
            continue
        target = _resolve_output(commit, args.output if args.commit else None,
                                 args.output_dir)
        _write_json(target, data)
        if args.verbose or args.all_commits:
            n_det = data["summary"]["n_detectors_present"]
            n_tot = data["summary"]["n_detectors_total"]
            print(f"[aggregate] wrote {target} "
                  f"(detectors={n_det}/{n_tot}, "
                  f"files={data['summary']['n_files_with_data']})")
    return rc


if __name__ == "__main__":
    sys.exit(main())
