#!/usr/bin/env python
"""Generic calibration framework for DELFIN geometry detectors.

Provides:

  * `CalibrationCollector` — aggregates raw measurements (distances, angles,
    out-of-plane displacements ...) into per-`pair_type` distributions.

  * `CalibratableDetector` — abstract base class. A detector subclass must
    implement `iter_measurements(atoms, metas, adj)` to yield per-measurement
    dicts {atom_a, atom_b, metric, value}. Calibration + application logic
    is shared.

  * Two reference implementations:

      `BondLenDetector(metric='bond_distance')` — yields a measurement for
        every covalent bond in the bond graph; pair_type =
        `canonical_pair(type_a, type_b)`.

      `MDistanceDetector(metric='md_distance')` — yields metal-donor
        distances only. Useful for measuring trans-influence.

These two are illustrative. Production detectors (`find_h_anomaly`,
`find_md_break`, ...) live in their own files; they remain unchanged.
The framework reads/aggregates their JSONL output via `attach_pair_types`
helpers below.

Universal: NO refcode/SMILES hardcodes. Geometry-only.
"""
from __future__ import annotations

import json
import math
import statistics
from collections import Counter, defaultdict
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any, Dict, Iterable, Iterator, List, Optional, Sequence, Tuple

import sys
from delfin.weddell.detectors.atom_type_classifier import (  # noqa: E402
    AtomTypeMeta,
    build_bond_graph,
    canonical_pair,
    classify_all,
    _dist,
    _angle_at,
)
from delfin.weddell.detectors.find_triangle_h import parse_multiframe_xyz  # noqa: E402


# ---------------------------------------------------------------------------
# Distribution collector
# ---------------------------------------------------------------------------

class CalibrationCollector:
    """Aggregates raw measurements per (pair_type, metric) from reference set.

    Also aggregates per-chemistry-class buckets in `by_class_distributions`
    when `add_measurement` is called with a non-empty `chemistry_class`
    keyword.  Class buckets are independent from the global distribution
    and are used by `compute_thresholds(..., per_class=True)` to emit a
    `by_class:` sub-dict alongside the global stats.
    """

    def __init__(self) -> None:
        # {(metric, pair_type): [values]}
        self.distributions: Dict[Tuple[str, str], List[float]] = defaultdict(list)
        # {(metric, pair_type, class): [values]}
        self.by_class_distributions: Dict[Tuple[str, str, str], List[float]] = defaultdict(list)

    def add_measurement(
        self, metric: str, type_a: str, type_b: str, value: float,
        chemistry_class: Optional[str] = None,
    ) -> None:
        pair = canonical_pair(type_a, type_b)
        self.distributions[(metric, pair)].append(value)
        if chemistry_class:
            self.by_class_distributions[(metric, pair, chemistry_class)].append(value)

    def n_measurements(self) -> int:
        return sum(len(v) for v in self.distributions.values())

    def n_pairs(self) -> int:
        return len(self.distributions)

    @staticmethod
    def _summarize(arr: List[float], percentile_low: float, percentile_high: float) -> Dict[str, Any]:
        """Compute the canonical stats dict (mean / std / p_low / p_high / ...)
        for a sorted list of floats `arr`."""
        n = len(arr)
        mean = sum(arr) / n
        if n > 1:
            var = sum((v - mean) ** 2 for v in arr) / (n - 1)
            std = math.sqrt(var)
        else:
            std = 0.0

        def _pct(p: float) -> float:
            if n == 1:
                return arr[0]
            k = (n - 1) * p / 100.0
            f = math.floor(k)
            c = math.ceil(k)
            if f == c:
                return arr[int(k)]
            d0 = arr[int(f)] * (c - k)
            d1 = arr[int(c)] * (k - f)
            return d0 + d1

        return {
            "mean": round(mean, 4),
            "std": round(std, 4),
            "p_low": round(_pct(percentile_low), 4),
            "p_high": round(_pct(percentile_high), 4),
            "p_99_9": round(_pct(99.9), 4),
            "min_observed": round(arr[0], 4),
            "max_observed": round(arr[-1], 4),
            "n_samples": n,
        }

    def compute_thresholds(
        self,
        percentile_low: float = 5.0,
        percentile_high: float = 99.0,
        min_samples: int = 20,
        per_class: bool = False,
        per_class_min_samples: Optional[int] = None,
    ) -> Dict[str, Dict[str, Dict[str, Any]]]:
        """Per (metric, pair_type) compute summary statistics & percentiles.

        Returns nested dict: {metric: {pair_type: {mean, std, p_low, ...}}}.
        Pairs with fewer than `min_samples` points are dropped.

        With `per_class=True`, when class buckets exist for a (metric, pair),
        a `by_class:` sub-dict is appended to the global stats containing
        per-class summary stats.  Per-class buckets with fewer than
        `per_class_min_samples` (default = max(min_samples//2, 5)) are
        dropped from the `by_class:` sub-dict (the global stats remain).
        Global mean is recomputed as the *median across class means* when
        per-class data exists, providing a class-balanced fallback as
        specified by the orchestrator.
        """
        if per_class_min_samples is None:
            per_class_min_samples = max(min_samples // 2, 5)
        out: Dict[str, Dict[str, Dict[str, Any]]] = defaultdict(dict)
        for (metric, pair), vals in self.distributions.items():
            if len(vals) < min_samples:
                continue
            arr = sorted(vals)
            stats = self._summarize(arr, percentile_low, percentile_high)
            if per_class:
                cls_stats: Dict[str, Dict[str, Any]] = {}
                for (m2, p2, cls), cvals in self.by_class_distributions.items():
                    if m2 != metric or p2 != pair:
                        continue
                    if len(cvals) < per_class_min_samples:
                        continue
                    cls_stats[cls] = self._summarize(
                        sorted(cvals), percentile_low, percentile_high)
                if cls_stats:
                    stats["by_class"] = cls_stats
                    # class-balanced global fallback: median of per-class means
                    cls_means = sorted(cs["mean"] for cs in cls_stats.values())
                    if cls_means:
                        n_cm = len(cls_means)
                        if n_cm % 2 == 1:
                            stats["mean"] = round(cls_means[n_cm // 2], 4)
                        else:
                            stats["mean"] = round(
                                0.5 * (cls_means[n_cm // 2 - 1] + cls_means[n_cm // 2]), 4)
            out[metric][pair] = stats
        return dict(out)


# ---------------------------------------------------------------------------
# Detector base class
# ---------------------------------------------------------------------------

@dataclass
class Anomaly:
    file: str
    frame: int
    metric: str
    pair_type: str
    atom_a: int
    atom_b: int
    sym_a: str
    sym_b: str
    observed: float
    mean: Optional[float] = None
    std: Optional[float] = None
    p_low: Optional[float] = None
    p_high: Optional[float] = None
    z_score: Optional[float] = None
    severity: Optional[str] = None  # 'low' | 'medium' | 'high'
    detector: str = ""


class CalibratableDetector:
    """Abstract base. Subclasses implement `iter_measurements(...)`."""

    name: str = "abstract"
    metric: str = "value"

    # ---- Subclass override --------------------------------------------------

    def iter_measurements(
        self,
        atoms: Sequence[Tuple[str, float, float, float]],
        metas: List[AtomTypeMeta],
        adj: List[List[int]],
    ) -> Iterator[Dict[str, Any]]:
        """Yield {atom_a, atom_b, value} dicts for every measurement."""
        raise NotImplementedError

    # ---- Calibration --------------------------------------------------------

    def calibrate(
        self,
        ref_dir: Path,
        collector: Optional[CalibrationCollector] = None,
        max_files: Optional[int] = None,
        class_extractor: Optional[Any] = None,
    ) -> CalibrationCollector:
        """Walk reference XYZs, drive `iter_measurements`, fill collector.

        `class_extractor`, if provided, is a callable
        `(file_path, header) -> chemistry_class_str` whose return value is
        passed to `collector.add_measurement(..., chemistry_class=...)`.
        Without it, the collector's per-class buckets stay empty and the
        emitted YAML has no `by_class:` blocks (backwards-compat).
        """
        if collector is None:
            collector = CalibrationCollector()
        files = sorted(ref_dir.glob("*.xyz"))
        if max_files:
            files = files[:max_files]
        for f in files:
            for header, atoms in parse_multiframe_xyz(f):
                metas, adj, _, _ = classify_all(atoms)
                cls = class_extractor(f, header) if class_extractor else None
                for m in self.iter_measurements(atoms, metas, adj):
                    a = m["atom_a"]
                    b = m["atom_b"]
                    type_a = metas[a].type_string
                    type_b = metas[b].type_string
                    collector.add_measurement(
                        self.metric, type_a, type_b, m["value"],
                        chemistry_class=cls,
                    )
        return collector

    # ---- Application --------------------------------------------------------

    def detect_with_calibration(
        self,
        xyz_path: Path,
        thresholds: Optional[Dict[str, Dict[str, Any]]] = None,  # thresholds for THIS detector's metric
        z_score_flag: float = 3.0,
    ) -> List[Anomaly]:
        """Run detector on `xyz_path`; flag anything outside [p_low, p_high]
        OR with |z| >= z_score_flag (whichever stricter).

        If `thresholds` is None, loads the canonical runtime config emitted
        by `detector_calibrate.py` (config/detector_thresholds.yaml) and
        picks the slice for this detector's `name`+`metric`."""
        if thresholds is None:
            thresholds = load_runtime_thresholds_for(self.name, self.metric) or {}
        results: List[Anomaly] = []
        for frame_idx, (header, atoms) in enumerate(parse_multiframe_xyz(xyz_path)):
            metas, adj, _, _ = classify_all(atoms)
            for m in self.iter_measurements(atoms, metas, adj):
                a = m["atom_a"]
                b = m["atom_b"]
                obs = m["value"]
                pair = canonical_pair(metas[a].type_string, metas[b].type_string)
                t = thresholds.get(pair)
                if not t:
                    # try fallback: element-only pair
                    fallback = canonical_pair(metas[a].element, metas[b].element)
                    t = thresholds.get(fallback)
                    if not t:
                        continue
                mean = t.get("mean", 0.0)
                std = t.get("std", 0.0) or 1e-9
                z = (obs - mean) / std
                p_low = t.get("p_low")
                p_high = t.get("p_high")
                outside = False
                if p_low is not None and obs < p_low:
                    outside = True
                if p_high is not None and obs > p_high:
                    outside = True
                if outside or abs(z) >= z_score_flag:
                    sev = "low"
                    if abs(z) >= 5:
                        sev = "high"
                    elif abs(z) >= 3:
                        sev = "medium"
                    results.append(Anomaly(
                        file=xyz_path.name,
                        frame=frame_idx,
                        metric=self.metric,
                        pair_type=pair,
                        atom_a=a, atom_b=b,
                        sym_a=metas[a].element, sym_b=metas[b].element,
                        observed=round(obs, 4),
                        mean=mean, std=round(std, 4),
                        p_low=p_low, p_high=p_high,
                        z_score=round(z, 2),
                        severity=sev,
                        detector=self.name,
                    ))
        return results


# ---------------------------------------------------------------------------
# Reference detector implementations
# ---------------------------------------------------------------------------

class BondLenDetector(CalibratableDetector):
    """Every covalent bond -> a (sym_a, sym_b, distance) measurement.

    Pair_type = canonical_pair of the two atom types (with full L1-L5 context).
    """
    name = "bondlen_calibrated"
    metric = "bond_distance"

    def iter_measurements(
        self,
        atoms: Sequence[Tuple[str, float, float, float]],
        metas: List[AtomTypeMeta],
        adj: List[List[int]],
    ) -> Iterator[Dict[str, Any]]:
        n = len(atoms)
        for i in range(n):
            for j in adj[i]:
                if j <= i:
                    continue
                d = _dist(atoms[i], atoms[j])
                yield {"atom_a": i, "atom_b": j, "value": d}


class MDistanceDetector(CalibratableDetector):
    """Distances from every metal centre to every donor atom directly bonded."""
    name = "mdistance_calibrated"
    metric = "md_distance"

    def iter_measurements(
        self,
        atoms: Sequence[Tuple[str, float, float, float]],
        metas: List[AtomTypeMeta],
        adj: List[List[int]],
    ) -> Iterator[Dict[str, Any]]:
        for i, m in enumerate(metas):
            if not m.metal_coord:
                continue
            # find the metal partner
            for j in adj[i]:
                if metas[j].element == m.element:
                    continue
                # j must be a metal: by definition meta[i].metal_coord => some neighbour is metal
            # alternative, find metals among neighbours directly
            for j in adj[i]:
                # j is metal iff classify_all marked j with element in METAL set;
                # here we use type_string heuristics: metal centres have empty L2/L3
                # (no hybridization, no ring) — simplest: look at element symbol.
                from delfin.weddell.detectors.atom_type_classifier import _METAL_SYMS
                if atoms[j][0] in _METAL_SYMS:
                    d = _dist(atoms[i], atoms[j])
                    a, b = (j, i) if j < i else (i, j)
                    yield {"atom_a": a, "atom_b": b, "value": d}


# ---------------------------------------------------------------------------
# Helpers: load JSONL outputs from production detectors and re-tag with
# pair_type + z-score using calibration thresholds.
# ---------------------------------------------------------------------------

def attach_pair_types_to_hanomaly_jsonl(
    hanomaly_jsonl: Path,
    archive_dir: Path,
    thresholds: Dict[str, Dict[str, Any]],
) -> List[Anomaly]:
    """Re-classify h_anomaly JSONL records with fine-grained pair_types.

    The production `find_h_anomaly.py` already records:
      {file, header, h_idx, class, p_sym, d_parent, n2_sym, d_second, ...}

    For each record we read the corresponding XYZ frame, run the classifier,
    and attach (pair_type, z_score, severity) using the calibration data.
    Only the BOND_LEN class is calibrated here (most informative).
    """
    out: List[Anomaly] = []
    # cache classified frames per file
    cache: Dict[str, Tuple[List[AtomTypeMeta], List[Tuple[str, float, float, float]]]] = {}
    with hanomaly_jsonl.open() as fh:
        for raw in fh:
            try:
                rec = json.loads(raw)
            except json.JSONDecodeError:
                continue
            fn = rec.get("file") or rec.get("xyz")
            if not fn:
                continue
            xyz_path = archive_dir / fn
            if not xyz_path.exists():
                continue
            anomalies = rec.get("anomalies") or rec.get("flags") or []
            # We expect the detector aggregated multi-frame; pull first frame
            if fn not in cache:
                for header, atoms in parse_multiframe_xyz(xyz_path):
                    metas, adj, _, _ = classify_all(atoms)
                    cache[fn] = (metas, atoms)
                    break
            metas, atoms = cache.get(fn, ([], []))
            if not metas:
                continue
            for a in anomalies:
                cls = a.get("class")
                if cls != "BOND_LEN":
                    continue
                hi = a.get("h_idx")
                if hi is None or hi >= len(atoms):
                    continue
                # parent = bonded heavy
                # (h_anomaly already chose nearest heavy as parent — re-derive)
                d1 = a.get("d_parent")
                p_sym = a.get("p_sym", "?")
                # find parent index (closest heavy atom)
                pi = None
                pmin = 1e9
                for k, ka in enumerate(atoms):
                    if ka[0] == "H":
                        continue
                    if k >= len(metas):
                        continue
                    d = _dist(atoms[hi], ka)
                    if d < pmin:
                        pmin = d
                        pi = k
                if pi is None:
                    continue
                pair = canonical_pair(metas[hi].type_string, metas[pi].type_string)
                t = thresholds.get(pair) or thresholds.get(canonical_pair("H", p_sym))
                if not t:
                    continue
                mean = t.get("mean", 0.0)
                std = t.get("std", 0.0) or 1e-9
                z = (d1 - mean) / std
                sev = "high" if abs(z) >= 5 else ("medium" if abs(z) >= 3 else "low")
                out.append(Anomaly(
                    file=fn, frame=0,
                    metric="bond_distance",
                    pair_type=pair,
                    atom_a=pi, atom_b=hi,
                    sym_a=p_sym, sym_b="H",
                    observed=d1, mean=mean, std=std,
                    p_low=t.get("p_low"), p_high=t.get("p_high"),
                    z_score=round(z, 2), severity=sev,
                    detector="h_anomaly_calibrated",
                ))
    return out


def aggregate_recurring_patterns(anomalies: List[Anomaly], top_k: int = 20) -> List[Dict[str, Any]]:
    """Find which (metric, pair_type) combinations have most violations.

    Returns list of {pair_type, metric, count, n_files, total_severity, mean_z}.
    """
    pat_count: Counter = Counter()
    pat_files: Dict[str, set] = defaultdict(set)
    pat_sev: Dict[str, float] = defaultdict(float)
    pat_z: Dict[str, List[float]] = defaultdict(list)
    for a in anomalies:
        key = f"{a.metric}::{a.pair_type}"
        pat_count[key] += 1
        pat_files[key].add(a.file)
        z = abs(a.z_score) if a.z_score is not None else 0.0
        pat_sev[key] += z
        pat_z[key].append(z)
    rows: List[Dict[str, Any]] = []
    for key, cnt in pat_count.most_common(top_k):
        zs = pat_z[key]
        rows.append({
            "pattern": key,
            "count": cnt,
            "n_files": len(pat_files[key]),
            "total_severity": round(pat_sev[key], 1),
            "mean_z": round(sum(zs) / len(zs), 2) if zs else 0.0,
            "max_z": round(max(zs), 2) if zs else 0.0,
        })
    return rows


# ---------------------------------------------------------------------------
# YAML I/O (minimal — no PyYAML dependency: emit human-readable, parse via re)
# ---------------------------------------------------------------------------

def thresholds_to_yaml(
    metadata: Dict[str, Any],
    detectors: Dict[str, Dict[str, Dict[str, Any]]],
) -> str:
    """Emit a YAML-ish config string. Order: metadata, then per detector a
    `pair_thresholds` map. Hand-crafted to keep zero external deps.

    Per-class overrides: a stats-dict entry may carry a sub-dict
    `by_class: {<class>: {stat_keys ...}, ...}`.  These are emitted as
    nested indented blocks (12 + 14 spaces) and parsed back symmetrically by
    `thresholds_from_yaml`.  Flat stat-keys (mean/std/...) coexist with
    `by_class:` and serve as the global fallback."""
    lines: List[str] = []
    lines.append("# DELFIN calibrated detector thresholds")
    lines.append("# Auto-generated by calibration_framework.py")
    lines.append("")
    lines.append("calibration_metadata:")
    for k, v in metadata.items():
        lines.append(f"  {k}: {v}")
    lines.append("")
    lines.append("detectors:")
    for det, by_metric in detectors.items():
        lines.append(f"  {det}:")
        for metric, by_pair in by_metric.items():
            lines.append(f"    {metric}:")
            lines.append(f"      pair_thresholds:")
            # sort pairs by sample-count descending for readability
            pair_items = sorted(by_pair.items(), key=lambda kv: -(kv[1].get("n_samples", 0) if isinstance(kv[1], dict) else 0))
            for pair, stats in pair_items:
                # quote the key (contains spaces and pipe chars)
                lines.append(f"        \"{pair}\":")
                if not isinstance(stats, dict):
                    continue
                for sk, sv in stats.items():
                    if sk == "by_class" and isinstance(sv, dict):
                        lines.append(f"          by_class:")
                        for cls_name, cls_stats in sv.items():
                            lines.append(f"            {cls_name}:")
                            if isinstance(cls_stats, dict):
                                for csk, csv in cls_stats.items():
                                    lines.append(f"              {csk}: {csv}")
                    else:
                        lines.append(f"          {sk}: {sv}")
    lines.append("")
    return "\n".join(lines)


def thresholds_from_yaml(yaml_text: str) -> Tuple[Dict[str, Any], Dict[str, Dict[str, Dict[str, Any]]]]:
    """Parse the YAML emitted by `thresholds_to_yaml`. Minimal parser:
    handles 2-space indent + double-quoted keys with pipe.

    Recognises `by_class:` nested blocks at indent=10 (`by_class:`),
    indent=12 (`<class_name>:`), indent=14 (`<stat_key>: <value>`).  These
    are stored as `entry["by_class"][class_name][stat_key] = value`."""
    metadata: Dict[str, Any] = {}
    detectors: Dict[str, Dict[str, Dict[str, Any]]] = defaultdict(lambda: defaultdict(dict))
    section: Optional[str] = None  # 'metadata' | 'detectors'
    cur_det: Optional[str] = None
    cur_metric: Optional[str] = None
    cur_pair: Optional[str] = None
    cur_class: Optional[str] = None  # within a `by_class:` sub-block
    in_pair_thresholds = False
    in_by_class = False
    for raw in yaml_text.splitlines():
        if not raw.strip() or raw.lstrip().startswith("#"):
            continue
        line = raw.rstrip()
        indent = len(line) - len(line.lstrip())
        body = line.strip()
        if indent == 0 and body.startswith("calibration_metadata:"):
            section = "metadata"
            continue
        if indent == 0 and body.startswith("detectors:"):
            section = "detectors"
            cur_det = cur_metric = cur_pair = cur_class = None
            in_by_class = False
            continue
        if section == "metadata" and indent == 2 and ":" in body:
            k, _, v = body.partition(":")
            metadata[k.strip()] = _coerce(v.strip())
            continue
        if section == "detectors":
            if indent == 2 and body.endswith(":"):
                cur_det = body[:-1].strip()
                cur_metric = cur_pair = cur_class = None
                in_pair_thresholds = False
                in_by_class = False
                continue
            if indent == 4 and body.endswith(":"):
                cur_metric = body[:-1].strip()
                cur_pair = cur_class = None
                in_pair_thresholds = False
                in_by_class = False
                continue
            if indent == 6 and body.startswith("pair_thresholds"):
                in_pair_thresholds = True
                in_by_class = False
                continue
            if indent == 8 and body.endswith(":") and in_pair_thresholds:
                # quoted key
                k = body[:-1].strip()
                if k.startswith('"') and k.endswith('"'):
                    k = k[1:-1]
                cur_pair = k
                cur_class = None
                in_by_class = False
                if cur_det and cur_metric:
                    detectors[cur_det][cur_metric].setdefault(cur_pair, {})
                continue
            # by_class block: opens at indent=10
            if (indent == 10 and body.rstrip(":") == "by_class"
                    and cur_pair and cur_det and cur_metric):
                in_by_class = True
                cur_class = None
                detectors[cur_det][cur_metric][cur_pair].setdefault("by_class", {})
                continue
            # class name: indent=12 inside by_class
            if (in_by_class and indent == 12 and body.endswith(":")
                    and cur_pair and cur_det and cur_metric):
                cur_class = body[:-1].strip()
                detectors[cur_det][cur_metric][cur_pair]["by_class"].setdefault(cur_class, {})
                continue
            # class stat: indent=14 inside by_class
            if (in_by_class and indent == 14 and ":" in body
                    and cur_class and cur_pair and cur_det and cur_metric):
                k, _, v = body.partition(":")
                detectors[cur_det][cur_metric][cur_pair]["by_class"][cur_class][k.strip()] = _coerce(v.strip())
                continue
            # flat stat: indent=10 (non-by_class)
            if indent == 10 and ":" in body and cur_pair and cur_det and cur_metric:
                # `body` form: "key: value" — but `by_class:` already handled above.
                k, _, v = body.partition(":")
                k = k.strip()
                if k == "by_class":
                    continue
                # leaving the by_class sub-block when a flat stat appears
                in_by_class = False
                cur_class = None
                detectors[cur_det][cur_metric][cur_pair][k] = _coerce(v.strip())
                continue
    # convert defaultdicts to plain dicts for cleaner usage
    return metadata, {d: {m: dict(p) for m, p in dm.items()} for d, dm in detectors.items()}


def _coerce(s: str) -> Any:
    try:
        if "." in s or "e" in s.lower():
            return float(s)
        return int(s)
    except ValueError:
        return s.strip('"')


# ---------------------------------------------------------------------------
# Runtime-config loader: detectors read this when no explicit thresholds
# argument is passed. Set by detector_calibrate.py --apply.
# ---------------------------------------------------------------------------

import os as _os

CANONICAL_RUNTIME_YAML = Path(__file__).resolve().parent.parent / "config" / "detector_thresholds.yaml"

_RUNTIME_CACHE: Dict[str, Tuple[Dict[str, Any], Dict[str, Dict[str, Dict[str, Any]]]]] = {}

# Cache for _resolve_runtime_yaml_path: keyed by (yaml_path_str_or_None, env_var_str_or_None).
# Path.resolve() incurs an lstat syscall; detectors hit this thousands of times per frame.
# Welle-3 T8.1 forensik measured 1.5M lstat syscalls (37% runtime) before this cache.
_RESOLVE_CACHE: Dict[Tuple[Optional[str], Optional[str]], Path] = {}


def _resolve_runtime_yaml_path(yaml_path: Optional[Path]) -> Path:
    """Resolve canonical runtime YAML, honouring DELFIN_RUNTIME_THRESHOLDS_YAML
    env-var override (for synthetic-YAML smoke tests / per-run calibration).

    Result is memoised on (yaml_path_str, env_var_str). Env-var changes between
    calls invalidate the cached entry naturally because the key changes; callers
    that mutate env-vars mid-run still get fresh resolutions."""
    env = _os.environ.get("DELFIN_RUNTIME_THRESHOLDS_YAML")
    key = (str(yaml_path) if yaml_path is not None else None, env)
    cached = _RESOLVE_CACHE.get(key)
    if cached is not None:
        return cached
    if yaml_path is not None:
        resolved = yaml_path.resolve()
    elif env:
        resolved = Path(env).resolve()
    else:
        resolved = CANONICAL_RUNTIME_YAML.resolve()
    _RESOLVE_CACHE[key] = resolved
    return resolved


def load_runtime_thresholds(yaml_path: Optional[Path] = None) \
        -> Tuple[Dict[str, Any], Dict[str, Dict[str, Dict[str, Any]]]]:
    """Return (metadata, detectors) parsed from the canonical runtime YAML
    (or `yaml_path` if given, or $DELFIN_RUNTIME_THRESHOLDS_YAML if set).
    Returns ({}, {}) if file missing. Cached by absolute path for repeated calls."""
    path = _resolve_runtime_yaml_path(yaml_path)
    key = str(path)
    if key in _RUNTIME_CACHE:
        return _RUNTIME_CACHE[key]
    if not path.is_file():
        empty: Tuple[Dict[str, Any], Dict[str, Dict[str, Dict[str, Any]]]] = ({}, {})
        _RUNTIME_CACHE[key] = empty
        return empty
    parsed = thresholds_from_yaml(path.read_text())
    _RUNTIME_CACHE[key] = parsed
    return parsed


def load_runtime_thresholds_for(detector_name: str, metric: str,
                                chemistry_class: Optional[str] = None) \
        -> Dict[str, Dict[str, Any]]:
    """Convenience: return the {pair_type: stats} slice for a given
    detector + metric, or {} if absent.

    When `chemistry_class` is provided (e.g. "no_metal", "sigma", "hapto",
    "multi-sigma", "multi-hapto"; legacy "mono"/"multi"/"X10"/"other" still
    accepted for backwards compat with cached YAML), entries that carry a
    `by_class:` sub-dict are projected to their per-class stats; entries
    without a `by_class:` sub-dict (or whose `by_class:` lacks the
    requested class) keep their flat / global stats unchanged.

    Lookup order per <key>:
        1. `<key>.by_class[chemistry_class]`  (per-class override)
        2. flat `<key>` entry                (global)
        3. caller's default                  (handled by caller)
    """
    _, detectors = load_runtime_thresholds()
    by_pair = detectors.get(detector_name, {}).get(metric, {})
    if not chemistry_class or not by_pair:
        return by_pair
    projected: Dict[str, Dict[str, Any]] = {}
    for pair, stats in by_pair.items():
        if isinstance(stats, dict) and isinstance(stats.get("by_class"), dict):
            cls_stats = stats["by_class"].get(chemistry_class)
            if isinstance(cls_stats, dict) and cls_stats:
                # Merge: per-class stats override the flat baseline keys
                merged = {k: v for k, v in stats.items() if k != "by_class"}
                merged.update(cls_stats)
                projected[pair] = merged
                continue
        projected[pair] = stats
    return projected


def load_runtime_thresholds_for_class(detector_name: str, metric: str,
                                      chemistry_class: Optional[str]) \
        -> Dict[str, Dict[str, Any]]:
    """Class-aware wrapper around `load_runtime_thresholds_for`.

    Equivalent to `load_runtime_thresholds_for(detector, metric, cls)`.
    Provided as a distinct symbol for call-sites that want to be explicit
    about per-class lookup."""
    return load_runtime_thresholds_for(detector_name, metric, chemistry_class)
