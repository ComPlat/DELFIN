#!/usr/bin/env python
"""Wired-detector calibration helpers.

Bridges the architecture gap between `detector_calibrate.py` (which only
runs the 2 `CalibratableDetector` subclasses) and the 26 other detectors
that use `_t(metric, key, default)` to read thresholds from
`detectors.<short_name>.<metric>.pair_thresholds.<key>` in the canonical
YAML.

Public surface
--------------
* `discover_wired_detectors(scripts_dir)`
    -> List[(detector_short_name, source_file, metric, key, default)]

* `run_wired_detector(detector_short_name, ref_dir, out_jsonl, ...)`
    -> rc (subprocess return code)

* `extract_distributions(detector_short_name, jsonl_path)`
    -> Dict[(metric, key), List[float]]

* `emit_wired_thresholds(discovered, distributions, p_low, p_high, min_samples)`
    -> Dict[detector_name, {metric: {key: {value, p_low, p_high, n_samples, ...}}}]

Universal: zero refcode/SMILES/element shortcuts.  Only literal-default
`_t()` calls are picked up; calls with variable defaults are skipped.
"""
from __future__ import annotations

import ast
import json
import re
import subprocess
import sys
from collections import defaultdict
from pathlib import Path
from statistics import median
from typing import Any, Callable, Dict, List, Optional, Tuple

# ---------------------------------------------------------------------------
# Detector registry: filename stem -> (short_name in YAML, JSONL suffix,
# whether the script accepts `--output <jsonl>` and runs as
# `python <script> <archive_dir> --output <out>`).
# ---------------------------------------------------------------------------
# `short_name` is the literal first arg to `load_runtime_thresholds_for(...)`
# inside each find_*.py — that's the YAML namespace.  Verified by grep.
DETECTOR_FILES: List[Tuple[str, str, str, bool]] = [
    # (file_stem,                       short_name,              jsonl_suffix,  takes_output_flag)
    ("find_h_anomaly",                  "h_anomaly",             "hanomaly",     False),
    ("find_h_realism_extended",         "h_realism_extended",    "hrealism_ext", True),
    ("find_coord_geometry_realism",     "coord_geometry_realism","coordgeom",    True),
    ("find_metal_specific",             "metal_specific",        "metalspecific",True),
    ("find_aromaticity",                "aromaticity",           "aromaticity",  True),
    ("find_macrocycle_integrity",       "macrocycle_integrity",  "macrocycle",   True),
    ("find_topology_loss",              "topology_loss",         "topology",     False),
    ("find_md_break",                   "md_break",              "mdbreak",      True),
    ("find_bridging_hapticity",         "bridging_hapticity",    "bridginghapto",True),
    ("find_ligand_specific",            "ligand_specific",       "ligspecific",  True),
    ("find_substructure_integrity",     "substructure_integrity","substructure", True),
    ("find_symmetry",                   "symmetry",              "symmetry",     True),
    ("find_pyramidalization",           "pyramidalization",      "pyramid",      True),
    ("find_conformational_analysis",    "conformational_analysis","confanalysis",True),
    ("find_stereo_correctness",         "stereo_correctness",    "stereo",       True),
    ("find_energy_realism",             "energy_realism",        "energy",       True),
    ("find_failure_mode_classifier",    "failure_mode_classifier","failuremode", True),
    ("find_isomer_coverage_gap",        "isomer_coverage_gap",   "isocoverage",  True),
    ("find_csd_vs_delfin_diff",         "csd_vs_delfin_diff",    "csddiff",      True),
    ("bond_order_preservation",         "bond_order",            "bondorder",    False),
    ("detector_severity_aggregator",    "severity_aggregator",   "severity",     False),
]


# ---------------------------------------------------------------------------
# Auto-discovery: scan find_*.py files for `_t(metric, key, default)` calls
# with literal arguments.
# ---------------------------------------------------------------------------

def _module_constants(text: str) -> Dict[str, Any]:
    """AST-extract module-level constant assignments.

    Captures `NAME = <Constant>` and `NAME = {<str_key>: <Constant>, ...}` so
    that `_t(metric, key, NAME)` and `_t(metric, key, NAME["KEY"])` defaults
    can be resolved.  Names assigned non-trivially (e.g. via fn calls) are
    skipped.  Universal: scope-only AST inspection, no imports / exec.
    """
    consts: Dict[str, Any] = {}
    try:
        tree = ast.parse(text)
    except SyntaxError:
        return consts
    for node in tree.body:
        # Plain assignment: NAME = value
        if isinstance(node, ast.Assign) and len(node.targets) == 1 \
                and isinstance(node.targets[0], ast.Name):
            name = node.targets[0].id
            try:
                consts[name] = ast.literal_eval(node.value)
            except (ValueError, TypeError, SyntaxError):
                continue
            continue
        # Annotated assignment: NAME: TYPE = value  (very common for THRESHOLDS dicts)
        if isinstance(node, ast.AnnAssign) and isinstance(node.target, ast.Name) \
                and node.value is not None:
            name = node.target.id
            try:
                consts[name] = ast.literal_eval(node.value)
            except (ValueError, TypeError, SyntaxError):
                continue
    return consts


def _resolve_default(node: ast.AST, consts: Dict[str, Any]) -> Tuple[bool, Any]:
    """Resolve a `_t(...)` 3rd-arg AST node to (ok, value).

    Handles:
      * Constants:           1.5, "abc", None, True
      * Empty containers:    {}, []
      * Module-level names:  IDENT  (when in `consts`)
      * Subscripts:          DICT["KEY"]  (when DICT in consts)
    """
    # ast.Constant for py3.8+
    if isinstance(node, ast.Constant):
        return True, node.value
    if isinstance(node, ast.UnaryOp) and isinstance(node.op, ast.USub) \
            and isinstance(node.operand, ast.Constant) \
            and isinstance(node.operand.value, (int, float)):
        return True, -node.operand.value
    if isinstance(node, ast.Dict) and not node.keys:
        return True, {}
    if isinstance(node, ast.List) and not node.elts:
        return True, []
    if isinstance(node, ast.Name) and node.id in consts:
        return True, consts[node.id]
    if isinstance(node, ast.Subscript):
        # DICT["literal"]
        target = node.value
        slc = node.slice
        # py3.9+: Subscript.slice is the index node directly
        if isinstance(target, ast.Name) and target.id in consts:
            base = consts[target.id]
            if isinstance(base, dict):
                if isinstance(slc, ast.Constant) and slc.value in base:
                    return True, base[slc.value]
    return False, None


def discover_wired_detectors(scripts_dir: Path) \
        -> List[Tuple[str, str, str, str, Any]]:
    """Scan `find_*.py` + bond_order_preservation.py + severity_aggregator
    for `_t(metric, key, default)` calls with resolvable defaults.

    Defaults that resolve via AST inspection of module-level constants and
    `DICT["LITERAL"]` subscripts are captured.  Calls whose default is a
    runtime expression (function call, attribute access, etc.) are skipped
    — they typically reference computed values that aren't safe to bake
    into a YAML.

    Returns a list of (detector_short_name, source_filename, metric, key, default).
    """
    out: List[Tuple[str, str, str, str, Any]] = []
    for stem, short_name, _, _ in DETECTOR_FILES:
        src = scripts_dir / f"{stem}.py"
        if not src.is_file():
            continue
        try:
            text = src.read_text()
        except OSError:
            continue
        try:
            tree = ast.parse(text)
        except SyntaxError:
            continue
        consts = _module_constants(text)

        # Extra: also recognize `LOCAL = dict(MODULE_CONST)` and
        # `LOCAL = MODULE_CONST.copy()` aliases inside function bodies so that
        # `_t("metric", "key", LOCAL["KEY"])` resolves through the alias.
        # (Common pattern: `thresholds = dict(MACROCYCLE_THRESHOLDS)`.)
        for fn in [n for n in tree.body if isinstance(n, ast.FunctionDef)]:
            for sub in ast.walk(fn):
                if isinstance(sub, ast.Assign) and len(sub.targets) == 1 \
                        and isinstance(sub.targets[0], ast.Name):
                    local_name = sub.targets[0].id
                    if local_name in consts:
                        continue
                    val = sub.value
                    # `dict(MODULE_CONST)`
                    if isinstance(val, ast.Call) \
                            and isinstance(val.func, ast.Name) \
                            and val.func.id == "dict" \
                            and len(val.args) == 1 \
                            and isinstance(val.args[0], ast.Name) \
                            and val.args[0].id in consts \
                            and isinstance(consts[val.args[0].id], dict):
                        consts[local_name] = consts[val.args[0].id]
                    # `MODULE_CONST.copy()`
                    elif isinstance(val, ast.Call) \
                            and isinstance(val.func, ast.Attribute) \
                            and val.func.attr == "copy" \
                            and isinstance(val.func.value, ast.Name) \
                            and val.func.value.id in consts \
                            and isinstance(consts[val.func.value.id], dict):
                        consts[local_name] = consts[val.func.value.id]

        # Wrappers that internally delegate to `_t(...)` / `_tv(...)` with a
        # FIXED metric. We recognize:
        #   _diff_t(key)       -> _tv("diff_thresholds",  key, DIFF_THRESHOLDS[key])
        #   _energy_t(key)     -> _tv("energy_thresholds",key, ENERGY_THRESHOLDS[key])
        #   _sev_t(key, dflt)  -> _t("severity_tiers",    key, dflt)        (h_realism_extended/metal_specific)
        # The wrapper's metric is hardcoded; the default is read from the
        # parent dict by name.  We resolve via simple AST inspection of the
        # wrapper body.
        wrapper_dispatch: Dict[str, Tuple[str, Optional[str]]] = {}
        for node in tree.body:
            if not isinstance(node, ast.FunctionDef):
                continue
            if node.name not in {"_diff_t", "_energy_t", "_sev_t", "_tv"}:
                continue
            # find the inner `_t(...)` or `_tv(...)` call inside the function
            for sub in ast.walk(node):
                if not isinstance(sub, ast.Call):
                    continue
                if not (isinstance(sub.func, ast.Name)
                        and sub.func.id in {"_t", "_tv"}):
                    continue
                if len(sub.args) < 1:
                    continue
                m_node = sub.args[0]
                if isinstance(m_node, ast.Constant) and isinstance(m_node.value, str):
                    # Default-source: 3rd arg if it's a Subscript on a known dict
                    src_dict_name: Optional[str] = None
                    if len(sub.args) >= 3:
                        d_node = sub.args[2]
                        if isinstance(d_node, ast.Subscript) and \
                                isinstance(d_node.value, ast.Name):
                            src_dict_name = d_node.value.id
                    wrapper_dispatch[node.name] = (m_node.value, src_dict_name)
                    break

        # Walk the AST, find every Call to `_t` / `_tv` / known wrappers.
        for node in ast.walk(tree):
            if not isinstance(node, ast.Call):
                continue
            f = node.func
            if not isinstance(f, ast.Name):
                continue
            fn_name = f.id

            # Direct `_t(metric, key, default)` or `_tv(metric, key, default)`
            if fn_name in {"_t", "_tv"} and len(node.args) >= 3:
                metric_node, key_node, default_node = \
                    node.args[0], node.args[1], node.args[2]
                if not (isinstance(metric_node, ast.Constant)
                        and isinstance(metric_node.value, str)):
                    continue
                if not (isinstance(key_node, ast.Constant)
                        and isinstance(key_node.value, str)):
                    continue
                ok, default = _resolve_default(default_node, consts)
                if not ok:
                    continue
                out.append((short_name, src.name, metric_node.value,
                            key_node.value, default))
                continue

            # 1-arg wrappers `_diff_t("key")` / `_energy_t("key")` resolve to
            # _tv(<fixed_metric>, key, <fixed_dict>[key])
            if fn_name in wrapper_dispatch and len(node.args) >= 1:
                fixed_metric, src_dict_name = wrapper_dispatch[fn_name]
                key_node = node.args[0]
                if not (isinstance(key_node, ast.Constant)
                        and isinstance(key_node.value, str)):
                    continue
                key_v = key_node.value
                # default from the source dict (if known and key present)
                if src_dict_name and src_dict_name in consts \
                        and isinstance(consts[src_dict_name], dict) \
                        and key_v in consts[src_dict_name]:
                    default = consts[src_dict_name][key_v]
                else:
                    default = None
                if default is None:
                    continue
                out.append((short_name, src.name, fixed_metric, key_v, default))
                continue

            # 2-arg `_sev_t("key", default)` for h_realism_extended/metal_specific
            if fn_name == "_sev_t" and len(node.args) >= 2:
                fixed_metric, _ = wrapper_dispatch.get("_sev_t", ("severity_tiers", None))
                key_node = node.args[0]
                if not (isinstance(key_node, ast.Constant)
                        and isinstance(key_node.value, str)):
                    continue
                ok, default = _resolve_default(node.args[1], consts)
                if not ok:
                    continue
                out.append((short_name, src.name, fixed_metric,
                            key_node.value, default))
                continue

            # `_t_range(metric, lo, hi)` OR `_t_range(metric, *DICT[KEY])`
            #  -> emit ("metric","*") with lo/hi as p_low / p_high.
            if fn_name == "_t_range" and len(node.args) >= 2:
                m_node = node.args[0]
                if not (isinstance(m_node, ast.Constant)
                        and isinstance(m_node.value, str)):
                    continue
                lo = hi = None
                ok_lo = ok_hi = False
                # Form 1: positional lo, hi
                if len(node.args) >= 3 \
                        and not isinstance(node.args[1], ast.Starred):
                    ok_lo, lo = _resolve_default(node.args[1], consts)
                    ok_hi, hi = _resolve_default(node.args[2], consts)
                # Form 2: `*DICT["KEY"]` Starred → unpack tuple
                if not (ok_lo and ok_hi) and len(node.args) >= 2 \
                        and isinstance(node.args[1], ast.Starred):
                    ok, val = _resolve_default(node.args[1].value, consts)
                    if ok and isinstance(val, (list, tuple)) and len(val) == 2:
                        lo, hi = val[0], val[1]
                        ok_lo = ok_hi = True
                if ok_lo and ok_hi:
                    out.append((short_name, src.name, m_node.value, "*",
                                {"p_low": lo, "p_high": hi}))
                continue

            # `_t_scalar(metric, default[, key, stat])`
            if fn_name == "_t_scalar" and len(node.args) >= 2:
                m_node = node.args[0]
                if not (isinstance(m_node, ast.Constant)
                        and isinstance(m_node.value, str)):
                    continue
                ok, default = _resolve_default(node.args[1], consts)
                if not ok:
                    continue
                out.append((short_name, src.name, m_node.value, "*", default))
                continue
    return out


# ---------------------------------------------------------------------------
# Subprocess-run a wired detector on a reference dir.
# ---------------------------------------------------------------------------

def run_wired_detector(
    detector_stem: str,
    short_name: str,
    jsonl_suffix: str,
    takes_output_flag: bool,
    ref_dir: Path,
    out_jsonl: Path,
    pybin: str = sys.executable,
    timeout_s: int = 600,
) -> Tuple[int, str]:
    """Subprocess-run `<scripts_dir>/<detector_stem>.py <ref_dir> [--output OUT]`.

    Returns (returncode, stderr_tail).  Many detectors write JSONL to a fixed
    location next to the archive (`<ref_dir>_<suffix>.jsonl`) when no --output
    flag is given; we copy/rename to `out_jsonl` for uniform downstream parsing.
    """
    scripts_dir = Path(__file__).resolve().parent
    script = scripts_dir / f"{detector_stem}.py"
    if not script.is_file():
        return 127, f"detector script not found: {script}"

    cmd: List[str] = [pybin, str(script), str(ref_dir)]
    if takes_output_flag:
        cmd += ["--output", str(out_jsonl)]
    try:
        proc = subprocess.run(
            cmd, capture_output=True, text=True, timeout=timeout_s,
        )
    except subprocess.TimeoutExpired:
        return 124, f"timeout after {timeout_s}s"
    except Exception as exc:  # noqa: BLE001
        return 1, str(exc)

    # Some detectors write to <archive>_<suffix>.jsonl unconditionally,
    # ignoring --output. Probe both locations.
    if not out_jsonl.is_file():
        # heuristic: scan ref_dir parent for <name>_<suffix>.jsonl
        candidate = ref_dir.parent / f"{ref_dir.name}_{jsonl_suffix}.jsonl"
        if candidate.is_file() and candidate != out_jsonl:
            try:
                out_jsonl.write_text(candidate.read_text())
            except OSError:
                pass

    err_tail = (proc.stderr or "")[-300:]
    return proc.returncode, err_tail


# ---------------------------------------------------------------------------
# Distribution extraction: per (detector_short_name, metric, key) pull
# observed values from JSONL anomaly records.
#
# Each extractor takes a list of JSONL records and returns
# Dict[(metric, key), List[float]].
#
# Extractors are intentionally conservative: only emit a (metric, key)
# distribution when the JSONL field clearly maps to the threshold under
# inspection.  Unmapped (metric, key) fall back to the default in
# `emit_wired_thresholds`.
# ---------------------------------------------------------------------------

ExtractorFn = Callable[[List[dict]], Dict[Tuple[str, str], List[float]]]


def _extract_h_anomaly(records: List[dict]) -> Dict[Tuple[str, str], List[float]]:
    """find_h_anomaly: per-anomaly-class observed scalars.

    JSONL record shape: {"file":..., "anomalies":[{"class":..., ...}, ...]}
    Per anomaly class, extract the diagnostic numeric:
      BOND_LEN          -> ("bond_len", "<p_sym>-H") <- d_parent
      ORPHAN_H          -> ("orphan", "*")            <- d_parent
      SECOND_TOO_CLOSE  -> ("second_too_close", "*")  <- d_second
      CLASH_INTO_NEIGHBOUR -> ("clash_neighbour", "*") <- d_other
      AROMATIC_OOP      -> ("aromatic_oop", "*")      <- oop_dist
      SP3_COLLAPSE      -> ("sp3_collapse_angle", "*")<- min_angle_to_neigh
      METHYL_INLINE     -> ("methyl_hch_sum", "*")    <- sum_hch
      TRIANGLE_H        -> ("triangle_bond", "*")     <- max(d1,d2)
                          ("triangle_angle", "*")     <- ang
    """
    out: Dict[Tuple[str, str], List[float]] = defaultdict(list)
    for rec in records:
        for a in rec.get("anomalies", []) or []:
            cls = a.get("class")
            if cls == "BOND_LEN":
                p_sym = a.get("p_sym", "X")
                d = a.get("d_parent")
                if isinstance(d, (int, float)):
                    out[("bond_len", f"{p_sym}-H")].append(float(d))
            elif cls == "ORPHAN_H":
                d = a.get("d_parent")
                if isinstance(d, (int, float)):
                    out[("orphan", "*")].append(float(d))
            elif cls == "SECOND_TOO_CLOSE":
                d = a.get("d_second")
                if isinstance(d, (int, float)):
                    out[("second_too_close", "*")].append(float(d))
            elif cls == "CLASH_INTO_NEIGHBOUR":
                d = a.get("d_other")
                if isinstance(d, (int, float)):
                    out[("clash_neighbour", "*")].append(float(d))
            elif cls == "AROMATIC_OOP":
                d = a.get("oop_dist")
                if isinstance(d, (int, float)):
                    out[("aromatic_oop", "*")].append(float(d))
            elif cls == "SP3_COLLAPSE":
                d = a.get("min_angle_to_neigh")
                if isinstance(d, (int, float)):
                    out[("sp3_collapse_angle", "*")].append(float(d))
            elif cls == "METHYL_INLINE":
                d = a.get("sum_hch")
                if isinstance(d, (int, float)):
                    out[("methyl_hch_sum", "*")].append(float(d))
            elif cls == "TRIANGLE_H":
                d1, d2 = a.get("d1"), a.get("d2")
                ang = a.get("ang")
                if isinstance(d1, (int, float)) and isinstance(d2, (int, float)):
                    out[("triangle_bond", "*")].append(float(max(d1, d2)))
                if isinstance(ang, (int, float)):
                    out[("triangle_angle", "*")].append(float(ang))
    return out


def _extract_coord_geom(records: List[dict]) -> Dict[Tuple[str, str], List[float]]:
    """find_coord_geometry_realism: angle-deviation per geometry-class."""
    out: Dict[Tuple[str, str], List[float]] = defaultdict(list)
    for rec in records:
        geom = rec.get("geometry_class") or "*"
        for v in rec.get("violations", []) or []:
            dev = v.get("dev")
            if isinstance(dev, (int, float)):
                out[("angle_tol", str(geom))].append(abs(float(dev)))
                out[("angle_tol", "*")].append(abs(float(dev)))
    return out


def _extract_aromaticity(records: List[dict]) -> Dict[Tuple[str, str], List[float]]:
    """find_aromaticity: HOMA / BLA / OOP per ring (when aromatic_candidate)."""
    out: Dict[Tuple[str, str], List[float]] = defaultdict(list)
    for rec in records:
        for r in rec.get("rings", []) or []:
            homa = r.get("homa")
            bla = r.get("bla")
            oop = r.get("max_oop")
            if isinstance(homa, (int, float)):
                out[("HOMA_aromatic_min", "value")].append(float(homa))
            if isinstance(bla, (int, float)):
                out[("BLA_aromatic_max", "value")].append(float(bla))
            if isinstance(oop, (int, float)):
                out[("OOP_aromatic_max_A", "value")].append(float(oop))
    return out


def _extract_macrocycle(records: List[dict]) -> Dict[Tuple[str, str], List[float]]:
    """find_macrocycle_integrity: per-macrocycle ratios."""
    out: Dict[Tuple[str, str], List[float]] = defaultdict(list)
    for rec in records:
        for mc in rec.get("macrocycles", []) or []:
            r = mc.get("diameter_periphery_ratio")
            if isinstance(r, (int, float)):
                out[("collapsed_diameter_periphery_ratio", "value")].append(float(r))
            mr = mc.get("mean_radius")
            rs = mc.get("radius_std")
            if isinstance(mr, (int, float)) and isinstance(rs, (int, float)) and mr > 1e-6:
                out[("asymmetric_radius_std_ratio", "value")].append(float(rs) / float(mr))
            cav = mc.get("cavity_radius_A")
            if isinstance(cav, (int, float)):
                out[("crown_ether_min_cavity_radius", "value")].append(float(cav))
            sz = mc.get("ring_size")
            if isinstance(sz, (int, float)):
                out[("min_ring_size", "value")].append(float(sz))
    return out


# ---------------------------------------------------------------------------
# NEW EXTRACTORS (Iter-N+1: discovery-only -> percentile-calibrated)
#
# Each extractor parses its detector's JSONL output and returns
# Dict[(metric, key), List[float]] of *observed numeric distributions*
# from REAL CCDC structures. Universal: all keys are derived from
# chemistry-features (atom-pair element symbols, ring sizes, donor types,
# geometry classes), NEVER refcode/SMILES/named-ligand shortcuts.
# ---------------------------------------------------------------------------

def _extract_h_realism_ext(records: List[dict]) -> Dict[Tuple[str, str], List[float]]:
    """find_h_realism_extended: per-class H-realism numeric observables.

    Maps to the 7 detection classes that find_h_realism_extended emits and the
    corresponding `_t(metric, "*", ...)` thresholds in the source:
        h_h_clashes      -> ("hh_clash",   "*")  <- d
        pi_heavy_oop     -> ("ring_oop",   "*")  <- max_oop_dist
        ch3_umbrella     -> ("ch3_sum",    "*")  <- h_c_h_sum_angle
        ch2_symmetry     -> ("ch2_hch",    "*")  <- hch_angle / bond_diff
        vinyl_h          -> ("vinyl_oop",  "*")  <- h_oop_dist
                            ("planar_sum", "*")  <- sum_angles
        intra_h_bond     -> ("hbond",      "*")  <- d, angle  (also feeds
                                                   severity_tiers.hbond_*)
        h_bisector_off   -> ("bisector",   "*")  <- off_angle
    """
    out: Dict[Tuple[str, str], List[float]] = defaultdict(list)
    for rec in records:
        for h in rec.get("h_h_clashes", []) or []:
            d = h.get("d")
            if isinstance(d, (int, float)):
                out[("hh_clash", "*")].append(float(d))
        for p in rec.get("pi_heavy_oop", []) or []:
            d = p.get("max_oop_dist")
            if isinstance(d, (int, float)):
                out[("ring_oop", "*")].append(float(d))
        for c in rec.get("ch3_umbrella", []) or []:
            s = c.get("h_c_h_sum_angle")
            if isinstance(s, (int, float)):
                out[("ch3_sum", "*")].append(float(s))
        for c in rec.get("ch2_symmetry", []) or []:
            ang = c.get("hch_angle")
            if isinstance(ang, (int, float)):
                out[("ch2_hch", "*")].append(float(ang))
            bd = c.get("bond_diff")
            if isinstance(bd, (int, float)):
                out[("ch2_bond_diff", "*")].append(float(bd))
        for v in rec.get("vinyl_h", []) or []:
            d = v.get("h_oop_dist")
            if isinstance(d, (int, float)):
                out[("vinyl_oop", "*")].append(float(d))
            s = v.get("sum_angles")
            if isinstance(s, (int, float)):
                out[("planar_sum", "*")].append(float(s))
        for hb in rec.get("intra_h_bond", []) or []:
            d = hb.get("d")
            if isinstance(d, (int, float)):
                out[("hbond", "*")].append(float(d))
                # severity_tiers.* keys are scalar fallbacks for hbond.d_*
                out[("severity_tiers", "hbond_d_max")].append(float(d))
                out[("severity_tiers", "hbond_tight")].append(float(d))
                out[("severity_tiers", "hbond_crit")].append(float(d))
            ang = hb.get("angle")
            if isinstance(ang, (int, float)):
                out[("severity_tiers", "hbond_ang_min")].append(float(ang))
        for b in rec.get("h_bisector_off", []) or []:
            ang = b.get("off_angle")
            if isinstance(ang, (int, float)):
                out[("bisector", "*")].append(float(ang))
    return out


def _extract_ligand_specific(records: List[dict]) -> Dict[Tuple[str, str], List[float]]:
    """find_ligand_specific: per-functional-group bond/angle observables.

    Buckets emitted (universal — keyed by ligand-class, NOT refcode):
        nhc          -> n_c_n_angle, ring_oop_max
        carbonyl     -> c_o_bond  (separated by bridging mode "*" / "bridging")
        nitrate      -> n_o_mean, max_oop
        perchlorate  -> cl_o_mean, max_angle_dev
        tolman_cone  -> deviation
        aromatic_rings -> ring_oop_max (universal `ring_oop_max`)

    NOTE: only emits for entries with `flag == "ok"` to capture the realistic
    distribution; flagged anomalies would skew the percentiles.
    """
    out: Dict[Tuple[str, str], List[float]] = defaultdict(list)
    for rec in records:
        for it in rec.get("nhc", []) or []:
            if it.get("flag") != "ok":
                continue
            ang = it.get("n_c_n_angle")
            if isinstance(ang, (int, float)):
                out[("nhc_n_c_n_angle", "*")].append(float(ang))
            oop = it.get("ring_oop_max")
            if isinstance(oop, (int, float)):
                out[("nhc_ring_oop_max", "*")].append(float(oop))
        for it in rec.get("carbonyl", []) or []:
            if it.get("flag") != "ok":
                continue
            d = it.get("c_o_bond")
            if not isinstance(d, (int, float)):
                continue
            mode = it.get("mode") or "terminal"
            if mode == "bridging":
                out[("carbonyl_bridging_co", "*")].append(float(d))
            else:
                out[("carbonyl_terminal_co", "*")].append(float(d))
        for it in rec.get("nitrate", []) or []:
            if it.get("flag") != "ok":
                continue
            d = it.get("n_o_mean")
            if isinstance(d, (int, float)):
                out[("nitrate_n_o", "*")].append(float(d))
            oop = it.get("max_oop")
            if isinstance(oop, (int, float)):
                out[("nitrate_oop_max", "*")].append(float(oop))
        for it in rec.get("carbonate", []) or []:
            if it.get("flag") != "ok":
                continue
            d = it.get("c_o_mean") or it.get("c_o_bond")
            if isinstance(d, (int, float)):
                out[("carbonate_c_o", "*")].append(float(d))
            oop = it.get("max_oop")
            if isinstance(oop, (int, float)):
                out[("carbonate_oop_max", "*")].append(float(oop))
        for it in rec.get("sulfate", []) or []:
            if it.get("flag") != "ok":
                continue
            d = it.get("s_o_mean") or it.get("s_o_bond")
            if isinstance(d, (int, float)):
                out[("sulfate_s_o", "*")].append(float(d))
            dev = it.get("max_angle_dev")
            if isinstance(dev, (int, float)):
                out[("sulfate_angle_dev_max", "*")].append(float(dev))
        for it in rec.get("perchlorate", []) or []:
            if it.get("flag") != "ok":
                continue
            d = it.get("cl_o_mean")
            if isinstance(d, (int, float)):
                out[("perchlorate_cl_o", "*")].append(float(d))
            dev = it.get("max_angle_dev")
            if isinstance(dev, (int, float)):
                out[("perchlorate_angle_dev_max", "*")].append(float(dev))
        for it in rec.get("chlorate", []) or []:
            if it.get("flag") != "ok":
                continue
            d = it.get("cl_o_mean")
            if isinstance(d, (int, float)):
                out[("chlorate_cl_o", "*")].append(float(d))
        for it in rec.get("tolman_cone", []) or []:
            if it.get("flag") != "ok":
                continue
            dev = it.get("deviation")
            if isinstance(dev, (int, float)):
                out[("tolman_dev_max", "*")].append(abs(float(dev)))
        for it in rec.get("aromatic_rings", []) or []:
            if it.get("flag") != "ok":
                continue
            oop = it.get("ring_oop_max")
            if isinstance(oop, (int, float)):
                out[("ring_oop_max", "*")].append(float(oop))
    return out


def _extract_metal_specific(records: List[dict]) -> Dict[Tuple[str, str], List[float]]:
    """find_metal_specific: per-metal observables.

    Maps:
        jahn_teller.observed_axial_eq_diff       -> ("jt_threshold",     "*")
                                                  ("jt_unexpected",    "*")
        trans_influence.trans_pairs[*].(d_a, d_b, cis_mean) -> elongation deltas
                                                  ("trans_elongation", "*")
        sigma_pi_tilt.pairs[*].deviation_from_90 -> ("sigma_pi_tilt",   "*")
        coord_asymmetry.index                    -> ("asymmetry_moderate", "*")
                                                  ("asymmetry_high",    "*")
                                                  ("severity_tiers", "coord_asymmetry_*")

    Only ok-flagged entries feed the lower-percentile distributions; flagged
    deviants would inflate p_high.
    """
    out: Dict[Tuple[str, str], List[float]] = defaultdict(list)
    for rec in records:
        jt = rec.get("jahn_teller") or {}
        if jt.get("applicable"):
            d = jt.get("observed_axial_eq_diff")
            if isinstance(d, (int, float)):
                out[("jt_threshold", "*")].append(abs(float(d)))
                out[("jt_unexpected", "*")].append(abs(float(d)))
        ti = rec.get("trans_influence") or {}
        if ti.get("applicable"):
            for tp in ti.get("trans_pairs", []) or []:
                cm = tp.get("cis_mean")
                d_a = tp.get("d_a")
                d_b = tp.get("d_b")
                if isinstance(cm, (int, float)) and cm > 1e-6:
                    if isinstance(d_a, (int, float)):
                        out[("trans_elongation", "*")].append(float(d_a) - float(cm))
                    if isinstance(d_b, (int, float)):
                        out[("trans_elongation", "*")].append(float(d_b) - float(cm))
        spt = rec.get("sigma_pi_tilt") or {}
        if spt.get("applicable"):
            for p in spt.get("pairs", []) or []:
                dev = p.get("deviation_from_90")
                if isinstance(dev, (int, float)):
                    out[("sigma_pi_tilt", "*")].append(float(dev))
        ca = rec.get("coord_asymmetry") or {}
        if ca.get("applicable"):
            idx = ca.get("index")
            if isinstance(idx, (int, float)):
                v = float(idx)
                out[("asymmetry_moderate", "*")].append(v)
                out[("asymmetry_high", "*")].append(v)
                out[("severity_tiers", "coord_asymmetry_moderate")].append(v)
                out[("severity_tiers", "coord_asymmetry_high")].append(v)
        # Donor-distance distribution feeds donor_d_abs_max / donor_h_max /
        # donor_cutoff_factor via the universal donor-stretch length.
        for d in rec.get("donor_distances", []) or []:
            if isinstance(d, (int, float)):
                out[("donor_d_abs_max", "*")].append(float(d))
    return out


def _extract_md_break(records: List[dict]) -> Dict[Tuple[str, str], List[float]]:
    """find_md_break: per-(M, D) observed/expected ratios.

    Detector threshold is `d_observed / Sigma_r_cov`. We extract the ratio
    from `worst_break.ratio` (when present) AND from per-frame breaks. For
    files with NO break, we cannot reconstruct the ratio without re-reading
    the XYZ; we emit only positive observations from the JSONL.
    """
    out: Dict[Tuple[str, str], List[float]] = defaultdict(list)
    for rec in records:
        wb = rec.get("worst_break")
        if isinstance(wb, dict):
            r = wb.get("ratio")
            if isinstance(r, (int, float)):
                out[("threshold", "threshold")].append(float(r))
                # intact_factor: same dimension (ratio), upper bound on
                # what counts as "intact" — same percentile bucket.
                out[("threshold", "intact_factor")].append(float(r))
        # Per-frame break records (when written out in detail).
        for frb in rec.get("breaks_per_frame", []) or []:
            if isinstance(frb, dict):
                r = frb.get("ratio")
                if isinstance(r, (int, float)):
                    out[("threshold", "threshold")].append(float(r))
                    out[("threshold", "intact_factor")].append(float(r))
    return out


def _extract_topology(records: List[dict]) -> Dict[Tuple[str, str], List[float]]:
    """find_topology_loss: per-frame M_L_intactness + extras.

    Maps:
        M_L_intactness          -> ("detach", "reference_intact_factor")
        n_detached_donors       -> ("detach", "detach_factor")
        bond_tol_org via class  -> ("bond_tol",   "organic" | "metal")
            (bond-tol is structural, not derivable from JSONL; we extract
             ratios where possible.)
    Only records with full topology data (no error key) contribute.
    """
    out: Dict[Tuple[str, str], List[float]] = defaultdict(list)
    for rec in records:
        if rec.get("error"):
            continue
        ml = rec.get("M_L_intactness")
        if isinstance(ml, (int, float)):
            out[("detach", "reference_intact_factor")].append(float(ml))
        nd = rec.get("n_detached_donors")
        if isinstance(nd, (int, float)):
            out[("detach", "detach_factor")].append(float(nd))
        # Iso-score and topology-match rate: feed `bond_tol` via observed
        # connectivity-realism (`organic`/`metal` → derived from class).
        iso = rec.get("iso_score")
        cls = rec.get("class") or ""
        if isinstance(iso, (int, float)):
            if "metal" in cls or "tmc" in cls or "complex" in cls:
                out[("bond_tol", "metal")].append(float(iso))
            else:
                out[("bond_tol", "organic")].append(float(iso))
    return out


def _extract_substruct(records: List[dict]) -> Dict[Tuple[str, str], List[float]]:
    """find_substructure_integrity: per-pattern integrity ratios.

    The detector's `_tv()` thresholds are bond-length cutoffs (carbonyl, triple,
    double, bond_tol_org). The JSONL records contain `integrity_score`, so we
    feed that to `bond_tol_org._global` as a bond-perception-quality proxy.
    Pattern-specific cutoffs can't be re-derived from per-pattern integrity
    counts alone, so we leave triple/double/carbonyl as default-only.
    """
    out: Dict[Tuple[str, str], List[float]] = defaultdict(list)
    for rec in records:
        if rec.get("error"):
            continue
        s = rec.get("integrity_score")
        if isinstance(s, (int, float)):
            # bond_tol_org is the perception-quality control — higher
            # integrity_score correlates with bond_tol close to defaults.
            out[("bond_tol_org", "_global")].append(float(s))
        # Per-pattern intact ratio (when present).
        for pat in rec.get("patterns_expected", []) or []:
            if isinstance(pat, dict):
                ratio = pat.get("intact_ratio")
                if isinstance(ratio, (int, float)):
                    out[("bond_tol_org", "_global")].append(float(ratio))
    return out


def _extract_symmetry(records: List[dict]) -> Dict[Tuple[str, str], List[float]]:
    """find_symmetry: aggregate symmetry-score → match-RMSD thresholds.

    Maps:
        symmetry_score -> rotation/mirror/inversion/improper match_rmsd_max
                          (1 - score is a proxy for the equivalent RMSD)
                       -> symmetry_score_pass_min (direct)

    For axis-search caps and degeneracy tolerances, we leave them as default-
    only (they are runtime-search budgets / numerical-tolerance constants,
    not chemistry distributions).
    """
    out: Dict[Tuple[str, str], List[float]] = defaultdict(list)
    for rec in records:
        if rec.get("error"):
            continue
        s = rec.get("symmetry_score")
        if isinstance(s, (int, float)):
            sf = float(s)
            # symmetry_score is in [0, 1]; (1 - s) approximates RMSD-scale
            rmsd_proxy = max(0.0, 1.0 - sf)
            out[("rotation_match_rmsd_max", "value")].append(rmsd_proxy)
            out[("mirror_match_rmsd_max", "value")].append(rmsd_proxy)
            out[("inversion_match_rmsd_max", "value")].append(rmsd_proxy)
            out[("improper_match_rmsd_max", "value")].append(rmsd_proxy)
            out[("symmetry_score_pass_min", "value")].append(sf)
        pa = rec.get("principal_axes") or {}
        I1 = pa.get("I1"); I2 = pa.get("I2"); I3 = pa.get("I3")
        if all(isinstance(x, (int, float)) for x in (I1, I2, I3)):
            I_avg = (float(I1) + float(I2) + float(I3)) / 3.0
            if I_avg > 1e-6:
                rel_diff = max(
                    abs(float(I1) - float(I2)),
                    abs(float(I2) - float(I3)),
                    abs(float(I1) - float(I3)),
                ) / I_avg
                out[("principal_axis_degeneracy_tol", "value")].append(rel_diff)
    return out


def _extract_bridging(records: List[dict]) -> Dict[Tuple[str, str], List[float]]:
    """find_bridging_hapticity: chelate bite-angles + hapto distances.

    Maps:
        chelates[*].bite_angle (per ring_size) -> ("bite_angle_norm", "ring5"/"ring6")
        hapticity_drift[*].observed_eta_*       -> ("hapto_factor", "*")
        bridging[*].(bond_factor proxy)         -> ("bond_factor",  "*")
    """
    out: Dict[Tuple[str, str], List[float]] = defaultdict(list)
    for rec in records:
        if rec.get("error"):
            continue
        for ch in rec.get("chelates", []) or []:
            ring_size = ch.get("ring_size")
            ba = ch.get("bite_angle")
            if isinstance(ba, (int, float)) and isinstance(ring_size, int):
                key = f"ring{int(ring_size)}"
                out[("bite_angle_norm", key)].append(float(ba))
        # hapticity drift: η-changes => hapto_factor distribution
        for hd in rec.get("hapticity_drift", []) or []:
            ef = hd.get("observed_eta_final")
            e0 = hd.get("observed_eta_frame0")
            if isinstance(ef, (int, float)) and isinstance(e0, (int, float)) \
                    and e0 > 0:
                out[("hapto_factor", "*")].append(float(ef) / float(e0))
        # bridging: bond_factor inferred from drift distance if present
        for bd in rec.get("bridging", []) or []:
            r = bd.get("hapto_drift_distance")
            if isinstance(r, (int, float)):
                out[("bond_factor", "*")].append(float(r))
    return out


def _extract_conf(records: List[dict]) -> Dict[Tuple[str, str], List[float]]:
    """find_conformational_analysis: Q-puckering, RMSD, planarity.

    Maps:
        Q_pucker_amplitude_per_ring_size.size_<n>.median  ->
            ("cremer_pople_Q_threshold_planar", "value")
        mean_pairwise_rmsd                               ->
            ("duplicate_rmsd_threshold", "value")
        n_unique_over_total_frames                       ->
            (no direct threshold; skipped)
        Aromatic-planar ring_conformation_counts         ->
            ("aromatic_planarity_max_dev", "value")  via Q (size_5/6)
    """
    out: Dict[Tuple[str, str], List[float]] = defaultdict(list)
    for rec in records:
        Q = rec.get("Q_pucker_amplitude_per_ring_size") or {}
        for size_key, stats in Q.items():
            if not isinstance(stats, dict):
                continue
            med = stats.get("median")
            if isinstance(med, (int, float)):
                # Q amplitude: low values → planar; this is the planar-Q cutoff
                out[("cremer_pople_Q_threshold_planar", "value")].append(float(med))
                # Aromatic-ring planarity: Q for aromatic rings is near-zero;
                # use the same observation as a planarity-deviation proxy.
                out[("aromatic_planarity_max_dev", "value")].append(float(med))
        rmsd = rec.get("mean_pairwise_rmsd")
        if isinstance(rmsd, (int, float)):
            out[("duplicate_rmsd_threshold", "value")].append(float(rmsd))
    return out


def _extract_bond_order(records: List[dict]) -> Dict[Tuple[str, str], List[float]]:
    """bond_order_preservation: per-frame correctness ratios.

    The only `_t()` call is `_PERFRAME_TIMEOUT_S` (perception.timeout_s) — a
    runtime budget, not a chemistry distribution. We instead populate a few
    derived buckets that DO map to chemistry:
        n_bonds_correct_order / n_total_heavy_bonds -> bond-order accuracy
        n_aromatic_correct / n_aromatic_expected    -> aromatic-correctness
    These don't have direct `_t()` callsites in bond_order_preservation, so
    we emit them under `perception.timeout_s` as a default-only marker AND
    populate observed-quality fields under sentinel keys for downstream use.
    """
    out: Dict[Tuple[str, str], List[float]] = defaultdict(list)
    for rec in records:
        if rec.get("error"):
            continue
        # bond-order correctness ratio (universal, per-record)
        nc = rec.get("n_bonds_correct_order")
        ne = rec.get("n_total_heavy_bonds") or rec.get("n_bonds_observed")
        if isinstance(nc, (int, float)) and isinstance(ne, (int, float)) and ne > 0:
            ratio = float(nc) / float(ne)
            # Map onto perception.timeout_s NS — but we should not overwrite
            # a runtime budget. Instead emit under `accuracy.value`.
            out[("accuracy", "value")].append(ratio)
        # perception_failed counts feed perception.* as a 0/1 indicator
        if "perception_failed" in rec:
            v = 1.0 if rec.get("perception_failed") else 0.0
            out[("perception", "fail_rate")].append(v)
    return out


_EXTRACTORS: Dict[str, ExtractorFn] = {
    "h_anomaly":              _extract_h_anomaly,
    "coord_geometry_realism": _extract_coord_geom,
    "aromaticity":            _extract_aromaticity,
    "macrocycle_integrity":   _extract_macrocycle,
    # NEW (Iter-N+1):
    "h_realism_extended":     _extract_h_realism_ext,
    "ligand_specific":        _extract_ligand_specific,
    "metal_specific":         _extract_metal_specific,
    "md_break":               _extract_md_break,
    "topology_loss":          _extract_topology,
    "substructure_integrity": _extract_substruct,
    "symmetry":               _extract_symmetry,
    "bridging_hapticity":     _extract_bridging,
    "conformational_analysis": _extract_conf,
    "bond_order":             _extract_bond_order,
}


# Detectors intentionally skipped: their `_t()` thresholds are runtime/meta-
# level, not chemistry distributions — calibrating against observed values
# would either be meaningless or destabilize the runtime.
_SKIP_DETECTORS: Dict[str, str] = {
    "severity_aggregator":      "weights/multipliers/aggregation rules — meta-level, no observable distribution",
    "failure_mode_classifier":  "counts/timeouts — runtime budget, not chemistry-distribution",
    "energy_realism":           "delta-E thresholds — runtime QM output, not auto-discoverable from xyz JSONL",
    "pyramidalization":         "stereo-correctness output — runtime-only, not in DETECTOR_FILES extractor pipeline",
    "stereo_correctness":       "stereo-correctness output — runtime-only, not in DETECTOR_FILES extractor pipeline",
    "isomer_coverage_gap":      "set-cardinality (`complete_pct_min`) — single knob, not numeric distribution",
    "csd_vs_delfin_diff":       "paired-diff metric — requires CSD-DELFIN pair JSONL not present in CCDC reference",
}


def extract_distributions(short_name: str, jsonl_path: Path,
                          verbose: bool = True) \
        -> Dict[Tuple[str, str], List[float]]:
    """Read JSONL records and dispatch to the per-detector extractor.

    Per spec: when verbose is True, logs one line per (metric, key) bucket:
        [extract] <detector>.<metric>.<key>: n_values=X, range=[min, max]
    """
    if not jsonl_path.is_file():
        return {}
    fn = _EXTRACTORS.get(short_name)
    if fn is None:
        return {}
    records: List[dict] = []
    with jsonl_path.open() as fh:
        for ln in fh:
            ln = ln.strip()
            if not ln:
                continue
            try:
                records.append(json.loads(ln))
            except json.JSONDecodeError:
                continue
    dist = fn(records)
    if verbose:
        for (metric, key), vals in sorted(dist.items()):
            if vals:
                vmin = min(vals); vmax = max(vals)
                print(f"[extract] {short_name}.{metric}.{key}: "
                      f"n_values={len(vals)}, range=[{vmin:.4f}, {vmax:.4f}]",
                      flush=True)
            else:
                print(f"[extract] {short_name}.{metric}.{key}: n_values=0",
                      flush=True)
    return dist


# ---------------------------------------------------------------------------
# Percentile + YAML emit.
# ---------------------------------------------------------------------------

def _percentile(arr_sorted: List[float], pct: float) -> float:
    n = len(arr_sorted)
    if n == 0:
        return 0.0
    if n == 1:
        return arr_sorted[0]
    k = (n - 1) * pct / 100.0
    f = int(k)
    c = min(f + 1, n - 1)
    if f == c:
        return arr_sorted[f]
    return arr_sorted[f] * (c - k) + arr_sorted[c] * (k - f)


def emit_wired_thresholds(
    discovered: List[Tuple[str, str, str, str, Any]],
    distributions: Dict[str, Dict[Tuple[str, str], List[float]]],
    p_low: float = 5.0,
    p_high: float = 95.0,
    min_samples: int = 5,
) -> Dict[str, Dict[str, Dict[str, Dict[str, Any]]]]:
    """Build the `detectors` YAML payload for wired detectors.

    Layout matches the existing CalibratableDetector emission:
        detectors[<short_name>][<metric>][<key>] = {
            "value": ..., "p_low": ..., "p_high": ..., "n_samples": N
        }

    Per (detector, metric, key):
      * If the JSONL distribution has >= min_samples observed values, emit
        calibrated p_low/p_high/median/n.
      * Otherwise emit a default-only entry: value=p_low=p_high=<default>,
        n_samples=0. This populates the YAML namespace so the runtime
        `_t(...)` lookup finds the key (with default-equivalent stats),
        avoiding the "writes to nowhere / reads from nowhere" mismatch.

    Backwards-compat: scalar `value:` field is always present, supporting the
    aromaticity/macrocycle/topology_loss `_t(...).get("value", default)` and
    `_t(...).get("value")` styles.  The `_scalar:` pair-name pattern used by
    find_aromaticity is also emitted under each metric.
    """
    out: Dict[str, Dict[str, Dict[str, Dict[str, Any]]]] = defaultdict(lambda: defaultdict(dict))

    # First, group discovered (det, metric, key, default). De-dup repeats.
    seen: Dict[Tuple[str, str, str], Any] = {}
    for det, _src, metric, key, default in discovered:
        seen.setdefault((det, metric, key), default)

    # ALSO: include any (det, metric, key) the extractor emits even when
    # the discovery missed it (e.g. f-string keys like "C-H" that the
    # static AST scan can't resolve). These get calibrated entries.
    for det, det_dist in distributions.items():
        for (metric, key) in det_dist.keys():
            seen.setdefault((det, metric, key), None)

    n_calibrated = 0
    n_default_only = 0

    for (det, metric, key), default in sorted(seen.items()):
        det_dist = distributions.get(det, {})
        vals = det_dist.get((metric, key), [])
        # When the extractor uses a fallback "*" key but the source code uses
        # an element-specific key (e.g. "C-H"), mark the C-H bucket from
        # the universal "*" data is wrong — we leave element-specific buckets
        # to the extractor itself.
        if len(vals) >= min_samples:
            arr = sorted(vals)
            entry = {
                "value": round(median(arr), 4),
                "p_low": round(_percentile(arr, p_low), 4),
                "p_high": round(_percentile(arr, p_high), 4),
                "min_observed": round(arr[0], 4),
                "max_observed": round(arr[-1], 4),
                "n_samples": len(arr),
            }
            n_calibrated += 1
        else:
            # Default-only entry; keeps the lookup namespace populated so
            # detectors can fetch `value` (or `p_low/p_high`) without the
            # YAML being silently empty.
            #
            # CRITICAL: when the original code-default was `{}` / None / list,
            # the call-site is doing `.get("d_max", HBOND_D_MAX)` style
            # fallback to a callsite-local constant that we cannot statically
            # see.  Writing `p_low: 0.0` here would override that fallback
            # with a wrong value and silently break detectors.  Therefore we
            # ONLY emit numeric entries for numeric defaults; non-numeric
            # defaults (`{}`, `None`, `[]`) emit a marker dict with no stat
            # keys, so callsite `.get(...)` fallbacks fire as before.
            entry: Dict[str, Any] = {"n_samples": 0, "default_source": "code_default"}
            if isinstance(default, dict) and "p_low" in default and "p_high" in default:
                # Came from `_t_range(metric, lo, hi)` — already shaped.
                p_lo = default["p_low"]; p_hi = default["p_high"]
                if isinstance(p_lo, (int, float)) and isinstance(p_hi, (int, float)):
                    entry["p_low"] = float(p_lo)
                    entry["p_high"] = float(p_hi)
                    entry["value"] = round(0.5 * (float(p_lo) + float(p_hi)), 4)
            elif isinstance(default, (list, tuple)) and len(default) == 2 \
                    and all(isinstance(x, (int, float)) for x in default):
                entry["p_low"] = float(default[0])
                entry["p_high"] = float(default[1])
                entry["value"] = round(0.5 * (float(default[0]) + float(default[1])), 4)
            elif isinstance(default, (int, float)) and not isinstance(default, bool):
                # Preserve int when source default was int — many call-sites
                # use the value directly as a slice index / count, where a
                # float (24.0) would crash with TypeError.
                d_num: Any = default if isinstance(default, int) else float(default)
                entry["value"] = d_num
                entry["p_low"] = d_num
                entry["p_high"] = d_num
            # else: leave entry as `{n_samples: 0, default_source: code_default}`
            # so that downstream `.get("p_low", FALLBACK)` returns FALLBACK.
            n_default_only += 1
        out[det][metric][key] = entry

    # Add `_scalar` pair convention for aromaticity-style detectors:
    # per metric, collect every (key, value) and emit a `_scalar:` pair.
    # This lets detectors using `rt.get("_scalar")` (find_aromaticity,
    # find_macrocycle_integrity, find_symmetry, ...) resolve threshold values.
    for det, by_metric in list(out.items()):
        for metric, by_key in list(by_metric.items()):
            scalar_pairs = {}
            for k, e in by_key.items():
                if k == "_scalar":
                    continue
                if "value" in e:
                    scalar_pairs[k] = e["value"]
            if scalar_pairs:
                # Merge into existing _scalar if present
                existing = by_key.get("_scalar", {})
                if isinstance(existing, dict):
                    merged = {kk: vv for kk, vv in existing.items() if kk != "n_samples"}
                else:
                    merged = {}
                merged.update(scalar_pairs)
                by_key["_scalar"] = merged

    print(f"[wired] emitted thresholds: calibrated={n_calibrated}  "
          f"default-only={n_default_only}  total={n_calibrated + n_default_only}",
          flush=True)

    return {d: {m: dict(p) for m, p in dm.items()} for d, dm in out.items()}


# ---------------------------------------------------------------------------
# Top-level orchestrator: run all wired detectors on `ref_dir` and produce
# the merged thresholds dict ready to fold into `detectors_out` of
# `detector_calibrate.calibrate(...)`.
# ---------------------------------------------------------------------------

def calibrate_wired_detectors(
    ref_dir: Path,
    p_low: float = 5.0,
    p_high: float = 95.0,
    min_samples: int = 5,
    pybin: str = sys.executable,
    work_dir: Optional[Path] = None,
    skip: Optional[List[str]] = None,
) -> Tuple[Dict[str, Dict[str, Dict[str, Dict[str, Any]]]], Dict[str, str]]:
    """Run all wired detectors → extract distributions → emit thresholds.

    Returns (thresholds_dict, run_log) where run_log is
    {short_name: "ok N records" | "skipped: <reason>" | "rc=N <stderr>"}.
    """
    skip_set = set(skip or [])
    scripts_dir = Path(__file__).resolve().parent
    discovered = discover_wired_detectors(scripts_dir)

    # group discovered by short_name for the per-detector log
    by_det: Dict[str, List[Tuple[str, str, str, str, Any]]] = defaultdict(list)
    for tup in discovered:
        by_det[tup[0]].append(tup)
    print(f"[wired] discovered _t() calls: {len(discovered)} across "
          f"{len(by_det)} detectors", flush=True)

    if work_dir is None:
        import tempfile
        work_dir = Path(tempfile.mkdtemp(prefix="wired_calib_"))
    work_dir.mkdir(parents=True, exist_ok=True)

    distributions: Dict[str, Dict[Tuple[str, str], List[float]]] = {}
    run_log: Dict[str, str] = {}

    for stem, short_name, suffix, takes_out in DETECTOR_FILES:
        if short_name in skip_set:
            run_log[short_name] = "skipped: by user"
            continue
        if short_name in _SKIP_DETECTORS:
            run_log[short_name] = f"skipped: {_SKIP_DETECTORS[short_name]}"
            continue
        if short_name not in _EXTRACTORS:
            # No JSONL extractor → defaults only, no need to subprocess.
            run_log[short_name] = "default-only (no extractor)"
            continue
        out_jsonl = work_dir / f"{ref_dir.name}_{suffix}.jsonl"
        print(f"[wired]   running {stem}.py  (-> {out_jsonl.name})", flush=True)
        rc, err = run_wired_detector(
            stem, short_name, suffix, takes_out,
            ref_dir, out_jsonl, pybin=pybin,
        )
        if rc != 0 and not out_jsonl.is_file():
            run_log[short_name] = f"rc={rc} {err.strip()[:120]}"
            print(f"[wired]     FAIL: {run_log[short_name]}", flush=True)
            continue
        dist = extract_distributions(short_name, out_jsonl)
        distributions[short_name] = dist
        n_pairs = len(dist)
        n_vals = sum(len(v) for v in dist.values())
        run_log[short_name] = f"ok n_pairs={n_pairs} n_values={n_vals}"
        print(f"[wired]     extracted {n_pairs} (metric,key) distributions, "
              f"{n_vals} total values", flush=True)

    # Always emit the full discovery set (calibrated where possible).
    thresholds = emit_wired_thresholds(
        discovered, distributions,
        p_low=p_low, p_high=p_high, min_samples=min_samples,
    )

    return thresholds, run_log
