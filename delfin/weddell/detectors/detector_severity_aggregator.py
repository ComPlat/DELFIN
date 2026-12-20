#!/usr/bin/env python3
"""
detector_severity_aggregator.py — Ensemble per-atom severity voting across all
21 DELFIN detector JSONLs.

Goal: localization must become "tangible". Each detector emits its own anomaly
signal; this tool aggregates atom-level flags from every detector for a given
commit (or single SMILES-id) and computes:

    weighted_severity   = Σ ( DETECTOR_WEIGHTS[d] · magnitude(d, anomaly) )
    n_detectors_agree   = |{ unique detectors that flagged this atom }|
    confidence          = critical (≥3 det & sev≥12)
                        | high     (≥3 detectors)
                        | medium   ( 2 detectors)
                        | low      ( 1 detector — possible false positive)

Outputs (Markdown):
    1. Per-SMILES report (--smiles-id):
       - critical atoms (3+ det, sev > threshold)
       - high-confidence atoms
       - low-confidence (1 det)
    2. Per-archive Top-N report (--aggregate-top-n):
       - top-N atoms across the entire archive
       - confidence-tier summary

Read-only on inputs. Pure analytical — never modifies XYZ / JSONL data.

CLI
    python scripts/detector_severity_aggregator.py \\
        --smiles-id D2-SYS0001_4d_Ru_CN3 \\
        --commit HEAD-iter16wt \\
        --output results/per_smiles/D2-SYS0001_4d_Ru_CN3/ensemble_severity.md

    python scripts/detector_severity_aggregator.py \\
        --commit HEAD-iter16wt \\
        --aggregate-top-n 30 \\
        --output results/per_commit/HEAD-iter16wt/ensemble_top_atoms.md
"""

from __future__ import annotations

import argparse
import json
import os
import re
import sys
from collections import defaultdict
from pathlib import Path
from typing import Any, Iterable, Optional

# ---------------------------------------------------------------------------
# Calibration hooks (env-overridable, then YAML-overridable via
# config/detector_thresholds.yaml -> detectors.severity_aggregator.<metric>)
# ---------------------------------------------------------------------------
from delfin.weddell.detectors.calibration_framework import load_runtime_thresholds_for  # noqa: E402
from delfin.weddell import _config

# Code-location attribution (best-effort; degrades to empty strings).
try:
    from code_hint_lookup import (  # type: ignore  # noqa: E402
        load_hint_map,
        lookup_hints,
        format_hint_short,
    )
    _CODE_HINT_MAP = load_hint_map()
except Exception:  # noqa: BLE001
    _CODE_HINT_MAP = []
    def lookup_hints(*_a, **_kw):  # type: ignore
        return []
    def format_hint_short(_h):  # type: ignore
        return ""


def _runtime_thresholds(metric: str) -> dict:
    return load_runtime_thresholds_for("severity_aggregator", metric)


def _t(metric: str, key: str, default):
    d = _runtime_thresholds(metric)
    v = d.get(key, default)
    if isinstance(v, dict) and "value" in v:
        v = v["value"]
    return v


# ---------------------------------------------------------------------------

# Per-detector base weight in the ensemble.  Higher = a flag from that detector
# contributes more to the per-atom weighted_severity.  Topology-relevant signals
# (M-L bond breaks, donor detachment) score highest; cosmetic geometry signals
# (aromaticity drift, H bisector) score lower.
DETECTOR_WEIGHTS: dict[str, int] = {
    "topology":       _t("detector_weights", "topology",      5),   # find_topology_loss   — frame-level bond loss
    "mdbreak":        _t("detector_weights", "mdbreak",       5),   # find_md_break        — M-D bond broken
    "intclash":       _t("detector_weights", "intclash",      4),   # find_inter_ligand_clash
    "coordgeom":      _t("detector_weights", "coordgeom",     4),   # find_coord_geometry_realism
    "stereo":         _t("detector_weights", "stereo",        4),   # find_stereo_correctness
    "bridginghapto":  _t("detector_weights", "bridginghapto", 4),   # find_bridging_hapticity
    "hanomaly":       _t("detector_weights", "hanomaly",      3),   # find_h_anomaly
    "hclash":         _t("detector_weights", "hclash",        3),   # find_h_clash
    "hrealism_ext":   _t("detector_weights", "hrealism_ext",  3),   # find_h_realism_extended
    "metalspecific":  _t("detector_weights", "metalspecific", 3),   # find_metal_specific
    "ligspecific":    _t("detector_weights", "ligspecific",   3),   # find_ligand_specific
    "symmetry":       _t("detector_weights", "symmetry",      3),   # find_symmetry
    "triangle":       _t("detector_weights", "triangle",      3),   # find_triangle_h
    "aromaticity":    _t("detector_weights", "aromaticity",   2),   # find_aromaticity
    "bondlen":        _t("detector_weights", "bondlen",       2),   # bond_length_distribution (frame-level)
    "energy":         _t("detector_weights", "energy",        2),   # vdw_overlap.per_atom_top10
    # Detectors WITHOUT atom-level resolution (frame-level / smiles-level):
    "bondorder":      _t("detector_weights", "bondorder",     0),   # frame-level summary
    "cnmatch":        _t("detector_weights", "cnmatch",       0),   # smiles-level
    "confanalysis":   _t("detector_weights", "confanalysis",  0),   # not a violation detector
    "failuremode":    _t("detector_weights", "failuremode",   0),   # smiles-level
}

# Magnitude-from-anomaly model.  A flag's contribution to weighted_severity is
# (DETECTOR_WEIGHTS[d] * MAGNITUDE_MULTIPLIER[d, severity_class]).  Falls back
# to 1.0 when the anomaly carries no severity-grade.
MAGNITUDE_MULTIPLIERS: dict[str, dict[str, float]] = {
    "intclash": {
        "critical": _t("magnitude_multipliers_intclash", "critical", 2.0),
        "severe":   _t("magnitude_multipliers_intclash", "severe",   1.5),
        "moderate": _t("magnitude_multipliers_intclash", "moderate", 1.0),
    },
    "hanomaly": {
        "ORPHAN_H":             _t("magnitude_multipliers_hanomaly", "ORPHAN_H",             1.5),
        "MULTI_PARENT":         _t("magnitude_multipliers_hanomaly", "MULTI_PARENT",         1.5),
        "BOND_LEN":             _t("magnitude_multipliers_hanomaly", "BOND_LEN",             1.0),
        "CLASH_INTO_NEIGHBOUR": _t("magnitude_multipliers_hanomaly", "CLASH_INTO_NEIGHBOUR", 1.5),
        "SECOND_TOO_CLOSE":     _t("magnitude_multipliers_hanomaly", "SECOND_TOO_CLOSE",     1.5),
        "OUT_OF_PLANE":         _t("magnitude_multipliers_hanomaly", "OUT_OF_PLANE",         1.0),
        "TOO_FAR":              _t("magnitude_multipliers_hanomaly", "TOO_FAR",              1.0),
        "TOO_CLOSE":            _t("magnitude_multipliers_hanomaly", "TOO_CLOSE",            1.0),
        "PI_OUT_OF_PLANE":      _t("magnitude_multipliers_hanomaly", "PI_OUT_OF_PLANE",      1.0),
    },
    "metalspecific": {
        "severe":   _t("magnitude_multipliers_metalspecific", "severe",   1.5),
        "moderate": _t("magnitude_multipliers_metalspecific", "moderate", 1.0),
        "ok":       _t("magnitude_multipliers_metalspecific", "ok",       0.0),
    },
    "ligspecific": {
        "bad":  _t("magnitude_multipliers_ligspecific", "bad",  1.5),
        "high": _t("magnitude_multipliers_ligspecific", "high", 1.0),
        "ok":   _t("magnitude_multipliers_ligspecific", "ok",   0.0),
    },
}

ENSEMBLE_THRESHOLDS: dict[str, Any] = {
    "min_detectors_for_critical": _t("ensemble_thresholds", "min_detectors_for_critical", 3),
    "min_severity_for_critical":  _t("ensemble_thresholds", "min_severity_for_critical",  12),
    "min_detectors_for_high":     _t("ensemble_thresholds", "min_detectors_for_high",     3),
    "min_detectors_for_medium":   _t("ensemble_thresholds", "min_detectors_for_medium",   2),
    "atom_top_n_default":         _t("ensemble_thresholds", "atom_top_n_default",         30),
}

# Map each "detector key" used in code to the actual JSONL filename suffix.
DETECTOR_FILE_SUFFIX: dict[str, str] = {
    "topology":      "topology",
    "mdbreak":       "mdbreak",
    "intclash":      "intclash",
    "coordgeom":     "coordgeom",
    "stereo":        "stereo",
    "bridginghapto": "bridginghapto",
    "hanomaly":      "hanomaly",
    "hclash":        "hclash",
    "hrealism_ext":  "hrealism_ext",
    "metalspecific": "metalspecific",
    "ligspecific":   "ligspecific",
    "symmetry":      "symmetry",
    "triangle":      "triangle",
    "aromaticity":   "aromaticity",
    "bondlen":       "bondlen",
    "energy":        "energy",
}


# ---------------------------------------------------------------------------
# Path resolution
# ---------------------------------------------------------------------------

def _default_archive_root() -> Optional[Path]:
    """Archive root from WEDDELL_POOLS_DIR (see delfin.weddell._config); None when unset."""
    root = _config.pools_dir()
    return Path(root) if root else None


def detector_jsonl_path(archive_root: Path, commit: str, suffix: str) -> Path:
    return archive_root / f"{commit}_{suffix}.jsonl"


def commit_xyz_root(archive_root: Path, commit: str) -> Path:
    return archive_root / commit


# ---------------------------------------------------------------------------
# JSONL loader
# ---------------------------------------------------------------------------

_HEADER_SMI_RE = re.compile(r"smi=([^\s]+)")


def _smiles_id_from_record(rec: dict[str, Any]) -> str | None:
    """Extract a SMILES-id from a detector record.  Detectors expose either an
    explicit 'smiles_id' field, a header string, or a 'file' field."""
    sid = rec.get("smiles_id")
    if isinstance(sid, str) and sid:
        return sid
    header = rec.get("header") or ""
    m = _HEADER_SMI_RE.search(header)
    if m:
        return m.group(1)
    f = rec.get("file") or ""
    if f:
        # Strip directory and .xyz suffix.
        stem = os.path.splitext(os.path.basename(f))[0]
        return stem
    return None


def load_detector_records(
    archive_root: Path,
    commit: str,
    smiles_id: str | None = None,
) -> dict[str, list[dict[str, Any]]]:
    """Load ALL atom-attributing detector JSONLs for the commit.  When
    smiles_id is provided, restrict to records of that SMILES.  Detectors with
    weight 0 (no atom-level resolution) are skipped."""
    out: dict[str, list[dict[str, Any]]] = {}
    for det_key, suffix in DETECTOR_FILE_SUFFIX.items():
        if DETECTOR_WEIGHTS.get(det_key, 0) == 0:
            continue
        path = detector_jsonl_path(archive_root, commit, suffix)
        if not path.exists():
            out[det_key] = []
            continue
        recs: list[dict[str, Any]] = []
        with path.open() as fh:
            for ln, line in enumerate(fh):
                line = line.strip()
                if not line:
                    continue
                try:
                    obj = json.loads(line)
                except json.JSONDecodeError:
                    continue
                obj["_line"] = ln + 1
                if smiles_id is not None:
                    sid = _smiles_id_from_record(obj)
                    if sid != smiles_id:
                        continue
                recs.append(obj)
        out[det_key] = recs
    return out


# ---------------------------------------------------------------------------
# XYZ symbol resolver (optional)
# ---------------------------------------------------------------------------

def load_xyz_symbols(xyz_path: Path) -> list[str] | None:
    """Return atom symbols for *first* frame of a multi-frame XYZ.  Used purely
    for cosmetic 'Symbol' columns in the output report.  Returns None if file
    missing / unparseable."""
    if not xyz_path.exists():
        return None
    try:
        with xyz_path.open() as fh:
            n_line = fh.readline().strip()
            n = int(n_line)
            fh.readline()  # comment line
            syms: list[str] = []
            for _ in range(n):
                tok = fh.readline().split()
                if not tok:
                    return None
                syms.append(tok[0])
            return syms
    except (ValueError, OSError):
        return None


# ---------------------------------------------------------------------------
# Atom-index extraction per detector
# ---------------------------------------------------------------------------

def _flag_severity_class(flag: str | None) -> str:
    if not flag or flag == "ok":
        return "ok"
    f = flag.lower()
    if "bad" in f or "broken" in f or "collapsed" in f or "severe" in f:
        return "bad"
    if "high" in f:
        return "high"
    if "moderate" in f:
        return "moderate"
    if "low" in f or "deviation" in f:
        return "high"  # deviation is a real issue
    return "high"


def _emit_atom_flags(rec: dict[str, Any], det_key: str
                     ) -> list[tuple[int, str, float]]:
    """Return list of (atom_idx, anomaly_class, magnitude) tuples for a single
    detector record.  magnitude is a float in [0, 2] used as a multiplier on
    DETECTOR_WEIGHTS[det_key].  Empty list = nothing to attribute."""
    out: list[tuple[int, str, float]] = []

    if det_key == "hanomaly":
        for a in rec.get("anomalies", []) or []:
            h = a.get("h_idx")
            cls = a.get("class") or "UNKNOWN"
            if h is None:
                continue
            mult = MAGNITUDE_MULTIPLIERS["hanomaly"].get(cls, 1.0)
            out.append((int(h), f"hanomaly:{cls}", mult))

    elif det_key == "hclash":
        for c in rec.get("clashes", []) or []:
            h = c.get("h_idx")
            o = c.get("other_idx")
            ratio = c.get("d_other")
            mult = 1.0
            if h is not None:
                out.append((int(h), "hclash:H_CLASH", mult))
            if o is not None:
                out.append((int(o), "hclash:H_CLASH_PARTNER", 0.5))

    elif det_key == "triangle":
        for t in rec.get("triangles", []) or []:
            h = t.get("h_idx")
            k1 = t.get("k1_idx")
            k2 = t.get("k2_idx")
            if h is not None:
                out.append((int(h), "triangle:TRIANGLE_H", 1.5))
            if k1 is not None:
                out.append((int(k1), "triangle:TRIANGLE_PARENT", 0.5))
            if k2 is not None:
                out.append((int(k2), "triangle:TRIANGLE_PARENT", 0.5))

    elif det_key == "intclash":
        # Severity-tier boundaries for inter-ligand clash ratio (d / sum_vdW).
        # Tunable YAML keys (severity_tiers.pair_thresholds):
        #   intclash_critical -> ratio < this  => "critical"  (default 0.70)
        #   intclash_severe   -> ratio < this  => "severe"    (default 0.80)
        # Both fall through to defaults when YAML absent (backwards-compat).
        crit_cut = _t("severity_tiers", "intclash_critical", 0.7)
        sev_cut  = _t("severity_tiers", "intclash_severe",   0.8)
        for c in rec.get("clashes", []) or []:
            ratio = c.get("ratio")
            sev = "moderate"
            if isinstance(ratio, (int, float)):
                if ratio < crit_cut:
                    sev = "critical"
                elif ratio < sev_cut:
                    sev = "severe"
            mult = MAGNITUDE_MULTIPLIERS["intclash"][sev]
            a = c.get("atom_a"); b = c.get("atom_b")
            if a is not None:
                out.append((int(a), f"intclash:{sev}", mult))
            if b is not None:
                out.append((int(b), f"intclash:{sev}", mult))

    elif det_key == "mdbreak":
        # File-level summary; attribute to metal_idx + donor_idx of worst_break.
        wb = rec.get("worst_break")
        if isinstance(wb, dict):
            mi = wb.get("metal_idx"); di = wb.get("donor_idx")
            if mi is not None:
                out.append((int(mi), "mdbreak:M_BROKEN", 1.5))
            if di is not None:
                out.append((int(di), "mdbreak:D_BROKEN", 1.5))

    elif det_key == "bondlen":
        # Frame-level outlier count; no atom-idx.  We attribute to the worst-
        # bond's endpoints if the symbols match a known atom in the symbols
        # list.  In practice we have only sa/sb/d, no indices, so contributes
        # nothing per-atom — skip.
        pass

    elif det_key == "topology":
        # Frame-level summary; no atom-idx → skip.  (Topology is captured at
        # frame-level for diagnostic purposes; ensemble can still be queried
        # via mdbreak / bridginghapto for the per-atom signal.)
        pass

    elif det_key == "bridginghapto":
        for b in rec.get("bridging", []) or []:
            d = b.get("donor_idx")
            if d is not None:
                out.append((int(d), f"bridginghapto:bridging_{b.get('mode','')}", 1.0))
        for ch in rec.get("chelates", []) or []:
            if ch.get("ring_intact") is False:
                d1 = ch.get("donor1_idx"); d2 = ch.get("donor2_idx")
                m = ch.get("metal_idx")
                if d1 is not None:
                    out.append((int(d1), "bridginghapto:chelate_broken", 1.5))
                if d2 is not None:
                    out.append((int(d2), "bridginghapto:chelate_broken", 1.5))
                if m is not None:
                    out.append((int(m), "bridginghapto:chelate_broken", 1.0))
        for c in rec.get("cyclometallation", []) or []:
            ortho = c.get("ortho_C_idx")
            m = c.get("metal_idx")
            ring_size = c.get("ring_size")
            # Tiny rings (<5) suggest mis-perception — flag.
            if isinstance(ring_size, int) and ring_size < 5:
                if ortho is not None:
                    out.append((int(ortho), "bridginghapto:bad_cyclometal", 1.0))
                if m is not None:
                    out.append((int(m), "bridginghapto:bad_cyclometal", 0.5))
        for hd in rec.get("hapticity_drift", []) or []:
            for k in ("metal_idx", "donor_idx"):
                v = hd.get(k)
                if v is not None:
                    out.append((int(v), "bridginghapto:hapticity_drift", 1.0))

    elif det_key == "hrealism_ext":
        for h in rec.get("h_h_clashes", []) or []:
            if h.get("h1") is not None:
                out.append((int(h["h1"]), "hrealism_ext:H_H_CLASH", 1.0))
            if h.get("h2") is not None:
                out.append((int(h["h2"]), "hrealism_ext:H_H_CLASH", 1.0))
        for p in rec.get("pi_heavy_oop", []) or []:
            mx = p.get("max_oop_atom")
            if mx is not None:
                out.append((int(mx), "hrealism_ext:PI_HEAVY_OOP", 1.0))
        for cm in rec.get("ch3_umbrella", []) or []:
            c = cm.get("c_idx")
            if c is not None:
                out.append((int(c), "hrealism_ext:CH3_UMBRELLA", 1.0))
            for hi in cm.get("h_indices", []) or []:
                out.append((int(hi), "hrealism_ext:CH3_UMBRELLA", 0.5))
        for c2 in rec.get("ch2_symmetry", []) or []:
            cv = c2.get("c_idx")
            if cv is not None:
                out.append((int(cv), "hrealism_ext:CH2_ASYM", 0.5))
            for hi in c2.get("h_indices", []) or []:
                out.append((int(hi), "hrealism_ext:CH2_ASYM", 0.5))
        for v in rec.get("vinyl_h", []) or []:
            h = v.get("h_idx")
            if h is not None:
                out.append((int(h), "hrealism_ext:VINYL_H", 1.0))
        for ib in rec.get("intra_h_bond", []) or []:
            for k in ("h_idx", "donor_idx", "acceptor_idx"):
                v = ib.get(k)
                if v is not None:
                    out.append((int(v), "hrealism_ext:INTRA_H_BOND", 0.5))
        for b in rec.get("h_bisector_off", []) or []:
            h = b.get("h_idx")
            if h is not None:
                out.append((int(h), "hrealism_ext:BISECTOR_OFF", 1.0))

    elif det_key == "coordgeom":
        for v in rec.get("violations", []) or []:
            d1 = v.get("d1_idx"); d2 = v.get("d2_idx")
            dev = v.get("dev")
            mult = 1.0
            if isinstance(dev, (int, float)):
                ad = abs(dev)
                if ad > 30:   mult = 1.5
                elif ad > 60: mult = 2.0
            if d1 is not None:
                out.append((int(d1), "coordgeom:angle_dev", mult))
            if d2 is not None:
                out.append((int(d2), "coordgeom:angle_dev", mult))
        m = rec.get("metal_idx")
        if rec.get("n_violations", 0) > 0 and m is not None:
            out.append((int(m), "coordgeom:metal_geom", 0.5))

    elif det_key == "stereo":
        for v in rec.get("violations", []) or []:
            pair = v.get("donor_pair") or []
            for p in pair:
                if p is not None:
                    out.append((int(p), f"stereo:{v.get('type','mismatch')}", 1.5))

    elif det_key == "metalspecific":
        m = rec.get("metal_idx")
        if m is None:
            return out
        for sub in ("jahn_teller", "trans_influence", "electron_count",
                    "sigma_pi_tilt", "coord_asymmetry"):
            v = rec.get(sub)
            if not isinstance(v, dict):
                continue
            flag = v.get("flag")
            if flag and flag != "ok":
                sev = _flag_severity_class(flag)
                mult = MAGNITUDE_MULTIPLIERS["metalspecific"].get(sev, 1.0)
                out.append((int(m), f"metalspecific:{sub}", mult))
        # BVS sub-record (when present nested under "bvs")
        bvs = rec.get("bvs")
        if isinstance(bvs, dict):
            for vi in bvs.get("violations", []) or []:
                mi = vi.get("metal_idx")
                if mi is not None:
                    out.append((int(mi), "metalspecific:bvs", 1.0))

    elif det_key == "ligspecific":
        # Each sub-feature carries a flag; non-ok flags attribute to the named
        # atoms.  Ring atoms inherit a smaller weight than the central atom.
        def _emit(sub: str, central_keys: list[str], ring_key: str | None,
                  records: list[dict[str, Any]]):
            for s in records or []:
                flag = s.get("flag")
                if not flag or flag == "ok":
                    continue
                sev = _flag_severity_class(flag)
                mult = MAGNITUDE_MULTIPLIERS["ligspecific"].get(sev, 1.0)
                for ck in central_keys:
                    cv = s.get(ck)
                    if isinstance(cv, int):
                        out.append((cv, f"ligspecific:{sub}:{flag}", mult))
                    elif isinstance(cv, list):
                        for x in cv:
                            if isinstance(x, int):
                                out.append((x, f"ligspecific:{sub}:{flag}", mult))
                if ring_key:
                    for x in s.get(ring_key, []) or []:
                        if isinstance(x, int):
                            out.append((x, f"ligspecific:{sub}:{flag}", mult * 0.5))
        _emit("nhc",         ["carbene_idx"], "ring_atoms",  rec.get("nhc"))
        _emit("carbonyl",    ["c_idx", "o_idx"], None,       rec.get("carbonyl"))
        _emit("nitrate",     ["n_idx"], "o_indices",         rec.get("nitrate"))
        _emit("sulfate",     ["s_idx"], "o_indices",         rec.get("sulfate"))
        _emit("carbonate",   ["c_idx"], "o_indices",         rec.get("carbonate"))
        _emit("perchlorate", ["cl_idx"], "o_indices",        rec.get("perchlorate"))
        _emit("chlorate",    ["cl_idx"], "o_indices",        rec.get("chlorate"))
        _emit("tolman_cone", ["phosphine_idx"], None,        rec.get("tolman_cone"))
        _emit("aromatic_ring", [], "ring_atoms",             rec.get("aromatic_rings"))

    elif det_key == "symmetry":
        for a in rec.get("broken_symmetry_atoms", []) or []:
            if isinstance(a, int):
                out.append((a, "symmetry:broken", 1.0))

    elif det_key == "aromaticity":
        for r in rec.get("rings", []) or []:
            flag = r.get("flag")
            if not flag or flag in ("ok", "metal_or_special"):
                continue
            mx = r.get("max_oop_atom")
            if mx is not None:
                out.append((int(mx), f"aromaticity:{flag}", 1.0))
            for x in r.get("ring_atoms", []) or []:
                if isinstance(x, int):
                    out.append((x, f"aromaticity:{flag}", 0.5))

    elif det_key == "energy":
        # vdW overlap top-10: per_atom_top10 is a list of [atom_idx, vol_A^3]
        vdw = rec.get("vdw_overlap")
        if isinstance(vdw, dict):
            for entry in vdw.get("per_atom_top10", []) or []:
                if isinstance(entry, (list, tuple)) and len(entry) == 2:
                    a, vol = entry
                    if isinstance(a, int) and isinstance(vol, (int, float)):
                        # Scale magnitude with overlap volume; clamp 0.5..2.0.
                        mult = max(0.5, min(2.0, vol))
                        out.append((a, "energy:vdw_overlap", mult))
        # BVS deviations (if not already in metalspecific)
        bvs = rec.get("bvs")
        if isinstance(bvs, dict):
            for v in bvs.get("violations", []) or []:
                mi = v.get("metal_idx")
                if mi is not None:
                    out.append((int(mi), "energy:bvs_dev", 1.0))

    return out


# ---------------------------------------------------------------------------
# Aggregation
# ---------------------------------------------------------------------------

def aggregate_severity_for_smiles(
    archive_root: Path,
    commit: str,
    smiles_id: str,
) -> dict[int, dict[str, Any]]:
    """Run the ensemble for one SMILES.  Returns
        {atom_idx: {
            "severity": float,
            "n_detectors_agree": int,
            "confidence": "critical" | "high" | "medium" | "low",
            "flags": [(detector_key, anomaly_class), ...],
            "magnitudes": [(detector_key, mult), ...],
        }}."""
    detector_records = load_detector_records(archive_root, commit, smiles_id)
    return _aggregate_from_records(detector_records)


def aggregate_severity_archive(
    archive_root: Path,
    commit: str,
) -> dict[str, dict[int, dict[str, Any]]]:
    """Run the ensemble across an entire commit archive.  Returns
        {smiles_id: {atom_idx: ...}}."""
    detector_records_all = load_detector_records(archive_root, commit, smiles_id=None)
    # Group by smiles_id.
    by_smiles: dict[str, dict[str, list[dict[str, Any]]]] = defaultdict(
        lambda: defaultdict(list)
    )
    for det_key, recs in detector_records_all.items():
        for rec in recs:
            sid = _smiles_id_from_record(rec)
            if sid is None:
                continue
            by_smiles[sid][det_key].append(rec)
    out: dict[str, dict[int, dict[str, Any]]] = {}
    for sid, dets in by_smiles.items():
        out[sid] = _aggregate_from_records(dict(dets))
    return out


def _aggregate_from_records(
    detector_records: dict[str, list[dict[str, Any]]],
) -> dict[int, dict[str, Any]]:
    """Inner aggregator: takes pre-loaded detector_records and returns the
    per-atom severity table."""
    # Per-atom buckets accumulated across all detectors / all frames /
    # all records for this SMILES.
    atom_total_sev: dict[int, float] = defaultdict(float)
    atom_detectors: dict[int, set[str]] = defaultdict(set)
    atom_flags: dict[int, list[tuple[str, str]]] = defaultdict(list)
    atom_mag: dict[int, list[tuple[str, float]]] = defaultdict(list)

    for det_key, recs in detector_records.items():
        weight = DETECTOR_WEIGHTS.get(det_key, 0)
        if weight == 0:
            continue
        for rec in recs:
            for atom_idx, cls, mult in _emit_atom_flags(rec, det_key):
                contrib = weight * mult
                atom_total_sev[atom_idx] += contrib
                atom_detectors[atom_idx].add(det_key)
                atom_flags[atom_idx].append((det_key, cls))
                atom_mag[atom_idx].append((det_key, mult))

    out: dict[int, dict[str, Any]] = {}
    for a, sev in atom_total_sev.items():
        n_det = len(atom_detectors[a])
        if n_det >= ENSEMBLE_THRESHOLDS["min_detectors_for_critical"] and \
           sev >= ENSEMBLE_THRESHOLDS["min_severity_for_critical"]:
            conf = "critical"
        elif n_det >= ENSEMBLE_THRESHOLDS["min_detectors_for_high"]:
            conf = "high"
        elif n_det >= ENSEMBLE_THRESHOLDS["min_detectors_for_medium"]:
            conf = "medium"
        else:
            conf = "low"
        out[a] = {
            "severity": round(sev, 2),
            "n_detectors_agree": n_det,
            "confidence": conf,
            "flags": atom_flags[a],
            "magnitudes": atom_mag[a],
        }
    return out


# ---------------------------------------------------------------------------
# Markdown writers
# ---------------------------------------------------------------------------

def _flag_summary(flags: list[tuple[str, str]]) -> str:
    """Compact flag string for table row.  Deduplicate (det_key, cls) pairs."""
    seen: dict[str, set[str]] = defaultdict(set)
    for d, c in flags:
        cls = c.split(":", 1)[1] if ":" in c else c
        seen[d].add(cls)
    parts: list[str] = []
    for d in sorted(seen):
        cls_list = sorted(seen[d])
        parts.append(f"{d}({','.join(cls_list)})")
    return "; ".join(parts)


def write_per_smiles_report(
    smiles_id: str,
    commit: str,
    per_atom: dict[int, dict[str, Any]],
    symbols: list[str] | None,
    output: Path,
) -> None:
    output.parent.mkdir(parents=True, exist_ok=True)

    rows: list[tuple[int, dict[str, Any]]] = sorted(
        per_atom.items(),
        key=lambda kv: (-kv[1]["severity"], -kv[1]["n_detectors_agree"], kv[0]),
    )

    def _sym(idx: int) -> str:
        if symbols and 0 <= idx < len(symbols):
            return symbols[idx]
        return "?"

    critical = [r for r in rows if r[1]["confidence"] == "critical"]
    high     = [r for r in rows if r[1]["confidence"] == "high"]
    medium   = [r for r in rows if r[1]["confidence"] == "medium"]
    low      = [r for r in rows if r[1]["confidence"] == "low"]

    L: list[str] = []
    L.append(f"# Ensemble Severity — {smiles_id} / {commit}")
    L.append("")
    L.append(f"**Detectors consulted** (atom-resolved): "
             f"{', '.join(d for d, w in DETECTOR_WEIGHTS.items() if w > 0)}")
    L.append("")
    L.append(f"**Total atoms flagged**: {len(rows)}  "
             f"(critical={len(critical)}, high={len(high)}, "
             f"medium={len(medium)}, low={len(low)})")
    L.append("")

    def _table(title: str, items: list[tuple[int, dict[str, Any]]],
               note: str | None = None) -> None:
        L.append(f"## {title}")
        L.append("")
        if note:
            L.append(note)
            L.append("")
        if not items:
            L.append("_None._")
            L.append("")
            return
        L.append("| Atom | Symbol | n_det | Weighted Severity | Detectors that flagged |")
        L.append("|---|---|---:|---:|---|")
        for a, info in items:
            L.append(f"| {a} | {_sym(a)} | {info['n_detectors_agree']} | "
                     f"{info['severity']:.1f} | {_flag_summary(info['flags'])} |")
        L.append("")

    sev_thr = ENSEMBLE_THRESHOLDS["min_severity_for_critical"]
    _table(f"Critical Atoms (>=3 detectors agree, severity > {sev_thr})", critical)
    _table("High-Confidence Atoms (3+ detectors)",
           [r for r in high if r not in critical])
    _table("Medium-Confidence Atoms (2 detectors)", medium)
    _table("Low-Confidence (only 1 detector — possible false positive)",
           low,
           note="_These atoms were flagged by exactly one detector. "
                "Roughly half of these are expected to be FPs and should be "
                "reviewed during calibration._")

    L.append("## Calibration-Hooks")
    L.append("")
    L.append("```python")
    L.append("DETECTOR_WEIGHTS = " + json.dumps(
        {k: v for k, v in DETECTOR_WEIGHTS.items() if v > 0}, indent=2))
    L.append("ENSEMBLE_THRESHOLDS = " + json.dumps(ENSEMBLE_THRESHOLDS, indent=2))
    L.append("```")
    L.append("")

    output.write_text("\n".join(L))


def write_per_archive_report(
    commit: str,
    per_smiles: dict[str, dict[int, dict[str, Any]]],
    archive_root: Path,
    top_n: int,
    output: Path,
) -> None:
    output.parent.mkdir(parents=True, exist_ok=True)

    # Build flat ranking list across all (smiles_id, atom_idx).
    flat: list[dict[str, Any]] = []
    for sid, atoms in per_smiles.items():
        for a, info in atoms.items():
            flat.append({
                "smiles_id":  sid,
                "atom_idx":   a,
                "severity":   info["severity"],
                "n_det":      info["n_detectors_agree"],
                "confidence": info["confidence"],
                "flags":      info["flags"],
            })
    flat.sort(key=lambda x: (-x["severity"], -x["n_det"]))

    # Resolve atom symbols on demand from the first XYZ frame.
    sym_cache: dict[str, list[str] | None] = {}

    def _sym(sid: str, idx: int) -> str:
        if sid not in sym_cache:
            sym_cache[sid] = load_xyz_symbols(
                commit_xyz_root(archive_root, commit) / f"{sid}.xyz")
        syms = sym_cache[sid]
        if syms and 0 <= idx < len(syms):
            return syms[idx]
        return "?"

    # Confidence-tier counts (mutually exclusive).
    n_crit = sum(1 for r in flat if r["confidence"] == "critical")
    n_high = sum(1 for r in flat if r["confidence"] == "high")
    n_med  = sum(1 for r in flat if r["confidence"] == "medium")
    n_low  = sum(1 for r in flat if r["confidence"] == "low")
    total = max(1, len(flat))

    L: list[str] = []
    L.append(f"# Top-{top_n} Critical Atoms — {commit} (across all SMILES in archive)")
    L.append("")
    L.append(f"**Archive root**: `{archive_root}`")
    L.append(f"**Total atoms flagged**: {len(flat)}  "
             f"(SMILES with ≥1 flagged atom: {len(per_smiles)})")
    L.append("")
    L.append("| Rank | SMILES | Atom | Symbol | n_det | severity | top_issue | top_likely_function |")
    L.append("|---|---|---|---|---:|---:|---|---|")
    for i, r in enumerate(flat[:top_n], start=1):
        # Best-effort attribution: use the top-weight detector flag as the
        # detector key, and pass the flag itself as anomaly_class.  Falls
        # back to wildcard ("*") if no per-flag match.
        hint_cell = ""
        flags = r.get("flags") or []
        for det_key, flag_label in flags:
            anomaly = {
                "anomaly_class": str(flag_label),
                "primary_class": str(flag_label),
                "pattern": str(flag_label),
            }
            # Map detector-aggregator keys to YAML detector keys.
            det_map = {
                "coordgeom":    "coord_geometry_realism",
                "intclash":     "inter_ligand_clash",
                "hclash":       "h_clash",
                "hrealism_ext": "h_realism_extended",
                "ligspecific":  "ligand_specific",
                "stereo":       "stereo_correctness",
                "bondlen":      "bond_length",
                "aromaticity":  "aromaticity",
                "topology":     "topology",
                "macrocycle":   "macrocycle_integrity",
                "metalspecific": "metal_specific",
                "bridginghapto": "bridging_hapticity",
                "mdbreak":      "md_break",
                "hanomaly":     "h_anomaly",
                "triangle":     "triangle_h",
                "substructure": "substructure_integrity",
                "symmetry":     "symmetry",
                "isocoverage":  "isomer_coverage_gap",
                "bondorder":    "bond_order_preservation",
            }
            yaml_det = det_map.get(det_key, det_key)
            matches = lookup_hints(yaml_det, anomaly,
                                   hint_map=_CODE_HINT_MAP, max_results=1)
            if matches:
                hint_cell = format_hint_short(matches[0])
                break
        L.append(f"| {i} | {r['smiles_id']} | {r['atom_idx']} | "
                 f"{_sym(r['smiles_id'], r['atom_idx'])} | "
                 f"{r['n_det']} | {r['severity']:.1f} | "
                 f"{_flag_summary(r['flags'])} | {hint_cell} |")
    L.append("")

    L.append("## Summary")
    L.append("")
    L.append(f"- **Critical** (≥3 det agree, severity ≥ "
             f"{ENSEMBLE_THRESHOLDS['min_severity_for_critical']}): "
             f"{n_crit} ({100.0*n_crit/total:.1f}%)")
    L.append(f"- **High-confidence** (3+ det, sev < threshold): "
             f"{n_high} ({100.0*n_high/total:.1f}%)")
    L.append(f"- **Medium-confidence** (2 det): "
             f"{n_med} ({100.0*n_med/total:.1f}%)")
    L.append(f"- **Low-confidence** (1 det — possible FP): "
             f"{n_low} ({100.0*n_low/total:.1f}%)")
    L.append("")
    L.append("Roughly half of *low-confidence* atoms are expected to be "
             "false positives.  Calibrate by inspecting random samples and "
             "raising the offending detector's weight or its threshold.")
    L.append("")

    L.append("## Per-Detector Coverage")
    L.append("")
    det_atom_count: dict[str, int] = defaultdict(int)
    for r in flat:
        for d, _ in r["flags"]:
            det_atom_count[d] += 1
    L.append("| Detector | Weight | n_atom_flags |")
    L.append("|---|---:|---:|")
    for d in sorted(det_atom_count, key=lambda x: -det_atom_count[x]):
        L.append(f"| {d} | {DETECTOR_WEIGHTS.get(d,0)} | {det_atom_count[d]} |")
    L.append("")

    L.append("## Calibration-Hooks")
    L.append("")
    L.append("```python")
    L.append("DETECTOR_WEIGHTS = " + json.dumps(
        {k: v for k, v in DETECTOR_WEIGHTS.items() if v > 0}, indent=2))
    L.append("ENSEMBLE_THRESHOLDS = " + json.dumps(ENSEMBLE_THRESHOLDS, indent=2))
    L.append("```")

    output.write_text("\n".join(L))


# ---------------------------------------------------------------------------
# CLI
# ---------------------------------------------------------------------------

def _parse_args(argv: list[str] | None = None) -> argparse.Namespace:
    p = argparse.ArgumentParser(
        prog="detector_severity_aggregator",
        description="Ensemble per-atom severity voting across all 21 DELFIN "
                    "detectors for a commit (or single SMILES-id).",
    )
    p.add_argument("--commit", required=True,
                   help="Commit-id matching <archive>/<commit>_<suffix>.jsonl")
    p.add_argument("--smiles-id", default=None,
                   help="Restrict aggregation to a single SMILES-id (per-smiles mode).")
    p.add_argument("--aggregate-top-n", type=int, default=None,
                   help="Per-archive Top-N atoms.  Mutually exclusive with --smiles-id.")
    p.add_argument("--archive-root", type=Path, default=_default_archive_root(),
                   help="Root folder holding <commit>/ xyz folders and <commit>_<suffix>.jsonl "
                        "detector outputs (default: WEDDELL_POOLS_DIR; required when unset).")
    p.add_argument("--output", type=Path, required=True,
                   help="Output Markdown path.")
    args = p.parse_args(argv)

    if args.smiles_id is None and args.aggregate_top_n is None:
        p.error("either --smiles-id or --aggregate-top-n must be set")
    if args.smiles_id is not None and args.aggregate_top_n is not None:
        p.error("--smiles-id and --aggregate-top-n are mutually exclusive")
    return args


def main(argv: list[str] | None = None) -> int:
    args = _parse_args(argv)
    if args.archive_root is None:
        raise SystemExit("no archive root: pass --archive-root or set WEDDELL_POOLS_DIR")
    archive_root: Path = args.archive_root
    commit: str = args.commit
    output: Path = args.output

    if args.smiles_id is not None:
        per_atom = aggregate_severity_for_smiles(archive_root, commit, args.smiles_id)
        symbols = load_xyz_symbols(
            commit_xyz_root(archive_root, commit) / f"{args.smiles_id}.xyz")
        write_per_smiles_report(args.smiles_id, commit, per_atom, symbols, output)
        print(f"[detector_severity_aggregator] wrote per-SMILES report -> {output}")
        print(f"  atoms flagged: {len(per_atom)} "
              f"(critical={sum(1 for v in per_atom.values() if v['confidence']=='critical')}, "
              f"high={sum(1 for v in per_atom.values() if v['confidence']=='high')}, "
              f"med={sum(1 for v in per_atom.values() if v['confidence']=='medium')}, "
              f"low={sum(1 for v in per_atom.values() if v['confidence']=='low')})")
        return 0

    # Per-archive aggregate
    per_smiles = aggregate_severity_archive(archive_root, commit)
    write_per_archive_report(commit, per_smiles, archive_root,
                             args.aggregate_top_n, output)
    n_atoms = sum(len(v) for v in per_smiles.values())
    print(f"[detector_severity_aggregator] wrote per-archive report -> {output}")
    print(f"  SMILES with ≥1 flagged atom: {len(per_smiles)}, "
          f"total atoms flagged: {n_atoms}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
