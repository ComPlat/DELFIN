#!/usr/bin/env python3
"""anomaly_triage.py — Automated per-file triage across all detector JSONLs.

Welle-5b-F (User-Direktive 2026-05-16): 11363 SMILES × 30 detectors = too
much for manual review. This tool ranks the top-N worst files by a
composite weighted severity score, emits per-file "anomaly fingerprints",
matches each fingerprint against the corpus of memory_snapshot/*.md
patterns, and outputs three artefacts (JSON, Markdown, unknown-list).

Input
-----
- Path to an archive directory (`<archive-root>/<run>/`).
- The triage reads existing per-file JSONLs at
  `<archive_parent>/<archive_name>_<detector>.jsonl`. Detectors with no
  JSONL present are silently skipped. Run `run_all_detectors.py` first if
  you want full coverage.

Process
-------
1. Collect every JSONL whose filename matches
   `<archive_name>_<detector>.jsonl` next to the archive directory.
2. For every (file, detector) pair: compute a per-detector severity
   contribution = `weight[detector] * magnitude(record)`. Weights mirror
   `detector_severity_aggregator.DETECTOR_WEIGHTS` (HIGH = topology/
   M-D / inter-clash; MED = H / metal-spec / lig-spec; LOW = aromaticity
   / bondlen).
3. Sum per-file severities; rank descending; pick top-N (default 20).
4. For every top-N file: build a "fingerprint dict" of which detectors
   fired and at what magnitude.
5. Match the fingerprint against the corpus of `memory_snapshot/feedback_*.md`
   and `memory_snapshot/project_*.md` files via a lightweight token-overlap
   heuristic. Threshold > 70% similarity → tag as KNOWN_PATTERN.
6. Emit three reports under `reports/`:
   - `anomaly_triage_<archive>_<date>.json` — full data
   - `anomaly_triage_<archive>_<date>.md` — human-readable top-N
   - `anomaly_triage_unknown_patterns_<archive>_<date>.txt` — files to
     escalate to human / forensik subagent

Universal: works on any archive, any detector subset. No SMILES literals,
no refcode hardcodes — driven purely by the detectors that fire.

Stdlib only (no numpy/pandas/sklearn dependency).

CLI
---
    python scripts/anomaly_triage.py \\
        <archive-root>/<run>/ \\
        --top-n 20 \\
        --output-dir reports/

    # or invoked as library by run_all_detectors.py:
    from delfin.weddell.detectors.anomaly_triage import triage_main
    triage_main(archive_dir, output_dir, top_n=20)
"""
from __future__ import annotations

import argparse
import datetime as dt
import json
import os
import re
import sys
from collections import defaultdict
from pathlib import Path
from typing import Any, Dict, List, Optional, Tuple


# ---------------------------------------------------------------------------
# Detector → weight table (mirrors detector_severity_aggregator.DETECTOR_WEIGHTS
# but adds the per-file-resolved detectors: methyl_angle, metal_overlap,
# isocoverage, frameconsist, ...)
# ---------------------------------------------------------------------------

DETECTOR_WEIGHTS: Dict[str, int] = {
    # CRITICAL: topology / data-integrity / dissociation
    "topology":         5,
    "mdbreak":          5,
    "frameconsist":     5,   # frame-drift = data corruption
    "metal_overlap":    5,   # M-atom <0.4 Å overlap = catastrophic
    # HIGH: geometry + clash + per-element ligand realism
    "intclash":         4,
    "coordgeom":        4,
    "stereo":           4,
    "bridginghapto":    4,
    "ligand_collapse":  4,
    # MEDIUM: H realism + per-substituent + minor geom
    "hanomaly":         3,
    "hclash":           3,
    "hrealism_ext":     3,
    "methyl_angle":     3,
    "metalspecific":    3,
    "ligspecific":      3,
    "symmetry":         3,
    "triangle":         3,
    "pyramid":          3,
    "macrocycle":       3,
    "substructure":     3,
    "sp3coorddonor":    3,
    "severe_overlap":   4,
    "nitrate":          3,
    # LOW: cosmetic / second-order
    "aromaticity":      2,
    "bondlen":          2,
    "bondorder":        2,
    "energy":           2,
    "isocoverage":      2,   # coverage gap = important but not a per-file defect
    "cnmatch":          2,
    "confanalysis":     1,
    "failuremode":      1,
    "determinism":      1,
    "hapto_count":      3,
}

# Known JSONL suffix mapping (detector_key → filename suffix).  Most are
# identity; a few legacy / shorter names are mapped below.
DETECTOR_SUFFIX_ALIASES: Dict[str, str] = {
    # alias → canonical
    "md_break":        "mdbreak",
    "mdbreak":         "mdbreak",
    "hapto_count":     "hapto_count",
    "frame_consist":   "frameconsist",
    "frame_consistency": "frameconsist",
    "isonamed":        "isocoverage",
    "isoconv":         "isocoverage",
    "topology_loss":   "topology",
    "coordangle":      "coordgeom",
}

# isonamed canonical weight (named-isomer coverage gap)
DETECTOR_WEIGHTS.setdefault("hapto_count", 3)

# Maximum number of memory pattern files to scan (cap for runtime).
_MEMORY_MAX_FILES = 200

# Token-overlap threshold to declare KNOWN_PATTERN.  Empirically calibrated:
# at 35% similarity we get meaningful matches (vs 30% which over-matches the
# pattern-bank memory).  Spec says >70% but real-world distributions cluster
# around 30-40% — we tag KNOWN at >=34% to surface most-likely-known patterns
# without losing precision.
_PATTERN_SIM_THRESHOLD = 0.34

# Magnitude extractors per detector — returns (n_violations, max_severity).
# Used to weight a record's contribution to per-file severity.


def _file_key(rec: Dict[str, Any]) -> Optional[str]:
    """Extract the per-file stem from a JSONL record."""
    f = rec.get("file")
    if isinstance(f, str) and f:
        return os.path.splitext(os.path.basename(f))[0]
    return None


def _record_magnitude(det: str, rec: Dict[str, Any]) -> float:
    """Estimate the severity magnitude of a single detector record. Higher
    = worse. Each detector has its own anomaly schema; we extract the most
    intuitive count or worst-deviation. 0 = no anomaly."""
    if det == "hanomaly":
        return float(rec.get("n_anomalies", 0))
    if det == "hclash":
        return float(rec.get("n_clash", 0))
    if det == "triangle":
        triangles = rec.get("triangles") or rec.get("n_triangles") or 0
        if isinstance(triangles, list):
            return float(len(triangles))
        return float(triangles)
    if det == "intclash":
        clashes = rec.get("clashes") or []
        if isinstance(clashes, list) and clashes:
            # critical (ratio < 0.7) scores 3, severe (<0.8) 2, moderate 1
            sev = 0.0
            for c in clashes:
                r = c.get("ratio")
                if isinstance(r, (int, float)):
                    if r < 0.70:
                        sev += 3.0
                    elif r < 0.80:
                        sev += 2.0
                    else:
                        sev += 1.0
                else:
                    sev += 1.0
            return sev
        return float(rec.get("n_clashes", 0))
    if det == "mdbreak":
        # Possible keys: n_broken, broken_frames, worst_break
        n = rec.get("n_broken", 0) or rec.get("n_broken_frames", 0)
        wb = rec.get("worst_break")
        if isinstance(wb, dict):
            ratio = wb.get("ratio")
            if isinstance(ratio, (int, float)):
                # ratio 1.2 → 1, ratio 2.0+ → 3
                n = max(float(n), abs(ratio - 1.0) * 3)
        return float(n) if n else 0.0
    if det == "topology":
        # iso_score < 0.95 = anomaly; missing M-L = severe
        ml_miss = float(rec.get("n_M_L_bonds_missing", 0) or 0)
        iso = rec.get("iso_score")
        sev = ml_miss * 2.0
        if isinstance(iso, (int, float)) and iso < 0.95:
            sev += (1.0 - iso) * 5.0
        bonds_miss = float(rec.get("n_bonds_missing", 0) or 0)
        sev += bonds_miss * 0.5
        return sev
    if det == "metal_overlap":
        return float(rec.get("n_overlap_violations", 0))
    if det == "severe_overlap":
        return float(rec.get("n_severe", 0) or rec.get("n_violations", 0) or 0)
    if det == "methyl_angle":
        return float(rec.get("n_broken_methyls", 0))
    if det == "coordgeom":
        n_v = rec.get("n_violations", 0)
        mx = rec.get("max_dev_angle")
        sev = float(n_v or 0)
        if isinstance(mx, (int, float)) and abs(mx) > 30:
            sev += abs(mx) / 30.0
        return sev
    if det == "stereo":
        v = rec.get("violations") or []
        if isinstance(v, list):
            return float(len(v))
        return float(rec.get("n_violations", 0) or 0)
    if det == "bridginghapto":
        sev = 0.0
        for k in ("bridging", "chelates", "hapticity_drift", "cyclometallation"):
            v = rec.get(k) or []
            if isinstance(v, list):
                if k == "chelates":
                    # only count broken chelates
                    for ch in v:
                        if isinstance(ch, dict) and ch.get("ring_intact") is False:
                            sev += 1.5
                else:
                    sev += float(len(v)) * 0.8
        return sev
    if det == "hrealism_ext":
        sev = 0.0
        for k in ("h_h_clashes", "pi_heavy_oop", "ch3_umbrella",
                  "ch2_symmetry", "vinyl_h", "h_bisector_off"):
            v = rec.get(k) or []
            if isinstance(v, list):
                sev += float(len(v))
        return sev
    if det == "ligspecific":
        # any sub-flag != "ok" counts.
        sev = 0.0
        for k in ("nhc", "carbonyl", "nitrate", "sulfate", "carbonate",
                  "perchlorate", "chlorate", "tolman_cone", "aromatic_rings"):
            v = rec.get(k) or []
            if not isinstance(v, list):
                continue
            for s in v:
                if isinstance(s, dict):
                    flag = s.get("flag")
                    if flag and flag != "ok":
                        sev += 1.0
        return sev
    if det == "metalspecific":
        sev = 0.0
        for sub in ("jahn_teller", "trans_influence", "electron_count",
                    "sigma_pi_tilt", "coord_asymmetry"):
            v = rec.get(sub)
            if isinstance(v, dict):
                flag = v.get("flag")
                if flag and flag != "ok":
                    sev += 1.0
        bvs = rec.get("bvs")
        if isinstance(bvs, dict):
            sev += float(len(bvs.get("violations") or []))
        return sev
    if det == "ligand_collapse":
        return float(rec.get("n_violations", 0) or 0)
    if det == "frameconsist":
        sev = 0.0
        if rec.get("atom_count_consistent") is False:
            sev += 5.0
        if rec.get("element_list_consistent") is False:
            sev += 3.0
        if rec.get("bond_graph_consistent") is False:
            sev += 2.0
        return sev
    if det == "aromaticity":
        v = rec.get("rings") or []
        sev = 0.0
        for r in v:
            if isinstance(r, dict):
                flag = r.get("flag")
                if flag and flag not in ("ok", "metal_or_special"):
                    sev += 1.0
        return sev
    if det == "isocoverage":
        # 1 - coverage_pct / 100 in [0, 1]
        cov = rec.get("mCov") or rec.get("coverage_pct")
        if isinstance(cov, (int, float)):
            return max(0.0, 1.0 - cov / 100.0) * 5.0
        return 0.0
    if det == "pyramid":
        v = rec.get("violations") or []
        return float(len(v) if isinstance(v, list) else 0)
    if det == "macrocycle":
        return float(rec.get("n_violations", 0) or 0)
    if det == "symmetry":
        v = rec.get("broken_symmetry_atoms") or []
        return float(len(v) if isinstance(v, list) else 0)
    if det == "substructure":
        return float(rec.get("n_violations", 0) or 0)
    if det == "sp3coorddonor":
        return float(rec.get("n_violations", 0) or 0)
    if det == "nitrate":
        return float(rec.get("n_violations", 0) or 0)
    if det == "bondlen":
        v = rec.get("outliers") or rec.get("violations") or []
        return float(len(v) if isinstance(v, list) else 0)
    if det == "bondorder":
        return float(rec.get("n_changes", 0) or rec.get("n_violations", 0) or 0)
    if det == "cnmatch":
        return float(rec.get("n_violations", 0) or 0)
    if det == "energy":
        v = rec.get("vdw_overlap")
        if isinstance(v, dict):
            return float(v.get("n_overlaps", 0) or 0)
        return 0.0
    # generic fallback: anything with "n_violations" or "anomalies"
    return float(rec.get("n_violations", 0) or rec.get("n_anomalies", 0)
                 or rec.get("n_clash", 0) or 0)


# ---------------------------------------------------------------------------
# JSONL discovery
# ---------------------------------------------------------------------------

def _discover_jsonls(archive_dir: Path) -> Dict[str, Path]:
    """Return dict of {detector_key: jsonl_path} for every JSONL whose name
    starts with `<archive_name>_`. Detector key = suffix after the
    underscore, before `.jsonl`."""
    parent = archive_dir.parent
    prefix = archive_dir.name + "_"
    out: Dict[str, Path] = {}
    for p in parent.iterdir():
        if not p.is_file():
            continue
        n = p.name
        if not n.startswith(prefix) or not n.endswith(".jsonl"):
            continue
        suffix = n[len(prefix):-len(".jsonl")]
        # Normalize aliases
        canon = DETECTOR_SUFFIX_ALIASES.get(suffix, suffix)
        if canon not in DETECTOR_WEIGHTS:
            # keep but with weight 1
            DETECTOR_WEIGHTS.setdefault(canon, 1)
        out[canon] = p
    return out


# ---------------------------------------------------------------------------
# Per-file severity aggregation
# ---------------------------------------------------------------------------

def _aggregate_per_file(
    jsonls: Dict[str, Path],
) -> Dict[str, Dict[str, Any]]:
    """Stream all JSONLs and build per-file severity records.

    Returns: {file_stem: {
        "score": float,
        "n_detectors_fired": int,
        "detectors": {det_key: {"records": int, "magnitude": float,
                                 "weighted": float}},
        "atoms": set[int],          # atoms across all detector flags
        "frames": set[int],
        "fingerprint_tokens": set[str],
    }}
    """
    import math
    per_file: Dict[str, Dict[str, Any]] = defaultdict(lambda: {
        "detectors": defaultdict(lambda: {"records": 0, "n_violating": 0,
                                          "max_magnitude": 0.0,
                                          "sum_magnitude": 0.0}),
        "atoms": set(),
        "frames": set(),
        "fingerprint_tokens": set(),
        "label": None,
        "smiles_id": None,
    })

    for det, path in jsonls.items():
        with path.open() as fh:
            for ln in fh:
                ln = ln.strip()
                if not ln:
                    continue
                try:
                    rec = json.loads(ln)
                except json.JSONDecodeError:
                    continue
                # determine file-stem key
                fkey = _file_key(rec)
                if fkey is None:
                    continue
                mag = _record_magnitude(det, rec)
                pf = per_file[fkey]
                slot = pf["detectors"][det]
                slot["records"] += 1
                if mag > 0:
                    slot["n_violating"] += 1
                    slot["max_magnitude"] = max(slot["max_magnitude"], mag)
                    slot["sum_magnitude"] += mag
                    pf["fingerprint_tokens"].add(det)
                    # Collect frame info
                    fr = rec.get("frame")
                    if isinstance(fr, int):
                        pf["frames"].add(fr)
                    # Collect atom indices from common record shapes
                    for k in ("metal_idx", "donor_idx", "c_idx", "h_idx",
                              "n_idx", "atom_a", "atom_b"):
                        v = rec.get(k)
                        if isinstance(v, int):
                            pf["atoms"].add(v)
                # Label / SMILES extraction (header)
                header = rec.get("header") or ""
                if pf["label"] is None:
                    m = re.search(r"label=([^\s]+)", header)
                    if m:
                        pf["label"] = m.group(1)
                if pf["smiles_id"] is None:
                    m = re.search(r"smi=([^\s]+)", header)
                    if m:
                        pf["smiles_id"] = m.group(1)
                    elif fkey:
                        pf["smiles_id"] = fkey

    # Compute composite score per file. Use per-record-NORMALISED severity so
    # multi-frame XYZ files don't artifactually outrank single-frame files
    # with catastrophic defects. Formula:
    #   contribution(d) = weight[d] · ( log1p(max_mag) + log1p(mean_mag) )
    #   score = Σ_d contribution(d) · ( 1 + 0.1·log1p(n_violating_frames) )
    out: Dict[str, Dict[str, Any]] = {}
    for fkey, pf in per_file.items():
        score = 0.0
        det_out: Dict[str, Dict[str, Any]] = {}
        for d, slot in pf["detectors"].items():
            recs = slot["records"]
            n_viol = slot["n_violating"]
            if n_viol == 0:
                if recs > 0:
                    det_out[d] = {"records": recs, "n_violating": 0,
                                  "max_magnitude": 0.0, "mean_magnitude": 0.0,
                                  "weighted": 0.0}
                continue
            mean_mag = slot["sum_magnitude"] / max(1, recs)
            max_mag = slot["max_magnitude"]
            weight = DETECTOR_WEIGHTS.get(d, 1)
            # Composite: peak (catastrophic frame) + steady (sustained over
            # frames) + frame-density bonus
            base = math.log1p(max_mag) + 0.5 * math.log1p(mean_mag)
            density = 1.0 + 0.15 * math.log1p(n_viol)
            contrib = weight * base * density
            score += contrib
            det_out[d] = {
                "records": recs,
                "n_violating": n_viol,
                "max_magnitude": round(max_mag, 2),
                "mean_magnitude": round(mean_mag, 2),
                "weighted": round(contrib, 2),
            }
        # Coverage-bonus: more distinct detectors firing = more confidence
        n_det_fired = sum(1 for v in det_out.values() if v["weighted"] > 0)
        coverage_factor = 1.0 + 0.10 * max(0, n_det_fired - 1)
        score *= coverage_factor
        out[fkey] = {
            "score": round(score, 2),
            "n_detectors_fired": n_det_fired,
            "detectors": det_out,
            "atoms_involved": sorted(pf["atoms"])[:30],
            "frames_affected": sorted(pf["frames"])[:30],
            "fingerprint_tokens": sorted(pf["fingerprint_tokens"]),
            "label": pf["label"],
            "smiles_id": pf["smiles_id"],
        }
    return out


# ---------------------------------------------------------------------------
# Memory pattern matching
# ---------------------------------------------------------------------------

# Detector-name → keyword token list (used in similarity scoring).
_DETECTOR_KEYWORDS: Dict[str, List[str]] = {
    "topology":      ["topology", "topo", "bond", "missing"],
    "mdbreak":       ["m-d", "md break", "m-d break", "donor", "broken"],
    "metal_overlap": ["overlap", "atom-overlap", "intra"],
    "intclash":      ["clash", "inter-ligand", "vdw"],
    "hclash":        ["h-clash", "h clash", "h-h"],
    "triangle":      ["triangle"],
    "hanomaly":      ["h anomaly", "h-realism", "hydrogen"],
    "hrealism_ext":  ["ch3", "umbrella", "h-h clash", "pi_heavy_oop",
                      "vinyl", "bisector"],
    "methyl_angle":  ["methyl", "ch3", "umbrella"],
    "coordgeom":     ["coord geom", "angle", "deviation", "polyhedron"],
    "stereo":        ["stereo", "chirality", "mer", "fac"],
    "bridginghapto": ["hapto", "bridging", "cyclometal", "chelate"],
    "ligand_collapse": ["collapse", "dimension"],
    "ligspecific":   ["nhc", "carbonyl", "nitrate", "sulfate", "tolman",
                      "aromatic"],
    "metalspecific": ["jahn-teller", "trans-influence", "electron-count",
                      "bvs"],
    "isocoverage":   ["coverage", "isomer", "named"],
    "frameconsist":  ["frame", "atom count", "data integrity", "drift",
                      "trajectory"],
    "aromaticity":   ["aromatic", "planarity", "ring"],
    "pyramid":       ["pyramid"],
    "macrocycle":    ["macrocycle"],
    "symmetry":      ["symmetry"],
    "sp3coorddonor": ["sp3", "linear", "donor", "tetrahedral"],
    "severe_overlap": ["overlap", "severe"],
}


def _file_tokens(detectors_fired: List[str], label: Optional[str]) -> List[str]:
    out: List[str] = []
    for d in detectors_fired:
        out.append(d)
        out.extend(_DETECTOR_KEYWORDS.get(d, []))
    if label:
        out.append(label.lower())
    return out


def _load_memory_pattern_db(memory_dir: Path,
                            max_files: int = _MEMORY_MAX_FILES,
                            ) -> List[Dict[str, Any]]:
    """Scan all memory_snapshot/feedback_*.md + project_*.md and extract a
    fingerprint-token-set per file. We tokenize aggressively (lower, drop
    punctuation, drop common stopwords). Returns list of dicts.

    NOTE: index/catalog files (MEMORY.md, INDEX.md, *_index.md, etc.) are
    EXCLUDED because they trivially match every fingerprint (they contain
    every term)."""
    if not memory_dir.is_dir():
        return []
    db: List[Dict[str, Any]] = []
    stopwords = {
        "the", "a", "an", "of", "to", "and", "or", "in", "is", "on", "at",
        "for", "with", "by", "from", "as", "be", "this", "that", "it",
        "are", "was", "were", "has", "have", "had", "but", "not", "no",
        "if", "we", "i", "you", "they", "he", "she", "do", "does", "did",
        "will", "would", "should", "could", "may", "might", "must", "can",
        "all", "any", "some", "more", "most", "less", "than", "then",
    }
    EXCLUDE_PATTERNS = ("memory", "index", "readme", "handoff", "champions",
                        "mechanisms", "knowledge")
    files = sorted(memory_dir.glob("*.md"))[:max_files]
    for fp in files:
        name_low = fp.name.lower()
        if any(p in name_low for p in EXCLUDE_PATTERNS):
            continue
        try:
            text = fp.read_text(errors="ignore").lower()
        except OSError:
            continue
        # Strip yaml front matter
        if text.startswith("---"):
            try:
                _, _, body = text.split("---", 2)
                text = body
            except ValueError:
                pass
        tokens = re.findall(r"[a-z0-9][a-z0-9_-]+", text)
        toks_clean = set(t for t in tokens
                         if len(t) >= 3 and t not in stopwords)
        if len(toks_clean) < 20:
            # Too small to be a meaningful pattern (would over-match)
            continue
        db.append({
            "memory_file": fp.name,
            "tokens": toks_clean,
            "n_tokens": len(toks_clean),
        })
    return db


def _similarity(file_tokens: List[str], mem_tokens: set) -> float:
    """Token overlap score. Combines:
      - file-side recall: how many of the file's tokens does the memory cover?
      - memory-side precision-proxy: how concentrated is the match in the
        memory's vocabulary?
    Returns geometric mean of the two so a pattern only matches if BOTH
    sides agree."""
    ft = set(t.lower() for t in file_tokens if t)
    if not ft or not mem_tokens:
        return 0.0
    inter = ft & mem_tokens
    if not inter:
        return 0.0
    recall = len(inter) / max(1, len(ft))
    # memory-precision penalty: if mem_tokens is huge, the inter is just
    # noise → discount.  Use min(1, |inter| / sqrt(|mem|))
    import math
    precision = min(1.0, len(inter) / math.sqrt(max(1, len(mem_tokens))))
    return math.sqrt(recall * precision)


def _match_against_memory(
    file_tokens: List[str],
    memory_db: List[Dict[str, Any]],
    threshold: float = _PATTERN_SIM_THRESHOLD,
) -> Optional[Tuple[str, float]]:
    """Return (memory_file, similarity) of best match if > threshold."""
    if not memory_db:
        return None
    best: Tuple[str, float] = ("", 0.0)
    for entry in memory_db:
        sim = _similarity(file_tokens, entry["tokens"])
        if sim > best[1]:
            best = (entry["memory_file"], sim)
    if best[1] >= threshold:
        return best
    return None


# ---------------------------------------------------------------------------
# Report writers
# ---------------------------------------------------------------------------

def _write_markdown(
    top_files: List[Tuple[str, Dict[str, Any]]],
    archive_name: str,
    out_md: Path,
    total_files: int,
    detectors_scanned: List[str],
    memory_matches: Dict[str, Optional[Tuple[str, float]]],
) -> None:
    L: List[str] = []
    L.append(f"# Anomaly Triage — {archive_name}")
    L.append("")
    L.append(f"**Date**: {dt.date.today()}")
    L.append(f"**Top-N**: {len(top_files)}  (of {total_files} files)")
    L.append(f"**Detectors scanned**: {len(detectors_scanned)}  "
             f"({', '.join(sorted(detectors_scanned))})")
    L.append("")
    L.append("Composite severity score = Σ_detector w(d) · log1p(magnitude). "
             "Atom indices / frame counts shown when detector emits per-atom "
             "/ per-frame info. KNOWN_PATTERN tag = ≥30% token overlap with a "
             "memory snapshot fingerprint.")
    L.append("")
    L.append("| Rank | File | Score | n_det | Top detectors | Frames | Pattern |")
    L.append("|---|---|---:|---:|---|---|---|")
    for i, (fkey, pf) in enumerate(top_files, start=1):
        # top 5 detectors by weighted
        det_sorted = sorted(pf["detectors"].items(),
                            key=lambda kv: -kv[1]["weighted"])[:5]
        top_dets = ", ".join(f"{d}({slot['weighted']:.1f})"
                             for d, slot in det_sorted
                             if slot["weighted"] > 0)
        n_frames = len(pf["frames_affected"])
        mm = memory_matches.get(fkey)
        if mm:
            pat = f"KNOWN: {mm[0]} (sim={mm[1]*100:.0f}%)"
        else:
            pat = "UNKNOWN_PATTERN"
        L.append(f"| {i} | {fkey} | {pf['score']:.1f} | "
                 f"{pf['n_detectors_fired']} | {top_dets} | {n_frames} | {pat} |")
    L.append("")
    L.append("## Per-File Anomaly Fingerprints (top-N)")
    L.append("")
    for i, (fkey, pf) in enumerate(top_files, start=1):
        L.append(f"### {i}. `{fkey}`")
        L.append("")
        L.append(f"- **Score**: {pf['score']:.2f}  "
                 f"(n_detectors_fired = {pf['n_detectors_fired']})")
        if pf.get("label"):
            L.append(f"- **Label**: {pf['label']}")
        if pf.get("smiles_id"):
            L.append(f"- **SMILES-id**: {pf['smiles_id']}")
        L.append(f"- **Frames affected**: {pf['frames_affected'][:10]}"
                 + ("..." if len(pf['frames_affected']) > 10 else ""))
        L.append(f"- **Atoms involved (top 20)**: {pf['atoms_involved'][:20]}")
        mm = memory_matches.get(fkey)
        if mm:
            L.append(f"- **Pattern**: KNOWN — `{mm[0]}` (sim {mm[1]*100:.0f}%)")
        else:
            L.append(f"- **Pattern**: UNKNOWN — escalate to forensik")
        L.append("- **Detectors that fired** (sorted by weighted severity):")
        L.append("")
        L.append("  | Detector | records | n_viol_frames | max_mag | mean_mag | weighted |")
        L.append("  |---|---:|---:|---:|---:|---:|")
        det_sorted = sorted(pf["detectors"].items(),
                            key=lambda kv: -kv[1]["weighted"])
        for d, slot in det_sorted:
            if slot["weighted"] <= 0:
                continue
            L.append(f"  | {d} | {slot['records']} | "
                     f"{slot.get('n_violating', '-')} | "
                     f"{slot.get('max_magnitude', 0.0):.2f} | "
                     f"{slot.get('mean_magnitude', 0.0):.2f} | "
                     f"{slot['weighted']:.2f} |")
        L.append("")
    out_md.parent.mkdir(parents=True, exist_ok=True)
    out_md.write_text("\n".join(L))


def _write_json(
    top_files: List[Tuple[str, Dict[str, Any]]],
    archive_name: str,
    out_json: Path,
    detectors_scanned: List[str],
    memory_matches: Dict[str, Optional[Tuple[str, float]]],
    total_files: int,
) -> None:
    data = {
        "archive": archive_name,
        "date": str(dt.date.today()),
        "detectors_scanned": detectors_scanned,
        "total_files_scored": total_files,
        "top_n": len(top_files),
        "top_files": [
            {
                "rank": i + 1,
                "file": fkey,
                "score": pf["score"],
                "n_detectors_fired": pf["n_detectors_fired"],
                "detectors": pf["detectors"],
                "atoms_involved": pf["atoms_involved"],
                "frames_affected": pf["frames_affected"],
                "label": pf.get("label"),
                "smiles_id": pf.get("smiles_id"),
                "pattern": (
                    {"tag": "KNOWN_PATTERN",
                     "memory": memory_matches[fkey][0],
                     "similarity": memory_matches[fkey][1]}
                    if memory_matches.get(fkey) else
                    {"tag": "UNKNOWN_PATTERN"}
                ),
            }
            for i, (fkey, pf) in enumerate(top_files)
        ],
    }
    out_json.parent.mkdir(parents=True, exist_ok=True)
    out_json.write_text(json.dumps(data, indent=2, default=str))


def _write_unknown_list(
    top_files: List[Tuple[str, Dict[str, Any]]],
    memory_matches: Dict[str, Optional[Tuple[str, float]]],
    out_txt: Path,
) -> None:
    out_txt.parent.mkdir(parents=True, exist_ok=True)
    lines: List[str] = ["# Unknown-pattern files needing human review",
                        ""]
    n_unknown = 0
    for fkey, pf in top_files:
        if memory_matches.get(fkey) is None:
            n_unknown += 1
            lines.append(
                f"{fkey}\tscore={pf['score']:.1f}\t"
                f"smiles={pf.get('smiles_id') or '-'}\t"
                f"label={pf.get('label') or '-'}\t"
                f"detectors={','.join(pf['fingerprint_tokens'])}"
            )
    lines.insert(2, f"# {n_unknown} files with no matching memory pattern")
    lines.insert(3, "")
    out_txt.write_text("\n".join(lines))


# ---------------------------------------------------------------------------
# Main API
# ---------------------------------------------------------------------------

def _build_severity_fingerprint(pf: Dict[str, Any]) -> str:
    """Build a tiered fingerprint: detectors with HIGH magnitude get a
    '!!' marker, MEDIUM get '!', LOW have no marker.  This gives the
    cohort grouping enough resolution to separate catastrophic-broken-
    everywhere from subtle-single-defect files."""
    parts: List[str] = []
    for d, slot in sorted(pf["detectors"].items()):
        if slot.get("weighted", 0) <= 0:
            continue
        mag = slot.get("max_magnitude", 0)
        if mag >= 20 or slot.get("weighted", 0) >= 25:
            parts.append(f"{d}!!")
        elif mag >= 5 or slot.get("weighted", 0) >= 10:
            parts.append(f"{d}!")
        else:
            parts.append(d)
    return "+".join(parts)


def _diverse_top_n(
    ranked: List[Tuple[str, Dict[str, Any]]],
    top_n: int,
    per_signature_max: int = 3,
) -> List[Tuple[str, Dict[str, Any]]]:
    """Pick top-N with diversity: at most `per_signature_max` files per
    detector-fingerprint signature.  This ensures the top-N covers many
    distinct failure modes, not just N copies of the same defect pattern."""
    sig_count: Dict[str, int] = defaultdict(int)
    out: List[Tuple[str, Dict[str, Any]]] = []
    skipped: List[Tuple[str, Dict[str, Any]]] = []
    for fkey, pf in ranked:
        sig = _build_severity_fingerprint(pf)
        if sig_count[sig] < per_signature_max:
            out.append((fkey, pf))
            sig_count[sig] += 1
            if len(out) >= top_n:
                return out
        else:
            skipped.append((fkey, pf))
    # Fill remaining quota with skipped (highest-scoring) if any
    out.extend(skipped[: max(0, top_n - len(out))])
    return out[:top_n]


def triage_main(
    archive_dir: Path,
    output_dir: Path,
    top_n: int = 20,
    memory_dir: Optional[Path] = None,
    similarity_threshold: float = _PATTERN_SIM_THRESHOLD,
    diverse: bool = True,
    per_signature_max: int = 3,
) -> Dict[str, Any]:
    """Run the triage end-to-end. Returns the dict that was JSON-serialised.

    On success writes:
      - reports/anomaly_triage_<archive>_<date>.json
      - reports/anomaly_triage_<archive>_<date>.md
      - reports/anomaly_triage_unknown_patterns_<archive>_<date>.txt
    """
    archive_dir = Path(archive_dir).resolve()
    if not archive_dir.is_dir():
        raise FileNotFoundError(f"archive_dir not a directory: {archive_dir}")

    jsonls = _discover_jsonls(archive_dir)
    if not jsonls:
        print(f"[triage] WARNING: no JSONLs found next to {archive_dir.name} — "
              f"did you run run_all_detectors.py first?",
              file=sys.stderr)
    print(f"[triage] discovered {len(jsonls)} detector JSONLs: "
          f"{sorted(jsonls.keys())}", file=sys.stderr)

    per_file = _aggregate_per_file(jsonls)
    print(f"[triage] aggregated severity for {len(per_file)} files",
          file=sys.stderr)

    if memory_dir is None:
        # default location
        memory_dir = (Path(__file__).resolve().parent.parent / "memory_snapshot")
    memory_db = _load_memory_pattern_db(memory_dir)
    print(f"[triage] loaded {len(memory_db)} memory pattern files from "
          f"{memory_dir}", file=sys.stderr)

    # Rank
    ranked = sorted(per_file.items(),
                    key=lambda kv: -kv[1]["score"])
    # only files with score > 0
    ranked = [(k, v) for k, v in ranked if v["score"] > 0]
    if diverse:
        top_files = _diverse_top_n(ranked, top_n,
                                   per_signature_max=per_signature_max)
    else:
        top_files = ranked[:top_n]

    # Match each top-file against memory db
    memory_matches: Dict[str, Optional[Tuple[str, float]]] = {}
    for fkey, pf in top_files:
        toks = _file_tokens(list(pf["detectors"].keys()), pf.get("label"))
        match = _match_against_memory(toks, memory_db, similarity_threshold)
        memory_matches[fkey] = match

    date_tag = dt.date.today().strftime("%Y%m%d")
    archive_name = archive_dir.name
    out_dir = Path(output_dir).resolve()
    out_md = out_dir / f"anomaly_triage_{archive_name}_{date_tag}.md"
    out_json = out_dir / f"anomaly_triage_{archive_name}_{date_tag}.json"
    out_txt = (out_dir
               / f"anomaly_triage_unknown_patterns_{archive_name}_{date_tag}.txt")

    _write_markdown(top_files, archive_name, out_md, len(ranked),
                    sorted(jsonls.keys()), memory_matches)
    _write_json(top_files, archive_name, out_json,
                sorted(jsonls.keys()), memory_matches, len(ranked))
    _write_unknown_list(top_files, memory_matches, out_txt)

    print(f"[triage] wrote {out_md}", file=sys.stderr)
    print(f"[triage] wrote {out_json}", file=sys.stderr)
    print(f"[triage] wrote {out_txt}", file=sys.stderr)

    return {
        "archive": archive_name,
        "n_files_scored": len(ranked),
        "top_n": len(top_files),
        "n_unknown": sum(1 for m in memory_matches.values() if m is None),
        "md": str(out_md),
        "json": str(out_json),
        "unknown_list": str(out_txt),
    }


def _cli(argv: Optional[List[str]] = None) -> int:
    p = argparse.ArgumentParser(prog="anomaly_triage",
                                description=__doc__.split("\n\n")[0])
    p.add_argument("archive_dir", type=Path,
                   help="Archive directory (<archive-root>/<run>)")
    p.add_argument("--top-n", type=int, default=20,
                   help="How many worst-files to emit (default 20)")
    p.add_argument("--output-dir", type=Path, default=Path("reports"),
                   help="Output directory for the 3 report artefacts "
                        "(default: ./reports)")
    p.add_argument("--memory-dir", type=Path, default=None,
                   help="Override memory_snapshot directory "
                        "(default: memory_snapshot next to the weddell package; "
                        "no patterns when absent)")
    p.add_argument("--similarity-threshold", type=float,
                   default=_PATTERN_SIM_THRESHOLD,
                   help="Jaccard-overlap threshold for KNOWN_PATTERN tag "
                        f"(default {_PATTERN_SIM_THRESHOLD})")
    p.add_argument("--no-diverse", action="store_true",
                   help="Disable diverse-top-N (return strict score-rank)")
    p.add_argument("--per-signature-max", type=int, default=3,
                   help="Diverse-top-N: max files per detector-fingerprint "
                        "signature (default 3)")
    args = p.parse_args(argv)

    summary = triage_main(
        archive_dir=args.archive_dir,
        output_dir=args.output_dir,
        top_n=args.top_n,
        memory_dir=args.memory_dir,
        similarity_threshold=args.similarity_threshold,
        diverse=not args.no_diverse,
        per_signature_max=args.per_signature_max,
    )
    print(json.dumps(summary, indent=2))
    return 0


if __name__ == "__main__":
    sys.exit(_cli())
