#!/usr/bin/env python3
"""
agent_readable_report.py — Build AI/agent-friendly Markdown reports
====================================================================

Aggregates the JSON / CSV / MD artefacts written by the other detector
scripts into ONE structured Markdown report optimized for LLM-/agent-parsing.

Three report-modes:
  1) per-commit   : summarises one archive (results/per_commit/<name>/...)
  2) per-smiles   : drills into one structure (results/per_smiles/<id>/...)
  3) cross-commit : ranks N archives against each other
                    (results/cross_commit/per_class_metric_ranks.csv +
                     win_count_summary.md)

CLI examples
------------
    # per-commit
    python scripts/agent_readable_report.py --commit <run> \\
        --results-dir results --output results/per_commit/<run>/agent_report.md

    # per-smiles
    python scripts/agent_readable_report.py --smiles-id <smiles-id> \\
        --commit <run> --results-dir results \\
        --output results/per_smiles/<smiles-id>/agent_report.md

    # cross-commit
    python scripts/agent_readable_report.py --cross-commit \\
        --commits <run-A> <run-B> <run-C> --results-dir results \\
        --output results/cross_commit/agent_comparison.md

``--results-dir`` is required.  Archive directories are looked up next to it
(``<results-dir>/../<archive-name>``) or under ``WEDDELL_POOLS_DIR``.

AI-readable design choices
--------------------------
* TL;DR with 5-10 bullet-points at the very top of every report
* Hierarchical sections (H1 -> H2 -> H3) with anchors {#anchor}
* Tables for all numerical data (consistent columns, units in headers)
* Cross-references via [See Section X](#anchor)
* 3-decimal-place number formatting for floats; integers untouched
* Units annotated in column headers (Å, °, %, kcal/mol)
* Schema vs aggregate.json: this tool is READ-ONLY.  The aggregate tools
  produce all_metrics.json + per_smiles_compare.csv + top_problem_atoms.md +
  csd_vs_delfin_diff.md + substructure_patterns.md + fragment_clusters.md +
  csd_rmsd_best_isomer.csv.  This tool re-projects them into a single,
  hierarchical, AI-grokkable Markdown surface.
"""

from __future__ import annotations

import argparse
import csv
import json
import re
import sys
from collections import defaultdict
from pathlib import Path

from delfin.weddell import _config
from typing import Any

# Code-location attribution: best-effort import; if helper or YAML missing,
# the report still works and the "Likely Code Location" column is left blank.
try:
    from code_hint_lookup import (  # type: ignore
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

# ---------------------------------------------------------------------------
# Defaults / paths
# ---------------------------------------------------------------------------

DEFAULT_QF_ROOT = Path(_config.pools_dir()) if _config.pools_dir() else None
DEFAULT_RESULTS = None            # --results-dir is required
DEFAULT_XYZ_ARCHIVE = DEFAULT_QF_ROOT

# Detector JSONL suffix -> human label.  Used to compute per-detector coverage
# (distinct file paths recorded in the JSONL) against the archive's actual
# *.xyz count.  Detectors below the threshold are reported as "coverage X%"
# rather than crashing the report.
DETECTOR_JSONL_SUFFIXES = [
    "topology", "aromaticity", "bondlen", "bondorder", "bridginghapto",
    "cnmatch", "confanalysis", "coordgeom", "energy", "failuremode",
    "hanomaly", "hclash", "hrealism_ext", "intclash", "isocoverage",
    "ligspecific", "macrocycle", "mdbreak", "metalspecific", "pyramid",
    "stereo", "substructure", "symmetry", "triangle",
]


def resolve_archive_dir(commit: str, all_metrics: dict | None,
                        qf_root: Path | None = DEFAULT_QF_ROOT) -> Path | None:
    """Resolve the on-disk archive directory for a commit.

    Tries (in order):
      1. all_metrics['archive'] interpreted relative to qf_root
      2. all_metrics['archive'] as absolute path
      3. qf_root / commit
      4. qf_root / all_metrics['archive_name']
    ``qf_root`` is the archive root (``WEDDELL_POOLS_DIR`` by default); the
    root-relative candidates are skipped when it is None.
    Returns the first existing directory or None.
    """
    cands: list[Path] = []
    if all_metrics:
        a = all_metrics.get("archive")
        if a:
            if qf_root is not None:
                cands.append(qf_root / a)
            cands.append(Path(a))
        an = all_metrics.get("archive_name")
        if an and qf_root is not None:
            cands.append(qf_root / an)
    if qf_root is not None:
        cands.append(qf_root / commit)
    for c in cands:
        try:
            if c.is_dir():
                return c
        except Exception:
            continue
    return None


def count_xyz_files(archive_dir: Path) -> int:
    """Count *.xyz files in the archive directory (non-recursive)."""
    try:
        return sum(1 for _ in archive_dir.glob("*.xyz"))
    except Exception:
        return 0


def detector_jsonl_path(archive_dir: Path, suffix: str) -> Path:
    """Return the sibling JSONL path for a detector suffix.

    Pattern: <archive-root>/<archive_name>_<suffix>.jsonl
    """
    return archive_dir.parent / f"{archive_dir.name}_{suffix}.jsonl"


def detector_coverage(archive_dir: Path,
                      suffixes: list[str] = DETECTOR_JSONL_SUFFIXES,
                      ) -> dict[str, dict]:
    """Compute per-detector distinct-file coverage from sibling JSONLs.

    Returns {suffix: {'n_files': int, 'n_records': int, 'present': bool}}.
    Detectors with no JSONL on disk are still reported (present=False) so the
    report can flag them.  Read-only on inputs.
    """
    out: dict[str, dict] = {}
    for suf in suffixes:
        p = detector_jsonl_path(archive_dir, suf)
        info = {"n_files": 0, "n_records": 0, "present": p.is_file()}
        if info["present"]:
            seen: set[str] = set()
            n_rec = 0
            try:
                with p.open("r", encoding="utf-8") as fh:
                    for ln in fh:
                        if not ln.strip():
                            continue
                        n_rec += 1
                        try:
                            r = json.loads(ln)
                        except Exception:
                            continue
                        for k in ("file", "xyz", "path", "filename", "xyz_path"):
                            v = r.get(k) if isinstance(r, dict) else None
                            if v:
                                seen.add(str(v))
                                break
            except Exception as e:
                print(f"[WARN] could not read {p}: {e}", file=sys.stderr)
            info["n_files"] = len(seen)
            info["n_records"] = n_rec
        out[suf] = info
    return out

# ---------------------------------------------------------------------------
# Number / string helpers
# ---------------------------------------------------------------------------

def fmt(v: Any, digits: int = 3) -> str:
    """Consistent number formatting, returns '-' for missing."""
    if v is None or v == "" or v == "nan":
        return "-"
    if isinstance(v, bool):
        return "yes" if v else "no"
    if isinstance(v, int):
        return str(v)
    if isinstance(v, float):
        if v != v:  # NaN
            return "-"
        if v == 0:
            return "0"
        if abs(v) >= 1e6 or (0 < abs(v) < 10 ** -digits):
            return f"{v:.3g}"
        return f"{v:.{digits}f}"
    return str(v)


def safe_pct(n: float | int | None) -> str:
    if n is None:
        return "-"
    try:
        return f"{float(n):.1f}"
    except Exception:
        return str(n)


def slug(s: str) -> str:
    return re.sub(r"[^a-z0-9]+", "-", s.lower()).strip("-")


# ---------------------------------------------------------------------------
# Data loaders
# ---------------------------------------------------------------------------

def load_json(p: Path) -> dict | None:
    if not p.is_file():
        return None
    try:
        return json.loads(p.read_text())
    except Exception as e:
        print(f"[WARN] could not parse {p}: {e}", file=sys.stderr)
        return None


def load_csv(p: Path) -> list[dict]:
    if not p.is_file():
        return []
    rows: list[dict] = []
    with p.open() as fh:
        # skip leading "# ..." header lines
        first_data_line: list[str] = []
        for raw in fh:
            if raw.startswith("#"):
                continue
            first_data_line.append(raw)
            break
        rest = fh.read()
        from io import StringIO
        text = "".join(first_data_line) + rest
        if not text.strip():
            return []
        for r in csv.DictReader(StringIO(text)):
            rows.append(r)
    return rows


def load_text(p: Path) -> str:
    return p.read_text() if p.is_file() else ""


# ---------------------------------------------------------------------------
# PER-COMMIT REPORT
# ---------------------------------------------------------------------------

KEY_METRICS_ORDER = [
    ("topo_pct_match", "Topology pct_match", "%"),
    ("topo_iso_score", "Topology iso_score", ""),
    ("topo_M_L_intactness", "M-L intactness", ""),
    ("topo_n_detached", "Detached donors / file", ""),
    ("md_break_pct_files", "MD-break pct files", "%"),
    ("h_clash_pct_files", "H-clash pct files", "%"),
    ("h_clash_per_1k_h", "H-clashes / 1k H", ""),
    ("tri_pct_files", "Triangle-H pct files", "%"),
    ("inter_pct_files", "Inter-lig clash pct files", "%"),
    ("coord_pct_files", "Coord-angle viol pct files", "%"),
    ("coord_mean_dev", "Coord-angle mean dev", "°"),
    ("cn_pct_fully_intact", "CN fully intact", "%"),
    ("cn_mean_intactness", "CN mean intactness", ""),
    ("bondlen_pct_outliers", "Bond-length outlier pct", "%"),
    ("vdw_n_clashes_per_frame", "VdW clashes / frame", ""),
    ("pi_planar_n_viol_per_frame", "π-planar viol / frame", ""),
    ("poly_mean_dev_mean", "Polyhedron mean dev", "°"),
    ("cshm_mean_mean", "CShM mean", ""),
    ("bvs_n_viol_pct_frames_viol", "BVS viol pct frames", "%"),
    ("hapto_count_n_viol_pct_frames_viol", "Hapto-count viol pct", "%"),
    ("hapto_geom_n_viol_pct_frames_viol", "Hapto-geom viol pct", "%"),
    ("stereo_pct_consistent", "Stereo consistent", "%"),
    ("funcgrp_n_bond_viol_per_frame", "FG bond viol / frame", ""),
    ("funcgrp_n_angle_viol_per_frame", "FG angle viol / frame", ""),
    ("F3_bond_n_viol_per_frame", "F3 bond viol / frame", ""),
    ("F3_angle_n_viol_per_frame", "F3 angle viol / frame", ""),
    ("F19_h_td_n_viol_per_frame", "F19 H-tet viol / frame", ""),
    ("F20_h_planar_n_viol_per_frame", "F20 H-planar viol / frame", ""),
    ("F23_funcgrp_geom_n_viol_per_frame", "F23 FG-geom viol / frame", ""),
    ("F24_amide_n_viol_per_frame", "F24 amide viol / frame", ""),
    ("F25_sp3N_pyr_n_viol_per_frame", "F25 sp3-N pyr viol / frame", ""),
    ("lig_pct_realistic", "Ligand-realistic pct", "%"),
]


def parse_csd_rmsd_csv(p: Path) -> dict:
    """Parse csd_rmsd_best_isomer.csv (3 # comment lines + CSV)."""
    if not p.is_file():
        return {}
    out = {"rows": [], "header_meta": {}}
    text = p.read_text().splitlines()
    for ln in text:
        if ln.startswith("#"):
            # examples:
            #  # csd_rmsd_best_isomer  commit=<run>
            #  # n_refcodes=14  n_matched=13  median_rmsd=0.8516  mean_rmsd=1.0708
            #  # <0.3A=1 (8%)  <0.5A=3 (23%)  <1.0A=8 (62%)
            for m in re.finditer(r"(\w+)=([0-9A-Za-z\-_.]+)", ln):
                out["header_meta"][m.group(1)] = m.group(2)
            for m in re.finditer(r"<([0-9.]+)A=(\d+)\s*\((\d+)%\)", ln):
                out["header_meta"][f"lt_{m.group(1)}A"] = (
                    int(m.group(2)),
                    int(m.group(3)),
                )
        else:
            break
    rows = load_csv(p)
    out["rows"] = rows
    return out


def write_per_commit_report(commit: str, results_dir: Path, output: Path) -> None:
    cdir = results_dir / "per_commit" / commit
    if not cdir.is_dir():
        sys.exit(f"per_commit dir not found: {cdir}")

    all_metrics = load_json(cdir / "all_metrics.json") or {}
    metrics = all_metrics.get("metrics", {})
    detector_status = all_metrics.get("detector_status", {})

    # ----- Archive-truth file enumeration (FIX for stale n_files_total) -----
    # all_metrics.json's `n_files_total` is set once at run time and can lag
    # behind the actual archive (e.g. only one detector subset ran, or new
    # XYZs were added afterwards).  Walk the archive directory ourselves so
    # the report reflects the current archive, and compute per-detector
    # coverage from sibling JSONLs.
    qf_root = results_dir.parent if results_dir.name == "results" else DEFAULT_QF_ROOT
    archive_dir = resolve_archive_dir(commit, all_metrics, qf_root)
    n_files_archive = count_xyz_files(archive_dir) if archive_dir else 0
    n_files_metrics = all_metrics.get("n_files_total")
    coverage = detector_coverage(archive_dir) if archive_dir else {}
    # Authoritative file count: archive directory if available, else fall back
    n_files_total = n_files_archive or n_files_metrics or 0

    csd = parse_csd_rmsd_csv(cdir / "csd_rmsd_best_isomer.csv")
    top_atoms_md = load_text(cdir / "top_problem_atoms.md")
    fragments_md = load_text(cdir / "fragment_clusters.md")
    substructure_md = load_text(cdir / "substructure_patterns.md")
    csd_diff_md = load_text(cdir / "csd_vs_delfin_diff.md")
    per_smiles_summary = load_text(cdir / "per_smiles_compare_summary.md")

    out: list[str] = []
    a = out.append

    # -------------------------------------------------------------------
    # Title + TL;DR
    # -------------------------------------------------------------------
    a(f"# Test-Resultate: `{commit}`")
    a("")
    a(f"_AI/agent-readable Markdown report; rendered by `agent_readable_report.py`._")
    a("")

    median_rmsd = csd.get("header_meta", {}).get("median_rmsd")
    n_matched = csd.get("header_meta", {}).get("n_matched")
    n_refcodes = csd.get("header_meta", {}).get("n_refcodes")
    lt_1a = csd.get("header_meta", {}).get("lt_1.0A")

    a("## TL;DR")
    a("")
    archive_note = ""
    if archive_dir is not None and n_files_metrics not in (None, n_files_archive):
        archive_note = (
            f"  _(all_metrics.json says n_files_total={n_files_metrics};"
            f" archive on disk has {n_files_archive} — using archive truth)_"
        )
    elif archive_dir is None:
        archive_note = "  _(archive dir not found; using all_metrics.json value)_"
    a(f"- **Archive**: `{commit}`  (n_files={n_files_total}){archive_note}")
    if median_rmsd:
        rmsd_pct = f"{lt_1a[1]}%" if isinstance(lt_1a, tuple) else "-"
        a(f"- **Median CSD-RMSD**: {fmt(float(median_rmsd))} Å  ({rmsd_pct} < 1.0 Å, n_matched={n_matched}/{n_refcodes})")
    if "topo_iso_score" in metrics:
        a(f"- **Topology iso_score**: {fmt(metrics['topo_iso_score'])}  / pct_match {safe_pct(metrics.get('topo_pct_match'))}%")
    if "md_break_pct_files" in metrics:
        a(f"- **MD-break**: {safe_pct(metrics['md_break_pct_files'])}% files / {fmt(metrics.get('md_break_total_events'))} events")
    if "h_clash_pct_files" in metrics:
        a(f"- **H-clash**: {safe_pct(metrics['h_clash_pct_files'])}% files / {fmt(metrics.get('h_clash_per_1k_h'))} per 1k H")
    if "inter_pct_files" in metrics:
        a(f"- **Inter-lig clash**: {safe_pct(metrics['inter_pct_files'])}% files / worst-ratio {fmt(metrics.get('inter_worst_ratio'))}")
    if "coord_pct_files" in metrics:
        a(f"- **Coord-angle**: {safe_pct(metrics['coord_pct_files'])}% files / mean-dev {fmt(metrics.get('coord_mean_dev'))}°")
    if "lig_pct_realistic" in metrics:
        a(f"- **Ligand-realistic**: {safe_pct(metrics['lig_pct_realistic'])}%")
    err_dets = [k for k, v in detector_status.items() if "ERROR" in str(v)]
    if err_dets:
        a(f"- **Detector errors**: {', '.join(err_dets)}")
    a(f"- **Run elapsed**: {fmt(all_metrics.get('elapsed_total'))} s")
    a("")

    # -------------------------------------------------------------------
    # TOC
    # -------------------------------------------------------------------
    a("## Table of contents")
    a("")
    a("1. [Aggregate metrics](#aggregate)")
    a("2. [Detector-Status](#detector-status)")
    a("3. [Top-Atom-Hotspots](#hotspots)")
    a("4. [Fragment-Cluster](#fragments)")
    a("5. [Substructure-Patterns](#substructures)")
    a("6. [CSD comparison](#csd)")
    a("7. [Per-SMILES regressions](#regressions)")
    a("")

    # -------------------------------------------------------------------
    # 1. Aggregate
    # -------------------------------------------------------------------
    a("## 1. Aggregate metrics {#aggregate}")
    a("")
    a("**Key Finding**: Compact view of all numeric metrics; sorted by detector class.")
    a("")
    a("| Metric | Value | Unit |")
    a("|---|---:|---|")
    for key, label, unit in KEY_METRICS_ORDER:
        if key in metrics:
            a(f"| {label} | {fmt(metrics[key])} | {unit} |")
    a("")

    # -------------------------------------------------------------------
    # 2. Detector status (+ coverage from sibling JSONLs)
    # -------------------------------------------------------------------
    a("## 2. Detector-Status {#detector-status}")
    a("")
    if detector_status:
        a("| Detector | Status |")
        a("|---|---|")
        for k, v in detector_status.items():
            v1 = str(v).split("\n")[0][:120]
            a(f"| `{k}` | {v1} |")
    else:
        a("_no detector_status block in all_metrics.json_")
    a("")

    # 2.1 Per-detector coverage of the archive (computed from sibling JSONLs).
    # A detector with coverage <100% ran on a subset of the archive; its
    # aggregate metrics in Section 1 are correspondingly partial.
    if coverage and n_files_archive > 0:
        a("### 2.1 Detector Coverage")
        a("")
        a(f"**Key Finding**: distinct files recorded per detector vs archive total "
          f"({n_files_archive} XYZs).  <100% means the detector ran on a subset; "
          f"its aggregate metrics are partial.")
        a("")
        a("| Detector | JSONL records | Distinct files | Coverage (%) |")
        a("|---|---:|---:|---:|")
        # Sort: missing first, then by ascending coverage so the gaps are visible
        rows = []
        for suf, info in coverage.items():
            if not info["present"]:
                rows.append((suf, info, -1.0))
                continue
            cov = (info["n_files"] / n_files_archive * 100.0) if n_files_archive else 0.0
            rows.append((suf, info, cov))
        rows.sort(key=lambda r: (r[2] if r[2] >= 0 else -1, r[0]))
        for suf, info, cov in rows:
            if not info["present"]:
                a(f"| `{suf}` | _missing_ | - | - |")
            else:
                a(f"| `{suf}` | {info['n_records']} | {info['n_files']} | {cov:.1f} |")
        a("")

    # -------------------------------------------------------------------
    # 3. Top atoms (passthrough top-20 table from top_problem_atoms.md,
    #    enriched with a "Likely Code Location" column from
    #    code_hint_map.yaml — empty when no match).
    # -------------------------------------------------------------------
    a("## 3. Top-Atom-Hotspots {#hotspots}")
    a("")
    if top_atoms_md:
        # take everything from first table to first '## Per-Class' (excl)
        m = re.search(r"\| Rank.*?(?=\n## )", top_atoms_md, re.S)
        if m:
            a("**Key Finding**: Top-20 atoms with highest cumulated severity.  "
              "**Likely Code Location** column points into "
              "`delfin/smiles_converter.py` based on `config/code_hint_map.yaml` "
              "(curated bug fingerprints; `?` suffix = low-confidence guess).")
            a("")
            # Re-render with an extra column.
            raw_lines = m.group(0).rstrip().splitlines()
            new_rows: list[str] = []
            for idx, line in enumerate(raw_lines):
                if idx == 0:
                    new_rows.append(line.rstrip(" |") + " | Likely Code Location |")
                    continue
                if idx == 1:
                    # separator row: extend with one column
                    new_rows.append(line.rstrip(" |") + "|---|")
                    continue
                cells = [c.strip() for c in line.strip().strip("|").split("|")]
                # Expected: Rank, SMILES_id, Atom-idx, Symbol, n_issues,
                # n_frames, severity, top_class, severity_label
                top_class = cells[7] if len(cells) > 7 else ""
                # Map top_problem_atoms top_class label to the most likely
                # detector key; we treat top_class as both detector-tag and
                # anomaly_class for matching purposes.
                anomaly = {
                    "anomaly_class": top_class,
                    "primary_class": top_class,
                    "pattern": top_class,
                }
                # Try a small set of likely detector keys; first match wins.
                hint_str = ""
                for det_guess in (
                    "coord_geometry_realism", "inter_ligand_clash",
                    "h_realism_extended", "h_clash", "ligand_specific",
                    "stereo_correctness", "bond_length", "aromaticity",
                    "topology", "macrocycle_integrity", "metal_specific",
                    "bridging_hapticity", "*",
                ):
                    matches = lookup_hints(det_guess, anomaly,
                                           hint_map=_CODE_HINT_MAP, max_results=1)
                    if matches:
                        hint_str = format_hint_short(matches[0])
                        break
                new_rows.append(line.rstrip(" |") + f" | {hint_str} |")
            a("\n".join(new_rows))
            a("")
        a("_For per-class top-5 see `top_problem_atoms.md` in the same dir._")
    else:
        a("_top_problem_atoms.md not available_")
    a("")

    # -------------------------------------------------------------------
    # 4. Fragments (top-15 only)
    # -------------------------------------------------------------------
    a("## 4. Fragment-Cluster {#fragments}")
    a("")
    if fragments_md:
        m = re.search(r"\| Rank.*?\n((?:\|.*\n){1,16})", fragments_md, re.S)
        if m:
            a("**Key Finding**: Top-15 fragments by aggregated severity.")
            a("")
            a("| Rank | SMILES_id | Frag_id | Label | n_atoms | severity | top_classes |")
            a("|---|---|---|---|---|---|---|")
            # m.group(1) is the table body — we need to slice rank-2..16
            body = m.group(0).split("\n")
            kept = [ln for ln in body if ln.startswith("|") and not ln.startswith("|---")]
            # drop header row
            for row in kept[1:16]:
                # original header had n_frames_seen — drop it
                cells = [c.strip() for c in row.strip("|").split("|")]
                if len(cells) >= 8:
                    a("| " + " | ".join([cells[0], cells[1], cells[2], cells[3],
                                          cells[4], cells[5], cells[7]]) + " |")
            a("")
        a("_See `fragment_clusters.md` for per-class fragment distribution._")
    else:
        a("_fragment_clusters.md not available_")
    a("")

    # -------------------------------------------------------------------
    # 5. Substructure
    # -------------------------------------------------------------------
    a("## 5. Substructure-Patterns {#substructures}")
    a("")
    if substructure_md:
        m = re.search(r"\| Rank.*?(?=\n## )", substructure_md, re.S)
        if m:
            a("**Key Finding**: SMARTS-anchored recurring problem motifs.")
            a("")
            a(m.group(0).rstrip())
            a("")
        a("_See `substructure_patterns.md` for example matches per pattern._")
    else:
        a("_substructure_patterns.md not available_")
    a("")

    # -------------------------------------------------------------------
    # 6. CSD comparison
    # -------------------------------------------------------------------
    a("## 6. CSD comparison {#csd}")
    a("")
    if csd.get("rows"):
        ok_rows = [r for r in csd["rows"] if r.get("status") == "OK"]
        a(f"**Key Finding**: {len(ok_rows)} refcodes matched; "
          f"median RMSD {csd['header_meta'].get('median_rmsd', '-')} Å.")
        a("")
        a("| Refcode | SMILES_id | n_atoms | RMSD (Å) | n_iter | best_label |")
        a("|---|---|---:|---:|---:|---|")
        # sort by RMSD asc
        def _rmsd_key(r):
            try:
                return float(r.get("rmsd_heavy") or "inf")
            except Exception:
                return float("inf")
        for r in sorted(csd["rows"], key=_rmsd_key):
            label = (r.get("best_label", "") or "")[:60]
            a(f"| {r.get('refcode')} | `{r.get('smiles_id')}` | "
              f"{r.get('n_atoms_matched', '-')} | "
              f"{fmt(r.get('rmsd_heavy'))} | "
              f"{r.get('n_iter', '-')} | {label} |")
        a("")
    if csd_diff_md:
        # extract quality-bucket section
        m = re.search(r"## Aggregate quality.*?(?=\n## )", csd_diff_md, re.S)
        if m:
            a("### 6.1 Per-Atom-Pair-Type Δ Buckets")
            a("")
            a(m.group(0).rstrip())
            a("")
        m_bias = re.search(r"## Top systemic bond biases.*?(?=\n## )", csd_diff_md, re.S)
        if m_bias:
            a("### 6.2 Systemic Bond Biases")
            a("")
            a(m_bias.group(0).replace("## Top systemic bond biases", "").lstrip("\n").rstrip())
            a("")
        m_ang = re.search(r"## Top systemic angle biases.*?(?=\n## )", csd_diff_md, re.S)
        if m_ang:
            a("### 6.3 Systemic Angle Biases")
            a("")
            a(m_ang.group(0).replace("## Top systemic angle biases", "").lstrip("\n").rstrip())
            a("")
        a("_See `csd_vs_delfin_diff.md` for per-refcode worst-bond / worst-angle drilldown._")
    else:
        a("_csd_vs_delfin_diff.md not available_")
    a("")

    # -------------------------------------------------------------------
    # 7. Regressions
    # -------------------------------------------------------------------
    a("## 7. Per-SMILES regressions {#regressions}")
    a("")
    if per_smiles_summary:
        # passthrough class-level regression table + top-30
        m_reg = re.search(r"## Regression rate per .class x metric.\s*\n.*?(?=\n## )",
                          per_smiles_summary, re.S)
        if m_reg:
            a("**Key Finding**: Regression rate per (class × metric) vs cohort champions.")
            a("")
            a(m_reg.group(0).rstrip())
            a("")
        m_top = re.search(r"## Top-30 regressions.*$", per_smiles_summary, re.S)
        if m_top:
            a(m_top.group(0).rstrip())
            a("")
    else:
        a("_per_smiles_compare_summary.md not available_")

    a("")
    a("---")
    a(f"_Generated by `agent_readable_report.py` — read-only over "
      f"`{cdir}`._")

    output.parent.mkdir(parents=True, exist_ok=True)
    output.write_text("\n".join(out))


# ---------------------------------------------------------------------------
# PER-SMILES REPORT
# ---------------------------------------------------------------------------

def write_per_smiles_report(smiles_id: str, commit: str, results_dir: Path,
                            output: Path) -> None:
    sdir = results_dir / "per_smiles" / smiles_id
    if not sdir.is_dir():
        sys.exit(f"per_smiles dir not found: {sdir}")

    localize_md = load_text(sdir / "localize.md")
    fragments_md = load_text(sdir / "fragment_clusters.md")
    substructure_md = load_text(sdir / "substructure_patterns.md")
    bond_severity_tsv = sdir / "bond_severity.tsv"

    out: list[str] = []
    a = out.append

    a(f"# Per-SMILES Report: `{smiles_id}`")
    a("")
    a(f"_Commit: `{commit}`  /  AI-readable layout (`agent_readable_report.py`)_")
    a("")

    # TL;DR pulled from localize.md
    n_frames = "-"
    n_problematic_total = 0
    top_class_freq: dict[str, int] = defaultdict(int)
    smiles_str = ""
    if localize_md:
        m = re.search(r"\((\d+) frames?\)", localize_md)
        if m:
            n_frames = m.group(1)
        m = re.search(r"\*\*SMILES\*\*: `([^`]+)`", localize_md)
        if m:
            smiles_str = m.group(1)[:120]
        for line in localize_md.splitlines():
            mm = re.match(r"\| \d+\s+\| `?[^|]*\|.*?\| (\d+)\s+\| (\d+)\s+\|"
                          r"\s+([A-Z_]+)\s+\|", line)
            if mm:
                n_problematic_total += int(mm.group(1))
                top_class_freq[mm.group(3)] += 1

    a("## TL;DR")
    a("")
    a(f"- **SMILES_id**: `{smiles_id}`")
    a(f"- **Commit**: `{commit}`")
    a(f"- **Frames analyzed**: {n_frames}")
    if smiles_str:
        a(f"- **SMILES (truncated 120 chars)**: `{smiles_str}`")
    if top_class_freq:
        ranked = sorted(top_class_freq.items(), key=lambda x: -x[1])
        a(f"- **Top issue classes (by frame-coverage)**: "
          + ", ".join(f"{k} ({v}f)" for k, v in ranked[:5]))
    a("")

    # TOC
    a("## Table of contents")
    a("")
    a("1. [Per-Frame Issues](#frames)")
    a("2. [Atom-Hotspots](#hotspots)")
    a("3. [Substructure-Matches](#substructures)")
    a("4. [Fragment-Cluster](#fragments)")
    a("5. [Bond-Severity](#bonds)")
    a("6. [SMILES-Atom-Mapping](#smiles-mapping)")
    a("")

    # 1. Per-Frame issues — passthrough Frame X sections
    a("## 1. Per-Frame Issues {#frames}")
    a("")
    if localize_md:
        a("**Key Finding**: Per-atom severity tables, one section per frame.")
        a("")
        for m in re.finditer(r"## Frame \d+.*?(?=\n## )", localize_md, re.S):
            a(m.group(0).rstrip())
            a("")
    else:
        a("_localize.md not available_")
    a("")

    # 2. Atom-Hotspots (>=50% frames)
    a("## 2. Atom-Hotspots {#hotspots}")
    a("")
    if localize_md:
        m = re.search(r"## Atom Hot-Spots.*?(?=\n## )", localize_md, re.S)
        if m:
            a("**Key Finding**: Atoms problematic in ≥50% of frames (persistent issues).")
            a("")
            a(m.group(0).replace("## Atom Hot-Spots (problematic in ≥50% of frames)", "").rstrip())
            a("")
    a("")

    # 3. Substructure
    a("## 3. Substructure-Matches {#substructures}")
    a("")
    if substructure_md:
        a(substructure_md.split("# ", 1)[-1].split("\n", 1)[-1].rstrip()[:8000])
        a("")
    else:
        a("_substructure_patterns.md not available_")
    a("")

    # 4. Fragments
    a("## 4. Fragment-Cluster {#fragments}")
    a("")
    if fragments_md:
        # take the first table only
        m = re.search(r"\| Rank.*?(?=\n## )", fragments_md, re.S)
        if m:
            a(m.group(0).rstrip())
            a("")
    else:
        a("_fragment_clusters.md not available_")
    a("")

    # 5. Bond severity
    a("## 5. Bond-Severity {#bonds}")
    a("")
    if bond_severity_tsv.is_file():
        rows = bond_severity_tsv.read_text().splitlines()[:30]
        if rows:
            a("**Key Finding**: Top bonds ranked by severity (first 30 rows).")
            a("")
            a("```tsv")
            for ln in rows:
                a(ln)
            a("```")
        a("")
    else:
        a("_bond_severity.tsv not available_")
    a("")

    # 6. SMILES atom mapping
    a("## 6. SMILES-Atom-Mapping {#smiles-mapping}")
    a("")
    if localize_md:
        m = re.search(r"## SMILES Atom Mapping.*?(?=\n## |\Z)", localize_md, re.S)
        if m:
            a(m.group(0).replace("## SMILES Atom Mapping (RDKit)", "").lstrip().rstrip())
            a("")

    # auxiliary file links
    a("## Auxiliary files")
    a("")
    for p in sorted(sdir.iterdir()):
        a(f"- `{p.name}`")
    a("")

    a("---")
    a(f"_Generated by `agent_readable_report.py` — read-only over `{sdir}`._")

    output.parent.mkdir(parents=True, exist_ok=True)
    output.write_text("\n".join(out))


# ---------------------------------------------------------------------------
# CROSS-COMMIT REPORT
# ---------------------------------------------------------------------------

def parse_ranks_csv(p: Path) -> tuple[list[str], dict[str, dict[str, int]]]:
    """Returns (cell_keys, ranks[archive][cell_key] = int rank)."""
    rows = load_csv(p)
    if not rows:
        return [], {}
    cell_keys = [k for k in rows[0].keys() if k and k != "archive"]
    ranks: dict[str, dict[str, int]] = {}
    for r in rows:
        arch = r.get("archive")
        if not arch:
            continue
        per: dict[str, int] = {}
        for ck in cell_keys:
            v = r.get(ck, "")
            if v in (None, "", "nan"):
                continue
            try:
                per[ck] = int(v)
            except Exception:
                try:
                    per[ck] = int(float(v))
                except Exception:
                    pass
        ranks[arch] = per
    return cell_keys, ranks


def parse_values_csv(p: Path) -> tuple[list[str], dict[str, dict[str, float]]]:
    """Parse per_class_metric_ranking_matrix.csv (absolute metric values).

    Returns (cell_keys, vals[archive][cell_key] = float).
    Skips empty / non-numeric cells silently.
    """
    rows = load_csv(p)
    if not rows:
        return [], {}
    cell_keys = [k for k in rows[0].keys() if k and k != "archive"]
    vals: dict[str, dict[str, float]] = {}
    for r in rows:
        arch = r.get("archive")
        if not arch:
            continue
        per: dict[str, float] = {}
        for ck in cell_keys:
            v = r.get(ck, "")
            if v in (None, "", "nan"):
                continue
            try:
                per[ck] = float(v)
            except Exception:
                pass
        vals[arch] = per
    return cell_keys, vals


# Polarity table (parsed from win_count_summary.md OR hard-coded fallback).
# Maps metric name (without |class) -> "lower" | "higher" (better-direction).
METRIC_POLARITY_FALLBACK = {
    "bondlen_outliers_per_frame": "lower",
    "bondorder_fraction_correct_order": "higher",
    "bondorder_pct_perception_failed": "lower",
    "cnmatch_mean_intactness": "higher",
    "cnmatch_pct_intact": "higher",
    "hanomaly_pct_files_broken": "lower",
    "hanomaly_per_file": "lower",
    "hclash_per_file": "lower",
    "intclash_pct_files_with_clash": "lower",
    "intclash_per_file": "lower",
    "mdbreak_pct_files_with_break": "lower",
    "mdbreak_pct_frames_with_break": "lower",
    "topology_M_L_intactness": "higher",
    "topology_iso_score": "higher",
    "topology_n_detached_donors_per_file": "lower",
    "topology_n_extra_fragments_per_file": "lower",
    "topology_pct_match": "higher",
    "triangle_per_file": "lower",
}


def parse_polarity_from_win_md(text: str) -> dict[str, str]:
    """Recover polarity table from win_count_summary.md."""
    out: dict[str, str] = {}
    m = re.search(r"\| metric \| direction \|.*?(?=\n\n|\n## )", text, re.S)
    if not m:
        return out
    for line in m.group(0).splitlines():
        mm = re.match(r"\|\s*`([^`]+)`\s*\|\s*([↓↑])", line)
        if mm:
            out[mm.group(1)] = "lower" if mm.group(2) == "↓" else "higher"
    return out


# Metric -> human-readable abbreviation for headers.  Falls through to id.
METRIC_LABEL = {
    "bondlen_outliers_per_frame": "bondlen outl/frame",
    "bondorder_fraction_correct_order": "bondorder frac-correct",
    "cnmatch_mean_intactness": "CN mean-intact",
    "cnmatch_pct_intact": "CN pct-intact",
    "hanomaly_per_file": "h-anom/file",
    "hclash_per_file": "h-clash/file",
    "intclash_per_file": "intclash/file",
    "mdbreak_pct_files_with_break": "MD-break %files",
    "mdbreak_pct_frames_with_break": "MD-break %frames",
    "topology_M_L_intactness": "M-L intact",
    "topology_iso_score": "topo iso_score",
    "topology_n_detached_donors_per_file": "detached donors/file",
    "topology_n_extra_fragments_per_file": "extra frag/file",
    "topology_pct_match": "topo pct_match",
    "triangle_per_file": "triangle/file",
}


def _color_emoji(rank: int) -> str:
    """Map rank to traffic-light emoji-like color tag."""
    if rank <= 0:
        return "-"
    if rank <= 3:
        return "🟢"
    if rank <= 10:
        return "🟡"
    return "🔴"


def _bucket(rank: int) -> str:
    if rank <= 0:
        return "n/a"
    if rank <= 3:
        return "green"
    if rank <= 10:
        return "yellow"
    return "red"


def _fmt_delta(target: float, champ: float, polarity: str) -> tuple[str, float]:
    """Return (formatted_delta_str, signed-magnitude).
    Sign = how much WORSE target is vs champion (always >= 0 if regressed)."""
    if polarity == "lower":
        d = target - champ  # positive = worse
    else:
        d = champ - target  # positive = worse
    return (f"{d:+.4g}", d)


def write_cross_commit_report(commits: list[str], results_dir: Path,
                              output: Path,
                              head_label: str = "HEAD") -> None:
    """Cross-commit comparison.

    Two operating modes:
      - "subset" : --commits supplied → narrow detailed cell-rank table to
                   that subset, but TL;DR / per-class winners / HEAD-status /
                   forward-port use the FULL archive set so champions are real.
      - "all"    : no --commits → all archives.

    Always-emitted sections:
      1. TL;DR
      2. Per-class winners (6 classes × top-3 metrics each = up to 18 rows)
      3. HEAD-status panel (rank for every metric, color-coded)
      4. Forward-port matrix (every metric where HEAD is not rank-1)
      5. Win-count / Top-3 / Rank-distribution passthrough from win_count_summary.md
      6. Detailed cell-ranks (subset only — the original table)
    """
    cdir = results_dir / "cross_commit"
    if not cdir.is_dir():
        sys.exit(f"cross_commit dir not found: {cdir}")

    win_md = load_text(cdir / "win_count_summary.md")
    cell_keys, ranks = parse_ranks_csv(cdir / "per_class_metric_ranks.csv")
    val_keys, vals = parse_values_csv(cdir / "per_class_metric_ranking_matrix.csv")
    polarity = parse_polarity_from_win_md(win_md) or dict(METRIC_POLARITY_FALLBACK)

    all_archives = sorted(ranks.keys())
    subset = list(commits) if commits else list(all_archives)

    out: list[str] = []
    a = out.append

    a("# Cross-Commit Comparison Report")
    a("")
    a(f"_Generated by `agent_readable_report.py --cross-commit`._  ")
    a(f"_Archives compared (full pool): **{len(all_archives)}**  /  "
      f"target subset: **{len(subset)}**  /  cells ranked: **{len(cell_keys)}**._")
    a("")

    # ===================================================================
    # Section 1: TL;DR
    # ===================================================================
    a("## 1. TL;DR {#tldr}")
    a("")
    # rank-1 count per commit (over ALL cells, not just target subset)
    r1_all: dict[str, int] = {
        arch: sum(1 for v in per.values() if v == 1)
        for arch, per in ranks.items()
    }
    # all-rounder score: lower mean-rank is better, but only count cells
    # where the archive participated.
    allrounder: list[tuple[str, float, int]] = []
    for arch, per in ranks.items():
        if not per:
            continue
        mean_rank = sum(per.values()) / len(per)
        allrounder.append((arch, mean_rank, len(per)))
    allrounder.sort(key=lambda x: x[1])

    head_r1 = r1_all.get(head_label, 0)
    head_total = len(ranks.get(head_label, {}))

    # rank-1 leaderboard (top 5)
    a("### rank-1 leaderboard (cells where commit is the per-class winner)")
    a("")
    a("| Rank | Commit | rank-1 cells | total cells participated |")
    a("|---:|---|---:|---:|")
    sorted_r1 = sorted(r1_all.items(), key=lambda x: -x[1])
    for i, (arch, c) in enumerate(sorted_r1[:7], start=1):
        n_part = len(ranks.get(arch, {}))
        marker = "  ← HEAD" if arch == head_label else ""
        a(f"| {i} | `{arch}`{marker} | {c} | {n_part} |")
    a("")

    a("### top-3 all-rounders (lowest mean rank across participating cells)")
    a("")
    a("| Rank | Commit | mean rank | n_cells |")
    a("|---:|---|---:|---:|")
    for i, (arch, mr, n) in enumerate(allrounder[:3], start=1):
        a(f"| {i} | `{arch}` | {mr:.2f} | {n} |")
    a("")

    a(f"### HEAD = `{head_label}`")
    a("")
    if head_total > 0:
        head_rank_in_r1 = next(
            (i for i, (arch, _) in enumerate(sorted_r1, start=1) if arch == head_label), None)
        head_rank_in_allrounder = next(
            (i for i, t in enumerate(allrounder, start=1) if t[0] == head_label), None)
        head_mean = next((mr for arch, mr, _ in allrounder if arch == head_label), None)
        green = sum(1 for v in ranks[head_label].values() if 1 <= v <= 3)
        yellow = sum(1 for v in ranks[head_label].values() if 4 <= v <= 10)
        red = sum(1 for v in ranks[head_label].values() if v >= 11)
        a(f"- rank-1 count: **{head_r1}** ({head_rank_in_r1}/{len(sorted_r1)} on r1-leaderboard)")
        if head_mean is not None:
            a(f"- mean-rank: **{head_mean:.2f}** "
              f"({head_rank_in_allrounder}/{len(allrounder)} all-rounder)")
        a(f"- bucket spread: 🟢 {green} green (r1-3) · 🟡 {yellow} yellow (r4-10) · "
          f"🔴 {red} red (r11+) · participated in {head_total}/{len(cell_keys)} cells")
        non_r1 = head_total - head_r1
        a(f"- forward-port candidates: **{non_r1}** cells where HEAD is NOT rank-1 "
          f"(see [§4 forward-port matrix](#forward-port))")
    else:
        a(f"_HEAD label `{head_label}` not present in cross_commit ranks — pass "
          f"--head-label to override._")
    a("")

    # ===================================================================
    # TOC
    # ===================================================================
    a("## Table of contents")
    a("")
    a("1. [TL;DR](#tldr)")
    a("2. [Per-class winners (6 classes × 3 metrics)](#per-class)")
    a("3. [HEAD-status panel](#head-status)")
    a("4. [Forward-port matrix](#forward-port)")
    a("5. [Win-count / top-3 / rank-distribution passthrough](#wins)")
    a("6. [Detailed cell-ranks (target subset)](#cells)")
    a("")

    # ===================================================================
    # Section 2: Per-class winners
    # ===================================================================
    # For each class C, pick the top-3 metrics by participation (most archives
    # ranked in that class+metric) and emit (class, metric, winner, value, runner-up).
    a("## 2. Per-class winners {#per-class}")
    a("")
    a("**Key Finding**: For each of the 6 cohort-classes (ALL, no_metal, sigma, "
      "hapto, multi-sigma, multi-hapto), the top-3 most-populated metrics and "
      "their per-class champions.")
    a("")
    a("| Class | Metric | Champion | Champion value | Runner-up | Δ (worse) | n_archives |")
    a("|---|---|---|---:|---|---:|---:|")
    classes_order = ["ALL", "no_metal", "sigma", "hapto", "multi-sigma", "multi-hapto"]
    # Group cell_keys by class
    by_class: dict[str, list[str]] = defaultdict(list)
    for ck in cell_keys:
        if "|" in ck:
            metric, cls = ck.rsplit("|", 1)
            by_class[cls].append(ck)
    for cls in classes_order:
        # pick top-3 cells in this class by n_archives_present
        cells = by_class.get(cls, [])
        if not cells:
            continue
        cell_pop = []
        for ck in cells:
            n_present = sum(1 for arch in all_archives if ck in ranks.get(arch, {}))
            cell_pop.append((ck, n_present))
        cell_pop.sort(key=lambda x: -x[1])
        for ck, n_present in cell_pop[:3]:
            metric = ck.split("|", 1)[0]
            pol = polarity.get(metric, "lower")
            # find rank-1 and rank-2 for this cell
            r1_arch = None
            r2_arch = None
            for arch, per in ranks.items():
                r = per.get(ck)
                if r == 1:
                    r1_arch = arch
                elif r == 2:
                    r2_arch = arch
            r1_val = vals.get(r1_arch, {}).get(ck) if r1_arch else None
            r2_val = vals.get(r2_arch, {}).get(ck) if r2_arch else None
            delta_str = "-"
            if r1_val is not None and r2_val is not None:
                delta_str, _ = _fmt_delta(r2_val, r1_val, pol)
            label = METRIC_LABEL.get(metric, metric)
            a(f"| {cls} | `{label}` | "
              f"`{r1_arch or '-'}` | {fmt(r1_val)} | "
              f"`{r2_arch or '-'}` | {delta_str} | {n_present} |")
    a("")

    # ===================================================================
    # Section 3: HEAD-status panel
    # ===================================================================
    a("## 3. HEAD-status panel {#head-status}")
    a("")
    head_ranks = ranks.get(head_label, {})
    if not head_ranks:
        a(f"_HEAD label `{head_label}` has no ranks; skipping._")
    else:
        a(f"**Key Finding**: Rank of `{head_label}` in every cell where it "
          f"participated. 🟢 = rank-1-3, 🟡 = rank-4-10, 🔴 = rank-11+.")
        a("")
        a("| Cell (metric \\| class) | HEAD rank | Color | n_archives_in_cell |")
        a("|---|---:|---|---:|")
        # sort by rank ASC so green-band shows first
        items = sorted(head_ranks.items(), key=lambda kv: (kv[1], kv[0]))
        for ck, r in items:
            n_present = sum(1 for arch in all_archives if ck in ranks.get(arch, {}))
            a(f"| `{ck}` | {r} | {_color_emoji(r)} | {n_present} |")
        a("")
        # Bucket summary
        green = sum(1 for v in head_ranks.values() if 1 <= v <= 3)
        yellow = sum(1 for v in head_ranks.values() if 4 <= v <= 10)
        red = sum(1 for v in head_ranks.values() if v >= 11)
        a(f"_Bucket totals_ — 🟢 {green} · 🟡 {yellow} · 🔴 {red}  "
          f"(total cells with HEAD-rank: {len(head_ranks)})")
    a("")

    # ===================================================================
    # Section 4: Forward-port matrix
    # ===================================================================
    a("## 4. Forward-port matrix {#forward-port}")
    a("")
    if head_ranks:
        a("**Key Finding**: For every cell where HEAD is NOT rank-1, the "
          "current champion + numeric delta + recommended action.  Sorted by "
          "Δ (worst regression first).")
        a("")
        a("| Cell | HEAD rank | HEAD value | Champion | Champion value | "
          "Δ vs champ | Action |")
        a("|---|---:|---:|---|---:|---:|---|")
        rows: list[tuple[str, int, float, str, float, float]] = []
        for ck, r in head_ranks.items():
            if r == 1:
                continue
            metric = ck.split("|", 1)[0]
            pol = polarity.get(metric, "lower")
            head_val = vals.get(head_label, {}).get(ck)
            # find rank-1 archive
            champ = next(
                (arch for arch, per in ranks.items() if per.get(ck) == 1), None)
            champ_val = vals.get(champ, {}).get(ck) if champ else None
            if head_val is None or champ_val is None:
                continue
            _, mag = _fmt_delta(head_val, champ_val, pol)
            rows.append((ck, r, head_val, champ or "-", champ_val, mag))
        # sort by magnitude DESC
        rows.sort(key=lambda x: -x[5])
        for ck, r, hv, champ, cv, mag in rows:
            metric = ck.split("|", 1)[0]
            pol = polarity.get(metric, "lower")
            d_str, _ = _fmt_delta(hv, cv, pol)
            # action heuristic
            if r >= 11:
                action = f"forward-port from `{champ}` (red)"
            elif r >= 4:
                action = f"investigate vs `{champ}` (yellow)"
            else:
                action = f"close to champion `{champ}` (green)"
            a(f"| `{ck}` | {r} | {fmt(hv)} | `{champ}` | {fmt(cv)} | {d_str} | {action} |")
        a("")
        # also enumerate cells where HEAD didn't participate at all
        missing = [ck for ck in cell_keys if ck not in head_ranks]
        if missing:
            a(f"_HEAD did not participate in {len(missing)} cells "
              f"(no data / detector skipped that class). First 10: "
              f"{', '.join('`' + m + '`' for m in missing[:10])}_")
    else:
        a(f"_HEAD label `{head_label}` has no ranks — nothing to forward-port._")
    a("")

    # ===================================================================
    # Section 5: Passthrough win/top3/rank-dist sections
    # ===================================================================
    a("## 5. Win-count / Top-3 / Rank-Distribution {#wins}")
    a("")
    if win_md:
        sections = re.split(r"(?m)^## ", win_md)
        for sec in sections[1:]:
            title_line = sec.splitlines()[0]
            body = sec[len(title_line):]
            if not any(k in title_line for k in
                       ("Top-3", "Win-count", "Rank distribution")):
                continue
            a(f"### {title_line.strip()}")
            a("")
            a(body.rstrip())
            a("")

    # ===================================================================
    # Section 6: Detailed cell-ranks (target subset)
    # ===================================================================
    a("## 6. Detailed cell-ranks (target subset) {#cells}")
    a("")
    target_set = set(subset)
    if cell_keys and target_set:
        targets = [c for c in subset if c in ranks] or sorted(target_set)
        a("**Key Finding**: Numeric rank of each target archive in every (metric|class) cell. "
          "Lower is better; `-` = not present in cell.")
        a("")
        header = "| metric \\| class | " + " | ".join(f"`{c}`" for c in targets) + " |"
        a(header)
        a("|---" + "|---" * len(targets) + "|")
        for ck in cell_keys:
            row_vals = [str(ranks.get(t, {}).get(ck, "-")) for t in targets]
            if all(v == "-" for v in row_vals):
                continue
            a(f"| `{ck}` | " + " | ".join(row_vals) + " |")
        a("")

    a("---")
    a(f"_Generated by `agent_readable_report.py` — read-only over `{cdir}`._")

    output.parent.mkdir(parents=True, exist_ok=True)
    output.write_text("\n".join(out))


# ---------------------------------------------------------------------------
# CLI
# ---------------------------------------------------------------------------

def build_argparser() -> argparse.ArgumentParser:
    ap = argparse.ArgumentParser(
        description="Build AI/agent-friendly Markdown reports from "
                    "the detector artefacts (read-only).")
    ap.add_argument("--commit", help="commit / archive name "
                                       "(per-commit OR per-smiles mode)")
    ap.add_argument("--smiles-id", help="SMILES_id; activates per-smiles mode "
                                         "(needs --commit too)")
    ap.add_argument("--cross-commit", action="store_true",
                    help="cross-commit comparison mode")
    ap.add_argument("--commits", nargs="+",
                    help="archives to compare (cross-commit mode)")
    ap.add_argument("--output", required=True,
                    help="output Markdown path")
    ap.add_argument("--results-dir", required=True,
                    help="results dir written by the aggregate tools")
    ap.add_argument("--head-label", default="HEAD",
                    help="Archive label treated as HEAD in cross-commit "
                         "HEAD-status / forward-port sections "
                         "(default HEAD)")
    return ap


def main(argv: list[str] | None = None) -> None:
    args = build_argparser().parse_args(argv)
    results_dir = Path(args.results_dir)
    output = Path(args.output)

    if args.cross_commit:
        commits = args.commits or []
        write_cross_commit_report(commits, results_dir, output,
                                  head_label=args.head_label)
    elif args.smiles_id:
        if not args.commit:
            sys.exit("per-smiles mode requires --commit")
        write_per_smiles_report(args.smiles_id, args.commit, results_dir, output)
    elif args.commit:
        write_per_commit_report(args.commit, results_dir, output)
    else:
        sys.exit("must specify --commit, --smiles-id+--commit, or --cross-commit")

    print(f"[OK] wrote {output}  ({output.stat().st_size} bytes)")


if __name__ == "__main__":
    main()
