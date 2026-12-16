#!/usr/bin/env python3
"""Cross-commit regression triage between two XYZ archives.

For each SMILES (or test-file) compares:
  1. Set membership:        LOST / NEW / PRESERVED
  2. Coverage:               n_frames_current vs n_frames_reference
  3. Composite severity Δ:   detector-aggregated quality score change

Per-class aggregation via the canonical `chemistry_class` classifier
(``_per_class_matrix.chemistry_class`` — never re-implement).

Outputs (in ``--out-prefix``'s folder, default ``./reports/``):
  - ``regression_triage_<curr>_vs_<ref>_<date>.json``  (machine-readable)
  - ``regression_triage_<curr>_vs_<ref>_<date>.md``    (human-readable)
  - ``regression_triage_actionable_<date>.txt``        (SMILES list for forensics)

Wired into ``run_all_detectors.py`` via ``--regression-vs <ref-archive>``.

Why
---
Past pain that this would have caught automatically:
  - Welle-2 multi_hapto 0/22  (caught manually via T7.2)
  - Phase-1.5 hapto per-frame intact dropped  (caught manually via T8.2 CV)
  - 1e7eefe-noHfix false-claim  (caught manually via M3)

Anomaly is not just "this structure looks bad" — also "structures got
LOST or got significantly worse vs previous validated commit". Aggregate
metrics can mask per-class regressions (Anti-Pattern #2). This tool
surfaces them automatically.

Usage
-----
    python regression_triage.py \\
        <archive-root>/<current> <archive-root>/<reference> \\
        [--out-prefix reports/regression_triage_<...>] \\
        [--drop-threshold 0.5] [--regress-threshold 20]

    # Or invoked automatically from run_all_detectors:
    python run_all_detectors.py <archive-root>/<current> \\
        --regression-vs <archive-root>/<reference>
"""
from __future__ import annotations

import argparse
import json
import os
import re
import sys
from collections import defaultdict
from datetime import date
from pathlib import Path
from typing import Dict, Iterable, List, Optional, Tuple

# Canonical classifier — never re-implement
SCRIPTS_DIR = Path(__file__).resolve().parent
try:
    from _per_class_matrix import (  # type: ignore
        chemistry_class as _chemistry_class,
        fallback_class as _fallback_class,
    )
    _HAS_PERCLASS_LIB = True
except Exception:  # pragma: no cover
    _HAS_PERCLASS_LIB = False

    def _chemistry_class(smi: Optional[str], fname: str = "") -> str:  # type: ignore
        return "sigma"

    def _fallback_class(fname: str) -> str:  # type: ignore
        return ("hapto" if fname.startswith(("D-", "D2-", "D3-"))
                else "sigma")


REPORTS_DIR = Path("reports")   # default output folder, relative to the working directory


# ---------------------------------------------------------------------------
# Detector-handle → JSONL suffix mapping (subset that exists in most archives)
# ---------------------------------------------------------------------------
DETECTOR_SUFFIXES = [
    "topology",
    "hclash",
    "hanomaly",
    "mdbreak",
    "intclash",
    "coordgeom",
    "metal_overlap",
    "methyl_angle",
    "triangle",
    "frameconsist",
]


# ---------------------------------------------------------------------------
# XYZ header → SMILES extraction
# ---------------------------------------------------------------------------
_SMI_HEAD_RE = re.compile(r"smi=([^\s]+)")


def _extract_smi_from_header(header: str) -> str:
    m = _SMI_HEAD_RE.search(header or "")
    return m.group(1) if m else ""


def _count_frames(xyz_path: Path) -> Tuple[int, str]:
    """Return (n_frames, header_smi) of an XYZ file (cheap streaming).

    n_frames counts the number of ``<int> atoms`` headers — handles
    DELFIN-style multi-frame files.  header_smi is the ``smi=...`` token
    from the first frame header (often a filename label, not a real
    SMILES — use ``load_smiles_lookup`` for real SMILES).
    """
    if not xyz_path.exists() or xyz_path.stat().st_size == 0:
        return 0, ""
    n_frames = 0
    smi = ""
    try:
        with xyz_path.open() as fh:
            line = fh.readline()
            while line:
                s = line.strip()
                if s.isdigit():
                    n_atoms = int(s)
                    n_frames += 1
                    hdr = fh.readline()
                    if not smi:
                        smi = _extract_smi_from_header(hdr)
                    # skip n_atoms lines
                    for _ in range(n_atoms):
                        if not fh.readline():
                            break
                    line = fh.readline()
                    continue
                line = fh.readline()
    except Exception:
        pass
    return n_frames, smi


def load_smiles_lookup(archive_dir: Path, archive_label: str
                       ) -> Tuple[Dict[str, str], Dict[str, str]]:
    """Build ``{file: real_smiles}`` and ``{file: class}`` lookups
    from the archive's ``<label>_topology.jsonl`` (canonical source).

    Falls back gracefully if the JSONL is missing.
    """
    smi_lut: Dict[str, str] = {}
    cls_lut: Dict[str, str] = {}
    p = archive_dir.parent / f"{archive_label}_topology.jsonl"
    if not p.exists() or p.stat().st_size == 0:
        return smi_lut, cls_lut
    try:
        with p.open() as fh:
            for line in fh:
                line = line.strip()
                if not line:
                    continue
                try:
                    rec = json.loads(line)
                except json.JSONDecodeError:
                    continue
                fname = rec.get("file") or ""
                if not fname:
                    continue
                if not fname.endswith(".xyz"):
                    fname = fname + ".xyz"
                smi = rec.get("smiles") or rec.get("smi") or ""
                if fname not in smi_lut and smi:
                    smi_lut[fname] = smi
                    cls_lut[fname] = _chemistry_class(smi, fname)
    except Exception:
        pass
    return smi_lut, cls_lut


def scan_archive(archive_dir: Path,
                 smi_lut: Optional[Dict[str, str]] = None,
                 cls_lut: Optional[Dict[str, str]] = None,
                 ) -> Dict[str, Dict]:
    """Return ``{fname: {n_frames, smi, class}}`` for every XYZ in dir.

    Uses ``smi_lut`` / ``cls_lut`` from topology JSONL when available
    (real SMILES). Falls back to filename-label parsing + class fallback.
    """
    out: Dict[str, Dict] = {}
    if not archive_dir.is_dir():
        return out
    smi_lut = smi_lut or {}
    cls_lut = cls_lut or {}
    for f in sorted(archive_dir.glob("*.xyz")):
        try:
            sz = f.stat().st_size
        except OSError:
            continue
        if sz == 0:
            out[f.name] = {"n_frames": 0, "smi": "", "class": "unknown"}
            continue
        n_frames, hdr_smi = _count_frames(f)
        # prefer real SMILES from topology JSONL
        smi = smi_lut.get(f.name) or hdr_smi
        cls = cls_lut.get(f.name)
        if cls is None:
            cls = (_chemistry_class(smi, f.name) if smi_lut.get(f.name)
                   else _fallback_class(f.name))
        out[f.name] = {"n_frames": n_frames, "smi": smi, "class": cls}
    return out


# ---------------------------------------------------------------------------
# Detector JSONL ingestion → per-file composite severity score
# ---------------------------------------------------------------------------
def _record_severity(suffix: str, rec: dict) -> float:
    """Coarse per-file severity contribution from a single detector record.

    Heuristic — universal across detectors.  Each call returns a non-
    negative scalar; sums across detectors give a composite severity for
    one file.  Lower is always better.
    """
    s = 0.0
    if suffix == "topology":
        # topology_match True → 0 ; False → +30 ; donor detachment → big
        if not rec.get("topology_match", True):
            s += 30.0
        s += 5.0 * (rec.get("n_detached_donors", 0) or 0)
        s += 1.0 * (rec.get("n_extra_fragments", 0) or 0)
        ml = rec.get("M_L_intactness")
        if isinstance(ml, (int, float)):
            s += 25.0 * max(0.0, 1.0 - float(ml))
    elif suffix == "hclash":
        s += 0.5 * (rec.get("n_clash", 0) or 0)
    elif suffix == "hanomaly":
        s += 0.5 * (rec.get("n_anomalies", 0) or 0)
    elif suffix == "mdbreak":
        s += 1.0 * (rec.get("n_md_broken_total", 0) or 0)
        s += 2.0 * (rec.get("n_frames_with_break", 0) or 0)
    elif suffix == "intclash":
        s += 0.2 * (rec.get("n_clashes", 0) or 0)
        wr = rec.get("worst_ratio")
        if isinstance(wr, (int, float)) and wr < 0.8:
            s += 10.0 * (0.8 - float(wr))
    elif suffix == "coordgeom":
        # Records vary; common keys: max_dev, n_viol, unclassified_CN
        for k in ("n_viol", "n_violations", "n_unclassified"):
            v = rec.get(k)
            if isinstance(v, (int, float)):
                s += 2.0 * float(v)
        md = rec.get("max_dev") or rec.get("mean_max_dev")
        if isinstance(md, (int, float)):
            s += 0.1 * abs(float(md))
    elif suffix == "metal_overlap":
        s += 5.0 * (rec.get("n_overlap_violations", 0) or 0)
    elif suffix == "methyl_angle":
        s += 1.0 * (rec.get("n_broken_methyls", 0) or 0)
    elif suffix == "triangle":
        s += 1.0 * (rec.get("n_triangle_h", 0) or 0)
    elif suffix == "frameconsist":
        s += 5.0 * (rec.get("n_inconsistent", 0) or 0)
    return s


def _ensure_xyz_name(fname: str) -> str:
    """Some detectors strip ``.xyz`` — normalise."""
    return fname if fname.endswith(".xyz") else fname + ".xyz"


def load_severity(archive_dir: Path, archive_label: str
                  ) -> Tuple[Dict[str, float], Dict[str, Dict[str, float]]]:
    """Load per-file composite severity for an archive.

    Returns
    -------
    composite : {fname: total severity}
    detail    : {fname: {detector_suffix: per_detector_severity}}

    JSONL files live as siblings to the archive dir:
        ``<archive_dir>.parent/<archive_label>_<suffix>.jsonl``
    """
    parent = archive_dir.parent
    composite: Dict[str, float] = defaultdict(float)
    detail: Dict[str, Dict[str, float]] = defaultdict(dict)
    for suffix in DETECTOR_SUFFIXES:
        p = parent / f"{archive_label}_{suffix}.jsonl"
        if not p.exists() or p.stat().st_size == 0:
            continue
        try:
            with p.open() as fh:
                for line in fh:
                    line = line.strip()
                    if not line:
                        continue
                    try:
                        rec = json.loads(line)
                    except json.JSONDecodeError:
                        continue
                    fname = _ensure_xyz_name(rec.get("file") or "")
                    if not fname:
                        continue
                    s = _record_severity(suffix, rec)
                    if s:
                        composite[fname] += s
                        detail[fname][suffix] = (
                            detail[fname].get(suffix, 0.0) + s
                        )
        except Exception:
            continue
    return composite, detail


# ---------------------------------------------------------------------------
# Per-file fingerprint (top contributing detectors)
# ---------------------------------------------------------------------------
def fingerprint(detail: Dict[str, float], top_n: int = 3) -> str:
    if not detail:
        return "none"
    items = sorted(detail.items(), key=lambda t: -t[1])[:top_n]
    return ", ".join(f"{k}:{v:.1f}" for k, v in items)


# ---------------------------------------------------------------------------
# Triage core
# ---------------------------------------------------------------------------
def triage(curr_dir: Path, ref_dir: Path,
           curr_label: str, ref_label: str,
           regress_threshold: float = 20.0,
           drop_frame_ratio: float = 0.5,
           ) -> Dict:
    """Run full triage.  Returns a structured dict suitable for JSON dump."""
    curr_smi, curr_cls = load_smiles_lookup(curr_dir, curr_label)
    ref_smi, ref_cls = load_smiles_lookup(ref_dir, ref_label)

    curr = scan_archive(curr_dir, smi_lut=curr_smi, cls_lut=curr_cls)
    ref = scan_archive(ref_dir, smi_lut=ref_smi, cls_lut=ref_cls)

    curr_sev, curr_detail = load_severity(curr_dir, curr_label)
    ref_sev, ref_detail = load_severity(ref_dir, ref_label)

    all_files = sorted(set(curr.keys()) | set(ref.keys()))

    lost: List[Dict] = []
    new: List[Dict] = []
    preserved: List[Dict] = []
    dropped_frames: List[Dict] = []

    # Per-class aggregation buckets
    per_class_counts: Dict[str, Dict[str, int]] = defaultdict(
        lambda: defaultdict(int))

    for fname in all_files:
        c = curr.get(fname)
        r = ref.get(fname)
        in_c = c is not None and c["n_frames"] > 0
        in_r = r is not None and r["n_frames"] > 0
        # SMILES + class from whichever side has it
        smi = (c["smi"] if c and c["smi"] else
               (r["smi"] if r and r["smi"] else ""))
        cls = (c["class"] if c and c["class"] != "unknown" else
               (r["class"] if r and r["class"] != "unknown" else
                _fallback_class(fname)))

        n_c = c["n_frames"] if c else 0
        n_r = r["n_frames"] if r else 0

        if in_r and not in_c:
            lost.append({
                "file": fname, "smi": smi, "class": cls,
                "n_frames_ref": n_r, "n_frames_curr": 0,
            })
            per_class_counts[cls]["LOST"] += 1
        elif in_c and not in_r:
            new.append({
                "file": fname, "smi": smi, "class": cls,
                "n_frames_curr": n_c, "n_frames_ref": 0,
            })
            per_class_counts[cls]["NEW"] += 1
        elif in_c and in_r:
            sev_c = curr_sev.get(fname, 0.0)
            sev_r = ref_sev.get(fname, 0.0)
            delta = sev_c - sev_r
            row = {
                "file": fname, "smi": smi, "class": cls,
                "n_frames_curr": n_c, "n_frames_ref": n_r,
                "severity_curr": round(sev_c, 2),
                "severity_ref": round(sev_r, 2),
                "delta_severity": round(delta, 2),
                "fingerprint_curr": fingerprint(curr_detail.get(fname, {})),
                "fingerprint_ref": fingerprint(ref_detail.get(fname, {})),
            }
            # Frame-coverage regression: less than half the frames
            if n_r > 0 and n_c < drop_frame_ratio * n_r:
                row["n_frames_drop_pct"] = round(
                    100.0 * (n_r - n_c) / n_r, 1)
                dropped_frames.append(row)
                per_class_counts[cls]["DROPPED-FRAMES"] += 1
            if delta > regress_threshold:
                per_class_counts[cls]["REGRESSED"] += 1
            elif delta < -regress_threshold:
                per_class_counts[cls]["IMPROVED"] += 1
            else:
                per_class_counts[cls]["STABLE"] += 1
            preserved.append(row)

    # Sort
    lost.sort(key=lambda r: -r["n_frames_ref"])
    new.sort(key=lambda r: -r["n_frames_curr"])
    dropped_frames.sort(key=lambda r: -r.get("n_frames_drop_pct", 0))
    regressed = sorted(
        [r for r in preserved if r["delta_severity"] > regress_threshold],
        key=lambda r: -r["delta_severity"],
    )
    improved = sorted(
        [r for r in preserved if r["delta_severity"] < -regress_threshold],
        key=lambda r: r["delta_severity"],
    )

    # Aggregate-trap detection: per-class wins-losses
    aggregate_trap: List[Dict] = []
    for cls, counts in per_class_counts.items():
        regs = counts.get("REGRESSED", 0) + counts.get("LOST", 0)
        imps = counts.get("IMPROVED", 0) + counts.get("NEW", 0)
        net = imps - regs
        # Flag if net negative AND aggregate would mask it
        if regs > 0 and net <= 0:
            aggregate_trap.append({
                "class": cls,
                "n_regressed": counts.get("REGRESSED", 0),
                "n_lost": counts.get("LOST", 0),
                "n_improved": counts.get("IMPROVED", 0),
                "n_new": counts.get("NEW", 0),
                "n_dropped_frames": counts.get("DROPPED-FRAMES", 0),
                "net": net,
            })

    summary = {
        "current_archive": curr_label,
        "reference_archive": ref_label,
        "n_files_current": sum(1 for v in curr.values() if v["n_frames"] > 0),
        "n_files_reference": sum(1 for v in ref.values() if v["n_frames"] > 0),
        "n_lost": len(lost),
        "n_new": len(new),
        "n_preserved": len(preserved),
        "n_dropped_frames": len(dropped_frames),
        "n_regressed": len(regressed),
        "n_improved": len(improved),
        "regress_threshold": regress_threshold,
        "drop_frame_ratio": drop_frame_ratio,
        "per_class": {
            cls: dict(counts) for cls, counts in per_class_counts.items()
        },
        "aggregate_trap_warnings": aggregate_trap,
        "lost": lost,
        "new": new,
        "dropped_frames": dropped_frames,
        "regressed": regressed,
        "improved": improved,
    }
    return summary


# ---------------------------------------------------------------------------
# Rendering
# ---------------------------------------------------------------------------
def _fmt_smi(smi: str, n: int = 60) -> str:
    if not smi:
        return "-"
    return smi if len(smi) <= n else smi[: n - 1] + "…"


def render_markdown(summary: Dict, out_path: Path) -> None:
    lines: List[str] = []
    curr = summary["current_archive"]
    ref = summary["reference_archive"]
    lines.append(f"# Regression Triage — `{curr}` vs `{ref}`")
    lines.append("")
    lines.append(f"- date: {date.today().isoformat()}")
    lines.append(f"- files current: {summary['n_files_current']}")
    lines.append(f"- files reference: {summary['n_files_reference']}")
    lines.append(f"- regress threshold (Δ severity): "
                 f"{summary['regress_threshold']}")
    lines.append(f"- drop-frame ratio: < "
                 f"{summary['drop_frame_ratio']:.2f} × reference")
    lines.append("")
    lines.append("## Headline")
    lines.append("")
    lines.append(
        f"- **LOST**: {summary['n_lost']}    "
        f"**NEW**: {summary['n_new']}    "
        f"**REGRESSED**: {summary['n_regressed']}    "
        f"**IMPROVED**: {summary['n_improved']}    "
        f"**DROPPED-FRAMES**: {summary['n_dropped_frames']}"
    )
    lines.append("")

    # 1. LOST
    lines.append("## 1. LOST SMILES (in reference, absent/empty in current)")
    lines.append("")
    if not summary["lost"]:
        lines.append("_None_")
    else:
        lines.append("| file | class | n_frames_ref | smiles |")
        lines.append("|---|---|---:|---|")
        for r in summary["lost"][:20]:
            lines.append(
                f"| `{r['file']}` | {r['class']} | "
                f"{r['n_frames_ref']} | `{_fmt_smi(r['smi'])}` |"
            )
        if len(summary["lost"]) > 20:
            lines.append(f"| _+{len(summary['lost']) - 20} more_ | | | |")
    lines.append("")

    # 2. REGRESSED
    lines.append("## 2. REGRESSED SMILES (top-20 by Δ severity)")
    lines.append("")
    if not summary["regressed"]:
        lines.append("_None above threshold_")
    else:
        lines.append(
            "| file | class | Δ severity | curr | ref | "
            "top-detectors-curr |"
        )
        lines.append("|---|---|---:|---:|---:|---|")
        for r in summary["regressed"][:20]:
            lines.append(
                f"| `{r['file']}` | {r['class']} | "
                f"{r['delta_severity']:+.1f} | {r['severity_curr']:.1f} | "
                f"{r['severity_ref']:.1f} | "
                f"{r['fingerprint_curr']} |"
            )
    lines.append("")

    # 3. DROPPED-FRAMES
    lines.append("## 3. DROPPED-FRAMES (top-20 coverage regression)")
    lines.append("")
    if not summary["dropped_frames"]:
        lines.append("_None_")
    else:
        lines.append(
            "| file | class | n_curr | n_ref | drop% |"
        )
        lines.append("|---|---|---:|---:|---:|")
        for r in summary["dropped_frames"][:20]:
            lines.append(
                f"| `{r['file']}` | {r['class']} | "
                f"{r['n_frames_curr']} | {r['n_frames_ref']} | "
                f"{r.get('n_frames_drop_pct', 0):.1f}% |"
            )
    lines.append("")

    # 4. NEW
    lines.append("## 4. NEW SMILES (in current, absent in reference — rare)")
    lines.append("")
    if not summary["new"]:
        lines.append("_None_")
    else:
        lines.append("| file | class | n_frames_curr |")
        lines.append("|---|---|---:|")
        for r in summary["new"][:5]:
            lines.append(
                f"| `{r['file']}` | {r['class']} | "
                f"{r['n_frames_curr']} |"
            )
        if len(summary["new"]) > 5:
            lines.append(f"| _+{len(summary['new']) - 5} more_ | | |")
    lines.append("")

    # 5. Per-class summary
    lines.append("## 5. Per-class summary")
    lines.append("")
    lines.append(
        "| class | preserved-stable | preserved-improved | "
        "preserved-regressed | lost | new | dropped-frames | "
        "**net** |"
    )
    lines.append("|---|---:|---:|---:|---:|---:|---:|---:|")
    classes_order = ["sigma", "hapto", "multi-sigma", "multi-hapto",
                     "no_metal"]
    seen_classes = set(summary["per_class"].keys())
    for cls in classes_order + sorted(seen_classes - set(classes_order)):
        if cls not in summary["per_class"]:
            continue
        c = summary["per_class"][cls]
        stable = c.get("STABLE", 0)
        imp = c.get("IMPROVED", 0)
        reg = c.get("REGRESSED", 0)
        lost_n = c.get("LOST", 0)
        new_n = c.get("NEW", 0)
        df = c.get("DROPPED-FRAMES", 0)
        net = (imp + new_n) - (reg + lost_n)
        lines.append(
            f"| **{cls}** | {stable} | {imp} | {reg} | {lost_n} | "
            f"{new_n} | {df} | **{net:+d}** |"
        )
    lines.append("")

    # 6. Aggregate-trap warnings
    lines.append("## 6. Aggregate-trap warnings")
    lines.append("")
    if not summary["aggregate_trap_warnings"]:
        lines.append("_No per-class aggregate-trap detected_")
    else:
        lines.append(
            "Classes where regressions + losses exceed improvements + new — "
            "aggregate metric may mask the per-class regression "
            "(Anti-Pattern #2)."
        )
        lines.append("")
        lines.append(
            "| class | regressed | lost | improved | new | net |"
        )
        lines.append("|---|---:|---:|---:|---:|---:|")
        for w in summary["aggregate_trap_warnings"]:
            lines.append(
                f"| **{w['class']}** | {w['n_regressed']} | {w['n_lost']} | "
                f"{w['n_improved']} | {w['n_new']} | "
                f"**{w['net']:+d}** |"
            )
    lines.append("")

    out_path.write_text("\n".join(lines))


def render_actionable(summary: Dict, out_path: Path) -> None:
    """Plain-text list of files to forward to a forensik subagent."""
    seen = set()
    rows: List[str] = []
    rows.append("# Regression triage actionable list — "
                f"{summary['current_archive']} vs "
                f"{summary['reference_archive']}")
    rows.append("# class    file    smi    reason")
    for r in summary["lost"]:
        if r["file"] in seen:
            continue
        seen.add(r["file"])
        rows.append(f"{r['class']}\t{r['file']}\t{r['smi']}\tLOST")
    for r in summary["regressed"]:
        if r["file"] in seen:
            continue
        seen.add(r["file"])
        rows.append(
            f"{r['class']}\t{r['file']}\t{r['smi']}\t"
            f"REGRESSED dΔ={r['delta_severity']:+.1f}"
        )
    for r in summary["dropped_frames"]:
        if r["file"] in seen:
            continue
        seen.add(r["file"])
        rows.append(
            f"{r['class']}\t{r['file']}\t{r['smi']}\t"
            f"DROPPED-FRAMES "
            f"{r.get('n_frames_drop_pct', 0):.0f}%"
        )
    out_path.write_text("\n".join(rows) + "\n")


# ---------------------------------------------------------------------------
# Entrypoint
# ---------------------------------------------------------------------------
def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("current",
                    help="current (HEAD) archive directory")
    ap.add_argument("reference",
                    help="reference (previous validated) archive directory")
    ap.add_argument("--out-prefix", default=None,
                    help="output prefix; default reports/regression_triage_"
                         "<curr>_vs_<ref>_<date>")
    ap.add_argument("--regress-threshold", type=float, default=20.0,
                    help="Δ severity threshold (default 20.0)")
    ap.add_argument("--drop-frame-ratio", type=float, default=0.5,
                    help="Frame coverage drop threshold "
                         "(default <0.5×reference)")
    args = ap.parse_args()

    curr_dir = Path(args.current).resolve()
    ref_dir = Path(args.reference).resolve()
    if not curr_dir.is_dir():
        print(f"ERROR: {curr_dir} not a directory", file=sys.stderr)
        return 2
    if not ref_dir.is_dir():
        print(f"ERROR: {ref_dir} not a directory", file=sys.stderr)
        return 2

    curr_label = curr_dir.name
    ref_label = ref_dir.name
    today = date.today().isoformat().replace("-", "")

    if args.out_prefix:
        prefix = Path(args.out_prefix)
    else:
        prefix = (REPORTS_DIR /
                  f"regression_triage_{curr_label}_vs_{ref_label}_{today}")
    prefix.parent.mkdir(parents=True, exist_ok=True)

    print(f"[regression_triage] scanning current   {curr_dir}", flush=True)
    print(f"[regression_triage] scanning reference {ref_dir}", flush=True)
    summary = triage(
        curr_dir, ref_dir, curr_label, ref_label,
        regress_threshold=args.regress_threshold,
        drop_frame_ratio=args.drop_frame_ratio,
    )

    json_path = prefix.with_suffix(".json")
    md_path = prefix.with_suffix(".md")
    actionable_path = (
        prefix.parent / f"regression_triage_actionable_{today}.txt"
    )

    json_path.write_text(json.dumps(summary, indent=2, default=str))
    render_markdown(summary, md_path)
    render_actionable(summary, actionable_path)

    print(f"[regression_triage] wrote {json_path}", flush=True)
    print(f"[regression_triage] wrote {md_path}", flush=True)
    print(f"[regression_triage] wrote {actionable_path}", flush=True)
    print(
        f"[regression_triage] summary: "
        f"LOST={summary['n_lost']} "
        f"NEW={summary['n_new']} "
        f"REGRESSED={summary['n_regressed']} "
        f"IMPROVED={summary['n_improved']} "
        f"DROPPED-FRAMES={summary['n_dropped_frames']}",
        flush=True,
    )
    if summary["aggregate_trap_warnings"]:
        for w in summary["aggregate_trap_warnings"]:
            print(
                f"[regression_triage] AGGREGATE-TRAP class={w['class']} "
                f"net={w['net']:+d} "
                f"(reg={w['n_regressed']} lost={w['n_lost']} "
                f"imp={w['n_improved']} new={w['n_new']})",
                flush=True,
            )

    return 0


if __name__ == "__main__":
    sys.exit(main())
