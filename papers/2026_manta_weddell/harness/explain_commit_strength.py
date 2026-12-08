#!/usr/bin/env python3
"""
Commit-Strength git-diff Explainer for DELFIN
==============================================

For each winning commit identified by per_class_winner_map.py, generate a
markdown report explaining WHY it wins certain axes:

  1. Pull commit metadata (hash, date, subject, author).
  2. List files changed vs parent (git diff --stat, filtered to delfin/).
  3. Identify the pool(s) attributed to this commit and to its parent.
  4. Compute metric deltas on the won axes (commit pool vs parent pool).
  5. Generate a hypothesis: which file-name keyword correlates with which
     metric category? (file 'hapto' -> hapto_* metrics, 'mogul' -> mogul_*, ...)
  6. Cross-reference winner_map_PARTIAL.csv to add "beats X by Y%, loses to Z".

Inputs (read-only)
------------------
  - ~/agent_workspace/MANTA/SCRIPTS/winner_map_PARTIAL.csv
  - ~/agent_workspace/MANTA/SCRIPTS/commit_strengths_PARTIAL.csv
  - ~/agent_workspace/MANTA/_MANTA_INVENTORY.csv
  - ~/agent_workspace/MANTA/REPORTS/reports/all_metrics_*.json
  - git -C ~/ComPlat/DELFIN ...   (commit info, diff stat)

Outputs
-------
  - ~/agent_workspace/MANTA/REPORTS/commit_strength_explanations/<commit>.md
  - ~/agent_workspace/MANTA/REPORTS/commit_strength_explanations/INDEX.md

Usage
-----
    python3 explain_commit_strength.py                # top 20 winners
    python3 explain_commit_strength.py --top 30
    python3 explain_commit_strength.py --commit 0df554d
    python3 explain_commit_strength.py --outdir /tmp/explain

DEFENSIVE
---------
  * Commit unreachable in git -> skipped + noted in INDEX.
  * No pool found for commit -> reports "No measured pool; relying on
    inventory snippet" and skips metric-delta.
  * No parent pool -> reports "No comparable parent pool; absolute
    values only" and skips delta.
  * Metric missing in JSON -> blank cell, no crash.
"""
from __future__ import annotations

# Paths of the paper's working tree: PAPER_WORKSPACE (default ~/agent_workspace) and PAPER_HOME
# (default ~) replace the absolute locations of the original runs (see papers/2026_manta_weddell/README.md).
def _paper_path(rel, workspace=False):
    import os as _os
    if workspace:
        base = _os.environ.get('PAPER_WORKSPACE') or _os.path.expanduser('~/agent_workspace')
    else:
        base = _os.environ.get('PAPER_HOME') or _os.path.expanduser('~')
    return _os.path.join(base, rel)


import argparse
import csv
import json
import os
import re
import subprocess
import sys
from collections import defaultdict
from dataclasses import dataclass, field
from typing import Optional

# ----------------- paths -----------------
DELFIN_REPO = _paper_path("ComPlat/DELFIN")
MANTA_ROOT = _paper_path("MANTA", workspace=True)
WINNER_MAP = os.path.join(MANTA_ROOT, "SCRIPTS", "winner_map_PARTIAL.csv")
COMMIT_STRENGTHS = os.path.join(MANTA_ROOT, "SCRIPTS", "commit_strengths_PARTIAL.csv")
INVENTORY = os.path.join(MANTA_ROOT, "_MANTA_INVENTORY.csv")
REPORTS_DIR = os.path.join(MANTA_ROOT, "REPORTS", "reports")
OUT_DEFAULT = os.path.join(MANTA_ROOT, "REPORTS", "commit_strength_explanations")

# ----------------- file-name -> metric-category keyword map -----------------
# When a commit touches a file whose name matches one of these substrings,
# we hypothesize the metric categories listed are causally affected.
FILE_TO_CATEGORY = {
    "hapto": ["hapto_count", "hapto_geom", "haxis", "brid_hapto"],
    "sandwich": ["hapto_count", "hapto_geom", "haxis", "sandwich"],
    "piano": ["hapto_count", "hapto_geom", "haxis"],
    "mogul": ["mogul_total", "mogul_n_classes", "mogul_median"],
    "ccdc": ["mogul_total", "mogul_n_classes", "mogul_median"],
    "electron": ["coord_pct", "cn_mean_intactness", "poly", "cshm", "mogul_total", "mogul_n_classes", "mogul_median"],
    "18electron": ["coord_pct", "cn_mean_intactness", "poly", "cshm", "mogul_total", "mogul_n_classes", "mogul_median"],
    "polyhedron": ["poly_mean_dev", "poly_max_dev", "cshm"],
    "polya": ["polya_frac_full_completeness", "isocov", "stereo"],
    "isomer": ["isocov", "polya_frac", "stereo"],
    "stereo": ["stereo_pct", "stereo_n"],
    "cremer_pople": ["polya_frac", "isocov", "topo"],
    "conformer": ["polya_frac", "isocov", "topo"],
    "chelate": ["chelate_planar", "topo_pct", "F3_bond", "F3_angle"],
    "ring": ["topo_pct", "F20_h_planar", "pi_planar"],
    "macrocycle": ["macrocycle", "topo_pct"],
    "bridge": ["brid_hapto", "macrocycle", "topo"],
    "topology": ["topo_pct", "topo_iso", "topo_mean"],
    "graph": ["topo_pct", "topo_iso", "topo_mean"],
    "collapse": ["structqual_heavy_collapse", "structqual_fail", "ligcollapse"],
    "decollapse": ["structqual_heavy_collapse", "structqual_fail"],
    "vdw": ["vdw_n_clashes", "inter_pct", "h_clash"],
    "clash": ["vdw_n_clashes", "inter_pct", "h_clash", "interlig"],
    "interlig": ["interlig_n_viol", "inter_pct", "inter_worst_ratio"],
    "sterics": ["interlig", "inter_pct", "vdw"],
    "h_": ["h_clash", "amine_h", "F20_h_planar", "tri_per_1k"],
    "amine_h": ["amine_h_pct", "amine_h_correct"],
    "hydrogen": ["h_clash", "amine_h", "tri_per_1k"],
    "h_projection": ["F20_h_planar", "amine_h", "h_clash"],
    "pi_h_projector": ["F20_h_planar", "amine_h", "pi_planar"],
    "sp2": ["F20_h_planar", "pi_planar", "F25_sp3N"],
    "sp3": ["F25_sp3N_pyr"],
    "aromatic": ["F20_h_planar", "pi_planar", "aromatic_ring_scale", "bondlen"],
    "bond_decollapse": ["F3_bond", "bondlen_pct_outliers", "structqual_heavy_collapse"],
    "bondlen": ["bondlen_pct_outliers", "F3_bond"],
    "angle": ["F3_angle"],
    "bond": ["F3_bond", "bondlen_pct_outliers"],
    "funcgroup": ["F23_funcgrp", "F24_amide", "funcgroup_violations", "methylq", "nitrate"],
    "funcgrp": ["F23_funcgrp", "F24_amide", "funcgroup_violations"],
    "nitrate": ["nitrate_pct"],
    "amide": ["F24_amide"],
    "methyl": ["methylq_pct"],
    "vsepr": ["coord_pct", "poly_mean_dev"],
    "geometry": ["poly", "cshm"],
    "dispatch": ["topo_pct", "cn_mean_intactness"],
    "perclass": ["topo_pct", "cn_mean_intactness", "poly"],
    "fpcfd": ["topo_pct"],
    "relax": ["F3_bond", "F3_angle", "bondlen_pct_outliers"],
    "grip": ["F3_bond", "F3_angle", "interlig", "topo_pct"],
    "uff": ["F3_bond", "F3_angle"],
    "ligand_relax": ["F3_bond", "F3_angle"],
    "torsion": ["F25_sp3N", "stereo_pct"],
    "berry": ["poly", "cshm"],
    "tbp": ["poly", "cshm"],
    "spy5": ["poly", "cshm"],
    "cn5": ["poly", "cshm"],
    "high_cn": ["poly", "cshm", "coord_pct"],
    "pincer": ["topo_pct", "chelate_planar"],
    "cyclometall": ["topo_pct", "stereo_pct"],
    "tridentate": ["chelate_planar", "topo_pct"],
    "bidentate": ["chelate_planar", "topo_pct"],
    "monodentate": ["coord_pct"],
    "assemble": ["coord_pct", "poly", "cshm", "topo_pct"],
    "converter": ["coord_pct", "poly", "topo_pct"],
    "fffree": ["F3_bond", "F3_angle", "coord_pct", "poly", "topo_pct", "cshm"],
    "construct": ["coord_pct", "poly", "cshm", "topo_pct"],
    "builder": ["coord_pct", "poly", "cshm", "topo_pct"],
    "embed": ["F3_bond", "F3_angle", "topo_pct", "poly"],
    "dg_bounds": ["F3_bond", "F3_angle", "topo_pct", "poly", "interlig"],
    "distance_geometry": ["F3_bond", "F3_angle", "topo_pct", "poly"],
}

# ----------------- magnitude tagging -----------------
def magnitude_tag(rel_delta: float) -> str:
    """Categorize a relative delta for human-friendly markdown."""
    if rel_delta is None:
        return ""
    a = abs(rel_delta)
    if a >= 0.5:
        return "HUGE"
    if a >= 0.20:
        return "BIG"
    if a >= 0.05:
        return "MEDIUM"
    if a >= 0.01:
        return "SMALL"
    return "tiny"


def regression_marker(rel_delta: float, direction: str) -> str:
    """+ symbol if direction matches improvement, - if regression."""
    if rel_delta is None:
        return ""
    is_improvement = (rel_delta < 0 and direction == "min") or (rel_delta > 0 and direction == "max")
    return "WIN" if is_improvement else "REGRESSION"


# ----------------- git helpers -----------------
def git_run(*args: str) -> str:
    """Run a git command in DELFIN_REPO, return stdout (decoded). Empty on failure."""
    try:
        out = subprocess.run(
            ["git", "-C", DELFIN_REPO, *args],
            capture_output=True, text=True, timeout=30, check=False,
        )
        return out.stdout.strip()
    except Exception as e:
        return f"<git error: {e}>"


def commit_exists(sha: str) -> bool:
    return bool(git_run("rev-parse", "--verify", "--quiet", sha))


def commit_meta(sha: str) -> dict:
    """Return dict with full_sha, date, author, subject, body, parent."""
    if not commit_exists(sha):
        return {"full_sha": "", "date": "", "author": "", "subject": "<unreachable>", "body": "", "parent": ""}
    fmt = "%H%x1f%ai%x1f%an%x1f%s%x1f%b%x1f%P"
    raw = git_run("log", "-1", f"--format={fmt}", sha)
    if not raw:
        return {"full_sha": "", "date": "", "author": "", "subject": "", "body": "", "parent": ""}
    parts = raw.split("\x1f")
    return {
        "full_sha": parts[0] if len(parts) > 0 else "",
        "date": parts[1] if len(parts) > 1 else "",
        "author": parts[2] if len(parts) > 2 else "",
        "subject": parts[3] if len(parts) > 3 else "",
        "body": parts[4].strip() if len(parts) > 4 else "",
        "parent": (parts[5].split()[0] if len(parts) > 5 and parts[5].strip() else ""),
    }


def files_changed(sha: str, parent: str) -> list[tuple[str, int, int]]:
    """Return list of (path, +lines, -lines) for files changed in commit vs parent.
    Filtered to delfin/ + tests/ scope; falls back to all files if those are empty."""
    if not parent or not commit_exists(parent):
        # initial commit or unreachable parent -> use --stat against empty tree
        raw = git_run("show", "--numstat", "--format=", sha)
    else:
        raw = git_run("diff", "--numstat", f"{parent}..{sha}")
    out = []
    for line in raw.splitlines():
        line = line.strip()
        if not line:
            continue
        parts = line.split("\t")
        if len(parts) < 3:
            continue
        try:
            adds = int(parts[0]) if parts[0] != "-" else 0
            dels = int(parts[1]) if parts[1] != "-" else 0
        except ValueError:
            adds, dels = 0, 0
        path = parts[2]
        out.append((path, adds, dels))
    return out


def classify_file_change(path: str, adds: int, dels: int, parent: str, sha: str) -> str:
    """Tag (NEW), (DELETED), (MODIFIED)."""
    if not parent:
        return "NEW"
    # ask git whether file existed in parent
    parent_exists = bool(git_run("cat-file", "-e", f"{parent}:{path}").strip() == "" and
                         subprocess.run(["git", "-C", DELFIN_REPO, "cat-file", "-e", f"{parent}:{path}"],
                                        capture_output=True).returncode == 0)
    sha_exists = (subprocess.run(["git", "-C", DELFIN_REPO, "cat-file", "-e", f"{sha}:{path}"],
                                 capture_output=True).returncode == 0)
    if not parent_exists and sha_exists:
        return "NEW"
    if parent_exists and not sha_exists:
        return "DELETED"
    return "MODIFIED"


# ----------------- inventory + metrics -----------------
@dataclass
class PoolRow:
    pool_name: str
    n_total: int
    n_built: int
    build_pct: float
    commit: str
    confidence: str
    subject: str


def load_inventory() -> dict[str, list[PoolRow]]:
    """commit_short -> list of pool rows."""
    out: dict[str, list[PoolRow]] = defaultdict(list)
    if not os.path.exists(INVENTORY):
        return out
    with open(INVENTORY, newline="") as f:
        rdr = csv.DictReader(f)
        for row in rdr:
            commit = (row.get("commit") or "").strip()
            if not commit:
                continue
            try:
                n_total = int(float(row.get("n_total") or 0))
            except Exception:
                n_total = 0
            try:
                n_built = int(float(row.get("n_built") or 0))
            except Exception:
                n_built = 0
            try:
                bp = float(row.get("build_pct") or 0)
            except Exception:
                bp = 0.0
            out[commit].append(PoolRow(
                pool_name=row.get("pool_name", "").strip(),
                n_total=n_total,
                n_built=n_built,
                build_pct=bp,
                commit=commit,
                confidence=(row.get("confidence") or "").strip(),
                subject=(row.get("commit_subject") or "").strip(),
            ))
    return out


def load_metrics_for_pool(pool_name: str) -> Optional[dict]:
    """Load all_metrics_<pool>.json. Return None if missing.

    Pool names in the inventory sometimes carry prefixes the JSON file does
    not (e.g. `smokes_stack-eqn-after` in inventory vs
    `all_metrics_stack-eqn-after.json` on disk, or `pools_<X>` vs `<X>`).
    Try several name variants in order.
    """
    name_variants = [pool_name]
    for prefix in ("smokes_", "pools_", "_duplicates_"):
        if pool_name.startswith(prefix):
            name_variants.append(pool_name[len(prefix):])
    # also without trailing -baseline-OFF etc — keep simple, just the prefix strip
    candidates = []
    for n in name_variants:
        candidates.append(f"all_metrics_{n}.json")
        candidates.append(f"all_metrics_{n}_FULL.json")
    for c in candidates:
        p = os.path.join(REPORTS_DIR, c)
        if os.path.exists(p):
            try:
                with open(p) as f:
                    data = json.load(f)
                metrics = dict(data.get("metrics", {}))
                # merge in pool-level mogul-agg derived metrics if a matching
                # mogul_agg_*.json exists for this pool's commit short-hash
                return {"raw": data, "metrics": metrics, "json_path": p}
            except Exception:
                continue
    return None


def load_mogul_metrics_for_commit(commit_short: str) -> dict:
    """Scan mogul_agg_*<commit_short>*.json and emit the per-file scalars used
    by per_class_winner_map.py: mogul_total_severity_per_file,
    mogul_median_sev_mad_p50, mogul_n_classes_per_file.
    Returns empty dict on no-match."""
    import glob
    pattern = os.path.join(REPORTS_DIR, f"mogul_agg_*{commit_short[:7]}*.json")
    matches = sorted(glob.glob(pattern))
    if not matches:
        return {}
    # prefer largest sample (v2 / sample2000) — sort by size
    matches.sort(key=lambda p: -os.path.getsize(p))
    for p in matches:
        try:
            with open(p) as f:
                d = json.load(f)
            n_files = d.get("n_files_scanned", 0)
            classes = d.get("classes", [])
            if not n_files or not classes:
                continue
            tot_sev = sum((c.get("total_severity") or 0.0) for c in classes)
            sevs = [c.get("mad_p50") for c in classes if isinstance(c.get("mad_p50"), (int, float))]
            sevs.sort()
            med = sevs[len(sevs)//2] if sevs else None
            return {
                "mogul_total_severity_per_file": tot_sev / n_files,
                "mogul_median_sev_mad_p50": med,
                "mogul_n_classes_per_file": len(classes) / n_files,
                "_mogul_agg_path": p,
            }
        except Exception:
            continue
    return {}


def best_pool_for_commit(commit: str, inv: dict[str, list[PoolRow]]) -> Optional[PoolRow]:
    """Pick the largest-built measured pool for this commit (one with all_metrics JSON).
    Accepts either a 7-char short hash or a full 40-char SHA — the inventory
    only stores short hashes, so we normalize to the first 7 chars."""
    short = commit[:7] if commit else commit
    pools = inv.get(commit, []) or inv.get(short, [])
    pools = sorted(pools, key=lambda p: (-p.n_built, p.build_pct < 90))
    for p in pools:
        if load_metrics_for_pool(p.pool_name) is not None:
            return p
    if pools:
        return pools[0]
    return None


# ----------------- winner-map ingestion -----------------
@dataclass
class AxisWin:
    class_: str
    category: str
    axis: str
    direction: str
    best_value: float
    runner_up_commit: str
    runner_up_value: float


def load_winner_map() -> tuple[dict[str, list[AxisWin]], dict[tuple[str, str], list[tuple[str, float]]]]:
    """Returns:
        wins_per_commit: commit -> list of AxisWin entries it leads.
        all_competitors_for_axis: (class, axis) -> list of (commit, value).
    Reads winner_map_PARTIAL.csv.
    """
    wins: dict[str, list[AxisWin]] = defaultdict(list)
    if not os.path.exists(WINNER_MAP):
        return wins, {}
    with open(WINNER_MAP, newline="") as f:
        rdr = csv.DictReader(f)
        for row in rdr:
            best_c = (row.get("best_commit") or "").strip()
            if not best_c:
                continue
            try:
                bv = float(row.get("best_value_raw") or "nan")
            except Exception:
                bv = float("nan")
            try:
                rv = float(row.get("runner_up_value_raw") or "nan")
            except Exception:
                rv = float("nan")
            wins[best_c].append(AxisWin(
                class_=row["class"],
                category=row["category"],
                axis=row["axis"],
                direction=row["direction"],
                best_value=bv,
                runner_up_commit=(row.get("runner_up_commit") or "").strip(),
                runner_up_value=rv,
            ))
    return wins, {}


def load_commit_strengths() -> list[dict]:
    """Read commit_strengths_PARTIAL.csv sorted by n_axes_won descending."""
    rows = []
    if not os.path.exists(COMMIT_STRENGTHS):
        return rows
    with open(COMMIT_STRENGTHS, newline="") as f:
        rdr = csv.DictReader(f)
        for row in rdr:
            try:
                row["_n"] = int(row.get("n_axes_won", 0))
            except Exception:
                row["_n"] = 0
            rows.append(row)
    rows.sort(key=lambda r: -r["_n"])
    return rows


# ----------------- metric-delta computation -----------------
def compute_metric_deltas(commit_pool: PoolRow, parent_pool: Optional[PoolRow],
                          wins: list[AxisWin],
                          commit_sha: Optional[str] = None,
                          parent_sha: Optional[str] = None) -> list[dict]:
    """For each won axis, compute parent_value, commit_value, abs delta, rel delta.
    Returns list of dicts."""
    commit_data = load_metrics_for_pool(commit_pool.pool_name) if commit_pool else None
    parent_data = load_metrics_for_pool(parent_pool.pool_name) if parent_pool else None
    cm = dict((commit_data or {}).get("metrics", {}))
    pm = dict((parent_data or {}).get("metrics", {}))
    # merge in mogul-derived axes from mogul_agg_*<commit>*.json
    if commit_sha:
        cm.update(load_mogul_metrics_for_commit(commit_sha))
    if parent_sha:
        pm.update(load_mogul_metrics_for_commit(parent_sha))
    rows = []
    seen = set()
    for w in wins:
        key = w.axis
        if key in seen:
            continue
        seen.add(key)
        v_c = cm.get(w.axis)
        v_p = pm.get(w.axis)
        if isinstance(v_c, (int, float)) and isinstance(v_p, (int, float)) and v_p not in (0,):
            try:
                rel = (v_c - v_p) / abs(v_p) if v_p != 0 else None
            except Exception:
                rel = None
        elif isinstance(v_c, (int, float)) and isinstance(v_p, (int, float)) and v_p == 0:
            rel = None if v_c == 0 else float("inf") * (1 if v_c > 0 else -1)
        else:
            rel = None
        rows.append({
            "axis": w.axis,
            "class": w.class_,
            "category": w.category,
            "direction": w.direction,
            "parent_val": v_p,
            "commit_val": v_c,
            "abs_delta": (v_c - v_p) if (isinstance(v_c, (int, float)) and isinstance(v_p, (int, float))) else None,
            "rel_delta": rel,
            "runner_up_commit": w.runner_up_commit,
            "runner_up_value": w.runner_up_value,
        })
    return rows


# ----------------- hypothesis generator -----------------
def correlate_files_to_axes(changed_files: list[tuple[str, int, int]],
                            won_axes: list[str]) -> list[tuple[str, list[str], int]]:
    """For each changed file, see whether its name hints at metric categories
    that are present in won_axes. Returns sorted list of (file, matched_axes, total_loc)."""
    out = []
    for path, adds, dels in changed_files:
        lower = path.lower()
        matched_categories: set[str] = set()
        for keyword, categories in FILE_TO_CATEGORY.items():
            if keyword in lower:
                matched_categories.update(categories)
        matched = []
        for ax in won_axes:
            ax_lc = ax.lower()
            for cat in matched_categories:
                if cat.lower() in ax_lc:
                    matched.append(ax)
                    break
        if matched:
            out.append((path, sorted(set(matched)), adds + dels))
    out.sort(key=lambda x: (-len(x[1]), -x[2]))
    return out


# ----------------- markdown rendering -----------------
def fmt_num(v) -> str:
    if v is None:
        return "—"
    if isinstance(v, float):
        if v != v:  # NaN
            return "—"
        if abs(v) >= 1000 or (abs(v) < 0.01 and v != 0):
            return f"{v:.3g}"
        return f"{v:.4f}".rstrip("0").rstrip(".") or "0"
    return str(v)


def fmt_pct(v) -> str:
    if v is None:
        return "—"
    if isinstance(v, float):
        if v != v:
            return "—"
        if v == float("inf"):
            return "+inf"
        if v == float("-inf"):
            return "-inf"
    pct = v * 100.0
    sign = "+" if pct > 0 else ""
    return f"{sign}{pct:.1f}%"


def render_commit_report(commit: str, strength_row: dict, wins: list[AxisWin],
                         inv: dict[str, list[PoolRow]],
                         meta: dict, parent_meta: dict,
                         files: list[tuple[str, int, int]],
                         deltas: list[dict],
                         pool: Optional[PoolRow], parent_pool: Optional[PoolRow],
                         correlations: list[tuple[str, list[str], int]]) -> str:
    L = []
    subj = meta.get("subject") or strength_row.get("commit_subject") or "<unknown>"
    L.append(f"# Commit `{commit}` — {subj}")
    L.append("")
    L.append(f"- **Full SHA**: `{meta.get('full_sha','')}`")
    L.append(f"- **Date**: {meta.get('date','')}")
    L.append(f"- **Author**: {meta.get('author','')}")
    L.append(f"- **Parent**: `{meta.get('parent','')}`" + (f" — {parent_meta.get('subject','')}" if parent_meta else ""))
    L.append(f"- **Axes won (per winner_map)**: {strength_row.get('n_axes_won','?')}")
    L.append(f"- **Categories covered**: {strength_row.get('categories_covered','')}")
    if pool:
        L.append(f"- **Best measured pool**: `{pool.pool_name}` (n_built={pool.n_built}, build_pct={pool.build_pct})")
    else:
        L.append("- **Best measured pool**: (none — commit only seen as runner-up or sample-tag)")
    if parent_pool:
        L.append(f"- **Comparable parent pool**: `{parent_pool.pool_name}` (n_built={parent_pool.n_built})")
    else:
        L.append("- **Comparable parent pool**: (none found — absolute values only)")
    L.append("")

    # body of commit message
    body = (meta.get("body") or "").strip()
    if body:
        L.append("## Commit message body")
        L.append("")
        L.append("```")
        L.append(body[:1200])
        if len(body) > 1200:
            L.append("... (truncated)")
        L.append("```")
        L.append("")

    # files changed
    L.append("## Files changed (vs parent)")
    L.append("")
    if not files:
        L.append("_No file diff available (unreachable parent or initial commit)._")
    else:
        # focus on delfin/ and tests/ first
        delfin_files = [f for f in files if f[0].startswith("delfin/")]
        test_files = [f for f in files if f[0].startswith("tests/")]
        other_files = [f for f in files if not f[0].startswith(("delfin/", "tests/"))]
        total_adds = sum(a for _, a, _ in files)
        total_dels = sum(d for _, _, d in files)
        L.append(f"_Total: {len(files)} files, +{total_adds} / -{total_dels} lines._")
        L.append("")
        L.append("| File | +adds | -dels |")
        L.append("|------|-------|-------|")
        # show up to 30 most-changed
        ranked = sorted(files, key=lambda x: -(x[1] + x[2]))
        for path, adds, dels in ranked[:30]:
            L.append(f"| `{path}` | +{adds} | -{dels} |")
        if len(ranked) > 30:
            L.append(f"| _... {len(ranked)-30} more files omitted_ | | |")
    L.append("")

    # metric deltas
    L.append("## Metric deltas on won axes")
    L.append("")
    if not deltas:
        L.append("_No measured won-axes. (Pool not measured, or runner-up only.)_")
    elif parent_pool is None:
        L.append("_Parent pool unavailable; showing absolute values only._")
        L.append("")
        L.append("| Class | Axis | Direction | Commit value |")
        L.append("|-------|------|-----------|--------------|")
        for d in deltas[:60]:
            L.append(f"| {d['class']} | `{d['axis']}` | {d['direction']} | {fmt_num(d['commit_val'])} |")
    else:
        L.append("| Class | Axis | Direction | Parent | This commit | Δ rel | Tag |")
        L.append("|-------|------|-----------|--------|-------------|-------|-----|")
        for d in deltas[:60]:
            mag = magnitude_tag(d["rel_delta"])
            reg = regression_marker(d["rel_delta"], d["direction"])
            tag = f"{reg}/{mag}" if reg or mag else ""
            L.append(
                f"| {d['class']} | `{d['axis']}` | {d['direction']} | "
                f"{fmt_num(d['parent_val'])} | {fmt_num(d['commit_val'])} | "
                f"{fmt_pct(d['rel_delta'])} | {tag} |"
            )
    L.append("")

    # hypothesis: file -> axis correlations
    L.append("## Hypothesis: which file change drives which metric")
    L.append("")
    if not correlations:
        L.append(
            "_No file-name -> axis-category match found. The wins may come from:\n"
            "(a) integration-level effects (env-flag dispatch, defaults flip);\n"
            "(b) cross-cutting refactors that touch only generic utility modules; or\n"
            "(c) data-side fixes (pool builder, validator config) outside delfin/ proper._"
        )
    else:
        L.append("| File | Likely affects |")
        L.append("|------|----------------|")
        for path, ax_matched, loc in correlations[:15]:
            ax_short = ", ".join(f"`{a}`" for a in ax_matched[:5])
            if len(ax_matched) > 5:
                ax_short += f" (+{len(ax_matched)-5} more)"
            L.append(f"| `{path}` | {ax_short} |")
    L.append("")

    # cross-reference: who does this commit beat and lose to?
    L.append("## Cross-reference: runner-up landscape")
    L.append("")
    runner_counts = defaultdict(int)
    for w in wins:
        if w.runner_up_commit:
            runner_counts[w.runner_up_commit] += 1
    if runner_counts:
        L.append("Commit beats these runners-up on the won axes:")
        L.append("")
        L.append("| Runner-up commit | # axes ceded |")
        L.append("|------------------|--------------|")
        for c, n in sorted(runner_counts.items(), key=lambda kv: -kv[1])[:10]:
            L.append(f"| `{c}` | {n} |")
    else:
        L.append("_No runner-up data available._")
    L.append("")

    # reusability note (descriptive only — no recommendation per task spec)
    L.append("## Reusability snapshot (descriptive)")
    L.append("")
    if files:
        new_modules = [p for p, a, d in files if p.startswith("delfin/") and d == 0 and a >= 30]
        if new_modules:
            L.append("New / large delfin/ modules introduced (candidates for drop-in):")
            for m in new_modules[:10]:
                L.append(f"- `{m}`")
        else:
            L.append("_No NEW large delfin/ modules — change is integration/refactor inside existing files._")
    L.append("")

    L.append("---")
    L.append("")
    L.append(f"_Generated by `explain_commit_strength.py` from winner_map_PARTIAL.csv._")
    L.append("")
    return "\n".join(L)


# ----------------- index renderer -----------------
def render_index(rows: list[dict], details: dict[str, dict]) -> str:
    L = []
    L.append("# Commit Strength Index")
    L.append("")
    L.append("Generated by `explain_commit_strength.py`. Reads `winner_map_PARTIAL.csv` +")
    L.append("`commit_strengths_PARTIAL.csv` (refresh after backfill).")
    L.append("")
    L.append("Sorted by # of (class x axis) wins. Click a hash for details.")
    L.append("")
    L.append("| Rank | Commit | Date | # axes won | Top category | Subject | Report |")
    L.append("|------|--------|------|-----------|--------------|---------|--------|")
    for i, r in enumerate(rows, 1):
        commit = r["commit"]
        det = details.get(commit, {})
        date = det.get("date", "")[:10]
        subj = (det.get("subject") or r.get("commit_subject") or "").replace("|", " ")[:80]
        cats = (r.get("categories_covered") or "").split(",")
        top_cat = cats[0].strip() if cats else ""
        L.append(f"| {i} | `{commit}` | {date} | {r['_n']} | {top_cat} | {subj} | [details](./{commit}.md) |")
    L.append("")
    L.append("## Notes")
    L.append("")
    L.append("- Winner-map source is `winner_map_PARTIAL.csv` (still being backfilled).")
    L.append("- A commit may appear here even without a measured pool if it was used as a sample tag.")
    L.append("- Metric-delta tables only populate when BOTH a commit pool AND a parent pool have `all_metrics_*.json`.")
    L.append("- File -> axis correlation is heuristic (file-name keyword match against the won-axes list).")
    L.append("")
    return "\n".join(L)


# ----------------- main -----------------
def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--top", type=int, default=20,
                    help="Generate reports for top-N winning commits (default: 20).")
    ap.add_argument("--commit", type=str, default=None,
                    help="Generate report for a single commit hash only.")
    ap.add_argument("--outdir", type=str, default=OUT_DEFAULT,
                    help="Output directory for markdown reports.")
    args = ap.parse_args()

    os.makedirs(args.outdir, exist_ok=True)

    strengths = load_commit_strengths()
    if args.commit:
        strengths = [r for r in strengths if r["commit"].startswith(args.commit)]
        if not strengths:
            print(f"No strength row found for commit {args.commit}", file=sys.stderr)
            return 1

    top = strengths[: args.top]

    wins_per_commit, _ = load_winner_map()
    inv = load_inventory()

    details: dict[str, dict] = {}
    skipped: list[tuple[str, str]] = []
    written: list[str] = []

    for row in top:
        commit = row["commit"]
        if not commit:
            continue
        if not commit_exists(commit):
            skipped.append((commit, "git-unreachable"))
            details[commit] = {"subject": row.get("commit_subject", ""), "date": ""}
            continue

        meta = commit_meta(commit)
        details[commit] = meta

        parent = meta.get("parent", "")
        parent_meta = commit_meta(parent) if parent else {}

        files = files_changed(commit, parent)
        wins = wins_per_commit.get(commit, [])
        won_axes = [w.axis for w in wins]

        pool = best_pool_for_commit(commit, inv)
        parent_pool = best_pool_for_commit(parent, inv) if parent else None
        deltas = compute_metric_deltas(pool, parent_pool, wins,
                                       commit_sha=commit, parent_sha=parent) if pool else []
        correlations = correlate_files_to_axes(files, won_axes)

        md = render_commit_report(commit, row, wins, inv, meta, parent_meta,
                                  files, deltas, pool, parent_pool, correlations)
        outpath = os.path.join(args.outdir, f"{commit}.md")
        with open(outpath, "w") as f:
            f.write(md)
        written.append(commit)
        print(f"wrote {outpath}")

    index_md = render_index(top, details)
    idx_path = os.path.join(args.outdir, "INDEX.md")
    with open(idx_path, "w") as f:
        f.write(index_md)
    print(f"wrote {idx_path}")

    if skipped:
        print(f"\nSkipped {len(skipped)} commits:")
        for c, why in skipped:
            print(f"  {c}: {why}")

    print(f"\nTotal reports written: {len(written)}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
