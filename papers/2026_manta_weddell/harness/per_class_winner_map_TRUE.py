#!/usr/bin/env python3
"""
TRUE Per-Class Per-Axis Winner Map (per-FILE re-aggregation GROUPED BY CLASS)
=============================================================================

WHY THIS EXISTS
---------------
`per_class_winner_map.py` (-> winner_map_FIXED.csv) reads the per-POOL
`all_metrics_*.json` scalars and attributes each pool-level aggregate to EVERY
class bucket that has >= min-class-files representation in that pool. Because
the value is a single pool-level number, the SAME pool/commit wins a given axis
for ALL classes (sigma, hapto, multi_sigma, ...). The per-class breakdown is
therefore an illusion: the cells differ only in which pools are *eligible*, not
in the value, so the champion is (almost) always identical across classes.

The user's mandate is "best in ALL classes". To honour it we must compute a
GENUINE per-class value: re-aggregate the per-FILE detector JSONLs GROUPED BY
THE CLASS OF EACH FILE, then pick the per-(class x axis) champion. That is what
this script does.

REUSE (project doctrine: never rebuild from scratch)
----------------------------------------------------
Imports directly from the sibling `per_class_winner_map.py`:
  * resolve_archive_jsonl()       fresh-jsonl resolution (newest mtime across
                                  xyz_archive / pools/ / smokes/)
  * load_inventory(), extract_commit_from_name()   commit mapping
  * is_reference_or_probe_name(), is_degenerate_pool(), pool_structure_count(),
    FINAL_BATTERY_KEY, load_metric_file(), pool_name_from_metrics_filename(),
    safe_float()                  the candidate-eligibility filter machinery
The class scheme (sigma / hapto / multi_sigma / multi_hapto / chelate /
cyclometallate / bridge / overall) is the SAME as load_class_assignments() in
per_class_winner_map.py, re-implemented here at the per-file granularity we need
(we keep the file->set(class) mapping rather than collapsing to pool aggregates).

The ELIGIBLE pool set is EXACTLY the candidate-filter survivors (the 73
vollpools that pass name + degenerate + abs-floor + >=80%-coverage gates), i.e.
identical to the pools behind winner_map_FIXED.csv.

PER-CLASS AGGREGATION  (jsonl -> axis, join key = file basename w/o .xyz)
------------------------------------------------------------------------
For each eligible pool we build {file_basename -> set(class)} from the fresh
cnmatch + bridginghapto jsonls, then aggregate each axis WITHIN each class:

  axis                         jsonl            per-record quantity -> class agg
  ---------------------------  ---------------  --------------------------------
  shape  (max_dev_angle)       coordgeom        per-metal max_dev_angle ->
                                                mean over class metals  (min)
  shape  (mean_abs_dev)        coordgeom        per-metal mean_abs_dev  (min)
  shape  (pct_decoord)         coordgeom        % metals decoordinated  (min)
  topo   (pct_match)           topology         % class files topology_match (max)
  topo   (M_L_intactness)      topology         mean M_L_intactness     (max)
  struct_intact (pct)          structintact     % class files is_intact (max)
  geomfault (pct_clean)        geomfault        % class files n_collision==0 (max)
  geomfault (coll_per_file)    geomfault        mean n_collision/file   (min)
  hapto_int (pct_clean)        haptoint         % class rings is_clean  (max)
  md_dev (mean_A)              cnmatch          mean donor deviation (in-range)
                                                over class donors      (min)
  md_break (pct_files)         md_break         % class files n_frames_with_break>0
                                                                       (min)
  severe_overlap (pct_files)   severe_overlap   % class files n_severe>0 (min)
  metal_overlap (pct_files)    metal_overlap    % class files n_violations>0 (min)

JOIN: detector `file` keys are normalised by stripping a trailing `.xyz`
(coordgeom/topology/structintact/geomfault/haptoint/cnmatch/md_break carry it;
severe_overlap/metal_overlap do not). The class map keys are normalised the same
way, so the join is strictly by file basename.

ELIGIBILITY TO WIN A CELL: a pool may only WIN a (class x axis) cell if it has
>= --min-class-files files of that class contributing to that axis (default 30),
so a pool with 2 hapto files can never win hapto.

OUTPUT
------
  per_class_winner_map_TRUE.csv   one row per (class x axis): winner commit/pool,
                                  per-class value, n_class_files, runner-up, and
                                  whether the champion DIFFERS across classes.
  per_class_winner_map_TRUE.md    human-readable per-class champion table +
                                  the headline "different-champion" cases.

Usage:
  ~/micromamba/envs/delfin/bin/python per_class_winner_map_TRUE.py
  ... --min-class-files 30   (default)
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
import sys
from collections import defaultdict
from pathlib import Path
from typing import Any, Optional

# ----------------------------------------------------------------------
# Reuse the existing machinery from the sibling script.
# ----------------------------------------------------------------------
sys.path.insert(0, str(Path(__file__).resolve().parent))
import per_class_winner_map as P  # noqa: E402

resolve_archive_jsonl = P.resolve_archive_jsonl
load_inventory = P.load_inventory
extract_commit_from_name = P.extract_commit_from_name
is_reference_or_probe_name = P.is_reference_or_probe_name
is_degenerate_pool = P.is_degenerate_pool
pool_structure_count = P.pool_structure_count
load_metric_file = P.load_metric_file
pool_name_from_metrics_filename = P.pool_name_from_metrics_filename
safe_float = P.safe_float
FINAL_BATTERY_KEY = P.FINAL_BATTERY_KEY
REPORTS_DIR = P.REPORTS_DIR

DEFAULT_OUTDIR = Path(_paper_path("MANTA/SCRIPTS", workspace=True))

CLASS_BUCKETS = [
    "sigma", "multi_sigma", "hapto", "multi_hapto",
    "chelate", "cyclometallate", "bridge", "overall",
]

# Axis catalogue for the TRUE per-class map.
# (axis_key, direction, jsonl_suffix, category, human_label)
AXES: list[tuple[str, str, str, str, str]] = [
    ("shape_max_dev_angle",      "min", "coordgeom",     "shape",         "mean per-metal max angle deviation (deg)"),
    ("shape_mean_abs_dev",       "min", "coordgeom",     "shape",         "mean per-metal mean |angle dev| (deg)"),
    ("shape_pct_decoord",        "min", "coordgeom",     "shape",         "% metals decoordinated"),
    ("topo_pct_match",           "max", "topology",      "topo",          "% files topology_match"),
    ("topo_M_L_intactness",      "max", "topology",      "topo",          "mean M-L intactness"),
    ("struct_intact_pct",        "max", "structintact",  "struct_intact", "% files structurally intact"),
    ("geomfault_pct_clean",      "max", "geomfault",     "geomfault",     "% files collision-free"),
    ("geomfault_coll_per_file",  "min", "geomfault",     "geomfault",     "mean collisions/file"),
    ("hapto_int_pct_clean",      "max", "haptoint",      "hapto_int",     "% hapto rings clean"),
    ("md_dev_mean_A",            "min", "cnmatch",       "md_dev",        "mean M-D donor deviation (A)"),
    ("md_break_pct_files",       "min", "md_break",      "md_dev",        "% files with an M-D break"),
    ("severe_overlap_pct_files", "min", "severe_overlap","overlap",       "% files with a severe overlap"),
    ("metal_overlap_pct_files",  "min", "metal_overlap", "overlap",       "% files with a metal overlap"),
]

DIRECTION = {a[0]: a[1] for a in AXES}
CATEGORY = {a[0]: a[3] for a in AXES}
LABEL = {a[0]: a[4] for a in AXES}

# The decisive axes the user cares most about (highlighted in the headline).
DECISIVE_AXES = [
    "shape_max_dev_angle", "topo_pct_match", "struct_intact_pct",
    "geomfault_pct_clean", "hapto_int_pct_clean", "md_dev_mean_A",
    "severe_overlap_pct_files", "metal_overlap_pct_files",
]


def norm_basename(fn: str) -> str:
    """Normalise a detector `file` value to a join key: strip a trailing .xyz."""
    if not fn:
        return ""
    if fn.endswith(".xyz"):
        return fn[:-4]
    return fn


# ----------------------------------------------------------------------
# Per-file class assignment (same scheme as load_class_assignments,
# kept at file granularity, keyed by normalised basename).
# ----------------------------------------------------------------------
def load_file_classes(pool: str) -> dict[str, set[str]]:
    fclass: dict[str, set[str]] = defaultdict(set)

    cn = resolve_archive_jsonl(pool, "cnmatch")
    if cn is not None:
        with cn.open() as f:
            for line in f:
                line = line.strip()
                if not line:
                    continue
                try:
                    r = json.loads(line)
                except json.JSONDecodeError:
                    continue
                fn = norm_basename(r.get("file") or "")
                if not fn:
                    continue
                base_class = (r.get("class") or "").lower()
                n_metals = r.get("n_metals_expected") or r.get("n_metals") or 1
                is_multi = isinstance(n_metals, (int, float)) and n_metals >= 2
                if "hapto" in base_class:
                    fclass[fn].add("multi_hapto" if is_multi else "hapto")
                else:
                    fclass[fn].add("multi_sigma" if is_multi else "sigma")

    bh = resolve_archive_jsonl(pool, "bridginghapto")
    if bh is not None:
        with bh.open() as f:
            for line in f:
                line = line.strip()
                if not line:
                    continue
                try:
                    r = json.loads(line)
                except json.JSONDecodeError:
                    continue
                fn = norm_basename(r.get("file") or "")
                if not fn:
                    continue
                if r.get("hapticity_drift") or r.get("sandwich_class"):
                    n_metals = r.get("n_metals") or 1
                    if n_metals >= 2:
                        fclass[fn].add("multi_hapto")
                        fclass[fn].discard("multi_sigma")
                    else:
                        fclass[fn].add("hapto")
                        fclass[fn].discard("sigma")
                if r.get("chelates"):
                    fclass[fn].add("chelate")
                if r.get("cyclometallation"):
                    fclass[fn].add("cyclometallate")
                if r.get("bridging"):
                    fclass[fn].add("bridge")

    for fn in list(fclass):
        fclass[fn].add("overall")
    return fclass


# ----------------------------------------------------------------------
# Per-detector per-file extractors -> {axis_key: (numerator, denominator)}
# We accumulate numerator/denominator separately per class so a mean is
# computed correctly over the whole class (weighted by donors/metals/rings
# where appropriate, by files otherwise).
# Each extractor yields (file_basename, {axis_key: (num, denom)}).
# ----------------------------------------------------------------------
def extract_coordgeom(r: dict) -> tuple[str, dict[str, tuple[float, float]]]:
    fn = norm_basename(r.get("file") or "")
    out: dict[str, tuple[float, float]] = {}
    mda = safe_float(r.get("max_dev_angle"))
    if mda is not None:
        out["shape_max_dev_angle"] = (abs(mda), 1.0)
    mad = safe_float(r.get("mean_abs_dev"))
    if mad is not None:
        out["shape_mean_abs_dev"] = (abs(mad), 1.0)
    # decoordination: per-metal boolean -> % metals
    out["shape_pct_decoord"] = (1.0 if r.get("decoordinated") else 0.0, 1.0)
    return fn, out


def extract_topology(r: dict) -> tuple[str, dict[str, tuple[float, float]]]:
    fn = norm_basename(r.get("file") or "")
    out: dict[str, tuple[float, float]] = {}
    tm = r.get("topology_match")
    if tm is not None:
        out["topo_pct_match"] = (1.0 if tm else 0.0, 1.0)
    mli = safe_float(r.get("M_L_intactness"))
    if mli is not None:
        out["topo_M_L_intactness"] = (mli, 1.0)
    return fn, out


def extract_structintact(r: dict) -> tuple[str, dict[str, tuple[float, float]]]:
    fn = norm_basename(r.get("file") or "")
    out: dict[str, tuple[float, float]] = {}
    ii = r.get("is_intact")
    if ii is not None:
        out["struct_intact_pct"] = (1.0 if ii else 0.0, 1.0)
    return fn, out


def extract_geomfault(r: dict) -> tuple[str, dict[str, tuple[float, float]]]:
    fn = norm_basename(r.get("file") or "")
    out: dict[str, tuple[float, float]] = {}
    ncoll = safe_float(r.get("n_collision"))
    if ncoll is None:
        ncoll = safe_float(r.get("n_collisions"))
    if ncoll is not None:
        out["geomfault_pct_clean"] = (1.0 if ncoll == 0 else 0.0, 1.0)
        out["geomfault_coll_per_file"] = (ncoll, 1.0)
    return fn, out


def extract_haptoint(r: dict) -> tuple[str, dict[str, tuple[float, float]]]:
    fn = norm_basename(r.get("file") or "")
    out: dict[str, tuple[float, float]] = {}
    ic = r.get("is_clean")
    if ic is not None:
        out["hapto_int_pct_clean"] = (1.0 if ic else 0.0, 1.0)
    return fn, out


def extract_cnmatch(r: dict) -> tuple[str, dict[str, tuple[float, float]]]:
    """Mean M-D donor deviation: sum over in-range donors of |deviation|,
    weighted by donor count (so a per-class donor-weighted mean results)."""
    fn = norm_basename(r.get("file") or "")
    out: dict[str, tuple[float, float]] = {}
    tot = 0.0
    n = 0.0
    for pm in r.get("observed_per_metal") or []:
        for d in pm.get("donors") or []:
            dev = safe_float(d.get("deviation"))
            if dev is None:
                continue
            # only count real donors (in coordination range) so a spurious far
            # neighbour does not inflate the M-D deviation
            if d.get("in_range") is False:
                continue
            tot += abs(dev)
            n += 1.0
    if n > 0:
        out["md_dev_mean_A"] = (tot, n)
    return fn, out


def extract_md_break(r: dict) -> tuple[str, dict[str, tuple[float, float]]]:
    fn = norm_basename(r.get("file") or "")
    out: dict[str, tuple[float, float]] = {}
    nfwb = safe_float(r.get("n_frames_with_break"))
    nref = safe_float(r.get("n_reference_md_bonds"))
    # Only meaningful when the file actually has reference M-D bonds.
    if nref is not None and nref > 0 and nfwb is not None:
        out["md_break_pct_files"] = (1.0 if nfwb > 0 else 0.0, 1.0)
    return fn, out


def extract_severe_overlap(r: dict) -> tuple[str, dict[str, tuple[float, float]]]:
    fn = norm_basename(r.get("file") or "")
    out: dict[str, tuple[float, float]] = {}
    ns = safe_float(r.get("n_severe_overlaps"))
    if ns is not None:
        out["severe_overlap_pct_files"] = (1.0 if ns > 0 else 0.0, 1.0)
    return fn, out


def extract_metal_overlap(r: dict) -> tuple[str, dict[str, tuple[float, float]]]:
    fn = norm_basename(r.get("file") or "")
    out: dict[str, tuple[float, float]] = {}
    nv = safe_float(r.get("n_overlap_violations"))
    if nv is None:
        nv = safe_float(r.get("n_violations"))
    if nv is not None:
        out["metal_overlap_pct_files"] = (1.0 if nv > 0 else 0.0, 1.0)
    return fn, out


EXTRACTORS = {
    "coordgeom": extract_coordgeom,
    "topology": extract_topology,
    "structintact": extract_structintact,
    "geomfault": extract_geomfault,
    "haptoint": extract_haptoint,
    "cnmatch": extract_cnmatch,
    "md_break": extract_md_break,
    "severe_overlap": extract_severe_overlap,
    "metal_overlap": extract_metal_overlap,
}

# axis -> jsonl suffix
AXIS_SUFFIX = {a[0]: a[2] for a in AXES}
SUFFIXES = sorted({a[2] for a in AXES})


def aggregate_pool(pool: str, file_classes: dict[str, set[str]],
                   ) -> dict[str, dict[str, tuple[float, float, int]]]:
    """
    Returns {class: {axis: (num_sum, denom_sum, n_class_files_contributing)}}.

    For each detector jsonl, every record contributes its (num, denom) to the
    class buckets of its file. We also track how many DISTINCT class-files
    contributed to each (class, axis) so the >=min-class-files gate is by file,
    not by record.
    """
    # per (class, axis) running sums
    agg: dict[tuple[str, str], list[float]] = defaultdict(lambda: [0.0, 0.0])
    # per (class, axis) -> set of contributing file basenames (for n_class_files)
    files_seen: dict[tuple[str, str], set[str]] = defaultdict(set)

    for suffix in SUFFIXES:
        # which axes come from this jsonl
        path = resolve_archive_jsonl(pool, suffix)
        if path is None:
            continue
        extractor = EXTRACTORS[suffix]
        try:
            with path.open() as f:
                for line in f:
                    line = line.strip()
                    if not line:
                        continue
                    try:
                        r = json.loads(line)
                    except json.JSONDecodeError:
                        continue
                    fn, vals = extractor(r)
                    if not fn or not vals:
                        continue
                    classes = file_classes.get(fn)
                    if not classes:
                        # file not in class map (no metal / not classified) ->
                        # still counts toward 'overall' only.
                        classes = {"overall"}
                    for axis, (num, denom) in vals.items():
                        for cls in classes:
                            key = (cls, axis)
                            agg[key][0] += num
                            agg[key][1] += denom
                            files_seen[key].add(fn)
        except Exception as exc:
            print(f"[warn] {pool} {suffix}: {exc}", file=sys.stderr)

    out: dict[str, dict[str, tuple[float, float, int]]] = defaultdict(dict)
    for (cls, axis), (num, denom) in agg.items():
        nfiles = len(files_seen[(cls, axis)])
        out[cls][axis] = (num, denom, nfiles)
    return out


def main() -> int:
    ap = argparse.ArgumentParser(description="TRUE per-class per-axis winner map")
    ap.add_argument("--outdir", default=str(DEFAULT_OUTDIR))
    ap.add_argument("--min-class-files", type=int, default=30,
                    help="Minimum #files of a class in a pool for that pool to be "
                         "eligible to WIN that class's cell (default 30).")
    ap.add_argument("--min-pool-files", type=int, default=7000)
    ap.add_argument("--min-coverage", type=float, default=0.80)
    ap.add_argument("--limit", type=int, default=0,
                    help="Process at most N eligible pools (debug).")
    args = ap.parse_args()

    outdir = Path(args.outdir)
    outdir.mkdir(parents=True, exist_ok=True)

    inventory = load_inventory()

    # ------------------------------------------------------------------
    # Re-derive the eligible pool set with EXACTLY the candidate filter
    # behind winner_map_FIXED.csv (name + degenerate + abs-floor + >=80% cov).
    # ------------------------------------------------------------------
    metric_files = sorted(REPORTS_DIR.glob("all_metrics_*.json"))

    def logical(fname: str) -> str:
        p = pool_name_from_metrics_filename(fname)
        for pre in ("pools_", "smokes_"):
            if p.startswith(pre):
                return p[len(pre):]
        return p

    by_logical: dict[str, Path] = {}
    for mf in metric_files:
        k = logical(mf.name)
        prev = by_logical.get(k)
        if prev is None or mf.stat().st_mtime > prev.stat().st_mtime:
            by_logical[k] = mf
    metric_files = sorted(by_logical.values())

    # pre-scan ref batch_size
    ref = 0.0
    for mf in metric_files:
        d = load_metric_file(mf)
        if d is None:
            continue
        m = d.get("metrics", {})
        if FINAL_BATTERY_KEY not in m:
            continue
        name = pool_name_from_metrics_filename(mf.name)
        if is_reference_or_probe_name(name) or is_degenerate_pool(m):
            continue
        sc = pool_structure_count(m)
        if sc is not None and sc > ref:
            ref = sc

    eligible: list[str] = []
    for mf in metric_files:
        d = load_metric_file(mf)
        if d is None:
            continue
        m = d.get("metrics", {})
        if FINAL_BATTERY_KEY not in m:
            continue
        name = pool_name_from_metrics_filename(mf.name)
        if is_reference_or_probe_name(name) or is_degenerate_pool(m):
            continue
        sc = pool_structure_count(m)
        if sc is None or sc < args.min_pool_files:
            continue
        if ref > 0 and sc / ref < args.min_coverage:
            continue
        eligible.append(name)

    eligible = sorted(set(eligible))
    if args.limit > 0:
        eligible = eligible[: args.limit]
    print(f"[info] eligible pools: {len(eligible)} "
          f"(ref batch_size = {int(ref)}, coverage gate >= {args.min_coverage:.0%})")

    # ------------------------------------------------------------------
    # Aggregate each eligible pool per-class.
    # records[(pool, class, axis)] = (num_sum, denom_sum, n_class_files)
    # ------------------------------------------------------------------
    records: dict[tuple[str, str, str], tuple[float, float, int]] = {}
    pool_commit: dict[str, str] = {}
    # per (pool, class) how many files of that class exist at all (for context)
    pool_class_n: dict[tuple[str, str], int] = {}

    for i, pool in enumerate(eligible, 1):
        inv = inventory.get(pool) or inventory.get("pools_" + pool) \
            or inventory.get(pool.replace("pools_", ""))
        commit = (inv or {}).get("commit") or extract_commit_from_name(pool)
        pool_commit[pool] = commit

        file_classes = load_file_classes(pool)
        # how many files per class overall
        cls_count: dict[str, int] = defaultdict(int)
        for s in file_classes.values():
            for c in s:
                cls_count[c] += 1
        for c, n in cls_count.items():
            pool_class_n[(pool, c)] = n

        agg = aggregate_pool(pool, file_classes)
        for cls, axes in agg.items():
            for axis, (num, denom, nfiles) in axes.items():
                records[(pool, cls, axis)] = (num, denom, nfiles)
        print(f"[info] ({i}/{len(eligible)}) {pool[:50]:50s} commit={commit} "
              f"classes={ {c: cls_count.get(c,0) for c in ('sigma','multi_sigma','hapto','multi_hapto','chelate','bridge')} }",
              file=sys.stderr)

    # ------------------------------------------------------------------
    # Build per (class, axis) ranking.
    # value = num_sum / denom_sum  (mean). Require denom>0 AND
    # n_class_files >= min_class_files for the pool to be RANKED in that cell.
    # ------------------------------------------------------------------
    # ranking[(cls, axis)] = sorted list of (value, pool, commit, n_class_files)
    ranking: dict[tuple[str, str], list[tuple[float, str, str, int]]] = defaultdict(list)

    for (pool, cls, axis), (num, denom, nfiles) in records.items():
        if denom <= 0:
            continue
        if nfiles < args.min_class_files:
            continue
        value = num / denom
        # scale percent axes to 0-100 for readability
        if axis in ("topo_pct_match", "struct_intact_pct", "geomfault_pct_clean",
                    "hapto_int_pct_clean", "shape_pct_decoord", "md_break_pct_files",
                    "severe_overlap_pct_files", "metal_overlap_pct_files"):
            value *= 100.0
        ranking[(cls, axis)].append((value, pool, pool_commit.get(pool, ""), nfiles))

    for key, lst in ranking.items():
        _cls, axis = key
        reverse = (DIRECTION[axis] == "max")
        lst.sort(key=lambda t: t[0], reverse=reverse)

    # ------------------------------------------------------------------
    # Flag DEGENERATE axes: an axis is non-discriminating if, within the
    # 'overall' class, every ranked pool has (essentially) the same value
    # (so the "champion" is an arbitrary tie-break, not a real winner).
    # e.g. severe_overlap_pct_files == 100.0 for every pool.
    # ------------------------------------------------------------------
    degenerate_axes: set[str] = set()
    for axis, *_ in AXES:
        lst = ranking.get(("overall", axis))
        if not lst or len(lst) < 2:
            continue
        vals = [t[0] for t in lst]
        if max(vals) - min(vals) < 1e-6:
            degenerate_axes.add(axis)

    # ------------------------------------------------------------------
    # Determine per-axis "global" champion = the champion of the 'overall'
    # class, and flag classes whose champion DIFFERS from it.
    # ------------------------------------------------------------------
    overall_champ: dict[str, str] = {}  # axis -> commit
    overall_champ_pool: dict[str, str] = {}
    for (cls, axis), lst in ranking.items():
        if cls == "overall" and lst:
            overall_champ[axis] = lst[0][2]
            overall_champ_pool[axis] = lst[0][1]

    # ------------------------------------------------------------------
    # Emit CSV.
    # ------------------------------------------------------------------
    csv_out = outdir / "per_class_winner_map_TRUE.csv"
    with csv_out.open("w", newline="") as f:
        w = csv.writer(f)
        w.writerow([
            "class", "category", "axis", "direction", "axis_label",
            "best_commit", "best_pool", "best_value", "n_class_files",
            "runner_up_commit", "runner_up_pool", "runner_up_value",
            "n_pools_ranked", "overall_champ_commit",
            "differs_from_overall", "degenerate_axis",
        ])
        for cls in CLASS_BUCKETS:
            for axis, *_ in AXES:
                lst = ranking.get((cls, axis))
                if not lst:
                    continue
                best = lst[0]
                runner = lst[1] if len(lst) > 1 else None
                oc = overall_champ.get(axis, "")
                differs = "YES" if (oc and best[2] and best[2] != oc) else ""
                w.writerow([
                    cls, CATEGORY[axis], axis, DIRECTION[axis], LABEL[axis],
                    best[2], best[1], f"{best[0]:.4f}", best[3],
                    runner[2] if runner else "", runner[1] if runner else "",
                    f"{runner[0]:.4f}" if runner else "",
                    len(lst), oc, differs,
                    "YES" if axis in degenerate_axes else "",
                ])
    print(f"[ok] wrote {csv_out}")

    # ------------------------------------------------------------------
    # Headline analysis: per axis, which classes have a DIFFERENT champion.
    # ------------------------------------------------------------------
    # axis -> {commit -> [classes won]}
    axis_class_champ: dict[str, dict[str, list[str]]] = defaultdict(lambda: defaultdict(list))
    axis_class_value: dict[tuple[str, str], tuple[float, str, int]] = {}
    for cls in CLASS_BUCKETS:
        if cls == "overall":
            continue
        for axis, *_ in AXES:
            lst = ranking.get((cls, axis))
            if not lst:
                continue
            best = lst[0]
            axis_class_champ[axis][best[2]].append(cls)
            axis_class_value[(cls, axis)] = (best[0], best[2], best[3])

    divergent_axes: list[str] = []
    for axis, champs in axis_class_champ.items():
        if axis in degenerate_axes:
            continue  # a degenerate axis "differs" only by arbitrary tie-break
        if len({c for c in champs if c}) > 1:
            divergent_axes.append(axis)

    # ------------------------------------------------------------------
    # Emit MD.
    # ------------------------------------------------------------------
    md_out = outdir / "per_class_winner_map_TRUE.md"
    with md_out.open("w") as f:
        f.write("# TRUE Per-Class Per-Axis Winner Map\n\n")
        f.write("Per-**FILE** detector JSONLs re-aggregated **grouped by the class "
                "of each file**, then per-(class x axis) champion picked. Unlike "
                "`winner_map_FIXED.csv` (pool-level scalars attributed to every "
                "class -> same winner for all classes), every value here is a "
                "genuine per-class number.\n\n")
        f.write(f"- Eligible pools: **{len(eligible)}** (same candidate filter as "
                f"winner_map_FIXED: name + degenerate + abs-floor "
                f"{args.min_pool_files} + >= {args.min_coverage:.0%} coverage of "
                f"the {int(ref)}-structure full pool).\n")
        f.write(f"- A pool may WIN a (class x axis) cell only with "
                f"**>= {args.min_class_files} files of that class** "
                "contributing to that axis.\n")
        f.write("- Join key: file basename (trailing `.xyz` stripped so "
                "severe/metal-overlap join the rest).\n")
        f.write("- `min` = lower better, `max` = higher better.\n\n")

        # class coverage table
        f.write("## Class coverage across eligible pools\n\n")
        f.write("| class | #pools with >= min-class-files (on shape axis) | "
                "max #files of class in a single pool |\n")
        f.write("|---|---:|---:|\n")
        for cls in CLASS_BUCKETS:
            npools = sum(1 for (p, c) in pool_class_n
                         if c == cls and pool_class_n[(p, c)] >= args.min_class_files)
            maxf = max([pool_class_n[(p, c)] for (p, c) in pool_class_n if c == cls] or [0])
            f.write(f"| `{cls}` | {npools} | {maxf} |\n")
        f.write("\n")

        # Degenerate-axis caveat
        if degenerate_axes:
            f.write("## Caveat: degenerate (non-discriminating) axes\n\n")
            f.write("These axes have (essentially) the same value for every ranked "
                    "pool in the `overall` class, so their 'champion' is an "
                    "arbitrary tie-break, NOT a real winner. They are EXCLUDED from "
                    "the divergent-champion headline below:\n\n")
            for axis in sorted(degenerate_axes):
                lst = ranking.get(("overall", axis))
                v = lst[0][0] if lst else float("nan")
                f.write(f"- `{axis}` — {LABEL[axis]} (all pools = {v:.4f})\n")
            f.write("\n")

        # HEADLINE
        f.write("## HEADLINE: axes where per-class champions DIFFER\n\n")
        if not divergent_axes:
            f.write("_No axis had a different champion across classes at this "
                    "min-class-files threshold._\n\n")
        else:
            f.write(f"**{len(divergent_axes)} axes** have a class-dependent champion "
                    "(the global ranking was hiding this):\n\n")
            for axis in sorted(divergent_axes,
                               key=lambda a: (a not in DECISIVE_AXES, a)):
                star = " (decisive)" if axis in DECISIVE_AXES else ""
                f.write(f"### `{axis}`{star} — {LABEL[axis]} ({DIRECTION[axis]})\n\n")
                f.write("| class | champion commit | champion pool | value | n_class_files |\n")
                f.write("|---|---|---|---:|---:|\n")
                for cls in CLASS_BUCKETS:
                    if cls == "overall":
                        continue
                    v = axis_class_value.get((cls, axis))
                    if v is None:
                        continue
                    lst = ranking[(cls, axis)]
                    f.write(f"| `{cls}` | `{v[1]}` | `{lst[0][1][:42]}` | "
                            f"{v[0]:.4f} | {v[2]} |\n")
                f.write("\n")

        # Full per-class champion tables
        f.write("## Full per-class champion table\n\n")
        for cls in CLASS_BUCKETS:
            has = any((cls, a[0]) in ranking for a in AXES)
            if not has:
                continue
            f.write(f"### Class: `{cls}`\n\n")
            f.write("| axis | dir | champion commit | champion pool | value | "
                    "n_class_files | runner-up commit | runner-up value | "
                    "n_pools | differs vs overall |\n")
            f.write("|---|---|---|---|---:|---:|---|---:|---:|---|\n")
            for axis, *_ in AXES:
                lst = ranking.get((cls, axis))
                if not lst:
                    continue
                best = lst[0]
                runner = lst[1] if len(lst) > 1 else None
                oc = overall_champ.get(axis, "")
                differs = "**YES**" if (oc and best[2] and best[2] != oc) else ""
                f.write(f"| `{axis}` | {DIRECTION[axis]} | `{best[2]}` | "
                        f"`{best[1][:38]}` | {best[0]:.4f} | {best[3]} | "
                        f"`{runner[2] if runner else '-'}` | "
                        f"{f'{runner[0]:.4f}' if runner else '-'} | {len(lst)} | "
                        f"{differs} |\n")
            f.write("\n")

    print(f"[ok] wrote {md_out}")

    # ------------------------------------------------------------------
    # Console summary.
    # ------------------------------------------------------------------
    print()
    print("=== Per-class axis coverage (cells with a ranked champion) ===")
    for cls in CLASS_BUCKETS:
        n = sum(1 for a in AXES if (cls, a[0]) in ranking)
        print(f"  {cls:16s} {n:3d}/{len(AXES)} axes")
    if degenerate_axes:
        print()
        print(f"=== {len(degenerate_axes)} DEGENERATE (non-discriminating) axes, "
              f"excluded from headline ===")
        for axis in sorted(degenerate_axes):
            print(f"   {axis}")
    print()
    print(f"=== {len(divergent_axes)} axes with class-dependent champions "
          f"(degenerate axes excluded) ===")
    for axis in sorted(divergent_axes, key=lambda a: (a not in DECISIVE_AXES, a)):
        champs = axis_class_champ[axis]
        star = "*" if axis in DECISIVE_AXES else " "
        per = "; ".join(f"{commit}:{'/'.join(clss)}"
                        for commit, clss in sorted(champs.items()) if commit)
        print(f" {star}{axis:28s} {per}")

    return 0


if __name__ == "__main__":
    sys.exit(main())
