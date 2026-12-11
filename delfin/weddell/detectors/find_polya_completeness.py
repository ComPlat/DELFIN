#!/usr/bin/env python3
"""find_polya_completeness.py — Tier-1 acceptance metric for DELFIN.

DELFIN's unique value over DFT / xTB / ML refiners is *completeness of
coordination-isomer enumeration* (see
``feedback_isomer_completeness_contract.md``).  DFT can refine ONE given
structure; DELFIN must generate ALL distinct coordination isomers.

This detector quantifies the completeness per SMILES via:

    completeness_ratio = n_emit / N_theory          (LEGACY, frame-count)
    completeness_geom_ratio = n_realized_distinct / N_theory   (HONEST)

where

* ``n_emit``    = number of frames the archive contains for the SMILES
                  (each frame is a distinct coordination isomer at the
                   level DELFIN can express)
* ``N_theory``  = the *mathematical* count of distinct isomers given the
                  polyhedron point group, donor multiset, and chelate
                  constraint, computed via Cauchy–Frobenius (Burnside)
                  in :mod:`_polya_theory`.  For a MULTI-METAL complex this is
                  the PRODUCT of the per-centre counts (first-order; each
                  coordination sphere arranges independently — see
                  ``compute_completeness_for_record``).  The old single-centre
                  value is preserved as ``n_theory_first_metal``.

HONEST NUMERATOR (blindspot fix 2026-06-12)
-------------------------------------------
``completeness_ratio`` is a BLINDSPOT: ``n_emit`` is the FRAME count, with no
geometry dedup.  DELFIN can emit 8 frames that collapse to 5 distinct 3D
geometries (one reference system: 8 expected / 5 realized / 3 missing) and this ratio still
reads 8/8 = 100%.  The honest replacement counts ``n_realized_distinct`` —
the number of theoretically-expected isomers actually realized as DISTINCT 3D
geometries — produced by :mod:`find_isomer_coverage` (rotation-group stereo-
fingerprint of real donor coordinates; the 8/5/3 case self-validated).

When an honest-sidecar JSONL is supplied (``--honest-isocov`` or auto-discovered
``<archive>_isomer_coverage.jsonl`` next to the input), this detector emits the
HONEST keys ``completeness_geom_ratio`` / ``n_realized_distinct`` and the
``frac_full_completeness`` aggregate is then computed on the HONEST ratio.  The
LEGACY ``completeness_ratio`` key is retained for back-compat so existing pool
JSONs do not break, but the geom ratio is the one we rank / gate on going
forward.

Universal-fundamental
---------------------

No element / metal / refcode / SMILES-pattern matching.  Every metric
is derived from graph features (donor multiset, chelate constraint,
ligand topology) and the polyhedron point group.

Inputs
------

A pre-computed isocoverage JSONL (output of
``find_isomer_coverage_gap.py``) which already contains, per SMILES:

  * ``donor_labels`` (list-of-list, one per metal centre)
  * ``cn_list``       (one CN per metal centre)
  * ``metal_syms``    (one symbol per metal centre)
  * ``n_chelate_pairs`` (int)
  * ``ligand_topologies`` (list of denticity strings)
  * ``n_frames``        (== isomers DELFIN emitted)

Plus, optionally, raw SMILES for re-parsing chelate pairs (if
``--chelates rdkit``).  By default we use a heuristic based on
``n_chelate_pairs`` because the per-frozenset listing is not stored in
isocoverage records (but the simple Pólya formula is unaffected by
*which* donor indices are chelated for symmetric chelating multisets;
the count depends only on n_chelate_pairs and donor labels).

Output
------

Per-record JSONL line and an aggregated summary JSON.

CLI
---

    python find_polya_completeness.py <isocoverage.jsonl> --output OUT.jsonl
        [--summary OUT_summary.json] [--chelates {heuristic,rdkit}]
        [--procs N] [--limit N] [--achiral]
"""
from __future__ import annotations

import argparse
import json
import multiprocessing as mp
import os
import statistics
import sys
import time
from collections import defaultdict
from pathlib import Path
from typing import Dict, FrozenSet, Iterable, List, Optional, Sequence, Tuple

SCRIPTS_DIR = Path(__file__).resolve().parent

from delfin.weddell.detectors._polya_theory import (  # noqa: E402
    cell_descriptor,
    default_geoms_for_cn,
    count_combined,
)


# ---------------------------------------------------------------------------
# Honest geometry-deduped numerator sidecar (blindspot fix 2026-06-12)
# ---------------------------------------------------------------------------


def load_honest_isocov(path: Path) -> Dict[str, Dict]:
    """Load a ``find_isomer_coverage.py`` JSONL into a {file -> record} map.

    The honest detector records carry ``n_realized_distinct`` (geometry-deduped
    distinct isomers from real 3D donor coordinates) and ``n_expected`` (its own
    geometric Burnside count).  Keyed by the XYZ filename so a label-based
    completeness record can borrow the honest numerator for the SAME structure.
    Returns {} on any failure (the detector then falls back to the legacy ratio).
    """
    out: Dict[str, Dict] = {}
    try:
        with open(path, "r") as fh:
            for line in fh:
                line = line.strip()
                if not line:
                    continue
                try:
                    r = json.loads(line)
                except json.JSONDecodeError:
                    continue
                f = r.get("file")
                if f:
                    out[f] = r
    except OSError:
        return {}
    return out


def discover_honest_isocov(isocov_path: Path) -> Optional[Path]:
    """Best-effort auto-discovery of the matching honest-isocov JSONL.

    The label-based input is typically ``<archive>_isocoverage.jsonl``; the
    honest XYZ detector writes ``<archive>_isomer_coverage.jsonl``.  Try a few
    obvious sibling names; return the first that exists.
    """
    stem = isocov_path.name
    cands: List[Path] = []
    base = stem
    for suf in ("_isocoverage.jsonl", "_isocov.jsonl", ".jsonl"):
        if base.endswith(suf):
            base = base[: -len(suf)]
            break
    for nm in (f"{base}_isomer_coverage.jsonl",
               f"{base}_honest_isocov.jsonl"):
        cands.append(isocov_path.parent / nm)
    for c in cands:
        if c.is_file():
            return c
    return None


# ---------------------------------------------------------------------------
# Chelate-pair derivation
# ---------------------------------------------------------------------------


def chelate_pairs_heuristic(donor_labels: Sequence[str],
                            n_chelate_pairs: int) -> List[FrozenSet[int]]:
    """Construct ``n_chelate_pairs`` chelate-pair frozensets over donor
    indices, using the *donor-label-frag-id* convention.

    The detector assumes donor labels carry trailing fragment-id
    integers (DELFIN's F11 convention: ``'O2'``, ``'N0'``, ``'O3'``,
    …).  Two donors are paired if they share the same numeric suffix
    and the count of such groups matches ``n_chelate_pairs``.

    If the labels lack frag-ids (legacy element-only labels) we fall back
    to greedy adjacency pairing: (0,1), (2,3), … — sufficient for
    Pólya counting on symmetric multisets where chelate-pair identity
    does not affect the orbit count.

    Universal: parses only the trailing integer of donor strings.  No
    element allowlist.
    """
    # Short-circuit: when DELFIN reports no chelate pairs, return empty.
    # Avoids the pathological case where ALL donors share an element symbol
    # (e.g. M(NH3)6) and a naive suffix-grouping would produce C(n,2)
    # spurious chelate constraints that wipe out every legal labelling.
    if n_chelate_pairs == 0:
        return []

    # Donor-label suffix (trailing integer = F11 ligand-fragment-id).  Two
    # donors that share a suffix belong to the same ligand fragment.
    suffix_groups: Dict[str, List[int]] = defaultdict(list)
    for i, lab in enumerate(donor_labels):
        j = len(lab)
        while j > 0 and lab[j - 1].isdigit():
            j -= 1
        # Trailing digits define fragment; if none present, suffix == "".
        suffix = lab[j:]
        suffix_groups[suffix].append(i)

    # Build pairs from groups of size ≥ 2; for size > 2 (tri-/tetra-dentate
    # ligand) every pair of donors within the same fragment is cis-required.
    # Single-donor groups (mono-dentates) carry no constraint.
    out: List[FrozenSet[int]] = []
    grouped_pair_count = 0
    for suf, idxs in suffix_groups.items():
        if not suf:
            # No fragment-id parsable → treat each donor as its own fragment
            continue
        if len(idxs) >= 2:
            for a in range(len(idxs)):
                for b in range(a + 1, len(idxs)):
                    out.append(frozenset((idxs[a], idxs[b])))
            if len(idxs) == 2:
                grouped_pair_count += 1
            else:
                # tridentate=3 donors → C(3,2)=3 pairs but ONE chelating
                # ligand; clamp our pair-set to avoid double-counting
                grouped_pair_count += 1

    # If suffix grouping yielded NO pairs but n_chelate_pairs > 0, fall
    # back to greedy adjacent pairing (legacy element-only labels).
    if not out and n_chelate_pairs > 0:
        for i in range(min(n_chelate_pairs, len(donor_labels) // 2)):
            out.append(frozenset((2 * i, 2 * i + 1)))

    return out


# ---------------------------------------------------------------------------
# Per-record completeness
# ---------------------------------------------------------------------------


def compute_completeness_for_record(rec: Dict,
                                    achiral: bool = True,
                                    honest_map: Optional[Dict[str, Dict]] = None
                                    ) -> Optional[Dict]:
    """Compute completeness_ratio for one isocoverage record.

    Returns None when the record cannot be processed (missing fields,
    error flag, no metals).

    When ``honest_map`` (file -> ``find_isomer_coverage`` record) supplies a
    geometry-deduped ``n_realized_distinct`` for this file, the HONEST keys
    ``completeness_geom_ratio`` / ``n_realized_distinct`` / ``n_missing_geom``
    are emitted alongside the legacy frame-count ratio.
    """
    if rec.get("error"):
        return None
    metal_syms = rec.get("metal_syms") or []
    cn_list = rec.get("cn_list") or []
    donor_labels_per_metal = rec.get("donor_labels") or []
    if not metal_syms or not cn_list or not donor_labels_per_metal:
        return None

    # ── MULTI-METAL isomer completeness (2026-07-15) ─────────────────────────
    # The number of distinct coordination isomers of a POLY-nuclear complex is,
    # to FIRST ORDER, the PRODUCT of the per-centre isomer counts: each metal's
    # coordination sphere is arranged independently, so the whole-complex count
    # factorises over centres.  Scoring only ``metal_syms[0]`` under-counted
    # multi-metal theory and reported a FALSE "complete" (e.g. an Ir-dimer whose
    # true isomer space is ~n_centre^2 was scored as one centre's ~n_centre).  We
    # therefore multiply ``count_combined`` over EVERY metal centre:
    #
    #   n_theory = Π_metals count_combined(centre CN + donor multiset + chelate)
    #
    # OVER-COUNT CAVEAT (accepted + documented, per task): this first-order
    # product does NOT divide out metal-EXCHANGE symmetry when two centres are
    # identical (same element, same donor multiset, same chelation).  For a
    # homodimer the exact group is the wreath product, not the direct product, so
    # the raw product over-counts (≈2× for a symmetric dimer, ≈k! for k identical
    # centres).  This is the SAFE direction: it can only INFLATE N_theory, i.e.
    # convert a false "complete" into a measured DEFICIT and hand the builder a
    # target — it never MASKS a real deficit.  An exact treatment would quotient
    # by the centre-permutation group; deferred.
    #
    # SHARED / BRIDGING donors: the record carries only per-metal donor-LABEL
    # lists (no atom indices), so a donor bonded to two metals cannot be
    # identified at this layer — ``find_isomer_coverage_gap`` already counts it in
    # BOTH centres' CN.  We take each centre's donor set AS REPORTED, i.e. a
    # bridging donor is attributed to BOTH centres.  Same SAFE (mild over-count)
    # direction — never a masked deficit.
    #
    # SINGLE-METAL GUARD: with one metal the product is a single term, so this
    # path is BYTE-IDENTICAL to the previous first-centre scoring (verified).
    n_chelate_pairs = int(rec.get("n_chelate_pairs", 0))
    ligand_topologies = list(rec.get("ligand_topologies") or [])
    n_metals = len(metal_syms)

    per_metal_theory: List[int] = []
    n_theory = 1                       # product accumulator (empty product == 1)
    _primary = None                    # descriptive fields borrow the 1st VALID centre
    n_scan = min(n_metals, len(cn_list), len(donor_labels_per_metal))
    for i in range(n_scan):
        try:
            cn_i = int(cn_list[i])
        except (TypeError, ValueError):
            continue
        donor_labels_i = list(donor_labels_per_metal[i] or [])
        if len(donor_labels_i) != cn_i:
            continue
        geoms_i = default_geoms_for_cn(cn_i)
        if not geoms_i:
            continue
        # Same heuristic for every centre (universal, no per-metal special-case);
        # for the 1st metal this is the identical call the old code made.
        chelate_pairs_i = chelate_pairs_heuristic(donor_labels_i, n_chelate_pairs)
        n_theory_i, per_geom_i = count_combined(donor_labels_i, geoms_i,
                                                chelate_pairs_i, achiral=achiral)
        if n_theory_i <= 0:
            continue
        per_metal_theory.append(n_theory_i)
        n_theory *= n_theory_i
        if _primary is None:
            _primary = (metal_syms[i], cn_i, donor_labels_i, per_geom_i)

    # No scorable centre → unscored.  Identical to the old first-centre
    # `return None` when the sole metal was malformed / unsupported CN.
    if _primary is None or not per_metal_theory:
        return None

    # Descriptive fields (metal / cn / donor_multiset / per_geom / descriptor)
    # continue to describe the PRIMARY centre — byte-identical for mono-metal.
    metal_sym, cn, donor_labels, per_geom = _primary

    n_emit = int(rec.get("n_frames", 0))
    raw_ratio = n_emit / n_theory
    completeness_ratio = min(1.0, raw_ratio)
    n_missing = max(0, n_theory - n_emit)
    n_extra = max(0, n_emit - n_theory)

    # --- HONEST geometry-deduped numerator (blindspot fix 2026-06-12) -------
    # Borrow n_realized_distinct (count of EXPECTED isomers actually realized
    # as DISTINCT 3D geometries) from the find_isomer_coverage sidecar keyed by
    # the same XYZ file.  This replaces the FRAME count, which collapses
    # duplicate geometries to a fake 100%.
    honest = (honest_map or {}).get(rec.get("file"))
    n_realized_distinct: Optional[int] = None
    completeness_geom_ratio: Optional[float] = None        # vs THIS file's n_theory
    completeness_geom_ratio_self: Optional[float] = None   # vs honest n_expected
    honest_n_expected: Optional[int] = None
    n_missing_geom: Optional[int] = None
    honest_basis: Optional[str] = None
    if honest is not None and honest.get("status") == "ok":
        nrd = honest.get("n_realized_distinct")
        # Honest detector intersects realized with its OWN expected set; use the
        # realized-IN-expected count when present so the numerator can never
        # exceed the denominator via an out-of-set geometry.
        nrd_in = honest.get("n_realized_in_expected", nrd)
        if isinstance(nrd, int):
            n_realized_distinct = nrd
            num = nrd_in if isinstance(nrd_in, int) else nrd
            # (a) vs the Pólya n_theory denominator used by the legacy ratio:
            completeness_geom_ratio = round(min(1.0, num / n_theory), 4)
            n_missing_geom = max(0, n_theory - num)
            # (b) fully self-consistent geometric ratio vs the honest detector's
            #     OWN expected Burnside count (the 5/8 ground truth above).
            he = honest.get("n_expected")
            if isinstance(he, int) and he > 0:
                honest_n_expected = he
                completeness_geom_ratio_self = round(min(1.0, num / he), 4)
            honest_basis = "find_isomer_coverage.n_realized_distinct"

    descriptor = cell_descriptor(
        class_=rec.get("class", "unknown"),
        cn=cn,
        donor_labels=donor_labels,
        n_chelate_pairs=n_chelate_pairs,
        ligand_topologies=ligand_topologies,
        metal_symbols=[metal_sym],
    )

    return {
        "file": rec.get("file"),
        "smi": rec.get("smiles"),
        "class": rec.get("class"),
        "metal": metal_sym,
        "cn": cn,
        "donor_multiset": "".join(sorted(donor_labels)),
        "n_chelate_pairs": n_chelate_pairs,
        "ligand_topologies": ligand_topologies,
        "cell_descriptor": descriptor,
        "geoms_considered": list(per_geom.keys()),
        "n_theory_per_geom": per_geom,          # PRIMARY centre breakdown
        "n_theory": n_theory,                   # PRODUCT over all metal centres
        # MULTI-METAL keys (2026-07-15).  n_theory_first_metal preserves the OLD
        # single-centre value; for a mono-metal record it equals n_theory
        # (byte-identical).  sum(n_theory_per_metal[i]) ≠ n_theory (it is a
        # product); n_theory_per_geom breaks down the PRIMARY centre only.
        "n_metals": n_metals,
        "n_theory_per_metal": per_metal_theory,
        "n_theory_first_metal": per_metal_theory[0],
        "multi_metal": n_metals > 1,
        "n_emit": n_emit,
        "n_missing": n_missing,
        "n_extra": n_extra,
        "completeness_ratio": round(completeness_ratio, 4),
        "raw_ratio": round(raw_ratio, 4),
        # HONEST geometry-deduped keys (None when no sidecar for this file)
        "n_realized_distinct": n_realized_distinct,
        "completeness_geom_ratio": completeness_geom_ratio,
        "completeness_geom_ratio_self": completeness_geom_ratio_self,
        "honest_n_expected": honest_n_expected,
        "n_missing_geom": n_missing_geom,
        "honest_numerator_basis": honest_basis,
    }


def _worker(args):
    rec, achiral, honest_map = args
    try:
        return compute_completeness_for_record(rec, achiral=achiral,
                                               honest_map=honest_map)
    except Exception as exc:  # pragma: no cover
        return {"file": rec.get("file"),
                "smi": rec.get("smiles"),
                "error": f"worker_exc:{type(exc).__name__}:{exc}"}


# ---------------------------------------------------------------------------
# Aggregation
# ---------------------------------------------------------------------------


def aggregate(records: List[Dict]) -> Dict:
    """Aggregate completeness metric per cell descriptor.

    The HONEST geometry-deduped ratio (``completeness_geom_ratio``) is used as
    the scored ratio whenever the honest sidecar supplied it for a record;
    otherwise the record falls back to the legacy frame-count
    ``completeness_ratio``.  Both an honest-only and a legacy-only aggregate are
    surfaced so the blindspot delta is visible.
    """
    cells: Dict[str, List[float]] = defaultdict(list)
    cell_n_theory: Dict[str, List[int]] = defaultdict(list)
    cell_n_emit: Dict[str, List[int]] = defaultdict(list)

    overall_ratios: List[float] = []        # scored (honest where available)
    legacy_ratios: List[float] = []         # legacy frame-count only
    honest_ratios: List[float] = []         # honest only (records with sidecar)
    n_zero = 0
    n_total = 0
    n_full = 0
    n_with_honest = 0

    for r in records:
        if not r or r.get("error"):
            continue
        n_total += 1
        legacy_ratio = r["completeness_ratio"]
        # Honest ratio: prefer the fully self-consistent geometric ratio
        # (n_realized_distinct / honest n_expected — both from the validated
        # find_isomer_coverage detector, e.g. 5/8=0.625) over the hybrid
        # (honest numerator / Polya n_theory) which mixes two enumeration models
        # and under-reports.  Fall back to the hybrid, then to legacy.
        geom_ratio_self = r.get("completeness_geom_ratio_self")
        geom_ratio_hybrid = r.get("completeness_geom_ratio")
        geom_ratio = (geom_ratio_self if geom_ratio_self is not None
                      else geom_ratio_hybrid)
        # Scored ratio = honest when present, else legacy (back-compat).
        ratio = geom_ratio if geom_ratio is not None else legacy_ratio
        if geom_ratio is not None:
            n_with_honest += 1
            honest_ratios.append(geom_ratio)
        legacy_ratios.append(legacy_ratio)
        cells[r["cell_descriptor"]].append(ratio)
        cell_n_theory[r["cell_descriptor"]].append(r["n_theory"])
        cell_n_emit[r["cell_descriptor"]].append(r["n_emit"])
        overall_ratios.append(ratio)
        if r["n_emit"] == 0:
            n_zero += 1
        if ratio >= 1.0:
            n_full += 1

    def _stats(values: List[float]) -> Dict:
        if not values:
            return {"n": 0}
        s = sorted(values)
        n = len(s)
        return {
            "n": n,
            "mean": round(sum(s) / n, 4),
            "median": round(s[n // 2], 4),
            "p10": round(s[max(0, int(0.10 * n))], 4),
            "p90": round(s[min(n - 1, int(0.90 * n))], 4),
            "min": round(min(s), 4),
            "max": round(max(s), 4),
            "std": round(statistics.pstdev(s), 4) if n > 1 else 0.0,
        }

    cell_stats = {}
    for desc, vals in cells.items():
        st = _stats(vals)
        st["sum_n_theory"] = sum(cell_n_theory[desc])
        st["sum_n_emit"] = sum(cell_n_emit[desc])
        st["mean_n_theory"] = round(
            sum(cell_n_theory[desc]) / max(1, len(cell_n_theory[desc])), 2
        )
        st["mean_n_emit"] = round(
            sum(cell_n_emit[desc]) / max(1, len(cell_n_emit[desc])), 2
        )
        cell_stats[desc] = st

    # Rank cells by mean ratio (worst first = highest fix-leverage)
    ranked = sorted(
        ((desc, st) for desc, st in cell_stats.items() if st["n"] >= 5),
        key=lambda kv: kv[1]["mean"],
    )
    worst20 = [(d, s) for d, s in ranked[:20]]
    best20 = [(d, s) for d, s in ranked[-20:][::-1]]

    # %cells below full completeness (anti-masking: a mean of 0.97 can hide
    # that 40% of cells are below 1.0).
    cells_below = sum(1 for st in cell_stats.values() if st["mean"] < 1.0)
    n_cells = len(cell_stats)

    def _mean(vals: List[float]) -> Optional[float]:
        return round(sum(vals) / len(vals), 4) if vals else None

    return {
        "n_records": n_total,
        "n_zero_emit": n_zero,
        "n_full_completeness": n_full,
        # frac_full_completeness now computed on the SCORED ratio (honest where
        # available) — this is the headline going forward.
        "frac_full_completeness": round(n_full / max(1, n_total), 4),
        "overall": _stats(overall_ratios),
        # Blindspot delta: honest vs legacy means side-by-side.
        "n_with_honest_numerator": n_with_honest,
        "mean_ratio_scored": _mean(overall_ratios),
        "mean_ratio_legacy_framecount": _mean(legacy_ratios),
        "mean_ratio_honest_geom": _mean(honest_ratios),
        "pct_cells_below_full": round(100.0 * cells_below / max(1, n_cells), 2),
        "n_cells_below_full": cells_below,
        "n_cells": n_cells,
        "per_cell": cell_stats,
        "worst20_cells": [{"cell": d, **s} for d, s in worst20],
        "best20_cells": [{"cell": d, **s} for d, s in best20],
    }


# ---------------------------------------------------------------------------
# I/O
# ---------------------------------------------------------------------------


def load_isocoverage(path: Path) -> Iterable[Dict]:
    with open(path, "r") as fh:
        for line in fh:
            line = line.strip()
            if not line:
                continue
            try:
                yield json.loads(line)
            except json.JSONDecodeError:
                continue


def run_on_archive(isocov_path: Path,
                   output_path: Path,
                   summary_path: Optional[Path] = None,
                   achiral: bool = True,
                   procs: int = 8,
                   limit: Optional[int] = None,
                   honest_isocov: Optional[Path] = None) -> Dict:
    """Run the detector on one isocoverage JSONL and write JSONL + summary.

    ``honest_isocov`` (optional) is a ``find_isomer_coverage.py`` JSONL whose
    geometry-deduped ``n_realized_distinct`` replaces the frame-count numerator.
    If None, we auto-discover a sibling ``<archive>_isomer_coverage.jsonl``.
    """
    records = list(load_isocoverage(isocov_path))
    if limit:
        records = records[:limit]

    if honest_isocov is None:
        honest_isocov = discover_honest_isocov(isocov_path)
    honest_map: Dict[str, Dict] = {}
    if honest_isocov is not None and Path(honest_isocov).is_file():
        honest_map = load_honest_isocov(Path(honest_isocov))

    t0 = time.time()
    if procs > 1 and len(records) > 100:
        with mp.Pool(procs) as pool:
            out = pool.map(_worker,
                           [(r, achiral, honest_map) for r in records])
    else:
        out = [_worker((r, achiral, honest_map)) for r in records]
    elapsed = time.time() - t0

    out = [r for r in out if r is not None]

    with open(output_path, "w") as fh:
        for r in out:
            fh.write(json.dumps(r, sort_keys=False) + "\n")

    summary = aggregate(out)
    summary["isocoverage_source"] = str(isocov_path)
    summary["honest_isocov_source"] = (str(honest_isocov)
                                       if honest_map else None)
    summary["n_honest_records_loaded"] = len(honest_map)
    summary["achiral_quotient"] = achiral
    summary["elapsed_s"] = round(elapsed, 2)
    summary["n_input"] = len(records)

    if summary_path:
        with open(summary_path, "w") as fh:
            json.dump(summary, fh, indent=2, sort_keys=False)
    return summary


# ---------------------------------------------------------------------------
# CLI
# ---------------------------------------------------------------------------


def main(argv: Optional[List[str]] = None) -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("isocoverage", type=Path, help="Path to *_isocoverage.jsonl")
    ap.add_argument("--output", type=Path, required=True,
                    help="Path to write per-record JSONL")
    ap.add_argument("--summary", type=Path, default=None,
                    help="Path to write summary JSON")
    ap.add_argument("--procs", type=int, default=8)
    ap.add_argument("--limit", type=int, default=None)
    ap.add_argument("--honest-isocov", type=Path, default=None,
                    help="find_isomer_coverage.py JSONL (geometry-deduped "
                         "n_realized_distinct) to use as the HONEST numerator. "
                         "Auto-discovered as a sibling *_isomer_coverage.jsonl "
                         "if omitted.")
    ap.add_argument("--achiral", action="store_true", default=True,
                    help="Quotient by full point group (default, achiral)")
    ap.add_argument("--chiral", dest="achiral", action="store_false",
                    help="Quotient by proper rotations only (count Λ/Δ "
                         "as distinct)")
    args = ap.parse_args(argv)

    summary = run_on_archive(args.isocoverage,
                             args.output,
                             summary_path=args.summary,
                             achiral=args.achiral,
                             procs=args.procs,
                             limit=args.limit,
                             honest_isocov=args.honest_isocov)
    # Brief stdout report
    ov = summary["overall"]
    print(f"[polya_completeness] source: {args.isocoverage}")
    print(f"  records: {summary['n_records']}  zero-emit: "
          f"{summary['n_zero_emit']}  full-complete: "
          f"{summary['n_full_completeness']}")
    if summary.get("n_with_honest_numerator"):
        print(f"  HONEST numerator: {summary['n_with_honest_numerator']}"
              f"/{summary['n_records']} records  src={summary.get('honest_isocov_source')}")
        print(f"    mean ratio  legacy(framecount)={summary.get('mean_ratio_legacy_framecount')}"
              f"  honest(geom)={summary.get('mean_ratio_honest_geom')}")
    else:
        print("  HONEST numerator: (no sidecar found — legacy frame-count ratio)")
    print(f"  pct_cells_below_full: {summary.get('pct_cells_below_full')}% "
          f"({summary.get('n_cells_below_full')}/{summary.get('n_cells')})")
    print(f"  overall ratio: mean={ov.get('mean', 0)}  median="
          f"{ov.get('median', 0)}  p10={ov.get('p10', 0)}  "
          f"p90={ov.get('p90', 0)}")
    print(f"  elapsed: {summary['elapsed_s']}s")
    if summary.get("worst20_cells"):
        print("  WORST 5 CELLS (by mean ratio):")
        for c in summary["worst20_cells"][:5]:
            print(f"    {c['cell']:65s} n={c['n']:4d}  "
                  f"mean={c['mean']:.3f}  "
                  f"theory={c['mean_n_theory']:.1f}  "
                  f"emit={c['mean_n_emit']:.1f}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
