#!/usr/bin/env python
"""Isomer-Coverage-Gap detector — compares theoretical (Pólya + F11) vs
observed isomer fingerprints in DELFIN multi-frame XYZ output.

Detector intent:
    Quantify the gap between the theoretical isomer count (Pólya/Burnside
    enumeration over the coordination polyhedron + ligand-topology filter)
    and the isomer count actually observed in DELFIN's output.  Identify
    which specific isomer fingerprints are missing so subsequent iterations
    can target the under-covered cohorts.

Goal: DELFIN should be COMPLETE — all chemically distinct coordination
isomers generated, then >=1 of them lies near X-ray. Per SMILES we report:
    - theoretical isomer count  (Pólya / Burnside, with F11 ligand-topology
      filter — re-uses ``theoretical_isomers.py`` which calls DELFIN's own
      enumerator)
    - observed isomer fingerprints (from DELFIN's per-frame ``label=`` token)
    - missing fingerprints (theoretical \\ observed)
    - extra fingerprints (observed \\ theoretical) — usually conformer/
      geometry-prefix labels that fall outside Pólya's canonical-form set
    - coverage_pct = found / theoretical * 100

Pure analytical / group-theoretic — no QM, no calibration, no thresholds.
Pólya enumeration is exact mathematics (Burnside lemma).

CLI
---
    # Single archive
    python find_isomer_coverage_gap.py <archive-dir>

    # Custom output path
    python find_isomer_coverage_gap.py <archive-dir> \\
        --output <archive-dir>_isocoverage.jsonl

    # Subsample for quick iterations
    python find_isomer_coverage_gap.py <archive-dir> --sample 200

    # Multiple archives in one invocation
    python find_isomer_coverage_gap.py \\
        <archive-dir-A> <archive-dir-B> --sample 300

The label -> SMILES pool is taken from ``--pool-files`` or, when absent, from
the ``WEDDELL_SMILES_POOL`` environment variable (see ``delfin.weddell._config``).
The Pólya enumeration runs in a subprocess of the same interpreter
(``sys.executable``); ``delfin`` and ``weddell`` must be importable there.

Output JSONL (one record per file)::

    {
      "file": "01-Fe_CO_3_NHC_2.xyz",
      "smiles": "O#[C+][Fe-3]([C+]#O)...",
      "class": "sigma",
      "metal": "Fe",
      "cn": 5,
      "donor_labels": ["C","C","C","C","C"],
      "n_chelate_pairs": 0,
      "ligand_topologies": [],
      "theoretical_count": 6,
      "theoretical_fingerprints": ["all-cis","ap-C0/C0-C0,C1-C1", ...],
      "n_frames": 22,
      "n_unique_observed_fps": 6,
      "found_count": 6,
      "missing_count": 0,
      "extra_count": 0,
      "coverage_pct": 100.0,
      "completeness_score": 1.0,
      "missing_fingerprints": [],
      "extra_fingerprints": [],
      "flag": "complete"
    }

Aggregate stats to stdout:  per-class mean theoretical / observed /
coverage; top-N missing-isomer patterns.

Read-only on inputs.  Writes only the JSONL file (and stdout report).
"""
from __future__ import annotations

import argparse
import json
import os
import random
import re
import subprocess
import sys
from collections import Counter, defaultdict
from pathlib import Path
from typing import Dict, Iterator, List, Optional, Tuple

from delfin.weddell import _config

# Reuse XYZ parser + label utilities from existing detectors
SCRIPTS_DIR = Path(__file__).resolve().parent
from delfin.weddell.detectors.find_topology_loss import (  # noqa: E402
    label_from_filename,
    label_from_header,
    load_pool,
    class_of,
)
from delfin.weddell.detectors.find_triangle_h import parse_multiframe_xyz  # noqa: E402
from delfin.weddell.detectors.calibration_framework import load_runtime_thresholds_for  # noqa: E402

# HONEST geometry-deduped coverage (blindspot fix 2026-06-12).  The label-based
# coverage_pct below intersects DELFIN ``label=`` tokens with Pólya labels — it
# trusts the enumeration token, NOT realized geometry.  find_isomer_coverage
# computes n_realized_distinct via a rotation-group stereo-fingerprint of actual
# 3D donor coordinates (geometry-deduped; self-validated on a reference system
# with 8 theoretical / 5 built / 3 realised isomers).  We
# compute it inline per file and emit an HONEST coverage_geom_pct key alongside.
try:
    from delfin.weddell.detectors.find_isomer_coverage import analyse_complex as _honest_analyse
except Exception:  # pragma: no cover
    _honest_analyse = None


def _runtime_thresholds(metric: str) -> dict:
    return load_runtime_thresholds_for("isomer_coverage_gap", metric)


def _t(metric: str, key: str, default):
    return _runtime_thresholds(metric).get(key, default)


def _tv(metric: str, key: str, default):
    """Scalar variant: unwraps {"value": x} stats-dict overrides."""
    v = _t(metric, key, default)
    if isinstance(v, dict):
        return v.get("value", default)
    return v


# Module-level coverage threshold (default = 100.0% i.e. flag "complete"
# only when all theoretical isomers observed). YAML-overridable.
_COMPLETE_COVERAGE_PCT_DEFAULT = 100.0


PYBIN = sys.executable

# Default SMILES pool (LABEL|SMILES per line): the configured pool file, if any
_DEFAULT_POOLS = [Path(_config.smiles_pool())] if _config.smiles_pool() else []


# Geometry-prefix words DELFIN prepends to canonical-form labels.
# We strip them so the residual matches the Pólya canonical label
# (cf. ``_label_from_canonical_form`` in DELFIN's ``smiles_converter.py``).
_GEOM_PREFIXES = (
    "trigonal-bipyramidal ",
    "trigonal-prismatic ",
    "trigonal-planar ",
    "trigonal-pyramidal ",
    "T-shape ",
    "T-shaped ",
    "square-planar ",
    "square-pyramidal ",
    "square-antiprismatic ",
    "see-saw ",
    "octahedral ",
    "capped-octahedral ",
    "pentagonal-bipyramidal ",
    "tricapped-trigonal-prismatic ",
    "trigonal-bipyr ",
    "linear ",
    "tetrahedral ",
    "dodecahedral ",
    # also common forms with hyphens collapsed
    "TBP ", "TPR ", "OH ", "SQ ", "SP ", "PBP ", "COH ", "SAP ", "DD ",
    "TS ", "SS ", "LIN ", "TH ", "TP ", "TTP ",
)

_CONF_SUFFIX_RE = re.compile(r"-(?:conf)?\d+$")
_PUCKER_LABEL_RE = re.compile(r"^pucker-?\d*\b", re.IGNORECASE)


def normalize_label(label: str) -> str:
    """Strip DELFIN's geometry prefix + ``-confN`` / ``-N`` suffix.

    Returns the residual fingerprint that should match the Pólya
    canonical label.  Returns empty string for non-fingerprint labels
    such as ``"Isomer 1"``, ``"pucker-9 chair"``.
    """
    if not label:
        return ""
    s = label.strip()
    # Strip DELFIN's geometry prefix.  Order matters: longer first.
    for pref in sorted(_GEOM_PREFIXES, key=len, reverse=True):
        if s.startswith(pref):
            s = s[len(pref):]
            break
    # Generic Isomer placeholder → empty (mono-isomer / undecodable)
    if s.lower().startswith("isomer "):
        return ""
    if _PUCKER_LABEL_RE.match(s):
        # conformer label, not isomer fingerprint
        return ""
    # Strip trailing -confN / -N suffix
    s = _CONF_SUFFIX_RE.sub("", s)
    # Bare ``conf`` / ``conf-N`` placeholders (DELFIN emits when no
    # isomer-classification was assigned — mono-conformer fallback).
    if s.lower() in ("conf", "confs", ""):
        return ""
    return s.strip()


# ------------------------------------------------------------------ #
# Batched subprocess: enumerate theoretical isomers for many SMILES
# in a single Python session (avoids 1.5s/SMILES startup overhead).
# ------------------------------------------------------------------ #

_BATCH_ENUM_SCRIPT = r"""
import os, sys, json
os.environ['PYTHONHASHSEED'] = '0'
from rdkit import Chem
from delfin.smiles_converter import (
    _enumerate_topological_isomers,
    _label_from_canonical_form,
    _chelate_pairs,
    _donor_type_map,
    _METAL_SET,
)
from delfin.weddell.detectors.ligand_topology import classify_ligand, _ligand_groups_per_metal

# Mirror DELFIN's _TOPO_TRANS_POSITIONS for F11 filter
_TRANS_POSITIONS = {
    'OH':  [(0,1),(2,3),(4,5)],
    'SQ':  [(0,1),(2,3)],
    'TBP': [(0,1)],
    'SP':  [(1,3),(2,4)],
    'PBP': [(0,1)],
    'COH': [(0,1),(2,3),(4,5)],
    'SAP': [(0,6),(1,7),(2,4),(3,5)],
    'DD':  [(0,2),(1,3),(4,6),(5,7)],
    'TS':  [(0,1)],
    'SS':  [(0,1)],
    'LIN': [(0,1)],
}
_EQUATORIAL_POS = {'OH': {0,1,2,3}}


def _is_meridional(positions, geom):
    n = 0
    for a, b in _TRANS_POSITIONS.get(geom, []):
        if a in positions and b in positions:
            n += 1
    return n == 1


def _is_facial(positions, geom):
    for a, b in _TRANS_POSITIONS.get(geom, []):
        if a in positions and b in positions:
            return False
    return True


def _is_planar_4(positions, geom):
    eq = _EQUATORIAL_POS.get(geom)
    if eq is None:
        return True
    return set(positions) == eq


def _perm_satisfies_topology(perm, geom, lig_donor_listidxs, lig_topos):
    listidx_to_pos = {li: pos for pos, li in enumerate(perm)}
    for donor_listidxs, topo in zip(lig_donor_listidxs, lig_topos):
        positions = {listidx_to_pos[li] for li in donor_listidxs
                     if li in listidx_to_pos}
        if len(positions) != len(donor_listidxs):
            continue
        if topo == 'tridentate-mer' and not _is_meridional(positions, geom):
            return False
        if topo == 'tridentate-fac-rigid' and not _is_facial(positions, geom):
            return False
        if topo == 'tetradentate-planar' and not _is_planar_4(positions, geom):
            return False
    return True


def enumerate_one(smiles):
    try:
        mol = Chem.MolFromSmiles(smiles, sanitize=False)
    except Exception as e:
        return {'error': f'parse exception: {e}'}
    if mol is None:
        return {'error': 'parse failed'}
    try:
        metal_lig_info = _ligand_groups_per_metal(mol)
    except Exception:
        metal_lig_info = {}
    # Donor environment classes (element + Morgan-radius-2 hash) — same
    # convention DELFIN uses at runtime, see smiles_converter.py around
    # line 20221 (`donor_labels = [f"{k[0]}{key_to_class[k]}"]`).  Without
    # the Morgan class, theoretical labels say "N-N-ax" while observed
    # labels carry "N0-N1-ax" → spurious 0% coverage.
    try:
        dtype_map = _donor_type_map(mol)
    except Exception:
        dtype_map = {}
    metals = []
    for atom in mol.GetAtoms():
        if atom.GetSymbol() not in _METAL_SET:
            continue
        metal_idx = atom.GetIdx()
        metal_sym = atom.GetSymbol()
        donor_indices = [n.GetIdx() for n in atom.GetNeighbors()
                         if n.GetAtomicNum() > 1]
        donor_keys = [
            dtype_map.get(d, (mol.GetAtomWithIdx(d).GetSymbol(), frozenset()))
            for d in donor_indices
        ]
        # Stable per-metal class numbering matching DELFIN's runtime
        uniq_keys = sorted(
            set(donor_keys),
            key=lambda k: (k[0], tuple(sorted(k[1]))),
        )
        key_to_class = {k: i for i, k in enumerate(uniq_keys)}
        donor_labels = [f"{k[0]}{key_to_class[k]}" for k in donor_keys]
        donor_syms = [k[0] for k in donor_keys]
        n_coord = len(donor_indices)
        atom_to_listidx = {ai: li for li, ai in enumerate(donor_indices)}
        try:
            atom_chelates = _chelate_pairs(mol, metal_idx, donor_indices)
            chelate_pairs = []
            for cp in atom_chelates:
                pp = sorted(cp)
                if (len(pp) == 2 and pp[0] in atom_to_listidx
                        and pp[1] in atom_to_listidx):
                    chelate_pairs.append(frozenset([
                        atom_to_listidx[pp[0]], atom_to_listidx[pp[1]]
                    ]))
        except Exception:
            chelate_pairs = []

        lig_groups = metal_lig_info.get(metal_idx, [])
        lig_donor_listidxs = []
        lig_topos = []
        for donor_atomidxs, lig_atoms in lig_groups:
            listidxs = [atom_to_listidx[d] for d in donor_atomidxs
                        if d in atom_to_listidx]
            if len(listidxs) >= 3:
                try:
                    topo = classify_ligand(mol, donor_atomidxs, lig_atoms)
                except Exception:
                    topo = ''
                lig_donor_listidxs.append(listidxs)
                lig_topos.append(topo)
        try:
            polya = _enumerate_topological_isomers(
                donor_labels, n_coord, chelate_pairs, metal_symbol=metal_sym)
        except Exception as e:
            polya = []

        canonical_forms = []
        n_filtered = 0
        seen_canon = set()
        for canonical, perm in polya:
            geom = canonical[0] if isinstance(canonical, tuple) else None
            if lig_donor_listidxs and geom:
                if not _perm_satisfies_topology(
                        list(perm), geom, lig_donor_listidxs, lig_topos):
                    n_filtered += 1
                    continue
            canon_key = str(canonical)
            if canon_key in seen_canon:
                continue
            seen_canon.add(canon_key)
            try:
                label = _label_from_canonical_form(canonical)
            except Exception:
                label = ''
            canonical_forms.append({
                'geom': geom,
                'label': label,
                # Emit the canonical form (blindspot fix 2026-07-17) so the coverage
                # matcher can derive the BARE-ELEMENT label.  Without it, a homoleptic-
                # by-element but Morgan-distinct donor set (bis-chelate N0N0N1N1) keeps a
                # Morgan label ('cis') that bareifies to 'cis', while the purely geometric
                # labeller (bare N4) emits 'trans' — so a perfectly-realised isomer (clean
                # SQ/OH) never matched and read falsely "crystal-isomer-missing" (four
                # reference crystals).  Additive: only ADDS matchable bare labels.
                'canonical': canon_key,
            })
        metals.append({
            'metal_idx': metal_idx,
            'metal_sym': metal_sym,
            'cn': n_coord,
            'donor_labels': donor_labels,
            'donor_syms': donor_syms,
            'n_chelate_pairs': len(chelate_pairs),
            'ligand_topologies': lig_topos,
            'n_polya_raw': len(polya),
            'n_filtered_by_topology': n_filtered,
            'theoretical_count': len(canonical_forms),
            'theoretical_isomers': canonical_forms,
        })
    return {'metals': metals}


# Read JSONL of {label, smiles} from stdin, emit one JSONL per result.
# Outer try-guard on every record so a Python-level exception in
# enumerate_one cannot kill the loop and silently drop the remaining
# SMILES (used to surface as "enum missing" rows downstream).
for line in sys.stdin:
    line = line.strip()
    if not line:
        continue
    try:
        rec = json.loads(line)
    except Exception as e:
        print(json.dumps({'label': '', 'smiles': '',
                          'error': f'bad input line: {e}'}), flush=True)
        continue
    label = rec.get('label', '')
    smi = rec.get('smiles', '')
    try:
        res = enumerate_one(smi)
    except Exception as e:
        res = {'error': f'enumerate_one exception: {type(e).__name__}: {e}'}
    res['label'] = label
    res['smiles'] = smi
    sys.stdout.write(json.dumps(res) + '\n')
    sys.stdout.flush()
"""


def _run_enum_subprocess(items: List[Tuple[str, str]],
                         timeout: int) -> Tuple[Dict[str, Dict], str, int]:
    """Spawn one subprocess for ``items`` and return (results, stderr, rc).

    Always sets ``PYTHONUNBUFFERED=1`` so per-SMILES stdout lines reach the
    parent before a potential RDKit C-level crash on a later SMILES could
    swallow them.  ``rc`` is -9 on TimeoutExpired (SIGKILL convention).
    """
    if not items:
        return {}, "", 0
    env = os.environ.copy()
    env["PYTHONUNBUFFERED"] = "1"
    env["PYTHONHASHSEED"] = "0"
    proc = subprocess.Popen(
        [PYBIN, "-u", "-c", _BATCH_ENUM_SCRIPT],
        stdin=subprocess.PIPE, stdout=subprocess.PIPE,
        stderr=subprocess.PIPE, text=True, env=env,
    )
    inp = "\n".join(json.dumps({"label": lbl, "smiles": smi})
                    for lbl, smi in items) + "\n"
    timed_out = False
    try:
        out, err = proc.communicate(input=inp, timeout=timeout)
    except subprocess.TimeoutExpired:
        proc.kill()
        out, err = proc.communicate()
        timed_out = True
    rc = -9 if timed_out else (proc.returncode if proc.returncode is not None
                               else -1)
    results: Dict[str, Dict] = {}
    for line in out.splitlines():
        line = line.strip()
        if not line:
            continue
        try:
            rec = json.loads(line)
        except Exception:
            continue
        results[rec.get("label", "")] = rec
    return results, err or "", rc


def batch_enumerate(items: List[Tuple[str, str]],
                    timeout: int = 1200,
                    _depth: int = 0) -> Dict[str, Dict]:
    """Enumerate theoretical isomers for many (label, smiles) pairs in
    a subprocess.  Returns label -> result dict.

    Robust against mid-batch RDKit C-level crashes / hangs:
      1. Run the whole chunk in one subprocess (fast path).
      2. If one or more SMILES are missing from the result set, recurse:
         split the missing items in half and retry each half (binary
         search isolates the offending SMILES).
      3. Single-item recursion that still yields no result records the
         offender as ``{'error': 'subprocess_crashed', 'stderr': ...}``
         instead of silently dropping it (which used to surface as
         ``"enum missing"`` 300 records downstream).
    """
    if not items:
        return {}
    results, err, rc = _run_enum_subprocess(items, timeout=timeout)
    missing = [(lbl, smi) for lbl, smi in items if lbl not in results]
    if not missing:
        return results

    # Single-item path: subprocess died on this exact SMILES.  Capture
    # diagnostic so the JSONL row is informative instead of "enum missing".
    if len(items) == 1:
        lbl, smi = items[0]
        results[lbl] = {
            "label": lbl,
            "smiles": smi,
            "error": (f"subprocess_crashed rc={rc} "
                      f"stderr={(err or '')[:200]}"),
        }
        return results

    # Bound recursion depth so a totally broken environment doesn't loop.
    if _depth > 10:
        for lbl, smi in missing:
            results[lbl] = {
                "label": lbl,
                "smiles": smi,
                "error": f"subprocess_unrecovered rc={rc}",
            }
        return results

    # Binary-split missing items and retry; results from non-crashed
    # SMILES from the first call are preserved.
    mid = max(1, len(missing) // 2)
    left = missing[:mid]
    right = missing[mid:]
    sub_to = max(60, timeout // 2)
    results.update(batch_enumerate(left, timeout=sub_to, _depth=_depth + 1))
    if right:
        results.update(
            batch_enumerate(right, timeout=sub_to, _depth=_depth + 1))
    return results


# ------------------------------------------------------------------ #
# Analysis: combine theoretical with observed fingerprints
# ------------------------------------------------------------------ #

def collect_observed_fingerprints(xyz_path: Path) -> Tuple[int, List[str], List[str]]:
    """Parse a multi-frame XYZ; return (n_frames, raw_labels, normalized_fps).

    normalized_fps: list of non-empty fingerprints (one per frame, may
    repeat).  raw_labels: original ``label=`` text per frame.
    """
    raw_labels: List[str] = []
    fps: List[str] = []
    n_frames = 0
    for header, _atoms in parse_multiframe_xyz(xyz_path):
        n_frames += 1
        m = re.search(r"label=(.*)$", header)
        lab = m.group(1).strip() if m else ""
        raw_labels.append(lab)
        fp = normalize_label(lab)
        if fp:
            fps.append(fp)
    return n_frames, raw_labels, fps


def coverage_for_file(theoretical: Dict, n_frames: int,
                       observed_fps: List[str],
                       honest: Optional[Dict] = None) -> Dict:
    """Build a coverage record for one file.

    theoretical is the per-SMILES enumeration result (``{'metals': [...]}``).

    ``honest`` (optional) is a ``find_isomer_coverage.analyse_complex`` record
    for the SAME file: it supplies the HONEST geometry-deduped numerator
    (``n_realized_distinct``) so a ``coverage_geom_pct`` is reported alongside
    the label-trusting ``coverage_pct``.
    """
    if "error" in theoretical:
        return {
            "error": theoretical["error"],
            "n_frames": n_frames,
        }
    metals = theoretical.get("metals", []) or []
    # Pool theoretical fingerprints across all metal centres
    expected_fps = set()
    cn_list = []
    metal_syms = []
    donor_labels_all = []
    n_chelates_all = 0
    lig_topos_all: List[str] = []
    n_polya_raw = 0
    n_filtered = 0
    theo_count = 0
    for m in metals:
        for iso in m.get("theoretical_isomers", []):
            lab = iso.get("label", "")
            if lab:
                expected_fps.add(lab)
        cn_list.append(m.get("cn"))
        metal_syms.append(m.get("metal_sym"))
        donor_labels_all.append(m.get("donor_labels"))
        n_chelates_all += m.get("n_chelate_pairs", 0)
        lig_topos_all += m.get("ligand_topologies", []) or []
        n_polya_raw += m.get("n_polya_raw", 0)
        n_filtered += m.get("n_filtered_by_topology", 0)
        theo_count += m.get("theoretical_count", 0)

    obs_set = set(observed_fps)
    found = expected_fps & obs_set
    missing = expected_fps - obs_set
    extra = obs_set - expected_fps
    n_theo = len(expected_fps)
    coverage_pct = 100.0 * len(found) / n_theo if n_theo else 0.0

    # HONEST geometry-deduped coverage (blindspot fix 2026-06-12).
    honest_n_realized: Optional[int] = None
    honest_n_expected: Optional[int] = None
    coverage_geom_pct: Optional[float] = None
    if honest is not None and honest.get("status") == "ok":
        nrd = honest.get("n_realized_in_expected", honest.get("n_realized_distinct"))
        he = honest.get("n_expected")
        if isinstance(nrd, int):
            honest_n_realized = honest.get("n_realized_distinct")
        if isinstance(nrd, int) and isinstance(he, int):
            honest_n_expected = he
            coverage_geom_pct = round(100.0 * nrd / he, 2) if he else 0.0

    complete_pct_min = _tv(
        "coverage", "complete_pct_min", _COMPLETE_COVERAGE_PCT_DEFAULT
    )
    if n_theo == 0:
        flag = "no_theoretical"  # mono-isomer SMILES (CN<=2 homoleptic etc.)
    elif missing and coverage_pct < complete_pct_min:
        flag = "missing_isomers"
    elif extra and not missing:
        flag = "extra_only"
    else:
        flag = "complete"

    return {
        "n_metals": len(metals),
        "metal_syms": metal_syms,
        "cn_list": cn_list,
        "donor_labels": donor_labels_all,
        "n_chelate_pairs": n_chelates_all,
        "ligand_topologies": lig_topos_all,
        "n_polya_raw": n_polya_raw,
        "n_filtered_by_topology": n_filtered,
        "theoretical_count": n_theo,
        "theoretical_fingerprints": sorted(expected_fps),
        "n_frames": n_frames,
        "n_unique_observed_fps": len(obs_set),
        "observed_fingerprints": sorted(obs_set),
        "found_count": len(found),
        "found_fingerprints": sorted(found),
        "missing_count": len(missing),
        "missing_fingerprints": sorted(missing),
        "extra_count": len(extra),
        "extra_fingerprints": sorted(extra),
        "coverage_pct": round(coverage_pct, 2),
        "completeness_score": round(coverage_pct / 100.0, 4),
        # HONEST geometry-deduped coverage (None when no honest analysis).
        "n_unique_realized_geom": honest_n_realized,
        "n_expected_geom": honest_n_expected,
        "coverage_geom_pct": coverage_geom_pct,
        "flag": flag,
    }


# ------------------------------------------------------------------ #
# Archive sweep
# ------------------------------------------------------------------ #

def scan_archive(archive_dir: Path,
                 lookup: Dict[str, str],
                 sample: int = 0,
                 seed: int = 0,
                 output: Optional[Path] = None,
                 batch_size: int = 200,
                 verbose: bool = True) -> Dict:
    """Scan one archive, write per-file JSONL, return aggregate stats."""
    files = sorted(archive_dir.glob("*.xyz"))
    files = [f for f in files if f.stat().st_size > 0]
    n_total = len(files)
    if sample and sample < n_total:
        rng = random.Random(seed)
        files = rng.sample(files, sample)
        files.sort(key=lambda p: p.name)

    if output is None:
        output = archive_dir.parent / f"{archive_dir.name}_isocoverage.jsonl"

    # Stage 1: collect all (file, smiles, n_frames, observed_fps) up front.
    # Look up SMILES via filename label → header label fallback.
    file_records: List[Dict] = []
    n_unmapped = 0
    for f in files:
        label = label_from_filename(f.name)
        smi = lookup.get(label)
        n_frames = 0
        raw_labels: List[str] = []
        fps: List[str] = []
        try:
            n_frames, raw_labels, fps = collect_observed_fingerprints(f)
        except Exception as e:
            file_records.append({
                "file": f.name,
                "class": class_of(f.name, smi or ""),
                "error": f"parse_xyz: {e}",
            })
            continue
        if smi is None:
            # Header-based lookup via first frame
            try:
                for header, _atoms in parse_multiframe_xyz(f):
                    lab_h = label_from_header(header)
                    if lab_h:
                        smi = lookup.get(lab_h)
                    break
            except Exception:
                pass
        if smi is None:
            n_unmapped += 1
            file_records.append({
                "file": f.name,
                "class": class_of(f.name, ""),
                "n_frames": n_frames,
                "error": "smiles not found",
            })
            continue
        # HONEST geometry-deduped coverage from real 3D coordinates (does NOT
        # trust the label= token).  Best-effort: failures leave honest=None and
        # the label-based coverage_pct is still emitted.
        honest_rec = None
        if _honest_analyse is not None:
            try:
                hr = _honest_analyse(f, smiles=smi or "",
                                     class_str=class_of(f.name, smi or ""))
                if hr.get("status") == "ok":
                    honest_rec = hr
            except Exception:
                honest_rec = None
        file_records.append({
            "file": f.name,
            "class": class_of(f.name, smi),
            "smiles": smi,
            "label": label,
            "n_frames": n_frames,
            "raw_labels": raw_labels,
            "observed_fps": fps,
            "honest": honest_rec,
        })

    # Stage 2: batch-enumerate unique SMILES (one subprocess per batch).
    unique_smiles: Dict[str, str] = {}
    for rec in file_records:
        smi = rec.get("smiles")
        if not smi or smi in unique_smiles:
            continue
        unique_smiles[smi] = rec.get("label", "")
    if verbose:
        print(f"[{archive_dir.name}] {len(file_records)} files, "
              f"{len(unique_smiles)} unique SMILES, {n_unmapped} unmapped",
              file=sys.stderr, flush=True)

    smi_results: Dict[str, Dict] = {}
    smi_items = [(smi, smi) for smi in unique_smiles]  # use SMILES as key
    for chunk_start in range(0, len(smi_items), batch_size):
        chunk = smi_items[chunk_start:chunk_start + batch_size]
        if verbose:
            print(f"  enumerating chunk {chunk_start // batch_size + 1} "
                  f"of {(len(smi_items) - 1) // batch_size + 1} "
                  f"({len(chunk)} SMILES)", file=sys.stderr, flush=True)
        partial = batch_enumerate(chunk)
        smi_results.update(partial)

    # Stage 3: assemble per-file coverage records, write JSONL.
    n_files_written = 0
    n_with_theo = 0
    n_complete = 0
    n_missing_isomers = 0
    n_extra_only = 0
    n_no_theo = 0
    sum_theo = 0
    sum_obs = 0
    sum_cov = 0.0
    sum_cov_geom = 0.0      # honest geometry-deduped coverage accumulator
    n_with_geom = 0
    by_class: Dict[str, Dict] = defaultdict(lambda: {
        "n": 0, "n_with_theo": 0, "sum_theo": 0,
        "sum_obs": 0, "sum_cov": 0.0, "n_complete": 0,
        "n_missing": 0,
    })
    missing_pattern_ctr: Counter = Counter()  # ((geom, class, fp_pattern)) -> n
    missing_fp_global_ctr: Counter = Counter()
    examples_by_pattern: Dict[Tuple[str, ...], List[str]] = defaultdict(list)

    with output.open("w") as out:
        for rec in file_records:
            base = {"file": rec["file"], "class": rec["class"]}
            if "error" in rec:
                out.write(json.dumps({**base, "error": rec["error"]}) + "\n")
                continue
            smi = rec["smiles"]
            theo = smi_results.get(smi, {"error": "enum missing"})
            cov = coverage_for_file(theo, rec["n_frames"], rec["observed_fps"],
                                    honest=rec.get("honest"))
            full = {**base, "smiles": smi, **cov}
            out.write(json.dumps(full) + "\n")
            n_files_written += 1

            cls = rec["class"]
            by_class[cls]["n"] += 1
            if "error" in cov:
                continue
            theo_count = cov["theoretical_count"]
            obs_uniq = cov["n_unique_observed_fps"]
            cov_pct = cov["coverage_pct"]
            if theo_count > 0:
                n_with_theo += 1
                sum_theo += theo_count
                sum_obs += obs_uniq
                sum_cov += cov_pct
                by_class[cls]["n_with_theo"] += 1
                by_class[cls]["sum_theo"] += theo_count
                by_class[cls]["sum_obs"] += obs_uniq
                by_class[cls]["sum_cov"] += cov_pct
            if cov.get("coverage_geom_pct") is not None:
                sum_cov_geom += cov["coverage_geom_pct"]
                n_with_geom += 1
            if cov["flag"] == "complete":
                n_complete += 1
                by_class[cls]["n_complete"] += 1
            elif cov["flag"] == "missing_isomers":
                n_missing_isomers += 1
                by_class[cls]["n_missing"] += 1
                # Record pattern: (CN, donor_label_signature, missing_fp)
                cn = cov["cn_list"][0] if cov["cn_list"] else 0
                donor_sig = "/".join(sorted(
                    "".join(sorted(dl)) for dl in cov["donor_labels"] if dl))
                metal = cov["metal_syms"][0] if cov["metal_syms"] else "?"
                for mfp in cov["missing_fingerprints"]:
                    missing_fp_global_ctr[mfp] += 1
                    pat = (metal, f"CN{cn}", donor_sig, mfp)
                    missing_pattern_ctr[pat] += 1
                    if len(examples_by_pattern[pat]) < 3:
                        examples_by_pattern[pat].append(rec["file"])
            elif cov["flag"] == "extra_only":
                n_extra_only += 1
            elif cov["flag"] == "no_theoretical":
                n_no_theo += 1

    # Aggregate stats
    mean_theo = sum_theo / n_with_theo if n_with_theo else 0.0
    mean_obs = sum_obs / n_with_theo if n_with_theo else 0.0
    mean_cov = sum_cov / n_with_theo if n_with_theo else 0.0
    cls_summary = {}
    for cls, d in by_class.items():
        n = d["n"]
        nt = d["n_with_theo"]
        cls_summary[cls] = {
            "n_files": n,
            "n_with_theo": nt,
            "mean_theoretical": round(d["sum_theo"] / nt, 2) if nt else 0.0,
            "mean_observed": round(d["sum_obs"] / nt, 2) if nt else 0.0,
            "mean_coverage_pct": round(d["sum_cov"] / nt, 1) if nt else 0.0,
            "pct_complete": round(100.0 * d["n_complete"] / max(1, n), 1),
            "pct_missing": round(100.0 * d["n_missing"] / max(1, n), 1),
        }
    top_patterns = []
    for pat, n in missing_pattern_ctr.most_common(20):
        metal, cn, donor_sig, mfp = pat
        top_patterns.append({
            "metal": metal,
            "cn": cn,
            "donor_sig": donor_sig,
            "missing_fp": mfp,
            "n_files": n,
            "examples": examples_by_pattern[pat],
        })
    top_fps = [{"fp": fp, "n_files": n}
               for fp, n in missing_fp_global_ctr.most_common(15)]

    return {
        "archive": str(archive_dir),
        "jsonl_path": str(output),
        "n_files_total": n_total,
        "n_files_written": n_files_written,
        "n_unmapped": n_unmapped,
        "n_with_theoretical": n_with_theo,
        "n_no_theoretical": n_no_theo,
        "n_complete": n_complete,
        "n_missing_isomers": n_missing_isomers,
        "n_extra_only": n_extra_only,
        "mean_theoretical": round(mean_theo, 2),
        "mean_observed": round(mean_obs, 2),
        "mean_coverage_pct": round(mean_cov, 1),
        # HONEST geometry-deduped coverage (blindspot fix 2026-06-12).
        "n_with_geom_coverage": n_with_geom,
        "mean_coverage_geom_pct": (round(sum_cov_geom / n_with_geom, 1)
                                    if n_with_geom else None),
        "pct_complete": round(100.0 * n_complete / max(1, n_files_written), 1),
        "pct_missing_isomers": round(
            100.0 * n_missing_isomers / max(1, n_files_written), 1),
        "per_class": cls_summary,
        "top_missing_patterns": top_patterns,
        "top_missing_fps": top_fps,
    }


# ------------------------------------------------------------------ #
# CLI
# ------------------------------------------------------------------ #

def main() -> int:
    ap = argparse.ArgumentParser(
        description="Isomer-Coverage-Gap detector (Pólya theoretical "
                    "vs DELFIN observed)")
    ap.add_argument("archives", nargs="+",
                    help="One or more <archive>/<run> directories")
    ap.add_argument("--output",
                    help="Custom JSONL path (only valid for single archive)")
    ap.add_argument("--sample", type=int, default=0,
                    help="Random subsample N files per archive (0=all)")
    ap.add_argument("--seed", type=int, default=0)
    ap.add_argument("--pool-files", default="",
                    help="Comma-separated SMILES pool files (LABEL|SMILES); "
                         "default: the WEDDELL_SMILES_POOL file")
    ap.add_argument("--batch-size", type=int, default=200,
                    help="SMILES per Pólya enumeration subprocess")
    ap.add_argument("--quiet", action="store_true")
    args = ap.parse_args()

    if args.pool_files:
        pool_files = [Path(p) for p in args.pool_files.split(",")]
    else:
        pool_files = list(_DEFAULT_POOLS)
    if not pool_files:
        print("ERROR: no SMILES pool: pass --pool-files or set WEDDELL_SMILES_POOL",
              file=sys.stderr)
        return 2
    lookup = load_pool(pool_files)
    print(f"loaded {len(lookup)} label→SMILES mappings", file=sys.stderr)

    if args.output and len(args.archives) > 1:
        print("ERROR: --output only valid for single archive", file=sys.stderr)
        return 2

    rows: List[Dict] = []
    for arc in args.archives:
        path = Path(arc)
        if not path.is_dir():
            print(f"WARN: skip non-directory {arc}", file=sys.stderr)
            continue
        out_path = Path(args.output) if (args.output and len(args.archives) == 1) else None
        stats = scan_archive(path, lookup, sample=args.sample, seed=args.seed,
                             output=out_path, batch_size=args.batch_size,
                             verbose=not args.quiet)
        rows.append(stats)

    # Aggregate stdout report
    print()
    print(f"{'archive':<35} {'files':>7} {'unmap':>6} {'theo>0':>7} "
          f"{'%cmpl':>7} {'%miss':>7} {'mTheo':>6} {'mObs':>6} {'mCov':>6}")
    for r in rows:
        print(f"{Path(r['archive']).name:<35} "
              f"{r['n_files_written']:>7} "
              f"{r['n_unmapped']:>6} "
              f"{r['n_with_theoretical']:>7} "
              f"{r['pct_complete']:>6.1f}% "
              f"{r['pct_missing_isomers']:>6.1f}% "
              f"{r['mean_theoretical']:>6.2f} "
              f"{r['mean_observed']:>6.2f} "
              f"{r['mean_coverage_pct']:>5.1f}%")

    print()
    print("--- per-class ---")
    print(f"{'archive':<25} {'class':<8} {'n':>5} {'mTheo':>6} {'mObs':>6} "
          f"{'mCov':>6} {'%cmpl':>7} {'%miss':>7}")
    for r in rows:
        for cls, d in sorted(r["per_class"].items()):
            print(f"{Path(r['archive']).name:<25} {cls:<8} {d['n_files']:>5} "
                  f"{d['mean_theoretical']:>6.2f} "
                  f"{d['mean_observed']:>6.2f} "
                  f"{d['mean_coverage_pct']:>5.1f}% "
                  f"{d['pct_complete']:>6.1f}% "
                  f"{d['pct_missing']:>6.1f}%")

    print()
    print("--- top missing-isomer patterns (per archive) ---")
    for r in rows:
        if not r["top_missing_patterns"]:
            continue
        print(f"=== {Path(r['archive']).name} ===")
        print(f"{'metal':<6} {'CN':<5} {'donor_sig':<25} "
              f"{'missing_fp':<30} {'n':>5}  examples")
        for p in r["top_missing_patterns"][:15]:
            ex = ",".join(p["examples"][:2])
            print(f"{p['metal']:<6} {p['cn']:<5} {p['donor_sig'][:25]:<25} "
                  f"{p['missing_fp'][:30]:<30} {p['n_files']:>5}  {ex}")

    print()
    for r in rows:
        print(f"per-file JSONL: {r['jsonl_path']}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
