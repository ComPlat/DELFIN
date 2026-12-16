#!/usr/bin/env python3
"""Generate ``_pyramid_env_ceilings.py``: the p99.9 Walsh-angle ceiling of
every sp2 centre ENVIRONMENT, read off a corpus of clean crystal structures.

The environment signature (``centre|sorted heavy neighbours with bond
class|hN``) is ``find_pyramidalization._env_signature``; the Walsh angle is
``find_pyramidalization.analyze_pyramidalization``, so the generator and the
consumers (``find_graph_geometry``, ``full_verdict``) share one definition.
Per environment with at least MIN_N observations the ceiling is the p99.9 of
the Walsh angle (numpy percentile, method ``lower``: the largest observed value at or
below the 99.9 % rank), never below FLOOR_DEG (thermal / packing noise), rounded to
0.1 degree.  A build OR a crystal centre above its environment ceiling is a
defect (a build error or a disordered / mis-refined structure).

Two input forms:

* ``--corpus DIR``       scan the ``<id>.xyz`` files (first frame each);
* ``--from-jsonl FILE``  bake from the per-frame JSONL that
  ``find_pyramidalization.py <dir> --output FILE`` writes (``sp2_centers``
  with ``env_sig`` and ``walsh_angle_deg``).

Usage
-----
    pyramid_env_ceilings.py --corpus DIR --out-module _pyramid_env_ceilings.py
                            [--workers 8] [--min-n 100] [--source-label "COD ..."]
"""
from __future__ import annotations

import argparse
import json
import sys
from collections import defaultdict
from concurrent.futures import ProcessPoolExecutor

import numpy as np

from delfin.weddell.tools.calibration import _common

MIN_N = 100
FLOOR_DEG = 8.0
GENERATOR = "delfin/weddell/tools/calibration/pyramid_env_ceilings.py"


def _walsh_of_files(files):
    """{env_sig: [walsh, ...]} over the first frame of every file."""
    from delfin.weddell.detectors import find_pyramidalization as PYR
    from delfin.weddell.detectors.find_triangle_h import parse_multiframe_xyz
    acc = defaultdict(list)
    n = 0
    for f in files:
        atoms = None
        try:
            for _h, a in parse_multiframe_xyz(f):
                atoms = a
                break
            if not atoms:
                continue
            rp = PYR.analyze_pyramidalization(atoms)
        except Exception:  # noqa: BLE001
            continue
        n += 1
        for sp in rp.get("sp2_centers", []):
            env = sp.get("env_sig")
            w = sp.get("walsh_angle_deg")
            if env and w is not None:
                acc[env].append(float(w))
    return n, {k: v for k, v in acc.items()}


def walsh_from_corpus(corpus, workers=1, ids=None):
    from pathlib import Path
    files = [Path(corpus) / (i + ".xyz") for i in (ids or _common.corpus_ids(corpus))]
    files = [f for f in files if f.is_file()]
    parts = _common.chunks(files, max(1, workers * 4))
    acc = defaultdict(list)
    n_s = 0
    print(f"[pyr] scanning {len(files)} structures, {workers} workers", flush=True)
    if workers > 1:
        with ProcessPoolExecutor(max_workers=workers) as ex:
            results = ex.map(_walsh_of_files, parts)
            for n, part in results:
                n_s += n
                for k, v in part.items():
                    acc[k].extend(v)
    else:
        for p in parts:
            n, part = _walsh_of_files(p)
            n_s += n
            for k, v in part.items():
                acc[k].extend(v)
    return n_s, acc


def walsh_from_jsonl(path):
    acc = defaultdict(list)
    n_s = 0
    with open(path, encoding="utf-8", errors="replace") as fh:
        for ln in fh:
            try:
                d = json.loads(ln)
            except ValueError:
                continue
            n_s += 1
            for sp in d.get("sp2_centers", []):
                env = sp.get("env_sig")
                w = sp.get("walsh_angle_deg")
                if env and w is not None:
                    acc[env].append(float(w))
    return n_s, acc


def _p999(vals, method="lower"):
    v = np.asarray(vals, float)
    if method == "rank":                       # sorted[int(0.999 * n)] (nearest rank from below)
        s = np.sort(v)
        return float(s[min(len(s) - 1, int(0.999 * len(s)))])
    return float(np.percentile(v, 99.9, method=method))


def ceilings(acc, min_n=MIN_N, floor=FLOOR_DEG, method="lower"):
    """{env: ceiling} -- p99.9 per environment with n >= min_n (``method`` = a numpy
    percentile method, or ``rank``), floored and rounded to 0.1 deg."""
    out = {}
    for env, vals in acc.items():
        if len(vals) < min_n:
            continue
        out[env] = round(max(_p999(vals, method), floor), 1)
    return out


def dump_walsh(acc, path):
    with open(path, "w", encoding="utf-8") as fh:
        json.dump({k: sorted(v) for k, v in acc.items()}, fh)


def load_walsh(path):
    with open(path, encoding="utf-8") as fh:
        return {k: list(v) for k, v in json.load(fh).items()}


def emit_module(ceil, n_structures, min_n, floor, source_label, generator_args):
    L = list(_common.source_lines(source_label, GENERATOR, generator_args))
    L += [
        f"# AUTO-GENERATED from {n_structures} clean crystal structures: p99.9 Walsh-angle ceiling (deg)",
        "# per TOPOLOGICAL ENVIRONMENT signature (centre|sorted heavy-neighbour+bondclass|hN).  A build OR a",
        "# crystal sp2 centre whose Walsh exceeds its environment ceiling is a DEFECT (build-error OR a",
        f"# disordered/mis-refined XRD -- the eye fires on BOTH).  Floor {floor:g} deg (ignore thermal/packing).",
        "PYRAMID_ENV_CEILING = {",
    ]
    for k in sorted(ceil):
        L.append(f'    "{k}": {ceil[k]},')
    L.append("}")
    L.append(f"# {len(ceil)} environments with N>={min_n}")
    L.append("")
    return "\n".join(L)


def run(out_module, corpus=None, from_jsonl=None, workers=1, min_n=MIN_N, floor=FLOOR_DEG,
        source_label="unknown corpus", ids=None, method="lower", dump=None, from_walsh=None):
    if from_walsh:
        acc = load_walsh(from_walsh)
        n_s = int(acc.pop("__n_structures__", [0])[0]) if "__n_structures__" in acc else 0
        args = f"--from-walsh --min-n {min_n} --floor {floor:g} --pct-method {method} (structures: {n_s})"
    elif from_jsonl:
        n_s, acc = walsh_from_jsonl(from_jsonl)
        args = f"--from-jsonl --min-n {min_n} --floor {floor:g} --pct-method {method} (structures: {n_s})"
    elif corpus:
        n_s, acc = walsh_from_corpus(corpus, workers, ids)
        args = f"--min-n {min_n} --floor {floor:g} --pct-method {method} (structures: {n_s})"
    else:
        raise SystemExit("need --corpus, --from-jsonl or --from-walsh")
    if dump:
        acc["__n_structures__"] = [n_s]
        dump_walsh(acc, dump)
        del acc["__n_structures__"]
    ceil = ceilings(acc, min_n, floor, method)
    with open(out_module, "w", encoding="utf-8") as fh:
        fh.write(emit_module(ceil, n_s, min_n, floor, source_label, args))
    print(f"[pyr] {len(ceil)} environments (n>={min_n}) from {n_s} structures -> {out_module}", flush=True)
    return ceil


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--corpus", default=None)
    ap.add_argument("--from-jsonl", default=None)
    ap.add_argument("--ids", default=None, help="optional id list restricting the corpus")
    ap.add_argument("--out-module", required=True)
    ap.add_argument("--workers", type=int, default=1)
    ap.add_argument("--min-n", type=int, default=MIN_N)
    ap.add_argument("--floor", type=float, default=FLOOR_DEG)
    ap.add_argument("--source-label", default="unknown corpus")
    ap.add_argument("--pct-method", default="lower", help="numpy percentile method (default lower, the method of the shipped tables), or rank")
    ap.add_argument("--dump-walsh", default=None, help="write the per-environment Walsh angles (JSON) for re-baking")
    ap.add_argument("--from-walsh", default=None, help="re-bake from a --dump-walsh file")
    a = ap.parse_args(argv)
    ids = _common.read_ids(a.ids) if a.ids else None
    run(a.out_module, a.corpus, a.from_jsonl, a.workers, a.min_n, a.floor, a.source_label, ids,
        a.pct_method, a.dump_walsh, a.from_walsh)
    return 0


if __name__ == "__main__":
    sys.exit(main())
