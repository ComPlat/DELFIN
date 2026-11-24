#!/usr/bin/env python3
"""cshm_bands.py -- the CShM band of every coordination shape, measured on a crystal corpus.

Real crystals are never perfectly symmetric (Jahn-Teller distortion, packing, strain) and never
wildly distorted, so a coordination shape occupies a BAND of continuous-shape-measure values.
For every (CN, best-fit shape) of the first frame of each structure this writes n, p1, p5, p50,
p95 and p99 of the CShM distribution; ``metric_coord_shape`` flags a metal whose CShM exceeds the
p99 of its shape (``_cshm_bands.json``, the ``core_coord`` finding of the realism core).

The shipped table was measured on the COD metal-complex set (15 000 structures drawn with seed 0
from the cleaned COD list) with the development version of this generator on 2026-05-21; a rebuild
with today's ``metric_coord_shape`` reproduces it closely, not necessarily byte for byte.

Usage:
    python -m delfin.weddell.tools.calibration.cshm_bands --corpus DIR --ids LIST \
        --out _cshm_bands.json --source "COD 2026-05-21 (...)" [--n 15000]
"""
from __future__ import annotations

import argparse
import json
import os
import random
from collections import defaultdict

import numpy as np

from delfin.weddell.detectors import metric_coord_shape as MCS
from delfin.weddell.tools.calibration import _common

GENERATOR = "delfin/weddell/tools/calibration/cshm_bands.py"


def _first_frame(path):
    lines = open(path, encoding="utf-8", errors="replace").read().splitlines()
    n = int(lines[0])
    syms, pos = [], []
    for ln in lines[2:2 + n]:
        p = ln.split()
        if len(p) >= 4:
            syms.append(p[0])
            pos.append([float(p[1]), float(p[2]), float(p[3])])
    return syms, np.array(pos, float)


def cshm_band_table(corpus, ids, n_max=15000, seed=0):
    """{"CN<n>:<shape>": {n, p1, p5, p50, p95, p99}} over the first frame of up to n_max structures."""
    ids = list(ids)
    random.Random(seed).shuffle(ids)
    vals = defaultdict(list)
    for cid in ids[:n_max]:
        try:
            syms, pos = _first_frame(os.path.join(corpus, cid + ".xyz"))
        except Exception:
            continue
        if len(syms) < 5:
            continue
        try:
            for rec in MCS.coord_shape(syms, pos):
                if "cshm" in rec:
                    vals[(rec["CN"], rec["shape"])].append(rec["cshm"])
        except Exception:
            continue
    out = {}
    for (cn, shape), a in sorted(vals.items()):
        arr = np.array(a, float)
        if len(arr) < 30:
            continue
        out[f"CN{cn}:{shape}"] = {"n": int(len(arr)),
                                  **{f"p{q}": round(float(np.percentile(arr, q)), 3) for q in (1, 5, 50, 95, 99)}}
    return out


def run(corpus, out, ids, n_max, source_label):
    """Measure the table and write it with its provenance keys (used by rebuild_tables)."""
    table = cshm_band_table(corpus, ids, n_max)
    with open(out, "w", encoding="utf-8") as fh:
        json.dump(table, fh, indent=2)
    _common.stamp_json(out, source_label, GENERATOR, f"--n {n_max} (seed 0)")
    return table


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--corpus", required=True, help="folder of <id>.xyz crystal structures")
    ap.add_argument("--ids", required=True, help="file with one id per line (the metal-complex set)")
    ap.add_argument("--out", required=True)
    ap.add_argument("--source", required=True, help="provenance label written into the table")
    ap.add_argument("--n", type=int, default=15000)
    a = ap.parse_args(argv)
    table = run(a.corpus, a.out, _common.read_ids(a.ids), a.n, a.source)
    print(f"wrote {a.out}: {len(table)} shapes")


if __name__ == "__main__":
    main()
