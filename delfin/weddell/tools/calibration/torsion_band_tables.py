#!/usr/bin/env python3
"""Generator of the three torsion band tables read by ``detectors/torsion_band.py``.

The tables ``_torsion_l1.tsv``, ``_torsion_bands.tsv`` and ``_torsion_sigbands.tsv`` were first made by
a shell pipeline over a dump of crystal torsions that is not part of the instrument.  This script
rebuilds all three from a folder of crystal structures (one ``<id>.xyz`` per structure, first frame
read), with the measurement of ``torsion_band.py`` itself, so a corpus of open structures (COD, CC0)
gives tables that may be shipped, and a crystal-database licensee rebuilds the licensed tables locally
from the same code.  Nothing licensed is read or written unless the user points the script at it.

Two passes over the corpus:

1. ``_torsion_l1.tsv`` -- per element pair of the heavy non-metal graph (``torsion_band._Graph.ho``,
   adjacency 1.30 x covalent sum) the p90 of the bond length, on a 0.005 A grid; pairs with
   n >= ``--l1-min-n`` (200).  Columns: pair, L1, n; rows by n descending.  This is the pure-single
   reference length L1 the shortening s = (L1 - L) / L1 x 100 is measured against.
2. With that L1 installed in ``torsion_band``, every bond of ``torsion_band.scan_bonds`` contributes its
   torsion deviation ``dev`` (median over substituent pairs of acos|cos dihedral|, 0..90 deg) to
   - the coarse bin ``pair|ring|s_bin|classes`` -> ``_torsion_bands.tsv`` (bins with n >= ``--min-n``);
   - when the bond carries a local signature (``torsion_band._signature``): the rows
     ``sig|s_bin`` (s_bin clamped to 0..16) and ``sig|ALL`` -> ``_torsion_sigbands.tsv``.
   Quantiles p0.1, p1, p10, p50, p90, p99, p99.9 are read off a histogram of dev rounded to the nearest
   0.25 deg (lower nearest
   rank: the first grid value whose cumulative count reaches q x n) and printed with one decimal.

Differences to the first-generation tables, by construction: the signature table now measures p0.1
(the old one copied p1 into it), and row order within a table may differ (readers key by the first
column).  ``--compare DIR`` prints, per shared key, the largest quantile difference against existing
tables in DIR, so a rebuild can be checked against the tables in use.

Usage
-----
    python -m delfin.weddell.tools.calibration.torsion_band_tables --corpus DIR --out DIR --source-label "COD <date> (...)"
                                  [--ids FILE] [--workers 16] [--min-n 200] [--l1-min-n 200]
                                  [--compare DIR]
"""
from __future__ import annotations

import argparse
import math
import os
import sys
from collections import defaultdict
from multiprocessing import Pool
from typing import Dict, List, Optional, Tuple

import numpy as np

from delfin.weddell.detectors import torsion_band as TB

_L_GRID = 0.005           # A, bond-length histogram grid of the L1 pass
_DEV_GRID = 0.25          # deg, torsion-deviation histogram grid
_N_DEV = int(round(90.0 / _DEV_GRID)) + 1
_QS = (0.001, 0.01, 0.10, 0.50, 0.90, 0.99, 0.999)
_QNAMES = ("p0.1", "p1", "p10", "p50", "p90", "p99", "p99.9")


def _tbt_frame0(path: str) -> Tuple[Optional[List[str]], Optional[np.ndarray]]:
    try:
        with open(path) as fh:
            n = int(fh.readline().split()[0])
            fh.readline()
            syms, P = [], []
            for _ in range(n):
                f = fh.readline().split()
                syms.append(f[0])
                P.append([float(f[1]), float(f[2]), float(f[3])])
        return syms, np.asarray(P, float)
    except Exception:
        return None, None


def _tbt_corpus(corpus: str, ids: Optional[str]) -> List[str]:
    files = sorted(f for f in os.listdir(corpus) if f.endswith(".xyz"))
    if ids:
        want = {ln.strip() for ln in open(ids) if ln.strip()}
        files = [f for f in files if f[:-4] in want]
    return [os.path.join(corpus, f) for f in files]


def _tbt_quantile(h: Dict[int, int], n: int, q: float) -> int:
    need = q * n
    c = 0
    for b in sorted(h):
        c += h[b]
        if c >= need:
            return b
    return max(h)


# ------------------------------------------------------------------------------------------ pass 1
def _tbt_l1_work(path: str) -> Dict[str, Dict[int, int]]:
    syms, P = _tbt_frame0(path)
    if syms is None or len(syms) < 2:
        return {}
    out: Dict[str, Dict[int, int]] = defaultdict(lambda: defaultdict(int))
    g = TB._Graph(list(syms), P)
    for i in range(len(syms)):
        for j in g.ho[i]:
            if j <= i:
                continue
            k = TB._pair_key(syms[i], syms[j])
            out[k][int(math.floor(float(g.D[i, j]) / _L_GRID + 1e-9))] += 1
    return {k: dict(v) for k, v in out.items()}


def build_l1(files: List[str], workers: int, min_n: int) -> List[Tuple[str, float, int]]:
    acc: Dict[str, Dict[int, int]] = defaultdict(lambda: defaultdict(int))
    with Pool(workers, maxtasksperchild=500) as pool:
        for res in pool.imap_unordered(_tbt_l1_work, files, chunksize=32):
            for k, h in res.items():
                a = acc[k]
                for b, c in h.items():
                    a[b] += c
    rows = []
    for k, h in acc.items():
        n = sum(h.values())
        if n >= min_n:
            rows.append((k, _tbt_quantile(h, n, 0.90) * _L_GRID, n))
    rows.sort(key=lambda r: (-r[2], r[0]))
    return rows


# ------------------------------------------------------------------------------------------ pass 2
_DEV_MODE = os.environ.get("TORSION_TABLES_DEV_BINNING", "round")   # round (default) | floor | ceil
# The first-generation tables used the NEAREST 0.25 deg grid value: on a 1/15 sample of their own corpus
# "round" reproduces every quantile of the 18 bins with n >= 5000 at median difference 0.0 (floor: p10
# -0.2; ceil: p50/p90 +0.2); the rest is sampling noise of the sample.


def _tbt_dev_bin(dev: float) -> int:
    x = dev / _DEV_GRID
    if _DEV_MODE == "round":
        return int(math.floor(x + 0.5))
    if _DEV_MODE == "ceil":
        return int(math.ceil(x - 1e-9))
    return int(math.floor(x + 1e-9))


def _tbt_tor_work(path: str):
    syms, P = _tbt_frame0(path)
    if syms is None or len(syms) < 4:
        return {}, {}
    bins: Dict[str, Dict[int, int]] = defaultdict(lambda: defaultdict(int))
    sigs: Dict[str, Dict[int, int]] = defaultdict(lambda: defaultdict(int))
    try:
        recs = TB.scan_bonds(list(syms), P)
    except Exception:
        return {}, {}
    for r in recs:
        b = min(_N_DEV - 1, _tbt_dev_bin(r["dev"]))
        bins[r["key"]][b] += 1
        if r["sig"]:
            sigs[f'{r["sig"]}|{max(0, min(16, r["s_bin"]))}'][b] += 1
            sigs[f'{r["sig"]}|ALL'][b] += 1
    return ({k: dict(v) for k, v in bins.items()}, {k: dict(v) for k, v in sigs.items()})


def _tbt_install_l1(l1: Dict[str, float]) -> None:
    TB._L1.clear()
    TB._L1.update(l1)


def build_bands(files: List[str], workers: int, l1: Dict[str, float]):
    acc_b: Dict[str, Dict[int, int]] = defaultdict(lambda: defaultdict(int))
    acc_s: Dict[str, Dict[int, int]] = defaultdict(lambda: defaultdict(int))
    _tbt_install_l1(l1)
    with Pool(workers, initializer=_tbt_install_l1, initargs=(l1,), maxtasksperchild=500) as pool:
        for bres, sres in pool.imap_unordered(_tbt_tor_work, files, chunksize=16):
            for acc, res in ((acc_b, bres), (acc_s, sres)):
                for k, h in res.items():
                    a = acc[k]
                    for b, c in h.items():
                        a[b] += c
    return acc_b, acc_s


def _tbt_row(h: Dict[int, int]) -> Tuple[int, List[str]]:
    n = sum(h.values())
    return n, ["%.1f" % (_tbt_quantile(h, n, q) * _DEV_GRID) for q in _QS]


# ------------------------------------------------------------------------------------------ output
def write_tables(out: str, label: str, gen_args: str, l1_rows, acc_b, acc_s, min_n: int,
                 n_struct: int) -> None:
    os.makedirs(out, exist_ok=True)
    mark = [f"# source: {label}", f"# generator: delfin/weddell/tools/calibration/torsion_band_tables.py {gen_args}".rstrip()]
    with open(os.path.join(out, "_torsion_l1.tsv"), "w") as fh:
        # torsion_band._load_l1 keeps only lines with a float in the second field: markers are skipped
        for ln in mark:
            fh.write(ln + "\n")
        for k, v, n in l1_rows:
            fh.write(f"{k}\t{v:.3f}\t{n}\n")
    n_tor = sum(sum(h.values()) for h in acc_b.values())
    rows = sorted(((k,) + _tbt_row(h) for k, h in acc_b.items()), key=lambda r: (-r[1], r[0]))
    kept = [r for r in rows if r[1] >= min_n]
    n_kept = sum(r[1] for r in kept)
    with open(os.path.join(out, "_torsion_bands.tsv"), "w") as fh:
        for ln in mark:
            fh.write(ln + "\n")
        fh.write(f"# crystal torsion NORMAL-BAND table -- {n_tor:,} torsions / {n_struct:,} structures.\n")
        fh.write("# bin = pair|ringclass(r=ring,m=metallacycle,a=acyclic)|shortening%(int,clamped -4..16)|endclasses\n")
        fh.write("# endclass per end: L=<=2 sigma partners, T=>=4, else 3-coordinate by pyramidality (360-sum of angles):\n")
        fh.write("#   P<=10deg (planar), I<=20deg, Y>20deg (pyramidal).  Pair sorted, classes sorted.\n")
        fh.write("# dev = median over substituent pairs X-A-B-Y of acos(|cos|) in [0,90] = |deviation from planar|.\n")
        fh.write(f"# Bins with n>={min_n} only ({len(kept)} bins = "
                 f"{100.0 * n_kept / max(1, n_tor):.1f}% of all measured torsions).\n")
        fh.write("bin\tn\t" + "\t".join(_QNAMES) + "\n")
        for k, n, q in kept:
            fh.write(f"{k}\t{n}\t" + "\t".join(q) + "\n")
    srows = sorted(((k,) + _tbt_row(h) for k, h in acc_s.items()), key=lambda r: r[0])
    n_sig = sum(r[1] for r in srows if r[0].endswith("|ALL"))
    with open(os.path.join(out, "_torsion_sigbands.tsv"), "w") as fh:
        for ln in mark:
            fh.write(ln + "\n")
        fh.write("# SIGNATURE-level crystal torsion bands -- the sharp layer above _torsion_bands.tsv.\n")
        fh.write("# The bin key is a LOCAL SIGNATURE (torsion_band._signature), not a chemical group name.\n")
        fh.write(f"# {n_sig:,} crystal torsions.  Columns as _torsion_bands.tsv (p0.1 measured).\n")
        fh.write("sig\tn\t" + "\t".join(_QNAMES) + "\n")
        for k, n, q in srows:
            if n >= min_n:
                fh.write(f"{k}\t{n}\t" + "\t".join(q) + "\n")


def _tbt_load(path: str) -> Dict[str, Tuple[int, List[float]]]:
    out = {}
    if not os.path.exists(path):
        return out
    for ln in open(path):
        if not ln.strip() or ln[0] == "#":
            continue
        f = ln.rstrip("\n").split("\t")
        if len(f) < 9 or f[0] in ("bin", "sig"):
            continue
        out[f[0]] = (int(f[1]), [float(x) for x in f[2:9]])
    return out


def _tbt_l1_map(path: str) -> Dict[str, float]:
    out = {}
    for ln in open(path):
        f = ln.rstrip("\n").split("\t")
        if ln[0] != "#" and len(f) >= 2:
            try:
                out[f[0]] = float(f[1])
            except ValueError:
                pass
    return out


def report_against(new_dir: str, old_dir: str) -> None:
    for name in ("_torsion_bands.tsv", "_torsion_sigbands.tsv"):
        a, b = _tbt_load(os.path.join(new_dir, name)), _tbt_load(os.path.join(old_dir, name))
        shared = sorted(set(a) & set(b))
        if not shared:
            print(f"{name}: no shared keys")
            continue
        d = []
        for k in shared:
            mx = max(abs(x - y) for x, y in zip(a[k][1][2:], b[k][1][2:]))   # p10 .. p99.9
            d.append((mx, k, a[k][0], b[k][0]))
        d.sort(reverse=True)
        md = sorted(x[0] for x in d)
        print(f"{name}: keys new {len(a)} old {len(b)} shared {len(shared)}; max |dq| over p10..p99.9: "
              f"median {md[len(md) // 2]:.2f}, p90 {md[int(0.9 * (len(md) - 1))]:.2f}, max {md[-1]:.2f}")
        for mx, k, na, nb in d[:5]:
            print(f"   {k:28s} dq {mx:5.1f}  n new {na} old {nb}")
    la = _tbt_l1_map(os.path.join(new_dir, "_torsion_l1.tsv"))
    lb = _tbt_l1_map(os.path.join(old_dir, "_torsion_l1.tsv"))
    sh = sorted(set(la) & set(lb))
    if sh:
        dl = sorted(abs(la[k] - lb[k]) for k in sh)
        print(f"_torsion_l1.tsv: shared pairs {len(sh)}; |dL1| median {dl[len(dl) // 2]:.3f} A, max {dl[-1]:.3f} A")


def run(corpus: str, out: str, workers: int = 8, min_n: int = 200, l1_min_n: int = 200,
        source_label: str = "", ids: Optional[List[str]] = None) -> List[str]:
    """Write the three torsion tables into ``out`` (used by rebuild_tables.py); returns their paths."""
    if ids is None:
        files = _tbt_corpus(corpus, None)
    else:
        files = [os.path.join(corpus, i + ".xyz") for i in ids if os.path.isfile(os.path.join(corpus, i + ".xyz"))]
    print(f"[torsion_bands] {len(files)} structures", flush=True)
    l1_rows = build_l1(files, workers, l1_min_n)
    acc_b, acc_s = build_bands(files, workers, {k: v for k, v, _n in l1_rows})
    args = f"--min-n {min_n} --l1-min-n {l1_min_n}" + (" --ids <file>" if ids is not None else "")
    write_tables(out, source_label, args, l1_rows, acc_b, acc_s, min_n, len(files))
    return [os.path.join(out, n) for n in ("_torsion_l1.tsv", "_torsion_bands.tsv", "_torsion_sigbands.tsv")]


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description="rebuild the torsion band tables from a crystal corpus")
    ap.add_argument("--corpus", required=True, help="folder of <id>.xyz crystal structures")
    ap.add_argument("--out", required=True, help="output folder (outside the repository for licensed data)")
    ap.add_argument("--source-label", required=True, help="provenance marker, e.g. 'COD 2026-05-21 (CC0)'")
    ap.add_argument("--ids", default=None, help="file with ids to restrict the corpus to")
    ap.add_argument("--workers", type=int, default=8)
    ap.add_argument("--min-n", type=int, default=200)
    ap.add_argument("--l1-min-n", type=int, default=200)
    ap.add_argument("--compare", default=None, help="folder with existing tables to compare against")
    a = ap.parse_args(argv)
    for t in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
        os.environ[t] = "1"
    files = _tbt_corpus(a.corpus, a.ids)
    print(f"{len(files)} structures", flush=True)
    l1_rows = build_l1(files, a.workers, a.l1_min_n)
    l1 = {k: v for k, v, _n in l1_rows}
    print(f"L1: {len(l1_rows)} pairs", flush=True)
    acc_b, acc_s = build_bands(files, a.workers, l1)
    args = f"--min-n {a.min_n} --l1-min-n {a.l1_min_n}" + (" --ids <file>" if a.ids else "")
    write_tables(a.out, a.source_label, args, l1_rows, acc_b, acc_s, a.min_n, len(files))
    print(f"written to {a.out}", flush=True)
    if a.compare:
        report_against(a.out, a.compare)
    return 0


if __name__ == "__main__":
    sys.exit(main())
