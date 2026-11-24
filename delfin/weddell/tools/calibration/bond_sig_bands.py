#!/usr/bin/env python3
"""Generate ``_bond_sig_bands.py``: the atom-signature bond-length band table
of ``find_env_realism`` (used with ``DELFIN_EYE_ENV_REALISM=1``).

Pipeline (the Python form of the offline awk pipeline that measured the first
table; the bond perception and the signature are ``find_env_realism._Graph``,
the aggregation ladder is ``find_env_realism.degrade``/``bkey``, so the
generator and the consumer share one definition):

1. every covalent bond of every structure becomes one record
   ``(sigA, sigB, metalflag, bond_in_ring, ring_size, length)`` with a
   two-sided, LENGTH-FREE atom signature (element, sigma partners, H count,
   geometric hybridisation class, ring size, pi neighbours, metal neighbours,
   donor set of a metal);
2. the record is keyed at 7 aggregation levels (0 = full signature ... 6 =
   bare element pair) and its length is histogrammed at 0.005 A per key;
3. per (level, key) with at least MIN_N observations the NORMAL band
   ``lo = p0.1, hi = p99.9`` is read off the histogram (bin centre
   ``(k + 0.5) * 0.005``; never the extreme);
4. the rows ``level \\t key \\t n \\t p0.1 \\t p99.9`` are gzip+base32 baked into
   a Python module whose ``bands()`` decodes them lazily.

Two passes over the corpus keep memory bounded: the first counts observations
per key, the second histograms only the keys that reach MIN_N.

Usage
-----
    bond_sig_bands.py --corpus DIR --out-module _bond_sig_bands.py
                      [--workers 8] [--min-n 200] [--source-label "COD ..."]
                      [--out-tsv bands.tsv]
"""
from __future__ import annotations

import argparse
import base64
import gzip
import os
import sys
from collections import Counter, defaultdict
from concurrent.futures import ProcessPoolExecutor

from delfin.weddell.detectors import find_env_realism as ER
from delfin.weddell.tools.calibration import _common

MIN_N = 200
HIST_W = 0.005
LEVELS = 7
GENERATOR = "delfin/weddell/tools/calibration/bond_sig_bands.py"


def _bond_records_of(path):
    s, P = ER._read_xyz(path)
    if len(s) < 2:
        return []
    return ER._Graph(s, P).bond_records()


def _keys_of(rec):
    sa, sb, mf, bring, brsize = rec[0], rec[1], rec[2], rec[3], rec[4]
    return [(lvl, ER.bkey(sa, sb, mf, bring, brsize, lvl)) for lvl in range(LEVELS)]


def _count_pass(files):
    """(n_structures, n_bonds, Counter{(level, key): n})."""
    c = Counter()
    n_s = n_b = 0
    for f in files:
        try:
            recs = _bond_records_of(f)
        except Exception:  # noqa: BLE001
            continue
        if not recs:
            continue
        n_s += 1
        n_b += len(recs)
        for r in recs:
            c.update(_keys_of(r))
    return n_s, n_b, c


def _hist_pass(args):
    """{(level, key): {bin: count}} restricted to ``keep``."""
    files, keep = args
    h = defaultdict(Counter)
    for f in files:
        try:
            recs = _bond_records_of(f)
        except Exception:  # noqa: BLE001
            continue
        for r in recs:
            b = int(float(r[5]) / HIST_W)
            for lk in _keys_of(r):
                if lk in keep:
                    h[lk][b] += 1
    return {k: dict(v) for k, v in h.items()}


def _pct_from_hist(hist, q):
    """First bin whose cumulative count reaches ``q * N`` -> bin centre."""
    n = sum(hist.values())
    cum = 0
    last = None
    for b in sorted(hist):
        last = b
        cum += hist[b]
        if cum >= q * n:
            return (b + 0.5) * HIST_W
    return (last + 0.5) * HIST_W


def measure_bands(corpus, workers=1, min_n=MIN_N, ids=None):
    """Return (rows, n_structures, n_bonds) with rows = [(level, key, n, p0.1, p99.9)]."""
    files = [os.path.join(corpus, i + ".xyz") for i in (ids or _common.corpus_ids(corpus))]
    files = [f for f in files if os.path.isfile(f)]
    parts = _common.chunks(files, max(1, workers * 4))
    print(f"[bands] pass 1 (count) over {len(files)} structures, {workers} workers", flush=True)
    total = Counter()
    n_s = n_b = 0
    if workers > 1:
        with ProcessPoolExecutor(max_workers=workers) as ex:
            for ks, kb, c in ex.map(_count_pass, parts):
                n_s += ks
                n_b += kb
                total.update(c)
    else:
        for p in parts:
            ks, kb, c = _count_pass(p)
            n_s += ks
            n_b += kb
            total.update(c)
    keep = {k for k, n in total.items() if n >= min_n}
    print(f"[bands] {n_s} structures, {n_b} bonds, {len(total)} (level,key) bins, "
          f"{len(keep)} with n>={min_n}", flush=True)
    del total
    print("[bands] pass 2 (histogram)", flush=True)
    hist = defaultdict(Counter)
    jobs = [(p, keep) for p in parts]
    if workers > 1:
        with ProcessPoolExecutor(max_workers=workers) as ex:
            for part in ex.map(_hist_pass, jobs):
                for k, h in part.items():
                    hist[k].update(h)
    else:
        for j in jobs:
            for k, h in _hist_pass(j).items():
                hist[k].update(h)
    rows = []
    for (lvl, key), h in hist.items():
        n = sum(h.values())
        if n < min_n:
            continue
        rows.append((lvl, key, n, _pct_from_hist(h, 0.001), _pct_from_hist(h, 0.999)))
    rows.sort(key=lambda r: (r[0], r[1]))
    return rows, n_s, n_b


def _tsv_text(rows):
    return "".join(f"{r[0]}\t{r[1]}\t{r[2]}\t{r[3]:.4f}\t{r[4]:.4f}\n" for r in rows)


def emit_module(rows, n_structures, n_bonds, min_n, source_label, generator_args):
    """The ``_bond_sig_bands.py`` text: header, constants, ``bands()`` and the blob."""
    # base32, not base64: upper case and digits only, so no line of the blob is a mixed-case run
    # that scripts/secret_guard.py would read as a credential.
    blob = base64.b32encode(gzip.compress(_tsv_text(rows).encode(), mtime=0)).decode()
    chunks = [blob[i:i + 100] for i in range(0, len(blob), 100)]
    L = ["#!/usr/bin/env python3"]
    L += _common.source_lines(source_label, GENERATOR, generator_args)
    L += [
        '"""_bond_sig_bands.py -- AUTO-GENERATED baked band table for find_env_realism.py.',
        "",
        "The crystal corpus is used OFFLINE ONLY, to measure percentiles; what ships is a table",
        "of numbers, no crystal structures.",
        "",
        f"Source measurement: {n_structures} crystal structures, {n_bonds} bonds.",
        "  Per two-sided, LENGTH-FREE atom-signature bin (see find_env_realism.py for the signature),",
        "  at 7 aggregation levels (0 = full ... 6 = bare element pair), the NORMAL band",
        "      lo = p0.1 , hi = p99.9      (never the maximum; bidirectional)",
        f"  Only bins with n >= {min_n} observations are kept -> {len(rows)} bins.",
        f"  Length histogram bin width {HIST_W} A, bin centre (k+0.5)*{HIST_W}.",
        "",
        "Row format after decoding:  level <TAB> key <TAB> n <TAB> p0.1 <TAB> p99.9",
        "",
        "CAVEAT baked into the consumer: in bins with few hundred observations p0.1/p99.9 sit near",
        "the sample edges and out-of-band is OVERestimated; find_env_realism.py therefore reports a",
        "*_strong count over n >= 1000 bins only.",
        '"""',
        "import base64",
        "import gzip",
        "",
        f"N_STRUCTURES = {n_structures}",
        f"N_BONDS = {n_bonds}",
        f"MIN_N = {min_n}",
        f"HIST_W = {HIST_W}",
        f"LEVELS = {LEVELS}",
        "",
        "_CACHE = None",
        "",
        "",
        "def bands():",
        '    """{(level, key): (n, p0.1, p99.9)} -- decoded lazily, once."""',
        "    global _CACHE",
        "    if _CACHE is None:",
        "        d = {}",
        "        for line in gzip.decompress(base64.b32decode(_BLOB)).decode().splitlines():",
        '            f = line.split("\\t")',
        "            if len(f) != 5:",
        "                continue",
        "            d[(int(f[0]), f[1])] = (int(f[2]), float(f[3]), float(f[4]))",
        "        _CACHE = d",
        "    return _CACHE",
        "",
        "",
        "_BLOB = (",
    ]
    L += [f'    "{c}"' for c in chunks]
    L += [")", ""]
    return "\n".join(L)


def run(corpus, out_module, workers=1, min_n=MIN_N, source_label="unknown corpus",
        out_tsv=None, ids=None):
    rows, n_s, n_b = measure_bands(corpus, workers, min_n, ids)
    args = f"--min-n {min_n} (structures: {n_s}, bonds: {n_b})"
    if out_tsv:
        with open(out_tsv, "w", encoding="utf-8") as fh:
            for ln in _common.source_lines(source_label, GENERATOR, args):
                fh.write(ln + "\n")
            fh.write("# level\tkey\tn\tp0.1\tp99.9\n")
            fh.write(_tsv_text(rows))
    with open(out_module, "w", encoding="utf-8") as fh:
        fh.write(emit_module(rows, n_s, n_b, min_n, source_label, args))
    print(f"[bands] {len(rows)} bins -> {out_module}", flush=True)
    return rows


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--corpus", required=True, help="folder of single-structure <id>.xyz files")
    ap.add_argument("--out-module", required=True, help="path of the _bond_sig_bands.py to write")
    ap.add_argument("--out-tsv", default=None, help="optional plain TSV of the same rows")
    ap.add_argument("--ids", default=None, help="optional id list restricting the corpus")
    ap.add_argument("--workers", type=int, default=1)
    ap.add_argument("--min-n", type=int, default=MIN_N)
    ap.add_argument("--source-label", default="unknown corpus")
    a = ap.parse_args(argv)
    ids = _common.read_ids(a.ids) if a.ids else None
    run(a.corpus, a.out_module, a.workers, a.min_n, a.source_label, a.out_tsv, ids)
    return 0


if __name__ == "__main__":
    sys.exit(main())
