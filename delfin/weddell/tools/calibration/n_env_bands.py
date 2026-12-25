#!/usr/bin/env python3
"""Generate the pyramidality ceiling of a three-coordinate nitrogen per chemical environment class
(``delfin/weddell/detectors/_n_env_band_table.py``, read through the crystal-tables register as
``n_environment.N_ENV_CEILING``; switch ``WEDDELL2_SP2N``).

Every three-coordinate N of every structure (first frame of each ``<id>.xyz``) gets its class key
from ``n_environment.classify_n`` (the bond graph: conjugation partners, terminal chalcogens, rings
of trigonal atoms, a bound metal, an N-H) and its Walsh angle from ``n_environment.walsh_and_sum``;
the generator and the judge share one definition.  A key covers its own nitrogens and those of its
children (``n_environment.parents``: ``x.MH`` counts for ``x.M``, ``x`` and ``@family``).

The judge calls a structure broken when ANY of its nitrogens of a key lies beyond the key's ceiling,
so the ceiling is set per crystal, not per nitrogen: the sample of a key is, for every structure
that carries the key, the LARGEST Walsh angle among its nitrogens of that key.  A per-nitrogen
quantile would be breached by real crystals that carry many nitrogens of one class (multiple testing).

The ceiling is the upper confidence bound (default 95 %) of the p99.9 of that per-crystal sample:
the smallest order statistic x(k) of the sorted sample with P(Binomial(n, 0.999) <= k - 1) >= 0.95,
so at most one real crystal in a thousand carries a nitrogen of the key beyond it, with at least
that confidence.  A crystal corpus carries a few disordered or mis-refined entries in its extreme
tail, so the bound must not rest on them: it must be at most the third-largest value of the key
(``--top 3``: at least two crystals above it).  Both conditions together need about 6300 crystals
carrying the key; a smaller key is left out and the reader falls back to its parent -- unless the
key's own crystals refute the parent's ceiling (significantly more of them above it than one in a
thousand: binomial tail below 5 %, Bonferroni over every key that can be tested, chained raises
included); a refuted key gets an upper bound of its own (the confidence order statistic without the
top-3 rule, or its largest value when even that misses the confidence; never below the parent). The
rule only raises: it never sets a key below the parent it reads.
A tail of one or two crystals refutes nothing.  Rounded to
0.1 degree.

Two outputs:

* ``--out-module`` -- the Python table DELFIN ships (COD);
* ``--out-tsv``    -- the same table as ``key<TAB>ceiling`` rows, the override file of the
  crystal-tables register (``<crystal-tables folder>/embedded/n_environment.N_ENV_CEILING.tsv``),
  so a CSD licensee runs this script on a CSD export and installs the result without touching code
  (every key of the shipped default is written; one without a bound is ``nan`` and reads its parent).

``--dump`` writes every structure's nitrogens (class, Walsh angle, angle sum; JSON, no ids) for
reporting and re-baking (``--from-dump``).  ``--exclude-suffix 0`` leaves out every id ending in 0
(the COD lockbox).

Usage
-----
    n_env_bands.py --corpus DIR --out-module _n_env_band_table.py [--out-tsv FILE]
                   [--workers 8] [--exclude-suffix 0] [--confidence 0.95] [--top 3] [--source-label "COD ..."]
"""
from __future__ import annotations

import argparse
import json
import math
from collections import defaultdict
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np

from delfin.weddell.tools.calibration import _common

QUANTILE = 0.999
CONFIDENCE = 0.95
TOP = 3
GENERATOR = "delfin/weddell/tools/calibration/n_env_bands.py"


def _records_of_files(files):
    """[[[class key, walsh, angle_sum], ...] per structure] over the first frame of every file."""
    from delfin.weddell.detectors import n_environment as NE
    from delfin.weddell.detectors.find_triangle_h import parse_multiframe_xyz
    out = []
    for f in files:
        try:
            atoms = None
            for _h, a in parse_multiframe_xyz(Path(f)):
                atoms = a
                break
            if not atoms:
                continue
            syms = [a[0] for a in atoms]
            P = [(a[1], a[2], a[3]) for a in atoms]
            recs = NE.n_environment_records(syms, P)
        except Exception:  # noqa: BLE001
            continue
        out.append([[r["class"], round(r["walsh_deg"], 3), round(r["angle_sum_deg"], 3)] for r in recs])
    return out


def records_from_corpus(corpus, workers=1, ids=None):
    files = [Path(corpus) / (i + ".xyz") for i in (ids or _common.corpus_ids(corpus))]
    files = [f for f in files if f.is_file()]
    parts = _common.chunks(files, max(1, workers * 8))
    print(f"[n_env] scanning {len(files)} structures, {workers} workers", flush=True)
    if workers > 1:
        with ProcessPoolExecutor(max_workers=workers) as ex:
            results = list(ex.map(_records_of_files, parts))
    else:
        results = [_records_of_files(p) for p in parts]
    return [s for part in results for s in part]


def n_env_per_crystal(structures):
    """({key: [[largest walsh, its angle sum], ...] one row per structure carrying the key},
    {key: number of nitrogens}); a key covers its children (``n_environment.parents``)."""
    from delfin.weddell.detectors.n_environment import parents
    rows, n_n = defaultdict(list), defaultdict(int)
    for recs in structures:
        top = {}
        for cls, w, s in recs:
            for k in parents(cls):
                n_n[k] += 1
                if k not in top or w > top[k][0]:
                    top[k] = [w, s]
        for k, v in top.items():
            rows[k].append(v)
    return dict(rows), dict(n_n)


def ucb_rank(n, quantile=QUANTILE, confidence=CONFIDENCE, top=TOP):
    """The 1-based rank k of the order statistic that bounds the ``quantile`` of a sample of n from
    above with ``confidence``: the smallest k with P(Binomial(n, quantile) <= k - 1) >= confidence;
    None when even the ``top``-th largest value does not reach the confidence.  Counted from the top:
    the number of values above the quantile is Binomial(n, 1 - quantile), so k = n - j + 1 for the
    largest j with P(above >= j) >= confidence."""
    q = 1.0 - quantile
    if n <= 0 or 1.0 - (1.0 - q) ** n < confidence:
        return None
    log_q, log_p = math.log(q), math.log1p(-q)
    cdf, j = 0.0, 0
    while True:
        # P(above = j) = C(n, j) q^j (1-q)^(n-j)
        pmf = math.exp(math.lgamma(n + 1) - math.lgamma(j + 1) - math.lgamma(n - j + 1)
                       + j * log_q + (n - j) * log_p)
        if 1.0 - (cdf + pmf) < confidence:      # P(above >= j + 1) would fall below: stop at j
            break
        cdf += pmf
        j += 1
    return n - j + 1 if j >= max(1, top) else None


def n_env_ceiling_rows(structures, quantile=QUANTILE, confidence=CONFIDENCE, top=TOP):
    """({key: ceiling} for every key whose per-crystal sample carries the bound, {key: stats})."""
    rows, n_n = n_env_per_crystal(structures)
    out, stats = {}, {}
    for key, vals in sorted(rows.items()):
        w = np.sort(np.asarray([v[0] for v in vals], float))
        s = np.asarray([v[1] for v in vals], float)
        k = ucb_rank(len(w), quantile, confidence, top)
        stats[key] = {"n": int(len(w)), "n_n": int(n_n.get(key, 0)), "p50": float(np.median(w)),
                      "p999": float(np.percentile(w, 100.0 * quantile, method="lower")),
                      "sum_p50": float(np.median(s))}
        if k is not None:
            out[key] = round(float(w[k - 1]), 1)
    # A key too small for its own bound reads its parent -- unless its own crystals refute the parent's
    # ceiling: significantly more of them above it than one in a thousand (binomial tail below 5 %,
    # Bonferroni over every key that can be tested).  The rule only ever RAISES a key above the
    # parent it reads; it never sets a key below its parent.  A refuted key gets an upper bound of
    # its own: the confidence order statistic of its p99.9 without the top-3 rule (top=1), or its
    # largest value when even that does not reach the confidence, and never less than the parent.
    # Parents are tested first, so a raised key is the parent its children are tested against.  A
    # tail of one or two crystals refutes nothing.
    from delfin.weddell.detectors.n_environment import parents
    order = sorted(stats, key=lambda x: (not x.startswith("@"), x.count("."), x.endswith("MH"), x))
    testable = n_env_testable_keys(order, out)
    alpha = 0.05 / max(1, len(testable))
    for key in order:
        if key in out:
            continue
        chain = [out[p] for p in parents(key)[1:] if p in out]
        if not chain:
            continue
        w = np.sort(np.asarray([v[0] for v in rows[key]], float))
        above = int(np.sum(w > chain[0]))
        stats[key]["above_parent"] = above
        if binom_tail(len(w), above, 1.0 - quantile) < alpha:
            k = ucb_rank(len(w), quantile, confidence, top=1)
            own = float(w[k - 1]) if k is not None else float(w[-1])
            out[key] = round(max(own, chain[0]), 1)
            stats[key]["raised"] = True
    return out, stats


def n_env_testable_keys(keys, bounded):
    """The keys the refutation rule tests, the Bonferroni count: every key without its own bound
    that can come to read a ceiling -- one with a bounded key on its parent chain, or one below a
    key that can itself be raised (a chained raise; with ``parents`` reaching up to the family the
    second case implies the first, it is spelled out so the count stays right for any chain)."""
    from delfin.weddell.detectors.n_environment import parents
    order = sorted(keys, key=lambda x: (not x.startswith("@"), x.count("."), x.endswith("MH"), x))
    testable = set()
    for key in order:
        if key not in bounded and any(p in bounded or p in testable for p in parents(key)[1:]):
            testable.add(key)
    return testable


def binom_tail(n, x, p):
    """P(X >= x) for X ~ Binomial(n, p)."""
    if x <= 0:
        return 1.0
    s = 0.0
    for j in range(x):
        s += math.exp(math.lgamma(n + 1) - math.lgamma(j + 1) - math.lgamma(n - j + 1)
                      + j * math.log(p) + (n - j) * math.log1p(-p))
    return max(0.0, 1.0 - s)


def n_env_emit_module(tb, stats, n_structures, source_label, args):
    L = ['"""Pyramidality ceiling of a three-coordinate N per chemical environment class (generated).',
         "",
         "Read through the crystal-tables register as ``n_environment.N_ENV_CEILING`` (switch",
         'WEDDELL2_SP2N); the classes, their precedence and the parent chain are in ``n_environment``."""']
    L += list(_common.source_lines(source_label, GENERATOR, args))
    L += [f"# AUTO-GENERATED from {n_structures} crystal structures: per class key, the upper confidence bound",
          "# of the p99.9 over the crystals carrying the key of the largest Walsh angle (deg) among their",
          "# three-coordinate N of the key; a key too small for the bound is left out and reads its parent.",
          "# key: crystals, nitrogens, and over the crystals: median and p99.9 of the largest Walsh angle,",
          "# median angle sum of that N (deg)"]
    for k in sorted(stats):
        st = stats[k]
        mark = ("  (too few for the bound; its crystals refute the parent's ceiling: raised to its own bound)"
                if st.get("raised") else "" if k in tb else
                f"  (too few for the bound: reads its parent; {st['above_parent']} above it)" if "above_parent" in st
                else "  (too few for the bound: reads its parent)")
        L.append(f"#   {k:16s} crystals {st['n']:6d}  N {st['n_n']:7d}  p50 {st['p50']:5.1f}  "
                 f"p99.9 {st['p999']:5.1f}  sum p50 {st['sum_p50']:6.1f}{mark}")
    L.append("N_ENV_CEILING_DEFAULT = {")
    for k in sorted(tb):
        L.append(f'    "{k}": {tb[k]},')
    L.append("}")
    L.append("")
    return "\n".join(L)


def n_env_emit_tsv(tb, source_label, args):
    """The replace-mode override file of the register. The register refuses a replace file that
    lacks a key of the shipped default, so every such key is written; a key this corpus gives no
    bound is written ``nan`` and reads its parent (``n_environment.ceiling_for`` skips it)."""
    from delfin.weddell.detectors._n_env_band_table import N_ENV_CEILING_DEFAULT
    L = list(_common.source_lines(source_label, GENERATOR, args))
    L.append("# mode: replace")
    L += [f"{k}\t{tb[k] if k in tb else 'nan'}" for k in sorted(set(tb) | set(N_ENV_CEILING_DEFAULT))]
    return "\n".join(L) + "\n"


def run(out_module=None, out_tsv=None, corpus=None, from_dump=None, workers=1, confidence=CONFIDENCE, top=TOP,
        source_label="unknown corpus", ids=None, exclude_suffix=None, dump=None):
    if from_dump:
        with open(from_dump, encoding="utf-8") as fh:
            structures = json.load(fh)["structures"]
    elif corpus:
        sel = ids or _common.corpus_ids(corpus)
        if exclude_suffix:
            sel = [i for i in sel if not i.endswith(exclude_suffix)]
        structures = records_from_corpus(corpus, workers, sel)
    else:
        raise SystemExit("need --corpus or --from-dump")
    n_s = len(structures)
    if dump:
        with open(dump, "w", encoding="utf-8") as fh:
            json.dump({"n_structures": n_s, "structures": structures}, fh)
    args = (f"--confidence {confidence:g} --top {top}"
            + (f" --exclude-suffix {exclude_suffix}" if exclude_suffix else "") + f" (structures: {n_s})")
    tb, stats = n_env_ceiling_rows(structures, QUANTILE, confidence, top)
    if out_module:
        with open(out_module, "w", encoding="utf-8") as fh:
            fh.write(n_env_emit_module(tb, stats, n_s, source_label, args))
    if out_tsv:
        with open(out_tsv, "w", encoding="utf-8") as fh:
            fh.write(n_env_emit_tsv(tb, source_label, args))
    print(f"[n_env] {len(tb)} class keys with a ceiling from {n_s} structures", flush=True)
    return tb, stats


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--corpus", default=None)
    ap.add_argument("--from-dump", default=None)
    ap.add_argument("--ids", default=None, help="optional id list restricting the corpus")
    ap.add_argument("--exclude-suffix", default=None, help="leave out ids ending in this string (COD lockbox: 0)")
    ap.add_argument("--out-module", default=None)
    ap.add_argument("--out-tsv", default=None)
    ap.add_argument("--dump", default=None)
    ap.add_argument("--workers", type=int, default=1)
    ap.add_argument("--confidence", type=float, default=CONFIDENCE)
    ap.add_argument("--top", type=int, default=TOP, help="the bound is at most the top-th largest value")
    ap.add_argument("--source-label", default="unknown corpus")
    a = ap.parse_args(argv)
    ids = _common.read_ids(a.ids) if a.ids else None
    run(a.out_module, a.out_tsv, a.corpus, a.from_dump, a.workers, a.confidence, a.top, a.source_label, ids,
        a.exclude_suffix, a.dump)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
