#!/usr/bin/env python3
"""paired_bootstrap.py -- one bootstrap for every tool comparison of the paper (molecule = resampling unit).

Used for the per-molecule tables of the external instruments (identity check, conformer coverage, isomer
coverage) and of the eye summaries of MANTA and the competitors: data/ci_per_molecule.py builds the tables,
figures/ci_comparison_figures.py computes the intervals with this module and draws them.  numpy only; the
paper repository stays self-contained.  The instruments in the private workspace can import it directly
(sys.path.insert(0, "<draft>/data"); from paired_bootstrap import compare_tools, Metric).

Statistical choices (stated once, here):

* Unit.  One row = one input molecule (distinct canonical SMILES; repeat CSD entries of the same molecule are
  averaged first, ``collapse_by_molecule``).  Frames of one molecule are correlated, so every frame-level rate
  is a ratio of per-molecule sums and is resampled by molecule (cluster bootstrap), never frame by frame.
* Statistic.  Every metric is a ratio of sums  sum_i num_i / sum_i den_i.  A share or mean over molecules is the
  special case den_i = 1 (a mean of per-molecule rates is this case with num_i = the molecule's rate: one
  molecule, one vote); a pooled frame rate has den_i = frames of molecule i and weighs molecules by the frames
  a tool built (secondary: two tools' pooled rates weigh the same molecules differently).  A row with num or
  den NaN does not enter that metric (not determinable); tables must give num and den NaN together.
* Pairing.  All tools are evaluated on the SAME resampled molecules (one multinomial weight vector per
  replicate, shared by every column).  A difference MANTA - tool is computed inside each replicate on the
  molecules where both are determinable, so the interval of a difference carries the molecule-level
  correlation between tools; it is the right interval for "does MANTA differ from tool X on the same molecules"
  (combining two marginal intervals is wrong in both directions: too wide for correlated tools, and overlap
  of marginal intervals is not a test).
* Interval.  Primary: percentile interval (as every other interval of the paper).  The bias-corrected and
  accelerated interval (BCa, Efron 1987; acceleration from the leave-one-molecule-out jackknife) is computed
  for every row; ``disagreements`` lists differences where the two disagree on excluding zero -- such a
  conclusion is fragile and must not be stated as a difference.  Default B = 10 000 replicates, seed 12.
* Multiplicity.  Intervals are marginal 95 %.  For a family of m comparisons a Bonferroni-adjusted percentile
  interval at level 1 - 0.05/m is reported (``lo_fw``/``hi_fw``, BCa version in ``extra``); "excludes 0
  family-wise" is the claim that survives the multiple comparisons.  The caller names the family (m_family);
  the figure script uses ONE family over every drawn difference of every instrument of a run (conservative:
  Bonferroni ignores the correlation between metrics).  Family-wise bounds sit far in the tails, so B must be
  large: ``extra['fw_tail_replicates']`` gives the number of replicates beyond each bound (aim for >= 50).
* Degenerate cases.  Zero spread (e.g. 100 % in every replicate) gives the point as interval.  BCa falls back to
  the percentile interval (flag ``bca_fallback``) when the bias correction is infinite.
* Not resampled: anything random inside a molecule (e.g. the fixed-seed k-frame draw of the k-frame
  normalisation) is held fixed; the intervals describe molecule sampling only.

Self-check on synthetic data:  python data/paired_bootstrap.py --selftest
Tests:                          python -m pytest data/check_paired_bootstrap.py
"""
from __future__ import annotations

import math
from dataclasses import dataclass, field
from statistics import NormalDist

import numpy as np

DEFAULT_B = 10_000
DEFAULT_SEED = 12
ALPHA = 0.05
_ND = NormalDist()


@dataclass(frozen=True)
class Metric:
    """A ratio-of-sums metric of a per-molecule table.

    num/den: column names (den None = 1 per molecule, i.e. a share/mean over molecules).
    scale: multiply the statistic (100 for percent).  better: 'higher' | 'lower' | None (direction for labels).
    unit: 'molecule' or 'frame' (what the denominator counts).  label/axis/diff_axis: text for tables, figures."""
    key: str
    num: str
    den: str | None = None
    scale: float = 1.0
    better: str | None = "higher"
    unit: str = "molecule"
    label: str = ""
    axis: str = ""
    diff_axis: str = ""


@dataclass
class Result:
    metric: str
    kind: str                 # 'estimate' or 'difference'
    tool: str
    ref: str | None
    n: int                    # molecules entering the statistic (determinable; for a difference: in both)
    num_sum: float
    den_sum: float
    est: float
    lo: float
    hi: float
    lo_bca: float
    hi_bca: float
    lo_fw: float
    hi_fw: float
    m_family: int
    bca_fallback: bool
    extra: dict = field(default_factory=dict)

    @property
    def excludes_zero(self):
        return self.lo > 0 or self.hi < 0

    @property
    def excludes_zero_fw(self):
        return self.lo_fw > 0 or self.hi_fw < 0

    def as_row(self):
        d = {k: getattr(self, k) for k in ("metric", "kind", "tool", "ref", "n", "num_sum", "den_sum", "est", "lo",
                                           "hi", "lo_bca", "hi_bca", "lo_fw", "hi_fw", "m_family", "bca_fallback")}
        d["excl0_95"] = self.excludes_zero if self.kind == "difference" else None
        d["excl0_fw"] = self.excludes_zero_fw if self.kind == "difference" else None
        d.update(self.extra)
        return d


# ----------------------------------------------------------------------------------------------- resampling
def weight_chunks(n, B=DEFAULT_B, seed=DEFAULT_SEED, chunk=None):
    """Yield multinomial weight matrices (k x n): replicate r draws n molecules with replacement, w[r, i] = how
    often molecule i was drawn.  The sequence depends only on (n, B, seed), so separate calls with the same
    arguments reuse the identical replicates."""
    if n <= 0:
        return
    rng = np.random.default_rng(seed)
    if chunk is None:
        chunk = max(1, min(B, int(4e6 // max(n, 1))))
    p = np.full(n, 1.0 / n)
    done = 0
    while done < B:
        k = min(chunk, B - done)
        yield rng.multinomial(n, p, size=k).astype(np.float64)
        done += k


def boot_sums(columns, B=DEFAULT_B, seed=DEFAULT_SEED):
    """columns: dict name -> 1-D array (length n, no NaN).  Returns dict name -> (B,) array of resampled sums
    sum_i w_ri x_i, every column on the same replicates."""
    names = list(columns)
    if not names:
        return {}
    X = np.column_stack([np.asarray(columns[c], float) for c in names])
    out = [W @ X for W in weight_chunks(X.shape[0], B, seed)]
    S = np.vstack(out) if out else np.full((B, len(names)), np.nan)
    return {c: S[:, j] for j, c in enumerate(names)}


# ----------------------------------------------------------------------------------------------- intervals
def _ratio(a, b):
    with np.errstate(divide="ignore", invalid="ignore"):
        return np.where(b > 0, a / np.where(b > 0, b, 1.0), np.nan)


def percentile_ci(boot, alpha=ALPHA):
    v = np.asarray(boot, float)
    v = v[np.isfinite(v)]
    if v.size == 0:
        return math.nan, math.nan
    lo, hi = np.percentile(v, [100 * alpha / 2, 100 * (1 - alpha / 2)])
    return float(lo), float(hi)


def bca_ci(boot, est, jack, alpha=ALPHA):
    """BCa interval.  boot: replicates, est: point estimate, jack: leave-one-out estimates.
    Returns (lo, hi, fallback); fallback True = the percentile interval was returned."""
    v = np.asarray(boot, float)
    v = v[np.isfinite(v)]
    if v.size == 0 or not math.isfinite(est):
        return math.nan, math.nan, True
    if np.ptp(v) == 0:
        return float(v[0]), float(v[0]), False
    prop = (np.sum(v < est) + 0.5 * np.sum(v == est)) / v.size
    if prop <= 0 or prop >= 1:
        lo, hi = percentile_ci(v, alpha)
        return lo, hi, True
    z0 = _ND.inv_cdf(prop)
    j = np.asarray(jack, float)
    j = j[np.isfinite(j)]
    d = j.mean() - j if j.size else np.zeros(0)
    den = 6.0 * (np.sum(d ** 2) ** 1.5)
    a = float(np.sum(d ** 3) / den) if den > 0 else 0.0
    qs = []
    for z in (_ND.inv_cdf(alpha / 2), _ND.inv_cdf(1 - alpha / 2)):
        t = z0 + z
        q = _ND.cdf(z0 + t / (1 - a * t)) if (1 - a * t) > 0 else (0.0 if t < 0 else 1.0)
        qs.append(min(max(q, 0.0), 1.0))
    lo, hi = np.percentile(v, [100 * qs[0], 100 * qs[1]])
    return float(lo), float(hi), False


def _jack_ratio(num, den):
    """Leave-one-molecule-out estimates of sum(num)/sum(den), over the molecules with den > 0."""
    m = den > 0
    sn, sd = num[m].sum(), den[m].sum()
    with np.errstate(divide="ignore", invalid="ignore"):
        return np.where(sd - den[m] > 0, (sn - num[m]) / (sd - den[m]), np.nan)


def _jack_diff(na, da, nb, db, ok):
    """Leave-one-molecule-out estimates of the paired difference, over the molecules determinable for both."""
    m = ok
    sa_n, sa_d, sb_n, sb_d = na.sum(), da.sum(), nb.sum(), db.sum()
    with np.errstate(divide="ignore", invalid="ignore"):
        ra = np.where(sa_d - da[m] > 0, (sa_n - na[m]) / (sa_d - da[m]), np.nan)
        rb = np.where(sb_d - db[m] > 0, (sb_n - nb[m]) / (sb_d - db[m]), np.nan)
    return ra - rb


# ----------------------------------------------------------------------------------------------- comparison
def metric_columns(table, metric, tool, mask=None):
    """(num, den, determinable) of one tool for one metric; rows not determinable (NaN or outside mask) -> 0/0."""
    num = np.asarray(table[tool][metric.num], float)
    den = np.ones_like(num) if metric.den is None else np.asarray(table[tool][metric.den], float)
    ok = np.isfinite(num) & np.isfinite(den)
    if mask is not None:
        ok &= mask
    return np.where(ok, num, 0.0), np.where(ok, den, 0.0), ok


def compare_tools(table, tools, metrics, ref="manta", B=DEFAULT_B, seed=DEFAULT_SEED, alpha=ALPHA, m_family=None):
    """Estimates per tool and paired differences ref - tool for every metric.

    table: dict tool -> dict column -> 1-D array; all tools aligned on the same molecule order (same length).
    m_family: number of comparisons in the multiplicity family (default (#tools - 1) x #metrics).
    Returns a list of Result (estimates first, per metric)."""
    tools = list(tools)
    n = len(next(iter(table[tools[0]].values())))
    for t in tools:
        for c, v in table[t].items():
            if len(v) != n:
                raise ValueError(f"column {t}.{c} has {len(v)} rows, expected {n} (tables must be aligned)")
    others = [t for t in tools if t != ref]
    if m_family is None:
        m_family = max(1, len(others) * len(metrics))
    a_fw = alpha / m_family
    cols, meta = {}, []
    for me in metrics:
        for t in tools:
            nu, de, ok = metric_columns(table, me, t)
            cols[f"{me.key}|{t}|n"], cols[f"{me.key}|{t}|d"] = nu, de
            meta.append(("estimate", me, t, None, nu, de, ok, None, None))
        if ref in tools:
            _, _, ok_r = metric_columns(table, me, ref)
            for t in others:
                _, _, ok_t = metric_columns(table, me, t)
                both = ok_r & ok_t
                rn, rd, _ = metric_columns(table, me, ref, both)
                tn, td, _ = metric_columns(table, me, t, both)
                for nm, arr in (("rn", rn), ("rd", rd), ("tn", tn), ("td", td)):
                    cols[f"{me.key}|{ref}-{t}|{nm}"] = arr
                meta.append(("difference", me, t, ref, rn, rd, both, tn, td))
    S = boot_sums(cols, B=B, seed=seed)
    res = []
    for kind, me, t, r, a_n, a_d, ok, b_n, b_d in meta:
        sc = me.scale
        if kind == "estimate":
            boot = sc * _ratio(S[f"{me.key}|{t}|n"], S[f"{me.key}|{t}|d"])
            est = sc * (a_n.sum() / a_d.sum()) if a_d.sum() > 0 else math.nan
            jack = sc * _jack_ratio(a_n, a_d)
            nn, ns, ds = int(np.sum(ok & (a_d > 0))), float(a_n.sum()), float(a_d.sum())
        else:
            k = f"{me.key}|{r}-{t}|"
            boot = sc * (_ratio(S[k + "rn"], S[k + "rd"]) - _ratio(S[k + "tn"], S[k + "td"]))
            est = (sc * (a_n.sum() / a_d.sum() - b_n.sum() / b_d.sum())
                   if a_d.sum() > 0 and b_d.sum() > 0 else math.nan)
            jack = sc * _jack_diff(a_n, a_d, b_n, b_d, ok)
            nn, ns, ds = int(np.sum(ok & ((a_d > 0) | (b_d > 0)))), float(a_n.sum() - b_n.sum()), float(a_d.sum())
        lo, hi = percentile_ci(boot, alpha)
        blo, bhi, fb = bca_ci(boot, est, jack, alpha)
        flo, fhi = percentile_ci(boot, a_fw) if kind == "difference" else (math.nan, math.nan)
        fblo, fbhi, _ = bca_ci(boot, est, jack, a_fw) if kind == "difference" else (math.nan, math.nan, True)
        fin = boot[np.isfinite(boot)]
        if fin.size and np.ptp(fin) == 0:
            lo = hi = blo = bhi = float(fin[0])
            if kind == "difference":
                flo = fhi = fblo = fbhi = lo
        # Monte Carlo support of the family-wise bounds: replicates beyond each family-wise quantile
        tail = int(round(fin.size * a_fw / 2)) if kind == "difference" else None
        res.append(Result(me.key, kind, t, r, nn, ns, ds, float(est), lo, hi, blo, bhi, flo, fhi,
                          m_family if kind == "difference" else 0, fb,
                          extra=dict(lo_fw_bca=fblo, hi_fw_bca=fbhi, fw_tail_replicates=tail)))
    return res


def disagreements(results):
    """Differences where percentile and BCa disagree on excluding 0, at the 95 % or the family-wise level
    (fragile conclusions).  Returns (Result, level) pairs."""
    out = []
    for r in results:
        if r.kind != "difference" or not math.isfinite(r.lo_bca):
            continue
        if r.excludes_zero != (r.lo_bca > 0 or r.hi_bca < 0):
            out.append((r, "95"))
        fb_lo, fb_hi = r.extra.get("lo_fw_bca", math.nan), r.extra.get("hi_fw_bca", math.nan)
        if math.isfinite(fb_lo) and r.excludes_zero_fw != (fb_lo > 0 or fb_hi < 0):
            out.append((r, "fw"))
    return out


# ----------------------------------------------------------------------------------------------- tables
def collapse_by_molecule(entries, mol_of, columns):
    """entries: entry ids in table order; mol_of: dict entry -> molecule key; columns: dict col -> array over
    entries.  Returns (molecule keys in first-seen order, dict col -> array over molecules, entries per
    molecule).  Each molecule gets the mean over its entries of every column (NaN entries ignored; all NaN ->
    NaN): weight 1/k per entry, one molecule one vote (as data/per_molecule.py)."""
    order, groups = [], {}
    for i, e in enumerate(entries):
        k = mol_of.get(e, e)
        if k not in groups:
            groups[k] = []
            order.append(k)
        groups[k].append(i)
    out = {}
    for c, v in columns.items():
        v = np.asarray(v, float)
        col = np.empty(len(order))
        for j, k in enumerate(order):
            x = v[groups[k]]
            x = x[np.isfinite(x)]
            col[j] = x.mean() if x.size else np.nan
        out[c] = col
    return order, out, np.array([len(groups[k]) for k in order])


def _selftest():
    rng = np.random.default_rng(1)
    n = 150
    base = rng.normal(size=n)
    tab = {"manta": {"x": (base + 0.3 + rng.normal(scale=0.3, size=n) > 0).astype(float)},
           "other": {"x": (base + rng.normal(scale=0.3, size=n) > 0).astype(float)}}
    for r in compare_tools(tab, ["manta", "other"], [Metric("x", "x", scale=100)], B=4000):
        print(r.as_row())
    return 0


if __name__ == "__main__":
    import sys
    if "--selftest" in sys.argv:
        raise SystemExit(_selftest())
    print(__doc__)
