"""Tests of data/paired_bootstrap.py (python -m pytest data/check_paired_bootstrap.py)."""
from __future__ import annotations

import math
import os
import sys

import numpy as np
import pytest

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import paired_bootstrap as pb  # noqa: E402

SHARE = pb.Metric("s", "s", scale=100)
RATE = pb.Metric("r", "hard", "frames", scale=100, better="lower", unit="frame")


def _get(res, kind, tool, metric=None):
    return next(r for r in res if r.kind == kind and r.tool == tool and (metric is None or r.metric == metric))


def test_deterministic_with_seed():
    rng = np.random.default_rng(0)
    tab = {"manta": {"s": rng.integers(0, 2, 80).astype(float)}, "x": {"s": rng.integers(0, 2, 80).astype(float)}}
    a = pb.compare_tools(tab, ["manta", "x"], [SHARE], B=500, seed=3)
    b = pb.compare_tools(tab, ["manta", "x"], [SHARE], B=500, seed=3)
    c = pb.compare_tools(tab, ["manta", "x"], [SHARE], B=500, seed=4)
    assert [r.as_row() for r in a] == [r.as_row() for r in b]
    assert [r.lo for r in a] != [r.lo for r in c]


def test_weights_are_resampling_with_replacement():
    ws = np.vstack(list(pb.weight_chunks(50, B=300, seed=1, chunk=70)))
    assert ws.shape == (300, 50)
    assert np.all(ws.sum(1) == 50)
    assert abs(ws.mean() - 1.0) < 0.01
    # identical replicates when only the chunking differs (one random stream)
    ws2 = np.vstack(list(pb.weight_chunks(50, B=300, seed=1, chunk=300)))
    np.testing.assert_array_equal(ws, ws2)


def test_point_estimates_exact():
    tab = {"manta": {"s": np.array([1, 0, 1, 1.]), "hard": np.array([1, 2, 0, 3.]), "frames": np.array([2, 2, 1, 5.])},
           "x": {"s": np.array([0, 0, 1, np.nan]), "hard": np.array([0, 1, 1, 1.]), "frames": np.array([1, 1, 1, 1.])}}
    res = pb.compare_tools(tab, ["manta", "x"], [SHARE, RATE], B=200)
    assert _get(res, "estimate", "manta", "s").est == pytest.approx(75.0)
    assert _get(res, "estimate", "x", "s").est == pytest.approx(100 / 3)
    assert _get(res, "estimate", "x", "s").n == 3
    # paired difference only over molecules determinable in both (first three): 2/3 - 1/3
    d = _get(res, "difference", "x", "s")
    assert d.n == 3 and d.est == pytest.approx(100 / 3)
    # frame rate = ratio of sums, not mean of per-molecule rates
    assert _get(res, "estimate", "manta", "r").est == pytest.approx(100 * 6 / 10)


@pytest.mark.parametrize("p", [0.3, 0.85])
def test_coverage_share(p):
    """95 % intervals of a share of n = 150 molecules cover the truth in 92-98 % of 400 repetitions."""
    rng = np.random.default_rng(11)
    hit_p = hit_b = 0
    reps = 400
    for k in range(reps):
        tab = {"manta": {"s": (rng.random(150) < p).astype(float)}}
        r = pb.compare_tools(tab, ["manta"], [SHARE], B=1000, seed=k)[0]
        hit_p += r.lo <= 100 * p <= r.hi
        hit_b += r.lo_bca <= 100 * p <= r.hi_bca
    assert 0.92 <= hit_p / reps <= 0.98
    assert 0.92 <= hit_b / reps <= 0.98


def test_pairing_narrows_and_covers():
    """Strongly correlated tools: the paired interval is much narrower than the unpaired one (sum of the two
    marginal variances) and still covers the true difference."""
    rng = np.random.default_rng(5)
    n = 200
    covered = 0
    widths_p, widths_u = [], []
    for k in range(100):
        diff = rng.normal(size=n)
        a = (diff + 0.25 > 0).astype(float)          # P = Phi(0.25) = 0.5987
        b = (diff > 0).astype(float)                 # P = 0.5
        res = pb.compare_tools({"manta": {"s": a}, "x": {"s": b}}, ["manta", "x"], [SHARE], B=1000, seed=k)
        d = _get(res, "difference", "x")
        covered += d.lo <= 100 * (0.5987063 - 0.5) <= d.hi
        ea, eb = _get(res, "estimate", "manta"), _get(res, "estimate", "x")
        widths_p.append(d.hi - d.lo)
        widths_u.append(math.hypot(ea.hi - ea.lo, eb.hi - eb.lo))
    assert covered >= 90
    assert np.mean(widths_p) < 0.6 * np.mean(widths_u)


def test_cluster_rate_wider_than_frame_binomial():
    """Frames of one molecule share its defect propensity: the molecule bootstrap must be wider than a naive
    binomial interval over frames, and close to the delta-method (cluster) standard error."""
    rng = np.random.default_rng(2)
    n = 150
    q = rng.beta(0.5, 0.5, n)                       # per-molecule hard propensity
    f = rng.integers(5, 60, n).astype(float)
    h = rng.binomial(f.astype(int), q).astype(float)
    r = pb.compare_tools({"manta": {"hard": h, "frames": f}}, ["manta"], [RATE], B=4000)[0]
    p = h.sum() / f.sum()
    naive = 2 * 1.96 * math.sqrt(p * (1 - p) / f.sum()) * 100
    resid = h - p * f
    delta = 2 * 1.96 * math.sqrt(np.sum(resid ** 2)) / f.sum() * 100
    assert (r.hi - r.lo) > 2.0 * naive
    assert (r.hi - r.lo) == pytest.approx(delta, rel=0.2)


def test_family_wise_interval_contains_marginal():
    rng = np.random.default_rng(7)
    tab = {t: {"s": rng.integers(0, 2, 120).astype(float)} for t in ("manta", "a", "b", "c")}
    res = pb.compare_tools(tab, ["manta", "a", "b", "c"], [SHARE], B=2000)
    for d in (r for r in res if r.kind == "difference"):
        assert d.m_family == 3
        assert d.lo_fw <= d.lo and d.hi_fw >= d.hi


def test_degenerate_all_success():
    tab = {"manta": {"s": np.ones(40)}, "x": {"s": np.ones(40)}}
    res = pb.compare_tools(tab, ["manta", "x"], [SHARE], B=300)
    e = _get(res, "estimate", "manta")
    assert (e.lo, e.hi, e.lo_bca, e.hi_bca) == (100.0, 100.0, 100.0, 100.0)
    d = _get(res, "difference", "x")
    assert (d.lo, d.hi, d.lo_fw, d.hi_fw) == (0.0, 0.0, 0.0, 0.0)
    assert not d.excludes_zero


def test_bca_close_to_percentile_for_symmetric_mean():
    rng = np.random.default_rng(3)
    x = rng.normal(10, 2, 300)
    r = pb.compare_tools({"manta": {"s": x}}, ["manta"], [pb.Metric("m", "s")], B=4000)[0]
    assert r.lo_bca == pytest.approx(r.lo, abs=0.08)
    assert r.hi_bca == pytest.approx(r.hi, abs=0.08)
    assert not r.bca_fallback




def test_misaligned_tables_refused():
    with pytest.raises(ValueError):
        pb.compare_tools({"manta": {"s": np.ones(3)}, "x": {"s": np.ones(4)}}, ["manta", "x"], [SHARE], B=10)


def test_collapse_by_molecule():
    keys, cols, k = pb.collapse_by_molecule(["A", "B", "C", "D"], {"A": "m1", "B": "m1", "C": "m2", "D": "m3"},
                                            {"s": [1, 0, 1, np.nan], "f": [10, 10, 4, 3]})
    assert keys == ["m1", "m2", "m3"]
    assert list(k) == [2, 1, 1]
    assert cols["s"][0] == 0.5 and cols["s"][1] == 1 and math.isnan(cols["s"][2])
    assert list(cols["f"]) == [10, 4, 3]


def test_disagreements_flags_fragile():
    rows = [pb.Result("s", "difference", "x", "manta", 10, 0, 0, 1.0, 0.1, 2.0, -0.1, 2.0, -1, 3, 1, False)]
    assert len(pb.disagreements(rows)) == 1


def test_difference_equals_difference_of_estimates_under_full_itt():
    rng = np.random.default_rng(8)
    tab = {"manta": {"s": rng.integers(0, 2, 90).astype(float), "hard": rng.integers(0, 5, 90).astype(float),
                     "frames": rng.integers(5, 9, 90).astype(float)},
           "x": {"s": rng.integers(0, 2, 90).astype(float), "hard": rng.integers(0, 2, 90).astype(float),
                 "frames": rng.integers(1, 3, 90).astype(float)}}
    res = pb.compare_tools(tab, ["manta", "x"], [SHARE, RATE], B=300)
    for m in ("s", "r"):
        d = _get(res, "difference", "x", m)
        assert d.est == pytest.approx(_get(res, "estimate", "manta", m).est - _get(res, "estimate", "x", m).est)


def test_difference_coverage():
    """95 % paired-difference intervals cover the true difference of two correlated shares in 92-98 %."""
    rng = np.random.default_rng(21)
    reps, hit = 300, 0
    true = 100 * (0.5987063 - 0.5)
    for k in range(reps):
        z = rng.normal(size=150)
        a = (z + 0.25 > 0).astype(float)
        b = (z > 0).astype(float)
        d = _get(pb.compare_tools({"manta": {"s": a}, "x": {"s": b}}, ["manta", "x"], [SHARE], B=1000, seed=k),
                 "difference", "x")
        hit += d.lo <= true <= d.hi
    assert 0.92 <= hit / reps <= 0.985


def test_coverage_with_missing_rows():
    """Rows missing completely at random (NaN) leave the share interval valid on the determinable rows."""
    rng = np.random.default_rng(13)
    reps, hit = 300, 0
    for k in range(reps):
        s = (rng.random(160) < 0.4).astype(float)
        s[rng.random(160) < 0.25] = np.nan
        r = pb.compare_tools({"manta": {"s": s}}, ["manta"], [SHARE], B=1000, seed=k)[0]
        assert r.n == int(np.isfinite(s).sum())
        hit += r.lo <= 40.0 <= r.hi
    assert 0.92 <= hit / reps <= 0.98


def test_ratio_bca_and_jackknife():
    """BCa on a ratio statistic runs without fallback, and the jackknife values are the leave-one-out ratios."""
    num = np.array([1., 0, 3, 2, 5, 0, 1, 4])
    den = np.array([2., 1, 4, 3, 9, 0, 2, 5])
    j = pb._jack_ratio(num, den)
    m = den > 0
    expect = [(num[m].sum() - num[m][i]) / (den[m].sum() - den[m][i]) for i in range(m.sum())]
    np.testing.assert_allclose(j, expect)
    rng = np.random.default_rng(6)
    f = rng.integers(1, 40, 120).astype(float)
    h = rng.binomial(f.astype(int), rng.beta(1, 3, 120)).astype(float)
    r = pb.compare_tools({"manta": {"hard": h, "frames": f}}, ["manta"], [RATE], B=3000)[0]
    assert not r.bca_fallback and r.lo_bca < r.est < r.hi_bca


def test_jack_diff_uses_paired_set():
    na, da = np.array([1., 2, 0, 0]), np.array([1., 2, 1, 0])
    nb, db = np.array([0., 1, 1, 0]), np.array([1., 2, 1, 0])
    ok = np.array([True, True, True, False])
    assert pb._jack_diff(na, da, nb, db, ok).shape == (3,)


def test_bca_moves_toward_skew_both_ends():
    rng = np.random.default_rng(4)
    x = rng.lognormal(1.0, 1.2, 120)
    r = pb.compare_tools({"manta": {"s": x}}, ["manta"], [pb.Metric("m", "s")], B=6000)[0]
    assert r.lo_bca > r.lo and r.hi_bca > r.hi


def test_family_wise_bca_and_tail_reported():
    rng = np.random.default_rng(9)
    tab = {t: {"s": rng.integers(0, 2, 100).astype(float)} for t in ("manta", "a", "b")}
    res = pb.compare_tools(tab, ["manta", "a", "b"], [SHARE], B=4000, m_family=10)
    for d in (r for r in res if r.kind == "difference"):
        assert d.extra["fw_tail_replicates"] == round(4000 * 0.005 / 2)
        assert d.extra["lo_fw_bca"] <= d.lo_bca and d.extra["hi_fw_bca"] >= d.hi_bca
