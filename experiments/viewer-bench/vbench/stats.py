"""Statistics of protocol v1, section 6."""
from __future__ import annotations

import math
from typing import Dict, Sequence, Tuple

import numpy as np


def wilson(successes: int, n: int, z: float = 1.959963984540054) -> Tuple[float, float]:
    if n == 0:
        return (0.0, 1.0)
    p = successes / n
    d = 1 + z * z / n
    c = p + z * z / (2 * n)
    h = z * math.sqrt(p * (1 - p) / n + z * z / (4 * n * n))
    return ((c - h) / d, (c + h) / d)


def mcnemar_exact(b: int, c: int) -> float:
    """Two-sided exact McNemar p from the discordant counts b (A only) and c (B only)."""
    n = b + c
    if n == 0:
        return 1.0
    k = min(b, c)
    p = sum(math.comb(n, i) for i in range(k + 1)) / 2 ** n
    return min(1.0, 2 * p)


def paired_median_ratio(a: Sequence[float], b: Sequence[float], resamples: int = 10000,
                        seed: int = 0) -> Dict[str, float]:
    """Median of b/a over pairs, with a bootstrap 95 % interval."""
    a = np.asarray(a, float); b = np.asarray(b, float)
    keep = (a > 0) & np.isfinite(a) & np.isfinite(b)
    r = b[keep] / a[keep]
    if len(r) == 0:
        return {'n': 0, 'median': float('nan'), 'lo': float('nan'), 'hi': float('nan')}
    rng = np.random.default_rng(seed)
    idx = rng.integers(0, len(r), size=(resamples, len(r)))
    meds = np.median(r[idx], axis=1)
    return {'n': int(len(r)), 'median': float(np.median(r)),
            'lo': float(np.percentile(meds, 2.5)), 'hi': float(np.percentile(meds, 97.5))}


def wilcoxon(a: Sequence[float], b: Sequence[float]) -> float:
    from scipy.stats import wilcoxon as _w
    d = np.asarray(b, float) - np.asarray(a, float)
    if not np.any(d):
        return 1.0
    return float(_w(d).pvalue)
