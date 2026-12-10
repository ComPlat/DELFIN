"""Confidence intervals used by the figures when only aggregate counts are in the repository.

wilson(pct, n): 95 % Wilson score interval of a share of molecules.  It is the interval for a
proportion whose unit is the molecule (each molecule counted once: success, clean molecules,
crystal isomer built).  It is NOT used for frame-level rates (hard frames per frame): frames of
one molecule are correlated, so those need the per-molecule cluster bootstrap of the data
pipeline (data/build_paper_data.py), which works on the private per-system rows.
Weighted molecule counts (repeat entries of one molecule weigh 1/k) are rounded to the nearest
integer for n.  (The paper repository is self-contained; the harness has its own copy.)
"""
from __future__ import annotations

import math

Z95 = 1.959963984540054


def wilson(pct, n, z=Z95):
    """(lo, hi) in percent, or (None, None) if pct or n is missing or n < 1."""
    if pct is None or n is None or pct == "" or n == "":
        return None, None
    n = int(round(float(n)))
    if n < 1:
        return None, None
    p = min(max(float(pct) / 100.0, 0.0), 1.0)
    den = 1.0 + z * z / n
    c = (p + z * z / (2 * n)) / den
    h = z * math.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / den
    return 100.0 * max(0.0, c - h), 100.0 * min(1.0, c + h)
