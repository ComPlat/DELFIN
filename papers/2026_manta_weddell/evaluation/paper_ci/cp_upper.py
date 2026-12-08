#!/usr/bin/env python3
"""cp_upper.py K N -- exact (Clopper-Pearson) 95 % interval for K events in N trials, two-sided, and the
pass probability (1-p)^n of an AND over n systems at the point estimate and at the upper limit."""
import sys
from scipy.stats import beta
k, n = int(sys.argv[1]), int(sys.argv[2])
lo = beta.ppf(0.025, k, n - k + 1) if k else 0.0
hi = beta.ppf(0.975, k + 1, n - k)
hi1 = beta.ppf(0.95, k + 1, n - k)
p = k / n
print(f"k={k} n={n} p={p:.6g} cp95_two_sided=[{lo:.3g}, {hi:.4g}] one_sided_95_upper={hi1:.4g}")
for m in (1318, 6000):
    print(f"pass(n={m}) at p: {(1-p)**m:.3f}  at upper: {(1-hi)**m:.3f}")
