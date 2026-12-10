#!/usr/bin/env python
"""Applying the 95-% band afterwards to the whole reach history.

WHY.  `loop.py` names a probe's Wilson band DURING the A/B since 31.08
(loop.py:5601 ff.).  But the history `results/reach_history.jsonl` reaches back
to 17.08 and carries only point estimators -- and exactly one point estimator
skewed the pre-registration of k3funion215 on 31.08: probeK3F2 reported
1/24 = 4 %, the full build gave 2/215 = 0.93 %, a factor of 4.5.  At k=1 and
n=24 the band reaches from 0.7 to 20.2 % -- it holds the threshold, so the
probe could never answer the question, in EITHER direction.

This is the ONLY version of `wilson` and `urteil` outside loop.py.
`selftest_reach_band.py` imports both from here and checks them against hand-
computed cases -- the check_exists_first hook stopped two attempts on 31.08 in
which I would have written them a second time, and in both cases joining them
was the right answer, not a copy.  loop.py keeps an inline copy because it
needs the number in the middle of the A/B; the self-test holds both versions
to the same values.

Usage:  python harness/reach_band.py [results/reach_history.jsonl]
"""
import json
import math
import os
import sys

MIN_LANDING = int(os.environ.get("LOOP_MIN_LANDING_SAMPLE", "5000"))
MIN_AFFECTED = float(os.environ.get("LOOP_MIN_LANDING_AFFECTED", "100"))


def wilson(k, n, z=1.96):
    """95-% Wilson score interval for k hits out of n draws.

    Wilson instead of Wald: at k <= 2 the Wald interval runs below zero and is
    thereby meaningless -- exactly the range where the 24-probes live.

    ⚠ NOT USED FOR THE VERDICT.  Wilson is ANTICONSERVATIVE: its coverage lies
    below the nominal 95 % at small k.  Whoever decides over 48 builders and
    ~50 hours with it claims more certainty than they have.
    It stays as a reference, because loop.py names the number that way in the run.
    """
    k, n = float(k), float(n)
    if n <= 0:
        return 0.0, 1.0
    z2 = z * z
    ctr = (k + z2 / 2.0) / (n + z2)
    hw = (z / (n + z2)) * ((k * (n - k) / n + z2 / 4.0) ** 0.5)
    return max(0.0, ctr - hw), min(1.0, ctr + hw)


def binom_cdf(k, n, p):
    """P(X <= k) for X ~ Bin(n, p).  Exact, n is always small here (<= 200)."""
    if k < 0:
        return 0.0
    if k >= n:
        return 1.0
    return sum(math.comb(n, i) * (p ** i) * ((1.0 - p) ** (n - i))
               for i in range(0, k + 1))


def clopper_pearson(k, n, alpha=0.05):
    """Exact 95-% Clopper-Pearson interval, by bisection on the binomial tail.

    WHY THIS AND NOT WILSON.  On 30.08, for probeRIG (2 of 24), the queue block
    said "1.0 % to 27 %, i.e. 60 to 1620 systems -- the LOWER edge lies BELOW the
    100 threshold".  My tool computed on 31.08 with Wilson 2.3 % to 25.8 % =
    139 to 1551 and would have derived "REICHWEITE GESICHERT" from it.  Two
    instruments, two answers, and the decision tips at the 100.

    Clopper-Pearson is conservative (coverage >= 95 % guaranteed).  For a GATE
    that frees compute time, that is the right choice: rather say "irresolvable"
    once too often than stake a 50-hour run on a false certainty.  No third-party
    library needed -- the bisection is exact enough, because `binom_cdf` itself
    is exact.
    """
    if n <= 0:
        return 0.0, 1.0
    lo, hi = 0.0, 1.0
    if k > 0:
        # P(X >= k) = alpha/2   <=>   P(X <= k-1) = 1 - alpha/2
        a, b = 0.0, 1.0
        for _ in range(200):
            m = (a + b) / 2.0
            if binom_cdf(k - 1, n, m) > 1.0 - alpha / 2.0:
                a = m
            else:
                b = m
        lo = (a + b) / 2.0
    if k < n:
        # P(X <= k) = alpha/2
        a, b = 0.0, 1.0
        for _ in range(200):
            m = (a + b) / 2.0
            if binom_cdf(k, n, m) > alpha / 2.0:
                a = m
            else:
                b = m
        hi = (a + b) / 2.0
    return lo, hi


def pool_n(path):
    try:
        with open(path) as fh:
            return sum(1 for l in fh if l.strip() and not l.lstrip().startswith("#"))
    except Exception:
        return 0


def urteil(k, n, pn):
    """(lo, hi, sentence) -- branching like loop.py:5636 ff., but on Clopper-Pearson.

    ⚠ DEVIATION FROM loop.py, DELIBERATE.  loop.py names the Wilson band in the
    run; this tool judges on the conservative interval.  The difference is not
    cosmetic: for probeRIG (2 of 24) Wilson says 139 systems as the lower edge
    and thus "secured", Clopper-Pearson says 62 and thus "irresolvable" -- and
    the threshold sits at 100.  Noticed because the queue block of 30.08 already
    noted "60 to 1620" and contradicted my tool.  Two instruments, two answers;
    the stricter one governs.
    """
    lo, hi = clopper_pearson(k, n)
    if pn < MIN_LANDING:
        # The threshold holds at the CORPUS.  On a target pool it would be a
        # different number, and comparing against it would be a category error.
        return lo, hi, "ZIELPOOL (n=%d)" % pn
    if k == 0:
        # For the null, the exact ONE-SIDED bound is responsible, not the
        # two-sided interval: at zero hits there is nothing to bound below,
        # only above.
        #
        # ⚠ CORRECTED 31.08. (second version).  The first one wrote here always
        #    "irresolvable up to X" -- even when X lies BELOW the threshold.
        #    At n=200 the bound is 89 of 6000 and thus SMALLER than 100: a null
        #    out of 200 draws is a DECISIVE no, not bewilderment.  At n=24 it is
        #    704 and truly says nothing.  Same hit count, two opposite verdicts --
        #    it hinges on n alone, and exactly that has to stand there.
        aufl = 1.0 - 0.05 ** (1.0 / max(1, n))
        if aufl * pn < MIN_AFFECTED:
            return lo, aufl, ("NULL und das GENUEGT: Reichweite <= %.0f Systeme "
                              "(95 %%), unter der Schwelle" % (aufl * pn))
        return lo, hi, "NULL: unaufloesbar bis %.0f Systeme" % (aufl * pn)
    if lo * pn >= MIN_AFFECTED:
        return lo, hi, "REICHWEITE GESICHERT"
    if hi * pn < MIN_AFFECTED:
        return lo, hi, "GESICHERT ZU KLEIN"
    return lo, hi, "UNAUFLOESBAR (Schwelle im Band)"


def tabelle(n, pn):
    """From WHICH k does a probe with n draws secure the threshold at pool pn?

    WHY.  Pre-registrations carry sentences like *"threshold 100 of 6000
    corresponds to ~3 of 200"*.  That is a point-estimator computation
    (3/200 = 1.5 % against 100/6000 = 1.67 %) and does NOT answer the question --
    exactly the error made on 31.08 with probeK3F2 (1 of 24) and probeRIG
    (2 of 24).  This table states which k really SECURES the threshold.
    """
    print("draws n=%d, pool=%d, threshold=%.0f systems (%.2f %%)"
          % (n, pn, MIN_AFFECTED, 100.0 * MIN_AFFECTED / max(1, pn)))
    print("%4s  %-19s %-17s %s" % ("k", "95-%-BAND", "= SYSTEMS", "VERDICT"))
    print("-" * 74)
    _erst = None
    for k in range(0, min(n, 40) + 1):
        lo, hi, satz = urteil(k, n, pn)
        if _erst is None and lo * pn >= MIN_AFFECTED:
            _erst = k
        print("%4d  %5.1f %% .. %5.1f %%  %6.0f .. %6.0f  %s"
              % (k, 100 * lo, 100 * hi, lo * pn, hi * pn, satz))
        if _erst is not None and k >= _erst + 1:
            break
    print("-" * 74)
    if _erst is None:
        print("No k <= 40 secures the threshold at n=%d." % n)
    else:
        print("⇒ ONLY FROM k = %d is the reach secured (lower bound >= %.0f)."
              % (_erst, MIN_AFFECTED))
    return 0


def einzeln(k, n, pn):
    """ONE hit count, written out -- for the number IN the queue row.

    `--tabelle` breaks off a row after the first secured k (that is its
    purpose: "from where does the probe secure?").  Whoever holds a probe with
    k = 10 out of 24 gets only "over 3" from it -- and then writes an estimate
    into the row, where a MEASURED lower edge must stand.  This version gives
    exactly that one row.  Same `urteil`, no second computation path.
    """
    lo, hi, satz = urteil(k, n, pn)
    print("k = %d of %d draws, pool %d, threshold %.0f" % (k, n, pn, MIN_AFFECTED))
    print("  95-%%-band   %5.1f %% .. %5.1f %%" % (100 * lo, 100 * hi))
    print("  = systems   %6.0f .. %6.0f" % (lo * pn, hi * pn))
    print("  point estimator %.0f  <- do NOT write into the row" % (pn * k / max(1, n)))
    print("  VERDICT     %s" % satz)
    return 0


def main():
    if len(sys.argv) > 1 and sys.argv[1] == "--tabelle":
        return tabelle(int(sys.argv[2]), int(sys.argv[3]))
    if len(sys.argv) > 1 and sys.argv[1] == "--einzeln":
        return einzeln(int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4]))
    hist = sys.argv[1] if len(sys.argv) > 1 else "results/reach_history.jsonl"
    rows = []
    try:
        with open(hist) as fh:
            for line in fh:
                line = line.strip()
                if line:
                    try:
                        rows.append(json.loads(line))
                    except Exception:
                        pass
    except FileNotFoundError:
        print("no history: %s" % hist)
        return 2

    pools, zaehl = {}, {}
    print("%-20s %-32s %6s %8s  %-19s %-17s %s"
          % ("LABEL", "FLAG", "k/n", "POOL", "95-%-BAND", "= SYSTEMS", "VERDICT"))
    print("-" * 134)
    for r in sorted(rows, key=lambda x: x.get("ts", "")):
        k, n, p = r.get("changed", 0), r.get("n", 0), r.get("pool", "")
        if p not in pools:
            pools[p] = pool_n(p)
        pn = pools[p]
        lo, hi, satz = urteil(k, n, pn)
        kurz = satz.split(" (")[0].split(":")[0]
        zaehl[kurz] = zaehl.get(kurz, 0) + 1
        print("%-20s %-32s %6s %8d  %5.1f %% .. %5.1f %%  %6.0f .. %6.0f  %s"
              % (str(r.get("label"))[:20], str(r.get("flag"))[:32],
                 "%d/%d" % (k, n), pn, 100 * lo, 100 * hi, lo * pn, hi * pn, satz))
    print("-" * 134)
    print("thresholds from the same source as the gate: sample >= %d, affected >= %.0f"
          % (MIN_LANDING, MIN_AFFECTED))
    for u in sorted(zaehl, key=lambda x: -zaehl[x]):
        print("  %-38s %d" % (u, zaehl[u]))
    return 0


if __name__ == "__main__":
    sys.exit(main())
