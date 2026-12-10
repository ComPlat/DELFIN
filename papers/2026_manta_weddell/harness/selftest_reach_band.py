#!/usr/bin/env python
"""Self-test for the 95-% band of the range probe (loop.py, 31.08.2026).

OCCASION.  probeK3F2 reported "1/24 systems changed (4 %)".  The pre-registration
of k3funion215 compared those 4 % with its threshold of 11.9 %.  The full build
on all 215 gave 2/215 = 0.93 % -- a factor of 4.5 off.  The guard only warned at
ZERO hits; a small hit was printed as a plain percentage and looked like a
measurement.

WHAT THIS TEST SECURES.  (a) the Wilson arithmetic, (b) that the band holds the
value actually measured, (c) that the 100 threshold is applied ONLY to the
corpus -- on a 215-target pool it would read 46.5 %, and the comparison would be
a category error.  The first run of this test uncovered exactly that error.
"""
import os
import sys

# ONE version, not two.  `wilson` lives in reach_band.py; this self-test on
# 31.08 first checked its own copy -- the check_exists_first hook caught that
# when the tool was created.  Now the test secures EXACTLY the function the
# tool uses, and not a twin sister of it.
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from reach_band import wilson, urteil as _urteil_full   # noqa: E402

MIN_LANDING = 5000     # LOOP_MIN_LANDING_SAMPLE
MIN_AFFECTED = 100.0   # LOOP_MIN_LANDING_AFFECTED


def kurzform(lo, hi, pool, k=None, n=None):
    """Short form of the tool's verdicts, so the cases below stay readable.

    Calls the REAL branching from reach_band.py and maps its sentence onto a
    keyword -- the tool is thereby tested, not a likeness of it.
    """
    _, _, satz = _urteil_full(k, n, pool)
    if satz.startswith("ZIELPOOL"):
        return "ZIELPOOL"           # intra-class rate, no corpus statement
    if satz.startswith("NULL"):
        return "IM"                 # the null has its own, exact guard
    if satz.startswith("REICHWEITE"):
        return "UNTER"              # threshold under the band -> safely large enough
    if satz.startswith("GESICHERT ZU KLEIN"):
        return "UEBER"              # threshold over the band -> safely too small
    return "IM"                     # irresolvable


FAELLE = [
    (1, 24, 215, "ZIELPOOL",
     "der reale Fall probeK3F2.  KEIN Korpusurteil -- die 100er-Regel gilt am "
     "Korpus, auf 215 Systemen waere sie 46,5 % und nie erreichbar."),
    (1, 24, 6000, "IM",
     "dieselbe Sonde am Korpus: Band 44..1215 Systeme, die 100 liegen mittendrin "
     "-- die Sonde kann die Frage nicht beantworten."),
    (24, 24, 6000, "UNTER",
     "alle getroffen: Band ab 86 % = 5172 Systeme, weit ueber 100."),
    (1, 6000, 6000, "UEBER",
     "ein Treffer bei 6000 Ziehungen: Bandobergrenze 6 Systeme, gesichert zu klein."),
    (12, 24, 6000, "UNTER",
     "die Haelfte am Korpus: Band 1886..4114 Systeme.  Schon die UNTERgrenze "
     "liegt 19-fach ueber der Schwelle -- gesichert gross genug."),
    (0, 24, 6000, "IM",
     "null Treffer: Wilson-Band 0..13,8 % = 0..828, die 100 liegen drin.  "
     "⚠ loop.py betritt diesen Zweig bei k=0 GAR NICHT (Bedingung _chg+_only>0); "
     "dort ist die exakte einseitige Nullwarnung von 30-08 zustaendig, die mit "
     "1-0,05^(1/n) rechnet.  Der Fall steht hier nur, damit die Zustaendigkeits"
     "grenze zwischen beiden Waechtern festgeschrieben ist."),
]

ok = 0
for k, n, pool, erwartet, txt in FAELLE:
    lo, hi = wilson(k, n)
    got = kurzform(lo, hi, pool, k, n)
    treffer = (got == erwartet)
    ok += 1 if treffer else 0
    print("%s k=%-5d n=%-5d pool=%-5d band %5.1f%%..%5.1f%% = %6.0f..%6.0f  -> %-8s (expected %-8s)"
          % ("OK  " if treffer else "FAIL", k, n, pool, 100 * lo, 100 * hi,
             lo * pool, hi * pool, got, erwartet))
    print("       %s" % txt)

# The decisive single check: does the band from the PROBE hold the value the
# FULL BUILD later measured?  If not, the band is worthless.
lo, hi = wilson(1, 24)
wahr = 2.0 / 215.0
enth = lo <= wahr <= hi
print("\n%s band from 1/24 (%.1f..%.1f %%) holds the full-build value 2/215 = %.2f %%"
      % ("OK  " if enth else "FAIL", 100 * lo, 100 * hi, 100 * wahr))
ok += 1 if enth else 0

# And the cross-check: the point estimator alone would have misled.
punkt = 1.0 / 24.0
print("     (the point estimator alone said %.1f %% -- a factor of %.1f off)"
      % (100 * punkt, punkt / wahr))

print("\nSelf-test %d/%d" % (ok, len(FAELLE) + 1))
sys.exit(0 if ok == len(FAELLE) + 1 else 1)
