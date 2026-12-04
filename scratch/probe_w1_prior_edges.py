#!/usr/bin/env python
"""Ground the W1 too-short-bond floors in the shipped WEDDELL statistics.

The task requires that a 0.35 A shortening of a TYPICAL (median) C-C, C-N, C-O
and M-L bond is FOUND.  For a per-(pair, order) band (mu, lo, hi, n) the natural
too-short floor is the low edge `lo` (p0.5 of the clean-crystal population).  A
typical (median) bond shortened by 0.35 A is at mu - 0.35, which is below `lo`
iff mu - lo > 0.35.  This probe checks that inequality for the key pairs and
reports where it fails (those pairs would need a floor below `lo`).

Read-only: reads the shipped calibration JSONs, prints a table.  No crystal data.
"""
from __future__ import annotations

import json
import os
import sys

sys.path.insert(0, os.path.abspath(os.path.join(os.path.dirname(__file__), "..")))

from delfin.weddell import _config  # noqa: E402

SHORTEN = 0.35


def _load(name):
    path = _config.calibration_file(name)
    if path is None or not os.path.exists(path):
        return {}
    try:
        return json.load(open(path)).get("pair", {})
    except Exception:
        return {}


def main():
    org = _load("_org_bond_prior.json")
    ml = _load("_ml_prior.json")
    print("org pairs: %d   ml pairs: %d" % (len(org), len(ml)))
    print(f"\n=== organic (pair|order) -> mu, lo, mu-lo, caught?(mu-0.35 < lo) ===")
    focus = ["C|C|1", "C|C|2", "C|C|ar", "C|C|3", "C|N|1", "C|N|2", "C|N|ar",
             "C|O|1", "C|O|2", "C|O|ar", "N|N|1", "N|O|1", "C|S|1", "C|F|1",
             "C|Cl|1", "C|P|1"]
    for k in focus:
        if k not in org:
            print(f"  {k:<10}  (absent)")
            continue
        mu, lo, hi, n = org[k]
        caught = (mu - SHORTEN) < lo
        print(f"  {k:<10}  mu={mu:.3f} lo={lo:.3f} mu-lo={mu-lo:.3f}  "
              f"mu-0.35={mu-SHORTEN:.3f} < lo={lo:.3f}? {caught}   n={n}")

    print("\n=== M-L (M|L|kind) -> mu, lo, hi, mu-lo, mu-mu/... (n) ===")
    # representative dative / sigma M-L and terminal M=E
    want = {("Cu", "O"), ("Cu", "N"), ("Ni", "N"), ("Ni", "O"), ("Co", "N"),
            ("Co", "C"), ("Fe", "C"), ("Fe", "N"), ("Zn", "N"), ("Pd", "N"),
            ("Mn", "N"), ("Cr", "N"), ("Mo", "O"), ("W", "O"), ("Re", "N"),
            ("Ru", "O"), ("Os", "O"), ("V", "O"), ("Tc", "O"), ("Mn", "O")}
    def key_of(M, L, kind):
        return f"{M}|{L}|{kind}"
    for (M, L) in sorted(want):
        for kind in ("sigma", "me"):
            k = key_of(M, L, kind)
            if k not in ml:
                continue
            mu, lo, hi, n = ml[k]
            caught = (mu - SHORTEN) < lo
            print(f"  {k:<12}  mu={mu:.3f} lo={lo:.3f} hi={hi:.3f} mu-lo={mu-lo:.3f} "
                  f"mu-0.35={mu-SHORTEN:.3f}<lo? {caught}   n={n}")

    # how many M-L pairs have median-0.35 < lo (i.e. the 0.35 shortening of the median is caught)
    n_tot = n_caught = 0
    for v in ml.values():
        mu, lo, hi, n = v
        n_tot += 1
        if (mu - SHORTEN) < lo:
            n_caught += 1
    print(f"\nM-L pairs where median-0.35 < lo : {n_caught}/{n_tot}")


if __name__ == "__main__":
    main()
