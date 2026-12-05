#!/usr/bin/env python3
"""W1b probe 3: confirm the band stats that the existing W1 tests and the new M-L test rely on,
and check which flagged / test bands are small-n (lo = sample min).  Read-only."""
import json

ORG = json.load(open("delfin/weddell/calibration/_org_bond_prior.json")).get("pair", {})
ML = json.load(open("delfin/weddell/calibration/_ml_prior.json")).get("pair", {})


def line(label, key, tab):
    v = tab.get(key)
    if v is None:
        print(f"  {label:<22} {key:<14} MISSING")
        return
    mu, lo, hi, n = (float(v[0]), float(v[1]), float(v[2]), int(v[3]))
    tag = "SMALL-n (lo=sample min)" if n < 1000 else "resolved"
    print(f"  {label:<22} {key:<14} mu={mu:.3f} lo={lo:.3f} hi={hi:.3f} n={n:<6} mu-lo={mu-lo:.3f} [{tag}]")


print("=== flagged organic classes (n<1000 -> lo is the sample min) ===")
for lab, k in [("C-Car", "C|C|ar"), ("P-O1", "O|P|1"), ("N-N1", "N|N|1"),
               ("C-N3 (nitrile)", "C|N|3"), ("S-N1", "N|S|1"), ("P-O2 (P=O)", "O|P|2"),
               ("B-C1", "B|C|1")]:
    line(lab, k, ORG)

print("\n=== flagged M-L class ===")
for lab, k in [("Fe-O sigma", "Fe|O|sigma"), ("Fe-O me", "Fe|O|me")]:
    line(lab, k, ML)

print("\n=== bands the EXISTING W1 tests rely on (must keep working) ===")
line("C-C1 (CCO test)", "C|C|1", ORG)
line("Ni-N sigma (ML tests)", "Ni|N|sigma", ML)
line("Ni-N me", "Ni|N|me", ML)
# find which Ni-N key actually exists
print("  Ni-N-ish keys in ML table:")
for k in ML:
    if k.startswith("Ni|N") or k.startswith("N|Ni"):
        mu, lo, hi, n = (float(ML[k][0]), float(ML[k][1]), float(ML[k][2]), int(ML[k][3]))
        print(f"    {k:<14} mu={mu:.3f} lo={lo:.3f} hi={hi:.3f} n={n} mu-lo={mu-lo:.3f}")

print("\n=== small-n fraction of ALL shipped bands (how widespread the degeneracy is) ===")
def smalln_frac(tab):
    tot = len(tab)
    small = sum(1 for v in tab.values() if int(v[3]) < 1000)
    return small, tot
so, to = smalln_frac(ORG)
sm, tm = smalln_frac(ML)
print(f"  org: {so}/{to} bands small-n   ml: {sm}/{tm} bands small-n")
