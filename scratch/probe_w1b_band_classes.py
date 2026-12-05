#!/usr/bin/env python3
"""W1b probe 1: dump the shipped band entries behind every flag class the coordinator
calibration found at FLOOR_PAD 0.00.  Read-only over the shipped prior tables."""
import json

ORG = json.load(open("delfin/weddell/calibration/_org_bond_prior.json")).get("pair", {})
ML = json.load(open("delfin/weddell/calibration/_ml_prior.json")).get("pair", {})


def show_org(keys):
    print(f"{'org key':<12} -> (mu, lo, hi, n)")
    for k in keys:
        print(f"  {k:<10} -> {ORG.get(k, 'MISSING')}")


def show_ml(keys):
    print(f"\n{'ml key':<16} -> (mu, lo, hi, n)")
    for k in keys:
        print(f"  {k:<14} -> {ML.get(k, 'MISSING')}")


print("=== flag classes from the coordinator calibration (173 crystals) ===")
show_org([
    "C|C|ar", "C|C|1", "C|C|2",
    "C|N|3", "C|N|2", "C|N|1",
    "N|P|1", "O|P|1", "O|P|2", "P|P|1",
    "N|N|1", "N|N|2", "N|N|3", "N|N|ar",
    "N|S|1", "N|S|2",
    "B|C|1", "B|C|2",
    "C|O|1", "C|O|2", "C|N|ar", "C|C|3",
])
show_ml([
    "Fe|O|sigma", "Fe|O|me",
    "O|Fe|sigma", "O|Fe|me",
])

print("\n=== all shipped org bands, sorted by lo (the narrowest low edges first) ===")
rows = []
for k, (mu, lo, hi, n) in ORG.items():
    rows.append((lo, mu, hi, n, k))
for lo, mu, hi, n, k in sorted(rows):
    print(f"  {k:<10} mu={mu:.3f} lo={lo:.3f} hi={hi:.3f} n={n}  (mu-lo={mu-lo:.3f})")

print(f"\ntotal org bands: {len(ORG)}")
print(f"total ml bands:   {len(ML)}")
