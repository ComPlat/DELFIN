#!/usr/bin/env python3
"""W1b probe 4: verify the small-n floor rule of the fixed detector against the shipped tables.
Expectation: resolved bands keep lo-pad; small-n bands return the pair absolute floor - pad.
Read-only over the detector + shipped tables (no crystal data)."""
import os

os.environ["WEDDELL_CALIBRATION_DIR"] = __import__("delfin.weddell._config", fromlist=["shipped_calibration_dir"]).shipped_calibration_dir()

from delfin.weddell.detectors import too_short_bond_w1 as W1

print(f"FLOOR_PAD={W1.FLOOR_PAD}  SMALL_N_BANDS={W1.SMALL_N_BANDS}")
print(f"{'case':<22} {'floor':>8}   expected source")
# resolved organic band (n=35516) -> band lo - pad
print(f"{'C-C ar (resolved)':<22} {W1.organic_floor('C','C','ar'):8.3f}   lo 1.299 - pad")
# resolved organic band (n=27648) -> band lo - pad
print(f"{'C-C 1 (resolved)':<22} {W1.organic_floor('C','C','1'):8.3f}   lo 1.325 - pad")
# small-n bands -> pair absolute floor - pad
cases = [
    ("C-N 3 (nitrile, n=166)", W1.organic_floor("C", "N", "3"), "pair (C,N) 1.103 - pad"),
    ("O-P 1 (P-O-, n=32)", W1.organic_floor("O", "P", "1"), "pair (O,P) 1.409 - pad"),
    ("O-P 2 (P=O, n=50)", W1.organic_floor("O", "P", "2"), "pair (O,P) 1.409 - pad"),
    ("N-N 1 (hydrazine, n=56)", W1.organic_floor("N", "N", "1"), "pair (N,N) 1.090 - pad"),
    ("N-S 1 (sulfonamide, n=312)", W1.organic_floor("N", "S", "1"), "pair (N,S) 1.445 - pad"),
    ("B-C 1 (boronate, n=56)", W1.organic_floor("B", "C", "1"), "pair (B,C) 1.418 - pad"),
]
for label, fl, exp in cases:
    print(f"{label:<22} {fl:8.3f}   {exp}")
# M-L: resolved Fe-O sigma (n=6486) -> band lo - pad (no pair floor for metals)
print(f"{'Fe-O sigma (n=6486)':<22} {W1.ml_floor('Fe','O','sigma'):8.3f}   lo 1.781 - pad")
print(f"{'Ni-N sigma (n=14450)':<22} {W1.ml_floor('Ni','N','sigma'):8.3f}   lo 1.639 - pad")
# element-order independence
assert W1.organic_floor("N", "C", "3") == W1.organic_floor("C", "N", "3")
print("element order independence: OK")
