# source: COD 2026-05-21 (Crystallography Open Database, CC0; snapshot of the COD ids downloaded 2026-05-21, cleaned to one complete molecule per entry: 117427 metal-complex structures, 54216 organic structures)
# generator: delfin/weddell/tools/calibration/calibrate_core_p999.py --sample 40000 --seed 0 (files scanned: 40000)
# AUTO-GENERATED (n_files=40000).  p99.9 TAIL bands for the Weddell CORE
# bond + angle terms, used ONLY when DELFIN_CORE_P999=1 (byte-identical to the hand-tuned
# core when off).  A bond/angle beyond its band lies in the defective ~0.1% tail -> the eye
# fires (bad-refinement / disordered XRD OR a broken build).  BIDIRECTIONAL: bonds carry
# a stretch (too-long) AND a compress (too-short) band; angle dev covers sharp AND wide.
# Global fallback for pairs/buckets with < 200 clean observations.

GLOBAL_BOND_STRETCH_P999 = 0.0898
GLOBAL_BOND_COMPRESS_P999 = 0.2306
GLOBAL_ANGLE_DEV_P999 = 27.831

# (element_a, element_b) -> (stretch_p999, compress_p999)  [signed rel = (d-ideal)/ideal]
BOND_P999 = {
    ("C", "C"): (0.0695, 0.2094),  # n=850363  (p50 -0.083, p1 -0.128, p99 +0.023)
    ("C", "N"): (0.0712, 0.2414),  # n=157850  (p50 -0.075, p1 -0.227, p99 +0.029)
    ("C", "O"): (0.0912, 0.2353),  # n=87637  (p50 -0.110, p1 -0.212, p99 +0.038)
    ("C", "P"): (0.0667, 0.0832),  # n=42848  (p50 -0.000, p1 -0.042, p99 +0.042)
    ("C", "S"): (0.0875, 0.1591),  # n=17686  (p50 -0.025, p1 -0.111, p99 +0.036)
    ("C", "F"): (0.1930, 0.1512),  # n=16491  (p50 +0.007, p1 -0.082, p99 +0.063)
    ("C", "Si"): (0.0582, 0.0584),  # n=13649  (p50 +0.001, p1 -0.029, p99 +0.036)
    ("N", "N"): (0.0401, 0.2407),  # n=9128  (p50 -0.049, p1 -0.212, p99 +0.005)
    ("B", "B"): (0.1332, 0.0304),  # n=7799  (p50 +0.056, p1 +0.008, p99 +0.090)
    ("N", "O"): (0.0912, 0.2173),  # n=5367  (p50 -0.100, p1 -0.168, p99 +0.045)
    ("O", "P"): (0.0005, 0.1791),  # n=5084  (p50 -0.107, p1 -0.159, p99 -0.036)
    ("B", "C"): (0.1523, 0.0863),  # n=4639  (p50 +0.060, p1 -0.045, p99 +0.123)
    ("O", "S"): (-0.0042, 0.2269),  # n=3621  (p50 -0.154, p1 -0.185, p99 -0.094)
    ("B", "N"): (0.0909, 0.1262),  # n=2671  (p50 -0.005, p1 -0.100, p99 +0.053)
    ("C", "Cl"): (0.0766, 0.1233),  # n=2501  (p50 -0.024, p1 -0.054, p99 +0.014)
    ("N", "P"): (0.0403, 0.1523),  # n=1868  (p50 -0.074, p1 -0.138, p99 -0.010)
    ("N", "Si"): (0.1543, 0.0970),  # n=1754  (p50 -0.048, p1 -0.074, p99 +0.045)
    ("Br", "C"): (0.0739, 0.0815),  # n=1224  (p50 -0.033, p1 -0.061, p99 +0.035)
    ("O", "Si"): (0.0598, 0.1165),  # n=865  (p50 -0.080, p1 -0.108, p99 -0.021)
    ("C", "Se"): (0.1012, 0.1210),  # n=744  (p50 -0.020, p1 -0.096, p99 +0.029)
    ("B", "O"): (0.0872, 0.1268),  # n=583  (p50 -0.052, p1 -0.117, p99 +0.043)
    ("As", "C"): (0.0480, 0.0687),  # n=536  (p50 -0.005, p1 -0.057, p99 +0.042)
    ("N", "S"): (0.0086, 0.1338),  # n=503  (p50 -0.082, p1 -0.125, p99 -0.015)
    ("P", "S"): (0.0152, 0.1008),  # n=401  (p50 -0.055, p1 -0.096, p99 +0.007)
    ("Si", "Si"): (0.1073, -0.0401),  # n=324  (p50 +0.061, p1 +0.045, p99 +0.100)
    ("Cl", "O"): (-0.0879, 0.2347),  # n=279  (p50 -0.149, p1 -0.226, p99 -0.098)
    ("C", "I"): (0.0194, 0.1052),  # n=268  (p50 -0.025, p1 -0.053, p99 +0.005)
    ("B", "F"): (0.0589, 0.0601),  # n=218  (p50 -0.018, p1 -0.053, p99 +0.049)
}
# 28 pairs baked; all others -> (GLOBAL_BOND_STRETCH_P999, GLOBAL_BOND_COMPRESS_P999)

# hyb bucket -> p99.9 angle deviation (deg).  "2|<El>" = 2-coordinate <El> (VSEPR-aware);
# "3"/"4" = >=3 heavy neighbours (sp2/sp3 ideal).  Below the band = silent; above = fires.
ANGLE_P999 = {
    "3|C": 24.23,  # n=851075  (p50 2.6, p99 14.8, max 50.4)
    "2|C": 23.72,  # n=580876  (p50 1.3, p99 16.0, max 42.9)
    "4|C": 41.19,  # n=101513  (p50 1.8, p99 13.8, max 70.1)
    "3|N": 21.40,  # n=80256  (p50 6.7, p99 15.2, max 44.5)
    "2|N": 22.07,  # n=76017  (p50 2.5, p99 10.7, max 29.7)
    "3|P": 37.85,  # n=40102  (p50 16.2, p99 25.0, max 54.8)
    "4|Si": 38.67,  # n=23196  (p50 2.2, p99 13.0, max 70.5)
    "4|P": 39.43,  # n=14919  (p50 2.9, p99 26.3, max 68.3)
    "2|O": 49.08,  # n=13960  (p50 7.1, p99 29.7, max 63.7)
    "4|S": 36.90,  # n=6910  (p50 3.7, p99 13.1, max 37.7)
    "2|S": 47.88,  # n=4300  (p50 9.1, p99 22.3, max 53.7)
    "3|S": 58.98,  # n=1729  (p50 14.6, p99 30.4, max 59.9)
    "3|Si": 60.00,  # n=1523  (p50 13.0, p99 31.3, max 60.0)
    "2|P": 69.08,  # n=718  (p50 4.4, p99 15.1, max 69.1)
    "4|N": 37.10,  # n=687  (p50 1.3, p99 10.0, max 65.4)
    "3|As": 43.62,  # n=496  (p50 17.0, p99 30.9, max 43.9)
    "4|Cl": 23.94,  # n=402  (p50 1.0, p99 14.9, max 27.0)
    "4|As": 34.95,  # n=285  (p50 1.7, p99 32.7, max 35.4)
    "2|Se": 51.19,  # n=217  (p50 11.6, p99 47.0, max 51.5)
}
# 19 buckets baked; all others -> GLOBAL_ANGLE_DEV_P999
