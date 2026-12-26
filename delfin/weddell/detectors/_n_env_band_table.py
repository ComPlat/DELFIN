"""Pyramidality ceiling of a three-coordinate N per chemical environment class (generated).

Read through the crystal-tables register as ``n_environment.N_ENV_CEILING`` (switch
WEDDELL2_SP2N); the classes, their precedence and the parent chain are in ``n_environment``."""
# source: COD 2026-05-21 (Crystallography Open Database, CC0; clean_v2 metal-complex structures, ids ending in 0 left out)
# generator: delfin/weddell/tools/calibration/n_env_bands.py --confidence 0.95 --top 3 --exclude-suffix 0 (structures: 105691)
# AUTO-GENERATED from 105691 crystal structures: per class key, the upper confidence bound
# of the p99.9 over the crystals carrying the key of the largest Walsh angle (deg) among their
# three-coordinate N of the key; a key too small for the bound is left out and reads its parent.
# key: crystals, nitrogens, and over the crystals: median and p99.9 of the largest Walsh angle,
# median angle sum of that N (deg)
#   @partial         crystals  16238  N   30129  p50   2.1  p99.9  19.0  sum p50  359.6
#   @planar          crystals  59662  N  180472  p50   1.8  p99.9  14.9  sum p50  359.7
#   @pyramidal       crystals   4376  N    7229  p50  14.5  p99.9  23.5  sum p50  339.9  (too few for the bound: reads its parent)
#   @strained        crystals    477  N     722  p50   3.8  p99.9  27.6  sum p50  351.3  (too few for the bound: reads its parent)
#   amide            crystals   7239  N   14684  p50   0.9  p99.9  15.9  sum p50  359.9
#   amide.H          crystals   3328  N    6605  p50   0.0  p99.9  15.9  sum p50  360.0  (too few for the bound: reads its parent; 2 above it)
#   amide.M          crystals   1817  N    3360  p50   2.1  p99.9  14.7  sum p50  359.6  (too few for the bound: reads its parent; 0 above it)
#   amide.MH         crystals     95  N     196  p50   0.0  p99.9  14.3  sum p50  360.0  (too few for the bound: reads its parent; 0 above it)
#   amidine          crystals   4111  N    8377  p50   2.1  p99.9  18.6  sum p50  359.6  (too few for the bound: reads its parent; 0 above it)
#   amidine.H        crystals   1651  N    2643  p50   0.0  p99.9  18.8  sum p50  360.0  (too few for the bound: reads its parent; 0 above it)
#   amidine.M        crystals   1576  N    3497  p50   3.1  p99.9  18.5  sum p50  359.0  (too few for the bound: reads its parent; 0 above it)
#   amidine.MH       crystals     49  N      53  p50   0.0  p99.9  16.4  sum p50  360.0  (too few for the bound: reads its parent; 0 above it)
#   amine            crystals   2703  N    4581  p50  16.4  p99.9  22.9  sum p50  334.4  (too few for the bound: reads its parent)
#   amine.H          crystals    222  N     270  p50  17.2  p99.9  22.9  sum p50  329.2  (too few for the bound: reads its parent)
#   amine.M          crystals   1054  N    1811  p50   3.6  p99.9  21.0  sum p50  358.7  (too few for the bound: reads its parent)
#   amine.MH         crystals    197  N     233  p50  16.5  p99.9  20.7  sum p50  328.0  (too few for the bound: reads its parent)
#   aniline          crystals   5177  N    7740  p50   2.2  p99.9  18.9  sum p50  359.5  (too few for the bound: reads its parent; 1 above it)
#   aniline.H        crystals    796  N    1106  p50   0.0  p99.9  19.0  sum p50  360.0  (too few for the bound: reads its parent; 0 above it)
#   aniline.M        crystals   2787  N    4313  p50   2.0  p99.9  17.5  sum p50  359.6  (too few for the bound: reads its parent; 1 above it)
#   aniline.MH       crystals    289  N     350  p50   0.0  p99.9  16.0  sum p50  360.0  (too few for the bound: reads its parent; 0 above it)
#   aromatic         crystals  46675  N  137292  p50   1.8  p99.9  14.5  sum p50  359.7
#   aromatic.H       crystals   3617  N    6324  p50   0.0  p99.9  12.2  sum p50  360.0  (too few for the bound: reads its parent; 1 above it)
#   aromatic.M       crystals  40065  N   93784  p50   1.7  p99.9  14.4  sum p50  359.7
#   boryl            crystals    170  N     240  p50   1.6  p99.9   9.5  sum p50  359.8  (too few for the bound: reads its parent; 0 above it)
#   boryl.H          crystals      9  N      11  p50   0.0  p99.9   0.1  sum p50  360.0  (too few for the bound: reads its parent; 0 above it)
#   boryl.M          crystals     28  N      44  p50   3.9  p99.9   8.7  sum p50  358.5  (too few for the bound: reads its parent; 0 above it)
#   boryl.MH         crystals      3  N       3  p50   4.7  p99.9   4.7  sum p50  357.3  (too few for the bound: reads its parent; 0 above it)
#   enamine          crystals   6151  N    9714  p50   1.6  p99.9  18.8  sum p50  359.8  (too few for the bound: reads its parent; 4 above it)
#   enamine.H        crystals    287  N     398  p50   0.0  p99.9  20.0  sum p50  360.0  (too few for the bound: reads its parent; 2 above it)
#   enamine.M        crystals   4413  N    6532  p50   1.4  p99.9  16.5  sum p50  359.8  (too few for the bound: reads its parent; 2 above it)
#   enamine.MH       crystals     48  N      57  p50   0.1  p99.9  16.3  sum p50  360.0  (too few for the bound: reads its parent; 0 above it)
#   heavy            crystals   2334  N    4298  p50   3.3  p99.9  21.0  sum p50  359.0  (too few for the bound: reads its parent; 4 above it)
#   heavy.H          crystals    134  N     209  p50   0.1  p99.9  14.3  sum p50  360.0  (too few for the bound: reads its parent; 0 above it)
#   heavy.M          crystals   1351  N    2278  p50   2.6  p99.9  19.0  sum p50  359.3  (too few for the bound: reads its parent; 1 above it)
#   heavy.MH         crystals     29  N      52  p50   3.6  p99.9  14.7  sum p50  358.1  (too few for the bound: reads its parent; 0 above it)
#   hetero           crystals    169  N     220  p50  15.1  p99.9  22.4  sum p50  338.7  (too few for the bound: reads its parent)
#   hetero.H         crystals     24  N      32  p50  17.8  p99.9  20.8  sum p50  328.3  (too few for the bound: reads its parent)
#   hetero.M         crystals     37  N      40  p50   1.2  p99.9  16.0  sum p50  359.8  (too few for the bound: reads its parent)
#   hetero.MH        crystals     21  N      22  p50   1.5  p99.9  16.0  sum p50  359.4  (too few for the bound: reads its parent)
#   imine            crystals  14107  N   24225  p50   1.5  p99.9  13.6  sum p50  359.8
#   imine.H          crystals    456  N     629  p50   0.0  p99.9  11.1  sum p50  360.0  (too few for the bound: reads its parent; 1 above it)
#   imine.M          crystals  13223  N   22903  p50   1.5  p99.9  12.2  sum p50  359.8
#   imine.MH         crystals    563  N     766  p50   0.0  p99.9  11.0  sum p50  360.0  (too few for the bound: reads its parent; 1 above it)
#   nitro            crystals   2504  N    4031  p50   0.4  p99.9  11.6  sum p50  360.0  (too few for the bound: reads its parent; 2 above it)
#   nitro.M          crystals    101  N     142  p50   0.6  p99.9   3.1  sum p50  360.0  (too few for the bound: reads its parent; 0 above it)
#   phosphoryl       crystals    198  N     442  p50   5.7  p99.9  15.2  sum p50  357.0  (too few for the bound: reads its parent)
#   phosphoryl.H     crystals     53  N     103  p50   0.0  p99.9  12.7  sum p50  360.0  (too few for the bound: reads its parent)
#   phosphoryl.M     crystals     33  N      51  p50   4.3  p99.9  15.2  sum p50  358.2  (too few for the bound: reads its parent)
#   ring3            crystals     56  N      81  p50   4.5  p99.9  23.5  sum p50  357.9  (too few for the bound: reads its parent)
#   ring3.H          crystals      1  N       1  p50   0.1  p99.9   0.1  sum p50  360.0  (too few for the bound: reads its parent)
#   ring3.M          crystals      8  N      10  p50   2.8  p99.9   4.7  sum p50  359.1  (too few for the bound: reads its parent)
#   side_on          crystals    421  N     641  p50   3.8  p99.9  27.6  sum p50  345.2  (too few for the bound: reads its parent)
#   side_on.M        crystals    421  N     641  p50   3.8  p99.9  27.6  sum p50  345.2  (too few for the bound: reads its parent)
#   side_on.MH       crystals      9  N      11  p50  21.3  p99.9  23.1  sum p50  294.6  (too few for the bound: reads its parent)
#   sulfonamide      crystals    487  N     669  p50   5.7  p99.9  18.2  sum p50  357.0  (too few for the bound: reads its parent)
#   sulfonamide.H    crystals     78  N      85  p50   6.5  p99.9  18.2  sum p50  355.5  (too few for the bound: reads its parent)
#   sulfonamide.M    crystals    300  N     422  p50   5.0  p99.9  16.8  sum p50  357.5  (too few for the bound: reads its parent)
#   sulfonamide.MH   crystals     16  N      17  p50   1.0  p99.9  14.5  sum p50  359.9  (too few for the bound: reads its parent)
#   twisted          crystals    924  N    1317  p50  14.0  p99.9  25.5  sum p50  341.3  (too few for the bound: reads its parent)
#   twisted.H        crystals    165  N     189  p50  16.1  p99.9  22.3  sum p50  333.5  (too few for the bound: reads its parent)
#   twisted.M        crystals    423  N     666  p50   4.3  p99.9  20.0  sum p50  358.3  (too few for the bound: reads its parent)
#   twisted.MH       crystals     32  N      34  p50  14.8  p99.9  17.3  sum p50  334.9  (too few for the bound: reads its parent)
N_ENV_CEILING_DEFAULT = {
    "@partial": 19.7,
    "@planar": 15.8,
    "amide": 18.1,
    "aromatic": 15.1,
    "aromatic.M": 15.1,
    "imine": 15.8,
    "imine.M": 14.9,
}
