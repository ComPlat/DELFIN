"""The deltaSCF ALPHACONF derived from a TD-DFT excitation is that one excitation.

ORCA reads ALPHACONF as the frontier occupations from the hole upwards:
"HOMO-1/LUMO -> 0,1,1", "HOMO/LUMO+1 -> 0,0,1"; everything below the list
is occupied, everything above it empty.  HOMO-n -> LUMO+m is therefore
[0] + [1]*n + [0]*m + [1].  The writer built [0]*(m+1) + [1]*(n+1), which
agrees only when n == 0 or m == 0: for HOMO-1 -> LUMO+1 it gave 0,0,1,1, a
double excitation (holes in HOMO-1 and HOMO, electrons in LUMO and LUMO+1).
"""

from __future__ import annotations

from pathlib import Path

import pytest

from delfin.esd_input_generator import _parse_tddft_and_derive_deltascf

_S0_OUT = """\
ORBITAL ENERGIES
----------------

  NO   OCC          E(Eh)            E(eV)
   0   2.0000     -20.000000      -544.2277
   1   2.0000      -1.300000       -35.3748
   2   2.0000      -0.700000       -19.0480
   3   2.0000      -0.600000       -16.3268
   4   2.0000      -0.500000       -13.6057
   5   2.0000      -0.400000       -10.8846
   6   0.0000       0.100000         2.7211
   7   0.0000       0.200000         5.4423
   8   0.0000       0.300000         8.1634

-----------------------------
TD-DFT EXCITED STATES (SINGLETS)
-----------------------------

STATE  1:  E=   0.150000 au      4.082 eV
     5a ->   6a  :     0.950000 (c= -0.97467943)

STATE  2:  E=   0.200000 au      5.442 eV
     4a ->   6a  :     0.950000 (c= -0.97467943)

STATE  3:  E=   0.250000 au      6.803 eV
     5a ->   7a  :     0.950000 (c= -0.97467943)

STATE  4:  E=   0.300000 au      8.163 eV
     4a ->   7a  :     0.950000 (c= -0.97467943)

STATE  5:  E=   0.350000 au      9.524 eV
     3a ->   8a  :     0.950000 (c= -0.97467943)

"""


@pytest.mark.parametrize(
    "state, expected",
    [
        ("S1", "0,1"),        # HOMO   -> LUMO
        ("S2", "0,1,1"),      # HOMO-1 -> LUMO     (manual example)
        ("S3", "0,0,1"),      # HOMO   -> LUMO+1   (manual example)
        ("S4", "0,1,0,1"),    # HOMO-1 -> LUMO+1
        ("S5", "0,1,1,0,0,1"),  # HOMO-2 -> LUMO+2
    ],
)
def test_alphaconf_is_the_single_excitation(tmp_path: Path, state, expected):
    out = tmp_path / "S0.out"
    out.write_text(_S0_OUT, encoding="utf-8")
    assert _parse_tddft_and_derive_deltascf(out, state) == (expected, "0")

