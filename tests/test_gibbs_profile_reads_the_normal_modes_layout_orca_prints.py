"""``orca_text.normal_mode`` reads the NORMAL MODES table as ORCA 6 prints it.

ORCA 6.1 prints each block of the table as one row of column indices and
then 3N rows ``component  v1 .. v6`` -- no ``This is a block of N vectors``
line and no symmetry-label row. A reader keyed on that header returned no
column for every real output, so ``SpeciesRecord.imag_mode`` stayed empty
and the TS animation had nothing to displace along.

The table below is written for this test in the layout ORCA 6.1.1 prints
(two atoms, 6 modes per block, 3N = 6 rows); the numbers are invented.
"""

from __future__ import annotations

import pytest

from delfin.common.units import BOHR_TO_ANGSTROM
from delfin.gibbs_profile.orca_text import normal_mode

_TABLE = """\
-----------------------
VIBRATIONAL FREQUENCIES
-----------------------

   0:         0.00 cm**-1
   6:      -512.40 cm**-1 ***imaginary mode***

------------
NORMAL MODES
------------

These modes are the Cartesian displacements weighted by the diagonal matrix
M(i,i)=1/sqrt(m[i]) where m[i] is the mass of the displaced atom
Thus, these vectors are normalized but *not* orthogonal

                  0          1          2          3          4          5    
      0       0.000000   0.000000   0.000000   0.000000   0.000000   0.000000
      1       0.000000   0.000000   0.000000   0.000000   0.000000   0.000000
      2       0.000000   0.000000   0.000000   0.000000   0.000000   0.000000
      3       0.000000   0.000000   0.000000   0.000000   0.000000   0.000000
      4       0.000000   0.000000   0.000000   0.000000   0.000000   0.000000
      5       0.000000   0.000000   0.000000   0.000000   0.000000   0.000000
                  6          7    
      0      -0.700000   0.100000
      1       0.100000   0.200000
      2       0.000000   0.300000
      3       0.700000   0.400000
      4      -0.100000   0.500000
      5       0.000000   0.600000


-----------
IR SPECTRUM
-----------

 Mode   freq       eps      Int      T**2         TX        TY        TZ
          1          2          3
"""


def test_the_imaginary_column_is_read_from_orca_s_own_layout():
    vector = normal_mode(_TABLE, 6)
    assert vector is not None
    want = (-0.7, 0.1, 0.0, 0.7, -0.1, 0.0)
    assert vector == pytest.approx(tuple(v * BOHR_TO_ANGSTROM for v in want))


def test_a_column_of_the_second_block_is_not_taken_from_the_first():
    assert normal_mode(_TABLE, 7)[5] == pytest.approx(0.6 * BOHR_TO_ANGSTROM)


def test_an_integer_row_after_the_table_is_not_a_block():
    # the IR SPECTRUM legend row "1 2 3" sits after the table; mode 1 is
    # still the zero column of the first block, not an empty one.
    assert normal_mode(_TABLE, 1) == pytest.approx((0.0,) * 6)
    assert normal_mode(_TABLE, 9) is None
