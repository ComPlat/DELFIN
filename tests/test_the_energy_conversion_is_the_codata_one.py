"""The energy conversions are one value, and it is the CODATA one.

Input: the constants in ``delfin.common.units`` and the number
``results_overview`` converts a scan energy with.

Output: the LITERAL CODATA 2018 values, written out here, and the ratio
between the module's factors. A test that compared the module with itself
(the circular case this file replaces) would pass whatever the constant
was; these numbers are external to the code.

Why a test for a constant: this module exists because one Hartree-to-kJ/mol
conversion appeared as 2625.499638 and as 2625.499639479947 in a single
package, and ``delfin_collector`` held a third. A factor that is merely
close looks like a chemical result when two columns are subtracted, so the
value itself is the thing to pin -- and a wrong factor must turn a test red
rather than sit quietly in a table.
"""

from __future__ import annotations

import pytest

from delfin.common import units


#: CODATA 2018, to the digits these are used at. Written out, not imported:
#: importing would only compare the module with itself.
CODATA_HARTREE_KJ_MOL = 2625.4996394799
CODATA_HARTREE_KCAL_MOL = 627.5094740631
CODATA_HARTREE_EV = 27.211386245988
EXACT_CAL_TO_JOULE = 4.184


def test_the_hartree_factors_are_the_codata_ones():
    """Each factor to 1e-9 relative -- far tighter than any displayed digit."""
    assert units.HARTREE_TO_KJ_MOL == pytest.approx(CODATA_HARTREE_KJ_MOL,
                                                    rel=1e-9)
    assert units.HARTREE_TO_KCAL_MOL == pytest.approx(CODATA_HARTREE_KCAL_MOL,
                                                      rel=1e-9)
    assert units.HARTREE_TO_EV == pytest.approx(CODATA_HARTREE_EV, rel=1e-9)


def test_the_calorie_is_the_thermochemical_one():
    """4.184 J exactly, by definition -- not the 4.1868 International Table one.

    The ratio of the two Hartree factors IS this number, so a factor changed
    on one side alone shows up here even if both still look plausible.
    """
    assert units.KCAL_TO_KJ == EXACT_CAL_TO_JOULE
    assert (units.HARTREE_TO_KJ_MOL / units.HARTREE_TO_KCAL_MOL
            == pytest.approx(EXACT_CAL_TO_JOULE, rel=1e-12))
    # A round trip returns the number it started from.
    for value in (0.0, 1.0, -12.345, 2625.5):
        assert units.kj_to_kcal(units.kcal_to_kj(value)) == pytest.approx(
            value, rel=1e-12)


def test_the_scan_energy_in_the_overview_is_that_same_factor():
    """``results_overview`` converts with the shared value, not a local copy.

    An identity check, so a second constant reintroduced at the top of the
    module fails here rather than drifting by 5e-7.
    """
    from delfin.analysis import results_overview as ro

    assert ro.HARTREE_KJ_MOL == units.HARTREE_TO_KJ_MOL


def test_a_delta_converted_by_the_module_matches_the_literal_number():
    """One Hartree of difference, converted: the literal kJ/mol and kcal/mol.

    This is the assertion a changed factor breaks: 1 Eh is 2625.4996 kJ/mol,
    and a table cell that said anything else would be wrong in the third
    digit a chemist reads.
    """
    from delfin.analysis import results_overview as ro

    assert units.hartree_to_kj_mol(1.0) == pytest.approx(2625.4996, abs=1e-4)
    assert units.hartree_to_kcal_mol(1.0) == pytest.approx(627.5095, abs=1e-4)
    # And the overview's own conversion of a real scan delta.
    delta_hartree = -0.001234
    expected_kj = delta_hartree * CODATA_HARTREE_KJ_MOL
    assert (delta_hartree * ro.HARTREE_KJ_MOL) == pytest.approx(expected_kj,
                                                                rel=1e-9)
