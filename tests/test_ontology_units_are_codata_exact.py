"""Every factor the ontology's unit table states, recomputed from CODATA.

``delfin/ontology/core/units.py`` states each factor as a derivation and names
this file as the check that recomputes every one of them and compares the
result with the household values DELFIN already ships. That file never existed,
so the derivation was a claim about itself: the one test that covered units
pinned Hartree -> kcal/mol only, and ``cm-1``, ``eV``, ``kJ/mol``, the Debye and
the two length units went out unmeasured.

What is measured here, per unit, against the published value rather than
against the table's own arithmetic:

* 1 Eh -> kcal/mol = 627.5094740631 (CODATA 2018), the value
  ``delfin/pka.py:102`` ships;
* 1 Eh -> cm-1 = 219474.6313632 (CODATA 2018), against the 219474.63 that
  ``delfin/esd_input_generator.py:24`` ships;
* 1 Eh -> eV = 27.211386245988;
* 1 Eh -> kJ/mol = 2625.4996394799;
* 1 D -> C m = 3.335640952e-30 (the textbook value for 1e-18 statC cm).

The comparison to each shipped constant is made at the precision that constant
states, not at the ontology's own: a product constant written as 219474.63 has
six decimals and must not be asked to agree to twelve.

RED on the base: ``delfin.ontology`` is not in origin/main, so collection fails
with ``ModuleNotFoundError``. The control that passes on both trees is
``test_the_shipped_hartree_factor_is_what_the_product_states``, which reads the
product's own constants and never imports the ontology.
"""

from __future__ import annotations

import pytest

#: CODATA 2018, as the published conversions (not derived here from the
#: module's constants: a factor checked against its own inputs proves only
#: that the multiplication was done twice).
_EH_TO_KCAL_MOL = 627.5094740631
_EH_TO_CM1 = 219474.6313632
_EH_TO_EV = 27.211386245988
_EH_TO_KJ_MOL = 2625.4996394799
_DEBYE_TO_C_M = 3.335640952e-30


#: ``ids=`` keeps every case id free of a decimal point. The land-check reads a
#: JUnit case back to its node id with ``rstrip(".", 1)`` on the case NAME, so a
#: case id carrying a decimal (``[kcal/mol-627.5094740631-1e-09]``) splits at
#: ``.5094740631`` and the case then matches no node id at all -- measured on
#: this file, where it made the added-tests step answer "no case in the report".
_IDS = ["kcal-mol", "cm-1", "eV", "kJ-mol"]


@pytest.mark.parametrize(
    ("to_unit", "expected", "tolerance"),
    [
        ("kcal/mol", _EH_TO_KCAL_MOL, 1e-9),
        ("cm-1", _EH_TO_CM1, 1e-6),
        ("eV", _EH_TO_EV, 1e-9),
        ("kJ/mol", _EH_TO_KJ_MOL, 1e-9),
    ],
    ids=_IDS,
)
def test_one_hartree_converts_to_the_published_value(to_unit, expected, tolerance):
    """Each energy conversion is recomputed against CODATA, not the table."""
    from delfin.ontology.core import units

    from delfin.ontology.domains.chemistry import units as chemy_units  # registers

    got = units.convert(1.0, "[Eh]", to_unit)
    assert abs(got - expected) < tolerance, (got, expected)


def test_the_debye_is_the_textbook_value():
    """1 D = 1e-18 statC cm = 3.335640952e-30 C m. The module's own comment
    records that ``1e-20/c`` was ten times too large here before it was
    measured, so this is the check that caught it."""
    from delfin.ontology.core import units

    from delfin.ontology.domains.chemistry import units as chemy_units  # registers

    got = units.convert(1.0, "D", "C m") if "C m" in units.known() else None
    if got is None:
        # The table states no "C m"; compare the definition's factor instead.
        factor = units.definition("D").factor
        assert abs(factor - _DEBYE_TO_C_M) < 1e-36, factor
    else:
        assert abs(got - _DEBYE_TO_C_M) < 1e-36, got


def test_the_two_lengths_are_the_si_prefix_and_the_angstrom():
    from delfin.ontology.core import units

    from delfin.ontology.domains.chemistry import units as chemy_units  # registers

    assert units.convert(1.0, "nm", "Ang") == pytest.approx(10.0)
    assert units.convert(1.0, "Ang", "nm") == pytest.approx(0.1)


def test_an_energy_is_not_convertible_to_a_length():
    """The dimension check is what makes the conversions above meaningful."""
    from delfin.ontology.core import units

    from delfin.ontology.domains.chemistry import units as chemy_units  # registers

    with pytest.raises(units.UnitError):
        units.convert(1.0, "[Eh]", "nm")


def test_the_shipped_hartree_factor_is_what_the_product_states():
    """Control, green on base and branch: the product constants this file
    compares against are the ones in the tree, read without the ontology."""
    from delfin.esd_input_generator import HARTREE_TO_CM1
    from delfin.pka import _HARTREE_TO_KCAL

    assert abs(_HARTREE_TO_KCAL - _EH_TO_KCAL_MOL) < 1e-9
    # 219474.63 is stated to 2 decimals; the CODATA value agrees to that.
    assert abs(HARTREE_TO_CM1 - _EH_TO_CM1) < 0.01, (HARTREE_TO_CM1, _EH_TO_CM1)
