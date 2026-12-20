"""A chemistry consistency rule does not pass a derivation it cannot check.

Two inputs passed although the rule had nothing to judge them by:

* a ΔE_ST whose S1 and T1 sources name NO calculation came out ``ok`` with an
  empty ``calculation`` in its evidence -- "derived from one calculation" was
  then asserted about zero calculations;
* a derived property handed to ``rule_derived_from_one_method`` without the
  records it was derived from came out ``ok`` (``no_context``), while the same
  rule reports an ERROR when the context is there but lacks the calculation.

The core's own rule is fail-closed (``run_rule`` turns a crash into an
error); a rule that answers ``ok`` for "I could not look" is the same defect
one level up. The controls: a derivation that IS checkable still passes, and
a property with no derivation is still ``ok`` (nothing to be inconsistent).
"""

from __future__ import annotations


def _quantity(value, unit="eV"):
    from delfin.ontology.core.quantity import Quantity

    return Quantity(value, unit)


def _props(s1_calc, t1_calc):
    from delfin.ontology.domains.chemistry.model import Property

    s1 = Property(id="s1", property_kind="s1_energy", value=_quantity(3.0),
                  generated_by=s1_calc)
    t1 = Property(id="t1", property_kind="t1_energy", value=_quantity(2.8),
                  generated_by=t1_calc)
    gap = Property(id="gap", property_kind="delta_e_st", value=_quantity(0.2),
                   derived_from=("s1", "t1"), generated_by=s1_calc)
    return gap, {"s1": s1, "t1": t1}


def test_a_gap_whose_states_name_no_calculation_is_an_error():
    """Named input: S1 and T1 with an empty ``generated_by``."""
    from delfin.ontology.domains.chemistry.rules import (
        delta_e_st_from_one_calculation)

    gap, context = _props((), ())
    finding = delta_e_st_from_one_calculation(gap, context)
    assert finding.severity == "error", finding


def test_a_gap_from_one_calculation_still_passes():
    """Control: both states from ``calc-1``."""
    from delfin.ontology.domains.chemistry.rules import (
        delta_e_st_from_one_calculation)

    gap, context = _props(("calc-1",), ("calc-1",))
    finding = delta_e_st_from_one_calculation(gap, context)
    assert finding.severity == "ok", finding


def test_a_derivation_without_its_records_is_an_error():
    """Named input: a derived property and no context at all."""
    from delfin.ontology.domains.chemistry.rules import derived_from_one_method

    gap, _ = _props(("calc-1",), ("calc-1",))
    assert derived_from_one_method(gap, None).severity == "error"
    assert derived_from_one_method(gap, {}).severity == "error"


def test_a_property_with_no_derivation_is_still_ok():
    """Control: nothing derived, nothing to be inconsistent."""
    from delfin.ontology.domains.chemistry.model import Property
    from delfin.ontology.domains.chemistry.rules import derived_from_one_method

    plain = Property(id="e", property_kind="s1_energy", value=_quantity(3.0))
    assert derived_from_one_method(plain, None).severity == "ok"
