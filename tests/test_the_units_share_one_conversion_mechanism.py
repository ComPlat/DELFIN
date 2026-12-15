"""One conversion mechanism for two unit tables that must stay two tables.

``delfin/lab/units.py`` is the lab safety kernel's closed table: a setpoint
or a reading, and a symbol it does not list is refused.  ``delfin/ontology/
core/units.py`` is the SI mechanism a :class:`Quantity` is registered under,
and a domain adds its codes to it. The two are different on purpose -- ``K``
is the lab's degC-based reading but the ontology's SI base, ``g`` is a base
unit in one and 1e-3 kg in the other, and the lab refuses ``C`` and ``m``
where the ontology reads coulomb and metre. Merging the tables would change
what a number MEANS, which is the defect both exist to prevent.

What is genuinely duplicated is the arithmetic: ``base = value * factor +
offset`` then ``(base - to_offset) / to_factor``, written out twice. This
file pins the one implementation (``delfin.common.units.affine``) against
both tables: every pair of same-dimension symbols each table accepts must
give the same float it gave before, and a cross-dimension pair must still be
refused by each table, in its own vocabulary.

RED on the base for four of the six tests here: ``delfin.common.units.affine``
does not exist there, so the import of it fails and no number is compared. The
two that stay GREEN on the base are the never-worse side of the pair -- each
table still refuses a cross-dimension conversion and the two tables still
disagree about ``K`` -- and they are here to prove the merge changed no
meaning. See ``scratch/PR.md`` for the per-test counts on both trees.

Note: the comparison is between the two tables' OWN results and the
shared function, never between the two tables -- those differ, and that
difference is the point.
"""

from __future__ import annotations

import math

import pytest

from delfin.common import units as common
from delfin.lab import units as lab
from delfin.ontology.core import units as ont


def _lab_pairs():
    """Every (from, to) of one dimension the LAB table accepts."""
    table = lab._TABLE
    for a in table.values():
        for b in table.values():
            if a.dimension == b.dimension:
                yield a, b


def _ont_pairs():
    """Every (from, to) of one dimension the ONTOLOGY table accepts."""
    table = ont.table()
    for a in table.values():
        for b in table.values():
            if a.dimension == b.dimension:
                yield a, b


#: Values chosen to exercise the offset branches (a temperature scale) and a
#: plain multiplicative one, and a negative reading.
VALUES = (0.0, 1.0, 25.0, -40.0, 100.0, 1234.5)


def test_the_lab_table_converts_as_the_shared_function_does():
    """``lab.units.convert`` is the shared arithmetic, on the lab's factors.

    Property: for every same-dimension pair of the lab's own table,
    ``convert`` returns exactly the float ``affine`` returns for those
    factors. Compared with ``==`` and bit-for-bit (``float.hex``), because a
    last-digit change is a changed number, not a rounding detail.
    """
    checked = 0
    for a, b in _lab_pairs():
        for value in VALUES:
            got = lab.convert(value, a.symbol, b.symbol)
            want = common.affine(value, a.factor, a.offset, b.factor, b.offset)
            assert got == want, (a.symbol, b.symbol, value, got, want)
            assert float(got).hex() == float(want).hex()
            checked += 1
    assert checked >= 60, f"only {checked} pairs exercised"


def test_the_ontology_table_converts_as_the_shared_function_does():
    """``ontology.core.units.convert`` is the shared arithmetic, on its factors."""
    checked = 0
    for a, b in _ont_pairs():
        for value in VALUES:
            got = ont.convert(value, a.code, b.code)
            want = common.affine(value, a.factor, a.offset, b.factor, b.offset)
            assert got == want, (a.code, b.code, value, got, want)
            assert float(got).hex() == float(want).hex()
            checked += 1
    assert checked >= 60, f"only {checked} pairs exercised"


def test_the_shared_function_reproduces_the_old_expression_exactly():
    """The expression it replaced, spelled out, for the offset branch.

    Input that would fail it: ``(base - b.offset) / b.factor`` written as
    ``(base / b.factor) - (b.offset / b.factor)``, which is not the same
    float for degF's ``5/9``.
    """
    def old(value, a, b):
        base = float(value) * a.factor + a.offset
        return (base - b.offset) / b.factor

    for a, b in _lab_pairs():
        for value in VALUES:
            assert common.affine(value, a.factor, a.offset,
                                 b.factor, b.offset) == old(value, a, b)


def test_each_table_still_refuses_a_cross_dimension_conversion():
    """Sharing the arithmetic must not share the refusal away.

    ``K`` is in both tables and ``mL`` only in one: a temperature expressed in
    a volume is refused by each table, in its own vocabulary, and the refusal
    type is the shared ``UnitError`` so one ``except`` catches both.
    """
    with pytest.raises(lab.UnitError):
        lab.convert(1.0, "degC", "mL")
    with pytest.raises(lab.UnitError):
        ont.convert(1.0, "K", "J")

    # Both raise the ONE class, which is why a caller may catch it once.
    assert lab.UnitError is ont.UnitError


def test_the_two_tables_still_mean_different_things_by_the_same_symbol():
    """The tables were NOT merged: this is the reason the cluster is two tables.

    Input that would fail it: replacing ``lab``'s table with the ontology's
    (or splitting the difference on ``K``), which "unifies" the duplication by
    silently changing the lab kernel's reading of ``K`` to an SI base and its
    ``g`` to 1e-3 kg.
    """
    # ``K``: the lab reads it as degC-based, the ontology as the SI base.
    assert lab.convert(100.0, "K", "degC") == pytest.approx(-173.15)
    with pytest.raises(ont.UnitError):
        ont.convert(100.0, "K", "degC")      # the ontology has no degC at all

    # ``g``: 1 g of the lab's base unit is 1000 mg; the ontology's g is 1e-3 kg.
    assert lab.convert(1.0, "g", "mg") == 1000.0
    assert ont.table()["g"].factor == 1e-3
    assert lab._TABLE["g"].factor == 1.0

    # ``au``: an arbitrary detector reading against atomic units.
    assert lab.dimension("au") == "signal"
    assert "au" not in ont.known()


def test_a_factor_of_zero_is_the_only_thing_the_shared_function_rejects():
    """``affine`` sees five numbers and no dimension, and says so.

    It does not pretend to check dimensions -- that would be a check it cannot
    perform. No registered unit has a zero factor.
    """
    for unit in list(lab._TABLE.values()) + list(ont.table().values()):
        assert unit.factor != 0.0, unit
    for value in VALUES:
        assert math.isfinite(common.affine(value, 1.0, 0.0, 1.0, 0.0))


def test_a_difference_goes_through_the_shared_ratio_not_a_second_body():
    """Both tables DELEGATE a difference to ``delfin.common.units.ratio``.

    ``convert_delta`` was the surviving copy of the arithmetic ``affine``
    replaced for points -- ``float(delta) * a.factor / b.factor`` written out
    in both tables. Comparing the results would not prove that: the two
    expressions are equal by construction, so a body that kept its own copy
    passes a comparison and the duplication survives (measured: reverting
    ``lab.convert_delta`` to its inline expression left this test GREEN). What
    distinguishes one body from two is that the tables reach the one function,
    so the function is replaced with a spy and each table must call it.

    Input that would fail it: either ``convert_delta`` keeping its own
    expression instead of delegating (the mutation above), or ``ratio``
    vanishing from ``delfin.common.units``.
    """
    calls = []

    def spy(delta, from_factor, to_factor):
        calls.append((delta, from_factor, to_factor))
        return float(delta) * from_factor / to_factor

    a, b = next((a, b) for a, b in _lab_pairs() if a.factor != b.factor)
    with pytest.MonkeyPatch.context() as mp:
        mp.setattr(lab, "ratio", spy)
        lab.convert_delta(3.0, a.symbol, b.symbol)
    assert calls == [(3.0, a.factor, b.factor)], calls

    calls.clear()
    oa, ob = next((x, y) for x, y in _ont_pairs() if x.factor != y.factor)
    with pytest.MonkeyPatch.context() as mp:
        mp.setattr(ont, "ratio", spy)
        ont.convert_delta(3.0, oa.code, ob.code)
    assert calls == [(3.0, oa.factor, ob.factor)], calls

    # And the shared function still answers an INTERVAL correctly: no offset.
    assert common.ratio(25.0, 1.0, 1.0) == 25.0



def test_a_difference_still_refuses_a_cross_dimension_pair():
    """One arithmetic, two refusals: the dimension check stayed in the tables.

    ``ratio`` sees three numbers and never a dimension, so each table must
    still refuse a cross-dimension DIFFERENCE itself -- the offset-less
    sibling of the refusal the point conversion already has to give.

    Input that would fail it: moving the dimension check into ``ratio``
    (which cannot see one) or dropping it from either ``convert_delta``, so a
    25 degC interval silently becomes a number of mL.
    """
    with pytest.raises(lab.UnitError):
        lab.convert_delta(1.0, "degC", "mL")
    with pytest.raises(ont.UnitError):
        ont.convert_delta(1.0, "K", "J")
    assert lab.UnitError is ont.UnitError
