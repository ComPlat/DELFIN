"""Every refusal the core states is refused by the code that states it.

The land duty masks one line at a time and asks whether any test notices. On
this bundle's first pass fourteen mutations survived, and every one of them sat
on a refusal guard this bundle ADDED: ``register_unit``'s duplicate code, bad
factor and second base; ``register_scheme``'s empty and duplicate name;
``scheme()``'s unknown name; ``Identifier``'s empty scheme and value;
``program_agent``'s empty program; and the ``anyOf`` entry point of a sealed
schema. A guard no test drives is a claim nobody checked, which is the one
thing this package is not allowed to be.

Each test names the input that makes its guard fire, so a mutation that drops
the raise makes that test fail rather than pass for a neighbouring reason.

The unit table and the scheme table are process-global by design (one table,
not two that can disagree), so every test here snapshots them and restores them
afterwards rather than relying on a name no other test happens to use.
"""
from __future__ import annotations

import copy

import pytest

from delfin.ontology.core import identifier, units
from delfin.ontology.core.identifier import Identifier, IdentifierScheme
from delfin.ontology.core.units import UnitDef, UnitError


@pytest.fixture()
def fresh_tables():
    """The two process-global tables, emptied for one test and restored after.

    Restored by value, not by deleting what the test added: a chemistry pack
    imported by another test must still find its units registered.
    """
    saved_units = copy.copy(units._TABLE)
    saved_bases = copy.copy(units._BASE)
    saved_aliases = copy.copy(units._ALIASES)
    saved_schemes = copy.copy(identifier._SCHEMES)
    units._TABLE.clear()
    units._BASE.clear()
    units._ALIASES.clear()
    identifier._SCHEMES.clear()
    try:
        yield
    finally:
        units._TABLE.clear()
        units._TABLE.update(saved_units)
        units._BASE.clear()
        units._BASE.update(saved_bases)
        units._ALIASES.clear()
        units._ALIASES.update(saved_aliases)
        identifier._SCHEMES.clear()
        identifier._SCHEMES.update(saved_schemes)


# -- units: one refusal per stated rule -------------------------------------

def test_a_unit_without_a_code_is_refused(fresh_tables):
    """Named input: an empty code. Dropping the raise registers '' as a unit."""
    with pytest.raises(UnitError, match="non-empty code"):
        units.register_unit(UnitDef("", "energy_per_cell", 1.0, base=True))


def test_a_duplicate_unit_code_is_refused(fresh_tables):
    """Named input: the same code twice. The second must not replace the first."""
    units.register_unit(UnitDef("Pa", "stress", 1.0, base=True))
    first = units.register_unit(
        UnitDef("GPa", "stress", 1e9, derivation="SI prefix"))
    with pytest.raises(UnitError, match="already registered"):
        units.register_unit(
            UnitDef("GPa", "stress", 2e9, derivation="a different declaration"))
    assert units._TABLE["GPa"] is first, "the refused definition overwrote the first"


@pytest.mark.parametrize("factor", [0.0, -1.0, float("inf"), float("nan")])
def test_a_unit_with_an_unusable_factor_is_refused(fresh_tables, factor):
    """Named input: a factor that cannot reach a base. Zero, negative, inf, nan.

    Zero and negative are the quiet ones: they convert without raising and
    yield a sign-flipped or collapsed number.
    """
    with pytest.raises(UnitError, match="positive, finite factor"):
        units.register_unit(UnitDef("bad", "stress", factor, base=True))


def test_a_unit_calling_itself_a_base_must_be_factor_one_with_no_offset(fresh_tables):
    """Named input: ``base=True`` with factor 100.

    Refused because the base is what the others are stated against; a base
    that needs a conversion to reach itself makes every conversion circular.
    Not the same rule as a second base, which the next test covers.
    """
    with pytest.raises(UnitError, match="factor .*offset"):
        units.register_unit(UnitDef("centi-base", "stress", 100.0, base=True))


def test_a_second_base_in_one_dimension_is_refused(fresh_tables):
    """Named input: a second ``base=True`` unit in a dimension that has one.

    Two bases would make the dimension's reference point depend on import
    order. A factor-1 unit that is NOT a base is still allowed, because
    several equal units in one dimension are correct (Hz and s-1).
    """
    units.register_unit(UnitDef("Pa", "stress", 1.0, base=True))
    with pytest.raises(UnitError, match="already has the base unit"):
        units.register_unit(UnitDef("bar", "stress", 1.0, base=True))
    units.register_unit(UnitDef("MPa", "stress", 1e6))   # factor 1e6, not a base
    units.register_unit(UnitDef("Pa-second", "stress", 1.0))  # factor 1, not a base


# -- identifier schemes: one refusal per stated rule ------------------------

def test_a_scheme_without_a_name_is_refused(fresh_tables):
    """Named input: an empty name. An unnamed scheme cannot be looked up."""
    with pytest.raises(ValueError, match="non-empty string"):
        identifier.register_scheme(IdentifierScheme(name=""))


def test_a_duplicate_scheme_name_is_refused(fresh_tables):
    """Named input: two schemes called ``icsd``.

    The second must not replace the first: two validators for one name make
    whether a value is accepted depend on import order.
    """
    first = identifier.register_scheme(
        IdentifierScheme(name="icsd", description="the crystallographic one"))
    with pytest.raises(ValueError, match="already registered"):
        identifier.register_scheme(
            IdentifierScheme(name="icsd", description="a different one"))
    assert identifier._SCHEMES["icsd"] is first


def test_an_unknown_scheme_is_refused_by_lookup(fresh_tables):
    """Named input: a name nobody registered. Returns nothing rather than None.

    A missing scheme that returned ``None`` would make every value in it
    silently valid, which is the failure this refusal exists to prevent.
    """
    identifier.register_scheme(IdentifierScheme(name="icsd"))
    with pytest.raises(ValueError, match="is not registered"):
        identifier.scheme("cod")


def test_an_identifier_needs_a_scheme_and_a_value(fresh_tables):
    """Named input: an empty scheme, and separately an empty value.

    A bare value is ambiguous between schemes -- the same string means
    different things in ICSD and in a SMILES string.
    """
    identifier.register_scheme(IdentifierScheme(name="icsd"))
    with pytest.raises(ValueError, match="needs a scheme"):
        Identifier(scheme="", value="12345")
    with pytest.raises(ValueError, match="non-empty value"):
        Identifier(scheme="icsd", value="   ")
