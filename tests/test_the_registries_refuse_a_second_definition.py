"""Every refusal the core states is refused by the code that states it.

The land duty masks one line at a time and asks whether any test notices. On
this bundle's first pass fourteen mutations survived, and every one of them sat
on a refusal guard this bundle ADDED: ``register_unit``'s duplicate code, bad
factor and second base; ``register_scheme``'s empty and duplicate name;
``scheme()``'s unknown name; ``Identifier``'s empty scheme and value;
``program_from_record``'s empty program; and the ``anyOf`` entry point of a sealed
schema. A guard no test drives is a claim nobody checked, which is the one
thing this package is not allowed to be.

Each test names the input that makes its guard fire, so a mutation that drops
the raise makes that test fail rather than pass for a neighbouring reason.

The imports sit INSIDE each test body on purpose. ``delfin.ontology.core`` does
not exist on the base, so a module-level import -- or a fixture that imports it
-- aborts the file at collection with exit 4 and turns every function here into
a setup ERROR rather than a red test. The land check needs a per-test verdict,
and on the base that verdict is "fails, because the module is not there".

The unit table and the scheme table are process-global by design (one table,
not two that can disagree), so every test snapshots them and restores them
afterwards rather than relying on a name no other test happens to use.
"""
from __future__ import annotations

import contextlib
import copy

import pytest


@contextlib.contextmanager
def _preserved(module, *names):
    """Snapshot ``module``'s named global tables, clear them, restore after.

    Restored by value, not by deleting what the test added: a chemistry pack
    imported by another test must still find its units registered.
    """
    saved = [(name, copy.copy(getattr(module, name))) for name in names]
    for name in names:
        getattr(module, name).clear()
    try:
        yield
    finally:
        for name, items in saved:
            table = getattr(module, name)
            table.clear()
            table.update(items)


def _empty_units(units):
    """The unit registry's three tables, emptied for one test and restored."""
    return _preserved(units, "_TABLE", "_BASE", "_ALIASES")


# -- units: one refusal per stated rule -------------------------------------

def test_a_unit_without_a_code_is_refused():
    """Named input: an empty code. Dropping the raise registers '' as a unit."""
    from delfin.ontology.core import units

    with _empty_units(units):
        with pytest.raises(units.UnitError, match="non-empty code"):
            units.register_unit(
                units.UnitDef("", "energy_per_cell", 1.0, base=True))


def test_a_duplicate_unit_code_is_refused():
    """Named input: the same code twice. The second must not replace the first."""
    from delfin.ontology.core import units

    with _empty_units(units):
        units.register_unit(units.UnitDef("Pa", "stress", 1.0, base=True))
        first = units.register_unit(
            units.UnitDef("GPa", "stress", 1e9, derivation="SI prefix"))
        with pytest.raises(units.UnitError, match="already registered"):
            units.register_unit(
                units.UnitDef("GPa", "stress", 2e9,
                              derivation="a different declaration"))
        assert units._TABLE["GPa"] is first, \
            "the refused definition overwrote the first"


@pytest.mark.parametrize("factor", [0.0, -1.0, float("inf"), float("nan")])
def test_a_unit_with_an_unusable_factor_is_refused(factor):
    """Named input: a factor that cannot reach a base. Zero, negative, inf, nan.

    Zero and negative are the quiet ones: they convert without raising and
    yield a sign-flipped or collapsed number.
    """
    from delfin.ontology.core import units

    with _empty_units(units):
        with pytest.raises(units.UnitError, match="positive, finite factor"):
            units.register_unit(units.UnitDef("bad", "stress", factor, base=True))


def test_a_unit_calling_itself_a_base_must_be_factor_one_with_no_offset():
    """Named input: ``base=True`` with factor 100.

    Refused because the base is what the others are stated against; a base
    that needs a conversion to reach itself makes every conversion circular.
    Not the same rule as a second base, which the next test covers.
    """
    from delfin.ontology.core import units

    with _empty_units(units):
        with pytest.raises(units.UnitError, match="factor .*offset"):
            units.register_unit(
                units.UnitDef("centi-base", "stress", 100.0, base=True))


def test_a_second_base_in_one_dimension_is_refused():
    """Named input: a second ``base=True`` unit in a dimension that has one.

    Two bases would make the dimension's reference point depend on import
    order. A factor-1 unit that is NOT a base is still allowed, because
    several equal units in one dimension are correct (Hz and s-1).
    """
    from delfin.ontology.core import units

    with _empty_units(units):
        units.register_unit(units.UnitDef("Pa", "stress", 1.0, base=True))
        with pytest.raises(units.UnitError, match="already has the base unit"):
            units.register_unit(units.UnitDef("bar", "stress", 1.0, base=True))
        units.register_unit(units.UnitDef("MPa", "stress", 1e6))
        units.register_unit(units.UnitDef("Pa-second", "stress", 1.0))


# -- identifier schemes: one refusal per stated rule ------------------------

def _empty_schemes(identifier):
    return _preserved(identifier, "_SCHEMES")


def test_a_scheme_without_a_name_is_refused():
    """Named input: an empty name. An unnamed scheme cannot be looked up."""
    from delfin.ontology.core import identifier

    with _empty_schemes(identifier):
        with pytest.raises(ValueError, match="non-empty string"):
            identifier.register_scheme(identifier.IdentifierScheme(name=""))


def test_a_duplicate_scheme_name_is_refused():
    """Named input: two schemes called ``icsd``.

    The second must not replace the first: two validators for one name make
    whether a value is accepted depend on import order.
    """
    from delfin.ontology.core import identifier

    with _empty_schemes(identifier):
        first = identifier.register_scheme(
            identifier.IdentifierScheme(
                name="icsd", description="the crystallographic one"))
        with pytest.raises(ValueError, match="already registered"):
            identifier.register_scheme(
                identifier.IdentifierScheme(
                    name="icsd", description="a different one"))
        assert identifier._SCHEMES["icsd"] is first


def test_an_unknown_scheme_is_refused_by_lookup():
    """Named input: a name nobody registered. Returns nothing rather than None.

    A missing scheme that returned ``None`` would make every value in it
    silently valid, which is the failure this refusal exists to prevent.
    """
    from delfin.ontology.core import identifier

    with _empty_schemes(identifier):
        identifier.register_scheme(identifier.IdentifierScheme(name="icsd"))
        with pytest.raises(ValueError, match="is not registered"):
            identifier.scheme("cod")


def test_an_identifier_needs_a_scheme_and_a_value():
    """Named input: an empty scheme, and separately an empty value.

    A bare value is ambiguous between schemes -- the same string means
    different things in ICSD and in a SMILES string.
    """
    from delfin.ontology.core import identifier

    with _empty_schemes(identifier):
        identifier.register_scheme(identifier.IdentifierScheme(name="icsd"))
        with pytest.raises(ValueError, match="needs a scheme"):
            identifier.Identifier(scheme="", value="12345")
        with pytest.raises(ValueError, match="non-empty value"):
            identifier.Identifier(scheme="icsd", value="   ")
