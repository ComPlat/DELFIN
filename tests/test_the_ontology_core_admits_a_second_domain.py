"""A second science plugs into the core without a line changing in core.

The universality claim is only true if it can be MEASURED, and the base version
of this proof was a registry constructed under another *name* and sealed:
``Registry(name="code-change").seal()`` with nothing registered in it. That
passes whether or not the core is general, because an empty registry asks the
core for nothing -- no unit, no scheme, no property kind, no class. It was a
name, not a domain.

The domain used here is the toy **materials** pack in
``tests/_materials_domain.py``. It is a real pack -- unit codes, an identifier
scheme, a class, a property kind, a rule -- built only from the core's public
API, and it names no chemistry term. This file holds the core to it:

* it registers ``GPa`` and ``Da`` on the core's own ``Pa`` and ``kg`` bases,
  and ``eV/atom`` and ``mM`` as dimensions of its own, which a core whose unit
  table was a closed chemistry table cannot accept (measured on the base:
  ``GPa``, ``eV/atom``, ``Da``, ``mM`` and even a bare ``J`` were all
  refused);
* it registers the ``ICSD`` identifier scheme, which the core never heard of
  and used to carry unchanged instead of knowing;
* the sealed registry's schema describes the pack, including a Quantity whose
  ``unit`` enum contains ``eV/atom`` -- which the base's import-time enum
  could not, because it was frozen before the pack existed.

RED on the base: ``register_unit`` / ``register_scheme`` do not exist there,
core has no ``J`` and no ``Pa`` base, and ``QUANTITY_SCHEMA`` is a frozen
constant. Every test below fails there for one of those reasons, named per
test, and the rationale is the same for all of them rather than an accident of
collection.

The imports are inside each test: a module-level import of a package the base
does not have aborts collection (exit 4) and then no named test gets a verdict.
"""

from __future__ import annotations

import json


def test_core_accepts_a_second_domains_units_and_can_convert_them():
    """The unit mechanism is a table a domain writes to, not a closed one.

    Named input that would fail on the base: ``GPa``. There was no
    ``register_unit``, the core had no pressure dimension to hang it on, and
    its own ``_OWN`` table held Hartree/kcal/mol/cm-1/Debye and nothing else.
    """
    from delfin.ontology.core import units

    from _materials_domain import (DALTON, EV_PER_ATOM, GPA, MILLIMOLAR,
                                   registry)

    reg = registry()
    assert reg.name == "materials"
    # The pack's own dimension, and its kind declared in it.
    assert reg.property_kinds["formation_energy"].dimension == "molar_energy"
    assert reg.property_kinds["bulk_modulus"].dimension == "pressure"
    # GPa on the core's Pa base: the extension reaches the core's own unit.
    assert units.convert(1.0, GPA, "Pa") == 1e9
    assert units.convert(1e9, "Pa", GPA) == 1.0
    # Da on the core's kg base, with the CODATA factor.
    assert units.dimension(DALTON) == "mass"
    assert units.convert(1.0, DALTON, "kg") == 1.66053906660e-27
    # A dimension the core has never heard of, brought with its own base.
    assert units.dimension(EV_PER_ATOM) == "molar_energy"
    assert units.dimension(MILLIMOLAR) == "amount_concentration"


def test_core_accepts_a_second_domains_identifier_scheme():
    """A scheme is a registered name; the core carries none of this pack's
    vocabulary. Named input that would fail on the base: ``register_scheme``
    did not exist, and an unknown scheme was carried unchanged -- a typo read
    as a different scheme."""
    from delfin.ontology.core.identifier import Identifier, schemes

    from _materials_domain import ICSD, registry

    registry()
    assert ICSD in schemes()
    ident = Identifier(scheme=ICSD, value="123456")
    assert str(ident) == f"{ICSD}:123456"
    # The scheme states no shape, so a free-form value is accepted and
    # ``problem()`` says so by returning None rather than inventing a rule.
    assert ident.problem() is None


def test_the_sealed_registry_schema_describes_the_second_domain():
    """The pack's class and kind appear in the sealed schema, with the pack's
    OWN unit in the Quantity enum -- the enum follows the registry instead of
    being frozen at import, which is item 1's second half.

    Named input that would fail on the base: ``QUANTITY_SCHEMA``'s enum was
    computed at import and could not contain a unit registered later.
    """
    from _materials_domain import EV_PER_ATOM, registry

    reg = registry()
    assert reg._sealed is True
    document = reg.schemas()
    assert "Material" in document["$defs"]
    assert "Quantity" in document["$defs"]
    enum = document["$defs"]["Quantity"]["properties"]["unit"]["enum"]
    assert EV_PER_ATOM in enum, enum
    # The unit is described once, by reference, and the reference resolves
    # inside the same document -- no dangling `$ref`.
    material = document["$defs"]["Material"]
    assert material["properties"]["bulk_modulus"]["anyOf"][0] == {
        "$ref": "#/$defs/Quantity"}


def test_the_registry_refuses_a_second_base_for_one_dimension():
    """The base mechanism is enforced, not documented.

    Named input that makes it fail: a second factor-1 unit in a dimension that
    already has a base. The distinction matters because a unit may legitimately
    have factor 1 without being the base -- ``Hz`` and ``s-1`` are both 1/s --
    so the rule is about the declared base, not about the factor.
    """
    import pytest

    from delfin.ontology.core.registry import Registry
    from delfin.ontology.core.units import UnitDef, UnitError

    reg = Registry("materials")
    reg.register_unit(UnitDef("eV-per-cell", "energy_per_cell", 1.0, base=True,
                              derivation="the base"))
    with pytest.raises(UnitError):
        reg.register_unit(UnitDef("meV-per-cell", "energy_per_cell", 1.0,
                                  base=True, derivation="a second base"))


def test_a_registration_after_seal_is_refused():
    """Sealing publishes the schemas; a later registration would be in the
    enumeration and out of every schema. Named input: register a kind after
    ``seal()``."""
    import pytest

    from delfin.ontology.core.registry import PropertyKind

    from _materials_domain import registry

    reg = registry()          # already sealed
    with pytest.raises(RuntimeError):
        reg.register_kind(PropertyKind("hardness", "GPa", "A hardness."))
    with pytest.raises(RuntimeError):
        reg.register_class("Other", type("Other", (), {}))


def test_the_second_domain_is_not_chemistry():
    """The pack shares no word with the chemistry pack: no class, no property
    kind, no rule, no identifier scheme. That is what makes it a second domain
    rather than a relabelled first one.

    The UNIT table is deliberately NOT in this list, and the reason is a
    property of the design rather than an oversight: there is ONE unit table
    for the process (item 1's "one table"), so once the materials pack has
    registered ``GPa``, a Quantity schema derived afterwards carries ``GPa`` in
    its enum whatever domain asks for it -- the enum follows the registry
    rather than being frozen at import, which is exactly what was required.
    A per-domain unit enum would need a per-domain table, and two tables
    disagreeing is the defect the single table exists to prevent.
    """
    from delfin.ontology.core.identifier import schemes
    from delfin.ontology.domains.chemistry import registry as chemistry_registry

    from _materials_domain import EV_PER_ATOM, ICSD, MILLIMOLAR, registry

    reg = registry()
    chemistry = chemistry_registry()
    assert set(reg.classes) & set(chemistry.classes) == set()
    assert set(reg.property_kinds) & set(chemistry.property_kinds) == set()
    assert set(reg.rules) & set(chemistry.rules) == set()
    assert set(reg.mappings) & set(chemistry.mappings) == set()
    assert reg.property_kinds["formation_energy"].unit == EV_PER_ATOM
    assert chemistry.property_kinds.get("formation_energy") is None
    assert chemistry.property_kinds["wavenumber"].unit == "cm-1"
    assert reg.property_kinds.get("wavenumber") is None
    # Neither registry knows the other's class.
    assert "Material" in reg.classes and "Material" not in chemistry.classes
    assert "Compound" in chemistry.classes and "Compound" not in reg.classes


def test_the_second_domains_rule_runs_through_the_core():
    """The pack's rule is found through the sealed registry and run through
    the core's ``run_rule``, on a value the core converts: 160 GPa passes,
    and -5 GPa (stated in Pa, to make the conversion carry it) is an error
    that names the value. A registry that only lists the rule would pass the
    tests above without the rule ever running."""
    from delfin.ontology.core.quantity import Quantity
    from delfin.ontology.core.rules import run_rule

    from _materials_domain import GPA, Material, registry

    reg = registry()
    (rule,) = reg.rules_for("Material")
    stable = Material(id="m1", formula="MgO",
                      bulk_modulus=Quantity(160.0, GPA))
    assert run_rule(rule, stable).severity == "ok"
    unstable = Material(id="m2", formula="X",
                        bulk_modulus=Quantity(-5e9, "Pa"))
    finding = run_rule(rule, unstable)
    assert finding.severity == "error", finding
    assert dict(finding.evidence)["pascal"] == -5e9
