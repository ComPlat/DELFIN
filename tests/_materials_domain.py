"""A toy materials domain pack, built on ``delfin.ontology.core`` and nothing else.

This is the second science the rework asks for, and it is a real pack rather
than a registry with a different name: it declares its own unit codes, its own
identifier scheme, its own class and property kind and its own rule, all
through the core's public API, and it names no chemistry term anywhere.

What it deliberately exercises, and why each one failed on the base tree:

===========================  ==============================================
``GPa``                      a pressure unit the core does not carry; it
                              hangs off the core's ``Pa`` base, so a domain
                              can extend a dimension the core owns.
``eV/atom``                  a dimension the core has never heard of. The
                              domain declares its base itself -- a core whose
                              unit table is a closed one cannot accept this.
``Da``                       the unified atomic mass unit, on the core's
                              ``kg`` base, with its CODATA 2018 factor.
``mM``                       millimolar, a concentration: another dimension of
                              the pack's own, base ``M`` mean the pack names
                              it. Registered here as its own base because the
                              value this pack means is the base itself.
``ICSD``                     an identifier scheme no other science uses.
``Material``                 a dataclass built from the core's ``Entity``.
``band_gap``                 a property kind in ``eV/atom``.
``rule_band_gap_is_a_magnitude``  a rule over that kind.
===========================  ==============================================

The module registers at import, exactly as the chemistry pack does, and
``tests/test_the_ontology_core_admits_a_second_domain.py`` is what holds the
core to it. Nothing here is imported by the product: it is a proof, and it
lives in ``tests/`` so that it cannot become a second implementation of
anything DELFIN ships.
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Optional

from delfin.ontology.core.identifier import IdentifierScheme, register_scheme
from delfin.ontology.core.prov import Entity
from delfin.ontology.core.quantity import Quantity
from delfin.ontology.core.registry import PropertyKind, Registry
from delfin.ontology.core.rules import Rule, ok
from delfin.ontology.core.units import UnitDef, register_unit

#: The unified atomic mass unit, CODATA 2018: 1.66053906660e-27 kg.
DALTON_KG = 1.66053906660e-27
#: 1 eV per atom in J per MOLE: e * N_A. eV/atom is a molar energy, which is
#: why it belongs on the core's ``molar_energy`` dimension and not on a
#: dimension of its own.
EV_PER_ATOM_J_PER_MOL = 1.602176634e-19 * 6.02214076e23

GPA = "GPa"
EV_PER_ATOM = "eV/atom"
DALTON = "Da"
MOLAR = "M"
MILLIMOLAR = "mM"
ICSD = "ICSD"

#: Whether this module has already registered its units and its scheme. The
#: tables are process-wide and a duplicate registration is refused on purpose,
#: so building the pack twice has to be a no-op rather than an error.
_REGISTERED = False


def register_units() -> None:
    """Declare the pack's units and scheme into the core's one tables.

    Called once, guarded, so building the pack twice is a no-op. ``GPa`` and
    ``Da`` extend the core's ``pressure`` and ``mass`` dimensions with their
    real factors; ``eV/atom`` is a molar energy on the core's ``molar_energy``
    dimension; ``M`` and ``mM`` are a dimension the core does not have, so the
    pack brings its base with them.
    """
    global _REGISTERED
    if _REGISTERED:
        return
    register_unit(UnitDef(GPA, "pressure", 1e9,
                          derivation="SI prefix G on Pa"))
    register_unit(UnitDef(DALTON, "mass", DALTON_KG,
                          derivation="the unified atomic mass unit, CODATA 2018"))
    register_unit(UnitDef(EV_PER_ATOM, "molar_energy", EV_PER_ATOM_J_PER_MOL,
                          derivation="e * N_A, eV exact by the 2019 SI"))
    register_unit(UnitDef(MOLAR, "amount_concentration", 1.0, base=True,
                          derivation="mol per litre, the base of this dimension"))
    register_unit(UnitDef(MILLIMOLAR, "amount_concentration", 1e-3,
                          derivation="SI prefix m on M"))
    register_scheme(IdentifierScheme(
        ICSD, "a crystal structure record id in the ICSD", None,
        source="the ICSD (Inorganic Crystal Structure Database)"))
    _REGISTERED = True


@dataclass(frozen=True)
class Material(Entity):
    """A material: a composition, and the property kinds measured on it.

    Built from the core's ``Entity``, so it carries the provenance relations
    (``generated_by``, ``derived_from``, ``attributed_to``) without this pack
    declaring them again.
    """

    kind: str = "Material"
    formula: str = ""
    band_gap: Optional[Quantity] = None


def band_gap_is_a_magnitude(property_) -> object:
    """A band gap is a magnitude: a negative one is a sign error, not a gap."""
    from delfin.ontology.core.rules import error
    value = getattr(getattr(property_, "value", None), "value", None)
    if value is None:
        return ok("rule_band_gap_is_a_magnitude")
    if value < 0:
        return error("rule_band_gap_is_a_magnitude",
                     f"a band gap of {value} eV/atom is negative")
    return ok("rule_band_gap_is_a_magnitude")


#: The pack's class, kind and rule, as a domain declares them.
#:
#: ``register_units()`` runs HERE, in the module body, before anything builds
#: a PropertyKind: a PropertyKind refuses an unknown unit when it is
#: constructed, so the registration has to precede the declaration. This is
#: the same import-order requirement the chemistry pack has, and it is real
#: rather than an artefact of the toy.
register_units()

CLASSES = {"Material": Material}
PROPERTY_KINDS = (
    PropertyKind("band_gap", EV_PER_ATOM,
                 "The electronic band gap of a material."),
)
RULES = (
    Rule(name="rule_band_gap_is_a_magnitude", applies_to="band_gap",
         check=band_gap_is_a_magnitude,
         description="A band gap is a magnitude.",
         source="this pack's own definition"),
)


def registry() -> Registry:
    """A freshly built, sealed registry of the materials domain."""
    reg = Registry("materials")
    for kind, cls in CLASSES.items():
        reg.register_class(kind, cls)
    for kind in PROPERTY_KINDS:
        reg.register_kind(kind)
    for rule in RULES:
        reg.register_rule(rule)
    return reg.seal()
