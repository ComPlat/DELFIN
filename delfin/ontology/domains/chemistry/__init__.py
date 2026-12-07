"""The chemistry pack's registry: its classes, kinds and vocabulary, sealed.

:func:`registry` returns the one sealed :class:`~delfin.ontology.core.registry.Registry`
for this domain. Building it is a call and not a module-level side effect, so
importing the domain does not register anything anywhere -- a test can build a
second one with its own extra class, and an importer cannot change the domain's
registry by accident.

Import order is load-bearing, in one place
=========================================
The two ``import`` statements below before anything else are not decoration:
importing :mod:`.units` registers the pack's unit codes and importing
:mod:`.identifiers` registers its identifier schemes, both into the core's one
table each. Everything after them -- ``model`` (which builds an ``Identifier``
in a default), ``property_kinds`` (which names a unit per kind) and
``adapters`` -- needs that vocabulary to exist at import time, because a
:class:`~delfin.ontology.core.registry.PropertyKind` refuses an unknown unit
when it is constructed. The base version of this file imported
``property_kinds`` first and the pack failed to import at all; that is what
item 1 of the rework measured.

The adapters (:mod:`delfin.ontology.domains.chemistry.adapters`) are what turn
DELFIN's own result objects into these classes. The consistency rules are
:mod:`delfin.ontology.domains.chemistry.rules`, and :func:`registry` registers
them, so a caller asking the registry which rules apply to a kind gets the
domain's answer rather than an empty tuple.
"""

from __future__ import annotations

#: Register the pack's unit codes and identifier schemes before anything
#: builds a PropertyKind or an Identifier. See this module's docstring.
from . import units as _units              # noqa: F401  (registration import)
from . import identifiers as _identifiers  # noqa: F401  (registration import)

from delfin.ontology.core.registry import Registry

from .model import CLASSES
from .property_kinds import PROPERTY_KINDS
from .rules import CHEMISTRY_RULES

#: The vocabulary mappings this package can state without guessing. InChI/
#: InChIKey/SMILES identity is carried in the model by
#: :class:`~delfin.ontology.core.identifier.Identifier`; the mapping rows for
#: property kinds wait for step 5, because no external term id was verifiable
#: here and an unchecked one is worse than an empty table.
VOCABULARIES = {
    "identity": "InChI/InChIKey/SMILES (W3C/InChI Trust); ChEBI for curated records",
    "units": "UCUM codes, registered by domains/chemistry/units.py",
    "provenance": "W3C PROV-O shape, see delfin/ontology/core/prov.py",
}


def registry() -> Registry:
    """A freshly built, sealed registry of the chemistry domain."""
    reg = Registry("chemistry")
    for kind, cls in CLASSES.items():
        reg.register_class(kind, cls)
    for kind in PROPERTY_KINDS:
        reg.register_kind(kind)
    for rule in CHEMISTRY_RULES:
        reg.register_rule(rule)
    return reg.seal()
