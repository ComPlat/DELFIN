"""The chemistry pack's registry: its classes, kinds and vocabulary, sealed.

:func:`registry` returns the one sealed :class:`~delfin.ontology.core.registry.Registry`
for this domain. Building it is a call and not a module-level side effect, so
importing the domain does not register anything anywhere -- a test can build a
second one with its own extra class, and an importer cannot change the domain's
registry by accident.

The adapters (:mod:`delfin.ontology.domains.chemistry.adapters`) are what turn
DELFIN's own result objects into these classes. Rules are step 3: this module
registers NO rules, and says so rather than registering placeholders.
"""

from __future__ import annotations

from delfin.ontology.core.registry import Registry

from .model import CLASSES
from .property_kinds import PROPERTY_KINDS

#: The vocabulary mappings this package can state without guessing. InChI/
#: InChIKey/SMILES identity is carried in the model by
#: :class:`~delfin.ontology.core.identifier.Identifier`; the mapping rows for
#: property kinds wait for step 5, because no external term id was verifiable
#: here and an unchecked one is worse than an empty table.
VOCABULARIES = {
    "identity": "InChI/InChIKey/SMILES (W3C/InChI Trust); ChEBI for curated records",
    "units": "UCUM codes, see delfin/ontology/core/units.py",
    "provenance": "W3C PROV-O shape, see delfin/ontology/core/prov.py",
}


def registry() -> Registry:
    """A freshly built, sealed registry of the chemistry domain."""
    reg = Registry("chemistry")
    for kind, cls in CLASSES.items():
        reg.register_class(kind, cls)
    for kind in PROPERTY_KINDS:
        reg.register_kind(kind)
    return reg.seal()
