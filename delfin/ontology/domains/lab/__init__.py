"""The lab pack's registry: its classes, kinds, rules and vocabulary, sealed.

The second domain pack, declared the same way :mod:`delfin.ontology.domains.
chemistry` declares itself: through the core's public API alone -- classes
from the core's PROV types, property kinds, units registered into the core's
one table, rules -- and sealed into a fresh
:class:`~delfin.ontology.core.registry.Registry` per call to :func:`registry`.
That this pack needed no change to ``delfin/ontology/core/`` is the property
the neutrality tests measure; the pack itself is what the acceptance asks for:
the lab as a REGISTERED domain, listed by
:data:`delfin.ontology.domains.PACKAGES`.

What this pack is, and what it deliberately is not
==================================================
``delfin/lab/`` is the safety kernel: the manifest, the kernel, the drivers.
It keeps all of that. This pack is the ONTOLOGY VIEW over the same world --
the typed records a result of a lab run can be described as, the units a
reading can be converted in, the consistency rules a check layer can run --
exactly the relation the chemistry pack has to the calculation workflows.
The direction of the one dependency matters: this pack reads the kernel's
unit table (lazily, inside :func:`register`), and the kernel never learns the
pack exists -- the ontology stays a view layer the product does not import,
which tests/test_the_foundation_ledger_records_the_ontology_as_step_one.py
holds.

The units are a MIRROR of the kernel's closed table, not a second source of
truth: :mod:`.units` READS ``delfin.lab.units._TABLE`` -- the kernel's own
symbols, factors, offsets and dimensions -- and registers each as a code of
its own dimension. A third table of hand-copied numbers would drift, which is
the defect ``tests/test_one_source_for_energy_factors.py`` exists to catch;
this module cannot drift because it has no numbers of its own. The mirror is
read INSIDE :func:`register`, not at module import, so importing this pack
costs no kernel import for a caller that only lists the domain.

One deliberate non-registration: the kernel's ``au`` (an arbitrary detector
reading) is NOT registered as a core code. ``au``/``a.u.`` is the one spelling
the core's unit table refuses on purpose -- it means atomic units in a result
and a detector reading in the lab, two meanings, and the core's docstring
records that it is absent for that reason. A Measurement from a detector
channel therefore carries its reading as a plain number with the kernel's own
symbol in ``channel``, not as a core Quantity in ``au``.
"""

from __future__ import annotations

#: The vocabulary this pack can state, in the same shape as the chemistry
#: pack's. UCUM covers the SI-shaped lab codes (min, h, bar, uL -- UCUM has
#: all of them); the kernel's closure property stays the kernel's.
VOCABULARIES = {
    "units": "UCUM codes, mirrored by domains/lab/units.py from delfin.lab.units",
    "provenance": "W3C PROV-O shape, see delfin/ontology/core/prov.py",
}


def registry():
    """A freshly built, sealed registry of the lab domain.

    The registration import runs inside the function, not at this module's
    top, so ``import delfin.ontology.domains.lab`` (what the domain listing
    does) registers nothing and imports no kernel module. A caller that wants
    the registry pays the registration; one that only lists the domain does
    not. It is a call and not a module-level side effect for the same reason
    the chemistry pack's is: two callers get two registries, and neither can
    change the other by registering into it.
    """
    from delfin.ontology.core.registry import Registry

    from . import units as _units  # registers the lab codes; see its docstring
    _units.register()
    # AFTER the registration: a PropertyKind refuses an unknown unit when it
    # is constructed, so property_kinds() is called here, after the units
    # register (a module-scope tuple raised on a standalone import).
    from .model import CLASSES
    from .property_kinds import property_kinds
    from .rules import LAB_RULES

    reg = Registry("lab")
    for kind, cls in CLASSES.items():
        reg.register_class(kind, cls)
    for kind in property_kinds():
        reg.register_kind(kind)
    for rule in LAB_RULES:
        reg.register_rule(rule)
    return reg.seal()
