"""The generic layer: units, quantities, entities, activities, agents, rules, registry.

Nothing in this package names a chemical concept. A domain pack
(:mod:`delfin.ontology.domains`) declares its own classes from these types
and registers them with :class:`delfin.ontology.core.registry.Registry`; if
this layer ever needs a line to admit a new domain, the layer has stopped
being generic.
"""

from __future__ import annotations

__all__: list[str] = []
