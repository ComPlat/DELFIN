"""A typed, domain-neutral ontology for what DELFIN produces.

The ontology is a **view and a check layer** over the workflows, never a
part of them: nothing under ``delfin/`` outside this package imports it, and
no result a workflow writes changes because this package exists.

Two layers, and the split is the point:

* :mod:`delfin.ontology.core` -- generic building blocks every domain uses.
  Nothing there names a chemical concept: an ``Entity``, an ``Activity``, an
  ``Agent`` and the three relations between them (after W3C PROV); a
  ``Quantity`` carrying a unit code and an uncertainty; a unit registry with
  exact conversions and dimension checks; an ``Identifier`` (scheme +
  value); a ``Rule`` (a predicate over a subject yielding ok / warning /
  error with a reason); and the ``Registry`` through which a domain declares
  its classes, its property kinds, its units and its rules, and from which
  the JSON Schema of each declared class is generated.
* :mod:`delfin.ontology.domains.chemistry` -- the first domain pack:
  Compound, Species, Structure, ConformerEnsemble, Method, Program,
  Calculation, Property, Spectrum, Run, built FROM the core types and
  registered through the same registry an unrelated domain would use.

That the second layer could be written without changing the first is the
property that makes the framework one; ``test_core_is_domain_neutral`` in
``tests/test_ontology_core_and_chemistry_pack.py`` builds a ``Registry`` under
a different domain name and seals it without a chemistry concept in sight, so
a core that needed a line for chemistry would fail it.

Step 1 of 4. Built: the typed model and the read-only adapters from
DELFIN's existing result types. Not built: the rules engine wired into the
result gate (step 3), the specialist frame's use of it (step 4) and the
export (PROV, Chemotion). See ``docs/ONTOLOGY.md``.

Rejected alternative (2026-12-06, decided with the user): an OWL/RDF
ontology with a reasoner from the start. A typed data model plus a mapping
table to existing standards gives the two things step 1 needs -- typed
exchange between specialists and machine-checkable provenance -- without
making every chemistry question wait on a modelling language; the mapping
table is what keeps the door to RDF open.
"""

from __future__ import annotations

__all__: list[str] = []
