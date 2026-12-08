"""The mapping that carries a PROVENANCE.json into PROV keeps its refusals.

The land duty dropped one condition at a time from this bundle's new PROV
mapping and from the sealed schema's entry point, and no test noticed. Three of
those mutations produce a graph that looks complete and is not: an Agent with
an empty id that nothing can be associated with, an activity associated with a
program that is not in the graph, and a schema whose top level names no class
although ``$defs`` still lists them. The rest are parsing filters that decide
what reaches the graph at all.

The last two tests pin behaviour a caller can see, so a mutation that turns a
skip back into an entry fails here rather than passing for a neighbouring
reason.

The imports sit INSIDE each test body on purpose: ``delfin.ontology.core`` does
not exist on the base, and a module-level import of it makes pytest abort this
file at collection with exit 4. The land check then has no per-test report and
reads each function as "never measured" instead of red on the base, which is
what they are.
"""
from __future__ import annotations

from dataclasses import dataclass

import pytest


# -- program_agent: no Agent for a record that names no program -------------

def test_a_record_naming_no_program_yields_no_agent():
    """Named input: ``{}``, and separately a blank program and version.

    Not an Agent with an empty id: an agent nothing can be associated with is
    not a node, and returning one would make the graph look complete. The
    blank-string case is the one a strip is for -- ``{"program": "  "}`` is
    as empty as ``{}`` and must not become ``program:unknown``.
    """
    from delfin.ontology.domains.chemistry.adapters import (
        program_from_record as program_agent)

    assert program_agent({}) is None
    assert program_agent({"program": "", "program_version": ""}) is None
    assert program_agent({"program": "   ", "program_version": "  "}) is None


def test_a_record_naming_a_version_without_a_program_still_yields_an_agent():
    """The other side of the same condition: a version alone is enough.

    A version with no program is a record of SOMETHING having run, and the
    label says which build. This is what stops the fix for the test above from
    being "return None whenever either field is missing".
    """
    from delfin.ontology.domains.chemistry.adapters import (
        program_from_record as program_agent)

    agent = program_agent({"program_version": "6.1.0"})
    assert agent is not None
    assert agent.version == "6.1.0"
    assert agent.id == "program:6.1.0"


# -- from_record: the activity is associated with an agent in the graph -----

def test_an_activity_is_associated_only_with_an_agent_the_graph_holds():
    """Named input: a record with a program, and one without.

    The associated id must resolve against ``provenance.agents``. An activity
    associated with a program that is not in the agent tuple is a dangling
    reference, and a PROV consumer resolves it to nothing without complaining.
    """
    from delfin.ontology.domains.chemistry import adapters as prov

    with_program = prov.provenance_from_record(
        {"step_id": "s1", "program": "ORCA", "program_version": "6.1.0"})
    assert len(with_program.agents) == 1
    associated = with_program.activities[0].associated_with
    assert associated == (with_program.agents[0].id,)
    assert {a.id for a in with_program.agents} >= set(associated)

    without = prov.provenance_from_record({"step_id": "s1"})
    assert without.agents == ()
    assert without.activities[0].associated_with == ()


# -- from_record: what reaches the graph, and what does not -----------------

def test_an_input_entry_that_is_not_a_mapping_is_left_out():
    """Named input: a string in ``input_files`` where a mapping belongs.

    A malformed entry must not become an Entity named after its own repr: a
    consumer would treat that string as a file the calculation used.
    """
    from delfin.ontology.domains.chemistry import adapters as prov

    result = prov.provenance_from_record({"step_id": "s1",
                               "input_files": ["not-a-mapping", {"path": "real.xyz"}]})
    labels = [e.label for e in result.entities if e.kind == "InputFile"]
    assert labels == ["real.xyz"], labels


def test_walking_the_chain_includes_every_other_step_and_excludes_this_one():
    """Named input: a chain naming an earlier step, its own step id, and a blank.

    Own id: an activity is not its own input. Blank: a node whose name is the
    empty string cannot be told from a missing one.
    """
    from delfin.ontology.domains.chemistry import adapters as prov

    result = prov.provenance_from_record({"step_id": "s2", "chain": ["s1", "s2", "  ", "s0"]})
    steps = [e.label for e in result.entities if e.kind == "CalculationResult"]
    assert steps == ["s1", "s0"], steps


# -- the sealed schema names its classes at the top level -------------------

@dataclass
class _Measurement:
    value: float = 0.0


def test_a_sealed_schema_names_every_class_as_an_entry_point():
    """Named input: a registry with two classes, sealed, asked for ``schemas()``.

    ``anyOf`` is the document's own entry point: ``$defs`` holds the classes,
    but a validator given this document needs to be told which of them a
    document may be. Absent it, the schema accepts anything.
    """
    from delfin.ontology.core.registry import Registry

    reg = Registry("measurements")
    reg.register_class("Measurement", _Measurement)
    reg.seal()
    document = reg.schemas()
    assert document["anyOf"] == [{"$ref": "#/$defs/Measurement"}]
    assert document["anyOf"][0]["$ref"].split("/")[-1] in document["$defs"]


def test_an_empty_registry_does_not_claim_an_entry_point():
    """The other side: ``anyOf: []`` would be a document that accepts nothing.

    An empty sealed registry must omit the key rather than emit an empty list.
    """
    from delfin.ontology.core.registry import Registry

    reg = Registry("empty")
    reg.seal()
    assert "anyOf" not in reg.schemas()


# -- the two guards that were only reachable by one spelling ----------------

def test_a_base_declared_with_an_offset_is_refused():
    """Named input: ``base=True`` with factor 1 but offset 20 (a temperature
    scale declared as the reference). Offset 0 is the only base that a
    conversion can reach itself from without a shift."""
    from delfin.ontology.core import units

    saved = dict(units._TABLE), dict(units._BASE)
    units._TABLE.clear()
    units._BASE.clear()
    try:
        with pytest.raises(units.UnitError, match="factor .*offset"):
            units.register_unit(
                units.UnitDef("shifted-base", "temperature", 1.0,
                              offset=20.0, base=True))
    finally:
        units._TABLE.clear()
        units._TABLE.update(saved[0])
        units._BASE.clear()
        units._BASE.update(saved[1])


def test_an_identifier_value_of_the_wrong_type_is_refused():
    """Named input: an integer value where a string belongs.

    ``not isinstance(self.value, str)`` is a separate clause from the empty
    check: an int reaches a scheme's ``check`` and fails there with a
    TypeError from inside a regex, not with the refusal that names the field.
    """
    from delfin.ontology.core.identifier import Identifier, IdentifierScheme

    identifier_scheme = IdentifierScheme(name="numcheck")
    from delfin.ontology.core import identifier

    identifier.register_scheme(identifier_scheme)
    with pytest.raises(ValueError, match="non-empty value"):
        Identifier(scheme="numcheck", value=12345)
