"""The chemistry adapters name a record by what it is, in chemistry and in PROV.

Four defects of the adapters, each with the input that showed it:

* ``T1>S0`` was written as ``k_risc``. Reverse intersystem crossing is the
  up-conversion from a triplet to an EXCITED singlet; ``T1>S0`` is the
  non-radiative intersystem crossing to the ground state, which
  ``delfin.esd_results.observed_isc_rate`` itself lists beside ``T1>S1``.
  ``S1>S0`` (internal conversion) was written as ``k_isc`` although no spin
  flip happens in it.
* A ``Program`` was an ``Entity``. In PROV a program is an Agent -- the core's
  ``prov`` module and the hyperpol adapter both say so -- and an activity's
  ``associated_with`` must reach an agent, so a Program could not stand where
  every docstring put it.
* The PROVENANCE.json mapping made the record's ``chain`` into entities that
  no relation reached: the earlier steps were in the graph and nothing said
  this step used them.
* A record whose banner was unreadable (``program`` = ``provenance_missing``,
  the placeholder ``delfin.provenance_record`` writes) became a program
  called ``provenance_missing``.

The mapping of a PROVENANCE.json lives in the chemistry pack: the record is
the record of a DELFIN calculation folder, so its vocabulary (a program read
from a banner, a calculation result) is not the core's.
"""

from __future__ import annotations

from pathlib import Path

import pytest


def _isc(rate=1.0e6):
    from delfin.esd_results import ISCResult

    return ISCResult(rate=rate, temperature=300.0, delta_cm1=100.0, soc=None,
                     fc_percent=None, ht_percent=None, source=Path("x.out"))


@pytest.mark.parametrize(
    ("transition", "kind"),
    [("S1>T1", "k_isc"), ("S1>T2", "k_isc"), ("T1>S0", "k_isc"),
     ("T1>S1", "k_risc"), ("T2>S1", "k_risc")],
    ids=["S1-T1", "S1-T2", "T1-S0", "T1-S1", "T2-S1"],
)
def test_the_isc_kind_follows_the_states(transition, kind):
    """Named input that failed: ``T1>S0``, which came out ``k_risc``."""
    from delfin.ontology.domains.chemistry.adapters import (
        calculation_property_from_esd_isc)

    prop = calculation_property_from_esd_isc(_isc(), "calc-1", transition)
    assert prop.property_kind == kind


@pytest.mark.parametrize("transition", ["S1>S0", "T2>T1", "S1>T"],
                         ids=["S1-S0", "T2-T1", "no-index"])
def test_a_transition_without_a_spin_flip_is_refused(transition):
    """Named input that failed: ``S1>S0``, which came out ``k_isc``."""
    from delfin.ontology.domains.chemistry.adapters import (
        calculation_property_from_esd_isc)

    with pytest.raises(ValueError):
        calculation_property_from_esd_isc(_isc(), "calc-1", transition)


def test_a_program_is_a_prov_agent():
    """A Program stands in ``agents`` and an activity's ``associated_with``
    reaches it, so the hyperpol graph has no dangling reference."""
    from types import SimpleNamespace

    from delfin.ontology.core.prov import Agent, Provenance
    from delfin.ontology.domains.chemistry.adapters import (
        calculation_from_hyperpol, program_from_hyperpol)

    run = SimpleNamespace(label="dye", engine="xtb4stda")
    program = program_from_hyperpol(run, version="1.0")
    assert isinstance(program, Agent)
    calc = calculation_from_hyperpol(run, engine_agent_id=program.id)
    graph = Provenance(activities=(calc,), agents=(program,))
    assert graph.dangling_references() == ()


def test_the_record_mapping_lives_in_the_chemistry_pack():
    """The core's prov module maps no DELFIN record; the pack does."""
    from delfin.ontology.core import prov
    from delfin.ontology.domains.chemistry import adapters

    assert not hasattr(prov, "from_record")
    assert not hasattr(prov, "program_agent")
    assert callable(adapters.provenance_from_record)


def test_the_activity_uses_the_steps_of_its_chain():
    """Named input: a record whose chain names ``s1`` and ``s0``. Each earlier
    step is an entity this activity USED; before, both were in the graph and
    no relation reached either."""
    from delfin.ontology.domains.chemistry.adapters import provenance_from_record

    graph = provenance_from_record({"step_id": "s2", "chain": ["s1", "s0"],
                                    "input_files": [{"path": "in.inp"}]})
    activity = graph.activities[0]
    used = set(activity.used)
    assert {"step:s1", "step:s0", "input:in.inp"} <= used, used
    assert {e.id for e in graph.entities} <= used
    assert graph.dangling_references() == ()


def test_an_unreadable_banner_is_no_program():
    """Named input: the placeholder ``delfin.provenance_record`` writes when
    the banner could not be read, for program and version alike."""
    from delfin.provenance_record import MISSING
    from delfin.ontology.domains.chemistry.adapters import (
        program_from_record, provenance_from_record)

    record = {"step_id": "s1", "program": MISSING, "program_version": MISSING}
    assert program_from_record(record) is None
    assert provenance_from_record(record).agents == ()
    # The other side: a readable program with a missing version keeps the
    # program and drops only the placeholder.
    agent = program_from_record({"program": "orca", "program_version": MISSING})
    assert agent is not None and agent.version == "" and agent.name == "orca"
