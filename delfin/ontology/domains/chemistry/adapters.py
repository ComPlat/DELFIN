"""Read-only adapters from DELFIN's existing result types to the ontology.

An adapter is a bridge, never a rewrite: it calls DELFIN's real classes
(:class:`delfin.esd_results.StateResult`, :class:`delfin.hyperpol.HyperpolResult`,
:class:`delfin.pka.Species`, ``delfin/energies.py``), reads the values they
already hold, and returns ontology objects. It never modifies the source
module, never monkeypatches it, and never writes to a calculation folder --
the draft's rule that the ontology is a view and a check layer over
workflows that must give identical results.

Every adapter returns ontology objects whose ``generated_by`` /
``derived_from`` ids point at the Calculation / Property the numbers came
from, so the provenance rules can check them without a directory walk.
"""

from __future__ import annotations

import re
from typing import Any, Mapping, Optional

from delfin.ontology.core.identifier import Identifier
from delfin.ontology.core.prov import Activity, Entity, Provenance
from delfin.ontology.core.quantity import Quantity
from delfin.ontology.domains.chemistry.model import (
    Calculation,
    Compound,
    Program,
    Property,
    Species,
    Structure,
)


def compound_from_species_label(label: str, smiles: Optional[str] = None,
                                name: str = "") -> Compound:
    """Build a Compound from the identity fields DELFIN already carries.

    ``delfin.pka.Species`` holds ``smiles``; ``HyperpolResult`` holds
    ``smiles`` too. An InChI or InChIKey DELFIN has not computed is NOT
    invented here: the adapter adds only identifiers the source states.
    """
    identifiers = []
    if smiles:
        identifiers.append(Identifier(scheme="SMILES", value=smiles))
    compound = Compound(id=f"compound-{label}", label=label,
                        identifiers=tuple(identifiers), name=name)
    return compound


def species_from_pka_species(pka_species) -> Species:
    """Build an ontology Species from ``delfin.pka.Species``.

    Reads ``label``, ``charge``, ``multiplicity`` and ``smiles`` from the
    frozen dataclass the protonation workflow already builds (pka.py:115) --
    no field of the source is touched.

    ``protonation_state`` is left EMPTY. The base version derived it from the
    sign of the charge, which is wrong in both directions: a pyridinium (charge
    +1) IS protonated and came out "neutral", and a neutral pyridine (charge
    0) is not neutral in the protonation sense at all. Protonation is a
    statement about which acid lost a proton, and neither ``Species`` nor the
    charge carries it -- pKa works in deprotonation cycles, but nothing on the
    record says which proton is meant. Leaving it empty is the honest value;
    a caller who knows the reaction fills it in.
    """
    compound = compound_from_species_label(pka_species.label, pka_species.smiles)
    return Species(
        id=f"species-{pka_species.label}",
        label=f"{pka_species.label}-species",
        compound=compound.id,
        charge=pka_species.charge,
        multiplicity=pka_species.multiplicity,
        protonation_state="",
    )


def structure_from_esd_state(state_result) -> Structure:
    """Build a Structure record from an ``esd_results.StateResult``.

    A ``StateResult`` carries only the energetic results of one electronic
    state plus the ``source`` path it was parsed from (esd_results.py:86) --
    no coordinates. The adapter records the origin honestly: ``origin``
    names the output file the state was read from, ``coordinates`` stays
    empty because the parsed class does not hold them, and a caller who
    has the geometry attaches it. An empty ``coordinates`` here is the
    adapter refusing to invent geometry, not a broken structure.
    """
    origin = str(state_result.source) if state_result.source else ""
    return Structure(
        id=f"structure-{origin}",
        label=f"{origin}-structure",
        origin=origin,
        coordinates="",
    )


def gibbs_property_from_energies(gibbs_eh: float, calc_label: str,
                            of: str = "",
                            temperature_k: Optional[float] = None) -> Property:
    """Build a Property (``gibbs``) from a Gibbs energy ``delfin/energies.py`` read.

    ``energies.py`` collects Gibbs energies in Hartree; the unit is stated
    as Eh (UCUM ``[Eh]``), the number stays the one the output printed
    (no conversion), and ``generated_by`` names the calculation id so the
    provenance rules can reach the Method behind it.
    """
    conditions = {}
    if temperature_k is not None:
        conditions["temperature_k"] = temperature_k
    quantity = Quantity(value=gibbs_eh, unit="[Eh]", conditions=conditions)
    return Property(
        id=f"property-{calc_label}-gibbs",
        label=f"{calc_label}-gibbs",
        property_kind="gibbs_energy",
        value=quantity,
        of=of,
        generated_by=(calc_label,),
    )


def calculation_property_from_esd_isc(isc_result, calc_id: str,
                                      transition: str = "S1>T1") -> Property:
    """Build a Property from ``esd_results.ISCResult``, kind from the transition.

    ``ISCResult`` holds a RATE and NOTHING that says which way the transition
    goes, so ``transition`` is required: it is the key the summary stores the
    record under (``ESDSummary.isc``, ``"S1>T1(Ms=+1)"``), and it decides the
    property kind.

    ``S1>T1`` is ``k_isc``; ``T1>S1`` is ``k_risc``. The base version wrote
    every ISCResult as ``k_isc``, and DELFIN's own default ``ISCs``
    (``config.py:813``, ``[S1>T1,T1>S1]``) make T1>S1 half of a normal run -- so
    the reverse intersystem crossing rate of every TADF emitter was labelled
    as the forward one. The two are different numbers by orders of magnitude.

    Two records are refused rather than converted:

    * a SUBLEVEL record (``"...(Ms=+1)"``). It is one triplet sublevel's rate;
      the observed rate is the sum (S->T) or the mean (T->S) of the sublevels,
      which :func:`delfin.esd_results.observed_isc_rate` computes -- one
      sublevel is not that number;
    * a record with ``problem`` set. ``rate`` is then present but is not a
      result (K*K too large, ORCA's own complaint), and the report marks it
      ``NOT A RESULT``; writing it as a property would drop that marking.

    The temperature condition is omitted when ``temperature`` is None, rather
    than written as ``temperature_k: null`` -- a condition that says "at no
    temperature" is not the condition of a rate.
    """
    if isc_result.problem:
        raise ValueError(
            "this ISCRecord is not a result: "
            f"{isc_result.problem}; no Property is built from a rate the parse "
            "itself rejected")
    if "(Ms=" in transition:
        raise ValueError(
            f"{transition!r} is one triplet SUBLEVEL's rate, not the observed "
            "rate; sum (S->T) or average (T->S) the sublevels with "
            "esd_results.observed_isc_rate and build the property from that")
    if isc_result.rate is None:
        raise ValueError(
            "ISCResult.rate is None; the ESD parse did not produce a rate "
            f"(problem: {isc_result.problem!r}) -- no Property is built.")
    kind = _isc_property_kind(transition)
    conditions = {}
    if isc_result.temperature is not None:
        conditions["temperature_k"] = isc_result.temperature
    quantity = Quantity(value=isc_result.rate, unit="s^-1", conditions=conditions)
    common = dict(value=quantity, generated_by=(calc_id,))
    # Two literal branches rather than one computed argument, because
    # tests/test_every_adapter_writes_a_registered_property_kind.py reads the
    # AST for the literal kind and refuses a computed one.
    if kind == "k_risc":
        return Property(id=f"property-{calc_id}-k-risc",
                        label=f"{calc_id}-k-risc",
                        property_kind="k_risc", **common)
    return Property(id=f"property-{calc_id}-k-isc",
                    label=f"{calc_id}-k-isc",
                    property_kind="k_isc", **common)


#: One electronic state of an ESD transition label: its multiplicity letter
#: and its index, ``S0``, ``S1``, ``T1``, ``T2`` ...
_STATE = re.compile(r"^([ST])(\d+)$")


def _isc_property_kind(transition: str) -> str:
    """The rate kind of an intersystem crossing, from its two states.

    ``k_risc`` is the REVERSE intersystem crossing: a triplet to an EXCITED
    singlet (``T1>S1``, ``T2>S1``), the up-conversion a TADF emitter relies
    on. Every other singlet/triplet pair is ``k_isc`` -- ``S1>T1`` and also
    ``T1>S0``, the non-radiative crossing to the ground state, which is an
    intersystem crossing but not a reverse one.

    Refused: a label this function cannot read as two states, and a pair of
    one multiplicity (``S1>S0`` is internal conversion, ``T2>T1`` likewise):
    no spin flips, so it is no intersystem crossing of either kind, and
    naming its rate one would be a guess.
    """
    initial, sep, final = str(transition).partition(">")
    first = _STATE.match(initial.strip().upper())
    second = _STATE.match(final.strip().upper())
    if not sep or first is None or second is None:
        raise ValueError(
            f"{transition!r} is not a state transition of the form 'S1>T1'; "
            "the property kind follows from its two states and cannot be "
            "guessed")
    if first.group(1) == second.group(1):
        raise ValueError(
            f"{transition!r} keeps the spin multiplicity, so it is no "
            "intersystem crossing; neither k_isc nor k_risc describes it")
    if first.group(1) == "T" and int(second.group(2)) >= 1:
        return "k_risc"
    return "k_isc"


def calculation_from_hyperpol(hyperpol_result,
                              engine_agent_id: str = "") -> Calculation:
    """Build a Calculation record from ``delfin.hyperpol.HyperpolResult``.

    ``HyperpolResult`` records ``engine`` (e.g. ``"xtb4stda"``), ``preopt``
    and the output paths of the run it drove (hyperpol.py:65). The engine is a
    PROGRAM, which in PROV terms is an Agent, so it goes into
    ``associated_with`` and NOT into ``used``: ``used`` names the entities the
    activity consumed, and a program there is a node of the wrong type that
    ``core.prov.Provenance.dangling_references`` reports. Build the Program
    with :func:`program_from_hyperpol` and pass its id as ``engine_agent_id``.

    The beta_HRS result itself is NOT built here -- it lives in
    ``beta_hrs_file`` and a caller with the parsed value builds the Property,
    because the ontology reads results, not folders.
    """
    return Calculation(
        id=f"calc-{hyperpol_result.label}",
        label=f"{hyperpol_result.label}-hyperpol",
        kind="Calculation",
        calculation_type="SP",
        associated_with=(engine_agent_id,) if engine_agent_id else (),
    )


def program_from_hyperpol(hyperpol_result, version: str = "") -> Program:
    """The Program (a PROV Agent) that ran a hyperpol calculation."""
    engine = str(getattr(hyperpol_result, "engine", "") or "").strip()
    return Program(
        id=f"program:{engine or 'unknown'}",
        label=engine or "unknown",
        kind="Program",
        name=engine,
        version=version,
        role="ran the hyperpolarisability calculation",
    )


def _recorded(value: Any) -> str:
    """A record field as text, empty when it is absent or the placeholder
    :mod:`delfin.provenance_record` writes for a value it could not read."""
    from delfin.provenance_record import MISSING

    text = str(value or "").strip()
    return "" if text == MISSING else text


def program_from_record(record: Mapping[str, Any]) -> Optional[Program]:
    """The program a ``PROVENANCE.json`` names, as a :class:`Program` agent.

    None when the record names neither a program nor a version -- including
    the ``provenance_missing`` placeholder of an unreadable banner -- rather
    than an agent with an empty or placeholder id: an agent nothing can be
    associated with is not a node, and returning one would make the graph
    look complete.
    """
    name = _recorded(record.get("program"))
    version = _recorded(record.get("program_version"))
    if not name and not version:
        return None
    label = " ".join(part for part in (name, version) if part)
    return Program(id=f"program:{label}", kind="Program", label=label,
                   name=name, version=version, role="ran the calculation")


def provenance_from_record(record: Mapping[str, Any]) -> Provenance:
    """Map a :mod:`delfin.provenance_record` dict onto the core's PROV types.

    Field by field, nothing invented:

    * ``step_id`` -> the id of the one Activity (``"run"`` when absent);
      ``result.type`` its kind, ``result.created`` its start. The record does
      not state an end, so ``ended_at`` stays empty.
    * ``input_files[].path`` -> one ``InputFile`` Entity each, USED by the
      activity. An entry that is not a mapping is left out, not named after
      its own repr.
    * ``chain`` -> one ``CalculationResult`` Entity per earlier step, also
      USED by the activity (``prov:used``): the chain is what this step stood
      on. The step's own id and a blank are skipped.
    * ``program`` / ``program_version`` -> a :class:`Program` agent the
      activity is associated with, via :func:`program_from_record`.
    """
    step_id = str(record.get("step_id") or "").strip()
    result = record.get("result") or {}
    activity_id = step_id or "run"

    entities: list[Entity] = []
    for index, entry in enumerate(record.get("input_files") or []):
        if not isinstance(entry, Mapping):
            continue
        name = str(entry.get("path") or entry.get("name") or f"input-{index}")
        entities.append(Entity(id=f"input:{name}", kind="InputFile", label=name))
    for parent in record.get("chain") or []:
        parent = str(parent).strip()
        if parent and parent != step_id:
            entities.append(Entity(id=f"step:{parent}", kind="CalculationResult",
                                   label=parent))

    program = program_from_record(record)
    activity = Activity(
        id=activity_id,
        kind=str(result.get("type") or "calculation"),
        label=activity_id,
        started_at=str(result.get("created") or "").strip(),
        ended_at="",
        used=tuple(e.id for e in entities),
        associated_with=(program.id,) if program is not None else (),
    )
    return Provenance(entities=tuple(entities), activities=(activity,),
                      agents=(program,) if program is not None else ())
