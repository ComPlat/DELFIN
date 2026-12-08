"""The chemistry domain pack: DELFIN's result vocabulary, built from the core.

This is the FIRST domain, not the framework. Every class below is a dataclass
built out of :mod:`delfin.ontology.core` types -- an Entity carries its
provenance relations, a Property carries Quantities -- and is declared to a
:class:`~delfin.ontology.core.registry.Registry` the same way an unrelated
domain's classes are. ``test_core_is_domain_neutral`` in
``tests/test_ontology_core_and_chemistry_pack.py`` constructs a registry under
a second, non-chemical domain name through that same class; if core ever needs
a line for chemistry, that is where it shows.

The classes are the draft's section 2, and the field names follow the draft's
table where it names one:

    Compound, Species, Structure, ConformerEnsemble, Method, Program,
    Calculation, Property, Spectrum, Run, Agent

Two naming decisions, both because a word already means something else here:

* **Station graph**, not "topology". In DELFIN, "topology" is MOLECULAR
  topology and has a hard gate of its own (``delfin/topology_hard_gate.py``);
  the specialist workflow stations are a different thing and are called a
  *station graph* throughout this package's docs. Nothing here touches
  ``topology_hard_gate`` or the specialist frame's use of the word.
* **Property** is a separate entity from the class it describes: an energy is
  not a Property of a species but an entity whose ``of`` names the species.
  That is what lets one Property be derived from two others (an E_ST from an
  S1 and a T1) without hanging the derivation off the species.

Nothing here computes. A value the domain reports comes from a DELFIN module
that already computes it, and the adapters in
:mod:`delfin.ontology.domains.chemistry.adapters` are the only code that
builds these classes from DELFIN's own results -- READ-ONLY, by calling the
modules, never by modifying them.
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Optional, Tuple

from delfin.ontology.core.identifier import Identifier
from delfin.ontology.core.prov import Activity, Agent, Entity
from delfin.ontology.core.quantity import Quantity


# ---------------------------------------------------------------------------
# Chemical identity
# ---------------------------------------------------------------------------

@dataclass(frozen=True)
class Compound(Entity):
    """A chemical identity: the same molecule however it is later computed.

    ``identifiers`` is a tuple of :class:`Identifier` rather than a set of
    strings, so that a SMILES and an InChIKey cannot be compared as if they
    answered the same question. ``name`` is for a person, never for matching.
    """

    kind: str = "Compound"
    identifiers: Tuple[Identifier, ...] = ()
    name: str = ""
    #: Where the record came from ("user", "ChEBI", "paper SI"), for a reader
    #: who needs to know whether the identity was curated or typed in.
    source: str = ""


@dataclass(frozen=True)
class Species(Entity):
    """One state of a Compound: a charge, a multiplicity, a protonation state.

    ``spin_state`` carries OCCUPIER's own vocabulary where the run used it,
    because "triplet" and "Ms = 0 sublevel" are not the same claim and the
    result gate has to be able to tell which was meant.
    """

    kind: str = "Species"
    compound: str = ""                 # an id of a Compound
    charge: int = 0
    multiplicity: int = 1
    #: OCCUPIER's spin label where one applies; empty when nothing selected it.
    spin_state: str = ""
    #: "neutral" / "protonated" / "deprotonated" / "oxidized" / "reduced"
    protonation_state: str = ""
    redox_state: str = ""


@dataclass(frozen=True)
class Structure(Entity):
    """A 3D geometry of a Species, and what produced it.

    ``coordinates`` is an XYZ block as a string. It is not parsed here: a
    geometry is a large value and the domain that owns geometry
    (``delfin.xyz_io``, ``delfin.esd_input_generator``) already parses it.
    Storing the block verbatim is what keeps a structure reproducible.

    ``optimised_with`` names a Calculation, not a Method: the geometry is a
    result of a run, and the method of that run is the run's, not the
    structure's -- copying it here would let the two disagree.
    """

    kind: str = "Structure"
    species: str = ""
    coordinates: str = ""
    #: "input" / "CREST" / "GOAT" / "Opt" -- how this geometry arose.
    origin: str = ""
    optimised_with: str = ""           # an id of a Calculation


@dataclass(frozen=True)
class ConformerEnsemble(Entity):
    """A set of Structures of one Species, with Boltzmann weights where known.

    ``weights`` is a tuple of (structure id, weight) pairs; a weight is a
    Quantity in ``1`` (a fraction), not a bare float, because "0.62" alone
    does not say whether it is a fraction or a percentage.
    """

    kind: str = "ConformerEnsemble"
    species: str = ""
    members: Tuple[str, ...] = ()
    weights: Tuple[Tuple[str, Quantity], ...] = ()
    #: The energy window the search kept, when it was stated.
    energy_window: Optional[Quantity] = None


# ---------------------------------------------------------------------------
# How it was computed
# ---------------------------------------------------------------------------

@dataclass(frozen=True)
class Program(Agent):
    """The software that did the work: name, version, build.

    A PROV **Agent**, not an Entity: a program is what an activity is
    associated with (``prov:wasAssociatedWith``), and
    :meth:`~delfin.ontology.core.prov.Provenance.dangling_references` requires
    every ``associated_with`` id to reach an agent. ``version`` is the core
    Agent's own field.

    A version is required in spirit but not in type: an empty ``version`` is
    a warning a rule reports, so that a run recorded before the version was
    captured reads as a warning and not as a Program that had no version.
    No such rule is registered yet -- the two this pack registers are in
    :mod:`delfin.ontology.domains.chemistry.rules`, and this sentence names
    none of them.
    """

    kind: str = "Program"
    name: str = ""
    build: str = ""


@dataclass(frozen=True)
class Method(Entity):
    """The level of theory, in the words DELFIN's CONTROL uses.

    ``solvent_model`` and ``solvent`` are separate fields on purpose: "CPCM"
    with no solvent and "gas phase" are different methods, and a method that
    names a solvation model but no solvent is an inconsistency no rule
    currently reports (the two registered rules are in
    :mod:`delfin.ontology.domains.chemistry.rules`).

    ``composite`` names a composite scheme ("PBE0-D4/def2-TZVP//def2-SVP" as
    a single declaration) where the run uses one, so that a derived quantity
    can be checked against the scheme it declares instead of against one
    functional.
    """

    kind: str = "Method"
    functional: str = ""
    basis: str = ""
    #: "D3BJ", "D4", ... ; empty is a method with no dispersion correction.
    dispersion: str = ""
    ri: str = ""
    relativity: str = ""
    solvent_model: str = ""
    solvent: str = ""
    #: "GFN2-xTB", "ANI-2x", ... for a semi-empirical or MLIP level; empty
    #: when the method is a functional/basis pair.
    semiempirical: str = ""
    composite: str = ""


@dataclass(frozen=True)
class Calculation(Activity):
    """One concrete run: a kind, what it used, and what it produced.

    ``calculation_type`` is DELFIN's own vocabulary ("SP", "Opt", "Freq",
    "TDDFT", "ESD", "TS", "IRC", "GOAT", "CREST", "NEB"), because that is the
    word the CONTROL files and the result checks already use.

    ``status`` says how the run ended, in one of a fixed set, so a rule can
    refuse a property from a run that did not finish without parsing prose.
    """

    kind: str = "Calculation"
    calculation_type: str = ""
    method: str = ""                   # an id of a Method
    program: str = ""                  # an id of a Program
    #: Ids of the structures it was run on.
    structures: Tuple[str, ...] = ()
    #: "succeeded" / "failed" / "running" / "unknown"
    status: str = ""
    #: Free-form settings that are not method: charge, multiplicity, nroots,
    #: temperature. Kept as strings where a number would pretend to a
    #: precision the CONTROL does not carry.
    settings: Tuple[Tuple[str, str], ...] = ()


# ---------------------------------------------------------------------------
# What came out
# ---------------------------------------------------------------------------

@dataclass(frozen=True)
class Property(Entity):
    """One result value, with its unit, its uncertainty and its derivation.

    A Property is an Entity, so it carries ``generated_by`` (the Calculation
    that produced it), ``derived_from`` (the Properties it was computed from)
    and ``attributed_to`` (the Agent that reports it). Those three relations
    are what makes a number traceable; ``of`` names the species or structure
    the property is about, which is a different question and is not provenance.

    ``kind`` is a registered property kind
    (:data:`PROPERTY_KINDS`), not free text: a rule compares two properties
    only when their kinds match, and free text would let "E_ST" and "EST"
    look like two different quantities.
    """

    kind: str = "Property"
    property_kind: str = ""
    value: Optional[Quantity] = None
    #: What the property is about: a species or structure id.
    of: str = ""
    #: The reference an energy or a potential is stated against
    #: ("SHE", "Fc/Fc+", "0 K", "electronic energy"). Empty where the kind has
    #: no reference, which is what the domain's rules check.
    reference: str = ""
    #: Benchmark accuracy where it is known, as a Quantity in the same
    #: dimension as ``value``; None means "not stated", never "zero".
    #: A Quantity and not a note, because "+/- 0.15" without a unit is the
    #: defect this type exists to stop -- and a bare str let a caller put a
    #: free-text remark where an uncertainty belongs.
    uncertainty_note: Optional[Quantity] = None


@dataclass(frozen=True)
class Spectrum(Entity):
    """A result over an axis: an axis, its unit, a broadening, and lines.

    ``lines`` is a tuple of (position, intensity) Quantities. ``broadening``
    is a Quantity in ``cm-1`` or ``nm`` (a FWHM) and is REQUIRED to be present
    for a spectrum meant to be compared with experiment -- the draft's rule.
    An empty ``broadening`` is a warning a rule could report rather than a
    construction error, because a stick spectrum is a legitimate object. No
    such rule is registered yet.
    """

    kind: str = "Spectrum"
    spectrum_type: str = ""            # "IR" / "UV-Vis" / "NMR"
    property_kind: str = ""            # the axis's kind
    axis_unit: str = ""
    broadening: Optional[Quantity] = None
    lines: Tuple[Tuple[Quantity, Quantity], ...] = ()
    of: str = ""


@dataclass(frozen=True)
class Run(Entity):
    """A whole DELFIN run: its CONTROL, its directory, its workflow, its time.

    ``workflow`` is DELFIN's word ("OCCUPIER", "classic", "manually"), and
    ``directory`` is a path as the run recorded it -- not resolved against
    this machine, because a run's provenance should not change with where it
    is read.
    """

    kind: str = "Run"
    workflow: str = ""
    directory: str = ""
    control: Tuple[Tuple[str, str], ...] = ()
    started_at: str = ""
    ended_at: str = ""
    #: Ids of the Calculations in this run.
    calculations: Tuple[str, ...] = ()
    #: An id of the Agent (person or specialist) who started it.
    started_by: str = ""


@dataclass(frozen=True)
class SpecialistAgent(Agent):
    """An Agent that is a person or a specialist, with the rules it applied.

    Named ``SpecialistAgent`` rather than ``Agent`` so that the core's Agent
    stays the only thing called Agent; ``rules_version`` is what makes a
    specialist's verdict reproducible after its rules change.
    """

    kind: str = "Specialist"
    model: str = ""
    rules_version: str = ""


#: Every class of this domain, keyed by the kind its schema is generated for.
CLASSES = {
    "Compound": Compound,
    "Species": Species,
    "Structure": Structure,
    "ConformerEnsemble": ConformerEnsemble,
    "Program": Program,
    "Method": Method,
    "Calculation": Calculation,
    "Property": Property,
    "Spectrum": Spectrum,
    "Run": Run,
    "Specialist": SpecialistAgent,
}
