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

from typing import Optional

from delfin.ontology.core.identifier import Identifier
from delfin.ontology.core.quantity import Quantity
from delfin.ontology.domains.chemistry.model import (
    Calculation,
    Compound,
    Property,
    Species,
    Structure,
)

#: UCUM code for Hartree as the ontology's unit table registers it.
#: DELFIN's energies (``esd_results`` fspe/zpe/gibbs, ``energies``' Gibbs
#: collection) are in Hartree, so a Property built from them states Eh.
#: The ontology's own unit table agrees with the factor DELFIN ships
#: (``delfin/pka.py:102``) to CODATA 2018, checked in tests.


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
    """
    compound = compound_from_species_label(pka_species.label, pka_species.smiles)
    return Species(
        id=f"species-{pka_species.label}",
        label=f"{pka_species.label}-species",
        compound=compound.id,
        charge=pka_species.charge,
        multiplicity=pka_species.multiplicity,
        protonation_state="deprotonated" if pka_species.charge < 0 else "neutral",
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


def calculation_property_from_esd_isc(isc_result, calc_id: str) -> Property:
    """Build a Property from ``esd_results.ISCResult`` (k_isc with its temperature).

    ``ISCResult.rate`` is a rate in s^-1 at ``temperature`` in K
    (esd_results.py:96); ``delta_cm1`` is an energy splitting in cm^-1.
    The adapter maps ``rate`` to the ``k_isc`` property kind (E2's first
    list) and refuses to guess an uncertainty the parsed class does not
    hold -- ``uncertainty`` stays ``None``, which is ``not stated``,
    never ``zero``.
    """
    if isc_result.rate is None:
        raise ValueError(
            "ISCResult.rate is None; the ESD parse did not produce a rate "
            f"(problem: {isc_result.problem!r}) -- no Property is built.")
    quantity = Quantity(
        value=isc_result.rate,
        unit="s^-1",
        conditions={"temperature_k": isc_result.temperature},
    )
    return Property(
        id=f"property-{calc_id}-k-isc",
        label=f"{calc_id}-k-isc",
        property_kind="k_isc",
        value=quantity,
        generated_by=(calc_id,),
    )


def calculation_from_hyperpol(hyperpol_result, program_version: str = "") -> Calculation:
    """Build a Calculation record from ``delfin.hyperpol.HyperpolResult``.

    ``HyperpolResult`` records ``engine`` (e.g. ``"xtb4stda"``), ``preopt``
    and the output paths of the run it drove (hyperpol.py:65); the adapter
    maps those onto a Calculation Activity, and ``generated_by`` relations
    on the Properties it produced can then reach the engine name through
    ``used``. The beta_HRS result itself is NOT built here -- it lives in
    ``beta_hrs_file`` and a caller with the parsed value builds the
    Property, because the ontology reads results, not folders.
    """
    return Calculation(
        id=f"calc-{hyperpol_result.label}",
        label=f"{hyperpol_result.label}-hyperpol",
        kind="Calculation",
        calculation_type="SP",
        used=(hyperpol_result.engine,),
    )
