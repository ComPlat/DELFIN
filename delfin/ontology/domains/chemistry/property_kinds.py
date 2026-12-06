"""The property kinds DELFIN produces, and what each one is stated in.

Decision E2 names the first kinds a specialist needs: an S1 and a T1 energy,
their difference (E_ST), the RISC rate of a TADF emitter, and a redox
potential against a named electrode in a named solvent -- plus the basic
energies those derive from (an electronic energy, a ZPE, a Gibbs energy at a
temperature).

Each kind declares the unit it is stated in when nothing says otherwise, and
:class:`~delfin.ontology.core.registry.PropertyKind` derives its dimension from
that unit rather than from a second declaration -- two places that disagree
about a kind's dimension would both be "right".

``external`` records the external vocabulary term where one is KNOWN, for the
mapping table the draft's section 6 asks for. It is empty for every kind here,
deliberately: no CHEMINF term id was verifiable while this was written, and a
plausible-looking id that nobody checked is worse than an empty cell -- it
reads as a mapping and is not one. Filling these in is step 5 (the export),
against the ontology itself rather than from memory.

Every kind here is one DELFIN already computes: ``energies.py`` and
``esd_results.py`` for the energies, ``esd_results.py`` for the rates,
``cli_calculations.py`` for a redox potential, ``pka.py`` for a pKa,
``hyperpol.py`` for beta_HRS, ``stability_constant.py`` for the Gibbs
energies of a cycle. A kind nothing produced would describe a value no run
can supply.
"""

from __future__ import annotations

from delfin.ontology.core.registry import PropertyKind

PROPERTY_KINDS = (
    # ---- energies --------------------------------------------------------
    PropertyKind(
        "electronic_energy", "[Eh]",
        "The final single-point electronic energy of a calculation."),
    PropertyKind(
        "zpe", "[Eh]",
        "The zero-point energy correction."),
    PropertyKind(
        "gibbs_energy", "[Eh]",
        "The Gibbs free energy at a stated temperature, without the "
        "electronic energy unless the kind says so.",
    ),
    PropertyKind(
        "enthalpy", "[Eh]",
        "The enthalpy at a stated temperature.",
    ),
    # ---- excited states --------------------------------------------------
    PropertyKind(
        "s1_energy", "eV",
        "The energy of the first singlet excited state, relative to S0.",
    ),
    PropertyKind(
        "t1_energy", "eV",
        "The energy of the lowest triplet state, relative to S0.",
    ),
    PropertyKind(
        "delta_e_st", "eV",
        "The singlet-triplet gap E(S1) - E(T1). Derived from the S1 and T1 "
        "energies of ONE method; the rule that enforces that is step 3.",
    ),
    PropertyKind(
        "soc", "cm-1",
        "A spin-orbit coupling matrix element. cm-1 is ORCA's own unit for "
        "it, which is why it is not stated in an energy unit here.",
    ),
    # ---- rates -----------------------------------------------------------
    PropertyKind(
        "k_risc", "s-1",
        "The reverse intersystem crossing rate constant, T1 -> S1.",
    ),
    PropertyKind(
        "k_isc", "s-1",
        "The intersystem crossing rate constant, S1 -> T1.",
    ),
    PropertyKind(
        "k_r", "s-1",
        "A radiative rate constant (fluorescence k_F or phosphorescence "
        "k_P), as the ESD module reports it.",
    ),
    # ---- electrochemistry ------------------------------------------------
    PropertyKind(
        "redox_potential", "V",
        "A redox potential against a NAMED reference electrode in a NAMED "
        "solvent. The electrode is the property's ``reference`` field, never "
        "part of the unit: 'V vs SHE' and 'V vs Fc/Fc+' are one unit and two "
        "different results.",
    ),
    PropertyKind(
        "pka", "1",
        "A pKa. Dimensionless, and stated with the reference acid and the "
        "solvent it was computed relative to.",
    ),
    # ---- vibrations and spectra ------------------------------------------
    PropertyKind(
        "imaginary_mode_count", "1",
        "How many imaginary vibrational modes a structure has. The one "
        "quantity in this list whose zero is meaningful.",
    ),
    PropertyKind(
        "wavenumber", "cm-1",
        "A vibrational mode's wavenumber.",
    ),
    # ---- response properties ---------------------------------------------
    PropertyKind(
        "beta_hrs", "1",
        "The hyper-Rayleigh scattering first hyperpolarisability. DELFIN "
        "reports it in atomic units and in esu; ``1`` here means the value "
        "carries its unit in its own conditions, because the two esu "
        "conventions DELFIN writes (10^-30 esu and plain esu) differ by 30 "
        "orders of magnitude and a table entry would have to pick one.",
    ),
    PropertyKind(
        "dipole_moment", "D",
        "The magnitude of the molecular dipole moment.",
    ),
)

#: The kinds decision E2 names for the first two reference specialists.
FIRST_SPECIALIST_KINDS = ("delta_e_st", "s1_energy", "t1_energy",
                          "k_risc", "redox_potential")
