"""The property kinds DELFIN produces, and what each one is stated in.

Decision E2 names the first kinds a specialist needs: an S1 and a T1 energy,
their difference (E_ST), the RISC rate of a TADF emitter, and a redox
potential against a named electrode in a named solvent -- plus the basic
energies those derive from (an electronic energy, a ZPE, a Gibbs energy at a
temperature).

Each kind declares the unit it is stated in when nothing says otherwise, and
:class:`~delfin.ontology.core.registry.PropertyKind` derives its dimension from
that unit rather than from a second declaration -- two places that disagree
about a kind's dimension would both be "right". The units themselves are the
chemistry pack's own codes, registered in :mod:`.units`; this module is
imported after it (see :mod:`delfin.ontology.domains.chemistry`).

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
        "The Gibbs free energy at a stated temperature, INCLUDING the "
        "electronic energy. This is ORCA's 'Final Gibbs free energy' line: "
        "it is the energy a reaction or a cycle is considered at, so adding "
        "the electronic energy to it again would count it twice."),
    PropertyKind(
        "enthalpy", "[Eh]",
        "The enthalpy at a stated temperature, INCLUDING the electronic "
        "energy, for the same reason as gibbs_energy."),
    # ---- excited states --------------------------------------------------
    PropertyKind(
        "s1_energy", "eV",
        "The energy of the first singlet excited state, relative to S0."),
    PropertyKind(
        "t1_energy", "eV",
        "The energy of the lowest triplet state, relative to S0."),
    PropertyKind(
        "delta_e_st", "eV",
        "The singlet-triplet gap E(S1) - E(T1). Derived from the S1 and T1 "
        "energies of ONE calculation; rule_delta_e_st_from_one_calculation "
        "enforces it."),
    PropertyKind(
        "soc", "cm-1",
        "A spin-orbit coupling matrix element, in cm-1 because that is the "
        "unit ORCA prints it in. Its dimension is therefore molar_energy, "
        "like every cm-1 quantity in this pack (see units.py); a rule that "
        "must not compare an SOC with an energy compares KINDS."),
    # ---- rates -----------------------------------------------------------
    PropertyKind(
        "k_risc", "s-1",
        "The reverse intersystem crossing rate constant: a triplet to an "
        "EXCITED singlet (T1 -> S1, T2 -> S1)."),
    PropertyKind(
        "k_isc", "s-1",
        "An intersystem crossing rate constant other than the reverse one: "
        "a singlet to a triplet (S1 -> T1), or a triplet to the ground state "
        "(T1 -> S0)."),
    PropertyKind(
        "k_r", "s-1",
        "A radiative rate constant (fluorescence k_F or phosphorescence "
        "k_P), as the ESD module reports it."),
    # ---- electrochemistry ------------------------------------------------
    PropertyKind(
        "redox_potential", "V",
        "A redox potential against a NAMED reference electrode in a NAMED "
        "solvent. The electrode is the property's ``reference`` field, never "
        "part of the unit: 'V vs SHE' and 'V vs Fc/Fc+' are one unit and two "
        "different results."),
    PropertyKind(
        "pka", "1",
        "A pKa. Dimensionless, and stated with the reference acid and the "
        "solvent it was computed relative to."),
    # ---- vibrations and spectra ------------------------------------------
    PropertyKind(
        "imaginary_mode_count", "1",
        "How many imaginary vibrational modes a structure has. The one "
        "quantity in this list whose zero is meaningful."),
    PropertyKind(
        "wavenumber", "cm-1",
        "A vibrational mode's wavenumber. Held in the same dimension as a "
        "molar energy because that is what ORCA prints and what every "
        "conversion in DELFIN assumes; see domains/chemistry/units.py."),
    # ---- response properties ---------------------------------------------
    PropertyKind(
        "beta_hrs", "C^3 m^3 J-2",
        "The hyper-Rayleigh scattering first hyperpolarisability, in the SI "
        "product C^3 m^3 J^-2. DELFIN usually prints it in its atomic unit "
        "(e^3 a0^3 Eh^-2 = 3.206e-53 C^3 m^3 J^-2) and also quotes esu; all "
        "three are CONDITIONS of the property, never its unit, because a bare "
        "'a.u.' does not say which atomic unit and an esu figure depends on "
        "which series convention defined beta (the T, B, B* and X conventions "
        "differ by numerical factors, Willetts et al., J. Chem. Phys. 97, "
        "7590 (1992))."),
    PropertyKind(
        "dipole_moment", "D",
        "The magnitude of the molecular dipole moment."),
    # ---- the step-2 result adapters (NMR, UV-vis, IR, redox, OCCUPIER,
    # CREST, energetic span). Each kind below is the unit its READER states
    # the value in; an adapter never converts what the program printed.
    PropertyKind(
        "chemical_shift", "ppm",
        "An NMR chemical shift delta = sigma_ref - sigma_calc, in ppm, with "
        "the TMS reference it was computed against as a condition -- "
        "nmr_spectrum.NMRShielding.chemical_shift. A shieldings summary "
        "without that reference is a number against an unstated zero."),
    PropertyKind(
        "transition_energy", "eV",
        "One electronic excitation energy as the TDDFT absorption spectrum "
        "prints it (uv_vis_spectrum.Transition.energy_ev), against the "
        "wavelength_nm and the oscillator strength the same line carries."),
    PropertyKind(
        "oscillator_strength", "1",
        "The oscillator strength f of one electronic transition: a pure "
        "number, the dimensionless ratio a dipole-length f is stated in."),
    PropertyKind(
        "infrared_intensity", "km/mol",
        "An IR mode's absorption intensity in km/mol, the unit ORCA's IR "
        "SPECTRUM table prints it in (ir_spectrum.IRMode.intensity_km_mol)."),
    PropertyKind(
        "spin_contamination", "1",
        "<S**2> minus the ideal S*(S+1) of an open-shell run, the deviation "
        "OCCUPIER reads through delfin.parser "
        "(occupier._orca_s2_deviation). A pure number: <S**2> itself is in "
        "no unit."),
    PropertyKind(
        "relative_energy", "kcal/mol",
        "One CREST conformer's energy relative to the lowest frame of the "
        "ensemble, in kcal/mol -- the CENSO convention "
        "(crest_ensemble.relative_kcal), not the absolute Eh of the frame. "
        "The absolute value stays in the frame's [Eh] record."),
    PropertyKind(
        "energetic_span", "kcal/mol",
        "The energetic span of one catalytic pathway (Kozuch & Shaik): the "
        "effective barrier G(TDTS) - G(TDI) plus the cycle wrap-around, in "
        "the route's unit, kcal/mol (gibbs_profile.analysis.energetic_span "
        "-> types.Span.delta_e)."),
)

#: The kinds decision E2 names for the first two reference specialists.
FIRST_SPECIALIST_KINDS = ("delta_e_st", "s1_energy", "t1_energy",
                          "k_risc", "redox_potential")
