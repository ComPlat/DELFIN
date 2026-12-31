"""The chemistry pack's unit vocabulary, declared to the core's one table.

The core registers SI bases only (``J``, ``J/mol``, ``m``, ``s``, ``s-1``,
``K``, ``mol``, ``kg``, ``g``, ``Pa``, ``V``, ``A``, ``W``, ``C m``, ``1``).
Everything a chemist writes instead of those is declared HERE, through
:func:`delfin.ontology.core.units.register_unit` -- the same public call a
materials or biology pack would use for ``GPa``, ``eV/atom``, ``Da`` or
``mM``. That ``[Eh]``, ``kcal/mol``, ``cm-1``, ``Ang`` and ``D`` arrive this
way and not from core is the whole point of item 1 of the rework, and
``tests/test_the_ontology_core_names_no_domain_vocabulary.py`` reads core's
source to keep it that way.

Why every energy here is a MOLAR energy
======================================
ORCA prints a molecular energy in Eh, E_ST is quoted in eV, a barrier in
kcal/mol, a mode in cm-1, and chemists move between them by N_A and h*c.
DELFIN's own modules convert with that convention, so the pack encodes it.

They are registered in the **molar_energy** dimension, not the core's
**energy** (whose base is the joule): a molar energy is a different quantity,
and a per-particle one needs an explicit division by N_A. The bare ``kcal``
is therefore refused while ``kcal/mol`` is known.

Where the numbers come from: one source
=======================================
The Hartree conversions and the calorie are written ONCE, in
:mod:`delfin.common.units` (CODATA 2018), and this module reads them from
there: ``[Eh]`` is ``HARTREE_TO_KJ_MOL`` kJ/mol, ``eV`` is ``[Eh]`` divided by
``HARTREE_TO_EV``, and ``kcal/mol`` is ``KCAL_TO_KJ`` kJ/mol. A conversion
through this table and the same conversion through ``delfin.common.units``
are therefore one number. The table adds only what has no home there: the
wavenumber (from the exact SI constants ``h``, ``c`` and ``N_A``), the
angstrom and the Debye (exact by definition). ``tests/
test_the_ontology_takes_its_energy_factors_from_one_source.py`` refuses a
second copy of any of those numbers anywhere under ``delfin/ontology``.

Registration timing
===================
The registrations run in this module's body, and
:mod:`delfin.ontology.domains.chemistry` imports it before ``property_kinds``:
a PropertyKind refuses an unknown unit when constructed. Importing the pack
twice is safe because the module body runs once.
"""

from __future__ import annotations

from delfin.common.units import HARTREE_TO_EV, HARTREE_TO_KJ_MOL, KCAL_TO_KJ
from delfin.ontology.core.units import (
    AVOGADRO_PER_MOL,
    PLANCK_J_S,
    SPEED_OF_LIGHT_M_S,
    UnitDef,
    register_alias,
    register_unit,
)

#: 1 Eh in J per mole, from the one Hartree conversion DELFIN states.
HARTREE_MOLAR_J = HARTREE_TO_KJ_MOL * 1000.0
#: 1 eV in J per mole, stated against the Hartree so that 1 Eh converts to
#: exactly ``HARTREE_TO_EV`` eV here as it does in ``delfin.common.units``.
EV_MOLAR_J = HARTREE_MOLAR_J / HARTREE_TO_EV
#: 1 kcal/mol in J per mole: the thermochemical calorie, exact by definition.
KCAL_MOLAR_J = KCAL_TO_KJ * 1000.0
#: 1 cm-1 in J per mole: h * c * (100 m^-1) times N_A, all three exact SI
#: defining constants.
WAVENUMBER_MOLAR_J = PLANCK_J_S * SPEED_OF_LIGHT_M_S * 100.0 * AVOGADRO_PER_MOL

#: 1 D = 1e-18 statC cm. One statC = 1/(2.99792458e9) C = 3.335640952e-10 C,
#: so 1 D = 1e-18 * 3.335640952e-10 C * 1e-2 m = 3.335640952e-30 C m --
#: the textbook value, and 1e-21/c with c in m/s reproduces it exactly
#: (checked numerically; 1e-20/c is ten times too large, a factor this
#: ontology got wrong before it was measured).
DEBYE_C_M = 1e-21 / SPEED_OF_LIGHT_M_S

#: The chemistry vocabulary. Registered in this order so that each factor-1
#: base precedes the units derived from it.
CHEMISTRY_UNITS = (
    # ---- molar energy (base: J/mol, registered by core) -------------------
    UnitDef("[Eh]", "molar_energy", HARTREE_MOLAR_J,
            derivation="delfin.common.units.HARTREE_TO_KJ_MOL (CODATA 2018), "
                       "in J/mol"),
    UnitDef("eV", "molar_energy", EV_MOLAR_J,
            derivation="[Eh] / delfin.common.units.HARTREE_TO_EV "
                       "(CODATA 2018); equal to e * N_A"),
    UnitDef("kJ/mol", "molar_energy", 1000.0,
            derivation="kJ per mole"),
    UnitDef("kcal/mol", "molar_energy", KCAL_MOLAR_J,
            derivation="delfin.common.units.KCAL_TO_KJ, the thermochemical "
                       "calorie (exact), per mole"),
    UnitDef("cm-1", "molar_energy", WAVENUMBER_MOLAR_J,
            derivation="h * c * (100 m^-1) times N_A"),
    # ---- the dimensionless ratio of the NMR shift scale --------------------
    # ORCA's CHEMICAL SHIELDING SUMMARY is in ppm, and a chemical shift is
    # delta = sigma_ref - sigma_calc in the SAME ppm: 1 ppm = 1e-6, a pure
    # number ratio. It is its OWN dimension, not part of ``dimensionless``:
    # the core registers ``1`` as that dimension's only factor-1 base and a
    # second base is refused, and a rule must not compare a shift (5e-6 as a
    # pure number) with a Boltzmann fraction (0.62) as if both were
    # "dimensionless". The factor is the SI prefix micro, exact, and the
    # unit is its own dimension's base (factor 1 in that dimension, the
    # micro carried by the code).
    UnitDef("ppm", "ratio_ppm", 1.0, base=True,
            derivation="the SI prefix micro (1e-6) as a pure ratio; the unit "
                       "ORCA's NMR shieldings and chemical shifts are stated "
                       "in"),
    # ---- molar absorptivity of an IR mode ----------------------------------
    # ORCA's IR SPECTRUM table prints intensities in km/mol (integrated
    # absorption per mole). A molar energy dimension would be the wrong
    # dimension for it; this is its own, base factor 1.
    UnitDef("km/mol", "molar_absorption", 1.0, base=True,
            derivation="kilometre per mole, the unit ORCA prints IR "
                       "intensities in"),
    # ---- length (base: m, registered by core) -----------------------------
    UnitDef("Ang", "length", 1e-10, derivation="Angstrom = 1e-10 m"),
    # ---- electric dipole moment (base: C m, registered by core) -----------
    UnitDef("D", "electric_dipole_moment", DEBYE_C_M,
            derivation="Debye = 1e-18 statC cm = 3.335640952e-30 C m "
                       "= 1e-21 / c, c in m/s"),
    # ---- first hyperpolarisability (base: C^3 m^3 J-2) --------------------
    # The SI product is the code, and it is the only code: a bare ``a.u.``
    # would say "atomic units" without saying which ones, and the atomic unit
    # of a length, an energy and a beta are three different units. A result
    # quoted in the atomic unit of beta (e^3 a0^3 Eh^-2, about
    # 3.2064e-53 C^3 m^3 J^-2) carries it as a CONDITION, the same way the
    # esu form does. No factor for it is stated here: no adapter converts a
    # beta yet, and a constant nothing reads is a number nobody checks.
    UnitDef("C^3 m^3 J-2", "first_hyperpolarizability", 1.0, base=True,
            derivation="the SI product of charge^3, length^3 and energy^-2"),
)


#: Spellings a chemist writes, each mapped to the code this pack registered.
#: Kept here rather than in core for the same reason the codes are: the
#: vocabulary of a science is that science's. Two spellings are deliberately
#: ABSENT -- ``au``/``a.u.`` (atomic units in a result, an arbitrary detector
#: reading in the lab kernel: two meanings) and the bare ``kcal`` (no way to
#: tell a molar energy from a per-particle one).
CHEMISTRY_ALIASES = (
    ("hartree", "[Eh]"), ("hartrees", "[Eh]"), ("eh", "[Eh]"),
    ("ev", "eV"),
    ("kj mol-1", "kJ/mol"), ("kjmol-1", "kJ/mol"),
    ("kcal mol-1", "kcal/mol"), ("kcal/mol-1", "kcal/mol"),
    ("cm^-1", "cm-1"), ("cm**-1", "cm-1"), ("cm\u207b\u00b9", "cm-1"),
    ("1/cm", "cm-1"), ("wavenumber", "cm-1"),
    ("angstrom", "Ang"), ("angstroem", "Ang"), ("\u00c5", "Ang"),
    ("debye", "D"),
)


def register() -> None:
    """Register this pack's units and spellings into the core's one table.

    Called once from the module body. :func:`register_unit` refuses a
    duplicate code, so a caller must not call this a second time. It is a
    function rather than only a loop so a test can name the population.
    """
    for unit in CHEMISTRY_UNITS:
        register_unit(unit)
    for spelling, code in CHEMISTRY_ALIASES:
        register_alias(spelling, code)


register()
