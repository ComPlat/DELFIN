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
DELFIN already ships that convention (``api.py:2815`` 627.5094740631,
``esd_input_generator.py:24`` 219474.63), so the pack encodes it: 1 Eh =
2625.4996394799 kJ/mol = 627.5094740631 kcal/mol = 27.211386245988 eV =
219474.6313632 cm-1.

They are registered in the **molar_energy** dimension, not the core's
**energy** (whose base is the joule): a molar energy is a different quantity,
and a per-particle one needs an explicit division by N_A. The bare ``kcal``
is therefore refused while ``kcal/mol`` is known.

Registration timing
===================
The registrations run in this module's body, and
:mod:`delfin.ontology.domains.chemistry` imports it before ``property_kinds``:
a PropertyKind refuses an unknown unit when constructed. Importing the pack
twice is safe because the module body runs once.
"""

from __future__ import annotations

from delfin.ontology.core.units import (
    AVOGADRO_PER_MOL,
    BOHR_RADIUS_M,
    CALORIE_J,
    ELEMENTARY_CHARGE_C,
    PLANCK_J_S,
    SPEED_OF_LIGHT_M_S,
    UnitDef,
    register_alias,
    register_unit,
)

#: The Hartree energy, CODATA 2018, in J. This science's constant, held by
#: this science's pack: the core has no reason to know it.
HARTREE_J = 4.3597447222071e-18
#: 1 cm-1 in J: h * c * (100 m^-1).
WAVENUMBER_J = PLANCK_J_S * SPEED_OF_LIGHT_M_S * 100.0

#: 1 Eh in J per mole -- the factor every energy below is stated against.
HARTREE_MOLAR_J = HARTREE_J * AVOGADRO_PER_MOL
#: 1 eV in J per mole: e times one volt, e exact by the 2019 SI.
EV_MOLAR_J = ELEMENTARY_CHARGE_C * AVOGADRO_PER_MOL
#: 1 cm-1 in J per mole: h * c * (100 m^-1) times N_A.
WAVENUMBER_MOLAR_J = WAVENUMBER_J * AVOGADRO_PER_MOL

#: 1 D = 1e-18 statC cm. One statC = 1/(2.99792458e9) C = 3.335640952e-10 C,
#: so 1 D = 1e-18 * 3.335640952e-10 C * 1e-2 m = 3.335640952e-30 C m --
#: the textbook value, and 1e-21/c with c in m/s reproduces it exactly
#: (checked numerically; 1e-20/c is ten times too large, a factor this
#: ontology got wrong before it was measured).
DEBYE_C_M = 1e-21 / SPEED_OF_LIGHT_M_S

#: The atomic unit of the first hyperpolarisability, e^3 a0^3 Eh^-2 in SI
#: (C^3 m^3 J^-2). The textbook value is 3.206e-53 C^3 m^3 J^-2, which this
#: product reproduces; the module's test recomputes it from the constants.
BETA_AU_C3_M3_J2 = (ELEMENTARY_CHARGE_C ** 3 * BOHR_RADIUS_M ** 3
                    / HARTREE_J ** 2)

#: The chemistry vocabulary. Registered in this order so that each factor-1
#: base precedes the units derived from it.
CHEMISTRY_UNITS = (
    # ---- molar energy (base: J/mol, registered by core) -------------------
    UnitDef("[Eh]", "molar_energy", HARTREE_MOLAR_J,
            derivation="Hartree energy (CODATA 2018) times N_A"),
    UnitDef("eV", "molar_energy", EV_MOLAR_J,
            derivation="e * 1 V times N_A; e exact by the 2019 SI"),
    UnitDef("kJ/mol", "molar_energy", 1000.0,
            derivation="kJ per mole"),
    UnitDef("kcal/mol", "molar_energy", CALORIE_J * 1000.0,
            derivation="thermochemical cal = 4.184 J (exact), per mole"),
    UnitDef("cm-1", "molar_energy", WAVENUMBER_MOLAR_J,
            derivation="h * c * (100 m^-1) times N_A"),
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
    # quoted in the atomic unit of beta carries it as a CONDITION (its value
    # is BETA_AU_C3_M3_J2 times the number), the same way the esu form does.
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
