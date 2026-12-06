"""Unit codes, exact conversion factors and dimension checks for quantities.

A quantity without a unit is not a result, and two numbers in different
units are not comparable -- DELFIN has shipped both defects (an E_ST in eV
beside one in cm^-1, a potential in V beside a free energy in Eh). So a
:class:`~delfin.ontology.core.quantity.Quantity` carries a UNIT CODE and the
conversion happens in exactly one place.

One implementation, and this module is the second half of it
============================================================
``delfin/lab/units.py`` already implements the mechanism: a closed table, a
``canonical`` spelling function, ``convert``, ``convert_delta`` and
``UnitError`` on anything unknown. That table is the LAB SAFETY KERNEL's and
its closure is a safety property (a setpoint unit it does not know must be
refused, never guessed), so this module does NOT widen it and does NOT
re-implement it: every code the lab table knows -- ``V``, ``mV``, ``s``, ``K``,
``Hz``, ``%`` -- is resolved by calling the lab table, and
:func:`convert` / :func:`convert_delta` / :func:`canonical` here are thin
dispatchers that hand such a code straight to the lab implementation. A
caller that catches ``UnitError`` catches both, because it is the same class,
imported rather than copied.

What is added here is only what the lab table does not have and chemistry
needs: an energy scale in Hartree and eV, a molar energy, a wavenumber, a
wavelength, a rate constant and a dipole moment. Each factor is derived here
from a CODATA 2018 constant and stated with its derivation instead of copied
from a consumer. ``tests/test_ontology_units_are_codata_exact.py``
recomputes every one of them from the constants below and checks that the
household values DELFIN already ships (627.5094740631 kcal/mol per Hartree in
``api.py``, 219474.63 cm-1 in ``esd_input_generator.py``) agree to the
precision those callers state.

Codes are UCUM (Unified Code for Units of Measure) where UCUM defines one,
because that is the standard the draft names (E4) and because a code is what
round-trips through JSON unchanged. UCUM writes a unit it does not define in
square brackets, which is why the Hartree is ``[Eh]``: the brackets are the
code, not decoration. A dimension name is shared with the lab table where the
dimension is shared (``frequency`` for Hz and s-1), so that a rate constant
and a frequency are comparable within one dimension and cross-dimension
conversions stay refused.

The electrode a potential was measured against is NOT part of a unit code --
"If V vs SHE" cannot be allowed to look like a different unit from "V vs
Fc/Fc+". The reference electrode is a field on the property.
"""

from __future__ import annotations

from dataclasses import dataclass

from delfin.lab import units as _lab
from delfin.lab.units import UnitError

#: CODATA 2018 constants. The electron charge, Planck constant, Boltzmann
#: constant and Avogadro constant are exact by the 2019 SI redefinition; c is
#: exact by definition. Every factor below is built from these alone.
ELEMENTARY_CHARGE_C = 1.602176634e-19
PLANCK_J_S = 6.62607015e-34
SPEED_OF_LIGHT_M_S = 299792458.0
AVOGADRO_PER_MOL = 6.02214076e23
BOHR_RADIUS_M = 5.29177210903e-11
#: The Hartree energy, CODATA 2018.
HARTREE_J = 4.3597447222071e-18
#: 1 Eh in eV, CODATA 2018 -- kept to cross-check the derivation, not to
#: build a factor from (a factor built from a factor hides an error twice).
HARTREE_EV = 27.211386245988
#: Thermochemical calorie, exact by definition: 4.184 J.
CALORIE_J = 4.184
#: 1 cm-1 in J: h * c * (100 m^-1).
WAVENUMBER_J = PLANCK_J_S * SPEED_OF_LIGHT_M_S * 100.0


@dataclass(frozen=True)
class UnitDef:
    """One unit code: its dimension and its factor to the dimension's base.

    ``factor`` converts a VALUE: ``base = value * factor + offset``. A
    temperate scale is the only dimension here with an offset, and it lives
    in the lab table; an energy DIFFERENCE must go through
    :func:`convert_delta`, which ignores an offset.
    """

    code: str
    dimension: str
    factor: float
    offset: float = 0.0
    #: The vocabulary the code is taken from, so a reader knows where to look
    #: the code up.
    vocabulary: str = "UCUM"
    #: How the factor was obtained, printed by the docs and the schema.
    derivation: str = ""


#: The codes this table OWNS. Everything else is the lab table's.
_OWN: dict[str, UnitDef] = {u.code: u for u in (
    # ---- energy (base: J per mole) ----------------------------------------
    # Every one of these is a MOLAR energy, which is what a chemistry number
    # is in practice: ORCA prints a molecular energy in Eh, E_ST is quoted in
    # eV, a barrier in kcal/mol, a mode in cm-1, and chemists move between
    # them by N_A and h*c without ceremony. DELFIN already ships that
    # convention (``api.py:2815`` HARTREE_TO_KCAL = 627.5094740631, and
    # ``esd_input_generator.py:24`` HARTREE_TO_CM1), so the ontology encodes
    # the convention the product uses instead of refusing the conversions
    # every result needs. The bridge is exact and stated per unit:
    #
    #   1 Eh  = 2625.4996394799 kJ/mol = 627.5094740631 kcal/mol
    #         = 27.211386245988 eV    = 219474.6313632 cm-1
    #
    # A per-particle energy is NOT accepted silently: dividing by N_A is the
    # caller's explicit act, because "1 Eh" of a single molecule and
    # "2625.5 kJ/mol" of a mole of them are different statements even though
    # the number is the same.
    UnitDef("[Eh]", "energy", HARTREE_J * AVOGADRO_PER_MOL,
            derivation="Hartree energy (CODATA 2018) times N_A"),
    UnitDef("eV", "energy", ELEMENTARY_CHARGE_C * AVOGADRO_PER_MOL,
            derivation="e * 1 V times N_A; e exact by the 2019 SI"),
    UnitDef("kJ/mol", "energy", 1000.0, derivation="kJ per mole"),
    UnitDef("kcal/mol", "energy", CALORIE_J * 1000.0,
            derivation="thermochemical cal = 4.184 J (exact), per mole"),
    UnitDef("cm-1", "energy", WAVENUMBER_J * AVOGADRO_PER_MOL,
            derivation="h * c * (100 m^-1) times N_A"),
    # ---- length (base: m) -------------------------------------------------
    UnitDef("nm", "length", 1e-9, derivation="SI prefix n on m"),
    UnitDef("Ang", "length", 1e-10, derivation="Angstrom = 1e-10 m"),
    # ---- rate (base: s^-1) ------------------------------------------------
    # A rate CONSTANT k (s^-1) is not a frequency. Both are s^-1, so both
    # carry the lab table's dimension name; the property kind says which one
    # is meant. Converting a rate to a frequency would be the mistake, so no
    # code here invites it.
    UnitDef("s-1", "frequency", 1.0, derivation="base"),
    # ---- dimensionless (base: 1, UCUM's own code for unity) ---------------
    # A pKa, a count of imaginary modes and a Boltzmann weight are all UCUM
    # "1". One dimension is the UCUM answer, and the KNOWN LIMIT is stated
    # rather than papered over with a made-up code: a count and a fraction are
    # then comparable, so a rule that must not confuse them ("exactly one
    # imaginary mode" against "0.5 of the tests passed") compares property
    # KINDS, not dimensions. ``%`` stays the lab table's, factor 1.0 on the
    # percent base, so 0.5 "%" is half a percent and 50.0 "%" is half.
    UnitDef("1", "dimensionless", 1.0,
            derivation="unity; UCUM's code for a dimensionless quantity"),
    # ---- electric dipole moment (base: C m) -------------------------------
    # 1 D = 1e-18 statC cm. One statC = 1/(2.99792458e9) C = 3.335640952e-10 C,
    # so 1 D = 1e-18 * 3.335640952e-10 C * 1e-2 m = 3.335640952e-30 C m --
    # the textbook value, and 1e-21/c with c in m/s reproduces it exactly
    # (checked numerically; 1e-20/c is ten times too large, a factor this
    # module got wrong before it was measured).
    UnitDef("D", "electric_dipole_moment", 1e-21 / SPEED_OF_LIGHT_M_S,
            derivation="Debye = 1e-18 statC cm = 3.335640952e-30 C m "
                       "= 1e-21 / c, c in m/s"),
)}

#: Spellings, mapped to the canonical code. Small and unambiguous on purpose:
#: a spelling that could mean two different units is refused, not guessed
#: (the lab table's rule, same reason).
_ALIASES: dict[str, str] = {
    "hartree": "[Eh]", "hartrees": "[Eh]", "eh": "[Eh]",
    "a.u.": "[Eh]", "au": "[Eh]",          # ORCA prints energies in "Eh"
    "ev": "eV",
    "kj/mol": "kJ/mol", "kJ mol-1": "kJ/mol", "kjmol-1": "kJ/mol",
    "kcal mol-1": "kcal/mol", "kcal/mol-1": "kcal/mol", "kcal": "kcal/mol",
    "cm^-1": "cm-1", "cm**-1": "cm-1", "cm\u207b\u00b9": "cm-1",
    "1/cm": "cm-1", "wavenumber": "cm-1",
    "nanometer": "nm", "nanometre": "nm",
    "angstrom": "Ang", "angstroem": "Ang", "\u00c5": "Ang",
    "s^-1": "s-1", "s**-1": "s-1", "1/s": "s-1", "per second": "s-1",
    "debye": "D",
}


def _lab_owns(code: str) -> bool:
    """Whether ``code`` is a code of the lab table (and so its implementation)."""
    try:
        _lab.canonical(code)
    except _lab.UnitError:
        return False
    return True


def canonical(code: object) -> str:
    """The canonical code for ``code``; ``UnitError`` when there is none.

    A missing, empty, non-string or unknown code is refused -- never
    defaulted, because a quantity whose unit was assumed is a wrong number
    that reads as a right one. Codes of the lab table resolve through
    ``delfin.lab.units.canonical``; the rest through this table.
    """
    if code is None or (isinstance(code, str) and not code.strip()):
        raise UnitError("no unit code given; a quantity without a unit is refused")
    if not isinstance(code, str):
        raise UnitError(f"a unit code must be a string, got {type(code).__name__}")
    s = code.strip()
    if s in _OWN:
        return s
    alias = _ALIASES.get(s, _ALIASES.get(s.lower(), ""))
    if alias:
        return alias
    if _lab_owns(s):
        return _lab.canonical(s)
    raise UnitError(
        f"unknown unit code {s!r}; known here: {', '.join(sorted(_OWN))}; "
        f"known to the lab table: {', '.join(sorted(_lab.known()))}")


def definition(code: object) -> UnitDef:
    """The :class:`UnitDef` for ``code``, owned here or adapted from the lab table."""
    c = canonical(code)
    if c in _OWN:
        return _OWN[c]
    lab = _lab._TABLE[c]                     # the lab table's own definition
    return UnitDef(c, lab.dimension, lab.factor, lab.offset,
                   vocabulary="delfin.lab.units",
                   derivation="the lab safety kernel's table")


def dimension(code: object) -> str:
    """The dimension of ``code`` (``energy``, ``frequency``, ``voltage``, ...)."""
    return definition(code).dimension


def convertible(a: object, b: object) -> bool:
    """Whether a value in ``a`` can be expressed in ``b``."""
    return dimension(a) == dimension(b)


def convert(value: float, from_unit: object, to_unit: object) -> float:
    """``value`` given in ``from_unit`` expressed in ``to_unit``.

    Hands the call to ``delfin.lab.units.convert`` when the lab table owns
    both codes, so its implementation stays the only one; refuses a
    cross-dimension conversion instead of returning a number, because a
    potential in V "converted" to an energy in Eh is the defect this exists
    to stop.
    """
    a, b = definition(from_unit), definition(to_unit)
    if a.dimension != b.dimension:
        raise UnitError(
            f"{a.code} is a {a.dimension}, {b.code} is a {b.dimension}; "
            "they do not convert")
    if a.vocabulary == "delfin.lab.units" and b.vocabulary == "delfin.lab.units":
        return _lab.convert(value, a.code, b.code)
    base = float(value) * a.factor + a.offset
    return (base - b.offset) / b.factor


def convert_delta(delta: float, from_unit: object, to_unit: object) -> float:
    """A DIFFERENCE in ``from_unit`` expressed in ``to_unit`` (no offset).

    An energy difference and a temperature interval are differences: a
    scale's offset does not apply. Delegated to
    ``delfin.lab.units.convert_delta`` when the lab table owns both codes --
    that function is the implementation, this name only extends its reach to
    the codes above.
    """
    a, b = definition(from_unit), definition(to_unit)
    if a.dimension != b.dimension:
        raise UnitError(f"{a.code} and {b.code} do not convert")
    if a.vocabulary == "delfin.lab.units" and b.vocabulary == "delfin.lab.units":
        return _lab.convert_delta(delta, a.code, b.code)
    return float(delta) * a.factor / b.factor


def known() -> frozenset[str]:
    """Every canonical code, this table's and the lab table's."""
    return frozenset(_OWN) | _lab.known()


def own_table() -> dict[str, UnitDef]:
    """A copy of the codes this module adds, keyed by canonical code."""
    return dict(_OWN)
