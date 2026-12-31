"""Unit codes, exact conversion factors and dimension checks for quantities.

A quantity without a unit is not a result, and two numbers in different units
are not comparable -- DELFIN has shipped both defects (an E_ST in eV beside one
in another unit, a potential in V beside a free energy). So a
:class:`~delfin.ontology.core.quantity.Quantity` carries a UNIT CODE and the
conversion happens in exactly one place.

This table is the MECHANISM; a domain brings its vocabulary
=========================================================
The codes registered here are the SI bases and derived units every science
shares: ``J``, ``J/mol`` (a dimension of its own: "1 J for one particle" and
"1 J/mol for a mole of particles" differ by N_A and are different statements), ``m``, ``nm``,
``s``, ``s-1``, ``K``, ``mol``, ``kg``, ``g``, ``Pa``, ``V``, ``A``, ``W``,
``Hz``, ``C``, ``C.m`` and ``1``.

Nothing else belongs here. A domain declares its own vocabulary with
:func:`register_unit` -- also what
:meth:`delfin.ontology.core.registry.Registry.register_unit` calls, so the two
cannot disagree (there is one table). The chemistry pack registers the codes a
chemist writes in :mod:`delfin.ontology.domains.chemistry.units`; a materials
pack its own. A core holding any of those would have to change when the next
domain arrived, so it holds none, and
``tests/test_the_ontology_core_names_no_domain_vocabulary.py`` reads this
module's source to check it.

A dimension has ONE designated base, and registration enforces it
===============================================================
A dimension's base is the unit its others are stated against (``J`` for
energy). A second BASE would make the reference point depend on registration
order; a unit of a dimension with no base yet is refused, naming the base to
register first. Factor 1 alone does not make a base: ``Hz`` and ``s-1`` are
both 1/s and both legitimate.

Codes are UCUM where UCUM defines one (the standard the draft names, E4): a
code under the vocabulary "UCUM" is checked against the UCUM grammar at
registration (``ucum_grammar_error``), so the claim is enforced, not only
stated. A unit UCUM does not define carries a vocabulary of its own -- DELFIN
states one -- and its code is not grammar-judged as UCUM.

Where the numbers live: ``delfin.common.units``
===============================================
This module is the mechanism (codes, dimensions, the refusal of a
cross-dimension conversion), not a second store of conversion factors. A
factor DELFIN already states -- the energy conversions in
:mod:`delfin.common.units` -- is read from there by the domain that registers
the code, so a conversion through this table and the plain constant are one
number. The ~40 open-coded factors elsewhere in ``delfin/`` migrate onto
``delfin.common.units``, not onto this table: product code needs a float, not
a registry.

What this table does NOT do
==========================
``delfin/lab/units.py`` is a second table of the same shape, deliberately not
merged: it is the LAB SAFETY KERNEL's, its closure is a safety property, and
its ``au`` means an arbitrary detector reading where a result's ``au`` means
atomic units. The two share the refusal class and the conversion arithmetic,
both imported from :mod:`delfin.common.units` (one ``except`` catches both,
one body computes both) and nothing else. Merging the tables, and the ~40
places in ``delfin/`` carrying their own factors, is a separate migration
proven on the archive.

The electrode a potential was measured against is NOT part of a unit code; it
is a field on the property.
"""

from __future__ import annotations

import math
import re
from dataclasses import dataclass

from delfin.common.units import UnitError, affine, ratio

#: Defining constants of the SI (2019 redefinition): exact by definition, so
#: no CODATA adjustment can change them and every science shares them. A
#: MEASURED constant (an atomic unit, a particle mass) is not one of these;
#: it belongs to the domain that uses it, and a conversion that already has a
#: home in ``delfin.common.units`` is read from there, never restated.
ELEMENTARY_CHARGE_C = 1.602176634e-19
PLANCK_J_S = 6.62607015e-34
SPEED_OF_LIGHT_M_S = 299792458.0
AVOGADRO_PER_MOL = 6.02214076e23


@dataclass(frozen=True)
class UnitDef:
    """One unit: its code, its dimension, and how to reach the base.

    ``factor`` and ``offset`` follow the usual affine form,
    ``base = value * factor + offset``, so a temperature scale can be stated
    the same way as a length. An energy difference and a temperature interval
    have no offset and go through :func:`convert_delta`, which ignores it.

    ``base`` marks the one unit of a dimension that the others are stated
    against. It must be factor 1 with no offset, and exactly one unit of a
    dimension carries it -- but a unit may have factor 1 without being the
    base, because UCUM really does define several equal units in one
    dimension (``Hz`` and ``s-1`` are both 1/s, and both are 1.0). Refusing
    those would refuse a correct declaration; refusing a second BASE would
    make the dimension's reference point depend on registration order.

    ``vocabulary`` names where the code comes from, so a reader knows where to
    look it up. ``derivation`` says how the factor was obtained; it is printed
    by the docs and is the statement a reviewer checks.
    """

    code: str
    dimension: str
    factor: float
    offset: float = 0.0
    #: The dimension's reference unit: factor 1, no offset, exactly one per
    #: dimension, declared before the units derived from it.
    base: bool = False
    #: The vocabulary the code is taken from, so a reader knows where to look
    #: the code up.
    vocabulary: str = "UCUM"
    #: How the factor was obtained, printed by the docs and the schema.
    derivation: str = ""


#: Every registered unit, keyed by canonical code.
_TABLE: dict[str, UnitDef] = {}

#: The factor-1 base of each dimension, by dimension name.
_BASE: dict[str, str] = {}


def ucum_grammar_error(code: object) -> str:
    """Whether ``code`` is well-formed UCUM; "" when it is, else the reason.

    The SUBSET of the UCUM grammar DELFIN uses, written from the
    specification's rules (UCUM v2.x), not copied from any implementation:

    * a term is a unit atom, optionally with a prefix fused to it
      (``nm``, ``mg``), optionally followed by an exponent -- an optionally
      signed digit string written WITHOUT any caret (``m3``, ``J-2``);
    * terms are multiplied by ``.`` (``C.m``, ``C3.m3.J-2``) and by
      nothing else: UCUM writes no whitespace, so ``C m`` is not a code;
    * ``/`` divides: what follows it is one denominator term, and everything
      before the last ``/`` is the numerator (``J/mol``; a second ``/`` in a
      denominator is refused, not guessed at);
    * ``[...]`` is reserved for UCUM-defined atoms (``[ppm]``, ``[in_i]``);
      a lexical check cannot tell one of those from an invented one
      (``[Eh]``), so this subset admits no bracketed code under the label
      UCUM -- it fails closed, and such a unit is declared under another
      vocabulary;
    * an exponent follows its unit directly (``m3``); a bare number is not
      a term (``J.3``, ``J/3``).

    The check is LEXICAL, not a vocabulary list: it does not know which atoms
    UCUM defines (``degC`` passes the grammar and fails the vocabulary claim,
    which is the domain pack's business). An unbounded or ambiguous input is
    refused with a reason, never defaulted to "ok" -- a guard that cannot
    judge fails closed.
    """
    if not isinstance(code, str):
        return f"a unit code must be a string, got {type(code).__name__}"
    text = code.strip()
    if not text:
        return "the code is empty"
    if "[" in text or "]" in text:
        return ("square brackets are reserved for UCUM-defined atoms, which "
                "this lexical check cannot verify; a bracketed code is not "
                "admitted under the vocabulary UCUM")
    if "^" in text:
        return ("UCUM writes an exponent as digits after the unit; the caret "
                "'^' is not part of a UCUM code")
    if any(ch.isspace() for ch in text):
        return ("UCUM writes no whitespace; a product is written with '.' "
                "(C.m, not C m)")
    if any(ch not in _UCUM_ALLOWED for ch in text):
        bad = sorted({ch for ch in text if ch not in _UCUM_ALLOWED})
        return f"the code contains characters UCUM does not write: {bad!r}"
    # Split on '/', then each side into terms separated by '.'.
    slashes = text.split("/")
    if len(slashes) > 2:
        return ("a '/' introduces one denominator term; a second '/' is "
                "refused rather than guessed at")
    numerator, error = _ucum_terms(slashes[0])
    if error:
        return error
    if len(slashes) == 2:
        denominator, error = _ucum_terms(slashes[1])
        if error:
            return error
        if len(denominator) != 1:
            return ("the denominator after '/' is one term, written without "
                    "any '.' or space inside it")
    return ""


_UCUM_ALLOWED = frozenset("abcdefghijklmnopqrstuvwxyz"
                          "ABCDEFGHIJKLMNOPQRSTUVWXYZ"
                          "0123456789.-/\u00b5")

_TERM = re.compile(r"\A(?P<prefix>[A-Za-z\u00b5]*)?(?P<atom>[A-Za-z]+)"
                   r"(?P<exp>[+-]?[0-9]+)?\Z")


def _ucum_terms(side: str) -> tuple[list[str], str]:
    """One numerator/denominator side as ``(terms, error)``; ``error`` is ""
    when the side is well-formed.

    Terms are separated by ``.``; each is a prefix+atom with an
    optional exponent. A side of nothing, an empty term, a bare number or a
    term with no atom is malformed. Pure: no shared state, safe for two
    callers at once.
    """
    if not side:
        return [], "a side of the code has no term"
    if side[0] == "." or side[-1] == ".":
        return [], "the code starts or ends with a separator"
    terms = side.split(".")
    if not terms:
        return [], "a side of the code has no term"
    for term in terms:
        if term == "1":
            continue          # UCUM's dimensionless unit is the bare "1"
        match = _TERM.match(term)
        if not match or not match.group("atom"):
            return [], (f"the term {term!r} is not a unit atom with an "
                        "optional prefix and exponent")
    return terms, ""


def register_unit(unit: UnitDef) -> UnitDef:
    """Register ``unit``; a duplicate code or a second base is refused.

    Refused, with what to do about it:

    * a code that is already registered -- two definitions of one code make
      every conversion depend on registration order;
    * a code under the vocabulary "UCUM" that the UCUM grammar refuses (see
      :func:`ucum_grammar_error`) -- the vocabulary claim of this module is
      checked, not only stated; a code UCUM does not define carries another
      vocabulary and is not grammar-judged;
    * a non-positive or non-finite factor -- a unit that cannot reach its base
      is not a unit;
    * a second factor-1 unit in a dimension that already has a base -- the
      reason is in this module's docstring;
    * a unit of a dimension with no base yet -- register the base first.
    """
    code = unit.code.strip() if isinstance(unit.code, str) else ""
    if not code:
        raise UnitError("a unit definition needs a non-empty code")
    if unit.vocabulary == "UCUM":
        grammar = ucum_grammar_error(code)
        if grammar:
            raise UnitError(
                f"the code {code!r} is declared under the vocabulary 'UCUM' "
                f"but the UCUM grammar refuses it: {grammar}. A unit UCUM "
                "does not define carries a vocabulary of its own.")
    if code in _TABLE:
        raise UnitError(
            f"the unit code {code!r} is already registered "
            f"({_TABLE[code].dimension}); a domain that needs a different "
            "unit declares a different code")
    if not isinstance(unit.factor, (int, float)) or not math.isfinite(unit.factor) \
            or unit.factor <= 0:
        raise UnitError(
            f"the unit {code!r} needs a positive, finite factor, got "
            f"{unit.factor!r}")
    if unit.base and (unit.factor != 1.0 or unit.offset != 0.0):
        raise UnitError(
            f"{code!r} declares itself the base of {unit.dimension!r} but has "
            f"factor {unit.factor!r} and offset {unit.offset!r}; a base is the "
            "unit the others are stated against and must be factor 1, "
            "offset 0")
    known_base = _BASE.get(unit.dimension)
    if unit.base and known_base is not None:
        raise UnitError(
            f"the dimension {unit.dimension!r} already has the base unit "
            f"{known_base!r}; a second base would make the reference point "
            "depend on registration order")
    if not unit.base and known_base is None:
        raise UnitError(
            f"the dimension {unit.dimension!r} has no base unit yet; register "
            f"the base of {unit.dimension!r} before {code!r}")
    if unit.base:
        _BASE[unit.dimension] = code
    _TABLE[code] = UnitDef(
        code, unit.dimension, float(unit.factor), float(unit.offset),
        unit.base, unit.vocabulary, unit.derivation)
    return _TABLE[code]


#: Spellings, mapped to the canonical code. Small and unambiguous on purpose:
#: a spelling that could mean two different units is refused, not guessed.
#:
#: Two spellings are deliberately ABSENT although a caller will try them:
#: ``au`` / ``a.u.`` (atomic units in a result, an arbitrary detector reading
#: in the lab kernel -- so it means two things and is refused) and the bare
#: spelling of a molar energy (no way to tell it from a per-particle one, and
#: guessing is how a factor of N_A gets lost). Spell the full code.
_ALIASES: dict[str, str] = {
    "joule": "J", "joules": "J",
    "j/mol": "J/mol", "j mol-1": "J/mol",
    "meter": "m", "metre": "m", "meters": "m", "metres": "m",
    "nanometer": "nm", "nanometre": "nm",
    "second": "s", "seconds": "s",
    "s^-1": "s-1", "s**-1": "s-1", "1/s": "s-1", "per second": "s-1",
    "hertz": "Hz",
    "kelvin": "K",
    "mole": "mol", "moles": "mol",
    "kilogram": "kg", "gram": "g", "grams": "g",
    "pascal": "Pa",
    "volt": "V", "volts": "V",
    "ampere": "A", "amp": "A",
    "watt": "W",
    "unity": "1", "dimensionless": "1",
    "C m": "C.m",
}


def register_alias(spelling: str, code: str) -> None:
    """Register ``spelling`` as another way of writing the registered ``code``.

    A domain's spelling rule is the domain's: a code the pack registered is one
    only the pack knows how else to write. Refused when the canonical ``code``
    is not registered (an alias to nothing resolves to nothing), or when the
    spelling is already a registered code or alias (two meanings for one
    spelling is the ambiguity this whole module refuses to guess at).
    """
    s = spelling.strip().lower() if isinstance(spelling, str) else ""
    if not s:
        raise UnitError("an alias needs a non-empty spelling")
    if code not in _TABLE:
        raise UnitError(
            f"cannot alias {spelling!r} to {code!r}: no such registered unit")
    if s in _TABLE or s in _ALIASES:
        raise UnitError(
            f"the spelling {spelling!r} already names a unit; one spelling, "
            "one meaning")
    _ALIASES[s] = code


def _register_all() -> None:
    """Register the SI bases and derived units this module owns.

    Called once at import. It is a function and not a module-level literal so
    that :func:`register_unit` stays the only way into the table -- a second
    way in would be a second set of rules about duplicates and bases.
    """
    for unit in (
        # ---- dimensionless (base: unity) ---------------------------------
        # A fraction, a count and a Boltzmann weight are all
        # UCUM "1". One dimension is the UCUM answer, and the KNOWN LIMIT is
        # stated rather than papered over with a made-up code: a count and a
        # fraction are then comparable, so a rule that must not confuse them
        # ("exactly one imaginary mode" against "0.5 of the tests passed")
        # compares property KINDS, not dimensions.
        UnitDef("1", "dimensionless", 1.0, base=True,
                derivation="unity; UCUM's code for a dimensionless quantity"),
        # ---- energy (base: J) ---------------------------------------------
        UnitDef("J", "energy", 1.0, base=True,
                derivation="the SI unit of energy"),
        # ---- molar energy (base: J/mol) -----------------------------------
        # A dimension of its own, not an energy: see this module's docstring.
        UnitDef("J/mol", "molar_energy", 1.0, base=True,
                derivation="the SI unit of energy per amount of substance"),
        # ---- length (base: m) ---------------------------------------------
        UnitDef("m", "length", 1.0, base=True,
                derivation="the SI unit of length"),
        UnitDef("nm", "length", 1e-9, derivation="SI prefix n on m"),
        # ---- time (base: s) and rate (base: s^-1) --------------------------
        UnitDef("s", "time", 1.0, base=True,
                derivation="the SI unit of time"),
        # A rate CONSTANT k (s^-1) is not a frequency. Both are s^-1, so both
        # carry one dimension name; the property kind says which one is meant.
        # Converting a rate to a frequency would be the mistake, so no second
        # dimension is invented to invite it. Hz is 1/s exactly, so it is an
        # equal unit of the same dimension and not a second base.
        UnitDef("s-1", "frequency", 1.0, base=True,
                derivation="base; a rate constant or a frequency"),
        UnitDef("Hz", "frequency", 1.0, derivation="1/s, the SI derived unit"),
        # ---- remaining SI bases and derived units -------------------------
        UnitDef("K", "temperature", 1.0, base=True,
                derivation="the SI unit of temperature"),
        UnitDef("mol", "amount", 1.0, base=True,
                derivation="the SI unit of amount"),
        UnitDef("kg", "mass", 1.0, base=True,
                derivation="the SI unit of mass"),
        UnitDef("g", "mass", 1e-3, derivation="SI prefix m on kg"),
        UnitDef("Pa", "pressure", 1.0, base=True,
                derivation="N/m^2, the SI derived unit"),
        UnitDef("V", "voltage", 1.0, base=True,
                derivation="J/C, the SI derived unit"),
        UnitDef("A", "current", 1.0, base=True,
                derivation="the SI unit of current"),
        UnitDef("W", "power", 1.0, base=True,
                derivation="J/s, the SI derived unit"),
        UnitDef("C", "charge", 1.0, base=True,
                derivation="the SI unit of charge, A s"),
        # C.m: the SI product the dipole-moment dimension is based on, in
        # UCUM grammar (the multiplication sign is the full stop, no space).
        # The spelling ``C m`` below keeps stored records reading.
        # A domain's own dipole unit is its code, registered by the domain.
        UnitDef("C.m", "electric_dipole_moment", 1.0, base=True,
                derivation="coulomb metre, the SI product of charge and length"),
    ):
        register_unit(unit)


_register_all()


def canonical(code: object) -> str:
    """The canonical code for ``code``; ``UnitError`` when there is none.

    A missing, empty, non-string or unknown code is refused -- never
    defaulted, because a quantity whose unit was assumed is a wrong number
    that reads as a right one.
    """
    if code is None or (isinstance(code, str) and not code.strip()):
        raise UnitError("no unit code given; a quantity without a unit is refused")
    if not isinstance(code, str):
        raise UnitError(f"a unit code must be a string, got {type(code).__name__}")
    s = code.strip()
    if s in _TABLE:
        return s
    alias = _ALIASES.get(s, _ALIASES.get(s.lower(), ""))
    if alias and alias in _TABLE:
        return alias
    raise UnitError(
        f"unknown unit code {s!r}; registered: {', '.join(sorted(_TABLE))}. "
        "A domain registers its own codes with "
        "Registry.register_unit / units.register_unit")


def definition(code: object) -> UnitDef:
    """The :class:`UnitDef` for ``code``."""
    return _TABLE[canonical(code)]


def dimension(code: object) -> str:
    """The dimension of ``code`` (``energy``, ``frequency``, ``voltage``, ...)."""
    return definition(code).dimension


def convertible(a: object, b: object) -> bool:
    """Whether a value in ``a`` can be expressed in ``b``."""
    return dimension(a) == dimension(b)


def convert(value: float, from_unit: object, to_unit: object) -> float:
    """``value`` given in ``from_unit`` expressed in ``to_unit``.

    Refuses a cross-dimension conversion instead of returning a number,
    because a potential in V "converted" to an energy in J is the defect this
    exists to stop.
    """
    a, b = definition(from_unit), definition(to_unit)
    if a.dimension != b.dimension:
        raise UnitError(
            f"{a.code} is a {a.dimension}, {b.code} is a {b.dimension}; "
            "they do not convert")
    return affine(value, a.factor, a.offset, b.factor, b.offset)


def convert_delta(delta: float, from_unit: object, to_unit: object) -> float:
    """A DIFFERENCE in ``from_unit`` expressed in ``to_unit`` (no offset).

    An energy difference and a temperature interval are differences: a
    scale's offset does not apply.
    """
    a, b = definition(from_unit), definition(to_unit)
    if a.dimension != b.dimension:
        raise UnitError(f"{a.code} and {b.code} do not convert")
    return ratio(delta, a.factor, b.factor)


def known() -> frozenset[str]:
    """Every registered canonical code."""
    return frozenset(_TABLE)


def table() -> dict[str, UnitDef]:
    """A copy of every registered unit, keyed by canonical code.

    A copy, so that a caller iterating it cannot change the table it is
    iterating; registration goes through :func:`register_unit`.
    """
    return dict(_TABLE)

