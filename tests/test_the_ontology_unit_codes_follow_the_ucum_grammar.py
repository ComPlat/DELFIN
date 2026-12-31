"""Every UCUM-labelled unit code obeys the UCUM grammar; old codes stay aliases.

The vocabulary claim of the core (``delfin/ontology/core/units.py``: "Codes are
UCUM where UCUM defines one") was prose with nothing behind it: the chemistry
pack registered ``Ang``, ``C^3 m^3 J-2`` and ``[Eh]``, none of which UCUM
v2.x writes -- UCUM spells the angstrom ``Ao``, writes exponents WITHOUT the
caret (``m3``, ``J-2``), writes a product with ``.`` and never a space, and reserves
``[...]`` for UCUM-defined atoms (``[Eh]`` is not one of them).

What this file pins:

* ``units.ucum_grammar_error(code)`` -- the check itself. Positive cases are
  codes registered today; negative cases are the malformed spellings UCUM
  refuses (a caret, brackets, dangling separators). The check is LEXICAL:
  ``Ang`` is letters and passes the grammar -- refusing the old code is the
  pack's vocabulary decision, made by re-registering it as ``Ao``. Every code
  registered under the vocabulary "UCUM" passes the check (the sweep over
  ``table()``).
* ``register_unit`` REFUSES a malformed UCUM code (the check is wired at the
  one gate, not only offered).
* the old codes resolve through the ONE lookup path: ``canonical("Ang")`` ==
  ``"Ao"``, ``canonical("C^3 m^3 J-2")`` == ``"C3.m3.J-2"``, and the resolved
  UnitDef is the one registered under the new code.
* ``[Eh]`` keeps its meaning: registered under the vocabulary "DELFIN", its
  derivation names the hartree, and converting from it is the same number the
  pack's own constant states.
* CONTROL (passes on the base too): the spellings that were already correct --
  ``hartree`` -> ``[Eh]``, ``eV``, ``cm-1`` -- keep resolving.

RED on the base (origin/main): ``ucum_grammar_error`` does not exist there, so
the grammar tests fail on import; the alias tests fail because ``Ang`` and the
SI-product code are registered codes, not aliases of ``Ao`` / ``C3.m3.J-2``;
the vocabulary test fails because ``[Eh]`` carries "UCUM". The control test is
green on both.
"""

from __future__ import annotations

import pytest

from delfin.ontology.core.units import (
    UnitDef,
    UnitError,
    canonical,
    convert,
    definition,
    register_unit,
    table,
)
from delfin.ontology.domains.chemistry import units as _chemistry_units  # noqa: F401  registers


def _grammar_error(code):
    """The grammar check, looked up LAZILY.

    On the base (origin/main) the check does not exist, so a module-level
    import would make the whole file -- including the control case, which
    must pass on the base too -- fail at collection. Every test that needs
    the check calls this; they fail there for the reason they name (no such
    function), and the control never touches it.
    """
    from delfin.ontology.core import units as _core_units

    return _core_units.ucum_grammar_error(code)


# ---------------------------------------------------------------------------
# The grammar check itself
# ---------------------------------------------------------------------------

#: Codes registered today that a correct UCUM grammar must accept: the core's
#: SI codes and the corrected chemistry pack codes.
_ACCEPTED = (
    "1", "J", "J/mol", "m", "nm", "s", "s-1", "K", "mol", "kg", "g", "Pa",
    "V", "A", "W", "Hz", "C", "C.m",          # core
    "Ao", "C3.m3.J-2", "eV", "kJ/mol", "kcal/mol", "cm-1", "D",  # chemistry
)

#: Malformed spellings the check must refuse, each for a named reason.
_REJECTED = (
    ("C^3 m^3 J-2", "UCUM exponents follow the unit without a caret"),
    ("[Eh]", "square brackets are reserved for UCUM-defined atoms; Eh is not one"),
    ("m^2", "the caret is not UCUM grammar"),
    ("J.", "a product separator with nothing after it"),
    ("/J", "a code may not start with a denominator"),
    ("J//mol", "two separators in a row"),
    ("mol/", "a code may not end with a separator"),
    ("", "an empty code is not a unit"),
    ("J mol^", "a dangling exponent mark"),
    ("J/mol/mol", "the denominator after a / may be a single term, not a chain"),
    ("J 3", "a bare number is not a term; exponents follow a unit"),
    ("J/3", "the denominator must be a unit term, not a bare number"),
    ("3", "a code that is only a bare number is not a unit"),
    ("C/mol.K", "the denominator after a / is one term, not a product"),
    ("C m", "UCUM writes a product with '.', never with a space"),
    ("kcal mol-1", "UCUM codes carry no whitespace"),
)


@pytest.mark.parametrize("code", _ACCEPTED)
def test_the_grammar_accepts_every_registered_ucum_code(code):
    """Positive cases: codes the table registers today must pass."""
    assert _grammar_error(code) == ""


def test_the_grammar_is_lexical_so_the_old_ang_spelling_is_not_its_verdict():
    """``Ang`` is two letters and the grammar admits it: refusing the OLD
    code is the vocabulary decision of the pack, not a grammar defect. The
    grammar's claim is form, and this row measures exactly that claim --
    a check that 'refused' Ang would be a vocabulary list wearing a
    grammar's coat."""
    assert _grammar_error("Ang") == ""


@pytest.mark.parametrize("code,reason", _REJECTED)
def test_the_grammar_refuses_every_malformed_spelling(code, reason):
    """Negative cases, each with the reason UCUM gives. A refusal with no
    message is a refusal nobody can fix."""
    message = _grammar_error(code)
    assert message, f"{code!r} must be refused: {reason}"


def test_the_grammar_error_is_a_message_naming_the_offending_part():
    """A refusal states WHAT is wrong, not just that something is."""
    message = _grammar_error("J^2")
    assert message and "^" in message


# ---------------------------------------------------------------------------
# The sweep: every UCUM-labelled code in the live table passes
# ---------------------------------------------------------------------------

def test_every_ucum_labelled_code_in_the_table_passes_the_grammar():
    """The package's goal, over the whole population: import core + both
    packs, sweep ``table()``, and require every vocabulary-"UCUM" code to
    pass the grammar check. On the base this fails on ``Ang`` and
    ``C^3 m^3 J-2``; with the fix the population is empty."""
    offenders = {}
    for code, unit in table().items():
        if unit.vocabulary == "UCUM":
            message = _grammar_error(code)
            if message:
                offenders[code] = message
    assert not offenders, offenders


def test_the_sweep_seen_a_real_population():
    """Control: the sweep above is not passing over nothing."""
    codes = [c for c, u in table().items() if u.vocabulary == "UCUM"]
    assert len(codes) >= 20, codes


# ---------------------------------------------------------------------------
# The check is wired: registration refuses a malformed UCUM code
# ---------------------------------------------------------------------------

def test_registering_a_malformed_ucum_code_is_refused():
    """Named input that makes it fail: a code with a caret must be refused
    at the gate, the same way a second base or a zero factor is."""
    with pytest.raises(UnitError) as excinfo:
        register_unit(UnitDef("m^2", "area_probe", 1.0, base=True,
                              derivation="a caret-spelled area"))
    assert "UCUM" in str(excinfo.value)


def test_registering_a_non_ucum_vocabulary_code_is_not_grammar_judged():
    """The check keys on the vocabulary: a code declared under another
    vocabulary (DELFIN's own ``[Eh]`` shape) is not refused for grammar."""
    unit = register_unit(UnitDef("[ProbeUnit]", "probe_dim_xyz", 1.0, base=True,
                                 vocabulary="DELFIN", derivation="a probe"))
    assert unit.vocabulary == "DELFIN"


# ---------------------------------------------------------------------------
# Old codes resolve as aliases through the ONE lookup path
# ---------------------------------------------------------------------------

def test_the_old_angstrom_code_resolves_to_the_ucum_code():
    assert canonical("Ang") == "Ao"
    assert definition("Ang") is definition("Ao") or (
        definition("Ang").code == definition("Ao").code)
    assert convert(1.0, "nm", "Ang") == pytest.approx(10.0)


def test_the_old_si_product_code_resolves_to_the_ucum_code():
    assert canonical("C^3 m^3 J-2") == "C3.m3.J-2"
    assert definition("C^3 m^3 J-2").factor == 1.0
    assert definition("C^3 m^3 J-2").base is True


def test_the_old_dipole_spelling_resolves_to_the_ucum_code():
    """Core's ``C m`` correction: the old spelling is an alias for ``C.m``."""
    assert canonical("C m") == "C.m"
    assert definition("C m") is definition("C.m") or (
        definition("C m").code == definition("C.m").code)
    assert convert(1.0, "C m", "C.m") == pytest.approx(1.0)


def test_the_chemist_spellings_resolve_to_the_new_codes():
    assert canonical("angstrom") == "Ao"
    assert canonical("angstroem") == "Ao"
    assert canonical("\u00c5") == "Ao"


# ---------------------------------------------------------------------------
# [Eh] keeps its meaning under the vocabulary DELFIN
# ---------------------------------------------------------------------------

def test_the_hartree_code_is_declared_under_delfins_own_vocabulary():
    unit = definition("[Eh]")
    assert unit.vocabulary == "DELFIN"
    assert "hartree" in unit.derivation.lower() or "HARTREE" in unit.derivation


def test_the_hartree_still_converts_the_number_it_always_converted():
    """The meaning is preserved: 1 [Eh] in kcal/mol is the pack's own
    constant, unchanged by the relabelling (1 kcal = 4.184 kJ exactly, the
    thermochemical calorie)."""
    from delfin.ontology.domains.chemistry.units import HARTREE_MOLAR_J

    kcal = convert(1.0, "[Eh]", "kcal/mol")
    assert kcal == pytest.approx(HARTREE_MOLAR_J / 4184.0)
    # The literal value, not read from the code under test: 1 hartree
    # = 2625.4996... kJ/mol; in kcal/mol that is the number below.
    assert kcal == pytest.approx(627.5095, rel=1e-4)


# ---------------------------------------------------------------------------
# CONTROL: green on the base AND on the branch
# ---------------------------------------------------------------------------

def test_control_the_spellings_that_were_already_correct_keep_resolving():
    """Passes on origin/main too: the fix must not break what already worked."""
    assert canonical("hartree") == "[Eh]"
    assert canonical("eV") == "eV"
    assert canonical("cm^-1") == "cm-1"
    assert canonical("debye") == "D"
    assert convert(1.0, "nm", "m") == pytest.approx(1e-9)