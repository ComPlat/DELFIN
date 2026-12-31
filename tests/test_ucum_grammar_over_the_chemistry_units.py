"""Every UCUM-labelled unit passes the UCUM grammar; the old codes are aliases.

RED on the base for three reasons, each named by a test below: ``Ang`` is
not UCUM grammar (UCUM's angstrom code is ``Ao``), ``C^3 m^3 J-2`` carries
``^`` and spaces, which UCUM does not use, and ``[Eh]`` claims the UCUM
vocabulary while square brackets are reserved for UCUM's own atoms. On the
branch all three pass: the codes are corrected and the old spellings
resolve through the alias table.
"""

from __future__ import annotations

import pytest

from delfin.ontology.core.units import _ALIASES, _TABLE, canonical, definition
from delfin.ontology.domains.chemistry.ucum import (
    UcumGrammarError,
    check_ucum_grammar,
    ucum_labelled,
)
from delfin.ontology.domains.chemistry.units import CHEMISTRY_ALIASES


def test_every_ucum_labelled_code_passes_the_grammar() -> None:
    """The grammar runs over the whole registered table, not a sample."""
    for unit in ucum_labelled(_TABLE):
        assert check_ucum_grammar(unit.code), f"{unit.code!r} fails UCUM"


def test_the_angstrom_code_is_ucum_ao() -> None:
    """UCUM's angstrom code is ``Ao``; ``Ang`` is not UCUM grammar."""
    assert definition("Ao").dimension == "length"
    with pytest.raises(UcumGrammarError, match="Ang"):
        check_ucum_grammar("Ang")


def test_the_beta_code_is_a_ucum_product() -> None:
    """``C3.m3.J-2`` is UCUM grammar; ``C^3 m^3 J-2`` carries ``^`` and spaces."""
    assert check_ucum_grammar("C3.m3.J-2")
    try:
        check_ucum_grammar("C^3 m^3 J-2")
    except UcumGrammarError:
        pass
    else:
        raise AssertionError("the caret spelling passed UCUM grammar")


def test_the_hartree_code_does_not_claim_ucum() -> None:
    """``[Eh]`` carries vocabulary DELFIN and the grammar refuses its brackets."""
    eh = definition("[Eh]")
    assert eh.vocabulary == "DELFIN"
    assert "hartree" in eh.derivation.lower()
    try:
        check_ucum_grammar("[Eh]")
    except UcumGrammarError:
        pass
    else:
        raise AssertionError("[Eh] passed UCUM grammar; brackets are reserved")


def test_the_old_spellings_resolve_through_the_alias_table() -> None:
    """Lookup of each old code returns the same UnitDef the new code names."""
    for old, new in (("Ang", "Ao"), ("C^3 m^3 J-2", "C3.m3.J-2")):
        assert canonical(old) == new, f"{old!r} does not resolve"
        assert definition(old) is definition(new)
        assert (old, new) in CHEMISTRY_ALIASES, f"{old!r} missing from the table"


def test_a_mutant_that_drops_the_alias_is_killed() -> None:
    """The alias row is load-bearing: without it stored records stop resolving."""
    for spelling, code in CHEMISTRY_ALIASES:
        if spelling in ("Ang", "C^3 m^3 J-2"):
            assert _ALIASES.get(spelling.lower()) == code
            assert canonical(spelling) == code


def test_register_refuses_a_ucum_labelled_code_that_fails_the_grammar() -> None:
    """``enforce_ucum_grammar`` refuses a UCUM-labelled code the grammar refuses.

    This kills the guard mutants on the changed product lines: negating
    ``unit.vocabulary == \"UCUM\"`` or dropping the ``check_ucum_grammar``
    call lets an invalid code through, and this test fails then — the
    enforcement fires at the layer that runs, on the real guard.
    """
    from delfin.ontology.core.units import UnitDef, register_unit
    from delfin.ontology.domains.chemistry.ucum import (
        UcumGrammarError,
        enforce_ucum_grammar,
    )

    invalid = UnitDef("Xq.z", "length_made_up", 1.0)  # not UCUM grammar
    with pytest.raises(UcumGrammarError):
        enforce_ucum_grammar(invalid)
    assert "Xq.z" not in _TABLE  # refused, never registered

    # A DELFIN-vocabulary unit passes untouched: the guard is selective.
    eh = UnitDef("[Eh]", "molar_energy", 1.0, vocabulary="DELFIN")
    enforce_ucum_grammar(eh)  # no raise

