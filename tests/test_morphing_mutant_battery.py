"""Every mutant of the engine's decisive lines must fail at least one test here.

The land check's mutation run flagged 20 survivors in
``delfin/chemdarwin/morphing.py``. This file pins the exact branch each
mutant flips, on real RDKit behaviour:

- ``_EMPTY_TOKENS`` (line 77, drop_constant_element): each of the five
  tokens must read as "no pattern".
- ``_parse_forbidden_line`` (99 negate): a real pattern survives parsing.
- ``_compile_smarts_list`` (110/113 negate): valid SMARTS compile; blank
  lines are skipped, not validated.
- ``check_forbidden_patterns`` (136 negate, 137 flip, 148 negate/swap,
  149/150 flip): growth is forbidden → ``False``; shrink/same → ``True``;
  no patterns → ``True``.
- ``check_protected_patterns`` (161/162, 173/174/175, 182/184): loss is
  forbidden → ``False``; growth/kept → ``True``; ``_compiled`` given and
  ``None`` both take the right branch.
- ``_parse_seed`` (197 drop_raise): an unreadable seed raises ValueError.

Red on origin/main: ``delfin.chemdarwin.morphing`` does not exist there,
so collection fails. On the branch every assertion passes.
"""

from __future__ import annotations

import pytest
from rdkit import Chem

from delfin.chemdarwin.morphing import (
    _EMPTY_TOKENS,
    _compile_smarts_list,
    _count_aromatic_rings,
    _parse_forbidden_line,
    _parse_seed,
    check_forbidden_patterns,
    check_protected_patterns,
)

BENZENE = Chem.MolFromSmiles("c1ccccc1")
BIPHENYL = Chem.MolFromSmiles("c1ccccc1-c1ccccc1")
PHENYL = Chem.MolFromSmiles("c1ccccc1")
PHENO = Chem.MolFromSmiles("c1ccccc1O")
EMPTY_LINE = ""


def test_every_empty_token_reads_as_empty():
    """Line 77 drop_constant_element: dropping one token must be caught.

    For each of the five tokens the parser must return no patterns; a
    mutant that drops any single token from ``_EMPTY_TOKENS`` leaves that
    token surviving the filter, so the ``== []`` fails for it.
    """
    for token in _EMPTY_TOKENS:
        assert _parse_forbidden_line(token) == []
    for token in ("-", "none", "n/a", ".", "*"):
        assert _parse_forbidden_line(token) == []
        assert _parse_forbidden_line(token.upper()) == []


def test_a_real_pattern_survives_parsing():
    """Line 99 negate_condition: the guard must not eat real patterns."""
    assert _parse_forbidden_line("c1ccccc1;cC") == ["c1ccccc1", "cC"]
    assert _parse_forbidden_line(EMPTY_LINE) == []
    assert _parse_forbidden_line("   ") == []


def test_compile_keeps_valid_smarts_and_skips_blank():
    """Lines 110/113 negate_condition: valid SMARTS compile, blank skips."""
    compiled = _compile_smarts_list(["c1ccccc1", "", " ", "cC"])
    assert [smarts for smarts, _ in compiled] == ["c1ccccc1", "cC"]
    for _, pattern in compiled:
        assert pattern is not None
        assert isinstance(pattern, Chem.Mol)


def test_compile_rejects_garbage_by_omitting_it():
    """Line 113 negate_condition flipped the other way: unparsable SMARTS
    is omitted, never appended as None."""
    compiled = _compile_smarts_list(["c1ccccc1>>CC"])
    assert compiled == []


def test_forbidden_no_patterns_is_true():
    """Lines 136 negate / 137 flip_return: with no patterns at all the
    check must return True (nothing is forbidden) — the mutant returns
    False here, or filters everything when patterns ARE given."""
    assert check_forbidden_patterns(BENZENE, BIPHENYL, [], None) is True
    assert check_forbidden_patterns(BENZENE, BIPHENYL, None, None,
                                    _compiled=None) is True


def test_forbidden_growth_is_false():
    """Lines 148 negate/swap, 149 flip: biphenyl has one more phenyl
    than benzene, so the forbidden count grew — must be False."""
    compiled = _compile_smarts_list(["c1ccccc1"])
    assert check_forbidden_patterns(
        BENZENE, BIPHENYL, None, None, _compiled=compiled) is False


def test_forbidden_shrink_and_same_are_true():
    """Line 148 swap_operator: ``>`` flipped to ``<`` would flag a product
    that LOST matches — forbidden means growth only, so a shrink and an
    equal count must both stay True."""
    compiled = _compile_smarts_list(["c1ccccc1"])
    # phenol has the same aromatic-ring count as benzene: no growth.
    assert check_forbidden_patterns(
        BENZENE, PHENO, None, None, _compiled=compiled) is True
    # a smaller product (fewer matches) is not "growth".
    assert check_forbidden_patterns(
        BIPHENYL, PHENYL, None, None, _compiled=compiled) is True


def test_forbidden_string_list_path_compiles():
    """Line 141 negate (the ``_compiled is not None`` branch): passing the
    raw string list must take the compile path and still enforce growth."""
    assert check_forbidden_patterns(
        BENZENE, BIPHENYL, ["c1ccccc1"], None) is False
    assert check_forbidden_patterns(
        BIPHENYL, PHENYL, ["c1ccccc1"], None) is True


def test_protected_loss_is_false():
    """Lines 161 negate / 162 flip: losing a protected phenyl must be
    False; the mutant that negates the comparison returns True here."""
    compiled = _compile_smarts_list(["c1ccccc1"])
    assert check_protected_patterns(
        BIPHENYL, PHENYL, None, None, _compiled=compiled) is False


def test_protected_growth_and_keep_are_true():
    """Lines 173 negate/swap, 174/175 flip: growth is allowed (protected
    means "may not be lost"), and an intact product stays True. The
    ``>``-swapped mutant flags growth and dies here."""
    compiled = _compile_smarts_list(["c1ccccc1"])
    assert check_protected_patterns(
        BENZENE, BIPHENYL, None, None, _compiled=compiled) is True
    assert check_protected_patterns(
        PHENYL, PHENYL, None, None, _compiled=compiled) is True


def test_protected_no_patterns_is_true():
    """Line 173 negate / 174 flip: the no-patterns early return is True."""
    assert check_protected_patterns(BIPHENYL, PHENYL, [], None) is True
    assert check_protected_patterns(BIPHENYL, PHENYL, None, None) is True


def test_protected_string_list_path_compiles():
    """Line 175 flip_return via the compile path: the raw-string route
    must enforce the loss rule identically."""
    assert check_protected_patterns(
        BIPHENYL, PHENYL, ["c1ccccc1"], None) is False
    assert check_protected_patterns(
        BENZENE, BIPHENYL, ["c1ccccc1"], None) is True


def test_parse_seed_invalid_raises():
    """Line 197 drop_raise: an unreadable seed raises ValueError."""
    with pytest.raises(ValueError):
        _parse_seed("not a smiles")
    with pytest.raises(ValueError):
        _parse_seed("C1C CC ,,~")


def test_parse_seed_lenient_valence_path():
    """Lines 182/184 negate: the lenient path returns a usable mol with
    the cached properties the guards read — a mutant that skips the
    sanitize fallback returns None or an unreadable mol."""
    mol = _parse_seed("c1ccccc1N(C)(C)C")
    assert mol is not None
    assert mol.GetAtomWithIdx(0).GetIsAromatic() is True
    assert mol.GetRingInfo().NumRings() == 1


def test_count_aromatic_rings_exact():
    """Line 118 region: the aromatic-ring counter feeds keep_rings — pin
    the exact counts the guard compares."""
    assert _count_aromatic_rings(BENZENE) == 1
    assert _count_aromatic_rings(BIPHENYL) == 2
    aliphatic = Chem.MolFromSmiles("CCCCCC")
    assert _count_aromatic_rings(aliphatic) == 0
