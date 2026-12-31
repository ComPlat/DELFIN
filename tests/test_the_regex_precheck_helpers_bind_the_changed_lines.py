"""Unit binds for the pairing, detection and corpus helpers.

Each test names the branch it kills: the land check's mutant chooser
draws from these lines (negated conditions, a dropped set element, a
dropped raise), and a mutant must fail one of these -- an end-to-end
test passes for unrelated reasons, so its mutant survives.
"""
from __future__ import annotations

import ast

import pytest

try:
    from delfin.agent.swarm import precheck_regex
except ImportError:  # the module is this bundle's own: a base tree has none
    precheck_regex = None


from test_the_harness_runs_the_landers_self_check import Repo


@pytest.fixture
def repo(tmp_path, monkeypatch):
    return Repo(tmp_path, monkeypatch)


ALL_CALLS = ("compile", "search", "match", "fullmatch", "sub",
             "findall", "split")


def test_every_regex_call_name_is_detected():
    """Mutant ``drop_constant_element`` at ``_REGEX_CALLS``: dropping one
    call name from the set must fail here -- each of the seven calls
    finds its literal, by attribute and by direct name."""
    if precheck_regex is None:
        pytest.fail("no delfin.agent.swarm.precheck_regex on this tree")
    for call in ALL_CALLS:
        src = f"import re\nre.{call}('x')\n"
        got = precheck_regex._regex_literals(ast.parse(src))
        assert got, f"{call}: literal not found"
        assert got[0][2] == "x", got
        src2 = f"from re import {call}\n{call}('x')\n"
        got2 = precheck_regex._regex_literals(ast.parse(src2))
        assert got2, f"{call} (direct name): literal not found"
        assert got2[0][2] == "x", got2


def test_call_pattern_answers_both_branches():
    """Mutants ``negate_condition`` at ``_call_pattern``: the attribute
    branch (``re.compile``) and the name branch (``compile`` imported)
    each answer the call's line -- negation answers None for a real
    regex call, or answers for a call that is not one."""
    if precheck_regex is None:
        pytest.fail("no delfin.agent.swarm.precheck_regex on this tree")
    re_call = ast.parse("re.compile('x')").body[0].value
    assert precheck_regex._call_pattern(re_call) == 1
    direct = ast.parse("compile('x')").body[0].value
    assert precheck_regex._call_pattern(direct) == 1
    not_re = ast.parse("re.substitute('x')").body[0].value
    assert precheck_regex._call_pattern(not_re) is None
    plain = ast.parse("print('x')").body[0].value
    assert precheck_regex._call_pattern(plain) is None


def test_first_string_returns_the_literal_or_none():
    """Mutant ``negate_condition`` at ``_first_string``: the exact
    literal comes back, and a non-literal (or absent) argument answers
    None -- negation answers the wrong side of the branch."""
    if precheck_regex is None:
        pytest.fail("no delfin.agent.swarm.precheck_regex on this tree")
    got = ast.parse("re.compile('abc')").body[0].value
    assert precheck_regex._first_string(got) == "abc"
    name = ast.parse("re.compile(PATTERN)").body[0].value
    assert precheck_regex._first_string(name) is None
    empty = ast.parse("re.compile()").body[0].value
    assert precheck_regex._first_string(empty) is None


def test_string_items_answers_tuple_and_list():
    """Mutant ``negate_condition`` at ``_string_items``: the tuple/list
    branch extracts exactly the string elements -- negation returns
    none of them."""
    if precheck_regex is None:
        pytest.fail("no delfin.agent.swarm.precheck_regex on this tree")
    one = ast.parse("PATTERNS = 'a'")
    tup = ast.parse("PATTERNS = ('a', 'b')")
    lst = ast.parse("PATTERNS = ['a', 'b', 'c']")
    assert precheck_regex._string_items(one.body[0].value) == ["a"]
    assert precheck_regex._string_items(tup.body[0].value) == ["a", "b"]
    assert precheck_regex._string_items(lst.body[0].value) == ["a", "b", "c"]
    non_string = ast.parse("PATTERNS = (1, 2)")
    assert precheck_regex._string_items(non_string.body[0].value) == []


def test_regex_literals_appends_call_literals():
    """Mutant ``negate_condition`` at ``_regex_literals``: a call literal
    IS appended -- negation skips every call literal and the list comes
    back empty."""
    if precheck_regex is None:
        pytest.fail("no delfin.agent.swarm.precheck_regex on this tree")
    tree = ast.parse("import re\nre.compile('x')\n")
    got = precheck_regex._regex_literals(tree)
    assert got == [("", 2, "x")], got


def test_anonymous_pairing_pairs_by_position(repo):
    """Mutants ``negate_condition`` in ``_paired_patterns``'s anonymous
    branch: an anonymous literal pairs with the base side at its
    position -- a changed anon carries the base pattern exactly, an
    unchanged anon emits no pair, and a NEW anon beyond the base's
    count carries ``None`` as its base side. Negation emits the wrong
    side, or pairs the unchanged one."""
    if precheck_regex is None:
        pytest.fail("no delfin.agent.swarm.precheck_regex on this tree")
    repo.advance_main(
        "delfin/pat.py",
        'A = re.compile("[0-9]{8}")\nB = re.compile("[0-9]{4}")\n')
    repo.change(
        "delfin/pat.py",
        'A = re.compile("[a-z]+")\nB = re.compile("[0-9]{4}")\n'
        'C = re.compile("new")\n')
    rev = repo.commit("one anon changed, one unchanged, one new")
    pairs = precheck_regex._paired_patterns(
        repo.wt, repo.base, rev, ["delfin/pat.py"])
    got = [(p[2], p[3]) for p in pairs]
    # position 0 changed: carries the base side exactly; position 1
    # unchanged: no pair; position 2 new: base side None.
    assert got == [("[0-9]{8}", "[a-z]+"), (None, "new")], got


def test_named_pattern_pairs_by_name_not_position(repo):
    """The named branch: a ``*_RE`` literal pairs with the base side of
    the SAME NAME, whatever its position -- a mutant that pairs by
    position instead (negation of ``old[1] != pattern`` reading the
    wrong side) answers a base pattern the name never held."""
    if precheck_regex is None:
        pytest.fail("no delfin.agent.swarm.precheck_regex on this tree")
    repo.advance_main(
        "delfin/pat.py",
        'PASSWORD_RE = "[0-9]{8}"\nROLE_RE = "[0-9]{4}"\n')
    repo.change(
        "delfin/pat.py",
        'PASSWORD_RE = "[A-Za-z]+"\nROLE_RE = "[0-9]{4}"\n')
    rev = repo.commit("the named pattern changes, the other stays")
    pairs = precheck_regex._paired_patterns(
        repo.wt, repo.base, rev, ["delfin/pat.py"])
    # Pair tuple: (path, line, base pattern, head pattern). ROLE_RE is
    # unchanged, so exactly one pair -- the base side of the SAME NAME.
    got = [(p[2], p[3]) for p in pairs]
    assert got == [("[0-9]{8}", "[A-Za-z]+")], got


def test_tree_paths_under_raises_on_a_bad_rev(repo):
    """Mutant ``drop_raise`` at ``_tree_paths_under``: a failed
    ``git ls-tree`` raises -- fail closed, never an empty answer read
    as 'nothing to measure'."""
    if precheck_regex is None:
        pytest.fail("no delfin.agent.swarm.precheck_regex on this tree")
    with pytest.raises(RuntimeError):
        precheck_regex._tree_paths_under(repo.wt, "not-a-rev",
                                         ("delfin/", "docs/"))


def test_stdlib_text_answers_the_interpreters_own_source():
    """Mutants ``negate_condition`` at ``_stdlib_text``'s guards: on this
    interpreter the corpus's third-party side holds real ``*.py`` source
    -- negation of the empty-root guard answers nothing at all, and
    negation of the ``.py`` filter reads everything but the ``*.py``
    files, which the tree's own text cannot stand in for."""
    if precheck_regex is None:
        pytest.fail("no delfin.agent.swarm.precheck_regex on this tree")
    text = precheck_regex._stdlib_text()
    assert text, "the stdlib corpus came back empty"
    assert "def " in text or "import " in text, text[:80]


def test_stdlib_text_stays_inside_the_cap(monkeypatch):
    """Mutant ``negate_condition`` at ``_stdlib_text``'s ``CORPUS_CAP``
    break: with a 20 KB cap the read stops near it -- negation reads
    past the cap (tens of MB) or stops after one file (well under it).
    Both bounds are scaled, never a sub-millisecond timing."""
    if precheck_regex is None:
        pytest.fail("no delfin.agent.swarm.precheck_regex on this tree")
    monkeypatch.setattr(precheck_regex, "CORPUS_CAP", 20_000)
    text = precheck_regex._stdlib_text()
    assert len(text) >= 20_000, len(text)
    assert len(text) <= 2_020_000, len(text)
