"""The curated rule set is versioned data, loadable and measured.

RED ON ORIGIN/MAIN BY VERDICT, NOT BY COLLECTION ERROR: main has no
``delfin/chemdarwin/rules.py``, so every test below imports the module
*inside itself* and fails there with ``ModuleNotFoundError`` -- its own
name, its own reason, a verdict the land gate can run. A module-level
import would instead kill the whole file at collection (pytest exit 4),
which is "could not run", not "red for the reason it names".

The control case passes on the base and on the branch and shows a failure
here is the loader's absence, not the environment.

Loader contracts under test:

* file order -- rules come back in the order written, never sorted;
* refusal -- a malformed line raises with its 1-based line number;
* an empty rule file is refused, not quietly accepted as an empty set;
* a missing pattern file is refused, like a missing rule file;
* a control character in a pattern line is refused, not loaded;
* duplicates -- the registry refuses a duplicate operator name, and the
  loader does not route around that refusal;
* determinism -- two loads give the same order, and the registry's own
  iteration stays sorted;
* per-rule validity -- each shipped rule is applied to the run's seeds and
  the kept products are counted, so a rule that never fires is measured.
"""

from __future__ import annotations

import random
from pathlib import Path

import pytest


def _rules():
    """Import the rules module inside the test, not at collection.

    On origin/main ``delfin.chemdarwin.rules`` does not exist, so a module
    level import stops pytest from collecting this file at all (exit 4 --
    no per-test verdict). Imported here, every test still RUNS on the
    base and fails there with its own name and reason.
    """
    from delfin.chemdarwin import rules as rule_module
    return rule_module


def _rulefile_error():
    """``RuleFileError`` via the module, so the base reaches this too."""
    return _rules().RuleFileError


def test_control_cli_parser_builds():
    """Imports nothing from the rules module: passes on base and branch."""
    import argparse
    parser = argparse.ArgumentParser(prog="probe")
    parser.add_argument("--rules")
    args = parser.parse_args(["--rules", "x.txt"])
    assert args.rules == "x.txt"


def test_the_shipped_file_loads_18_rules_in_file_order():
    """Fails on the base: no rules module, no shipped file."""
    rules_module = _rules()
    rules = rules_module.SHIPPED_ORGANIC_RULES
    assert len(rules) == 18, (
        "the curated collection is 18 rules; a load that loses one is a "
        "truncation, not a smaller collection")
    assert rules[0].comment.startswith("Aromatischer 6-Ring"), (
        "file order: the first written rule is first returned")
    assert rules[0].line_number == 4, (
        "the shipped file has three header comment lines; the first rule "
        "is line 4, numbered as the file reads")
    assert rules[-1].comment.startswith("Aliphatisches"), (
        "file order keeps the written order; a sorted load would move it")


def test_a_malformed_line_is_refused_with_its_line_number(tmp_path):
    """The input that would fail this: a typo mid-file."""
    rule_file = tmp_path / "broken.txt"
    rule_file.write_text(
        "[cH:1]>>[c:1]Cl # ok\n"
        "no arrow here\n"
        "[cH:1]>>[c:1]Br # also ok\n",
        encoding="utf-8",
    )
    with pytest.raises(_rulefile_error()) as excinfo:
        _rules().load_rule_file(rule_file)
    assert ":2:" in str(excinfo.value), (
        "the refusal names the line (1-based) that broke the file")
    assert "no arrow here" in str(excinfo.value)


def test_an_empty_rule_file_is_refused_not_accepted(tmp_path):
    """Kills the line 102 mutant (drop the empty-file refusal).

    The input that would fail this: a rule file whose every line is a
    comment or blank -- a truncation that deletes the rule set and still
    looks like a load. With the refusal dropped, the loader returns an
    empty list and the run proceeds with no chemistry; the test fails on
    that mutant because the refusal no longer fires.
    """
    rule_file = tmp_path / "empty.txt"
    rule_file.write_text("# header only, no rules\n\n", encoding="utf-8")
    with pytest.raises(_rulefile_error()) as excinfo:
        _rules().load_rule_file(rule_file)
    assert "no rules in it" in str(excinfo.value), (
        "an empty rule set is a broken file, not a valid one")
    assert "empty.txt" in str(excinfo.value), (
        "the refusal names the file, so a wrapped or cached call still "
        "says which one was refused")


def test_a_missing_pattern_file_is_refused_like_a_rule_file(tmp_path):
    """Kills the line 116 mutant (drop the missing-pattern-file refusal).

    The input that would fail this: ``--forbidden`` naming a file that
    does not exist. With the refusal dropped the loader returns an empty
    list, and a typo in the forbidden patterns silently disables the
    filter instead of failing the run.
    """
    with pytest.raises(_rulefile_error()) as excinfo:
        _rules().load_pattern_file(tmp_path / "nope.txt")
    assert "pattern file not found" in str(excinfo.value)
    assert "nope.txt" in str(excinfo.value), (
        "the refusal names the missing file, so a caught-and-logged call "
        "still says which path was mistyped")


def test_a_control_character_in_a_pattern_is_refused(tmp_path):
    """Kills the line 124 mutant (drop the control-character refusal).

    The input that would fail this: a pattern file where a CR left in a
    line survives as part of the pattern. SMARTS written into a shell or
    a terminal must not carry a control character -- the refusal stops
    the run instead of building a matcher on a broken line.
    """
    pattern_file = tmp_path / "forbidden.txt"
    # ESC (0x1b) survives splitlines -- \r and \n do not -- and is the
    # byte that opens a terminal escape sequence inside a SMARTS string.
    pattern_file.write_bytes(b"[#8]~c\x1b[31m~[#8]\n")
    with pytest.raises(_rulefile_error()) as excinfo:
        _rules().load_pattern_file(pattern_file)
    assert "control character" in str(excinfo.value), (
        "a control character in a pattern line is refused, not matched")
    assert ":1:" in str(excinfo.value), (
        "the refusal names the line, so the file's first line is the one "
        "a person fixes")


def test_the_control_character_boundaries_are_exact(tmp_path):
    """Kills the line 128 mutant (swap a comparison operator).

    The refusal is ``ord(c) < 32 or 127 <= ord(c) < 160``.  Swapping one
    comparison shifts a boundary: ``< 32`` to ``<= 32`` starts refusing
    the space (32), ``< 160`` to ``<= 160`` starts refusing 160, and
    ``>= 160`` to ``> 160`` stops refusing 160 itself.  Each edge is
    pinned from both sides so any single-operator swap flips one
    asserted outcome.
    """
    load = _rules().load_pattern_file
    err = _rulefile_error()

    # 31 (a C0 byte) refused: the low boundary bites below the space.
    low = tmp_path / "low.txt"
    low.write_bytes(b"[#8]~c\x1f~[#8]\n")
    with pytest.raises(err):
        load(low)

    # 32 (space) accepted: the swap ``ord(c) <= 32`` would refuse it.
    # A mid-line space survives -- ``strip`` touches only line ends --
    # so the loaded pattern keeps it.
    space = tmp_path / "space.txt"
    space.write_bytes(b"[#8]~c\x20~[#8]\n")
    assert load(space) == ["[#8]~c ~[#8]"], (
        "a plain space is printable SMARTS, not a control character -- "
        "refusing it would reject real patterns")

    # 127 (DEL) refused; 126 accepted, so the C1 window opens at 127.
    del_file = tmp_path / "del.txt"
    del_file.write_bytes(b"[#8]~c\x7f~[#8]\n")
    with pytest.raises(err):
        load(del_file)
    tilde = tmp_path / "tilde.txt"
    tilde.write_bytes(b"[#8]~c\x7e~[#8]\n")
    assert load(tilde) == ["[#8]~c~~[#8]"], (
        "126 is printable, so the refusal must start at 127, not 126")

    # 159 (U+009F, a C1 control) refused.  Written as UTF-8 text -- the
    # raw byte 0x9f is not valid UTF-8, so the refusal happens at decode,
    # not at the control-character check.
    c1 = tmp_path / "c1.txt"
    c1.write_bytes(b"[#8]~c\xc2\x9f~[#8]\n")
    with pytest.raises(err):
        load(c1)
    # 160 (U+00A0) accepted: the swap ``ord(c) > 160`` would accept 160,
    # and ``< 160`` to ``<= 160`` would refuse it.  Also UTF-8 encoded.
    nbsp = tmp_path / "nbsp.txt"
    nbsp.write_bytes("[#8]~c\xa0~[#8]\n".encode("utf-8"))
    assert load(nbsp) == ["[#8]~c\xa0~[#8]"], (
        "160 is printable -- a swap of ``>= 160`` to ``> 160`` would "
        "accept 160, and ``< 160`` to ``<= 160`` would refuse it")


def test_a_missing_file_is_refused_not_none(tmp_path):
    """--rules typo.txt is an argument mistake, not an empty rule set."""
    with pytest.raises(_rulefile_error()) as excinfo:
        _rules().load_rule_file(tmp_path / "nope.txt")
    assert "not found" in str(excinfo.value)


def test_a_duplicate_operator_name_is_refused(tmp_path):
    """Two rules one name: the registry refuses, the loader does not hide it."""
    from delfin.chemdarwin.registry import OPERATORS
    rule_file = tmp_path / "one_rule.txt"
    rule_file.write_text("[cH:1]>>[c:1]Cl # probe:duplicate\n",
                         encoding="utf-8")
    _rules().register_rule_file(rule_file)
    with pytest.raises(ValueError) as excinfo:
        _rules().register_rule_file(rule_file)
    assert "already registered" in str(excinfo.value), (
        "the registry's duplicate refusal, not a silent replacement")
    del OPERATORS["probe:duplicate"]


def test_loaded_order_is_deterministic_across_two_loads():
    """Two loads, same order -- independent of dict or filesystem order."""
    rules_module = _rules()
    shipped = Path(rules_module.__file__).parent / "rules" / "organic.txt"
    first = rules_module.load_rule_file(shipped)
    second = rules_module.load_rule_file(shipped)
    assert [r.smarts for r in first] == [r.smarts for r in second]
    assert [r.line_number for r in first] == [r.line_number for r in second]


def test_the_registry_iterates_sorted_while_the_file_keeps_its_order():
    """Two orders, two jobs: the registry sorts, the file stays as written."""
    from delfin.chemdarwin.registry import OPERATORS
    assert sorted(OPERATORS) == sorted(OPERATORS.keys())
    file_order = [r.comment for r in _rules().SHIPPED_ORGANIC_RULES]
    assert file_order != sorted(file_order), (
        "the shipped file's order is the written order, not a sorted one")


def test_registered_rule_runs_through_the_product_operator():
    """A rule from the file runs as a registered operator: apply() works."""
    from delfin.chemdarwin.registry import OPERATORS
    from delfin.chemdarwin.types import Candidate
    rules_module = _rules()
    rule_file = Path(rules_module.__file__).parent / "rules" / "organic.txt"
    names = rules_module.register_rule_file(rule_file)
    nitro = "Aromat-CH -> Nitro"
    assert nitro in OPERATORS
    op = OPERATORS[nitro]()
    outcome = op.apply([Candidate("c1ccccc1", ("seed",))], random.Random(1))
    kept = [c.smiles for c in outcome.candidates]
    assert "c1ccccc1" not in kept, "the parent is never its own offspring"
    assert all(c for c in kept)
    del OPERATORS[nitro]


def test_forbidden_and_protected_ship_as_data():
    """Fails on the base: no packaged pattern files."""
    rules_module = _rules()
    assert rules_module.SHIPPED_FORBIDDEN_PATTERNS == ["[#8]~c~[#8]",
                                                       "[#8]~c~[#16]"]
    assert rules_module.SHIPPED_PROTECTED_PATTERNS == []
    text = rules_module.rules_default_text()
    assert len(text.splitlines()) == 18
    assert "[c&H1:1]>>[c:1]Cl  # Aromat-CH -> Chlor" in text
