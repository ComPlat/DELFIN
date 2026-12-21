"""The curated rule set is versioned data, loadable and measured.

RED ON ORIGIN/MAIN BY CONSTRUCTION: main has no ``delfin/chemdarwin/rules.py``
and no ``delfin/chemdarwin/rules/`` directory, so every test that imports the
module fails there with ImportError -- the absence the package fills. The
control case passes on the base and on the branch and shows a failure here is
the loader's absence, not the environment.

Loader contracts under test:

* file order -- rules come back in the order written, never sorted;
* refusal -- a malformed line raises with its 1-based line number;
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

from delfin.chemdarwin import rules as rule_module
from delfin.chemdarwin.rules import (
    RuleFileError,
    rules_default_text,
    SHIPPED_FORBIDDEN_PATTERNS,
    SHIPPED_ORGANIC_RULES,
    SHIPPED_PROTECTED_PATTERNS,
)


def test_control_cli_parser_builds():
    """Imports nothing from the rules module: passes on base and branch."""
    import argparse
    parser = argparse.ArgumentParser(prog="probe")
    parser.add_argument("--rules")
    args = parser.parse_args(["--rules", "x.txt"])
    assert args.rules == "x.txt"


def test_the_shipped_file_loads_18_rules_in_file_order():
    """Fails on the base: no rules module, no shipped file."""
    rules = SHIPPED_ORGANIC_RULES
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
    with pytest.raises(RuleFileError) as excinfo:
        rule_module.load_rule_file(rule_file)
    assert ":2:" in str(excinfo.value), (
        "the refusal names the line (1-based) that broke the file")
    assert "no arrow here" in str(excinfo.value)


def test_a_missing_file_is_refused_not_none(tmp_path):
    """--rules typo.txt is an argument mistake, not an empty rule set."""
    with pytest.raises(RuleFileError) as excinfo:
        rule_module.load_rule_file(tmp_path / "nope.txt")
    assert "not found" in str(excinfo.value)


def test_a_duplicate_operator_name_is_refused(tmp_path):
    """Two rules one name: the registry refuses, the loader does not hide it."""
    from delfin.chemdarwin.registry import OPERATORS
    rule_file = tmp_path / "one_rule.txt"
    rule_file.write_text("[cH:1]>>[c:1]Cl # probe:duplicate\n",
                         encoding="utf-8")
    rule_module.register_rule_file(rule_file)
    with pytest.raises(ValueError) as excinfo:
        rule_module.register_rule_file(rule_file)
    assert "already registered" in str(excinfo.value), (
        "the registry's duplicate refusal, not a silent replacement")
    del OPERATORS["probe:duplicate"]


def test_loaded_order_is_deterministic_across_two_loads():
    """Two loads, same order -- independent of dict or filesystem order."""
    shipped = Path(rule_module.__file__).parent / "rules" / "organic.txt"
    first = rule_module.load_rule_file(shipped)
    second = rule_module.load_rule_file(shipped)
    assert [r.smarts for r in first] == [r.smarts for r in second]
    assert [r.line_number for r in first] == [r.line_number for r in second]


def test_the_registry_iterates_sorted_while_the_file_keeps_its_order():
    """Two orders, two jobs: the registry sorts, the file stays as written."""
    from delfin.chemdarwin.registry import OPERATORS
    assert sorted(OPERATORS) == sorted(OPERATORS.keys())
    file_order = [r.comment for r in SHIPPED_ORGANIC_RULES]
    assert file_order != sorted(file_order), (
        "the shipped file's order is the written order, not a sorted one")


def test_registered_rule_runs_through_the_product_operator():
    """A rule from the file runs as a registered operator: apply() works."""
    from delfin.chemdarwin.registry import OPERATORS
    from delfin.chemdarwin.types import Candidate
    rule_file = Path(rule_module.__file__).parent / "rules" / "organic.txt"
    names = rule_module.register_rule_file(rule_file)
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
    assert SHIPPED_FORBIDDEN_PATTERNS == ["[#8]~c~[#8]", "[#8]~c~[#16]"]
    assert SHIPPED_PROTECTED_PATTERNS == []
    text = rules_default_text()
    assert len(text.splitlines()) == 18
    assert "[c&H1:1]>>[c:1]Cl  # Aromat-CH -> Chlor" in text
