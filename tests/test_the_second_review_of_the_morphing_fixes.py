"""The second review: what the fixes themselves got wrong.

An independent review of the fixes to the engine, its GA operator and the
rule loader found nine further defects. Each is reproduced here before its
fix -- a fix that is wrong in a new way is worse than the defect it
replaced, because the test written with it says the matter is settled.
"""
from __future__ import annotations

import random

import pytest

pytest.importorskip("rdkit", reason="the engine is RDKit's")

from delfin.chemdarwin import morphing, rules  # noqa: E402
from delfin.chemdarwin.operators import (  # noqa: E402
    RuleSetMorphingOperator)
from delfin.chemdarwin.registry import OPERATORS  # noqa: E402
from delfin.chemdarwin.types import Candidate  # noqa: E402

#: A reaction whose colon is an AROMATIC BOND, not a label: a CH with an
#: aromatic nitrogen neighbour. Benzene has no such position.
AROMATIC_COLON = "n:[cH:1]>>[c:1]Cl"


def test_a_colon_that_is_an_aromatic_bond_is_not_a_label():
    """Stripping it silently widened the chemistry of the rule.

    Measured: with the label branch stripping any colon outside brackets,
    this rule became "[cH:1]>>[c:1]Cl" and chlorinated benzene, which has
    no CH next to an aromatic nitrogen. The dashboard runs the same
    function, so the rule box changed meaning too.
    """
    assert morphing.parse_rules(AROMATIC_COLON) == [AROMATIC_COLON]
    with pytest.raises(ValueError) as exc:
        morphing.apply_rules("c1ccccc1", AROMATIC_COLON, keep_rings=False)
    assert "no products" in str(exc.value), (
        "benzene has no CH with an aromatic nitrogen neighbour, so this "
        "rule must produce nothing on it")


def test_control_a_real_label_is_still_cut():
    """CONTROL: the documented "name:A>>B" keeps working."""
    assert morphing.parse_rules("my rule: [CH3:1]>>[CH3:1]Cl") == [
        "[CH3:1]>>[CH3:1]Cl"]


def test_a_product_of_two_rounds_keeps_the_partner_it_was_built_from():
    """Ancestry accumulates: round 2 inherits round 1's partners.

    Measured: a biphenyl made from benzene and pyridine, then fluorinated
    in the next round, recorded no pyridine ancestor at all -- although
    the pyridine ring is physically in the product.
    """
    rule_lines = ["[cH:1].[cH:2]>>[c:1][c:2]", "[cH:1]>>[c:1]F"]
    result = morphing.apply_rules(
        "c1ccccc1", "\n".join(rule_lines), iterations=2, keep_rings=False,
        partners={rule_lines[0]: ("c1ccncc1",)}, max_products=40)
    with_fluorine = [(s, used) for s, (_rule, used) in result.origins.items()
                     if "F" in s and "n" in s]
    assert with_fluorine, "no fluorinated pyridyl product was made"
    for smiles, used in with_fluorine:
        assert "c1ccncc1" in used, (
            f"{smiles} contains the partner ring and records {used}")


def test_a_blank_second_filter_row_is_not_a_filter_on_every_rule():
    """"N\n" is a filter for rule one and nothing for rule two.

    The single-line broadcast is for a box that holds ONE line. Counting
    lines with splitlines() dropped the empty second line, so a filter
     typed for the first rule alone was applied to all of them: the second
    rule's amine product disappeared with no one asking for that.
    """
    two_rules = "[OH:1]>>[NH2:1]\n[CH3:1]>>[CH2:1]N"
    result = morphing.apply_rules("CCO", two_rules, keep_rings=False,
                                  forbidden_patterns="N\n")
    made = [smiles for smiles, _ in result.products]
    assert "CCN" not in made, "the first line filters the first rule"
    assert "NCCO" in made, (
        f"the second rule has an empty filter line and must not be "
        f"filtered: {made}")


def test_a_product_inherits_from_the_first_instance_of_a_repeated_parent():
    """Two parents that are the same molecule: first one wins, as dedup does.

    The engine reports partners by SMILES, so two instances of benzene
    cannot be told apart. The product deduplication keeps the FIRST route
    to a molecule, so the lineage follows the first instance too; a
    last-one-wins map gave a product of the first parent the second
    parent's history.
    """
    out = RuleSetMorphingOperator().apply(
        [Candidate("c1ccccc1", provenance=("seed",)),
         Candidate("c1ccccc1", provenance=("seed", "first")),
         Candidate("c1ccccc1", provenance=("seed", "second"))],
        random.Random(1))
    biphenyl = [c for c in out.candidates
                if c.smiles == "c1ccc(-c2ccccc2)cc1"]
    assert biphenyl, [c.smiles for c in out.candidates]
    assert "first" in biphenyl[0].provenance
    assert "second" not in biphenyl[0].provenance, (
        f"the lineage follows the first instance: {biphenyl[0].provenance}")


def test_a_refused_command_line_leaves_no_operator_registered(tmp_path):
    """The cleanup covers the refusals, not only the runs that start.

    Measured: --rules with the shipped file and an unknown oracle exited 2
    and left all 18 rule operators in the process-global registry, so the
    next run in that process inherited them and a corrected retry hit
    "already registered" on every line.
    """
    from delfin.chemdarwin.cli import run_cli
    rule_file = tmp_path / "rules.txt"
    rule_file.write_text("[cH:1]>>[c:1]Cl  # probe:refused\n",
                         encoding="utf-8")
    before = set(OPERATORS)
    with pytest.raises(SystemExit) as exc:
        run_cli(["run", "--oracle", "no_such_oracle", "--seed", "1",
                 "--budget", "2", "--rules", str(rule_file),
                 "--out", str(tmp_path / "out")])
    assert exc.value.code == 2
    assert set(OPERATORS) == before, (
        f"left behind by a refused command: "
        f"{sorted(set(OPERATORS) - before)}")


def test_a_reaction_that_compiles_but_cannot_run_is_refused(tmp_path):
    """Compiling is not being runnable.

    "[C:1][C:1]>>[C:1]N" compiles, registered, and then failed inside the
    run with "initMatchers() must be called before runReactants()" because
    its reactant map numbers repeat -- exactly the late failure the
    load-time check exists to prevent.
    """
    bad = tmp_path / "unrunnable.txt"
    bad.write_text("[C:1][C:1]>>[C:1]N  # probe:dupmap\n", encoding="utf-8")
    with pytest.raises(rules.RuleFileError) as exc:
        rules.load_rule_file(bad)
    assert "unrunnable.txt:1" in str(exc.value), str(exc.value)


def test_control_the_shipped_rules_pass_the_stricter_check():
    """CONTROL: all 18 shipped rules still load under it."""
    loaded = rules.load_rule_file(rules.shipped_rules_dir() / "organic.txt")
    assert len(loaded) == 18
