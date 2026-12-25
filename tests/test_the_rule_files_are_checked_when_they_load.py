"""The rule files are checked when they load, and for one run only.

Findings of an independent review of the rule-file branch:

* the dashboard put BOTH shipped forbidden patterns on one line, while a
  filter line stands for one rule line -- so 17 of the 18 shipped reactions
  ran with no filter at all, and phenol produced exactly the two motifs the
  defaults forbid;
* a line with ">>" in it loaded, registered as an operator, and only then
  failed inside a run -- without the file and line the loader exists to give;
* every rule operator was built with ``arity=1``, so a valid two-reactant
  rule registered and could never fire;
* a pattern RDKit cannot read loaded as a constraint and was then dropped in
  silence, which removes a chemical constraint without saying so;
* ``--rules`` says "for this run" and registered into the process-global
  registry for good, and a file that failed halfway left its first operators
  behind;
* "a truncated rule file fails loudly at import" was true only of an empty
  one: deleting the last reaction left a valid file with one rule fewer.
"""
from __future__ import annotations

import json

import pytest

pytest.importorskip("rdkit", reason="the checks are RDKit's")

from delfin.chemdarwin import morphing, rules  # noqa: E402
from delfin.chemdarwin.registry import OPERATORS  # noqa: E402


def _unregister(names):
    """Take the test's own registrations out again.

    Imported inside the helper, not at module level: on the pre-fix code
    the registry has no such function, and a file that fails to IMPORT
    there proves nothing about the findings below -- each test should fail
    for its own reason.
    """
    from delfin.chemdarwin.registry import unregister_operator
    for name in names:
        unregister_operator(name)
from delfin.chemdarwin.types import Candidate  # noqa: E402

#: The two motifs the shipped forbidden patterns describe, as the engine
#: canonicalises them. Measured on the branch before the fix, from phenol
#: with the shipped rules and the shipped defaults in the dashboard's own
#: one-line form.
FORBIDDEN_PRODUCTS = ("Oc1ccco1", "Oc1cccs1")


def test_the_shipped_defaults_filter_every_shipped_reaction():
    """One filter line against 18 rules is meant for all 18."""
    text = ";".join(rules.SHIPPED_FORBIDDEN_PATTERNS)
    result = morphing.apply_rules("Oc1ccccc1", rules.rules_default_text(),
                                  forbidden_patterns=text, keep_rings=False)
    made = [smiles for smiles, _ in result.products]
    leaked = [s for s in made if s in FORBIDDEN_PRODUCTS]
    assert not leaked, (
        f"the shipped defaults let {leaked} through: a single filter line "
        f"reached only the first of {len(rules.SHIPPED_ORGANIC_RULES)} rules")
    assert result.counters["filtered"] > 0, (
        "and the filter is doing work, not passing everything")


def test_two_filter_lines_still_belong_to_their_own_rules():
    """CONTROL: more than one line keeps the per-rule mapping."""
    two_rules = "[OH:1]>>[NH2:1]\n[CH3:1]>>[CH2:1]Cl"
    result = morphing.apply_rules("CCO", two_rules, keep_rings=False,
                                  forbidden_patterns="N\n")
    made = [smiles for smiles, _ in result.products]
    assert "CCN" not in made, "the first line filters the first rule"
    assert "OCCCl" in made, (
        "and the second rule, whose line is empty, is not filtered: a "
        "two-line box maps line by line")


def test_a_reaction_rdkit_cannot_compile_is_refused_at_its_line(tmp_path):
    """With the file and the line, from the loader, not from a run."""
    bad = tmp_path / "bad.txt"
    bad.write_text("[cH:1]>>[c:1]Cl  # fine\n"
                   "[C:1]>>[Q:2]  # broken\n", encoding="utf-8")
    with pytest.raises(rules.RuleFileError) as exc:
        rules.load_rule_file(bad)
    assert "bad.txt:2" in str(exc.value), str(exc.value)
    assert "cannot compile" in str(exc.value)


def test_a_two_reactant_rule_registers_with_the_arity_it_declares(tmp_path):
    """A crossover rule that can never fire is not a registered rule."""
    cross = tmp_path / "cross.txt"
    cross.write_text(
        "[cH:1].[cH:2]>>[c:1][c:2]  # probe:crossover\n", encoding="utf-8")
    loaded = rules.load_rule_file(cross)
    assert loaded[0].arity == 2, "the reaction declares two reactants"
    names = rules.register_rule_file(cross)
    try:
        operator = OPERATORS[names[0]]()
        assert operator.arity == 2
        outcome = operator.apply(
            [Candidate("c1ccccc1", ("seed",)),
             Candidate("c1ccccc1", ("seed",))], __import__("random").Random(1))
        assert outcome.candidates, (
            f"a registered crossover rule produced nothing: {outcome.reason}")
    finally:
        _unregister(names)


def test_a_pattern_rdkit_cannot_read_is_refused_not_dropped(tmp_path):
    """A constraint that silently does nothing is worse than a refusal."""
    patterns = tmp_path / "forbidden.txt"
    patterns.write_text("[#8]~c~[#8]\n[this is not smarts]\n",
                        encoding="utf-8")
    with pytest.raises(rules.RuleFileError) as exc:
        rules.load_pattern_file(patterns)
    assert "forbidden.txt:2" in str(exc.value), str(exc.value)


def test_a_file_that_fails_halfway_registers_nothing(tmp_path):
    """All or nothing: a refused command does not change the process."""
    twice = tmp_path / "twice.txt"
    twice.write_text("[cH:1]>>[c:1]Cl  # probe:dup\n"
                     "[cH:1]>>[c:1]Br  # probe:dup\n", encoding="utf-8")
    before = set(OPERATORS)
    with pytest.raises(ValueError):
        rules.register_rule_file(twice)
    assert set(OPERATORS) == before, (
        f"left behind: {sorted(set(OPERATORS) - before)}")


def test_a_truncated_rule_file_is_refused_by_its_declared_count(tmp_path):
    """The shipped files declare how many rules they hold."""
    full = (rules.shipped_rules_dir() / "organic.txt").read_text(
        encoding="utf-8")
    assert "# rules:" in full, "the shipped file declares its count"
    cut = full.rsplit("\n", 2)[0] + "\n"
    truncated = tmp_path / "organic.txt"
    truncated.write_text(cut, encoding="utf-8")
    with pytest.raises(rules.RuleFileError) as exc:
        rules.load_rule_file(truncated)
    assert "truncated" in str(exc.value), str(exc.value)
    assert rules.load_rule_file(rules.shipped_rules_dir() / "organic.txt")


def test_rules_registered_for_a_run_are_gone_when_it_ends(tmp_path):
    """"For this run" is what the flag says, so it is what it does."""
    from delfin.chemdarwin.cli import run_cli
    rule_file = tmp_path / "scoped.txt"
    rule_file.write_text("[cH:1]>>[c:1]Br  # probe:scoped\n",
                         encoding="utf-8")
    before = set(OPERATORS)
    out = tmp_path / "record"
    assert run_cli(["run", "--oracle", "qed", "--seed", "1", "--budget", "4",
                    "--rules", str(rule_file), "--out", str(out)]) == 0
    record = json.loads((out / "run.json").read_text(encoding="utf-8"))
    assert "probe:scoped" in record["operators"], (
        "the run did use the registered rule")
    assert set(OPERATORS) == before, (
        f"still registered after the run: "
        f"{sorted(set(OPERATORS) - before)}")
