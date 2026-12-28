"""The rule-set source is reachable from ``delfin chemdarwin space`` -- and
the shipped rule sets have one source.

Two things this file holds together, both red on the base
``land/cd-space-verb`` (PR #1413):

* the REAL CALLER: ``delfin.main.main`` (the console script's own function)
  with ``chemdarwin space --source ruleset:<file>`` writes a space.json
  whose source row names the file and digests its bytes. On the base the
  flag value resolves to nothing and the command exits 2.
* the de-duplicated rule-set surface (package items 1, 2, 3): the shipped
  default rule set is a FILE read by the loader (no retyped module
  constant), the morphing operator takes it BY NAME through the loader, a
  wrong RNG raises ValueError where an assert used to vanish under
  ``python -O``, and the file's two lines are pinned equal to the two
  operators' SMARTS -- one source, or the two drift.

Every test here is red on the base for a named reason. Where a seam the
package shares with the base (the run route, the registry, the loader) is
involved, the test keeps that anchor AND adds the new-surface claim, so a
red names the new seam rather than a broken environment.
"""
from __future__ import annotations

import hashlib
import json
import random

import pytest

pytest.importorskip("rdkit", reason="the sources are RDKit's")

BENZENE = "c1ccccc1"


def _rules_dir():
    from delfin.chemdarwin.rules import shipped_rules_dir
    return shipped_rules_dir()


# ---------------------------------------------------------------------------
# the real caller: delfin.main.main, the console script's own function
# ---------------------------------------------------------------------------

def test_the_space_verb_grows_a_ruleset_space_and_records_the_file(tmp_path):
    """RED ON BASE: --source ruleset:<path> exits 2 there (unknown source).

    On the branch it exits 0, and the written record's source row carries
    the file path and the sha256 of its bytes -- the product caller that
    makes the record-provenance rule FIRE.
    """
    from delfin.main import main

    out = tmp_path / "space"
    organic = _rules_dir() / "organic.txt"
    rc = main(["chemdarwin", "space", "--seed", BENZENE,
               "--source", f"ruleset:{organic}",
               "--depth", "1", "--max-molecules", "60", "--out", str(out)])
    assert rc == 0, f"exit {rc}"
    record = json.loads((out / "space.json").read_text(encoding="utf-8"))
    rows = [s for s in record["sources"] if s["name"].startswith("ruleset:")]
    assert rows, "the record must name the ruleset source"
    assert rows[0]["file"] == str(organic)
    assert rows[0]["sha256"] == hashlib.sha256(
        organic.read_bytes()).hexdigest()
    assert record["counts"]["molecules"] > 1, (
        "a rule set that reaches nothing proves the wiring, not the space")


def test_the_space_verb_refuses_a_ruleset_source_without_its_file(tmp_path,
                                                                  capsys):
    """RED ON BASE for the reason it names: there the source resolves to
    nothing, so the refusal is "no ChemDarwin space source" -- it cannot
    name any data to supply. On the branch the source resolves, sees it
    was given no file, and build_space refuses BY NAME before any work:
    the message says the ruleset: source NEEDS the path to a rule file.
    That sentence is the claim; exit 2 alone would be green on both."""
    from delfin.main import main

    out = tmp_path / "refused"
    with pytest.raises(SystemExit) as refusal:
        main(["chemdarwin", "space", "--seed", "CCO", "--source", "ruleset",
              "--out", str(out)])
    assert refusal.value.code == 2
    assert not (out / "space.json").exists(), (
        "a refused command must leave no record behind")
    err = capsys.readouterr().err
    assert "ruleset:" in err and "needs the path" in err, (
        f"the refusal must name the source and the rule-file path it "
        f"needs; got: {err!r}")


def test_the_pattern_files_reach_the_source_and_the_record(tmp_path):
    """RED ON BASE: --forbidden-file does not exist there (exit 2 on the
    flag itself). On the branch the constraint AND its digest land in the
    record row: a reproduction needs the constraints identified, not
    merely quoted."""
    from delfin.main import main

    out = tmp_path / "guarded"
    forbidden = tmp_path / "forb.txt"
    forbidden.write_text("[Cl][#6]\n", encoding="utf-8")
    rules = tmp_path / "one.txt"
    rules.write_text("[CH3:1]>>[CH2:1]Cl\n", encoding="utf-8")
    rc = main(["chemdarwin", "space", "--seed", "CC",
               "--source", f"ruleset:{rules}",
               "--forbidden-file", str(forbidden),
               "--out", str(out)])
    assert rc == 0
    record = json.loads((out / "space.json").read_text(encoding="utf-8"))
    row = [s for s in record["sources"] if s["name"].startswith("ruleset:")][0]
    assert row["forbidden_file"] == str(forbidden)
    assert row["forbidden_sha256"] == hashlib.sha256(
        forbidden.read_bytes()).hexdigest()
    # And the constraint actually bound the build: CCCl is forbidden.
    made = [m["smiles"] for m in record["molecules"] if not m["is_seed"]]
    assert made == [], f"the forbidden file did not bind: {made}"


def test_a_pattern_file_binds_the_operator_source_too(tmp_path):
    """The patterns apply to EVERY source, so no source refuses them.

    RED ON BASE and on the commit before this one, for opposite reasons: on
    the base the FLAG is unknown (argparse answers 'unrecognized
    arguments'); before the space-level gate the command REFUSED the flag
    beside anything but a ruleset: source, because the patterns reached
    that one source's engine and no other. What that refusal protected --
    a constraint the build never sees -- is now protected by the gate
    itself, which is the better place: the constraint binds whatever made
    the product. Measured here: the operator turns CCO into CCN, the
    pattern forbids nitrogen, and the space is the seed alone with the
    refusal counted.
    """
    from delfin.main import main

    forbidden = tmp_path / "forb.txt"
    forbidden.write_text("[#7]\n", encoding="utf-8")
    out = tmp_path / "x"
    rc = main(["chemdarwin", "space", "--seed", "CCO",
               "--source", "operator:mutation:oh_to_nh2",
               "--forbidden-file", str(forbidden),
               "--out", str(out)])
    assert rc == 0
    record = json.loads((out / "space.json").read_text(encoding="utf-8"))
    made = [m["smiles"] for m in record["molecules"] if not m["is_seed"]]
    assert made == [], f"the amine the operator makes forms [#7]: {made}"
    row = record["sources"][0]
    assert row["blocked"] == 1, row
    assert record["definition"]["constraints"]["forbidden"] == ["[#7]"]


# ---------------------------------------------------------------------------
# one source for the shipped rule sets (items 2 and 3)
# ---------------------------------------------------------------------------

def test_the_default_rule_set_is_a_file_the_loader_reads(tmp_path):
    """RED ON BASE: DEFAULT_RULES is a hand-typed module constant there and
    operators.py has no ruleset_text / DEFAULT_RULES_FILE.

    On the branch the shipped default lives in a rule file under the
    shipped rules directory, is read through the loader, and its text
    still parses to the same two reactions the constant used to carry.
    """
    from delfin.chemdarwin import operators
    from delfin.chemdarwin import morphing

    assert hasattr(operators, "DEFAULT_RULES_FILE"), (
        "the default rule set must name its file")
    shipped = _rules_dir() / f"{operators.DEFAULT_RULES_FILE}.txt"
    assert shipped.is_file(), f"{shipped} must exist and ship with the rest"
    text = operators.default_rules_text()
    assert morphing.parse_rules(text) == [
        "[CX4:1][OX2H1:2]>>[CX4:1][NH2:2]", "[cH:1].[cH:2]>>[c:1][c:2]"], (
        "the file must give the two shipped reactions, in order")
    assert operators.DEFAULT_RULES == text, (
        "the module constant is the file's text, not a second copy")


def test_the_shipped_file_lines_equal_the_two_operators_smarts():
    """RED ON BASE: the shipped file morphing_default.txt does not exist
    there, so the loader refuses it by name. On the branch this is the
    DRIFT PIN that keeps the ONE source true afterwards: it fails the
    moment anyone edits the file or one operator's SMARTS alone, which is
    exactly what the old hand-typed DEFAULT_RULES constant allowed silently.
    """
    from delfin.chemdarwin import operators
    from delfin.chemdarwin.rules import load_rule_file

    lines = [rule.smarts for rule in
             load_rule_file(_rules_dir() / "morphing_default.txt")]
    assert lines == [operators.OhToNh2Mutation.smarts,
                     operators.BiarylCrossover.smarts]


def test_the_operator_takes_its_rule_set_by_name(tmp_path):
    """RED ON BASE: the operator has no rule_set attribute; its rule set is
    the module constant (item 3: one way in, not two).

    On the branch: pointing rule_set at a file of one's own drives THAT
    file -- loaded through the loader -- and a file that cannot load is a
    RECORDED failure, not a traceback out of apply() (run.py calls apply()
    bare).
    """
    from delfin.chemdarwin.operators import RuleSetMorphingOperator
    from delfin.chemdarwin.types import Candidate

    assert hasattr(RuleSetMorphingOperator, "rule_set"), (
        "the operator must carry its rule set as a NAME")
    own = tmp_path / "own.txt"
    own.write_text("[OH:1]>>[NH2:1]\n", encoding="utf-8")

    class _Own(RuleSetMorphingOperator):
        rule_set = str(tmp_path / "own.txt")

    parents = [Candidate("CCO", ("seed",)), Candidate("CCC", ("seed",)),
               Candidate("CCCO", ("seed",))]
    outcome = _Own().apply(parents, random.Random(1))
    assert any(c.smiles == "CCN" for c in outcome.candidates), (
        f"the named file must DRIVE the engine: {outcome.reason}")

    class _Broken(RuleSetMorphingOperator):
        rule_set = str(tmp_path / "missing.txt")

    refused = _Broken().apply(parents, random.Random(1))
    assert not refused.candidates and refused.reason, (
        "an unloadable rule set is a recorded failure, not a crash")
    assert "missing.txt" in refused.reason, (
        "the refusal must name the file that could not load")


# ---------------------------------------------------------------------------
# an assert is not an argument check (item 1)
# ---------------------------------------------------------------------------

def test_a_wrong_rng_raises_value_error_and_survives_python_O(tmp_path):
    """RED ON BASE: the guard there is ``assert isinstance(rng,
    random.Random)`` -- an AssertionError under -O (the test runs with
    python -O to prove it vanishes), no error at all is NOT acceptable but
    neither is an assert. On the branch a wrong RNG raises ValueError.
    """
    import subprocess
    import sys

    from conftest import child_env

    probe = (
        "import random\n"
        "from delfin.chemdarwin.operators import RuleSetMorphingOperator\n"
        "from delfin.chemdarwin.types import Candidate\n"
        "op = RuleSetMorphingOperator()\n"
        "p = [Candidate('CCO', ('seed',)), Candidate('CCC', ('seed',)),\n"
        "     Candidate('CCCO', ('seed',))]\n"
        "try:\n"
        "    op.apply(p, 'not-an-rng')\n"
        "    print('NOT_CHECKED')\n"
        "except ValueError:\n"
        "    print('VALUE_ERROR')\n"
        "except AssertionError:\n"
        "    print('ASSERT_ONLY')\n"
    )
    done = subprocess.run([sys.executable, "-O", "-c", probe],
                          capture_output=True, text=True, timeout=300,
                          env=child_env(tmp_path))
    assert done.returncode == 0, done.stderr
    # Under -O an assert disappears: only a real check still answers.
    assert done.stdout.strip().endswith("VALUE_ERROR"), (
        f"under python -O the guard answered {done.stdout.strip()!r}; an "
        f"assert is not an argument check")


# ---------------------------------------------------------------------------
# shared seams: each keeps its both-sides anchor and carries the NEW claim
# that makes it red on the base (the land gate refuses both-sides controls)
# ---------------------------------------------------------------------------

def test_a_plain_run_route_still_works_and_records_its_rule_set_name(tmp_path):
    """The run anchor (both sides) PLUS the one-source claim: the run's
    record names the DEFAULT rule set as a NAME the loader reads
    (``morphing_default``), not a module constant someone retyped.

    Red on base: there is no rule_set name on the operator there, so the
    claim's getattr default (None) fails -- the anchor (rc == 0) is not
    what makes this red.
    """
    from delfin.main import main

    rc = main(["chemdarwin", "run", "--oracle", "qed", "--budget", "2",
               "--seed", "3", "--out", str(tmp_path / "run")])
    assert rc == 0
    import delfin.chemdarwin.operators  # noqa: F401 -- registers
    from delfin.chemdarwin.registry import get_operator
    assert getattr(get_operator("morphing:ruleset"), "rule_set", None) == \
        "morphing_default", (
        "the shipped engine's rule set must be the named file")


def test_the_two_shipped_operators_still_load_and_match_the_default_file():
    """The registry anchor (both sides) PLUS the drift pin: the shipped
    rule-set FILE holds exactly the two operators' SMARTS, so the one
    source cannot drift from the operators it replaced (package item 2's
    promise). Red on base: ``morphing_default.txt`` does not exist there
    and the loader refuses it — the file IS the new source.
    """
    import delfin.chemdarwin.operators  # noqa: F401 -- registers
    from delfin.chemdarwin.registry import get_operator
    from delfin.chemdarwin.rules import load_rule_file, shipped_rules_dir

    assert get_operator("mutation:oh_to_nh2").smarts == \
        "[CX4:1][OX2H1:2]>>[CX4:1][NH2:2]"
    assert get_operator("crossover:biaryl").arity == 2
    lines = [r.smarts for r in load_rule_file(
        shipped_rules_dir() / "morphing_default.txt")]
    assert lines == [get_operator("mutation:oh_to_nh2").smarts,
                     "[cH:1].[cH:2]>>[c:1][c:2]"], (
        "the shipped rule-set file and the shipped operators' SMARTS "
        "disagree: that is the drift the file exists to prevent")


def test_the_loader_refuses_a_malformed_line_and_the_source_shares_it(tmp_path,
                                                                      capsys):
    """The loader anchor (both sides: line number in the message) PLUS the
    claim that the new source routes its refusals through that SAME loader
    instead of a second guard: a malformed rule file named on the command
    line is refused with the loader's own 'file:line' text. Red on base:
    there the space verb exits 2 for the OTHER reason (an unknown source
    name), whose text never carries the file's line number.
    """
    from delfin.chemdarwin.rules import RuleFileError, load_rule_file

    bad = tmp_path / "bad.txt"
    bad.write_text("nonsense without arrows\n", encoding="utf-8")
    with pytest.raises(RuleFileError) as exc:
        load_rule_file(bad)
    assert "bad.txt:1" in str(exc.value)

    from delfin.main import main
    bad2 = tmp_path / "bad2.txt"
    bad2.write_text("nonsense without arrows\n", encoding="utf-8")
    with pytest.raises(SystemExit) as refusal:
        main(["chemdarwin", "space", "--source", f"ruleset:{bad2}",
              "--seed", "CCO", "--out", str(tmp_path / "sp")])
    assert refusal.value.code == 2, "the malformed file was not refused"
    err = capsys.readouterr().err
    assert "bad2.txt:1" in err, (
        f"the refusal must be the loader's file:line message, got: {err}")
