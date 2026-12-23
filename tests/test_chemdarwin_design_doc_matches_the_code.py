"""The design doc describes the code that exists.

Measured on the base: ``docs/design/chemdarwin.md`` said under "deliberately
NOT built" that there is "No xTB/DFT oracle yet" and "No benchmark harness",
while the same pull request added both under ``delfin/agent/chemdarwin/`` --
and the doc never named that package at all, though
``delfin/agent/chemdarwin/__init__.py`` points a contributor there for the
rules. A colleague's swarm reading it on day one was told the two things they
were meant to extend did not exist.

The contract now: the doc names both packages, says which entry point carries
which verb, and every file, test and verb it names exists. Each test below
fails on a doc that omits what it names, so "update the doc" cannot be
satisfied by rewording.

No skip, no host dependency: this reads files.
"""

from __future__ import annotations

from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
DOC = ROOT / "docs" / "design" / "chemdarwin.md"


@pytest.fixture(scope="module")
def text() -> str:
    return DOC.read_text(encoding="utf-8")


def test_the_doc_names_both_packages(text):
    """Both halves of the foundation are named, not just the one in the path.

    Fails on the base: ``delfin/agent/chemdarwin`` appears nowhere in the
    document.
    """
    assert "delfin/chemdarwin" in text
    assert "delfin/agent/chemdarwin" in text, (
        "the doc never names the package the agent-side seams live in, "
        "which is where a contributor is sent for the contribution rules")


def test_the_doc_does_not_call_built_things_unbuilt(text):
    """The "NOT built" list does not list what this tree ships.

    Fails on the base, which says "No xTB/DFT oracle yet" and "No benchmark
    harness" while both exist.
    """
    lowered = text.lower()
    assert "no xtb/dft oracle yet" not in lowered, (
        "the doc still says the xTB oracle is not built, and "
        "oracles.XtbGapOracle is registered")
    assert "no benchmark harness" not in lowered, (
        "the doc still says the benchmark harness is not built, and "
        "delfin/agent/chemdarwin/benchmark.py is it")


def test_every_path_the_doc_names_exists(text):
    """A path in the doc is a path in the tree.

    Fails on the base if any named path is missing; it also stops a future
    edit from naming a file that was renamed.
    """
    import re

    named = set(re.findall(r"`(delfin/[A-Za-z0-9_/]+\.py|tests/[A-Za-z0-9_/]+\.py)`",
                           text))
    assert named, "the doc names no file at all, so this test proves nothing"
    missing = sorted(p for p in named if not (ROOT / p).is_file())
    assert not missing, f"the doc names files that are not in the tree: {missing}"


def test_the_doc_says_which_entry_point_carries_which_verb(text):
    """One entry point per verb, stated -- the thing the base got wrong.

    Fails on the base, which told a reader to type ``delfin-agent chemdarwin
    run``; that entry point offers {oracle, bench}.
    """
    assert "delfin chemdarwin run" in text
    # The doc must not present the wrong pairing as runnable.
    assert "delfin-agent chemdarwin run" not in text, (
        "the doc still shows `delfin-agent chemdarwin run`, which the "
        "parser refuses with 'invalid choice: run'")


def test_the_doc_describes_the_space_verb_and_its_two_seams(text):
    """The space verb is documented where a contributor looks for it.

    Fails on the base, where the verb does not exist and the doc does not
    mention it. It asserts the three things a contributor needs and cannot
    guess: the command line, the module, and that the two seams are named --
    a doc that said only "there is a space verb" would fail here.
    """
    lowered = text.lower()
    assert "delfin chemdarwin space" in lowered
    assert "delfin/chemdarwin/space.py" in text
    assert "`source`" in lowered and "`strategy`" in lowered, (
        "the doc must name both seams, not only the verb")
    assert "needs_data" in text, (
        "a source that needs data the caller supplies is the first thing a "
        "contributor hits; the doc must say that it is refused by name")


def test_the_doc_names_the_next_operator_to_lift(text):
    """The dashboard module that is the obvious operator source is named.

    Fails on the base: ``tab_chemdarwin.py`` is dismissed as "drawing pieces"
    with no mention that it is where a metal-aware operator would come from,
    though it holds ``mutate_complex_ligands``.
    """
    assert "tab_chemdarwin.py" in text, (
        "the doc does not name the dashboard module a contributor should "
        "lift the next operator from")


def test_the_doc_states_what_one_ga_path_does_not_search(text):
    """The bound on the search is written down, not left to be discovered.

    What it is bounded BY was wrong until 2026-12-23: the doc said the two
    shipped operators reach nine distinct molecules in total, and a run at
    --budget 200 with the qed oracle refutes it -- RNG seed 0 scores 196
    distinct children over 68 generations and stops on the budget, while
    seeds 2 and 3 score one child and stop after two generations. The spread
    is the RNG seed, not the operator set, and both stop reasons must be in
    the doc so a reader can tell a saturated run from a broken one and an
    early stop from the operators' limit.

    Fails on the base, which says nothing about the bound anywhere, and on
    the version that named a single total: the assertions name the measured
    spread, so neither a vague "the search is limited" nor one number
    satisfies them.
    """
    lowered = text.lower()
    assert "no_valid_offspring" in lowered and "budget_exhausted" in lowered, (
        "the doc does not name both stop reasons, so a reader cannot tell a "
        "saturated run from a broken one")
    assert "distinct children scored" in lowered, (
        "the doc does not state what the GA reaches per RNG seed, so a "
        "reader cannot tell an early stop from the operators' limit")
    assert "| 0 | 196 | 68 |" in text, (
        "the measured row for seed 0 is missing: without it the doc states a "
        "spread it does not back with a number")

def test_contributing_sends_a_chemdarwin_contributor_to_the_rules():
    """CONTRIBUTING has a ChemDarwin entry naming the doc and the suite.

    Fails on the base: CONTRIBUTING.md does not mention ChemDarwin at all, so
    a contributor arriving through the file every contributor reads is sent
    nowhere.
    """
    rules = (ROOT / "CONTRIBUTING.md").read_text(encoding="utf-8")
    lowered = rules.lower()

    assert "chemdarwin" in lowered, "CONTRIBUTING.md never mentions ChemDarwin"
    assert "docs/design/chemdarwin.md" in rules, (
        "CONTRIBUTING does not link the design doc")
    assert "tests/test_chemdarwin_conformance.py" in rules, (
        "CONTRIBUTING does not name the suite a contribution must pass")
    assert "register_oracle" in rules, (
        "CONTRIBUTING does not name how a piece is registered")
