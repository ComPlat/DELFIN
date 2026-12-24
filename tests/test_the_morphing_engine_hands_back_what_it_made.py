"""The morphing engine hands back what it made, and says what it dropped.

Findings of an independent review of the engine-lift branch, each reproduced
before the fix:

* products were canonicalised without stereochemistry or isotopes, and the
  GA operator built its candidates from those strings, so the oracle scored
  a different molecule than the rules had made;
* a multi-template product set was reduced to its first member, so a rule
  that splits its reactant scored half of its own output;
* three rejection reasons were not counted at all, so a call whose products
  were all dropped by the ring lock reported that the rules had produced
  nothing, and a caller could not reconstruct the raw product count;
* every survivor inherited every parent's provenance, including partners
  that took no part in its rule;
* the pattern filters counted against the molecule being transformed while
  the docstring promised the seed, so a forbidden group could creep in one
  round at a time;
* a run with no operators died inside breeding, after the seeds had been
  measured, and an empty rule set raised out of the operator instead of
  becoming a recorded failure.
"""
from __future__ import annotations

import random

import pytest

pytest.importorskip("rdkit", reason="the engine is RDKit's")

from delfin.chemdarwin import morphing  # noqa: E402
from delfin.chemdarwin.operators import RuleSetMorphingOperator  # noqa: E402
from delfin.chemdarwin.run import Run, RunConfig  # noqa: E402
from delfin.chemdarwin.types import Candidate  # noqa: E402

OH_TO_NH2 = "[CX4:1][OX2H1:2]>>[CX4:1][NH2:2]"


def _children(parents):
    """One proposal from the shipped rule set."""
    return RuleSetMorphingOperator().apply(parents, random.Random(1))


# ---------------------------------------------------------------------------
# the molecule the oracle will score
# ---------------------------------------------------------------------------

def test_a_childs_stereochemistry_is_the_one_the_rule_produced():
    """A GA candidate must BE the molecule the reaction made."""
    out = _children([Candidate("C[C@H](O)CC", provenance=("seed",)),
                     Candidate("c1ccccc1", provenance=("seed",)),
                     Candidate("CCC", provenance=("seed",))])
    assert out.candidates, out.reason
    assert any("@" in c.smiles for c in out.candidates), (
        "the child lost its stereocentre: "
        f"{[c.smiles for c in out.candidates]}")


def test_a_childs_isotopes_are_the_ones_the_rule_produced():
    """The same for an isotopologue: 13C is part of the identity."""
    result = morphing.apply_rules("[13CH3]CO", OH_TO_NH2, isomeric=True)
    assert any("13" in smiles for smiles, _ in result.products), (
        f"the isotope label is gone: {[s for s, _ in result.products]}")


def test_control_the_dashboard_still_deduplicates_flat():
    """Control: the tab's own behaviour is unchanged (isomeric off)."""
    result = morphing.apply_rules("C[C@H](O)CC", OH_TO_NH2)
    assert [s for s, _ in result.products] == ["CCC(C)N"], (
        "the dashboard path changed, and the lift must not change it")


def test_a_rule_that_splits_its_reactant_is_not_scored_by_half():
    """Both products or none: one half of a reaction is not a molecule."""
    split = "[C:1][OH:2]>>[C:1].[OH2:2]"
    joined = morphing.apply_rules("CCO", split, join_products=True,
                                  keep_rings=False, drop_fragmented=False)
    assert [s for s, _ in joined.products] == ["CC.O"], (
        "the product set must come back whole")
    with pytest.raises(ValueError) as exc:
        morphing.apply_rules("CCO", split, join_products=True,
                             keep_rings=False)
    assert "fragmented" in str(exc.value), (
        "with the fragmentation guard on, a split product is a counted "
        "rejection, not a half-molecule score")


def test_control_the_dashboard_keeps_its_first_product_rule():
    """Control: without join_products the tab's old answer stands."""
    split = "[C:1][OH:2]>>[C:1].[OH2:2]"
    result = morphing.apply_rules("CCO", split, keep_rings=False)
    assert [s for s, _ in result.products] == ["CC"]


# ---------------------------------------------------------------------------
# what the engine says it dropped
# ---------------------------------------------------------------------------

def test_a_ring_locked_run_says_the_ring_lock_dropped_them():
    """'No products' was false: the rules produced one and the lock took it."""
    with pytest.raises(ValueError) as exc:
        morphing.apply_rules("CCc1ccc(O)cc1", "[OH:1]>>[O:1]C1CC1",
                             keep_rings=True)
    assert "ring count" in str(exc.value), str(exc.value)
    assert exc.value.counters["rings"] == 1


def test_the_counters_account_for_every_raw_product():
    """Survivors plus counters is EXACTLY the number of raw products made.

    Measured before the fix: one proposal from three benzene parents ran 72
    product sets across its partner applications and reported raw=1,
    because duplicates, sanitisation failures and ring rejections were
    counted nowhere. That number is the run record's children_proposed.

    The exact case is chlorination of benzene: the pattern matches each of
    the six aromatic CH, so RDKit returns six product sets and all six are
    the same molecule -- one survivor and five duplicates, raw six. An
    equality, not a bound: with a lower bound, double-counting any reason
    kept the test green (verified by doubling the duplicate counter).
    """
    one_rule = morphing.apply_rules("c1ccccc1", "[cH:1]>>[c:1]Cl",
                                   keep_rings=False)
    assert set(one_rule.counters) == {
        "filtered", "protected", "fragmented", "radical", "oversized",
        "rings", "unsanitisable", "duplicate", "over_ceiling"}, (
        f"the engine hides rejection reasons: {sorted(one_rule.counters)}")
    assert len(one_rule.products) == 1
    assert one_rule.counters["duplicate"] == 5
    assert (len(one_rule.products)
            + sum(one_rule.counters.values())) == 6, (
        f"six aromatic CH, six product sets: {one_rule.counters}")


def test_the_count_survives_the_product_ceiling():
    """A capped call still accounts for what the reaction produced.

    RunReactants builds every product set before the first is judged, so
    stopping at the ceiling leaves made products unjudged -- and they were
    counted nowhere, so the same benzene chlorination reported raw 1
    instead of 6 as soon as a ceiling was set.
    """
    capped = morphing.apply_rules("c1ccccc1", "[cH:1]>>[c:1]Cl",
                                  keep_rings=False, max_products=1)
    assert len(capped.products) == 1
    assert capped.counters["over_ceiling"] == 5
    assert (len(capped.products) + sum(capped.counters.values())) == 6


def test_the_operators_raw_count_is_the_engines_raw_count():
    """What the GA records as children_proposed comes from those counters."""
    out = _children([Candidate("c1ccccc1", provenance=("seed",)),
                     Candidate("c1ccccc1", provenance=("seed", "a")),
                     Candidate("CCC", provenance=("seed", "b"))])
    assert out.raw > len(out.candidates) * 10, (
        f"raw={out.raw} for {len(out.candidates)} kept children "
        f"(measured here: 348 raw)")


# ---------------------------------------------------------------------------
# lineage and filters
# ---------------------------------------------------------------------------

def test_a_child_inherits_only_from_the_molecules_that_made_it():
    """A unary rule on the seed does not descend from the partners."""
    out = _children([Candidate("CCO", provenance=("seed",)),
                     Candidate("c1ccccc1", provenance=("seed", "benzene")),
                     Candidate("CCC", provenance=("seed", "propane"))])
    amine = [c for c in out.candidates if c.smiles == "CCN"]
    assert amine, [c.smiles for c in out.candidates]
    assert amine[0].provenance == ("seed", "morphing:ruleset"), (
        f"the child of a one-reactant rule claims {amine[0].provenance}")


def test_control_a_crossover_child_names_the_partner_it_used():
    """Control: a two-reactant product DOES inherit from its partner."""
    out = _children([Candidate("c1ccccc1", provenance=("seed",)),
                     Candidate("c1ccccc1", provenance=("seed", "partner")),
                     Candidate("CCC", provenance=("seed", "unused"))])
    biphenyl = [c for c in out.candidates
                if c.smiles == "c1ccc(-c2ccccc2)cc1"]
    assert biphenyl, [c.smiles for c in out.candidates]
    assert "partner" in biphenyl[0].provenance
    assert "unused" not in biphenyl[0].provenance, (
        "a partner that took no part is not an ancestor")


def test_a_forbidden_group_cannot_creep_in_one_round_at_a_time():
    """The filter counts against the seed, as the docstring promises.

    Measured: with rules OH->NH2 and CH3->CH2Cl, both lines forbidding the
    group the OTHER rule adds, two rounds over CCO produced NCCCl with zero
    filtered products -- each step compared its product with its immediate
    precursor, which already carried the group.
    """
    rules = "[OH:1]>>[NH2:1]\n[CH3:1]>>[CH2:1]Cl"
    shared = dict(iterations=2, keep_rings=False,
                  forbidden_patterns="Cl\nN")
    loose = morphing.apply_rules("CCO", rules, **shared)
    strict = morphing.apply_rules("CCO", rules, filters_from_seed=True,
                                  **shared)
    assert "NCCCl" in [s for s, _ in loose.products]
    assert "NCCCl" not in [s for s, _ in strict.products], (
        "the product carries both forbidden groups the seed did not have")
    assert strict.counters["filtered"] == 2


# ---------------------------------------------------------------------------
# what refuses before anything is spent
# ---------------------------------------------------------------------------

def test_a_run_with_no_operators_refuses_before_it_measures():
    """Nothing to breed with is a configuration error, not a crash."""
    with pytest.raises(ValueError) as exc:
        Run(RunConfig(seed=1, budget=2, oracle="qed", seeds=["CCO"],
                      operators=[]))
    assert "operator" in str(exc.value)


def test_an_empty_rule_set_is_a_recorded_failure_not_a_crash():
    """A malformed rule becomes an OperatorOutcome; so must an empty one."""

    class _NoRules(RuleSetMorphingOperator):
        rules = ""

    outcome = _NoRules().apply(
        [Candidate("CCO", provenance=("seed",)),
         Candidate("c1ccccc1", provenance=("seed",)),
         Candidate("CCC", provenance=("seed",))], random.Random(1))
    assert not outcome.candidates
    assert "morphing:ruleset" in outcome.reason


def test_control_the_shipped_rule_set_still_breeds():
    """Control: the operator proposes from its own defaults."""
    out = _children([Candidate("CCO", provenance=("seed",)),
                     Candidate("c1ccccc1", provenance=("seed",)),
                     Candidate("CCC", provenance=("seed",))])
    assert out.candidates and out.reason == ""
