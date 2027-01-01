"""Graph crossover as a space source: ``crossover:graph``.

Red on main (6a571ec0b), for the reason each test names: there is no
crossover source, so ``get_source("crossover:graph")`` raises ``KeyError``
and every source the build offers proposes from ONE parent -- a loop that
cannot recombine two molecules can only walk away from its seed one group at
a time.

What this source is required to guarantee:

* it recombines the parents at THEIR OWN bonds -- the cut is RDKit's
  matched-pair cutter and the graft is RDKit's ``molzip``, the same two
  steps the fragment source takes, so no second chemistry engine appears
  (Jensen, Chem. Sci. 10, 3567 (2019) cuts and recombines the same way);
* both directions are offered: the first parent keeping and the second
  donating, and the other way round, which is the paper's two children;
* the rule recorded is the TRANSFORMATION -- what came out, what went in --
  and the record names BOTH parents, not only the one it was grown from;
* two identical parents are refused BY NAME, never answered with an empty
  space and no reason;
* the configuration of a double bond the cut did not touch survives;
* where a piece may land can be constrained, because without it the same
  machinery hangs a cyano group on the donor nitrogen of the seed.
"""
from __future__ import annotations

import random

import pytest

pytest.importorskip("rdkit", reason="the sources are RDKit's")

#: 4-dimethylamino-4'-nitrostilbene: donor, bridge, acceptor.
SEED = "CN(C)c1ccc(/C=C/c2ccc([N+](=O)[O-])cc2)cc1"
#: 1,4-dicyanobenzene: an acceptor-only partner, so a child that carries a
#: piece of it is recognisable by its nitrile.
PARTNER = "N#Cc1ccc(C#N)cc1"


def _canonical(smiles: str) -> str:
    from rdkit import Chem

    return Chem.MolToSmiles(Chem.MolFromSmiles(smiles))


def _parents(first: str, second: str):
    from delfin.chemdarwin.types import Candidate

    return [Candidate(smiles=first, provenance=("space",)),
            Candidate(smiles=second, provenance=("seed",))]


def _products(outcome):
    return {found[0] for found in outcome.found}


def test_the_source_exists_under_its_published_name():
    """``crossover:graph``, listed, needing no data, wanting two parents."""
    from delfin.chemdarwin.space import get_source, source_names

    source = get_source("crossover:graph")
    assert source.name == "crossover:graph"
    assert source.parents_wanted == 2
    assert source.needs_data is None
    assert "crossover:graph" in source_names()


def test_a_child_carries_a_piece_of_each_parent():
    """The measured case: the seed with the partner's acceptor.

    Measured on this pair (2026-12-31): the seed's nitro group is replaced
    by the partner's nitrile, which is the published acceptor-swap move.
    """
    from delfin.chemdarwin.space import get_source

    outcome = get_source("crossover:graph").propose(
        _parents(SEED, PARTNER), random.Random(7))
    products = _products(outcome)
    assert _canonical("CN(C)c1ccc(/C=C/c2ccc(C#N)cc2)cc1") in products, products


def test_both_directions_are_offered():
    """The partner keeping and the seed donating is the second child.

    Measured on this pair: the partner with the seed's donor is
    4-dimethylaminobenzonitrile, a molecule from the literature, and the
    partner with the seed's acceptor is 4-nitrobenzonitrile.
    """
    from delfin.chemdarwin.space import get_source

    outcome = get_source("crossover:graph").propose(
        _parents(SEED, PARTNER), random.Random(7))
    products = _products(outcome)
    assert _canonical("CN(C)c1ccc(C#N)cc1") in products, products
    assert _canonical("N#Cc1ccc([N+](=O)[O-])cc1") in products, products


def test_the_record_names_both_parents_and_the_transformation():
    """Every product says which molecules made it and what was swapped."""
    from delfin.chemdarwin.space import get_source

    outcome = get_source("crossover:graph").propose(
        _parents(SEED, PARTNER), random.Random(7))
    assert outcome.found
    for found in outcome.found:
        assert len(found) == 3, found
        smiles, rule, took_part = found
        assert set(took_part) == {SEED, PARTNER}, found
        assert ">>" in rule, rule


def test_two_identical_parents_are_refused_by_name():
    """Crossing a molecule with itself is answered, not silently empty."""
    from delfin.chemdarwin.space import get_source

    outcome = get_source("crossover:graph").propose(
        _parents(SEED, SEED), random.Random(7))
    assert not outcome.found
    assert "crossover:graph" in outcome.reason
    assert SEED in outcome.reason


def test_a_parent_with_no_usable_cut_is_refused_with_a_reason():
    """Methane has no bond to cut that leaves more than it removes."""
    from delfin.chemdarwin.space import get_source

    outcome = get_source("crossover:graph").propose(
        _parents("C", "CC"), random.Random(7))
    assert not outcome.found
    assert outcome.reason


def test_the_configuration_of_the_untouched_bridge_survives():
    """A child that kept the stilbene bridge keeps its (E).

    RDKit 2026.03 derives the configuration of a grafted double bond from
    the bond directions only sometimes, which is why ``graft`` reads it
    back; a crossover that lost it would enter the space as a different
    molecule from the one it is.
    """
    from delfin.chemdarwin.space import get_source

    outcome = get_source("crossover:graph").propose(
        _parents(SEED, PARTNER), random.Random(7))
    with_bridge = [s for s in _products(outcome) if "C=C" in s]
    assert with_bridge
    assert all("/C=C/" in s or "\\C=C\\" in s for s in with_bridge), with_bridge


def test_a_declared_context_keeps_the_piece_off_the_donor_nitrogen():
    """Measured junk, and the constraint that removes it.

    Without a context the same machinery answers the N-cyanamide of the
    seed's dimethylamino donor (1 of 6 products on this pair, 2026-12-31):
    a molecule RDKit accepts and nobody would make. With an aromatic-carbon
    context the products are the ring substitutions alone.
    """
    from delfin.chemdarwin.space import get_source

    cyanamide = _canonical("CN(C#N)c1ccc(/C=C/c2ccc([N+](=O)[O-])cc2)cc1")
    free = get_source("crossover:graph").propose(
        _parents(SEED, PARTNER), random.Random(7))
    assert cyanamide in _products(free), sorted(_products(free))
    bound = get_source("crossover:graph", {"crossover:graph": "[c]"}).propose(
        _parents(SEED, PARTNER), random.Random(7))
    assert bound.found
    assert cyanamide not in _products(bound), sorted(_products(bound))


def test_an_unreadable_context_is_refused_at_selection():
    """A SMARTS RDKit cannot read fails by name, not mid-build."""
    from delfin.chemdarwin.space import get_source

    with pytest.raises(ValueError) as caught:
        get_source("crossover:graph", {"crossover:graph": "[c"})
    assert "[c" in str(caught.value)


def test_the_record_of_the_source_names_its_bounds():
    """What a space record adds for this source: the filter it ran."""
    from delfin.chemdarwin.space import get_source

    source = get_source("crossover:graph")
    assert source.record_provenance["max_removed_fraction"] > 0
    assert source.record_provenance["max_pairs"] >= 1
    assert source.record_provenance["attach"] is None


def test_the_loop_can_breed_with_it():
    """A space built from two seeds with this source alone grows."""
    from delfin.chemdarwin.space import (
        ExhaustiveStrategy,
        Gate,
        build_space,
        get_source,
    )

    space = build_space([SEED, PARTNER], [get_source("crossover:graph")],
                        ExhaustiveStrategy(), depth=1, max_molecules=50,
                        rng=random.Random(7), gate=Gate())
    grown = [s for s in space.entries if s not in (SEED, PARTNER)]
    assert grown, space.per_source


def test_the_gate_refuses_a_child_that_loses_a_protected_group():
    """The caller's constraints hold over this source like any other."""
    from delfin.chemdarwin.space import (
        ExhaustiveStrategy,
        Gate,
        build_space,
        get_source,
    )

    gate = Gate(protected=("[N+](=O)[O-]",))
    space = build_space([SEED, PARTNER], [get_source("crossover:graph")],
                        ExhaustiveStrategy(), depth=1, max_molecules=50,
                        rng=random.Random(7), gate=gate)
    from rdkit import Chem

    nitro = Chem.MolFromSmarts("[N+](=O)[O-]")
    children = [(smiles, entry) for smiles, entry in space.entries.items()
                if smiles not in (SEED, PARTNER)]
    assert children, space.per_source
    for smiles, entry in children:
        # The gate is parent-relative by contract: a protected group cannot
        # be LOST, and the partner never carried the nitro group, so only
        # the children grown from the seed are asked to keep it.
        if entry["origin"].parents[0] != SEED:
            continue
        assert Chem.MolFromSmiles(smiles).HasSubstructMatch(nitro), smiles
    assert any(entry["origin"].parents[0] == SEED
               for _smiles, entry in children), children


def test_a_child_of_the_partner_is_gated_against_the_partner():
    """The gate asks the parent the product was grown FROM.

    One proposal answers products on both sides of the pair, so with the
    frontier molecule as the fixed reference a child grown from the other
    side was measured against a molecule it does not descend from.
    Measured on this pair (2026-12-31): with the nitro group protected, the
    nitro-for-nitrile swap of the seed is refused from the seed's own
    expansion and entered the space from the partner's.
    """
    from delfin.chemdarwin.space import (
        ExhaustiveStrategy,
        Gate,
        build_space,
        get_source,
    )

    space = build_space([SEED, PARTNER], [get_source("crossover:graph")],
                        ExhaustiveStrategy(), depth=1, max_molecules=50,
                        rng=random.Random(7),
                        gate=Gate(protected=("[N+](=O)[O-]",)))
    lost = _canonical("CN(C)c1ccc(/C=C/c2ccc(C#N)cc2)cc1")
    assert lost not in space.entries, sorted(space.entries)
    assert space.per_source["crossover:graph"]["blocked"] >= 1


def test_the_biaryl_operator_is_not_reached_under_the_crossover_family():
    """A near-miss name is refused with the list that holds the real one.

    The shipped biaryl coupling is a registered OPERATOR, reached as
    ``operator:crossover:biaryl``; the crossover FAMILY serves the graph
    recombination. Naming the operator under the family must answer with
    the available names rather than with an empty space.
    """
    import delfin.chemdarwin.operators  # noqa: F401 -- registers them
    from delfin.chemdarwin.space import get_source, source_names

    with pytest.raises(KeyError) as caught:
        get_source("crossover:biaryl")
    assert "operator:crossover:biaryl" in str(caught.value)
    assert "operator:crossover:biaryl" in source_names()


def test_the_space_verb_reaches_the_crossover_source(tmp_path):
    """Advertised and reachable: the verb builds a space with it.

    The source list is not the contract -- being constructible from the
    command line is. A source the verb advertises and then refuses is the
    defect this asserts against, and the attachment context goes in on the
    same flag as every other source's data.
    """
    import json

    from delfin.chemdarwin.cli import run_cli

    out = tmp_path / "space"
    rc = run_cli(["space", "--seed", SEED, "--seed", PARTNER,
                  "--source", "crossover:graph",
                  "--source-data", "crossover:graph=[c]",
                  "--out", str(out), "--depth", "1"])
    assert rc == 0, "the crossover source is advertised and cannot be reached"
    record = json.loads((out / "space.json").read_text(encoding="utf-8"))
    text = json.dumps(record)
    assert "crossover:graph" in text
    assert _canonical("CN(C)c1ccc(C#N)cc1") in text, text[:2000]


def test_a_breeding_run_gates_a_child_against_its_own_keeper():
    """The GA path asks the same parent the space build asks.

    ``SourceOperator`` is how a source reaches the scoring loop. With the
    frontier molecule as the fixed reference, a child grown from the
    partner was measured against a molecule it does not descend from: on
    this pair, with the nitro group protected, the three children the space
    build refused were admitted into a breeding run and would have cost
    oracle calls.
    """
    from delfin.chemdarwin.space import Gate, SourceOperator, get_source

    operator = SourceOperator(get_source("crossover:graph"),
                              Gate(protected=("[N+](=O)[O-]",)))
    outcome = operator.apply(_parents(PARTNER, SEED), random.Random(7))
    lost = _canonical("CN(C)c1ccc(/C=C/c2ccc(C#N)cc2)cc1")
    bred = {candidate.smiles for candidate in outcome.candidates}
    assert lost not in bred, sorted(bred)
    assert bred, outcome.reason


def test_a_capped_proposal_says_how_much_it_left_out():
    """A cap that truncates in silence lets a build claim completeness.

    Measured on two substituted hexyl phenols (2026-12-31): 1060 pairs of
    compatible cuts, of which the default bound grafts 200. The proposal
    carries the number it omitted, the space counts it per source, and an
    exhaustive depth-one build over it stops as "sampled" rather than
    "depth_reached".
    """
    from delfin.chemdarwin.space import (CrossoverSource, ExhaustiveStrategy,
                                         build_space)

    first, second = "CCCCCCOc1ccc(CCCCCC)cc1", "CCCCCCNc1ccc(CCCCCO)cc1"
    parents = _parents(first, second)
    bounded = CrossoverSource().propose(parents, random.Random(7))
    whole = CrossoverSource(max_pairs=10000).propose(parents, random.Random(7))
    assert bounded.omitted > 0
    assert bounded.raw + bounded.omitted == whole.raw
    assert len(whole.found) > len(bounded.found)
    space = build_space([first, second], [CrossoverSource()],
                        ExhaustiveStrategy(), depth=1, max_molecules=2000,
                        rng=random.Random(7))
    assert space.stopped == "sampled", space.stopped
    assert space.per_source["crossover:graph"]["omitted"] > 0


def test_a_proposal_within_the_bound_omits_nothing():
    """The control: the stilbene pair is under the cap, so nothing is left
    out and an exhaustive build still reports the depth it reached."""
    from delfin.chemdarwin.space import (CrossoverSource, ExhaustiveStrategy,
                                         build_space)

    outcome = CrossoverSource().propose(_parents(SEED, PARTNER),
                                        random.Random(7))
    assert outcome.omitted == 0
    space = build_space([SEED, PARTNER], [CrossoverSource()],
                        ExhaustiveStrategy(), depth=1, max_molecules=50,
                        rng=random.Random(7))
    assert space.stopped == "depth_reached", space.stopped
    assert space.per_source["crossover:graph"]["omitted"] == 0
