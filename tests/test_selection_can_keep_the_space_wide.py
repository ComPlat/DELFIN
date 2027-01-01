"""Novelty, spread and the three selectors that act on them.

A run that selects on the property alone walks into one family and reports
its best member. These tests pin the two measurements that make that
visible (novelty against what the run has seen, spread within a set) and
the three selectors built on them, including the parts that are easy to get
wrong: a selector that remembers across generations, a normalisation that
has to happen inside the generation, and a diverse pick that must stay
inside a window of good candidates to be worth anything.
"""

from __future__ import annotations

import json
import random

import pytest

from delfin.chemdarwin import selectors as _selectors  # noqa: F401
from delfin.chemdarwin.molecule import canonical
from delfin.chemdarwin.novelty import (DEFAULT_NEIGHBOURS, MAX_EXACT_SPREAD,
                                       distance, maxmin_order, novelty,
                                       scaffold, spread)
from delfin.chemdarwin.registry import SELECTORS, get_selector
from delfin.chemdarwin.run import Run, RunConfig
from delfin.chemdarwin.types import Candidate

DANS = "CN(C)c1ccc(/C=C/c2ccc([N+](=O)[O-])cc2)cc1"
#: The same chromophore with another donor and another acceptor: a
#: different molecule on every axis a campaign cares about.
CYANO = "CCN(CC)c1ccc(/C=C/c2ccc(C#N)cc2)cc1"
NEAR = "CN(C)c1ccc(/C=C/c2ccc([N+](=O)[O-])cc2)cc1"
ETHANOL = "CCO"
HEXANOL = "CCCCCCO"
BENZENE = "c1ccccc1"


def _scored(pairs):
    """(smiles, score) pairs as the population a selector is handed."""
    return [(Candidate(canonical(smiles), ("seed",)), float(score))
            for smiles, score in pairs]


# -- the measurements ----------------------------------------------------

def test_nothing_seen_makes_everything_novel():
    """With an empty archive there is nothing to be like."""
    assert novelty(DANS, []) == 1.0


def test_a_molecule_is_not_its_own_neighbour():
    """Otherwise every molecule in the archive reads as distance 0.

    The run hands the selector the population it just scored, and the
    selector remembers it: if the candidate counted as its own neighbour,
    every candidate already seen would be maximally unnovel and the metric
    would rank by "who arrived last".
    """
    assert novelty(DANS, [DANS]) == 1.0
    assert novelty(DANS, [DANS, CYANO]) == pytest.approx(
        novelty(DANS, [CYANO]))


def test_a_near_relative_is_less_novel_than_a_stranger():
    """The ordering claim the selectors rest on."""
    among_relatives = novelty(DANS, [CYANO])
    among_strangers = novelty(DANS, [ETHANOL])
    assert among_relatives < among_strangers, (
        f"the chromophore pair {among_relatives} should be closer than "
        f"chromophore vs ethanol {among_strangers}")


def test_novelty_is_the_mean_over_the_k_nearest_and_nothing_else():
    """k = 1 is the distance to the nearest; k = everything is the mean.

    Measured against the pool below: the nearest neighbour sits at 0.6905
    and the four distances average 0.8998, and the metric answers exactly
    those two numbers at the two ends of k. A "k nearest" that silently
    averaged over the whole archive would agree with the second and differ
    from the first.
    """
    pool = [CYANO, ETHANOL, HEXANOL, BENZENE]
    distances = sorted(distance(DANS, other) for other in pool)
    assert novelty(DANS, pool, k=1) == pytest.approx(distances[0])
    assert novelty(DANS, pool, k=len(pool)) == pytest.approx(
        sum(distances) / len(distances))
    assert novelty(DANS, pool, k=1) < novelty(DANS, pool, k=len(pool))


def test_a_neighbour_count_under_one_is_refused():
    """Zero neighbours is not a mean over nothing, it is a bug."""
    with pytest.raises(ValueError):
        novelty(DANS, [CYANO], k=0)


def test_distance_to_itself_is_zero_and_to_a_non_molecule_is_one():
    """A string that is not a molecule is as far away as anything can be.

    Which keeps it OUT of a diverse pick. Reporting 0 would have made every
    unparseable product the most crowded thing in the run and quietly
    excluded it from the report instead of from the pick.
    """
    assert distance(DANS, DANS) == 0.0
    assert distance(DANS, "not a molecule") == 1.0


def test_the_murcko_scaffold_is_blind_to_the_substitution_that_matters():
    """Two different chromophores reduce to one core.

    This is the measured limit the docs state: the Bemis-Murcko scaffold of
    a donor-bridge-acceptor dye is the bare stilbene, so a scaffold count
    cannot see the donor and acceptor exchange that moves the
    hyperpolarisability. The distance is the fine measure; the scaffold
    count is the coarse one, and a reader has to know which is which.
    """
    assert scaffold(DANS) == scaffold(CYANO) != ""
    assert distance(DANS, CYANO) > 0.0, (
        "the fingerprint must still tell them apart")


def test_an_acyclic_molecule_has_no_scaffold():
    """And says so with the empty string, which is a kind of its own."""
    assert scaffold(ETHANOL) == ""
    assert scaffold("not a molecule") == ""


def test_a_set_of_one_has_no_spread_rather_than_zero_spread():
    """None, not 0.0: one molecule has no pair to measure."""
    one = spread([DANS])
    assert one["molecules"] == 1 and one["pairs"] == 0
    assert one["mean_distance"] is None and one["min_distance"] is None


def test_spread_counts_pairs_scaffolds_and_leaves_out_what_is_not_a_molecule():
    """Five molecules, ten pairs; a sixth string that is not one is left out."""
    five = spread([DANS, CYANO, ETHANOL, HEXANOL, BENZENE, "xx"])
    assert five["molecules"] == 5
    assert five["pairs"] == 10
    assert 0.0 <= five["min_distance"] <= five["mean_distance"] <= 1.0
    # DANS and CYANO share a Murcko core, ethanol and hexanol have none,
    # benzene has its own: three distinct values, the empty one included.
    assert five["scaffolds"] == 3


def test_a_large_set_is_sampled_rather_than_walked_to_the_last_pair():
    """The pair count grows as the square; the report is bounded.

    Above MAX_EXACT_SPREAD the mean is taken over a deterministic sample of
    the pairs instead of all of them -- a 2000-molecule space would
    otherwise spend two million similarity calls on a line of a record.
    """
    many = [canonical("C" * n + "O") for n in range(1, MAX_EXACT_SPREAD + 51)]
    wide = spread(many)
    everything = len(many) * (len(many) - 1) // 2
    assert wide["molecules"] == len(many)
    assert 0 < wide["pairs"] < everything
    assert 0.0 <= wide["mean_distance"] <= 1.0


def test_the_diverse_pick_is_reproducible_and_starts_where_it_is_told():
    """Same seed, same answer; *first* names the molecule it grows from."""
    pool = [DANS, CYANO, ETHANOL, HEXANOL, BENZENE]
    first = maxmin_order(pool, 3, first=1, seed=7)
    assert first[0] == 1
    assert first == maxmin_order(pool, 3, first=1, seed=7)
    assert len(set(first)) == 3


def test_the_diverse_pick_skips_what_does_not_parse_and_clamps_the_count():
    """Indices returned always name molecules, however many were asked for."""
    pool = [DANS, "not a molecule", ETHANOL]
    picked = maxmin_order(pool, 10, seed=1)
    assert 1 not in picked
    assert len(picked) == 2
    assert maxmin_order(pool, 0, seed=1) == []
    assert maxmin_order(["xx"], 2, seed=1) == []


# -- the selectors -------------------------------------------------------

def test_the_three_selectors_are_registered_beside_the_tournament():
    """A run can name them, and the registry is what the error lists."""
    assert {"tournament", "novelty", "quality+novelty",
            "maxmin"} <= set(SELECTORS)
    for name in ("novelty", "quality+novelty", "maxmin"):
        assert get_selector(name).name == name


def test_the_novelty_selector_ignores_the_property():
    """It is the control arm: the score decides ties and nothing else.

    The stranger in the population is picked first although it scores
    worst, which is the whole point of the arm -- a run that ignores its
    objective says how much of the search the objective was doing.
    """
    population = _scored([(DANS, 10.0), (CYANO, 9.0), (ETHANOL, 0.0)])
    selector = get_selector("novelty")
    picks = selector.select(population, 1, random.Random(1))
    assert [c.smiles for c in picks] == [canonical(ETHANOL)]
    assert selector.last_decision[0]["score"] == 0.0


def test_the_novelty_selector_remembers_what_it_has_been_shown():
    """The archive is the selector's, and it grows generation by generation.

    A molecule proposed again after its relatives have been scored is less
    novel than it was the first time. Without the memory the metric would
    only ever compare the current population with itself, which is not
    novelty search, it is within-generation diversity.
    """
    selector = get_selector("novelty")
    selector.select(_scored([(ETHANOL, 1.0)]), 1, random.Random(1))
    first = selector.last_decision[0]["novelty"]
    selector.select(_scored([(HEXANOL, 1.0), ("CCCO", 1.0)]), 1,
                    random.Random(1))
    selector.select(_scored([(ETHANOL, 1.0)]), 1, random.Random(1))
    again = selector.last_decision[0]["novelty"]
    assert canonical(HEXANOL) in selector.seen
    assert again < first, (
        f"ethanol stayed as novel ({again}) after its relatives arrived "
        f"({first}): the archive is not being kept")


def test_the_weight_runs_from_pure_quality_to_pure_novelty():
    """w = 0 is truncation selection; w = 1 is the novelty selector."""
    population = _scored([(DANS, 10.0), (CYANO, 9.0), (ETHANOL, 0.0)])
    by_quality = SELECTORS["quality+novelty"](weight=0.0).select(
        population, 1, random.Random(1))
    by_novelty = SELECTORS["quality+novelty"](weight=1.0).select(
        population, 1, random.Random(1))
    assert [c.smiles for c in by_quality] == [canonical(DANS)]
    assert [c.smiles for c in by_novelty] == [canonical(ETHANOL)]


def test_both_axes_are_normalised_inside_the_generation():
    """Quality in its own units drowns the distance; novelty in its own
    range is drowned BY the score.

    beta_HRS reports in 1e-30 esu and a distance lives on 0..1, so a
    weighted sum of the raw numbers is the raw number. The other direction
    is quieter and was the defect an external review found: novelty
    already lives on 0..1, but its spread inside one generation is narrow
    -- 0.72 to 1.0 on the population below -- so leaving it raw shrank the
    weight it was handed. With both axes scaled, a weight of 0.7 answers
    the novel molecule; with only quality scaled it answered the best
    scorer, at that weight and at every weight short of one.
    """
    population = _scored([(ETHANOL, 2.0), ("CCCO", 1.0), (BENZENE, 0.0)])
    picks = SELECTORS["quality+novelty"](weight=0.7).select(
        population, 1, random.Random(1))
    assert [c.smiles for c in picks] == [canonical(BENZENE)]
    # And the other end: with the property in charge the best scorer wins,
    # which is what makes 0.7 a weight and not a switch.
    by_quality = SELECTORS["quality+novelty"](weight=0.1).select(
        population, 1, random.Random(1))
    assert [c.smiles for c in by_quality] == [canonical(ETHANOL)]


def test_a_span_no_number_can_hold_falls_back_to_the_rank():
    """Three finite scores whose difference is not finite.

    (-1e308, 0, 1e308) all pass an oracle's finite check; their span does
    not. The subtraction overflowed, the division answered NaN, and a NaN
    in the sort key made the ORDER of the population decide the winner --
    the same three candidates, reversed, gave a different answer.
    """
    from delfin.chemdarwin.selectors import _normalised

    assert _normalised([-1e308, 0.0, 1e308]) == [0.0, 0.5, 1.0]
    population = _scored([("C", -1e308), ("CC", 0.0), ("CCC", 1e308)])
    forward = SELECTORS["quality+novelty"](weight=0.0).select(
        population, 3, random.Random(1))
    backward = SELECTORS["quality+novelty"](weight=0.0).select(
        list(reversed(population)), 3, random.Random(1))
    assert [c.smiles for c in forward] == [c.smiles for c in backward]
    assert forward[0].smiles == canonical("CCC"), (
        "pure quality selection must still put the best score first")


def test_a_weight_of_one_is_the_novelty_selector():
    """Including how it breaks a tie -- which two candidates always have.

    With two molecules their novelties are each the distance to the other,
    so they tie by construction. The two selectors broke that tie
    differently (one by score, one by the molecule) and disagreed on every
    two-molecule population while claiming to be the same rule at w = 1.
    """
    population = _scored([(ETHANOL, 10.0), ("CCN", 0.0)])
    pure = get_selector("novelty").select(population, 1, random.Random(1))
    weighted = SELECTORS["quality+novelty"](weight=1.0).select(
        population, 1, random.Random(1))
    assert [c.smiles for c in pure] == [c.smiles for c in weighted]


def test_the_control_arm_reads_no_score_at_all():
    """Swap the scores and the novelty selector answers the same molecule.

    It used to break novelty ties by score, which made the arm that exists
    to ignore the objective answer differently under two objectives. The
    measured agreement of its two columns in the docs is a consequence of
    this, not the evidence for it.
    """
    selector = get_selector("novelty")
    one = selector.select(_scored([(ETHANOL, 10.0), ("CCN", 0.0)]), 1,
                          random.Random(1))
    other = get_selector("novelty").select(
        _scored([(ETHANOL, 0.0), ("CCN", 10.0)]), 1, random.Random(1))
    assert [c.smiles for c in one] == [c.smiles for c in other]


def test_a_shared_selector_instance_does_not_carry_a_run_into_the_next():
    """A registry entry may be an instance; the run clears its account.

    Measured before the fix: a second run whose budget was spent before it
    selected anything published the FIRST run's parents as its own -- a
    record naming benzene as a selected parent whose only oracle call was
    ethanol.
    """
    from delfin.chemdarwin.selectors import NoveltySelector

    shared = NoveltySelector()
    shared.name = "shared:novelty"
    SELECTORS["shared:novelty"] = shared
    try:
        first = Run(RunConfig(seed=1, budget=6, oracle="qed",
                              seeds=[BENZENE],
                              selector="shared:novelty")).execute()
        assert first["diversity"]["parents"]
        second = Run(RunConfig(seed=1, budget=1, oracle="qed",
                               seeds=[ETHANOL],
                               selector="shared:novelty")).execute()
        assert "parents" not in second["diversity"], (
            "the second run published the first run's parents")
        assert canonical(BENZENE) not in shared.seen, (
            f"the first run's archive crossed into the second: "
            f"{shared.seen}")
    finally:
        SELECTORS.pop("shared:novelty", None)


@pytest.mark.parametrize("options", [{"weight": -0.1}, {"weight": 1.5},
                                     {"neighbours": 0}])
def test_an_impossible_selector_setting_is_refused_at_construction(options):
    """Before the run, not in the middle of a generation."""
    with pytest.raises(ValueError):
        SELECTORS["quality+novelty"](**options)


def test_the_diverse_selector_starts_from_the_best_and_stays_in_the_window():
    """Quality enters once, as the starting point; spread does the rest.

    And the window is what makes it useful: over the whole archive the pick
    is the most unusual molecules a GA produced on the way, which measured
    as more than four minutes against a hundred seconds for every other
    selector on the same 60-call run, because parents nothing could breed
    from sent the loop through its retries.
    """
    population = _scored([(DANS, 10.0), (CYANO, 9.0), (HEXANOL, 8.0),
                          (BENZENE, 7.0), (ETHANOL, 6.0), ("CCCN", 5.0),
                          ("c1ccncc1", 4.0), ("CC(=O)O", 3.0),
                          ("CCCCCC", 2.0), ("OCCO", 1.0)])
    selector = SELECTORS["maxmin"](window=1)
    picks = selector.select(population, 2, random.Random(5))
    assert picks[0].smiles == canonical(DANS), "the best is the first pick"
    inside = {row["smiles"] for row in selector.last_decision}
    assert selector.last_decision[0]["window"] == 8
    assert canonical("OCCO") not in inside, (
        "a window of the best eight must not reach the tenth candidate")


def test_a_window_under_one_parent_is_refused():
    """A window of zero is a selector that cannot pick anything."""
    with pytest.raises(ValueError):
        SELECTORS["maxmin"](window=0)


def test_a_population_nothing_parses_in_gets_an_empty_parent_set():
    """Saying "no parents" beats handing back a pick that is not diverse."""
    population = [(Candidate("not a molecule", ("seed",)), 1.0)]
    selector = get_selector("maxmin")
    assert selector.select(population, 2, random.Random(1)) == []
    assert selector.last_decision == []


@pytest.mark.parametrize("name", ["tournament", "novelty",
                                  "quality+novelty", "maxmin"])
def test_every_selector_answers_within_what_it_was_given(name):
    """At most n parents, all of them from the population, none invented."""
    population = _scored([(DANS, 3.0), (CYANO, 2.0), (ETHANOL, 1.0)])
    known = {candidate.smiles for candidate, _score in population}
    selector = get_selector(name)
    picks = selector.select(population, 2, random.Random(3))
    assert len(picks) <= 2
    assert {candidate.smiles for candidate in picks} <= known
    assert selector.select([], 2, random.Random(3)) == []
    assert selector.select(population, 0, random.Random(3)) == []


# -- the run and its record ----------------------------------------------

def test_an_unknown_selector_is_refused_before_a_single_measurement():
    """Named in the error, with the registered ones beside it."""
    with pytest.raises(ValueError) as exc:
        RunConfig(seed=1, budget=50, oracle="qed", seeds=[DANS],
                  selector="greedy")
    assert "greedy" in str(exc.value) and "maxmin" in str(exc.value)


def test_the_run_builds_the_selector_it_was_told_to_with_its_options():
    """And a selector that knows nothing of a weight is not broken by one."""
    config = RunConfig(seed=1, budget=4, oracle="qed", seeds=[DANS],
                       selector="quality+novelty", novelty_weight=0.7,
                       novelty_neighbours=3)
    run = Run(config)
    assert run.selector.name == "quality+novelty"
    assert run.selector.weight == pytest.approx(0.7)
    assert run.selector.neighbours == 3
    plain = Run(RunConfig(seed=1, budget=4, oracle="qed", seeds=[DANS],
                          novelty_weight=0.7))
    assert plain.selector.name == "tournament"


def test_the_record_says_how_wide_the_run_stayed():
    """The spread of everything scored, and of the best population_size.

    The two differ, and the best score says neither: a run can score sixty
    molecules across many cores and keep all eight of its best on one.
    """
    record = Run(RunConfig(seed=1, budget=12, oracle="qed", seeds=[DANS],
                           population=4,
                           selector="quality+novelty")).execute()
    wide = record["diversity"]
    assert wide["scored"]["molecules"] == len(
        {call["smiles"] for call in record["oracle_calls"]})
    assert wide["top"]["molecules"] <= 4
    assert wide["parents"], "the selector kept no account of its decision"
    assert {"smiles", "score", "novelty", "key"} == set(wide["parents"][0])


def test_the_tournament_run_keeps_no_parent_account():
    """It reports its draws in the generations, and the key stays out.

    Silence is better than an empty list here: a reader who finds
    "parents": [] would read it as "the selector picked nobody".
    """
    record = Run(RunConfig(seed=1, budget=8, oracle="qed",
                           seeds=[DANS])).execute()
    assert "parents" not in record["diversity"]
    assert record["selector"] == "tournament"


@pytest.mark.parametrize("name", ["novelty", "quality+novelty", "maxmin"])
def test_a_run_reproduces_itself_under_every_selector(name):
    """Same seed, same record: the new selectors take no hidden draw."""
    def once():
        return Run(RunConfig(seed=5, budget=10, oracle="qed", seeds=[DANS],
                             population=4, selector=name)).execute()

    first, second = once(), once()
    assert json.dumps(first, sort_keys=True) == json.dumps(second,
                                                           sort_keys=True)


def test_two_runs_do_not_share_one_novelty_archive():
    """The selector is built per run, so run two starts with nothing seen.

    A selector kept between runs would report run one's molecules in run
    two's record and rank run two's first generation against a history it
    never had.
    """
    config = dict(seed=5, budget=8, oracle="qed", seeds=[DANS],
                  population=4, selector="novelty")
    first = Run(RunConfig(**config))
    first.execute()
    second = Run(RunConfig(**config))
    assert second.selector.seen == []
    assert first.selector is not second.selector


def test_the_command_line_reaches_the_selector(tmp_path):
    """--selector and --novelty-weight arrive in the run and in the record."""
    from delfin.chemdarwin.cli import run_cli

    out = tmp_path / "run"
    code = run_cli(["run", "--oracle", "qed", "--budget", "8",
                    "--seed", "1", "--out", str(out),
                    "--selector", "quality+novelty",
                    "--novelty-weight", "0.6",
                    "--novelty-neighbours", "2"])
    assert code == 0
    record = json.loads((out / "run.json").read_text(encoding="utf-8"))
    assert record["selector"] == "quality+novelty"
    assert record["diversity"]["parents"][0]["key"] is not None


def test_the_default_neighbour_count_is_the_one_the_docs_name():
    """Five, and the selectors take it from the one place it is defined."""
    assert DEFAULT_NEIGHBOURS == 5
    assert get_selector("novelty").neighbours == DEFAULT_NEIGHBOURS


def test_a_molecule_under_another_spelling_is_still_itself():
    """Self-exclusion is by identity, not by the string.

    The run hands this function canonical SMILES, but it is public: with
    "OCC" in the archive, ethanol counted as a zero-distance neighbour of
    itself and answered novelty 0.0 where an archive holding only itself
    must answer 1.0.
    """
    assert novelty("CCO", ["OCC"]) == 1.0
    assert novelty("CCO", ["CCO"]) == 1.0
    # And a real neighbour still counts.
    assert 0.0 < novelty("CCO", ["CCN"]) < 1.0


def test_the_diverse_pick_is_determined_by_the_molecules_not_by_the_seed():
    """RDKit's seed decides the first pick, and the caller names that.

    The docstring claimed two runs differing only in their seed would pick
    differently. They do not, even on a pool where distances tie: five
    seeds answered the same four molecules in the same order. The run still
    differs by seed -- breeding draws from the same RNG -- but not here,
    and a claim that cannot be reproduced does not belong in a docstring.
    """
    pool = [ETHANOL, "CCN", BENZENE, "C", "N", "O"]
    answers = {seed: maxmin_order(pool, 4, first=0, seed=seed)
               for seed in range(5)}
    assert len(set(map(tuple, answers.values()))) == 1, answers
