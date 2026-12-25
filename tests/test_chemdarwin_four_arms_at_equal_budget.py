"""The four comparison arms: equal spend, interleaving, paired seeds, attribution.

Why this file exists: the ChemDarwin claim ("the archive helped the search")
is only testable if the apparatus can say NO -- so the tests check the
rules that make it a comparison, not the size of any arm's score:

* equal spend proven FROM THE METER (spent == budget, over_budget_calls == 0)
  over four arms, the same assertion the existing bench records make;
* arms INTERLEAVED (seed-major round-robin), order recorded;
* ONE declared seed list, PAIRED per-seed differences against the matched
  ablation reported, not only means;
* a failed launch consumes budget; a cache hit costs the same logical
  evaluation in every arm while physical compute is reported separately;
* every arm builds the reporting archive, and only arm 1 SEARCHES from an
  archive -- proven by the two crossed monkeypatch tests below;
* the GB_GA port carries its MIT attribution in source, notices and REUSE.

RED ON THE BASE for the reason each test names: ``delfin.agent.chemdarwin.
arms`` does not exist there, so the whole module fails collection with
``ImportError: cannot import name 'arms'`` (verified in a
``git archive origin/main`` copy), and ``--arms`` is refused by the parser.
The control that must pass ON BOTH base and branch is the pre-existing
``tests/test_chemdarwin_bench_callable_from_the_cli.py`` (pair mode through
the entry point, unchanged), plus the pair-mode test below, which guards
the same contract on this branch.

No binary, no network, no model: the arms' domain is two RDKit descriptors,
the same kind of fake-oracle the oracle seam's conformance suite runs on.
"""

from __future__ import annotations

import io
import json
import random
from contextlib import redirect_stderr, redirect_stdout

import pytest

from delfin.agent import cli
from delfin.agent.chemdarwin import benchmark as bench

try:                                   # branch: the module exists
    from delfin.agent.chemdarwin import arms
except ImportError:            # base (origin/main): it does not
    arms = None
# On the base `arms` is None and every test that touches it fails at
# runtime with a clear marker -- a finished red verdict, not the
# collection crash (pytest exit 4) a missing module otherwise gives.


@pytest.fixture(autouse=True)
def _fail_upfront_if_arms_missing():
    """On origin/main the arms module does not exist; fail each test at
    runtime with an explicit message instead of crashing at collection."""
    if arms is None:
        pytest.fail(
            "delfin.agent.chemdarwin.arms does not exist on this tree: "
            "the four-arm benchmark is what this wave adds")



def _run(argv: list[str]) -> tuple[int, str, str]:
    """Call the real entry point; argparse's refusal comes back as its code."""
    out, err = io.StringIO(), io.StringIO()
    with redirect_stdout(out), redirect_stderr(err):
        try:
            code = cli.main(argv)
        except SystemExit as exc:          # argparse's refusal
            code = int(exc.code or 0)
    return code, out.getvalue(), err.getvalue()


@pytest.fixture(scope="module")
def campaign():
    """One small four-arm campaign reused by most tests (seeded, ~2 s)."""
    return arms.run_arms(budget=40, seeds=(1, 2))


# ---------------------------------------------------------------------------
# the control: what must NOT change
# ---------------------------------------------------------------------------

def test_pair_mode_still_runs_through_the_entry_point():
    """CONTROL (green on main and on the branch): the old default behaviour.

    Without it, every red below could be "the verb broke" instead of "the
    flag/module arrived".  Fails if --arms defaults away the pair mode or
    the body move to bench_cli.py changed its output contract.
    """
    code, stdout, _ = _run(["chemdarwin", "bench", "--json", "--budget",
                            "30", "--seed", "1"])
    assert code == 0
    report = json.loads(stdout)
    assert report["problem"] == "onemax"
    assert {r["strategy"] for r in report["records"]} == {
        "random_mutation", "ga"}


# ---------------------------------------------------------------------------
# the product path: --arms four through cli.main
# ---------------------------------------------------------------------------

def test_the_four_arm_mode_is_reachable_from_the_cli(tmp_path):
    """`--arms four` reaches run_arms through cli.main and exits 0.

    RED ON MAIN: argparse refuses the flag ("unrecognized arguments:
    --arms") and main returns 2.  This is the product caller: no test-only
    import can reach the mode otherwise.
    """
    code, stdout, err = _run(["chemdarwin", "bench", "--arms", "four",
                              "--json", "--budget", "25", "--seed", "1"])
    assert code == 0, err
    report = json.loads(stdout)
    assert report["budget"] == 25
    assert report["reference"] == arms.ARCHIVE_ABLATION
    assert {r["strategy"] for r in report["records"]} == set(arms.ARM_ORDER)
    assert report["paired_differences"], (
        "the machine-readable report lost the paired per-seed differences")


def test_the_flag_refuses_values_that_are_not_an_arm_mode():
    """The choice set is {pair, four}: an unknown mode exits 2, not 0.

    Fails if the flag became a free string the handler then ignores.
    """
    code, _, _ = _run(["chemdarwin", "bench", "--arms", "seven",
                       "--budget", "5", "--seed", "1"])
    assert code == 2


# ---------------------------------------------------------------------------
# equal spend, proven from the meter (acceptance criterion)
# ---------------------------------------------------------------------------

def test_every_arm_spends_exactly_its_budget_from_the_meter(campaign):
    """spent == declared budget AND over_budget_calls == 0, all four arms.

    The wave's acceptance is equal SPEND read from the meter -- not equal
    declared.  Fails if an arm stops early (underspend) or a strategy buys
    calls past the budget.
    """
    assert len(campaign.records) == 8, campaign.records
    for record in campaign.records:
        assert record.budget == 40, record
        assert record.over_budget_calls == 0, record
    campaign.check_equal_spend()   # must not raise


def test_check_equal_spend_refuses_a_short_changed_or_overspent_report(
        campaign):
    """The gate itself fails closed: one bad row and it raises.

    An assertion that cannot fail is not a test: the input that makes it
    fail is a single tampered row (built here on a copy -- the real report
    stays intact for the other tests).
    """
    import copy
    for tamper in ("short", "over"):
        broken = copy.deepcopy(campaign)
        if tamper == "short":
            broken.records[0].budget = campaign.budget - 1
        else:
            broken.records[0].over_budget_calls = 1
        with pytest.raises(RuntimeError, match="equal"):
            broken.check_equal_spend()
    empty = arms.ArmsReport(budget=1, seeds=(1,))
    with pytest.raises(ValueError, match="empty"):
        empty.check_equal_spend()


# ---------------------------------------------------------------------------
# interleaving and one declared seed list
# ---------------------------------------------------------------------------

def test_arms_are_interleaved_seed_major_and_the_order_is_recorded(campaign):
    """s0-arm1, s0-arm2, s0-arm3, s0-arm4, s1-arm1, ... -- recorded.

    Fails on the base's obvious alternative (arm-major: one arm finishes
    before the next starts): a shared host's availability over time must
    not become one arm's advantage, and the report must show the order
    that actually ran, not the order the runner meant.
    """
    assert campaign.run_order == [
        (arm, seed) for seed in (1, 2) for arm in arms.ARM_ORDER]
    # The records themselves follow the same order (report rows in run order).
    assert [(r.strategy, r.seed) for r in campaign.records] == \
        campaign.run_order


def test_run_arms_refuses_an_empty_seed_list():
    """One DECLARED list: an empty or missing seed list is refused, loudly.

    A sweep with no seeds would print a header and no rows and read as a
    finished comparison.
    """
    with pytest.raises(ValueError, match="seed list"):
        arms.run_arms(budget=4, seeds=())
    with pytest.raises(ValueError, match="seed list"):
        arms.run_arms(budget=4, seeds=None)


def test_every_arm_gets_every_declared_seed(campaign):
    """Paired seeds: 4 arms x the same 2 seeds, no arm with extra rows.

    Fails if one arm ran 3 seeds and another 1 -- means would then compare
    different populations.
    """
    for arm_name in arms.ARM_ORDER:
        rows = campaign.rows_for(arm_name)
        assert [r.seed for r in rows] == [1, 2], (arm_name, rows)


# ---------------------------------------------------------------------------
# paired differences (the quantity the claim is made of)
# ---------------------------------------------------------------------------

def test_paired_differences_are_per_seed_against_the_ablation(campaign):
    """delta equals the two printed rows subtracted, seed against seed.

    Computed here from report.rows_for, independently of paired_differences'
    own arithmetic: a delta of value minus the WRONG seed's reference, or a
    delta against arm 1 instead of the ablation, fails.
    """
    deltas = arms.paired_differences(campaign)
    assert len(deltas) == 3 * 2, deltas          # 3 non-reference arms x 2 seeds
    by_key = {(r.strategy, r.seed): r for r in campaign.records}
    for d in deltas:
        ref = by_key[(arms.ARCHIVE_ABLATION, d.seed)]
        assert d.arm != arms.ARCHIVE_ABLATION
        assert d.reference == ref.best_of_run
        assert d.delta == pytest.approx(
            by_key[(d.arm, d.seed)].best_of_run - ref.best_of_run)


def test_paired_differences_refuse_a_missing_pair(campaign):
    """A means can hide a missing seed; a paired list may not.

    The failing input: a report whose ablation arm lost one seed's row.
    """
    broken = [r for r in campaign.records
              if not (r.strategy == arms.ARCHIVE_ABLATION and r.seed == 2)]
    stripped = arms.ArmsReport(budget=40, seeds=(1, 2))
    stripped.records = broken
    stripped.cells = [0] * len(broken)
    with pytest.raises(RuntimeError, match="ablation row for seed 2"):
        arms.paired_differences(stripped)


def test_the_printed_report_shows_every_row_and_the_paired_block(campaign):
    """The human view prints all 8 rows, the paired block, then the means.

    Fails if paired rows vanish, if the summary drops an arm, or if a row
    goes missing -- a top-5-of-12 display is the defect named in the seam.
    """
    text = arms.format_arms_report(campaign)
    for arm_name in arms.ARM_ORDER:
        assert arm_name in text
    assert text.count("archive_driven") >= 2 + 2 + 1  # rows + paired + summary
    paired_section = text.split("paired vs ablation")[1]
    assert "summary" in paired_section            # paired BEFORE the means
    for seed in (1, 2):
        assert paired_section.split("summary")[0].count(f"  {seed} ") == 3


# ---------------------------------------------------------------------------
# the reporting archive: every arm builds one; only arm 1 searches from one
# ---------------------------------------------------------------------------

def test_every_arm_reports_niches_from_its_own_measurements(campaign):
    """Coverage is reportable for ALL FOUR arms -- the reporting-archive rule.

    If only the archive arm could report coverage, coverage would measure
    the reporting code instead of the search.  A zero for every arm means
    observe never reached the archive; a zero only for arm 3/4 means those
    arms lost their reporting half.
    """
    for arm_name in arms.ARM_ORDER:
        cells = [c for r, c in zip(campaign.records, campaign.cells)
                 if r.strategy == arm_name]
        assert all(c >= 1 for c in cells), (arm_name, cells)
        assert all(0.0 < c / arms.N_CELLS <= 1.0 for c in cells)


def test_only_the_archive_arm_reads_an_archive_to_choose_parents(campaign,
                                                                 monkeypatch):
    """The crossed proof, at arm level.

    (a) Arm 1's parent choice goes through QDArchive.sample_parent and
        nowhere else: patch it to raise and ONLY arm 1's mutate path dies
        -- the other three arms complete (their failed-proposal counts go
        up where the patch bites none of them, and they still spend).
    (b) The ablation's selection is the global objective-ranked pool:
        patch _PoolStrategy._measured_pool to raise and the ablation and
        GA arms feel it -- but arm 1 does NOT, it never ranked globally.
    """
    # (a) sample_parent raised -> archive arm proposes nothing (all turns
    #     become failed proposals), the ablation is untouched.
    monkeypatch.setattr(
        arms.QDArchive, "sample_parent",
        lambda self, rng: (_ for _ in ()).throw(
            arms.EvaluationFailed("patched: selection read the archive")))
    report_a = arms.run_arms(budget=10, seeds=(7,))
    driven = report_a.rows_for(arms.ARCHIVE_DRIVEN)[0]
    ablated = report_a.rows_for(arms.ARCHIVE_ABLATION)[0]
    assert driven.n_failed_evaluations >= 8, driven
    assert ablated.n_failed_evaluations == 0, ablated

    # (b) _measured_pool raised -> the GLOBAL-ranked arms (ablation, GA)
    #     fail their proposals; the archive arm does not call it.
    monkeypatch.undo()
    monkeypatch.setattr(
        arms._PoolStrategy, "_measured_pool",
        lambda self, cap: (_ for _ in ()).throw(
            arms.EvaluationFailed("patched: pool was read")))
    report_b = arms.run_arms(budget=10, seeds=(7,))
    assert report_b.rows_for(arms.ARCHIVE_DRIVEN)[0].n_failed_evaluations \
        == 0, "arm 1 ranked globally -- it is no longer archive-driven"
    assert report_b.rows_for(arms.ARCHIVE_ABLATION)[0] \
        .n_failed_evaluations >= 8
    # ...and every arm still spent exactly its budget through the patch.
    report_b.check_equal_spend()


# ---------------------------------------------------------------------------
# budget honesty: failed launches consume budget; cache is logical
# ---------------------------------------------------------------------------

def test_a_failed_launch_consumes_budget_and_is_counted():
    """An arm that can never propose spends its FULL budget and stops.

    Pre-fix behaviour (the defect): the loop turned EvaluationFailed into a
    free do-while spin -- infinite on a never-proposing strategy, and its
    underspend would have slipped past a declared-budget check.  Fails if
    the charge is removed from the driver's failure path.
    """
    class NeverProposes:
        name = "never"

        def mutate(self, parent, *, rng, problem):
            raise bench.EvaluationFailed("nothing valid, ever")

    problem = bench.Onemax(length=10)
    record = bench.run_arm(problem, NeverProposes(), budget=7, seed=1)
    assert record.budget == 7, record            # spent == budget
    assert record.over_budget_calls == 0, record
    assert record.n_failed_evaluations == 6, record   # 7 - the start


def test_the_validity_filter_is_one_shared_definition():
    """The domain's filter: parses and fits under max_atoms, or no number.

    Both refusal reasons answer the SAME way (EvaluationFailed, no score);
    which one it was is in the reason text.  Fails if an arm could score an
    overgrown molecule -- the filter every arm shares is this one method.
    """
    domain = arms.MoleculeDomain(max_atoms=4)
    assert domain.valid("CCO")
    assert not domain.valid("CCCCCCCCCCCCCCCC")   # 16 heavy atoms
    assert not domain.valid("not a smiles")
    domain.evaluate("CCO")                         # must not raise
    with pytest.raises(bench.EvaluationFailed, match="invalid"):
        domain.evaluate("CCCCCCCCCCCCCCCC")


def test_a_failed_evaluation_never_becomes_a_score():
    """A refused measurement consumes budget but cannot set best_of_run.

    The arms' own operators pre-filter, so the driver's evaluate-failure
    path is pinned here with the seam's contract directly: a problem that
    measures its starting candidate and REFUSES every other one.  The
    budget is fully spent (the meter charges before the problem raises),
    the refusals are counted, and best_of_run stays the one real number --
    a failure scored as 0.0 would read as "bad candidate", not "not
    measured", and would poison the top-10 mean.
    """
    inner = bench.Onemax(length=8)

    class RefusesEverythingElse:
        name = "refusing_onemax"

        def __init__(self):
            self._start = None

        def initial(self, rng):
            self._start = inner.initial(rng)
            return self._start

        def evaluate(self, candidate):
            if candidate == self._start:
                return inner.evaluate(candidate)
            raise bench.EvaluationFailed("this lab refuses this candidate")

    record = bench.run_arm(RefusesEverythingElse(),
                           bench.RandomMutationStrategy(),
                           budget=7, seed=1)
    assert record.n_failed_evaluations == 6, record     # 7 - the start
    assert record.budget == 7 and record.over_budget_calls == 0
    # best_of_run is exactly the start's real value: nothing else was ever
    # ranked. Recompute it independently:
    import random
    start = inner.initial(random.Random(1))
    assert record.best_of_run == inner.evaluate(start), record
    assert record.n_distinct == 1, record               # only the start scored


def test_a_cache_hit_costs_the_logical_evaluation_and_physical_is_reported():
    """The meter charges repeats; the domain reports its real work apart.

    Two evaluate() calls on one SMILES: 2 logical (budget counts both, the
    same charge in every arm), 1 physical (reported in the record, not
    hidden in the equal-spend number).
    """
    domain = arms.MoleculeDomain()
    first = domain.evaluate("CCO")
    second = domain.evaluate("CCO")
    assert first == second
    assert domain.physical_evaluations == 1
    strategy = arms.RandomNeighbourhoodStrategy(domain, pool=4)
    record = bench.run_arm(domain, strategy, budget=6, seed=1)
    assert record.budget == 6                    # logical: every call charged
    assert record.physical_evaluations is not None
    assert record.physical_evaluations <= 6      # physical may be smaller


# ---------------------------------------------------------------------------
# determinism
# ---------------------------------------------------------------------------

def test_a_repeated_campaign_reproduces_every_row(campaign):
    """Same budget, same seeds, same records -- a row reproduces or the
    apparatus measures its host.  Fails on a stray time/random source."""
    again = arms.run_arms(budget=40, seeds=(1, 2))
    keys = lambda rep: [(r.strategy, r.seed, r.budget, r.best_of_run,
                         r.n_distinct, r.n_failed_evaluations,
                         r.physical_evaluations) for r in rep.records]
    assert keys(again) == keys(campaign)


# ---------------------------------------------------------------------------
# the port carries its attribution (acceptance criterion)
# ---------------------------------------------------------------------------

def test_the_graph_ga_port_carries_its_mit_attribution():
    """Attribution in source, in the notices file, and in REUSE.toml.

    RED ON MAIN (module and files absent/without the section).  Fails if
    the port ships and any one of the three notices is dropped -- MIT
    requires the notice to travel with substantial parts of the software.
    """
    from pathlib import Path
    import delfin.agent.chemdarwin.arms as arms_module
    import delfin.agent.chemdarwin.benchmark  # noqa: F401

    repo = Path(cli.__file__).resolve().parents[2]
    doc = arms_module.__doc__ + arms_module.GraphGaStrategy.__doc__
    assert "jensengroup/GB_GA" in doc and "MIT" in doc
    notices = (repo / "THIRD_PARTY_NOTICES.md").read_text(encoding="utf-8")
    assert "Jensen Group" in notices
    assert "MIT License" in notices
    reuse = (repo / "REUSE.toml").read_text(encoding="utf-8")
    assert "delfin/agent/chemdarwin/arms.py" in reuse
    assert "LGPL-3.0-or-later AND MIT" in reuse


def test_the_archive_survives_the_best_and_first_arrival_rules():
    """QDArchive unit rules, each with the input that would break it.

    * a better newcomer takes the cell; an equal one does NOT evict the
      incumbent (a later identical draw must not churn the elite);
    * a different cell never displaces another cell's elite -- that is the
      whole difference from a global best-N population;
    * sample_parent on an empty archive raises (a silent fallback would
      turn a broken start into a bad-looking search).
    """
    archive = arms.QDArchive()
    assert archive.add("CCO", 0.5, cell=(0, 0))
    assert not archive.add("CCN", 0.5, cell=(0, 0))       # tie keeps incumbent
    assert archive.add("CCN", 0.6, cell=(0, 0))           # better takes it
    assert archive.add("CCCC", 0.1, cell=(1, 2))          # other cell survives
    assert archive.cells_filled() == 2
    assert archive.elites[(1, 2)][0] == "CCCC"
    import random
    parent = archive.sample_parent(random.Random(0))
    assert parent in ("CCN", "CCCC")
    with pytest.raises(RuntimeError, match="empty archive"):
        arms.QDArchive().sample_parent(random.Random(0))


# ---------------------------------------------------------------------------
# mutant killers: each line the land gate mutated must flip one assertion here
# (proof round: drop_raise @151/167, negate_condition @209/236/302,
# drop_constant_element @365 -- every survivor needs a test, not an excuse)
# ---------------------------------------------------------------------------

def test_fitness_raises_on_a_non_molecule():
    """Line 151 (drop_raise): the raise IS the validity filter's contract.

    With the raise dropped, fitness("not a smiles") falls through to
    ``mol.GetNumHeavyAtoms()`` on None and crashes with AttributeError --
    a different exception type, so the exact type and message are the
    assertion that cannot fail silently.
    """
    with pytest.raises(bench.EvaluationFailed, match="not a molecule"):
        arms.fitness("not a smiles")


def test_behaviour_raises_on_a_non_molecule():
    """Line 167 (drop_raise): behaviour refuses a non-molecule the same way.

    Dropping the raise changes behaviour(\"not a smiles\") from
    EvaluationFailed to an AttributeError inside the binning code -- the
    exact-exception assertion is what kills the mutant.
    """
    with pytest.raises(bench.EvaluationFailed, match="not a molecule"):
        arms.behaviour("not a smiles")


def test_same_initialisation_returns_the_first_seed_exactly():
    """Line 209 (negate_condition): ``same_initialisation=True`` is fixed-start.

    Negated, initial() would call rng.choice -- and Random(0).choice picks
    'c1ccccc1O' (index 1), NOT seeds[0], so the negation flips the returned
    value and the assertion catches it.  With the flag False, the draw is
    whatever rng says, so both branches are pinned to exact values.
    """
    domain = arms.MoleculeDomain(max_atoms=10, same_initialisation=True)
    first = domain.initial(random.Random(0))
    assert first == arms.DEFAULT_SEED_SMILES[0] == "CCO"

    loose = arms.MoleculeDomain(max_atoms=10, same_initialisation=False)
    assert loose.initial(random.Random(0)) == "c1ccccc1O"  # choice, not seeds[0]


def test_an_overgrown_molecule_is_invalid_and_gets_no_score():
    """Line 236 (negate_condition): over max_atoms means None -> EvaluationFailed.

    Negated, a 16-heavy-atom molecule would score inside a max_atoms=4
    domain -- so the assertion is on the exact exception for the overgrown
    input AND the exact score path for a fitting one.
    """
    domain = arms.MoleculeDomain(max_atoms=4)
    assert domain.valid("CCCCCCCCCCCCCCCC") is False   # 16 heavy atoms
    with pytest.raises(bench.EvaluationFailed, match="invalid"):
        domain.evaluate("CCCCCCCCCCCCCCCC")
    assert domain._measure("CCCCC") is None            # 5 atoms, over the line
    # swap_operator kill: the boundary is exact on BOTH sides, so flipping
    # `>` to `<=` makes the fitting molecule return None and the overgrown
    # one score -- either change breaks these pinned values.
    # The values are pinned, not their last bit: RDKit builds differ by an ULP
    # (measured here: 0.12204238969661838 against the 839 CI records), and a
    # test that fails on the build rather than on the code proves nothing. The
    # tolerance is far below the gap the swap kill depends on -- flipping the
    # comparison returns None for these inputs, not a neighbouring float.
    assert domain._measure("CCO") == pytest.approx(0.12204238969661839)
    assert domain._measure("CCCC") == pytest.approx(0.17240974306852364)
    assert domain.valid("CCO") is True                 # small is accepted
    assert domain.valid("CCCCCC") is False            # 6 atoms, rejected


def test_best_fitness_of_an_empty_archive_is_none_and_of_a_filled_one_the_max():
    """Line 302 (negate_condition): empty -> None; filled -> the exact max.

    Negated, the empty branch would return max(...) over nothing and raise
    ValueError -- killing the mutant -- and a filled archive must return its
    own exact best, not a defaulted value.
    """
    empty = arms.QDArchive()
    assert empty.best_fitness() is None                # mutant raises here
    filled = arms.QDArchive()
    filled.add("CCO", 0.42, cell=(0, 0))
    filled.add("c1ccccc1O", 0.99, cell=(1, 1))
    filled.add("CCCC", 0.07, cell=(2, 2))
    assert filled.best_fitness() == 0.99              # exact max, exact value


def test_graph_ga_element_table_is_load_bearing_in_both_families():
    """Line 365 (drop_constant_element): ELEMENTS drives _append AND _insert.

    Dropped, self.ELEMENTS would raise AttributeError inside the operator,
    so the assertion is that both SMARTS strings name a real element from
    the table -- drawn deterministically from a fixed rng.
    """
    ga = arms.GraphEdit()
    rng = random.Random(0)
    appended = ga._append(None, rng)
    inserted = ga._insert(None, rng)
    assert appended == "[*;!H0:1]>>[*:1]-Br"          # Random(0) picks Br
    assert inserted == "[*:1]~[*:2]>>[*:1]F[*:2]"     # Random(0) picks F
    for element in ("Br", "F"):                        # both from ELEMENTS
        assert element in ga.ELEMENTS
