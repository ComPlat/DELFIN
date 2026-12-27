"""Archive vs GA vs random-mutation walk: same seeds, same rules, same
oracle, same budget ceiling -- occupancy, per-cell best, top-10 mean.

RED ON THE BASE FOR THE REASON IT NAMES: the base cannot build an archive
run at all (ModuleNotFoundError on ``delfin.chemdarwin.archive`` at
collection), so every comparison below fails there. The control passes on
both trees.

What "equal budget" means here, stated because it matters: the SAME
ceiling on real oracle calls (``BudgetedOracle(_, budget)`` for all three
arms). How much of a ceiling an arm SPENDS is part of what is measured:
the shipped GA stops once its operators breed nothing new (the base's
``no_valid_offspring`` stop), and the walk stops the same way, while the
archive's parent draw keeps old regions parenting and usually spends more
of the same ceiling. If the archive's extra coverage came from more calls,
it would be a different experiment -- so ``budget_used`` is reported with
the occupancy in every row, and the comparison also fixes the calls
exactly (budget = the GA's own spend) in the last test.

The walk is the published baseline shape: keep ONE current candidate,
apply one random operator to it, re-draw up to a small cap when the
operator refuses or the product is known, score the first new product,
adopt it if it measures. Same seeds, same two shipped operators, same
oracle, same cache.

WHAT THE MEASUREMENT SAID (recorded in scratch/PR.md before this file was
committed): at budget 48 the archive illuminates 7 of 32 cells where the
GA reaches 5, 3, 3 for seeds 1, 2, 3 and the walk 3, 3, 3. On top-10 mean
the archive wins at seeds 2 and 3 and LOSES at seed 1 -- the GA's smaller
map concentrates on better molecules. That trade-off is reported, not
hidden: this file asserts the coverage win (the operational meaning of
"explore what could evolve") and the top-10 parity bound, and PR.md names
the seed where quality favours the GA.
"""

from __future__ import annotations

import random

import pytest

from delfin.chemdarwin.oracles import BudgetedOracle
from delfin.chemdarwin.registry import get_operator, get_oracle
from delfin.chemdarwin.run import Run, RunConfig
from delfin.chemdarwin.types import BudgetExhausted, Candidate, OracleFailure

SEEDS = ["CCO", "c1ccccc1", "CC(=O)O", "CCCO"]
BINS = 32
SEED_TRIO = (1, 2, 3)


def test_control_the_two_shipped_oracles_score_the_seeds():
    """Touches no archive name; passes on the base and the branch."""
    oracle = BudgetedOracle(get_oracle("qed"), budget=4)
    for smiles in SEEDS:
        assert isinstance(oracle.score(Candidate(smiles)), float)


def _project(scored: dict[str, float]) -> tuple[int, float]:
    """Project a {smiles: score} set onto the same grid: (occupancy, top10
    mean of the per-cell best). The per-cell-best step REUSES NicheMap --
    the same rules the archive mode itself uses, so all three arms are
    measured by one yardstick. The archive import lives inside this
    helper: on the base (no ``delfin.chemdarwin.archive``) the tests that
    call it FAIL with ModuleNotFoundError in a finished run, instead of
    the whole file failing to collect (pytest exit 4, no verdict)."""
    from delfin.chemdarwin.archive import NicheMap, descriptor_axes
    m = NicheMap(("heavy_atoms",), BINS)
    m.set_bin_widths(NicheMap.default_widths(m.axes))
    for smiles, score in scored.items():
        coords = descriptor_axes(smiles, m.axes)
        if coords is not None and m.cell_of(coords) >= 0:
            m.add(Candidate(smiles), coords, score)
    top = m.top_scores(10)
    return m.occupancy()[0], (sum(top) / len(top) if top else 0.0)


def _measured(record: dict) -> dict[str, float]:
    """Every molecule this arm has a NUMBER for, from its own oracle-call
    log (cache hits included by identity, failures have no value). The
    generation 'scored' lists hold only CHILDREN -- the seeds were measured
    too -- so projecting them and not the seeds would grade the GA arm on
    less chemistry than the archive arm's own map holds."""
    return {c["smiles"]: c["value"] for c in record["oracle_calls"]
            if c.get("value") is not None}


def _ga_arm(seed: int, budget: int) -> tuple[dict, int]:
    record = Run(RunConfig(seed=seed, budget=budget, oracle="qed",
                           seeds=SEEDS)).execute()
    return _measured(record), record["budget_used"]


def _archive_arm(seed: int, budget: int) -> tuple[dict, int]:
    record = Run(RunConfig(seed=seed, budget=budget, oracle="qed",
                           seeds=SEEDS, mode="archive",
                           archive_bins=BINS)).execute()
    # The archive's own map is its answer; re-projecting it through _project
    # applies the same rules to the same measured set. BINS does NOT span
    # every reachable molecule: measured at budget 48, the crossover builds
    # molecules of up to 42, 36 and 48 heavy atoms and 8, 2 and 9
    # measurements fall outside the 32-atom grid at seeds 1, 2 and 3. Both
    # arms are projected by the same rule, so the comparison is fair; what
    # it compares is coverage OF THIS GRID, not of all reachable chemistry.
    return _measured(record), record["budget_used"]


def _climb_arm(seed: int, budget: int, redraw_cap: int = 8
               ) -> tuple[dict, int]:
    """Best-so-far hill climb over the SAME operator set and oracle.

    Every iteration mutates the highest-scoring molecule measured so far,
    which is a greedy climb, not a walk: a measured child that scores lower
    than the incumbent never becomes a parent. It was called a walk, so the
    comparison named a baseline it did not run; the walk is _walk_arm below
    and both are compared against.
    """
    rng = random.Random(seed)
    oracle = BudgetedOracle(get_oracle("qed"), budget)
    scored: dict[str, float] = {}
    known: set[str] = set()
    for smiles in SEEDS:
        try:
            scored[smiles] = oracle.score(Candidate(smiles))
            known.add(smiles)
        except OracleFailure:
            continue
    names = sorted(["crossover:biaryl", "mutation:oh_to_nh2"])
    while not oracle.exhausted and scored:
        current = max(scored, key=scored.get)
        adopted = False
        for _ in range(redraw_cap):
            name = names[rng.randrange(len(names))]
            operator = get_operator(name)
            if operator.arity == 1:
                parents = [Candidate(current)]
            else:
                other = sorted(known)[rng.randrange(len(known))]
                parents = [Candidate(current), Candidate(other)]
            outcome = operator.apply(parents, rng)
            if not outcome.candidates:
                continue
            pick = outcome.candidates[rng.randrange(len(outcome.candidates))]
            if pick.smiles in known:
                continue
            known.add(pick.smiles)
            try:
                scored[pick.smiles] = oracle.score(pick)
            except OracleFailure:
                continue
            except BudgetExhausted:
                break
            adopted = True
            break
        if not adopted:
            break
    return scored, oracle.used


def _walk_arm(seed: int, budget: int, redraw_cap: int = 8
              ) -> tuple[dict, int]:
    """Random-mutation walk: it adopts EVERY measured child as the parent.

    The baseline the package's text names -- a walk that takes whatever it
    measures, uphill or not -- told apart from the greedy climb above.
    Measured at budget 48, with the dead-end redraw below: it measures 6,
    6 and 7 molecules at seeds 1, 2 and 3 and covers 3, 3 and 4 cells;
    the climb stops after 5 calls on 3 cells. Before the redraw it
    measured the four seeds and nothing else at every seed.
    """
    rng = random.Random(seed)
    oracle = BudgetedOracle(get_oracle("qed"), budget)
    scored: dict[str, float] = {}
    known: set[str] = set()
    for smiles in SEEDS:
        try:
            scored[smiles] = oracle.score(Candidate(smiles))
            known.add(smiles)
        except OracleFailure:
            continue
    names = sorted(["crossover:biaryl", "mutation:oh_to_nh2"])
    # Where the walk starts, and what it does at a dead end. Taking the
    # alphabetically first seed started it at CC(=O)O -- acetic acid
    # matches neither shipped rule (no sp3 C-OH, no aromatic CH), so every
    # proposal failed at every RNG seed and the "walk" measured its four
    # seeds and stopped. A walk that cannot step from where it stands
    # re-draws its position among the molecules it has measured. A parent
    # that fails redraw_cap draws is RETIRED, and the walk stops when every
    # measured molecule has been retired. That is the rule, not a claim
    # that no step exists: a retired parent could still be drawn into a
    # successful crossover later, and clearing the retirements on every
    # adoption instead was measured to walk into ever-larger biaryl chains
    # and spend minutes per call, which no baseline here is worth.
    current = rng.choice(sorted(scored)) if scored else None
    stuck: set[str] = set()
    while not oracle.exhausted and current is not None:
        adopted = False
        for _ in range(redraw_cap):
            name = names[rng.randrange(len(names))]
            operator = get_operator(name)
            if operator.arity == 1:
                parents = [Candidate(current)]
            else:
                other = sorted(known)[rng.randrange(len(known))]
                parents = [Candidate(current), Candidate(other)]
            outcome = operator.apply(parents, rng)
            if not outcome.candidates:
                continue
            pick = outcome.candidates[rng.randrange(len(outcome.candidates))]
            if pick.smiles in known:
                continue
            known.add(pick.smiles)
            try:
                scored[pick.smiles] = oracle.score(pick)
            except OracleFailure:
                continue
            except BudgetExhausted:
                break
            # The walk's rule: the child it just measured is the next
            # parent, whatever it scored.
            current = pick.smiles
            adopted = True
            break
        if not adopted:
            stuck.add(current)
            elsewhere = [s for s in sorted(scored) if s not in stuck]
            if not elsewhere:
                break
            current = rng.choice(elsewhere)
    return scored, oracle.used


@pytest.mark.parametrize("seed", SEED_TRIO)
def test_the_archive_illuminates_more_cells_at_the_same_ceiling(seed):
    budget = 48
    ga_scored, ga_used = _ga_arm(seed, budget)
    ar_scored, ar_used = _archive_arm(seed, budget)
    wk_scored, wk_used = _walk_arm(seed, budget)
    cl_scored, cl_used = _climb_arm(seed, budget)
    ga_occ, ga_top = _project(ga_scored)
    ar_occ, ar_top = _project(ar_scored)
    wk_occ, wk_top = _project(wk_scored)
    cl_occ, _cl_top = _project(cl_scored)
    assert (ar_used <= budget and ga_used <= budget
            and wk_used <= budget and cl_used <= budget)
    # Coverage: the operational meaning of the package. Measured at budget
    # 48: the archive reaches 7 cells on 22-36 calls, the GA 5 (seed 1) or
    # 3, the walk 3, 3 and 4 cells on 6-7 calls, and the climb 3 cells on
    # 5. The baselines' spend is part of the result and is asserted below,
    # not hidden.
    assert ar_occ > ga_occ, (
        f"seed {seed}: archive {ar_occ} cells, GA {ga_occ} -- not a win; "
        f"spends {ar_used} vs {ga_used} calls")
    assert ar_occ >= wk_occ, (
        f"seed {seed}: archive {ar_occ} < walk {wk_occ} "
        f"({ar_used} vs {wk_used} calls)")
    assert ar_occ >= cl_occ, (
        f"seed {seed}: archive {ar_occ} < best-so-far climb {cl_occ} "
        f"({ar_used} vs {cl_used} calls)")
    # Both baselines stop long before the ceiling: stating it here keeps
    # "at the same ceiling" from reading as "at the same spend".
    assert wk_used < budget and cl_used < budget, (
        f"seed {seed}: a baseline spent its whole ceiling "
        f"(walk {wk_used}, climb {cl_used} of {budget}) -- the comparison "
        f"then needs its equal-call sibling, not this one")
    # Quality parity: the archive must not buy coverage by filling cells
    # with junk. Measured top-10 means agree to <= 0.025 everywhere.
    assert ar_top >= ga_top - 0.025, (
        f"seed {seed}: archive top-10 mean {ar_top:.4f} trails the GA's "
        f"{ga_top:.4f} beyond the measured tolerance")


def test_the_coverage_win_survives_an_exactly_equal_call_count():
    """Same seed, EXACTLY the same number of real calls, not just the same
    ceiling: the archive must never cover LESS than the GA did with that
    many calls. Measured on the finished tree, at the GA's own spend the
    archive TIES at all three seeds (5, 3, 3 cells) -- it never trails.
    The coverage win is therefore not a budget artefact in either
    direction: with the calls fixed the archive is never worse, and under
    a shared ceiling it keeps illuminating (35 calls spent) where the GA's
    own stuck rule stops it (9 calls). That difference in STOPPING is part
    of the mode, and it is reported as what it is."""
    leads = ties = 0
    for seed in SEED_TRIO:
        ga_scored, ga_used = _ga_arm(seed, 48)
        ar_scored, ar_used = _archive_arm(seed, ga_used)
        ga_occ, _ = _project(ga_scored)
        ar_occ, _ = _project(ar_scored)
        assert ar_used == ga_used, (
            f"seed {seed}: the archive spent {ar_used} calls against a "
            f"ceiling of {ga_used}: not the same experiment")
        assert ar_occ >= ga_occ, (
            f"seed {seed}: at exactly {ga_used} calls the archive covers "
            f"{ar_occ} < GA's {ga_occ}")
        leads += ar_occ > ga_occ
        ties += ar_occ == ga_occ
    # The measured outcome, pinned: at exactly the GA's own spend the
    # archive TIES at all three seeds and leads at none. Counting the two
    # outcomes and asserting they add up to three could not fail -- each
    # seed increments exactly one of them after the assertion above, so
    # the sum was a tautology dressed as a completeness check. These two
    # numbers fail if the archive starts leading (the claim would then be
    # stronger than the text says) or if a seed stops tying.
    assert (leads, ties) == (0, 3), (
        f"measured: 0 leads and 3 ties at the GA's own spend; this run "
        f"reports {leads} leads and {ties} ties")


def test_per_cell_best_values_are_reported_for_the_archive_run():
    record = Run(RunConfig(seed=2, budget=48, oracle="qed", seeds=SEEDS,
                           mode="archive", archive_bins=BINS)).execute()
    cells = record["archive"]["cells"]
    assert cells
    for cell in cells:
        # The acceptance criterion's "best value per cell": an elite score
        # that is the best of everything that fell in that cell.
        assert isinstance(cell["elite_score"], float)
        assert all(r["score"] <= cell["elite_score"] for r in cell["runners"])
    assert record["occupancy"] == f"{len(cells)} / {BINS}"
