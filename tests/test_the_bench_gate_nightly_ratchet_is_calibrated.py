"""The nightly ratchet decides from sampling, not from a raw floor.

``bench gate <run.json> --baseline ref`` (cli.py routes to
``benchmark_baseline.compare_to_baseline`` and turns ``regressed`` into
exit 1) used ``cand_rate < floor`` with ``floor = suite_rate - tolerance``
as its ONLY suite rule: against a 1/3 reference the tolerance made the
floor 0.0, so a candidate at 0/18 was ``pass`` -- the gate failed OPEN on
the very shape it exists to catch -- and against a solid reference it
fired whenever 2 of 18 samples failed (false-red 22.6% at a true 0.95).

The calibration swaps the decider to the repo's own exact test on the
pooled 2x2 (``_fisher_exact_2x2_pvalue``, alpha ``_SIG_ALPHA``) plus an
explicit drop direction. These tests drive the real decider through the
product entry type ``Baseline`` / ``TaskReference`` -- no stub, no
network, no host state.
"""

from __future__ import annotations

from delfin.agent.benchmark_baseline import (
    Baseline,
    TaskReference,
    compare_to_baseline,
)


def _reference(**tasks: tuple[int, int]) -> Baseline:
    """{task_id: (n_passed, n_samples)} -> the product's reference type."""
    return Baseline(
        model="test-model", mode="office", measured_at="2026-07-28",
        commit="deadbeef", repeats=3,
        tasks={
            tid: TaskReference(task_id=tid, n_samples=n, n_passed=p,
                               quality_mean=90.0, quality_stdev=1.0)
            for tid, (p, n) in tasks.items()
        },
    )


def _rows(**tasks: tuple[int, int]) -> list[dict]:
    """Candidate run rows in the shape ``observed()`` reads."""
    return [
        {
            "task_id": tid,
            "n_samples": n,
            "per_run_success": [True] * p + [False] * (n - p),
            "success_rate": p / n if n else 0.0,
        }
        for tid, (p, n) in tasks.items()
    ]


_SIX_SOLID = dict(t1=(3, 3), t2=(3, 3), t3=(3, 3), t4=(3, 3), t5=(3, 3),
                  t6=(3, 3))


def test_control_solid_candidate_passes():
    """CONTROL -- passes on the base and on the branch.

    Names the input that would make it fail: a candidate at the reference's
    own rate must not be red. On the branch this is also the direction
    guard's control (no drop, no fire).
    """
    ref = _reference(**_SIX_SOLID)
    result = compare_to_baseline(
        _rows(**_SIX_SOLID), ref)
    assert result["verdict"] == "pass", result["regressions"]


def test_total_collapse_through_a_1_in_3_reference_is_not_passed():
    """RED on the base for the reason this names.

    Base: ``floor = suite_rate - tolerance``; with every reference task at
    1/3 the tolerance equals the rate, the floor is 0.0, and the shipped
    ``cand_rate < floor`` can never fire -- the shipped verdict on a
    candidate at 0/18 was ``pass``. The calibrated decider must answer
    ``regressed``: 0 passes in 18 samples against 6 in 18 is not sampling.
    """
    ref = _reference(**dict(t1=(1, 3), t2=(1, 3), t3=(1, 3),
                            t4=(1, 3), t5=(1, 3), t6=(1, 3)))
    candidate = _rows(**dict(t1=(0, 3), t2=(0, 3), t3=(0, 3),
                             t4=(0, 3), t5=(0, 3), t6=(0, 3)))
    result = compare_to_baseline(candidate, ref)
    assert result["verdict"] == "regressed", result


def test_two_failed_samples_of_18_against_a_solid_reference_stay_pass():
    """RED on the base -- the false-red the shipped rule fired on.

    Base reason: the shipped floor fired ``regressed`` whenever the
    candidate rate fell below ``suite_rate - tolerance`` -- two failed
    samples of 18 (16/18 = 88.9% vs floor 94.4%) crossed it (measured
    22.6% false-red at a true 0.95, while the constant's comment promised
    "about once a year"). The exact test on the pooled 2x2 keeps this at
    ``pass``: 16/18 vs 18/18 has p ~= 0.486, far above ``_SIG_ALPHA``.
    Kills the "alpha 0.5" mutant: at alpha 0.5 this fires.
    """
    ref = _reference(**_SIX_SOLID)
    candidate = _rows(**dict(
        t1=(1, 3), t2=(3, 3), t3=(3, 3), t4=(3, 3), t5=(3, 3), t6=(3, 3)))
    result = compare_to_baseline(candidate, ref)
    assert result["verdict"] == "pass", result["regressions"]


def test_an_improvement_is_not_called_a_regression():
    """MUTANT KILL: dropping the drop-direction guard.

    A candidate BETTER than its reference (18/18 against a solid 9/18
    reference) has an extreme 2x2; without the direction the exact test
    reads "any extreme table" and calls the improvement a regression.
    Kill: the verdict here is ``pass`` -- the fire condition is
    ``cand_pass < ref_pass AND p < alpha``, never p alone.
    """
    ref = _reference(**dict(t1=(1, 3), t2=(2, 3), t3=(1, 3),
                            t4=(1, 3), t5=(2, 3), t6=(1, 3)))
    candidate = _rows(**_SIX_SOLID)
    result = compare_to_baseline(candidate, ref)
    assert result["verdict"] == "pass", result["regressions"]


def test_a_real_drop_still_fires():
    """MUTANT KILL: an alpha that never fires / rates instead of counts.

    13 of 18 passes against a solid 18/18 reference is a real drop
    (two-sided Fisher p ~= 0.045 < 0.05): the calibrated gate must answer
    ``regressed``. Kills the "alpha ~ 0" mutant (never fires) and the
    "compare the two rates" mutant (a rate-only read calls this noise).
    Green on the base too -- the base fired this shape through the raw
    floor -- so it is a mutant-kill control, not a red-on-base test.
    """
    ref = _reference(**_SIX_SOLID)
    candidate = _rows(**dict(
        t1=(1, 3), t2=(2, 3), t3=(3, 3), t4=(3, 3), t5=(2, 3), t6=(2, 3)))
    result = compare_to_baseline(candidate, ref)
    assert result["verdict"] == "regressed", result


def test_one_sample_per_task_candidate_is_judged_on_its_counts():
    """RED on the base -- the one-flipped-sample false-red.

    The base compared a 1-sample candidate against the reference's
    18-sample floor and fired off ONE flipped sample (5/6 = 83.3% < 94.4%
    floor); the calibrated rule judges each side on its own counts, where
    one flipped sample of six is noise (Fisher p > 0.05), not a
    regression. The flipped task's reference is 1/3 -- NOT solid -- so
    the per-task outright-death rule (a pinned contract this package does
    not touch) stays silent and the suite rule alone decides. Kills the
    "compare rates instead of counts" mutant: rate-vs-floor fires this,
    counts do not.
    """
    ref = _reference(**dict(t1=(1, 3), t2=(3, 3), t3=(3, 3),
                            t4=(3, 3), t5=(3, 3), t6=(3, 3)))
    candidate = _rows(**dict(
        t1=(0, 1), t2=(1, 1), t3=(1, 1), t4=(1, 1), t5=(1, 1), t6=(1, 1)))
    result = compare_to_baseline(candidate, ref)
    assert result["verdict"] == "pass", result["regressions"]
    assert "suite_p_value" in result["summary"], result["summary"]


def test_alpha_boundary_pExactly005_suite_rule_stays_silent():
    """MUTANT KILL (alpha swap): ``suite_p < _SIG_ALPHA`` at p == alpha.

    Reference pooled 1/1 vs candidate 0/17 gives a two-sided Fisher p of
    exactly 0.05 -- the ``<`` excludes equality, so the suite rule must NOT
    fire (the verdict's ``regressed`` comes from the per-task outright-death
    rule alone). The ``<=`` mutant adds a suite regression line at this
    boundary; the assertion on the regression LIST (not the verdict) flips.
    """
    ref = _reference(**dict(t1=(1, 1), t2=(0, 0), t3=(0, 0)))
    candidate = _rows(**dict(t1=(0, 17), t2=(0, 0), t3=(0, 0)))
    result = compare_to_baseline(candidate, ref)
    assert result["summary"]["suite_p_value"] == 0.05, result["summary"]
    suite_lines = [r for r in result["regressions"] if "beyond sampling" in r]
    assert suite_lines == [], suite_lines


def test_equal_counts_on_more_samples_is_a_drop():
    """A candidate with the reference's pass COUNT on eight times the samples
    has dropped: pooled reference 2/2 vs candidate 2/16 (p = 0.039 <
    _SIG_ALPHA). A direction read from raw counts (2 < 2 is False) stayed
    silent here; the rate comparison names the regression.
    """
    ref = _reference(**dict(t1=(1, 1), t2=(1, 1), t3=(0, 0)))
    candidate = _rows(**dict(t1=(1, 8), t2=(1, 8), t3=(0, 0)))
    result = compare_to_baseline(candidate, ref)
    assert result["summary"]["suite_p_value"] < 0.05, result["summary"]
    assert any("suite pass rate" in r for r in result["regressions"]), (
        result["regressions"])


def test_direction_is_by_rate_not_by_count_when_sample_sizes_differ():
    """An improvement measured on fewer samples is never a regression.

    The drop direction compares pass RATES. Compared by raw counts, a
    candidate at 3/3 (100%) against a reference at 6/60 (10%) "dropped"
    (3 < 6), and Fisher's two-sided p = 0.002 then called the improvement a
    regression.
    """
    base = _reference(t1=(2, 20), t2=(2, 20), t3=(2, 20))
    got = compare_to_baseline(_rows(t1=(1, 1), t2=(1, 1), t3=(1, 1)), base)
    assert got["summary"]["suite_p_value"] < 0.05
    assert got["verdict"] != "regressed", got["regressions"]
    assert not any("suite pass rate" in r for r in got["regressions"])
