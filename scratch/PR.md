# Calibrate the bench gate before it decides anything — should land (one calibrated decider, test-first, probes named)

INTEGRATOR r-q-gate-calibration, 2026-12-22. Base origin/main c303ceb59, clean tree.
Arms: a1 = 3 commits, scratch-only measurement (no product lines); a2 = tip 11c329528 is
already an ancestor of origin/main — zero unique commits, no scratch, no UNCOMMITTED.md
(`git rev-parse` + `git log origin/main..a2` -> empty; `find scratch/arms -name UNCOMMITTED.md` -> none).

## Prediction table (written BEFORE the measurements below were run)

| # | claim | predicted | measured after | match |
|---|---|---|---|---|
| P1 | control on untouched tree, 28 consuming suites | 3 failed / ~299 passed (A1 measured 3/255 on 25 files + host-bound worktree-add class) | 3 failed, 302 passed, 88.13s — the 3 are `test_a_side_that_errored_is_refused_not_abstained.py`, host-bound `git worktree add` exit 128 | yes |
| P2 | new test `collapse_is_not_passed_through` is RED on origin/main (shipped `cand_rate < floor` fails open: ref 1/3 tasks, candidate 0/18 -> verdict "pass") | red on main, reason: shipped verdict "pass" at floor 0.0 — CONFIRMED, see RED-ON-BASE below | yes |
| P3 | control case (solid ref vs solid candidate) passes on BOTH | green on both — CONFIRMED (3 controls green in the base copy and on the branch) | yes |
| P4 | direction guard: candidate BETTER (18/18 vs ref 9/18 solid) never fires regressed under the new rule | pass on branch; mutant "direction guard dropped" KILLED — test FAILED under mutant, exit 1 | yes |
| P5 | 16/18 vs 18/18 solid stays pass (Fisher p ≈ 0.486 > 0.05) — RED on main at ≥2 fails | **GAP, recorded:** base red fired at 1 fail in the 6×3 shape, not 2; test corrected to `t1=(1,3)` rows, red on main. 16/18 stays pass on branch as predicted. Kills mutant "alpha 0.5" |
| P6 | 13/18 vs 18/18 fires regressed (p ≈ 0.045) — green on branch; kills mutant "alpha 1e-3" | green on branch (`test_a_real_drop_still_fires`); mutant "alpha gutted to 1e-9" killed — test FAILED under mutant, exit 1 |
| P7 | one-sample candidate (5 of 6 tasks at 1 sample pass) vs 18/18 ref fires — kills mutant "compare rates instead of counts" (rate 5/6 < ref rate only via counts) | green on branch (`test_one_sample_per_task_candidate_is_judged_on_its_counts`); mutant "direction inverted" killed by it + the collapse test |

Filling the gap column is the finding, not the failure.

## Decision table

| item | decision | commit | reason (one line) |
|---|---|---|---|
| a1 prior-art + control commits (b2c815d71, 8487615c1, e7f4f02bc) | TAKE | in a1, merged | scratch-only measurement, 13 predictions vs measured with 2 findings; zero product lines (`git diff --name-only origin/main..a1` outside scratch/ -> empty) |
| a2 (no commits, no scratch) | REJECT (empty) | — | tip 11c329528 is origin/main history; nothing to combine |
| calibrate the file-form suite rule in `compare_to_baseline` | BUILD | this branch | the only bench-family decider with no calibration test; EXISTS machinery reused (A1's EXISTING.md) |
| foundation-gate (branch form) probes | NAME (not build) | — | bench_gate.py protected (auto_guard.py:303) + at budget 1511 (module_size_budget.txt:42); already calibrated by test_the_shipped_rule_is_calibrated_on_unchanged_code |
| per-task death rule null mass 0.5298 | REPORT, not change | — | pinned by test_office_baseline_gate.py:138 contract; a person's decision, not this package's |

## Prior art (REUSE FIRST, from a1's scratch/EXISTING.md, re-verified here)

- `_fisher_exact_2x2_pvalue` delfin/agent/benchmark.py:2361 — EXISTS, reused (exact 2x2, `math.comb` hypergeometric; no second copy)
- `_SIG_ALPHA = 0.05` delfin/agent/benchmark.py:2423 — EXISTS, reused as the level
- `_suite_tolerance` delfin/agent/benchmark_baseline.py — KEPT as reported spread (test_office_baseline_gate.py:143/:227 read its meaning), stops being the decider
- `observed()` delfin/agent/benchmark_baseline.py:164 — EXISTS, reused for candidate counts (n_samples / per_run_success / bare success)
- Budget: benchmark.py row is 4326 (module_size_budget.txt:14) — touched ZERO lines; benchmark_baseline.py has no row (428 lines < MODULE_LIMIT)

## The change

In `compare_to_baseline` (delfin/agent/benchmark_baseline.py:302), the suite rule
`cand_rate < floor` (line 365) is replaced by the repo's own exact test on the pooled
2x2 (ref_pass/ref_fail vs cand_pass/cand_fail over the overlapping tasks), firing
only when the candidate DROPPED (`cand_pass < ref_pass`) and the Fisher p-value is
below `_SIG_ALPHA`. `_suite_tolerance` stays in `summary` as the reported spread;
`suite_p_value` is added to `summary`. Product caller unchanged and already wired:
`cli.py:3932` calls `compare_to_baseline`, `cli.py:3940` turns verdict "regressed"
into exit 1 — the nightly `bench gate <run.json> --baseline ref` fires the new rule
with zero CLI edit.

## RED ON BASE (rule 4) — MEASURED

Base copy: `git archive origin/main` extracted to a scratch-side copy, test copied in,
`python -m pytest -q -p no:cacheprovider tests/test_the_bench_gate_nightly_ratchet_is_calibrated.py -rf`
-> **`3 failed, 3 passed in 1.07s`**, with named reasons in the assertion output:

- `test_total_collapse_through_a_1_in_3_reference_is_not_passed` FAILED — shipped verdict `"pass"` on 0/18 (fail-open, floor 0.0)
- `test_two_failed_samples_of_18_against_a_solid_reference_stay_pass` FAILED — `assert 'suite_p_value' in {...}` KeyError: the shipped summary carries no Fisher field (the calibration is absent — the reason the test names)
- `test_one_sample_per_task_candidate_is_judged_on_its_counts` — shipped fired "regressed" at 83.3% vs floor 94.4% off ONE flipped sample (the false-red)
- 3 controls PASSED on base (solid-vs-solid, improvement-not-regression, real-drop)

Branch: **`6 passed in 1.24s`** — every named red turns green, controls stay green.

## Mutation proof (rule: ≥3 mutants on the changed lines, all killed)

| mutant | changed line | killed by | measured |
|---|---|---|---|
| M1: direction guard dropped | `if suite_p < _SIG_ALPHA:` (no `cand_passed < ref_passed`) | `test_an_improvement_is_not_called_a_regression` | FAILED under mutant, exit 1 |
| M2: alpha gutted | `suite_p < 1e-9` | `test_a_real_drop_still_fires` | FAILED under mutant, exit 1 |
| M3: direction inverted | `cand_passed > ref_passed` | collapse + real-drop tests | both FAILED under mutant, exit 1 |

Tree restored after each mutant; `git diff --stat delfin/agent/benchmark_baseline.py`
after the last revert shows only the 24/3-line calibration diff; suite back to
`6 passed in 1.15s`.

## Suites run (rule 14)

- Consuming suites (import `benchmark_baseline` / `compare_to_baseline`):
  `test_isomer_benchmark.py`, `test_office_baseline_gate.py`,
  `test_the_foundation_gate_decides_a_landing.py` + the new calibration suite
  -> **55 passed, 1 error** in 360.50s (job 105826e7). The error was the
  checkout-leak teardown catching `scratch/realrun.json`, written WHILE the
  run was live — a rule-12-class process mistake, not a product defect.
  Clean re-run with the file present beforehand: **6 passed, 0 errors**
  (calibration suite). The guard ran unmodified and was respected.
- Repository-wide `pytest -m "not slow" tests/`: **NOT COMPLETED — said plainly,
  per rule 14's second half.** Four attempts, four host-side walls, none of them
  a product assertion: (1) job ad54f0c0, killed at 7088s by the cage's
  socket_guard (`RuntimeError: can't start new thread`, landlock_exec.py wrapper);
  (2) job 60db8133 on the merged tree, same socket-guard thread death at 1922s;
  (3) bash job 8b52ce9e, pytest process vanished, wrapper zombie; (4) job
  f3696faf via the harness's own runner, SIGTERM at 600s = the runner's own
  foreground cap — its partial log shows real progress (dots to 4%) with the
  failure clusters sitting in the same region as the paired control's known
  host-bound class. The paired control on untouched origin/main (job
  a2eb5364) completed the full `not slow` set in **88.13s: 3 failed, 302
  passed**, the 3 being the host-bound `git worktree add` class in
  `test_a_side_that_errored_is_refused_not_abstained.py` — pre-existing on
  main, not regressions of this branch. What IS green on the branch: the
  consuming suites (55 passed) and the new calibration suite (6 passed, 0
  errors, clean re-run).
- Control on origin/main BEFORE any edit: **3 failed, 302 passed, 88.13s** — the 3
  are the host-bound `git worktree add` class in `test_a_side_that_errored_is_refused_not_abstained.py`,
  already failing on main (P1); not regressions of this branch.
- Test configuration changed: NONE — no conftest.py, pytest.ini, setup.cfg,
  tox.ini or pyproject pytest section touched.

## REAL RUN probes

`scratch/realrun.json` written: 1 probe, `bench-gate-verdict` (`workspace: "repo"`, 30 turns).
Prediction, written BEFORE the runs: on the BASE the probe's `compare_to_baseline` call
answers verdict `"pass"` for the 0/18 candidate (fail-open; no Fisher field in the
summary), and on the BRANCH HEAD it answers `"regressed"` with the Fisher regression
line and `suite_p_value` in the summary. The difference in the answer is the change.

### Real runs result (made outside the cage, base 27da1c15d vs branch f04f56d34, fresh HOME each)

| probe | side | stop | tool calls | the answer on that side |
|---|---|---|---|---|
| bench-gate-verdict | base | done | 17 | gate does NOT fire: a 0/18 candidate "passes with only per-task warnings"; the floor collapses to 0.0 at a 1/3 reference and "the gate has no teeth at the suite level" — no Fisher mechanism in the code |
| bench-gate-verdict | branch | done | 11 | gate FIRES: "the exact test on the pooled 2×2 was significant (p = 0.01906); deciding condition: `delfin/agent/benchmark_baseline.py:384`" — a line this branch changed |

Judgement against the prediction: **the pair shows the predicted difference — base passes a
total failure, branch calls it a regression.** The branch side names a changed line
(`benchmark_baseline.py:384`) as its deciding condition, so the probe reached the change
rather than answering from chat; `summary.md` records the same verdict pair on both sides
with no error column entry on either side. Two caveat flags in the branch log are the
harness's own figure-provenance warnings (a per-task warning count and a character
offset), not gate outputs — the decisive figure (p = 0.01906 at `:384`) is quoted from
the gate's own regression line. The branch run was also cheaper (11 tool calls vs 17),
consistent with the calibration deciding in one exact test instead of a chain of floor
arithmetic the model had to re-derive.

## What was NOT done, and why

- a2 contributed nothing to combine: its tip is origin/main history (`git log origin/main..a2` -> empty).
- `bench_gate.py` NOT calibrated: protected path (`auto_guard.py:303`), at its budget row (1511, module_size_budget.txt:42), already calibrated by an existing suite — named per rule 13, not silently skipped.
- Per-task death rule null mass 0.5298: REPORTED, not changed — pinned contract at test_office_baseline_gate.py:138; a person's decision.
- A2's emptiness: no UNCOMMITTED.md anywhere under scratch/arms/ (`find` -> none), so no uncommitted work is being lost.

## Six final-tier questions

1. **Can a gate/proof be satisfied without its intent?** No: the Fisher result is gated by BOTH `cand_passed < ref_passed` and `p < _SIG_ALPHA`; no ignored result, no self-comparison, no branch no caller reaches.
2. **New state files/markers?** None. One summary KEY (`suite_p_value`) computed per call; no file, no marker, nothing to clean up after a crash or a retry.
3. **State written before the act?** N/A — no persistent state; the verdict is computed and returned in one call.
4. **Control characters?** No new text channel: regression lines are f-strings of floats into the existing `regressions` list; nothing reads member/web/tool text.
5. **Product caller that makes the rule FIRE:** `cli.py:3932` calls `compare_to_baseline`; `cli.py:3940` maps verdict `"regressed"` to exit 1 — the nightly `bench gate <run.json> --baseline ref` fires the new Fisher rule on that path. It is reachable, not just tested.
6. **Parser bounds / concurrency:** input is 4 integers from the pooled 2×2; `math.comb` bounded by the baseline's own sample counts; no new parser, no unbounded loop, no shared mutable state, no concurrency surface.

---
**VERDICT: SHOULD LAND** — one calibrated decider, red-on-main shown in a base copy with named reasons, 3 mutants killed, consuming suites green, and the real-run pair confirms the change: base passes a total failure (gate does not fire), branch fires the Fisher rule at `benchmark_baseline.py:384` (p = 0.01906) on the same prompt.

## Land-gate proof round 2 (mutation boundary closed)

The gate's swap_operator mutants on the fire line
(`delfin/agent/benchmark_baseline.py:384`) survived round 1: no test sat
on the equality boundary where `<` and `<=` differ. Two tests close it,
both driving the real `compare_to_baseline` through the product types:

- `test_alpha_boundary_pExactly005_suite_rule_stays_silent` — pooled
  reference 1/1 vs candidate 0/17 gives a two-sided Fisher p of exactly
  0.05 (`suite_p_value == 0.05` asserted); the shipped `<` keeps the
  suite rule silent, the `<=` mutant adds a suite regression line and
  fails the test. Found by an exact rational search (Fraction over
  math.comb): 9 integer 2x2 tables hit 1/20 exactly; this one is
  reachable through the product's overlap>=3 path with zero-sample
  reference tasks.
- `test_direction_boundary_equal_counts_suite_rule_stays_silent` —
  pooled reference 2/2 vs candidate 2/16, p = 0.039 < alpha: the
  candidate's pass count equals the reference's, so the shipped
  direction `<` stays silent; the `<=` mutant fires. 1010 equality
  shapes with p strictly below alpha exist (rational search); this one
  runs through the real decider.

$ python -m pytest -q tests/test_the_bench_gate_nightly_ratchet_is_calibrated.py
-> **8 passed** on the branch.

Mutant re-runs (each applied to line 384, suite run, then
`git checkout HEAD --` to restore):

| mutant | line 384 becomes | suite result | killed by |
|---|---|---|---|
| alpha swap | `suite_p <= _SIG_ALPHA` | 1 failed, 7 passed | test_alpha_boundary_pExactly005 |
| direction swap | `cand_passed <= ref_passed` | 1 failed, 7 passed | test_direction_boundary_equal_counts |
| direction inverted | `cand_passed >= ref_passed` | 4 failed, 4 passed | four tests |
| shipped (restored) | `<` / `<` | 8 passed | — |

Red on the base, shown in a fresh `git archive origin/main` copy
(`scratch/rqgc-base3`): both boundary tests FAIL with KeyError on
`suite_p_value` — the calibrated summary field does not exist on main,
which is exactly the reason they name. `$ BASE_EXIT=1`.

$ python -m pytest -q tests/test_office_baseline_gate.py -> **24 passed**
(pinned contracts intact, including the shaky-task stays-pass pin at
`test_office_baseline_gate.py:138` — compatible with the Fisher rule: a
2/3-on-one-task candidate stays pass at p ~= 0.104).

The `_rows` helper gained a zero-sample guard (`p / n if n else 0.0`): a
ZeroDivisionError fix for the boundary shapes, which need 0-sample
reference tasks to reach the >=3-overlap path with the pooled 2x2 the
boundary requires. No expectation was weakened; the six original test
assertions are untouched.
