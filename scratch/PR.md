# Calibrate the bench gate before it decides anything — should land (one calibrated decider, test-first, probes named)

INTEGRATOR r-q-gate-calibration, 2026-12-22. Base origin/main c303ceb59, clean tree.
Arms: a1 = 3 commits, scratch-only measurement (no product lines); a2 = tip 11c329528 is
already an ancestor of origin/main — zero unique commits, no scratch, no UNCOMMITTED.md
(`git rev-parse` + `git log origin/main..a2` -> empty; `find scratch/arms -name UNCOMMITTED.md` -> none).

## Prediction table (written BEFORE the measurements below were run)

| # | claim | predicted | measured after | match |
|---|---|---|---|---|
| P1 | control on untouched tree, 28 consuming suites | 3 failed / ~299 passed (A1 measured 3/255 on 25 files + host-bound worktree-add class) | 3 failed, 302 passed, 88.13s — the 3 are `test_a_side_that_errored_is_refused_not_abstained.py`, host-bound `git worktree add` exit 128 | yes |
| P2 | new test `collapse_is_not_passed_through` is RED on origin/main (shipped `cand_rate < floor` fails open: ref 1/3 tasks, candidate 0/18 -> verdict "pass") | red on main, reason: shipped verdict "pass" at floor 0.0 | see RED-ON-BASE below | pending |
| P3 | control case (solid ref vs solid candidate) passes on BOTH | green on both | pending |
| P4 | direction guard: candidate BETTER (18/18 vs ref 9/18 solid) never fires regressed under the new rule | pass on branch; kills mutant "drop the direction guard" | pending |
| P5 | 16/18 vs 18/18 solid stays pass (Fisher p ≈ 0.486 > 0.05) — RED on main, which fires at ≥2 fails | red on main, green on branch; kills mutant "alpha 0.5" | pending |
| P6 | 13/18 vs 18/18 fires regressed (p ≈ 0.045) — green on branch; kills mutant "alpha 1e-3" | pending |
| P7 | one-sample candidate (5 of 6 tasks at 1 sample pass) vs 18/18 ref fires — kills mutant "compare rates instead of counts" (rate 5/6 < ref rate only via counts) | pending |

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

## RED ON BASE (rule 4) — pending, filled in the run below

## Suites run (rule 14) — pending

## REAL RUN probes — pending
