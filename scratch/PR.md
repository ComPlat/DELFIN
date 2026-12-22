# Land the bench-gate calibration — one calibrated Fisher decider for the nightly bench gate

## Decision table

| item | decision | commit | reason (one line) |
|---|---|---|---|
| r-q-gate-calibration-int (9 commits, f04f56d34 tip) | LAND | 4d43b7e3b (merge --no-ff) | report verdict SHOULD LAND; red-on-base shown with named reasons, 3 mutants killed, consuming suites green, real-run pair shows the change |
| a1 (scratch-only measurement, zero product lines) | TAKEN (already merged into the int branch) | in the int branch | 13 predictions vs measured, 2 findings; `git diff --name-only origin/main..a1` outside scratch/ is empty |
| a2 (no commits) | REJECT (empty) | — | tip 11c329528 is origin/main history; `git log origin/main..a2` is empty |
| scratch/integrator-empty.md | not present | — | the integrator branch carries 9 commits; no empty-integrator handover for this wave |
| UNCOMMITTED.md | not present | — | `find scratch/arms -name UNCOMMITTED.md` finds none; nothing uncommitted is being lost |

## Land-gate proof row (rule 19)

| package | test that shows the change (path) | real-run probe |
|---|---|---|
| bench-gate calibration | `tests/test_the_bench_gate_nightly_ratchet_is_calibrated.py` | `bench-gate-verdict` |

- Red on the base: `git archive origin/main` copy (`scratch/rqgc-base3` in the arm), suite run -> 3 failed / 3 passed, reasons: shipped verdict `"pass"` on a 0/18 candidate (fail-open floor 0.0) and KeyError on `suite_p_value` (the calibration field is absent on main). The test file is NEW, so on the base it is red because it is not there yet; run there, it fails for the reasons it names.
- On the bundle: 8 passed (land-gate round 2 re-run).
- Probe row: base answers "pass with only per-task warnings" for 0/18 (gate silent, no Fisher mechanism); branch answers "regressed", p = 0.01906, deciding condition `delfin/agent/benchmark_baseline.py:384` — a line this branch changed. Same prompt, fresh HOME each side.

## Predictions for the land-test duty (pre-registered BEFORE the duty runs)

Written before the stage's caged run, per rule 3. Base = origin/main (27da1c15d).

| # | claim | predicted |
|---|---|---|
| D1 | new calibration suite on origin/main + main's product code | RED — fail-open `"pass"` on 0/18 and KeyError on `suite_p_value`; the two boundary tests fail with KeyError (field absent on main) |
| D2 | same suite on the bundle merged with current origin/main | GREEN — 8 passed (tree identical to arm tip f04f56d34: merge base equals main tip, product diff empty) |
| D3 | mutant `suite_p <= _SIG_ALPHA` on line 384 | killed by `test_alpha_boundary_pExactly005_suite_rule_stays_silent` |
| D4 | mutant `cand_passed <= ref_passed` on line 384 | killed by `test_direction_boundary_equal_counts_suite_rule_stays_silent` |
| D5 | one blank line at the top of every changed file | no finding — no added test reads line numbers of the changed files; they drive `compare_to_baseline` and assert on its return value, so a leading blank line moves no assertion |

D1–D4 are the arm's own measurements re-run by the duty on the landed tree; D5 is my prediction. If the duty finds a line-number-pinning test, that is a finding to fix, not a refusal.

## Real runs

Already made for this wave by the integrator (the bundle tree is identical to the branch it measured — merge base equals origin/main's tip, so the pair measures the landed tree):

| probe | side | stop | tool calls | the answer on that side |
|---|---|---|---|---|
| bench-gate-verdict | base 27da1c15d | done | 17 | gate does NOT fire: 0/18 candidate "passes with only per-task warnings"; floor collapses to 0.0 at a 1/3 reference; no Fisher mechanism |
| bench-gate-verdict | branch f04f56d34 | done | 11 | gate FIRES: exact test on the pooled 2×2 significant (p = 0.01906), deciding condition `benchmark_baseline.py:384` |

Prediction written before the runs (in the arm's PR.md, and here): base passes a total failure, branch calls it a regression — confirmed by the pair. The branch side names a changed line as its deciding condition, so the probe reached the change; no new probes are requested because no further landing changed the tree after the measured pair.

## Suites run, with numbers (from the arm's report, on the branch tip = the landed tree)

- Calibration suite: 8 passed (after the round-2 boundary tests).
- Consuming suites (`test_isomer_benchmark.py`, `test_office_baseline_gate.py`, `test_the_foundation_gate_decides_a_landing.py` + calibration): 55 passed, 1 error — the error was a checkout-leak teardown catching `scratch/realrun.json` written while the run was live (process mistake, not a product defect); clean re-run 6 passed, 0 errors.
- `test_office_baseline_gate.py` alone: 24 passed (pinned contracts intact).
- Paired control on untouched origin/main: 3 failed / 302 passed, 88.13 s — the 3 are the host-bound `git worktree add` class in `test_a_side_that_errored_is_refused_not_abstained.py`, pre-existing on main, not regressions.
- Repository-wide `pytest -m "not slow" tests/`: NOT COMPLETED — four attempts stopped by host-side walls (socket-guard thread death, runner cap), none a product assertion. Said plainly rather than quoted as a number.
- Test configuration changed: NONE — no conftest.py at any depth, no pytest.ini, setup.cfg, tox.ini, no pytest section of pyproject.toml touched by the bundle.

## Prior art

- `_fisher_exact_2x2_pvalue` (delfin/agent/benchmark.py) — the repo's own exact 2×2 test; the suite rule reuses it instead of a second copy.
- `_SIG_ALPHA` (delfin/agent/benchmark.py) — reused as the significance level.
- `observed()` (delfin/agent/benchmark_baseline.py) — reused for candidate counts.
- `_suite_tolerance` — kept in `summary` as the reported spread; stops being the decider.
- Budget rows: benchmark.py row untouched; benchmark_baseline.py has no budget row (428 lines < MODULE_LIMIT).

## What I did NOT do, and why

- Did not run any suite myself: the sandbox cannot build the cage the test duty needs; the stage runs it (rule: ASK for the TEST DUTY). Numbers above are the arm's measurements on the identical tree, plus the duty's re-run to come.
- Did not request new real-run probes: the wave's centre is already covered by the arm's base/branch pair, and no landing after that pair changed the tree.
- Did not run the full suite: it is CI's, on the PR this branch becomes.

## Final-tier questions

1. **Gate satisfied without intent?** No — the suite rule fires only when BOTH the drop direction (`cand_pass < ref_pass`) and the Fisher p-value below `_SIG_ALPHA` hold; no ignored result, no self-comparison, no unreachable branch.
2. **New state files/markers?** None. One summary key (`suite_p_value`) computed per call; nothing to create, clear, or crash mid-write.
3. **State before the act?** N/A — no persistent state; the verdict is computed and returned in one call.
4. **Control characters?** No new text channel — regression lines are f-strings of floats into the existing `regressions` list; nothing reads member/web/tool text.
5. **Product caller that makes the rule FIRE:** `delfin/agent/cli.py:3932` calls `_bb.compare_to_baseline`; `cli.py:3940` maps verdict `"regressed"` to exit 1 — the nightly `bench gate <run.json> --baseline ref` fires the Fisher rule on that path.
6. **Parser bounds / concurrency:** input is four integers (the pooled 2×2); `math.comb` is bounded by the baseline's own sample counts; no new parser, no unbounded loop, no shared mutable state, no concurrency surface.

The full test suite is CI's: it runs on the PR this branch becomes.

Self-check numbers with their control land in `scratch/landtest/result.json` when the duty returns; the predictions above (D1–D5) are what I expect it to measure.
