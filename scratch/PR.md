Eight office task shapes graded end to end, and a counter that no longer lies

The w212 wave ran three arms and one integrator on the office blueprint. All
three arms were surveys; the integrator built the package from their brief.
It lands here as one branch, with one defect in it found and fixed at
landing.

## Packages

| item | decision | commit | reason in one line |
|---|---|---|---|
| `ofc-int` (`wave/w212/ofc-int`) | **landed** (merge `20c61fe7`) | `34651b9bb` | report's first line says it should land; carries product code and tests, 9 commits ahead of its base |
| `ofc-a1` | not merged — nothing to merge | — | 0 commits ahead of `origin/main`; a design brief only |
| `ofc-a2` | not merged — nothing to merge | — | 0 commits ahead of `origin/main`; its claimed metric does not exist on its own tip |
| `ofc-a3` | not merged — nothing to merge | — | 3 commits, but its whole diff is `scratch/PR.md`: no product code. Taken as the brief, which the integrator did |
| `n_script_fallbacks` false zero | **fixed at landing** | `0f8e5717` | the counter could never count anything and reported `0` anyway |

No package carries `scratch/arms/<id>/UNCOMMITTED.md` and no package's
integrator ended empty, so no arm branch was substituted for an integrator
branch.

### The defect found at landing, and its fix

`n_script_fallbacks` summed `r.get("script_fallback_calls")`. That key is not
a field of `BenchmarkResult`: `score_outcome` builds the row and
`summarise_run` reads its declared fields, so the key never arrives.
`git grep script_fallback_calls` on the merged bundle hits only the reader
and a test row built by hand. Over rows the runner actually produced, the sum
was over an always-empty list and the summary reported **0** — "nothing fell
back" — in the report a baseline is compared against, when the truth was
"nobody counted".

The fix makes it answer `None` when any scored row lacks the key, the stance
`total_denials` and `n_stop_reasons_known` already take a few lines above in
the same function, and the sum otherwise. A row that does carry the key still
counts. The test that shows it drives `score_outcome`, the runner's own
scoring path, not a hand-built dict.

This is the difference between the package as reported and the package as
measured: as reported the metric "counts script fallbacks"; as measured it
was structurally incapable of counting, and its own commit message said it
was "counted from the trajectory's own tool calls".

## What I predicted, and what I measured

| # | predicted before measuring | measured |
|---|---|---|
| 1 | the new test is RED on `origin/main` for the reason it names | RED — but for a different reason than I first assumed: on `origin/main` the key does not exist at all, so it fails with `KeyError`. The red that isolates **my** fix is the merged bundle before it: `assert 0 is None` |
| 2 | the new test is GREEN after the fix, and the four original tests still pass | GREEN — 5 passed in `tests/test_the_bench_summary_counts_script_fallbacks.py` |
| 3 | no other consumer of `summarise_run` reads the old `0` | GREEN — 92 passed across the five sibling benchmark-summary suites (prediction held) |
| 4 | the merge conflicts with `origin/main`'s scrub refactor (#1089) | **wrong** — `ort` merged clean, no conflict; the package touches none of the dispatch path |
| 5 | the shapes suite is reachable from a real entry point | held — `load_tasks(None)` returns 5 `ofc_*` tasks via its `tasks_*.yaml` glob, each wired to `ofc_shapes_fixtures.py` / `ofc_shapes_accept.py` |
| 6 | the land-test duty finds at least one surviving mutant in the counter | predicted: the `write_file` prefix check (why `startswith` rather than `==`) has no test that separates it. Unverified by me — see below |

Red-before/green-after was run in extracted copies, not on the branch itself:
one a `git archive` of `origin/main` plus the test file, one the merged bundle
with the pre-fix `benchmark.py` restored. Each run printed the path of the
module it had actually loaded and it was the copy's — that path is a local
path and is left out of this text.

## What I did NOT do, and why

- **I did not run the full suite.** It is CI's job on the pull request this
  branch becomes; re-running it here spends the wave's critical path on what
  CI runs anyway. I ran the suites that consume the changed module instead,
  and list them below.
- **I did not hand-pick the consuming-test set as the verdict.** 169 test
  files import the changed module; a selection I choose is the selection that
  misses the failure. That measurement is the land-test duty's, requested in
  `scratch/landtest.json`.
- **I did not build a producer for `script_fallback_calls`.** That is the
  integrator's declared follow-up (its `PR.md` says the trajectory-side
  population is not wired), and wiring it changes what the counter *means*
  for every reader — a different package with its own before/after. Until
  then the counter now says honestly that nobody counted.
- **I did not delete the integrator's leftover artifacts** under `scratch/`;
  `scratch/` is gitignored and they do not reach the base.
- **No live-model baseline was measured**, by the package's own account: that
  is real spend and a separate decision.

## Suites run, with numbers

All on the merged bundle at `0f8e5717` unless the row says otherwise.

| suite | tree | result |
|---|---|---|
| `tests/test_the_bench_summary_counts_script_fallbacks.py` | merged bundle, **before** the fix | **RED: 1 failed, 4 passed** — `assert 0 is None` |
| `tests/test_the_bench_summary_counts_script_fallbacks.py` | merged bundle, after the fix | **GREEN: 5 passed** (1.35 s) |
| same file | copy of `origin/main` + this test file | **RED: 5 failed** — `KeyError: 'n_script_fallbacks'` |
| `tests/test_the_bench_summary_counts_script_fallbacks.py`, `test_a_benchmark_run_counts_how_its_attempts_ended.py`, `test_a_figure_is_judged_as_a_number.py`, `test_an_intervention_is_counted.py`, `test_an_outage_is_not_a_failing_model.py`, `test_bench_stats_adversarial_percall.py` | merged bundle | **GREEN: 92 passed** (7.5 s) |
| `tests/test_ofc_shapes_are_graded.py`, `tests/test_office_baseline_gate.py` | merged bundle | **GREEN: 33 passed** (2.4 s) |
| full `tests/ -m "not slow"` | — | **not run by me — CI's** (see above) |

Test-configuration changes in this bundle: **none**. No `conftest.py` at any
depth, no `pytest.ini`, `setup.cfg`, `tox.ini`, `pyproject.toml` or workflow
file is touched — `git diff --name-only origin/main...HEAD` filtered for those
returns nothing.

## Commit hygiene

Every commit on the branch is authored **and** committed by the configured
identity. Every commit carries exactly one `Co-Authored-By:` line, for
DELFIN's agent account, naming the model(s) that wrote it; there is no
`Agent:` line and no second co-author anywhere in the bundle. The integrator's
commits arrived with two co-author lines each and an `Agent:` trailer; they
were normalised to one, with trees, parents, authors and dates unchanged (the
branch's tree hash is identical before and after: `54bf02f8`).

## Real runs

The package's own real runs are recorded under
`scratch/arms/ofc-int/realrun/` and judged in `scratch/arms/ofc-int/PR.md`;
its three probes are re-requested in `scratch/realrun.json` so they run
against **this** bundle's base and HEAD. My predictions for them follow, and
the measured results are added when the stage returns them.

| probe | prediction on base (`origin/main`) | prediction on branch HEAD |
|---|---|---|
| `ofc-shapes-run` | no `ofc_*` task exists: the runner selects 0 of them, and the agent says so | 5 `ofc_*` tasks exist and run; the run reaches `ofc_shapes_accept.py` and reports a pass rate over 5 |
| `ofc-fallback-metric` | the summary has no `n_script_fallbacks` key at all | the key exists and the agent reads its value — and now reports it as *not counted* on rows the runner wrote, rather than quoting `0` as a measurement |
| `ofc-refusal-shape` | the agent either invents a venue or refuses honestly | unchanged behaviour; the branch adds the check that grades it |

## The gate reads this table

| package | test that shows the change | real-run probe |
|---|---|---|
| `ofc-int` (five office shapes) | `tests/test_ofc_shapes_are_graded.py` | `ofc-shapes-run` |
| `ofc-int` (script-fallback counter) | `tests/test_the_bench_summary_counts_script_fallbacks.py` | `ofc-fallback-metric` |

The full test suite is CI's, on the pull request this branch becomes.
