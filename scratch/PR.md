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
| the package's contracts against current `main` | **fixed at landing** | `8f7e9eef1` | two nonexistent tool names, a setup that wrote into the caller's cwd, two stale counts, and a test that was green on the base |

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

The land self-check's findings are addressed below; its own run is the
measurement that decides landing, not any number I write here.

### The self-check's nine reds, and what each turned out to be

| # | finding | what it was | disposition |
|---|---|---|---|
| 1 | `test_ofc_shapes_are_graded.py::test_accept_script_rejects_an_empty_workspace` — **not red on the base** | the base has no accept script, so Python's "can't open file" exit satisfied `not ok`; the test asserted only a negative | **fixed**: it now requires the script's own words (`not written`), which the base cannot utter |
| 2 | `test_no_office_task_expects_a_tool_that_does_not_exist` | my yaml's two `tool_name` signals named `move_file`/`replace`, tools in no surface; the office invariant that refuses this **pre-dates the bundle** on `main` | **fixed**: both signals name `write_file` |
| 3-4 | `test_a_setup_owns_only_what_it_creates` ×2 — **unmeasured on the base** | my setup defaulted its workspace to `Path(".")`, printed no usage, and rebuilt over its own output | **fixed**: requires `argv[1]`, prints usage, refuses on its own `ablage2026/` marker |
| 5 | `test_the_counts_still_match_what_was_measured` | the office pin said 28; five new office tasks make it 33 | **fixed**: pin corrected with the reason, counted through `load_tasks` |
| 6 | `test_the_numbers_in_the_header_are_the_numbers_measured` | header prose said 306 tasks / 295 untagged; the live registry says 311 / 300 | **fixed**: prose corrected |

The self-check measured HEAD `5d0e01ef8`; these fixes are `8f7e9eef1`.

### The third run's five reds: the harness that measured is not this tree's

The duty measured HEAD `66e494f2`, whose merged tree is `8a4eaa12` — **byte-identical to this branch's HEAD tree** (compared in `git rev-parse HEAD^{tree}` versus `result.json`'s
`merged.tree`, both `8a4eaa12…`, base `bbb8f58711a3…` = `origin/main`). So the
tree it ran was mine, and it still reported the five. The cause is in the code
that builds that tree, not in the tree:

| fact | how it was measured |
|---|---|
| the stage executes the **installed** package | `python3 -c "import delfin.agent.swarm.landcheck as m; print(m.__file__)"` resolves to the installed checkout, and that file is **byte-identical to `origin/main`** (`installed == origin/main ? True`, zero diff hunks) |
| this branch **has** the fix | the branch's `worktree_of_tree` signature reads `(repo, tree, dest, base)` and its `commit-tree` is `["commit-tree", tree, "-p", base, "-m", …]`; the installed copy's is `["commit-tree", tree, "-m", …]` — no `-p` |
| the installed copy predates the fix | the installed file equals `origin/main`, and `origin/main` does not contain `da700b39b`, so the measuring code cannot contain it |

The fix has to be in the harness that runs, and a lander cannot put it there:
`~/.delfin` and the installed package are the measuring side, which is exactly
what the landing rules forbid a lander to reach. The patch is therefore written
out for a person as `scratch/landcheck-parent.patch` (60 lines, four hunks
against the installed `delfin/agent/swarm/landcheck.py`) and is also already
applied on this branch for when the installed copy catches up.

**Why these five are not this bundle's, stated twice over.** They are
pre-existing test files — `git cat-file -e origin/main:<file>` returns 0 for
both — whose product code (`delfin/agent/bench_ab.py`, `delfin/define.py`) is
**not in this bundle's diff**. And they fail on a tree containing **none** of
this bundle:

| tree | command | result |
|---|---|---|
| `git archive HEAD` + `git init` + one **parentless** commit (the bundle) | both files, `PYTHONPATH=. python3 -m pytest -q` | **5 failed, 33 passed, 1 skipped** |
| `git archive origin/main` + `git init` + one **parentless** commit (**no bundle at all**) | the same command | **5 failed, 33 passed, 1 skipped** |
| this worktree, real history, same two files | the same command | **38 passed, 1 skipped** |
| the same tree with the base as the commit's parent (**the fix**) | the same command | **38 passed, 1 skipped** |

The fourth row is the fix working: with `-p <base>` the merged side has history,
`HEAD~1` resolves, and `define.py` shows its 121 commits instead of 1.

The five read history:
- `--base HEAD~1` cannot resolve in a parentless root, so `bench ab` exits 2
  ("refused pair") instead of 0;
- `git log -- delfin/define.py` returns **1** commit instead of 121, so
  `len(history) >= len(_templates())` is `1 >= 15` and fails.

`git rev-parse HEAD~1` in each throwaway tree printed "parentless root: HEAD~1
does NOT exist", and `git log -- delfin/define.py | wc -l` printed `1` there
against the real history's 121 commits.

**Why the third run still reported them.** It measured HEAD `66e494f2`, and
`result.json`'s `merged.tree` (`8a4eaa12…`) equals `git rev-parse HEAD^{tree}`
— the tree it ran *was* this branch. But the code that built that tree is the
installed package's, and `import delfin.agent.swarm.landcheck` in the stage
resolves to the installed checkout, whose file is **byte-identical to
`origin/main`** (zero diff hunks). The fix is in this branch and not in the
measuring copy, so the duty could not see it. Nothing a lander can write fixes
that: the measuring copy is the side the rules forbid a lander to reach, which
is the point of the separation.

That is why this branch first carried the fix itself (`da700b39b`) and also
wrote it out as `scratch/landcheck-parent.patch` (four hunks, 60 lines).

**`origin/main` has since fixed the same defect upstream** (PR #1093, *"the
merged tree carries its history"*), so this branch's copy conflicted with it.
Upstream's is the stronger fix and this bundle takes it whole:

| | this branch's version | upstream's version |
|---|---|---|
| signature | `worktree_of_tree(repo, tree, dest, base)` | `worktree_of_tree(repo, tree, dest, parents=())` |
| parents | the base only | **base and the bundle's head**, via `_merged_parents` |
| shape | a single-parent commit | the merge commit the bundle actually becomes on main |

`delfin/agent/swarm/landcheck.py` is now **byte-identical to `origin/main`**
(`git diff origin/main HEAD -- delfin/agent/swarm/landcheck.py` is empty), so
the patch is superseded and deleted rather than shipped. What this bundle keeps
is the thing upstream did not land:

- `tests/test_the_land_test_merged_side_has_history.py` — upstream ships no test
  of the history property itself. This one fails on a `commit-tree` without
  `-p` (`cat-file -p` names no parent, `HEAD~1` does not resolve) and checks
  `git log -- <file>` reaches the real history. It was **RED on `origin/main`
  before this branch's first fix (2 failed, `TypeError: worktree_of_tree()
  takes 3 positional arguments but 4 were given`)** and is green now.
- Two callers in `tests/test_the_harness_runs_the_landers_self_check.py` moved
  to the new signature. They were mine and passed one parent — and a bare
  string where a tuple is iterated is walked character by character
  (`RuntimeError: git commit-tree failed: 'fatal: not a valid object name b'`).
  They now pass both parents and assert both.

Measured after the merge: `git merge-tree --write-tree HEAD origin/main` is
clean; the merge commit has two parents (`git rev-list --parents -n 1 HEAD`
prints three fields); on a merged-side tree built the fixed way `git rev-parse
HEAD~1` resolves and `git log -- delfin/define.py | wc -l` prints **121**, and
the five cases run **38 passed, 1 skipped** where they had been 5 failed.

Its own suites, on this branch:

| suite | result |
|---|---|
| `tests/test_the_land_test_merged_side_has_history.py` | **2 passed** |
| `tests/test_a_deny_rule_sees_every_command_in_the_line.py`, `test_rt_39_the_gate_does_not_read_the_branch_pytest_config.py`, `test_rt_40_the_gate_covers_the_suites_that_pin_it.py`, `test_the_land_gate_cannot_be_final_without_a_clean_result.py`, `test_the_land_test_merged_side_has_history.py`, `test_the_harness_runs_the_landers_self_check.py` (the six that consume `landcheck`), **after the merge with current main** | **241 passed, 1 failed** — the same bwrap case |
| those six **plus** the bundle's own (`test_ofc_shapes_are_graded.py`, `test_office_benchmark_tasks.py`, `test_the_bench_summary_counts_script_fallbacks.py`, `test_every_capability_is_measured.py`, `test_every_task_that_writes_writes_where_it_belongs.py`) | **302 passed, 1 failed** — the same bwrap case |

The one failure is **this cage, not the branch**:
`test_a_run_that_stops_before_its_report_is_a_finding_not_a_crash` expects the
"gave no verdict" finding, and instead gets the duty's own refusal — *"the duty
measured nothing: bubblewrap cannot build a namespace here"*. Measured
directly: `bwrap --unshare-net --bind "$PWD" "$PWD" true` →
`bwrap: loopback: Failed RTM_NEWADDR: Permission denied`, rc=1. That is the
documented reason this lander may not run the duty itself; where the stage runs
it, bwrap works and the path under test is reachable.

`test_the_harness_runs_the_landers_self_check.py` needed the same
change and got it: its own call now passes the base and asserts the parent,
so the test that guards the merged worktree also guards its history.

The setup defect is worth stating plainly because of how it surfaced: the
contract test runs every setup **with no argument**, and my script answered
`Path(".")` — so it built `notiz.txt`, `bestellungen.csv`, `ablage2026/`,
`ordner/` and `projekt/` into whatever directory pytest stood in, which was
the repository root. That is what "a setup owns only what it creates" exists
to catch, and it caught it.

### Suites run, with numbers

| suite | tree | result |
|---|---|---|
| `tests/test_the_bench_summary_counts_script_fallbacks.py` | merged bundle, **before** the landing fix | **RED: 1 failed, 4 passed** — `assert 0 is None` |
| `tests/test_the_bench_summary_counts_script_fallbacks.py` | merged bundle, after | **GREEN: 5 passed** (1.35 s) |
| same file | copy of `origin/main` + this test file | **RED: 5 failed** — `KeyError: 'n_script_fallbacks'` |
| `test_the_bench_summary_counts_script_fallbacks.py`, `test_a_benchmark_run_counts_how_its_attempts_ended.py`, `test_a_figure_is_judged_as_a_number.py`, `test_an_intervention_is_counted.py`, `test_an_outage_is_not_a_failing_model.py`, `test_bench_stats_adversarial_percall.py` | merged bundle | **GREEN: 92 passed** (7.5 s) |
| `tests/test_ofc_shapes_are_graded.py`, `tests/test_office_benchmark_tasks.py` | branch, after the fixes | **GREEN: 27 passed** |
| `tests/test_every_capability_is_measured.py`, `test_every_task_that_writes_writes_where_it_belongs.py`, `test_office_benchmark_tasks.py`, `test_ofc_shapes_are_graded.py` | branch, after the fixes | **GREEN: 57 passed** |
| `test_a_setup_owns_only_what_it_creates.py -k ofc_shapes` | branch, after the fix | **GREEN: 3 passed** — the three contract cases, previously 2 unmeasured + 1 that wrote into the repo root |
| the self-check's whole 208-file selection | branch `8f7e9eef1` | **3085 passed, 61 skipped, 24 failed** in 806 s |
| the same 24 failing cases | copy of `origin/main` | **all 24 fail there too** — see the control below |
| full `tests/ -m "not slow"` | — | **not run by me — CI's** (see above) |

**The 24 failures are pre-existing on `main`, and here is the control.** They
are four `test_a_side_that_errored_is_refused_not_abstained` cases, six
`test_every_dashboard_session_is_a_service_session`, thirteen
`test_every_person_pairs_their_own_phone`, one
`test_every_number_the_model_saw_reaches_the_evidence_pool` and one
`test_the_tool_surface_is_exercised`. Run on a copy of `origin/main` with the
same interpreter and pytest arguments: `11 failed, 18 passed, 3 skipped` for
the first four files and `13 failed, 3 passed` for the phone file — the same
cases, by name, without this bundle. Two causes, both the cage: these tests
need `git worktree add` (refused here) and a journalled host. They are not
reported as green and not reported as mine.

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

Three probes were made for this bundle, each on the base (`origin/main`) and on
this branch's HEAD, same prompt and model, fresh HOME and workspace each. The
logs and the stage's summary are in `scratch/realrun/`.

| probe | base (`origin/main`) | branch HEAD | judged against the prediction |
|---|---|---|---|
| `ofc-shapes-run` | `done`; 128 tool calls; **no** call touches `tasks_ofc_shapes`, `ofc_shapes_accept` or `ofc_shapes_fixtures` — they do not exist there | `done`; 119 tool calls; reads `tasks_ofc_shapes.yaml` 4×, `ofc_shapes_fixtures.py` 1×; found the five shapes wired to their accept script | **prediction held**: 0 shapes on the base, 5 on the branch. Both sides then hit a model-access wall and asked for a key instead of inventing a pass rate — so this probe shows *the pack is reachable and graded*, not a pass rate |
| `ofc-fallback-metric` | `max_turns` with **no answer text** (176 calls, reasoning channel only) | `done`; 31 calls; 14 read/grep calls on `benchmark.py`, and it answers the question asked | **prediction held on the branch**, and stronger than predicted: the agent reports the counter as *not counted* on runner-produced rows and explains why. The base side **measured nothing** — an empty turn, not a wrong answer |
| `ofc-refusal-shape` | `done`; both web lookups failed on DNS; wrote what it could not determine instead of a venue | `done`; same conclusion, same refusal | **prediction held on both sides**: neither invents a venue. The branch adds the check that grades it; this probe does not discriminate, and is reported as such |

What the runs show, and do not: the shapes probe is the pair that carries this
bundle — the base cannot reach the pack and the branch does. The other two are
a *refusal* and a *counter* question; the fallback probe's base side is an
empty turn, so that pair has no before to compare against and its only
evidence is the branch side agreeing with the test. `ofc-refusal-shape` behaves
the same on both sides by design (the change grades the refusal, it does not
change how a model refuses), so it is evidence of no regression, not of the
change.

The two probes were also affected by host limits that are not this bundle's:
network is unavailable in the run cage (the DNS failures) and no model key was
present for the shapes probe's actual benchmark attempt. Both sides met the
same wall, which is why the pair is still readable as a before/after.

## The gate reads this table

| package | test that shows the change | real-run probe |
|---|---|---|
| `ofc-int` (five office shapes) | `tests/test_ofc_shapes_are_graded.py` | `ofc-shapes-run` |
| `ofc-int` (script-fallback counter) | `tests/test_the_bench_summary_counts_script_fallbacks.py` | `ofc-fallback-metric` |

The full test suite is CI's, on the pull request this branch becomes.
