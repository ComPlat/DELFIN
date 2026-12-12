# Hold a member that ended on an endpoint refusal, and never start a model the endpoint has dropped

The wave's centre is one failure shape, measured twice on 2026-12-11: a swarm
member was started on a model its endpoint no longer served, its session died
at once on the 404 (`stop_reason` `error`, zero commits), and the stage marked
it **final** anyway — so the integrator went on as if the arm had delivered.
This branch closes both halves: the ending no longer closes as a delivery, and
a start on a model the endpoint does not list is refused before a session is
spent.

## Packages — one row per package

| package | decision | commits | measured effect |
|---|---|---|---|
| `enf` (integrator `wave/d-error-not-final/enf-int`) | **taken** (`--no-ff`) | `7922c5353`, `421b1b506`, plus its two report commits | `stages._mark_final` no longer closes an error-ended or empty-budget member; `wave.start` and the resume launch refuse a model the endpoint does not list |
| `enf-a1` | **skipped — carries nothing** | — | `git log --oneline origin/main..wave/d-error-not-final/enf-a1` prints 0 lines, and its `scratch/arms/enf-a1/PR.md` describes an unrelated earlier package. The integrator rejected it on the same evidence. |
| the integrator branch's own defect (no arm reported it) | **fixed on the bundle** | `807afc0b6` | the "recorded once" path raised `NameError` on the second tick of every refused run — see the row below |

No package wrote `UNCOMMITTED.md`: `find . -name UNCOMMITTED.md -not -path
./.git/*` printed nothing, so no member's work is stranded in a worktree. The
integrator's one note that it could not read `enf-a1`'s worktree is moot —
that branch is 0 commits ahead of the base, so there was no work to carry.

## Proof table — the test that shows the change, and the probe that reaches it

| package | test file | real-run probe |
|---|---|---|
| holding an error-ended member | `tests/test_a_member_ended_on_an_error_or_budget_is_never_final.py` | `undelivered-hold` |
| refusing an unlisted model | `tests/test_a_start_on_a_model_the_endpoint_no_longer_lists_is_refused.py` | `refused-once` |
| the hold is visible in the run's status | (same hold test file) | `hold-markers` |

All three test files are new on this branch, so each is red on `origin/main`
because it is not there yet; the two behaviour halves are also red on the base
for the reason they name (quoted below). The third row rides the same test
file as the first: `test_resuming_clears_the_undelivered_hold` is what makes
`undelivered` a hold rather than a dead end, and `hold-markers` is the probe
that reports the tuple from the product.

## The defect this bundle found in itself

The integrator's roster module records a refused start **once**, "and a tick
that retries the start every few seconds would otherwise repeat it on every
pass" (`delfin/agent/swarm/roster.py`). The code that made it once parsed the
run's `events.jsonl` by hand with `json.loads`, in a module that imports
`time` and `realrun` and never imports `json`. So the parse existed only to
raise:

```
$ PYTHONPATH=. python3 -m pytest -q tests/test_a_start_on_a_model_the_endpoint_no_longer_lists_is_refused.py
E   NameError: name 'json' is not defined
delfin/agent/swarm/roster.py:148: NameError
1 failed, 4 passed in 5.94s
```

Run against a copy of the pre-fix bundle (`git archive f573bcee6`) with only
this test file added — so the red is this defect, not a missing module. The
call site is not wrapped (`delfin/agent/swarm/wave.py:1711`,
`_roster.refuse_start(run, queue, listed)` inside `start`), so the **second
tick of every refused run died** rather than duplicating an event.

Why the integrator's four roster tests could not see it: every one of them
makes a *first* start, where the log is absent or holds no `start_refused`, so
the read is skipped. The claim "recorded once" was tested by a test that only
ever recorded once.

The fix reuses `wave.events(run)` — which already owns the log's JSONL shape
and already answers "could not read" as no events — instead of writing a
second reader (`delfin/agent/swarm/roster.py:144-152`). The new test
`test_the_refusal_is_recorded_once_however_often_the_tick_asks` drives **two**
`wave.start` calls for the same run through the real `wave.start` and asserts
one `start_refused` event. That is the component the claim is about, not a
helper:

```
$ PYTHONPATH=. python3 -m pytest -q tests/test_a_start_on_a_model_the_endpoint_no_longer_lists_is_refused.py
5 passed in 4.55s
```

## Prediction written BEFORE the measurement

| what | predicted | measured |
|---|---|---|
| `refused-once` on the base | the gate module is absent, so the probe reports the import missing and stops | (filled after the run) |
| `refused-once` on the branch | `started` empty on both calls; **exactly 1** `start_refused` event after two calls; 1 listing request | (filled after the run) |
| `undelivered-hold` on the base | `*.final` exists, no `*.undelivered`, state `ended` | (filled after the run) |
| `undelivered-hold` on the branch | no `*.final`, `*.undelivered` present with the endpoint's text, state `undelivered` | (filled after the run) |
| `hold-markers` on the base | `HOLD_MARKERS` without `undelivered`; a marker-carrying member still reports `ended` | (filled after the run) |
| `hold-markers` on the branch | `HOLD_MARKERS` contains `undelivered`; the marker-carrying member reports `undelivered` | (filled after the run) |
| the new test file on `origin/main` | it does not exist there | **1 error** — `ImportError: cannot import name 'roster'` (collection) |
| the new test on the pre-fix bundle | 1 failed, 4 passed, the failure a `NameError` | **1 failed, 4 passed**, `NameError` at `roster.py:148` |
| the new test on the fixed bundle | 5 passed | **5 passed** |

## Prior art (`## Prior art`)

Searched before writing anything, with `git grep -n -i -E '<two words>' --
delfin` plus the verbs and file names each body would use. Each row names an
existing definition and whether it is reused.

| existing definition | where | reused or not, and why |
|---|---|---|
| `stages._mark` | `delfin/agent/swarm/stages.py:1076` (main) | **Reused.** Still the only thing that writes a mark; the guard runs in front of it, not beside it. |
| `stages._mark_final` | `delfin/agent/swarm/stages.py:1065` | **Extended, not replaced.** It is the single writer of a final mark, so the guard inserted there is reached by every final path — 5 call sites (`:1237`, `:1570`, `:1585`, `:1656`, `:2240`). |
| `wave.events(run)` | `delfin/agent/swarm/wave.py:2343` | **Reused** by this bundle's fix. It already parses the run log and already answers "cannot read" as no events; the second reader the integrator wrote is what named a missing import. |
| `wave.HOLD_MARKERS` | `delfin/agent/swarm/wave.py:694` | **Extended.** `undelivered` joins the one tuple every clear-path and `guard.py:767` read. |
| `wave.status` hold ladder | `delfin/agent/swarm/wave.py:2121-2145` | **Extended**, not a parallel state machine: the new state sits in the existing ladder. |
| `model_capabilities._model_matches` | `delfin/agent/model_capabilities.py:751` (main) | **Reused.** Handles the `kit.`/`azure.` gateway prefixes and `:tag` suffixes a served id may carry; a second matcher would have been weaker. |
| `model_capabilities.kit_models_served` | `delfin/agent/model_capabilities.py:1176` (main) | **Reused** for "which models does this endpoint serve" — no second fetch was written. |
| `wave.never_started` / `wave.log_is_empty` | moved to `delfin/agent/swarm/member_log.py` | **Moved, not copied.** Re-exported under the old `wave.` names so existing callers and pinning tests did not move. |
| `stages._quota_reset_wait_s` | moved to `delfin/agent/swarm/quota_wait.py` | **Moved, not copied**, unchanged, for the size ratchet. |
| `realrun.provider_endpoint`, `realrun.PROVIDER_KEYS` | `delfin/agent/realrun.py` | **Reused** so `roster.py` branches on no provider name of its own. |

## Test configuration changed

**None.** `git diff --stat origin/main..HEAD -- '*/conftest.py' conftest.py
pytest.ini setup.cfg tox.ini pyproject.toml` is empty. The bundle touches no
`conftest.py` at any depth and no pytest setting. It does **not** touch
`tests/fixtures/module_size_budget.txt`: the four new modules are under the
1500-line limit, and `wave.py`/`stages.py` sit under their existing ceilings
(2370 / 2391 and 2310 / 2317), so no ceiling row was raised.

## What I did NOT do, and why

- **Did not take `enf-a1`.** It is 0 commits ahead of `origin/main` and its
  report is about another package. Recorded as skipped for carrying nothing —
  not as lost.
- **Did not apply any `scratch/*.patch`.** No report names one; `find` over
  `scratch/` found no `.patch` file.
- **Did not run the full `tests/` suite.** That is CI's, on the pull request
  this branch becomes (see below).
- **Did not re-run the wave's own land-test cage.** I cannot build it: a
  nested unprivileged namespace refuses `--unshare-net` here. The duty is
  requested in `scratch/landtest.json` instead of hand-picked here.
- **Did not edit any code while a suite was running.** The base copy sits in
  `scratch/base-main` (a `git archive` of `origin/main`), never as a second
  worktree.

## Suites I ran, with their numbers

Each line is a command and its own summary line, on the finished tree.

| suite | tree | result |
|---|---|---|
| `tests/test_a_start_on_a_model_the_endpoint_no_longer_lists_is_refused.py` | `origin/main` copy (`git archive`) | **1 error in 0.56s** — `ImportError: cannot import name 'roster'` (collection) |
| `tests/test_a_start_on_a_model_the_endpoint_no_longer_lists_is_refused.py` | pre-fix bundle copy (`f573bcee6`) | **1 failed, 4 passed in 5.94s** — `NameError` at `roster.py:148` |
| `tests/test_a_start_on_a_model_the_endpoint_no_longer_lists_is_refused.py` | bundle | **5 passed in 4.55s** |
| the two proof files + `tests/test_no_agent_module_grows_past_its_budget.py` | bundle | **18 passed in 11.23s** |
| consuming selection — 171 files that import or reference `swarm`/`wave`/`stages`/`roster` | **bundle** | **22 failed, 2022 passed, 19 skipped, 3 xfailed in 1124.33s** |
| the same selection, minus the two files this branch adds (169 files) | **`origin/main` copy** | **37 failed, 1996 passed, 19 skipped, 3 xfailed in 1032.98s** |

The comparison that matters: **no failure id appears on the bundle that is not
also on the base.** `comm -23` over the two sorted id sets prints nothing. The
22 bundle failures are the same three land-gate files
(`test_the_land_gate_refuses_a_branch_without_its_proof.py`,
`test_the_land_gate_cannot_be_final_without_a_clean_result.py`,
`test_a_branch_another_member_moved_is_recorded.py`) failing on both sides for
one host reason — `bwrap: loopback: Failed RTM_NEWADDR: Permission denied` — the
cage this sandbox cannot build (73 occurrences on each side).

Test counts reconcile: 2044 ran on the bundle, 2033 on the base, **delta 11** —
exactly the 11 tests this branch adds (6 in the hold file, 5 in the roster
file). The base shows 15 failures the bundle does not; all 15 are in five
files that read repository state (`test_a_precheck_runs_what_ci_runs.py`,
`test_the_precheck_runs_ci_s_own_shard.py`,
`test_the_lander_always_runs_the_invariant_suites.py`,
`test_the_duty_runs_the_scanners_that_count_the_tree.py`,
`test_a_verdict_line_merges_nothing_and_a_merge_needs_a_person.py`) and pass
in the real checkout — the base is a `git archive` with no `.git`, which those
tests cannot read. That is a property of the control copy, not of this branch.

**Instrument correction, reported rather than hidden.** The first bundle run
ended with `22 failed … 1 error`. The error was not code: the repository's own
session guard (`tests/conftest.py`) failed the teardown because two files —
`consumers-base2.txt` and `consumers-common.txt` — appeared in the checkout
*while the suite was reading it*, which is exactly what that guard exists to
catch. Both were mine. The re-run above created its output file **before**
starting and added no path during it, and the error is gone. The numbers quoted
are from the clean re-run.

Lint, with CI's gated selection:

```
$ ruff check delfin/agent/swarm/{final_guard,member_log,quota_wait,roster,stages,wave}.py \
      tests/test_a_member_ended_on_an_error_or_budget_is_never_final.py \
      tests/test_a_start_on_a_model_the_endpoint_no_longer_lists_is_refused.py \
      --select F821,F811,F601,F402,F823
All checks passed!
```

That is how the `NameError` was found: CI's own lint selection reports
`F821 Undefined name 'json'`, which the integrator's green tests did not.

The **full `tests/` suite is CI's**: it runs on the pull request this branch
becomes, with `.github/workflows/ci.yml`'s own selection
(`pytest -q -m "not slow" --timeout=300 --timeout-method=signal`). I did not
run it here; a lander that runs it spends the wave's critical path
re-running what CI runs anyway.

## Real runs

Requested in `scratch/realrun.json`, three probes, each run on `origin/main`
and on this branch HEAD with the same prompt and model, fresh HOME, so each
pair is a before/after:

| probe | what it asks the product | prediction |
|---|---|---|
| `undelivered-hold` | drive one member whose session ends `stop_reason` `error` (404, zero commits) through `wave.start` + `stages.advance`, and report the markers, the state, what `advance` says | **base:** `*.final` exists, no `*.undelivered`, state `ended`. **branch:** no `*.final`, `*.undelivered` carrying the endpoint's text, state `undelivered`. |
| `refused-once` | start ONE task on a model a local `/v1/models` does not list, twice on the same run, and report the events and the listing count | **base:** `roster` cannot be imported, reported as such. **branch:** nothing started on either call, **exactly one** `start_refused` for the two calls, **one** listing request. |
| `hold-markers` | ask whether `undelivered` is a hold marker and what `status` says for a member carrying `*.undelivered` | **base:** the tuple lacks `undelivered`, state `ended`. **branch:** the tuple carries it, state `undelivered`. |

The `refused-once` probe is the one that covers the defect this bundle fixed:
on the integrator's branch it would have ended in the `NameError`, and on this
branch it must report one event after two starts.

**Status of both requests: made, not yet answered.** `scratch/realrun.json`
holds the three probes above and `scratch/landtest.json` asks the land stage
for the caged test duty. Neither has run at the time this file was written, so
the prediction table's right-hand column says `(filled after the run)` and the
real-run table above holds predictions only. Nothing here claims a real-run
result or a duty result that was not measured. The duty runs first; its
findings are fixed (or explained in one line, for a finding that is not a
defect) before this branch is final, and the real-run table is filled from
`scratch/realrun/summary.md` when those runs are made.
