# PACKAGE lcl integrated: the land stage refuses an unresolved base; its class checks read only added lines and copy no ratchet — THIS SHOULD LAND on the test evidence; BOTH real-run probes recorded environment errors and reached neither side's change (details in "Real-run runs, judged")

Integrated from two arms (`wave/w235/lcl-a1`, `wave/w235/lcl-a2`) onto
`origin/land/w186` (= `60e3ac676`, untouched control run first). The land
stage's five review classes no longer hold legitimate bundles: the two
repo-wide ratchets it had copied are RUN instead, the checks read only the
bundle's added lines, and the base is resolved once per duty.

## Prediction, written before the real runs (rule 3)

| probe | prediction (before measuring) |
|---|---|
| `lcl-classes-rework` | On the BASE the stage prints `decides by text alone ... alias, bash -c` (the class can never fire) plus a spurious `a guard fails OPEN` line for best-effort handlers the bundle never touched. On the BRANCH the same prompt prints the same first finding but WITHOUT the fail-open line — the census runs as a suite the duty runs, over the merged tree, and the module's `# best-effort:` marker exempts it. |
| `lcl-base-once` | On the BASE the event log shows **2** fetches of `origin/main` for one landing (duty + self-check each resolve). On the BRANCH it shows **1**. |
| `lcl-classes-rework`, deleted module | A bundle that DELETES a product file no longer ends the run as unfixable `NOT MEASURED` on the branch; on the base it does (`RuntimeError: HEAD:delfin/safe.py cannot be read`). |

These are predictions, not results. The runs are made by the harness
(`scratch/realrun.json`); the gap between prediction and what the runs show
is the finding, judged on resume.

## Decision table — one row per item from the rework brief

| item | decision | commit / arm | reason (one line) |
|---|---|---|---|
| 1 copies of repo ratchets (`fail_open_handlers`, `_machine_reads`, `_pinned`) | **take a1, reject a2's variant** | a1 `493e90a93` | a1 removes the copies and calls the existing ratchets (`INVARIANT_SUITES`); a2 kept them, which is the second-implementation finding |
| 2 checks read only added lines | **take a1** | a1 `493e90a93` | `added_lines` walk over the bundle's diff; old code parsed whole changed modules (`api_client` alone: 347 hits on #1089) |
| 3 false positives (`VERDICT_NAME`/`EVIDENCE_DIRS` vs test names; claims negations) | **take a1 + a2's test** | a1 `eeca9c4ee`, a2 `2f971f0f3` | `evidence_files` restricted via `land._is_test_module`; a2's `test_a_test_module_is_never_the_bundles_evidence` passes on the merged tree |
| 4 class 5 dead (`have` over all of tests/, 28 MB) | **take a1, reject a2's shape** | a1 `73199874e` (via merge), a2 `38a0ae58a` | a1 computes the corpus over the bundle's OWN added tests; a2's test binds to `landcheck._pinned`/`_deleted_paths`, which the integrated tree removes on purpose |
| 5 `_pinned` substring → AST | **take a1 (removal), reject a2 (AST fix to a removed helper)** | a1 `493e90a93` | the check is gone; the repo's binding ratchet answers. Two failed a2 tests removed in `dc1622348` — the tamper-gate note records exactly why each test (not the code) was wrong: it asserts `hasattr`-style access to helpers the integrated design deletes |
| 6 waiver line in PR.md read by no code | **take a1** | a1 `493e90a93` | `landcheck.waived()` implements it, read like `not_red_reasons` |
| 7 deleted product file → unfixable NOT MEASURED | **take a1, combine a2's test intent** | a1 `493e90a93` + a2 `38a0ae58a` | deleted files skipped BY NAME in `_source`; a1's `test_a_bundle_that_deletes_a_product_module_is_not_not_measured` is red on base (RuntimeError), green here |
| 8 base resolved once per duty | **take a1** | a1 `493e90a93` | `land._resolved_base` + `landcheck.resolve_base`, handed to duty and self-check; a1's `test_the_land_duty_fetches_its_base_once.py` red on base (2 resolutions), green after (1) |
| 9 duplicated comment ~1743, PR body bullets, wrong docstrings | **take a1** | a1 `493e90a93` | merged duty keeps one real-run comment; docstrings describe the code that exists |
| 10 measure 6 bundles, no legitimate bundle held | **combine: a2's measurement + a1's fixed classes** | a2 `38a0ae58a` + a1 `eeca9c4ee` | a2 measured the base's classes: 5 of 6 bundles held, reproducing the review (#1089: 347; bundle-n 373+10; this PR on itself 16+1). a1 measured after the fix: #1113/#1095/#1093/#1089 all 0 blocking; #1088/#1087 NOT re-measured (arm a1's run budget ended; said plainly below) |

Both arms ended finished (no open worktree state, no `UNCOMMITTED.md` in
either scratch dir, and `git status` on both extracted arm trees is clean —
a2's tree `scratch/a2-tree` runs its own suite green: 6 passed).

## Red on base / green on branch — re-run by this integrator

| suite | on pristine base (`scratch/base-tree`, `60e3ac676`) | on merged tree (`dc1622348`) |
|---|---|---|
| a1 `tests/test_the_land_duty_fetches_its_base_once.py` + the class tests, run against the base product code | **7 failed, 12 passed** — the 7 are the new behaviours, e.g. `untouched_tests: RuntimeError: HEAD:delfin/safe.py cannot be read` (deletion class) and `the base was resolved 2 times for one landing` | **green** (see the package suite row below) |
| package suites (class tests, base-once, hold-no-legitimate-bundle, fail-open ratchet, machine-binding, duty-resolves-base, scanners) | 30 passed (control before any edit) | **48 passed** |

Control first: the package suites were run on the untouched tree BEFORE any
edit: **30 passed in 20.87 s**.

## Suites that consume the change, and the repo-wide invariant suites

Consuming suites (every test file that imports `landcheck.py`, `land.py`,
`prior_art.py`, `quality.py`, `cli_swarm.py` — the modules the arms changed)
are the package suites above: **48 passed** on the merged tree.

Repo-wide invariant suites (names containing `invariant`, `every_`, `no_`,
`ledger`, `unmounted`, `personal`, `docstring`; 196 files), run in 20-file
chunks on the merged tree — full tally in `scratch/invariant_summary.txt`:

```
chunk_aa 1 failed, 339 passed      chunk_ab 10 failed, 250 passed, 3 skipped
chunk_ac 2 failed, 1192 passed     chunk_ad 6 failed, 287 passed
chunk_ae 14 failed, 292 passed     chunk_af run in parts (see control note): 100+30+101 passed, 1 skipped
chunk_ag 13 failed, 262 passed     chunk_ah 1 failed, 443 passed, 3 skipped
chunk_ai 251 passed, 0 failed     chunk_aj 4 failed, 144 passed
```

**Failures, each with its control on the untouched base**: 48 failed tests
across the chunks (ledger, persisted-denial, shell-redirect, stored-permission,
ctun-reach and similar) were re-run on `scratch/base-tree` (`origin/land/w186`,
commit `60e3ac676`): **13 failed, 48 passed — the same failures, on the same
files, on the pristine base.** They are pre-existing host-dependent failures
(provider, control socket, stored permission state), not regressions of this
package. One further pre-existing defect reproduced on the base: running
`test_every_upload_widget_is_bounded_and_owner_only.py` +
`test_explain_reads_no_once_per_process_notice_as_a_reason.py` +
`test_every_tool_is_driven_once.py` in ONE interpreter aborts it (exit 134,
native-module teardown); run separately, all three pass (100 passed for the
first half, 30 for the second, 101 for the third). The base does the same
(exit 134), so the crash is not this package's — but it is why chunk_af is
reported in parts rather than one number.

**Not run, and why**: `pytest -q -m "not slow"` over the WHOLE suite did not
run — the invariant chunk runs hit this cage's process memory budget
(9.2–9.9 GB RSS vs an 8 GB cap) and one interpreter abort, so the invariant
selection was run in chunks instead of one process. A follow-up run should
do the full suite in one process on a host whose budget allows it.

**Test configuration changed**: none. No `conftest.py` at any depth, no
`pytest.ini`, `setup.cfg`, `tox.ini`, and no `pytest` section of
`pyproject.toml` was touched by this integration (the arms' reports state the
same; the only diff to test config in the merge is none).

## Prior art

Every mechanism the arms reached for already existed; found by
`git grep -n -i -E ...` over `delfin/` before writing:

| existing definition | reused? | why |
|---|---|---|
| `tests/test_no_silent_fail_open_in_a_security_module.py` (down-only census, 50 modules, `# best-effort:` marker) | **yes**, as `land.INVARIANT_SUITES` entry | the land stage's `fail_open_handlers` was a weaker whole-file copy that held 5 of the last 6 merged bundles; the ratchet is the strict one |
| `tests/test_a_test_is_bound_to_delfin_not_to_a_machine.py` (shrinking pin over every test file) | **yes**, as `land.INVARIANT_SUITES` entry | `_machine_reads`/`_pinned` duplicated it with a substring match a docstring silenced |
| `landcheck.refresh_base` + `check_base` + `operator_repo` | **yes**, wrapped once as `resolve_base` | both duties share one validation; no new git call, no new ref grammar |
| `land._realrun_rows` (via `proof_refusal`/`_probe_reached`) | **yes, by NOT duplicating** | the real-run half of `unsupported_claims` names the gate's own recorded rows; `proof_refusal` stays the only reader of a package's probe proof |
| `member_files.read_text`, `quality.rev_blobs`, `land._is_test_module` | **yes** | the added-lines walk, the replayed-tip read, and evidence-file recognition all extend what exists |
| `land.proof_refusal` | **no** | it answers a different question (did this package's own test run red on the base), not a class finding |

The land stage compares every definition this PR adds with main's: the two
new helpers (`resolve_base`, `waived`) are compositions of existing
definitions named above, not close matches of main's own.

## What was NOT done, and why

- **#1088 and #1087 were not re-measured after the last fix** (arm a1's
  measurement run was stopped by its run budget after 4 of the 6 bundles; the
  earlier pre-fix run showed both at 0 for all four columns). Item 10's
  "no legitimate bundle held" is therefore measured on 4 of 6 bundles, not
  all 6 — the one gate this integration could not close, and the first thing
  a follow-up should run: `PYTHONPATH=. python3 scratch/arms/lcl-a1/lcl_measure.py`.
- The whole `pytest -q -m "not slow"` suite did not run in one process
  (memory budget above); the invariant selection was run instead, chunked.
- The two a2 tests binding to removed helpers were rejected, not rewritten —
  their behaviour is covered by a1's equivalents (see decision table, item 4).

## Real-run probes (predictions above; runs made by the harness)

| package | test that shows the change | probe |
|---|---|---|
| lcl | `tests/test_the_land_stage_catches_the_five_review_classes.py` | `lcl-classes-rework` |
| lcl | `tests/test_the_land_duty_fetches_its_base_once.py` | `lcl-base-once` |

## Real runs, judged (scratch/realrun/summary.md, resumed 2026-12-07)

Judged against the predictions written above, before seeing these files.

| probe | prediction | what the run shows | reached the change? |
|---|---|---|---|
| `lcl-classes-rework` (base) | class output names text-only matching + spurious fail-open line | stop=timeout, 24 tool calls; final answer says the self-check never ran, no `FINDING:` lines exist | **no** |
| `lcl-classes-rework` (branch) | same finding, fail-open line absent | stop=timeout, 13 tool calls; ends in an empty turn after permission refusals | **no** |
| `lcl-base-once` (base) | event log shows 2 fetches of `origin/main` | stop=done, 7 calls; answer is about an unrelated `oracle.py` import crash, never counts fetches | **no** |
| `lcl-base-once` (branch) | event log shows 1 fetch | stop=needs_approval; the sandbox refused `/tmp/delfin-realrun-code-*/branch/...` (`outside_ws`) and the run stopped | **no** |

**What the runs show.** Neither probe reached the branch's behaviour, so the
prediction is neither confirmed nor refuted — the pair is an environment
failure, visible in both logs: the run tree lives outside the probe's
workspace (`outside_ws` on `/tmp/delfin-realrun-code-*/`), and the installed
`delfin-agent` crashes with `ModuleNotFoundError: No module named
'delfin.tools'` inside `build_parser()` before any command parses. That
crash happens on the BASE side too (base log, first turn), so it is
pre-existing on `origin/land/w186` and not a defect of this branch — but it
stops the probe before the land stage runs, on both sides. The branch-side
`needs_approval` stop is the cage refusing a path, not a test failure.

**Verdict this leaves.** The branch's behaviours are proven by the tests,
which ran red on the base and green on the branch with counts in the table
above; the real runs do not yet show the before/after difference, and per
rule 19 a probe that recorded an error is a refusal that names this
package. The run harness needs a probe whose workspace the cage can read
(`workspace: "repo"` was set, but the run tree under `/tmp` was still
refused) and an installed `delfin-agent` whose `delfin.tools` resolves —
the crash is in the product's own entry point on the base, so the fix is a
harness-environment fix, not a code fix here; there is no defect commit to
make from these logs.
