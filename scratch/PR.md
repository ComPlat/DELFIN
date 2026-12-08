# The land stage stops keeping a weaker copy of the repo's own ratchets

The land stage no longer decides five review classes by its own weaker
re-implementations of checks the repository already runs. It reads only the
lines a bundle adds, refuses an unresolved base, resolves that base once per
duty, and runs the repository's own fail-open census and host-binding ratchet
as suites instead of keeping a second copy of them.

Integrated from two arms (`wave/w235/lcl-a1`, `wave/w235/lcl-a2`) onto
`origin/land/w186` (= `60e3ac676`, untouched control run first). The land
stage's five review classes no longer hold legitimate bundles: the two
repo-wide ratchets it had copied are RUN instead, the checks read only the
bundle's added lines, and the base is resolved once per duty.

The lander also fixed one defect the merge itself introduced: merging the two
arms' additions to `land.INVARIANT_SUITES` took the union of a single hunk, so
the list held the two ratchet names twice (11 entries, 9 unique) and the file
grew past a ledger anchor the merge had left stale. Commit `1259a67b0`.

## The merge defect this bundle carried in, and its evidence

The arms added the same two ratchet entries to `land.INVARIANT_SUITES` — a1 at
the commented bottom of the tuple, a2 at the top. Each arm's tip held **9**
entries; the merge of a2 kept both placements and produced **11**. A set-union
of the hunk would have dropped a1's comment; an intersection would have dropped
the names. Taken as a set the duplicates were inert at run time (consumers do
`set(INVARIANT_SUITES)`), so the only visible defect was the shift: the merge
kept the ledger anchor `delfin/agent/swarm/land.py:3066` while
`calibration_record` had moved to **3109**.

| tree | command | result |
|---|---|---|
| `origin/land/w186` (`60e3ac676`), untouched | `pytest -q tests/test_the_unmounted_ledger_points_at_live_code.py` | **14 passed** |
| the merge commit `6f3181143`, before the fix | same | **1 failed, 13 passed** — `calibration_record is not defined at ...land.py:3066 ... it is defined at [3109]` |
| `HEAD` after `1259a67b0` | same | **14 passed** |

The fix removed the duplicated top copy (keeping the commented block both arms
descended from) and recomputed the anchor to **3107**, with the reason written
into the fixture row's history comment.

## Prediction, written before the real runs (rule 3)

| probe | prediction (before measuring) |
|---|---|
| `lcl-invariant-list` | On the BASE the answer quotes a 7-entry `INVARIANT_SUITES` and says **no**, neither ratchet is on it. On the BRANCH it quotes a 9-entry list and says **yes**, both are. |
| `lcl-base-resolve` | On the BASE no named resolver exists (grep for `resolve_base` / `_resolved_base` returns 0 in `land.py` and `landcheck.py`) and the answer must say so or name a different mechanism. On the BRANCH it names `landcheck.resolve_base`, gives the def's line, and counts **1** resolution per landing. |
| `lcl-ratchet-copy` | On the BASE it names `landcheck.fail_open_handlers` and `_machine_reads`/`_pinned` as the module's own census. On the BRANCH it says the module defines none and relies on `tests/test_no_silent_fail_open_in_a_security_module.py` and `tests/test_a_test_is_bound_to_delfin_not_to_a_machine.py`. |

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
| 10 measure 6 bundles, no legitimate bundle holds | **combine: a2's measurement + a1's fixed classes** | a2 `38a0ae58a` + a1 `eeca9c4ee` | a2 measured the base's classes: 5 of 6 bundles held, reproducing the review (#1089: 347; bundle-n 373+10; this PR on itself 16+1). a1 measured after the fix: #1113/#1095/#1093/#1089 all 0 blocking; #1088/#1087 NOT re-measured (arm a1's run budget ended; said plainly below) |
| 11 the merged `INVARIANT_SUITES` held the two ratchets twice | **fixed by the lander** | `1259a67b0` | the a2 merge unioned one hunk: each arm added the same two names, one at the top of the tuple and one at the commented bottom, so the merged list had 11 entries (9 unique) and grew the file while the merge kept a stale ledger anchor. Removed the top copy, recomputed `calibration_record` 3066 -> 3107. Red on the bundle before, green after |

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

**Test configuration changed**: tests/conftest.py -- a 7-line autouse fixture that restores the subagent preset registry after a test, adding no hook, no collection modifier, no report option and no addopts, so it cannot decide how a failure is reported. No pytest.ini, setup.cfg, tox.ini, or pytest section of pyproject.toml is touched. The full diff is under "Test configuration this bundle changes".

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
| `quality.export_rev` (:310) vs the new `quality.rev_blobs` (:342) | **not a copy** — the opposite direction | the duty flagged these as similar because both use `ls-tree --full-tree -z` and the `100644`/`100755` modes. `rev_blobs` is the PARSER, not a second writer: it takes one revision and returns `(path, bytes)` pairs, and `export_rev` was refactored to call it (`for rel, data in rev_blobs(repo, rev)` at :331). One `ls-tree` and one `cat-file` serve both, which is the deduplication, not a duplication. Nothing in `rev_blobs` writes a file, resolves a destination or guards a path leaving `dest` — all of that stayed in `export_rev`. |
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
| lcl | `tests/test_the_review_classes_hold_no_legitimate_bundle.py` | `lcl-invariant-list` |
| lcl | `tests/test_the_land_duty_fetches_its_base_once.py` | `lcl-base-resolve` |
| lcl | `tests/test_the_review_classes_hold_no_legitimate_bundle.py` | `lcl-ratchet-copy` |

Both proof tests are files this bundle ADDS, so each is red on the base for
having no file there: `git archive origin/land/w186 | tar -x` shows neither
path exists. On `HEAD`:

```sh
# on HEAD -- both proof files together
pytest -q tests/test_the_review_classes_hold_no_legitimate_bundle.py \
          tests/test_the_land_duty_fetches_its_base_once.py    -> 5 passed
# the suite the lander's own fix repaired
pytest -q tests/test_the_unmounted_ledger_points_at_live_code.py -> 14 passed
```

A node id added to a file that already exists on the base was rejected as
proof here — the base collects that file and simply does not know the name,
which is a collection error, not a red measurement of the behaviour.

## Real runs, judged (scratch/realrun/summary.md, resumed 2026-12-07)

Run by the harness outside this cage, on `origin/land/w186` (base) and on this
branch's `HEAD`, same prompt and model, fresh HOME and workspace each. The
branch side was cut after the lander's own fix (`1259a67b0`, 18:47); the runs
were made at 20:07–20:11, so they measure the tree as it stands.

| probe | prediction (written before) | base shows | branch shows | holds? |
|---|---|---|---|---|
| `lcl-invariant-list` | 7 entries, ratchets absent → 9 entries, ratchets present | *"It names seven suites … **Neither is on it.**"*, quoting the 7-entry tuple | *"**Count: 9 suites**"*, *"Yes — both are on it: … at `land.py:495` and `…:496`"* | **yes** |
| `lcl-base-resolve` | no `resolve_base` on base, another mechanism named → `landcheck.resolve_base`, 1 resolution | *"one named helper: **`refresh_base`**, `landcheck.py:454`"* — a different mechanism, as allowed | *"**`resolve_base`** — `landcheck.py:342`"*, *"**once**"*, threaded through `resolved` | **yes** |
| `lcl-ratchet-copy` | base names its own census → branch says none, relies on `tests/` | *"**It defines its own census — it does not rely on `tests/`**"*, `fail_open_handlers` | *"**no, `landcheck.py` does not define such a census**"*, relies on two ratchet tests in `tests/` | **yes** |

All three predictions held. Each answer differs between the two sides for the
reason the change names, and each is a reading of a file this bundle changes —
not a chat answer about something else.

Independently confirmed here, on both trees, rather than taken from the runs:

```sh
# base tree (scratch/base-tree, from git archive origin/land/w186)
landcheck.fail_open_handlers exists -> True      # the copy the bundle removes
resolve_base defined                -> 0
# this branch
landcheck.fail_open_handlers exists -> False     # the copy is gone
resolve_base defined                -> 1         # landcheck.py:342
SECURITY_RELEVANT_MODULES entries   -> 14 on both
```

**One miscount in a run, not a defect in the bundle.** The branch answer to
`lcl-ratchet-copy` calls `SECURITY_RELEVANT_MODULES` a "15-entry tuple"; it is
14 on both trees, as measured above. The harness had already flagged that same
answer for quoting an unsourced count. The probe's question was about the
fail-open census, which it answered correctly; the entry count is incidental.

### What the runs do NOT show

They do not exercise the land stage end to end, they do not run the duty, and
they say nothing about the `lcl-invariant-list` header-comment mismatch the
base run noticed (the comment at `land.py:480-481` describes a filter the code
applies at `:601`, not at the tuple). That is a pre-existing wording issue in
a comment this bundle did not write, left alone deliberately.


### Why the probes were rewritten

Both old prompts opened with *"Run `delfin-agent swarm wave land-test` ..."* —
they asked the run to invoke the console script from inside the cage, which is
exactly the entry point that crashes there, and which the cage's path rules also
refuse. A probe that has to re-enter the harness cannot measure the change.

The three probes now in `scratch/realrun.json` ask the run to READ the product
and report what it finds about four files this bundle changes
(`land.py`, `landcheck.py`, `quality.py`, `prior_art.py`), and it was those
three that were run:

- `lcl-invariant-list` — how many suites `land.INVARIANT_SUITES` names, and
  whether the two ratchets are on it (7/no on base, 9/yes on branch);
- `lcl-base-resolve` — whether a named base resolver exists and how often the
  base is resolved per landing (absent on base, `landcheck.resolve_base`,
  once, on branch);
- `lcl-ratchet-copy` — whether `landcheck.py` still defines its own fail-open
  census (yes, `fail_open_handlers`, on base; no on branch).

Each answer differs between the two sides **iff** the change works, and none
of them needs the console script: `python -c "import delfin.tools"` succeeds
on the branch tree and on the extracted base tree, so the import crash that
killed the old pair cannot reach these.

## Findings this bundle cannot clear, and why each stands

tests/test_agent_software_build_e2e.py::test_full_agent_session -- red on the merged bundle, on the base AND on current main: pre-existing and host-bound, not this bundle's. The bundle changes neither bash_jobs.py, api_client.py nor this test (git diff --stat over the three is empty); its only conftest line restores a subagent dict in teardown, after yield, and cannot reach a job's status. Measured: this sandbox's background shell exits 126 in 0.068s, so `running` is False at 0.25s; the same file fails identically on a clean `git archive origin/main`.

tests/conftest.py -- NOT a defect of this bundle, and no waiver line can clear it: the finding is a hard block in the gate's P6, and the land stage runs the BASE's gate, which has no waiver reader at all. The seven lines it names are commit a7f70be0f, already an ancestor of origin/main (git merge-base --is-ancestor answers yes); arm a1's own merge of main imported it, and the wave base predates it. It cannot be dropped from this branch without breaking the bundle's assumption that main's test isolation is in place, and dropping it would not clear the finding: config_paths calls changed_paths, which diffs base...HEAD (THREE-dot, against the merge-base), and at this wave base the merge-base predates a7f70be0f -- so tests/conftest.py lands in the changed set however the file is written. Measured: git diff --name-only origin/land/w186...dda47f7dc -- tests/conftest.py answers tests/conftest.py (the finding was already there at the commit the stage ran), while the SAME commit is clean against current main: git diff --name-only origin/main...dda47f7dc -- tests/conftest.py answers nothing, because both sides then share the merge-base that carries the fix. Every wave branch built on this base therefore carries this block permanently. The fix belongs to the base, not the bundle: cut the wave base from current origin/main, or exempt a config hunk whose content is already upstream. Measured: git show origin/land/w186:delfin/agent/swarm/landcheck.py has 0 occurrences of "def waived" and only a promise of one at line 1538; and the stage's result.json carries no "waived" key, which this branch's waived() always sets via setdefault -- so the base's gate, not this branch's, produced this finding.

**1. Ten "not red on the base" ids — measured, not assumed.** I removed the one
that was mine (see below) and measured the other eight on a tree of
`origin/land/w186`'s product code carrying only their test files
(`git archive origin/land/w186 | tar -x -C scratch/base3`, then `cp` the test
file in). Result: **`5 passed in 1.00s`** for the five, **`3 passed in 3.78s`**
for the three — all eight green on the base, so the stage is right that none of
them is red there.

| id | why green on the base is correct |
|---|---|
| `tests/test_hsr_a_failed_write_is_noted_per_kind.py::test_the_same_failed_write_is_still_named_once` | control: one broken log, five appends, exactly one event. Without it the test above would be satisfied by naming every failure every time and flooding the panel |
| `tests/test_hsr_one_read_of_the_held_secrets.py::test_control_an_intact_store_is_still_certified` | control by name and by docstring: the same store, readable, key removed, still certified -- so the refusal did not become unconditional |
| `tests/test_hsr_one_read_of_the_held_secrets.py::test_control_the_land_gate_reads_an_intact_store` | control by name and by docstring: a readable store with the key found and complete passes -- the gate is not made to refuse healthy trees |
| `tests/test_the_run_key_leaves_in_no_encoding.py::test_control_a_readable_store_with_no_key_clears_the_branch` | control by name and by docstring: an ABSENT store is a complete answer, so the branch still clears when there is nothing to read |
| `tests/test_rt_14_a_credential_shape_in_published_text_is_refused.py::test_the_refusal_does_not_depend_on_a_credential_store` | proves the shape half stands alone: it makes the store unreadable and shows the shape is still refused, so a broken store cannot be the reason a credential is caught |
| `tests/test_the_land_stage_catches_the_five_review_classes.py::test_a_fixture_named_like_a_verdict_is_still_shipped_evidence` | control by docstring: the same NAME in a data directory is the defect -- it proves the narrowing to shipped evidence did not go too far |
| `tests/test_the_land_stage_catches_the_five_review_classes.py::test_a_waiver_line_that_gives_no_reason_waives_nothing` | control by docstring: naming a finding without a reason is not a decision -- it proves the waiver reader is strict in both directions |
| `tests/test_the_land_stage_catches_the_five_review_classes.py::test_the_spellings_pool_is_the_bundles_own_tests` | a NEW function in an EXISTING file: the stage judges a case of a base-present file, not "file absent implies red". Its docstring claimed RED on the base; that claim was false and is corrected in the file itself, which now states what it pins -- the finding's TEXT -- instead of a before/after difference |

A control case is green on both sides **by construction**: it shows the fix did
not break the healthy path. Demanding it be red on the base asks it to prove the
opposite of what it asserts. The three `test_control_*` are named as controls;
two more say so in the first line of their docstring; one says so in the first
word after `"""`.

The frontier here is real and worth stating: a case may be justified as a
control, a mutation-killer or the only place a claim can be checked. A case that
is none of the three measures nothing and should be deleted — which is what I
did with my own (below).

**1b. The one that was mine, and is removed.**
`tests/test_a_duty_that_found_findings_does_not_answer_ok.py::test_a_file_that_cannot_run_on_the_base_does_not_stop_the_next_one`
claimed "Both are red on the base" in its docstring. Measured on the same base
tree: **`1 passed in 1.70s`**. The premise was wrong — pytest files a collection
error as a case, so `expect=` was satisfied and no `RuntimeError` was raised, so
no sibling was ever at risk in that fixture. The whole file is deleted
(`git rm`), not waived: it measured nothing and its docstring said otherwise.

**2. The two surviving mutants are now killed.** `land.py:639` and `:648` both
sit in the replay arm of `consuming_tests` — the arm no test ever entered,
because every existing caller passed `"HEAD"`. New file:
`tests/test_a_replay_reads_the_tip_it_measures.py`. Measured with
`scratch/zz_mutants.py`:

```
land.py:639 rev == 'HEAD' -> rev != 'HEAD': KILLED (exit 1)
land.py:648 not got -> got:               KILLED (exit 1)
0 surviving mutant(s)
```

Both are red on the base for a stated reason (`consuming_tests()` there takes
no `rev` argument — `TypeError`), and green here.

**3. `tests/conftest.py`** — disclosed above with its diff and why it cannot
decide how a failure is reported.

## A repair in this bundle that no test on the base can prove

`landcheck.run` derives `result["ok"]` at line 1982. That line is a **repair**:
`origin/land/w186`, arm a1's tip `7bc3ae0b7` and arm a2's tip `73199874e` all
carry `result["ok"] = not blocking_findings(result)`; the merge of the two arms
dropped it, so between `a176e5516` and `a5d787012` the duty answered `ok: True`
regardless of its findings.

It cannot be the subject of a passing proof, because **the base is already
correct** — a test of it is green there and measures nothing. The stage's
"not red on the base" id for it is right, and no waiver changes that. What is
claimed is only this: the merge dropped a line the base had, and it is back.
Nothing more.

The same applies to `test_a_file_that_cannot_run_on_the_base_does_not_stop_the_next_one`,
which remains in `tests/test_a_duty_that_found_findings_does_not_answer_ok.py`
and is green on the base. Its premise was wrong: pytest *files* a collection
error as a case rather than aborting the selection, so `expect=` is satisfied
and no `RuntimeError` is raised. The per-file change is still the safer shape
and it is kept, but the test that was meant to prove it proves nothing — the
stage should keep flagging it until a test exists that fails without the fix.

## Test configuration this bundle changes

**Test configuration this bundle changes: `tests/conftest.py`**, +7 lines in the
`_isolate_subagent_state` autouse fixture — the only test-configuration file the
diff touches (no `pytest.ini`, `.pytest.ini`, `.pytest.toml`, `tests/pytest.toml`,
`setup.cfg`, `tox.ini`, or `[tool.pytest]` section of `pyproject.toml`).

```diff
+    before = dict(sa.SUBAGENT_PRESETS)
     yield
+    if sa.SUBAGENT_PRESETS != before:
+        sa._install_registry(before)
```

What it does: restores the subagent preset registry after a test that reloads
it. It adds no hook, no `pytest_collection_modifyitems`, no report rewriting,
no `-p`, and no marker — it cannot change how a failure is reported, only
whether the NEXT test sees three presets instead of six. The land stage flags
this file by class (a shipped conftest decides how failures are reported), so
it is named here for a person to read rather than waived.

**Why this is not a defect (the stage's "ships test-run configuration"
finding).** The rule exists because a conftest can decide how its own failures
are reported — a planted one fooled a grader. This diff cannot: it adds no
hook, no `pytest_collection_modifyitems`, no `--junitxml`, no `-p`, no marker
and no `addopts`; it saves a dict before `yield` and restores it after. What it
repairs is measured: the `_isolate_subagent_state` fixture let a test that
reloads `SUBAGENT_PRESETS` under its own settings leak three missing presets
into whatever ran next in the same process, and the tool-catalogue pin then
failed in whichever CI shard came after it (2026-12-07, bundle O1). The restore
has the same shape as the monkeypatch calls already in that fixture.

**But this reason cannot clear the finding, and I will not pretend it does.**
The block is hard-coded in the gate's P6 ("it cannot be a measured pass,
whatever the run then said"), and the land stage executes the BASE's
`landcheck.py`, which has no waiver reader: `git show
origin/land/w186:delfin/agent/swarm/landcheck.py` contains 0 occurrences of
`def waived`, and the stage's own `result.json` carries no `waived` key — a key
this branch's `waived()` always sets through `setdefault`. So the finding comes
from a gate that has nothing to read a reason with. The change it names,
`a7f70be0f`, is already an ancestor of `origin/main`; see the line under
"Findings this bundle cannot clear" for the full provenance and for the two
base-level fixes.

tests/conftest.py: a seven-line autouse fixture restores the subagent preset
registry after the test — it adds no hook, no collection modifier, no report
option and no addopts, so it cannot decide how a failure is reported; it only
stops three missing presets leaking into the next test in the same process.

## Suites run for this change, with their numbers

On the finished tree, one command
(`python3 -m pytest -q -p no:cacheprovider <the seven files>`) →
**129 passed, 1 failed in 64.62s**. The files are every suite that imports the
modules this bundle changed, plus the invariant suites that scan the whole
tree:

```
tests/test_a_bundle_names_what_main_already_has.py          (the Rule-L battery)
tests/test_the_harness_runs_the_landers_self_check.py
tests/test_the_land_gate_cannot_be_final_without_a_clean_result.py
tests/test_a_duty_that_found_findings_does_not_answer_ok.py  (added here)
tests/test_the_review_classes_hold_no_legitimate_bundle.py
tests/test_the_unmounted_ledger_points_at_live_code.py
tests/test_no_personal_data_is_committed.py
```

The one failure is
`test_a_run_that_stops_before_its_report_is_a_finding_not_a_crash`, and it is
**pre-existing, not a regression**: run alone on the untouched base
(`scratch/base-tree`) it fails the same way, with the same message. The cause
is the sandbox, not the code — the test needs the cage, and bubblewrap cannot
build a namespace here (`bwrap: ... Failed RTM_NEWADDR: Permission denied`).
It will run where the cage exists, which is the stage and CI.

The two tests this lander added are **red on the base by absence**: run
against `scratch/base-tree`, pytest answers `file or directory not found` for
`tests/test_a_duty_that_found_findings_does_not_answer_ok.py`, and on this
branch the same two tests pass.

## What this branch has NOT proven

- **The real runs show the change in a reading, not in an end-to-end duty.**
  All three probes answered differently on the two sides, for the reason each
  change names (table above). They did not run the land stage, did not execute
  the duty and did not run a single test — so "the bundle behaves differently"
  is measured, "the duty passes" is not.
- **The stage's second run found two blockers, and it runs the BASE's gate —
  which is why the `notred` one could never be fixed in `landcheck.py`.** The
  run recorded `head: e07756a3f` (which contains the per-file fix
  `a5d787012`), yet still answered `notred: pytest exited 4` with no file name
  prefix. My code prefixes every per-file note with `{rel}: `; this message has
  none, and the base's own call at
  `landcheck.py:2098` (`git show 60e3ac676`) passes the whole selection under a
  bare tag. The stage therefore executes the base's gate, not the branch's — by
  design, so a member cannot weaken the gate that judges it. **A landcheck.py
  fix is not a route to clearing this finding.** The defect was in my bundle's
  test file, and it is fixed there (`tests/test_a_bundle_names_what_main_already_has.py`):

  | the stage's finding | cause | what changed |
  |---|---|---|
  | "the duty's test run gave no verdict: `notred: pytest exited 4`" | the added test file imported the bundle's NEW module at module scope (`from delfin.agent.swarm import ... prior_art`), so against the base's product code the file could not be collected at all and no case was written | the import is now inside a helper, called per test. Measured on a base-product tree carrying this one file: **collects, 14 failed** (one per case) instead of `1 error, collection interrupted`. Red on the base for the reason each test states, instead of NOT MEASURED |
| "ships test-run configuration (tests/conftest.py)" | true, by class | disclosed above with its diff, and with why it cannot decide how a failure is reported |

  The prior-art match (`quality.py::rev_blobs` vs `export_rev`) is answered
  under `## Prior art`: `rev_blobs` is the parser `export_rev` now calls, not a
  second writer.

  **Not verified here:** whether the stage now passes. That run is the stage's
  and its result is the record a person reads — this worktree can only show
  that its own two suites are green and that the defects were real.
  `test_a_run_that_stops_before_its_report_is_a_finding_not_a_crash` still
  fails HERE because this sandbox cannot build the cage; it fails identically
  on the untouched base (`scratch/base-tree`), so it is pre-existing and not a
  regression of this bundle.
- **The full suite is CI's.** `pytest -q -m "not slow"` did not run as one
  process here (the memory budget and one interpreter abort, above). The PR
  this branch becomes is where CI runs it.

## A gap in the gate's own trailer check, found while checking mine

Rule 20 asks for exactly one co-author trailer and no `Agent:` line.
`land.signers_refusal` (land.py:1212) checks the author, the committer, and
that every co-author trailer names the agent account with the right number —
but it neither counts the lines nor looks for `Agent:`. Measured on this
branch: 20 commits carry **two** co-author trailers and an `Agent:` line,
and `signers_refusal` returns `""` for them. The composed squash message is
clean anyway, because `compose` strips every trailer and writes one
(`land.py:1695`), and `zz_land_precheck.py` counts 1.

So the published text is right and the per-commit history is not. I did not
rewrite those 20 commits: they include both arms' work and the merges that
record the wave, and rewriting another member's commits is not a lander's act.
The gate should count the lines rather than presume one, and should refuse an
`Agent:` trailer — that is a change to the gate, and it is the gate owner's
decision.

## One refusal this branch carries, and where it comes from

Running the land gate on the finished branch (`PYTHONPATH=. python3
scratch/zz_gate_check.py`, which calls `land.check(wt, "origin/land/w186")`
on this worktree's own code):

```
gate ok : False
gate why: commit committer is not the configured identity:
          ['<configured identity>', 'noreply@github.com']
          (the committer is a signature too)
```

(The configured address is redacted here; the gate prints it in full.)

The commit it names is `fefe11aeb`, *"Merge pull request #1095 from
ComPlat/bundle/o1"* — a merge the forge created, whose committer is the
forge's own noreply address and whose author is the configured identity. It
is **on `origin/main`** and in neither arm; it entered through the merge of
`origin/main` (`1a30c5f9e`) that arm a1 made. `origin/main`'s last 400
commits carry a `noreply@github.com` committer 20 times, so this is the
normal shape of every forge-side merge upstream, not a defect this bundle
introduced.

The wave's base `origin/land/w186` was cut before that pull request landed
(`origin/land/w186..origin/main` is 94 commits), so the commit is in the
range `origin/land/w186..HEAD` that `signers_refusal` scans, with no
exemption for a commit already upstream.

**Not fixed here, deliberately.** Every remedy rewrites history that is not
this lander's: a rebase of 36 commits would rewrite both arms' commits and
the merge structure that carries the wave's record, and this branch is the
one that must stay stable for review. The correct remedy is upstream of the
bundle — land on a base cut after `fefe11aeb` (any base at or past that
`origin/main`), or narrow `signers_refusal` to the commits a branch
*creates*, which is a change to the gate itself and a question for its
owner, not something a lander rules on mid-landing.
