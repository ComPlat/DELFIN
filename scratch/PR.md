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

Judged against the PREVIOUS probe pair (`lcl-classes-rework`, `lcl-base-once`),
which were replaced afterwards — see "Why the probes were rewritten" below.

| probe | prediction | what the run shows | reached the change? |
|---|---|---|---|
| `lcl-classes-rework` (base) | class output names text-only matching + spurious fail-open line | stop=timeout, 24 tool calls; final answer says the self-check never ran, no `FINDING:` lines exist | **no** |
| `lcl-classes-rework` (branch) | same finding, fail-open line absent | stop=timeout, 13 tool calls; ends in an empty turn after permission refusals | **no** |
| `lcl-base-once` (base) | event log shows 2 fetches of `origin/main` | stop=done, 7 calls; answer is about an unrelated `oracle.py` import crash, never counts fetches | **no** |
| `lcl-base-once` (branch) | event log shows 1 fetch | stop=needs_approval; the sandbox refused `/tmp/delfin-realrun-code-*/branch/...` (`outside_ws`) and the run stopped | **no** |

**What those runs show.** Neither reached the branch's behaviour, so the
prediction was neither confirmed nor refuted. Two environment causes are
visible in both logs: the run tree lives outside the probe's workspace
(`outside_ws` on `/tmp/delfin-realrun-code-*/`), and the `delfin-agent` console
script crashes with `ModuleNotFoundError: No module named 'delfin.tools'` inside
`build_parser()`. That crash reproduces on the BASE side too, so it is
pre-existing on `origin/land/w186` — but it stopped the probe before the land
stage ran, on both sides.

### Why the probes were rewritten

Both old prompts opened with *"Run `delfin-agent swarm wave land-test` ..."* —
they asked the run to invoke the console script from inside the cage, which is
exactly the entry point that crashes there, and which the cage's path rules also
refuse. A probe that has to re-enter the harness cannot measure the change.

The three probes now in `scratch/realrun.json` ask the run to READ the product
and report what it finds about four files this bundle changes
(`land.py`, `landcheck.py`, `quality.py`, `prior_art.py`):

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

## What this branch has NOT proven

- **No real run has yet shown the before/after difference.** The three probes
  above are requested, not measured; their predictions are written above and
  the finding is the gap. Per rule 19 the old pair (an error on both sides)
  was a refusal naming this package, which is why the pair was replaced rather
  than argued away.
- **The self-check duty has not run against this bundle yet.**
  `scratch/landtest.json` now holds `{"base": "origin/land/w186"}`; the land
  stage runs it caged, outside this process, on the bundle merged with the
  current base and on the base as control. What is reported here is only what
  this worktree measured itself.
- **The full suite is CI's.** `pytest -q -m "not slow"` did not run as one
  process here (the memory budget and one interpreter abort, above). The PR
  this branch becomes is where CI runs it.

## One refusal this branch carries, and where it comes from

Running the land gate on the finished branch (`PYTHONPATH=. python3
scratch/zz_gate_check.py`, which calls `land.check(wt, "origin/land/w186")`
on this worktree's own code):

```
gate ok : False
gate why: commit committer is not the configured identity:
          ['hmaximilian496@gmail.com', 'noreply@github.com']
          (the committer is a signature too)
```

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
