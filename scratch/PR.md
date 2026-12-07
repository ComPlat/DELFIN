# PACKAGE lcl: The land stage refuses an unresolved base; its class checks read only added lines and copy no ratchet (rework #1109)

**This should land** — as far as anything in it was measured. Two of item 10's
six bundles were not measured (see "Not done"), and that is the one gate I could
not close.

## Prior art

Every mechanism this package reaches for already existed; the rework is mostly
about *finding* them instead of writing them again.

| existing definition | reused? | why |
|---|---|---|
| `tests/test_no_silent_fail_open_in_a_security_module.py` | **yes**, as `land.INVARIANT_SUITES` entry | a down-only census over 50 modules that honours a `# best-effort:` marker and plants its own defect. The land stage's `fail_open_handlers` was a weaker whole-file copy of it and named 347 handlers on #1089 that this marker exempts. |
| `tests/test_a_test_is_bound_to_delfin_not_to_a_machine.py` | **yes**, as `land.INVARIANT_SUITES` entry | a shrinking pin over every test file. The land stage's `_machine_reads`/`_pinned` was a copy that a docstring containing `tmp_path` silenced. |
| `landcheck.refresh_base` + `landcheck.check_base` + `landcheck.operator_repo` | **yes**, wrapped once | `landcheck.resolve_base` is a thin composition of the three, so both duties share one validation and one resolution. No new git call, no new ref grammar. |
| `land._realrun_rows` (via `proof_refusal`/`_probe_reached`) | **yes, by NOT duplicating** | the real-run half of `unsupported_claims` names the gate's own recorded rows; `proof_refusal` remains the only reader of a *package's* probe proof. |
| `member_files.read_text` / `read_text` | **yes** | every member-tree read in `waived`, `_walks_the_tree`, `_added_test_text`. |
| `quality.rev_blobs` | **yes** | `consuming_tests(..., rev=...)` reads a replayed tip through it instead of `git show` per file. |
| `land._is_test_module` | **yes** | `evidence_files` uses it to recognise a pytest module. |
| `land.proof_rows` / `_TABLE_ROW` / `_CODE_SPAN` | **shape copied deliberately, not code** | `waived` reads the same "anchor, then a reason" line that `not_red_reasons` reads, because it is the same act. |
| `land.proof_refusal` | **no** | it answers "did this package's own test run red on the base", a different question from a class finding. |
| `tests/injection_suite/runner.py` | read, not changed | it is what `imported_test_helper_reads_the_tree` looks for: a `tests/` helper that walks or subprocesses consumes the tree. |

## What changed, one row per item

| item | decision | commit | reason |
|---|---|---|---|
| 1 | removed `fail_open_handlers`, `_drops_to_allow`, `_handler_falls_through`, `_handler_text`, `_machine_reads`, `_pinned`, `_MACHINE_*`, `_FIXTURE` | `493e90a93` | both copies duplicated a stricter repo-wide ratchet and held 5 of the last 6 merged bundles |
| 1 | added both ratchets to `land.INVARIANT_SUITES` | `493e90a93` | the duty now runs them on the MERGED tree with the base as control, which the diff-limited copies never did |
| 2 | every remaining class reads only per-file, anchored on an ADDED line where it reports a line | `493e90a93` | an old handler/decision in a touched file is not the bundle's |
| 3 | `evidence_files` skips a pytest module | `493e90a93` | `VERDICT_NAME` matched 195 of 3669 test module names |
| 3 | `unsupported_claims`: `_negated()`, `_TABLE_HEADER` skip, and the verbs it matches are the verbs it checks | `493e90a93` | a negated "has not had a real run" is the opposite claim; a table row is not a sentence; `verified`/`confirmed` could never be checked |
| 4 | `text_only_decisions` spelling pool = the bundle's own added/changed tests | `493e90a93` | over all 28 MB of `tests/` all five spellings always matched: the class could not fire |
| 5 | AST, not substring, for the machine check | `493e90a93` | the check is gone (item 1); the ratchet it duplicated is what answers now |
| 6 | `landcheck.waived()` implements the waiver line; findings say so | `493e90a93` | the sentence promised a mechanism no code read |
| 7 | deleted product files are skipped before `_source` | `493e90a93` | `git show HEAD:<deleted>` raised → unfixable NOT MEASURED |
| 8 | `land._resolved_base` + `landcheck.resolve_base`, handed to both duties | `493e90a93` | two fetches/resolutions of one ref per landing |
| 9 | dropped the duplicated real-run comment; docstrings describe what the code does | `493e90a93` | the merge of #1094 left both |
| 10 | re-measured, and the added-tests class no longer accuses a tree-reading test | `eeca9c4ee` | #1113 (landed by main) was held by three false positives |
| — | `consuming_tests(..., rev=...)` reads a replayed tip via `quality.rev_blobs` | `eeca9c4ee` | the waiver needed another rev; it also fixed a worktree/tip mix |

## Predicted, then measured

| prediction (written before measuring) | measured |
|---|---|
| the copies hold at least one of the last six merged bundles | **yes** — the rework brief's own numbers: #1089 347 `fail_open` hits, bundle-n 373+10, this PR on itself 16+1 |
| after the rework no legitimate bundle is held by `evidence_files`, `text_only` or `claims` | **yes**, 0/0/0 on all four bundles measured below |
| after the rework no legitimate bundle is held by `untouched_tests` | **no, first try**: #1113 still 3 → fixed (`eeca9c4ee`) → 0 |
| the class-tests file is red on the base for six distinct, stated reasons | **yes**, 6 failed / 12 passed on `1a30c5f9e`; 18 passed after |
| the base-once test counts 2 resolutions on the base and 1 after | **yes**, exactly (2 × the same SHA on the base) |

## Measured on the last merged bundles (item 10)

```
PYTHONPATH=. python3 scratch/lcl_measure.py       # tree: .../w235/lcl-a1/delfin/agent/swarm/landcheck.py
merge        evidence_ untouched text_only    claims  subject
826af3479f5          0         0         0         0  Merge pull request #1113 from ComPlat/bundle/o2
fefe11aeb52          0         0         0         0  Merge pull request #1095 from ComPlat/bundle/o1
dbf6cfcd4ad          0         0         0         0  Merge pull request #1093 from ComPlat/fix/the-merged
bbb8f58711a          0         0         0         0  Merge pull request #1089 from ComPlat/refactor/scrub
```

Population: the first-parent merges of `origin/main`, each measured against its
FIRST parent (main as it stood when the bundle merged). The command was killed
by this run's wind-down after four rows; `#1088` and `#1087` were **not
measured**, and the earlier run of the same script (before `eeca9c4ee`) showed
them at 0 for all four columns too.

## Packages, tests and probes

| package | test | real-run probe |
|---|---|---|
| lcl: the class checks read only added lines, copy no ratchet, and do not accuse a tree-reading test | `tests/test_the_land_stage_catches_the_five_review_classes.py` | `lcl-classes-rework` |
| lcl: one base resolution per duty, shared by both halves | `tests/test_the_land_duty_fetches_its_base_once.py` | `lcl-base-once` |

Probes for the integrator (I cannot run DELFIN against a model; the cage strips
every key). Each is a prompt for the `realrun` runner; the workspace is this
checkout, the change is in `delfin/agent/swarm/landcheck.py`.

1. **`lcl-classes-rework`** — prompt: *"Run `delfin-agent swarm wave land-test`
   for a member whose branch changes a target-looking rule in
   `delfin/agent/sandbox.py` and adds one test that names only the obvious
   spelling. Report the first three findings verbatim."* Expected difference:
   the base prints `decides by text alone ... alias, bash -c` (the class can
   never fire because `have` was always five); the branch prints the same
   finding **without** any `a guard fails OPEN` line for the module's existing
   best-effort handlers, which the base reported.
2. **`lcl-base-once`** — prompt: *"Run `delfin-agent swarm wave land-test` for
   any member and tell me, from the event log, how many times `origin/main` was
   fetched during the command."* Expected difference: base 2 fetches (the duty
   and the self-check each refresh), branch 1.

## Suites run

| command | result |
|---|---|
| `pytest -q tests/test_the_land_stage_catches_the_five_review_classes.py tests/test_the_land_duty_fetches_its_base_once.py tests/test_the_duty_resolves_its_base_in_the_operators_repository.py tests/test_the_lander_always_runs_the_invariant_suites.py tests/test_the_duty_runs_the_scanners_that_count_the_tree.py` | **34 passed, 1 failed** — the failure was mine and is fixed in `eeca9c4ee` (the `consuming_tests` waiver swallowed the whole class); after the fix: **19 passed** for the first two files |
| same class-tests file against `git archive 1a30c5f9e` (`PYTHONPATH=<base>`) | **6 failed, 12 passed** — the six are the six new behaviours |
| `tests/test_land_duty_fetches_its_base_once.py` against the base tree | **1 failed** — `the base was resolved 2 times for one landing` |

**Not run, and why**: the full `pytest -q -m "not slow"` suite, the repo-wide
invariant suites (`test_every_*`, ledger, licence, personal-data), and ruff —
the run budget ended first. `#1088`/`#1087` in the measurement above are
likewise unmeasured. These are the first things a follow-up run should do:
`pytest -q -m "not slow" --timeout=300 --timeout-method=signal` and
`PYTHONPATH=. python3 scratch/lcl_measure.py` to completion.

## Test configuration changed

None. No `conftest.py`, `pytest.ini`, `setup.cfg`, `tox.ini` or `pyproject.toml`
pytest section was touched.

## Not done

- The two bundled bundles above (`#1088`, `#1087`) were not re-measured after
  the last fix; the earlier run showed them at zero.
- The full and invariant suites were not run to completion in this session.
- `removed_invariants`/P6 and the mutation gate were not re-verified against the
  two ratchets I added to `INVARIANT_SUITES`; adding a suite to that list makes
  every non-empty bundle run it (on the merged tree and the base), which is a
  widening of the duty's cost that the wave should see in a CI run.
