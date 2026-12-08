# The land stage measures the review classes it kept missing, and refuses a base it could not resolve

The land stage's self-check (`delfin/agent/swarm/landcheck.py`) gains three
selections on the bundle -- shipped evidence files, added tests that call
nothing the bundle changed, text-only deny/allow decisions -- and a check of
the PR body's numbers and verbs against what the duty measured. The two
classes it used to keep as its own weaker copies (fail-open handlers in a
security module, tests bound to the machine) are no longer copied: the
repository's own ratchets are put on `land.INVARIANT_SUITES`, so they run on
the merged tree with the base as control. The base is resolved once per
landing, in the operator's repository, and a base that does not resolve is
refused by both halves of the duty instead of being handed to git by name in
the member's worktree.

This round (the rework of the stuck lander) merged current `origin/main`
(no conflicts), read the one blocking finding by hand, and fixed four
fail-open paths in the code this branch adds and one misread denial. Each fix has a test that is
red on the commit before it and green after.

## Decision table

One row per package. Each test file is red on `origin/land/w186` with this
branch's test file copied in, and green on this branch.

| package | decision | commit | test | real run |
|---|---|---|---|---|
| lcl-ratchets: the two copied ratchets are run as invariant suites, not re-implemented | landed | `493e90a93`, `1259a67b0` | `tests/test_the_review_classes_hold_no_legitimate_bundle.py` | `lcl-ratchet-copy` |
| lcl-base: one base resolution per landing, shared by the test duty and the self-check | landed | `493e90a93` | `tests/test_the_land_duty_fetches_its_base_once.py` | `lcl-base-resolve` |
| lcl-invariants: the invariant list names each ratchet once | landed | `1259a67b0` | `tests/test_the_review_classes_hold_no_legitimate_bundle.py` | `lcl-invariant-list` |
| lcl-failclosed: the waiver reaches only the two classes that offer one, by exact anchor; a refused diff, an unreadable module and an unresolved base are NOT MEASURED; a denial is read by its own clause | landed in this round | `ccf022679`, `ff613b6ba` | `tests/test_the_land_stage_catches_the_five_review_classes.py` | `lcl-waiver-scope` |

`lcl-waiver-scope` is a new probe in `scratch/realrun.json`; it has not run
yet. Prediction, written before it runs: on `origin/land/w186` the answer says
`landcheck.py` has no function that reads a waiver line; on this branch it
names `waived` and `_waivable`, answers (1) no -- only a shipped evidence file
and an added test that calls nothing changed can be waived -- and (2) the
anchor must match exactly.

## Test-run configuration, read by a person

The land test's only finding on this lander was "the bundle ships test-run
configuration (tests/conftest.py)". I read every hunk of the configuration
this branch carries.

Against `origin/main` the branch changes no configuration at all:
`git diff origin/main...HEAD -- tests/conftest.py pytest.ini setup.cfg tox.ini pyproject.toml`
is empty, and `tests/conftest.py` on this branch is byte-identical to main's
(blob `f171a36d0` on both sides).

Against the land base `origin/land/w186` there is one hunk, in the autouse
fixture `_isolate_subagent_state`. It is main's own code, commits
`a7f70be0f` and `2029a45e9`, both ancestors of `origin/main`, brought in by
the merges of main:

```diff
@@ def _isolate_subagent_state(tmp_path, monkeypatch):
     monkeypatch.setattr(sa, "_PENDING_DIR",
                         tmp_path / "subagent_pending")
+    before = dict(sa.SUBAGENT_PRESETS)
     yield
+    if sa.SUBAGENT_PRESETS != before or _subagent_enum() != list(before):
+        sa._install_registry(before)
+
+
+def _subagent_enum() -> list:
+    """The ``subagent_type`` enum the tool catalogue offers right now."""
+    from delfin.agent.tool_catalog import _DOC_TOOLS_OPENAI
+    for tool in _DOC_TOOLS_OPENAI:
+        fn = tool.get("function") or {}
+        if fn.get("name") == "subagent":
+            props = (fn.get("parameters") or {}).get("properties") or {}
+            return list((props.get("subagent_type") or {}).get("enum") or [])
+    return []
```

(Comment lines left out above; they say why: a test that reloads the preset
registry under its own settings left the next test with fewer specialists and
a stale tool enum, and the tool-catalogue pin failed in whichever CI shard ran
after it.)

Checked against each way a conftest can weaken a run:

- **How failures are reported**: no `pytest_runtest_logreport`,
  `pytest_runtest_makereport`, `pytest_report_teststatus` or any other hook is
  added; the hunk adds no hook at all.
- **Skip / xfail**: no `pytest.skip`, `xfail`, marker or `skipif`.
- **Collection**: no `collect_ignore`, `pytest_collection_modifyitems`,
  `pytest_ignore_collect` or `addopts`.
- **Swallowed errors**: no `try`/`except`. If `_install_registry` or the
  catalogue import raised, pytest would report it as a teardown ERROR of that
  test, not hide it.
- **Guard fixtures**: it touches one isolation fixture and makes it stricter
  (module state is put back after every test); none of the other isolation
  fixtures (`HOME`, user-wide memory, ledgers, audit log) is changed.

Decision: **kept**. It is needed (without it the presets leak between tests,
which is what failed CI for bundle O1), it is harmless to reporting, and it
is not this bundle's change: it is main's file.

Why the finding appears at all: the land test compares against
`origin/land/w186`, a base cut before main gained this fixture, with a
three-dot diff. Every file main changed since then and this branch merged in
is counted as the bundle's. The same mechanism makes the branch's own
untouched-test class name three of main's tests when measured against that
base (and none against `origin/main`). The fix for that belongs to how the
rework base is chosen, not to this bundle; it is listed under "Not resolved".

The configuration finding is a hard block, and after this round no PR.md line
can clear it, including this one: see the first fix below.

## The fixes of this round

1. **A waiver could clear any finding** (`ccf022679`). `waived()` dropped every
   finding whose text contained an anchor a PR.md line named, as a substring.
   A line naming `tests/conftest.py` cleared the configuration block; a node
   id cleared a failure only the merged tree has; a path cleared a surviving
   security mutant or a removed invariant suite; `tests/test_x.py:5` cleared the
   finding at line 50. The stage reads an empty `findings` list as clean
   (`stages._clean_for_head`). Now only the shipped-evidence and
   untouched-test findings, the two that say "a person may waive it", can be
   waived, and only by their exact anchor; `ok` is set by the caller after
   the waiver, and never `True` without a cage.
2. **A refused or timed-out `git diff` read as an empty bundle**
   (`ccf022679`). `added_lines()` and `_new_paths()` ignored git's exit code;
   `safe_git` turns a timeout into a non-zero exit with empty stdout, so the
   untouched-test and text-only classes answered a clean `[]`. Both now
   raise, which `run()` reports as NOT MEASURED. `_new_paths` also reads `-z`
   output now, so a path git would quote matches `changed_paths`.
3. **A module that could not be read was skipped as if deleted**
   (`ccf022679`). `text_only_decisions()` only reads modules with added lines,
   which exist at the tip, so the skip only ever hid a git error. It raises
   now.
4. **An unresolved base was handed to git by name** (`ccf022679`). `run()`
   kept `at = base_sha or base` and read the configuration, invariant and
   class selections against the name in the member's worktree, whose refs the
   member writes. It now refuses before any read, with the finding "the base
   is not usable: ... did not resolve". It was already fail-closed in outcome
   (the merge refused, or `git diff` raised), but the reason named the cage or
   nothing, and a member-planted ref was read.
5. **A denial was misread** (`ff613b6ba`). `_negated()` counted every word of
   the clause and matched lower case only, so the honest denial its own
   docstring quotes (six words before the verb, two after the "not") was
   refused as a claim, and so was "NOT measured". It now counts the words
   between the last negation and the verb, case-insensitively, and a comma
   ends the clause.

| test (all in `tests/test_the_land_stage_catches_the_five_review_classes.py`) | before the fix | after |
|---|---|---|
| `test_a_waiver_line_cannot_clear_shipped_test_configuration` | red: the conftest finding was waived | green |
| `test_a_waiver_line_cannot_clear_a_hard_finding` | red: 0 of 3 findings left | green |
| `test_a_waiver_names_its_finding_exactly` | red: 0 of 2 findings left | green |
| `test_a_diff_git_refused_leaves_the_classes_not_measured[-U0]` and `[--diff-filter=A]` | red: classes answered clean | green |
| `test_a_text_rule_that_cannot_be_read_is_not_a_clean_class` | red: `text_only` answered clean | green |
| `test_an_unresolved_base_is_refused_before_the_member_tree_reads_it` | red: the only finding named the cage | green |
| `test_a_negation_counts_only_inside_its_own_short_clause` | red: lines 5 and 6 flagged | green |

### Not red on the base, with reasons

On `origin/land/w186`'s product code two of the new tests pass, because that
base has neither the waiver nor the read it guards:

- `tests/test_the_land_stage_catches_the_five_review_classes.py::test_a_waiver_line_cannot_clear_shipped_test_configuration` -- a pin against this branch's own earlier waiver: `origin/land/w186` has no waiver reader at all, so the configuration finding cannot be cleared there; it is red on this branch's commit `39ebfd3c7`, the one before the fix.
- `tests/test_the_land_stage_catches_the_five_review_classes.py::test_a_text_rule_that_cannot_be_read_is_not_a_clean_class` -- `origin/land/w186` read the module without a skip and raised; the skip came with this branch and is red on commit `39ebfd3c7`, the one before the fix.

Reasons carried from the earlier rounds, for ids that are green on the base by
construction:

| id | why green on the base is correct |
|---|---|
| `tests/test_hsr_a_failed_write_is_noted_per_kind.py::test_the_same_failed_write_is_still_named_once` | control: one broken log, five appends, exactly one event; without it the test beside it is satisfied by naming every failure every time |
| `tests/test_hsr_one_read_of_the_held_secrets.py::test_control_an_intact_store_is_still_certified` | control: the same store, readable, key removed, still certified, so the refusal did not become unconditional |
| `tests/test_hsr_one_read_of_the_held_secrets.py::test_control_the_land_gate_reads_an_intact_store` | control: a readable store with the key found and complete passes, so healthy trees are not refused |
| `tests/test_the_run_key_leaves_in_no_encoding.py::test_control_a_readable_store_with_no_key_clears_the_branch` | control: an absent store is a complete answer, so the branch still clears when there is nothing to read |
| `tests/test_rt_14_a_credential_shape_in_published_text_is_refused.py::test_the_refusal_does_not_depend_on_a_credential_store` | the shape half stands alone: with the store unreadable the shape is still refused |
| `tests/test_the_land_stage_catches_the_five_review_classes.py::test_a_fixture_named_like_a_verdict_is_still_shipped_evidence` | control: the same name in a data directory is still the defect, so the narrowing to evidence directories did not go too far |
| `tests/test_the_land_stage_catches_the_five_review_classes.py::test_a_waiver_line_that_gives_no_reason_waives_nothing` | control: naming a finding without a reason is not a decision |
| `tests/test_the_land_stage_catches_the_five_review_classes.py::test_the_spellings_pool_is_the_bundles_own_tests` | pins the finding's text (which spellings are missing), not a before/after difference |

## Each class, planted

Run through `landcheck.run` on a planted repository (the fixture of
`tests/test_the_harness_runs_the_landers_self_check.py`, real pytest behind
the cage seam). A defect per class, and bundles that must not be held:

| bundle | review-class findings |
|---|---|
| shipped `tests/fixtures/gate_verdict.json` | shipped evidence: **found** |
| added test that imports only `json`, product module changed | untouched test: **found** |
| PR body "1200 passed", no test run in the record | unsupported claim: **found** |
| `refused()` deciding by `startswith('rm ')`, test names no spelling | text-only decision: **found** |
| fail-open handler planted in `delfin/agent/safe_git.py` | the census suite on `INVARIANT_SUITES` turns red (2 cases) |
| docs only | none |
| tests only | none |
| deletion only | none |
| a product tree outside `delfin/` (`pkg/core.py` and its test) | none |
| product change with a consuming test | none |

Docs-only and deletion-only bundles still get main's existing "the duty
measured nothing" finding in a planted tree with no invariant suite; that is
main's explicit rule (F1), not one of these classes.

Mutation, in a separate worktree, eight load-bearing lines, each against the
four files of this package:

| mutant | result |
|---|---|
| waiver without an exact anchor (`if hit:`) | killed |
| untouched test always "reaches" | killed |
| evidence name test negated | killed |
| claims ignore the count | killed |
| spellings threshold `>= 0` | killed |
| base refusal switched off | killed |
| `ok` ignores the findings | killed |
| negation window 3 -> 300 words | killed (survived before `ff613b6ba`) |

## Suites run, with their controls

One serial run on `ff613b6ba` (no xdist, `-p no:randomly`) of every test
file that imports `landcheck`, `land` or `cli_swarm`, or drives the land test
through the CLI or the stage's record, plus the named repo-wide suites:

| selection | files | result |
|---|---|---|
| consuming files + `tests/test_the_unmounted_ledger_points_at_live_code.py`, `tests/test_no_personal_data_is_committed.py`, `tests/test_no_secrets_are_committed.py`, `tests/test_the_control_connectivity_map_is_current.py` | 84 | 1247 passed, 1 xfailed, 0 failed |
| `ruff check delfin/ tests/ --select F821,F811,F601,F402,F823` | -- | All checks passed |

Nothing was red, so no failure needed a control on `origin/main`. The
red-before controls for this round's tests are the table under "The fixes
of this round": each was run on commit `39ebfd3c7` (current main merged, no fix yet).

## Prior art

| existing definition | reused? | why |
|---|---|---|
| `tests/test_no_silent_fail_open_in_a_security_module.py` | yes, as an `INVARIANT_SUITES` entry | the land stage's own `fail_open_handlers` was a weaker whole-file copy that held 5 of the last 6 merged bundles |
| `tests/test_a_test_is_bound_to_delfin_not_to_a_machine.py` | yes, as an `INVARIANT_SUITES` entry | `_machine_reads`/`_pinned` duplicated it with a substring match |
| `landcheck.refresh_base`, `check_base`, `operator_repo` | yes, wrapped once as `resolve_base` | both duties share one validation; no new git call |
| `land._realrun_rows` | yes | the real-run half of `unsupported_claims` reads the gate's own recorded rows |
| `member_files.read_text`, `quality.rev_blobs`, `land._is_test_module` | yes | the added-lines walk, the replayed-tip read and evidence recognition extend what exists |
| `quality.export_rev` vs `quality.rev_blobs` | not a copy | `rev_blobs` is the parser `export_rev` now calls; nothing in it writes a file |
| `landcheck.not_red_reasons` | shape reused by `waived` | the same "name it, then a reason" line; `waived` adds the scope and the exact anchor |

## Not resolved

- **The rework base counts main's changes as the bundle's.** The land test
  measures against `origin/land/w186` with a three-dot diff; main's
  `tests/conftest.py` hunk and three of main's added tests
  (`tests/test_a_role_spec_admits_a_tool_by_name_only.py`,
  `tests/test_every_pointer_in_the_foundation_evidence_names_its_symbol.py`,
  `tests/fixtures/results_overview/stand_in_run.py`) are therefore findings
  of this bundle, though none is in `git diff origin/main...HEAD`. The fix is
  in how the rework base is cut (from current main), or in excluding paths
  whose content at the tip equals the operator's main -- resolved in the
  operator's repository, never the member's. Not done here: it changes what
  every landing measures and needs its own review.
- **The host-binding ratchet covers skip conditions only.** It does not see a
  test that reads or writes the real HOME; that stays with main's conftest
  isolation and `tests/test_the_suite_does_not_write_into_the_real_home.py`,
  which this branch does not put on `INVARIANT_SUITES`. A stale generated doc
  (the connectivity map) is likewise not one of these classes.
- **Two lander scripts are named like verdicts.** `scratch/zz_gate_check.py`
  and `scratch/zz_reason_verdict.py` match `VERDICT_NAME`; nothing reads
  them, and once this branch's gate is the one running, the evidence class
  will name them until they are dropped or waived.
- **Forge-made merge commits** (committer `noreply@github.com`) entered with
  main and are in `origin/land/w186..HEAD`; `land.signers_refusal` scans that
  range with no exemption for commits already upstream. Same root cause as the
  first item.
- **The full suite is CI's.** Only the consuming selection below ran here.
