# PACKAGE tls — every tool works through the real dispatch, measured per tool

Branch `wave/w219/tls-a1`. Base for every control below:
`origin/main` = `3d23066c7`, merged into the branch twice while the package ran
(`f787aa3c1` → `fc65181e0` → `3d23066c7`). Finished tree measured here: the branch's single commit on top of that base.
Diff against `origin/main` is three files:

```
delfin/agent/worktree.py                              |  55 ++++
scratch/PR.md                                         | 172 +++++++
tests/test_every_tool_answers_through_the_dispatch.py | 362 ++++++++++
3 files changed, 589 insertions(+)
```

## Prediction, written BEFORE measuring

| # | Claim | Predicted | Measured |
|---|-------|-----------|----------|
| 1 | Advertised surface size | 96–100 | **98** (`advertisable_tools(catalogue, ToolSurfaceContext())`) |
| 2 | Names the dispatch does not know | 0 | **0** — `execute(name, {})` on all 98 names, no "Unknown tool" answer |
| 3 | Never-called tools in the suite | ≥55 | **41** have no literal dispatch call site in `tests/` |
| 4 | Real defects among them | 1–3 | **1** real (`enter_worktree`); the rest were correct refusals of my own wrong arguments |
| 5 | Exercisable offline | ≥60 of 98 | **85 accounted** (51 exercised + 34 named with the resource they need), 13 measured by hand |

The gap that mattered was #4. I expected the office/document family to hide the
defect, and it was clean end to end (spreadsheet → PDF merge → split → docx
template → series, each file read back and compared). The defect was one line
further out, in the worktree tools.

## The defect, and the fix

`enter_worktree` with `branch_prefix: "probe/"` — an ordinary way to write a
prefix when the tool joins the halves itself, and the schema says only
`"type": "string"` — built `probe//<suffix>` and git refused it:

```
fatal: 'probe//33e23781' is not a valid branch name
```

`_valid_ref` guarded `base_ref` on the line above and nothing guarded the
prefix, so the model was taught git's ref grammar on a name it never wrote,
*after* the worktree lock had been taken.

Fix, `delfin/agent/worktree.py`: one new `_branch_prefix()` normalizes what the
caller meant (trailing/repeated separators, padding spaces) and then applies the
`_valid_ref` the `base_ref` path already uses, plus an explicit `..` refusal. It
runs *before* the parent directory, the lock and the branch, so a bad prefix
cannot leave anything behind. Rejected: a second implementation of git's ref
grammar in this module — git is the authority and the call already reaches it.

## Decision table

| Item | Decision | Commit | Reason |
|---|---|---|---|
| `enter_worktree` prefix | **fixed** | this commit | `probe/` produced `probe//suffix`; git refused it after the lock was taken |
| Smoke suite + ratchet | added | this commit | surface taken from `advertisable_tools`, never a typed list |
| `apply_patch` | exercised | this commit | refused before a read, applied after — the gate sits downstream of the schema |
| `notebook_read` / `notebook_edit` | exercised | this commit | cell insert read back |
| `enter_worktree` / `exit_worktree` | exercised | this commit | round trip; branch and path checked against git itself |
| 51 other tools | exercised | — | each verified by grep for a literal `execute()`/`_dispatch()` call site in `tests/` |
| 34 tools | **not exercisable offline** | — | each names the missing resource (service, credential, host binary); never "hard to test" |
| 13 tools | measured by hand only | — | they answered correctly, but no test drives them yet — named in `_MEASURED_BUT_NOT_YET_A_TEST` |

The accounting closes on the product surface exactly: 51 + 34 + 13 = **98**.
Nothing is in two sets (`test_the_three_sets_do_not_overlap`) and nothing is in
a set the product has dropped (`test_the_accounting_names_no_tool_the_product_dropped`).

## Tests, red on the base and green after

```
# base — a marked copy of origin/main, this test file copied in
# (scratch/basemain, BASE_REV.txt = 3d23066c7648208d907413150351a71a7d034ab1;
#  fix absent: grep -c _branch_prefix delfin/agent/worktree.py -> 0)
$ python -m pytest tests/test_every_tool_answers_through_the_dispatch.py -q
1 failed, 7 passed
FAILED ...::test_a_branch_prefix_with_a_trailing_slash_still_enters_a_worktree
  AssertionError: {'error': "git worktree add --quiet -b probe//33e23781 ... failed:
  fatal: 'probe//33e23781' is not a valid branch name"}

# branch — finished tree, the branch's commit
$ python -m pytest tests/test_every_tool_answers_through_the_dispatch.py -q
8 passed
```

The one red on the base is exactly the defect the commit claims. Its control,
`test_a_prefix_git_would_refuse_is_refused_before_anything_is_created`, passes on
**both** sides — it asserts the fail-closed behaviour, which was already right
for a prefix git cannot use at all.

**The ratchet was shown able to fail, not assumed to work.** Removing three
names from their sets on the finished file:

```
MUTATED: removed web_search, merge_pdfs, notebook_read from one set each
$ python -m pytest tests/test_every_tool_answers_through_the_dispatch.py -q
FAILED ...::test_every_advertised_tool_is_exercised_or_named_with_its_reason
1 failed, 7 passed
```

Restored with `git checkout HEAD -- <the file>`; `git diff --stat HEAD` empty
afterwards and the file back to `8 passed`.

## Suites run, on the finished tree

| Suite | Result |
|---|---|
| `tests/test_every_tool_answers_through_the_dispatch.py` | **8 passed** |
| its base control (above) | **1 failed, 7 passed** — the named defect |
| consuming suites: all **20** files `git grep -l` finds importing `delfin.agent.worktree` | 259 passed, **1 failed** |
| …that one (`test_a_failure_needs_a_control.py::test_the_control_answers_the_question`) on the **base** | **fails identically** — `assert 'ZeroDivisionError' in ''`, same `1 failed, 19 passed`; pre-existing |
| invariant suites, batch 1: `test_pc1_invariant_selection`, `test_sa0_invariants`, `test_sa0_adversarial_invariants`, `test_solo_agent_safety_invariants`, `test_the_lander_always_runs_the_invariant_suites`, `test_tool_schema_budget`, `test_the_tool_surface_is_exercised`, `test_a_session_can_narrow_its_own_tool_surface`, `test_the_quality_report_names_an_unreachable_and_a_dead_name` | 205 passed, 6 skipped, **1 failed** |
| invariant suites, batch 2: `test_the_unmounted_ledger_points_at_live_code`, `test_the_suite_leaves_no_scratch_behind`, `test_skip_names_every_precondition`, `test_no_secrets_are_committed`, `test_a_pull_request_carries_no_agent_trailer_and_no_personal_path`, `test_the_tool_catalogue_is_the_same_after_the_move`, `test_every_capability_has_a_caller` | **86 passed** |
| …the one failure in batch 1 (`test_a_fetched_page_arrives_as_text_inside_the_fence`) on the **base** | **fails identically** — `DNS lookup failed: [Errno -3]` reaching `example.com`; network-bound |

Lint, CI's gated selection:

```
$ ruff check delfin/agent/worktree.py tests/test_every_tool_answers_through_the_dispatch.py \
    --select F821,F811,F601,F402,F823
All checks passed!
```

## What I did NOT do

- **Did not run the whole of `tests/`.** That is the honest statement. A
  single-process full run was killed at the memory cap
  (`max_rss_mb 65873.6`, limit 32768) and the background-job slots were held by
  other arms on this host for the whole session, so a sharded full run was not
  available either. What ran is named in the table above, including every suite
  that imports the changed module and the invariant suites.
- **Did not turn the 13 hand-measured tools into tests.** They are named in
  `_MEASURED_BUT_NOT_YET_A_TEST` so the gap is visible instead of implied.
- **Did not touch** `delfin/manta/**`, `delfin/weddell/**`, or any MANTA/WEDDELL
  workflow.
- **Did not edit any protected module** (`api_client.py`, `engine.py`,
  `tab_agent.py`, `sandbox.py`, …), so no `scratch/<module>.patch` was needed.

## Changes to test configuration

**None.** No `conftest.py` at any depth, no `pytest.ini`, `setup.cfg`, `tox.ini`
or `pyproject.toml` pytest section was touched. The measurement probe
(`scratch/tls_dispatch_probe.py`) is loaded with `-p` from `PYTHONPATH` and never
installed; it is not part of the suite. It is deliberately a separate plugin from
`.github/ci/shard_plugin.py`: that one acts only under `--shard` and must stay
free of measurement side effects on the CI path.

## Probe for the integrator

A real run that reaches this change, for `scratch/realrun.json`:

```json
{"name": "tls-worktree-prefix",
 "prompt": "Enter a temporary worktree on a fresh branch with branch prefix 'scratch/', write a file in it, then exit it and report the branch name.",
 "workspace": "a fresh git repository with one commit",
 "expected_difference": "on the base the enter_worktree call answers {\"error\": \"git worktree add ... fatal: 'scratch//<suffix>' is not a valid branch name\"}; on this branch it answers status ok with branch 'scratch/<suffix>', and exit_worktree removes it.",
 "reaches": ["delfin/agent/worktree.py"]}
```

The land gate should run `tests/test_every_tool_answers_through_the_dispatch.py`
on the base (it fails there, on the named defect) and on this branch (it passes).

## Where to resume

1. Turn `_MEASURED_BUT_NOT_YET_A_TEST` (13 names) into dispatch-level tests —
   `remember`, `forget`, `cron_create`, `schedule_wakeup`, `orca_check_input`,
   `workflow_candidates`, `skill_share`, `find_definition`, `find_references`,
   `project_introspect`, `check_environment`, `task_adopt`, `orca_explain` all
   answered correctly when driven by hand.
2. Fold `test_the_tool_surface_is_exercised.py`'s exclusion list into this file's
   three sets. Its entries `undo_changes` and `skill` name test files that do not
   dispatch them (`test_change_journal.py` has no `undo_changes` call site) — the
   same drift this ratchet exists to catch.
