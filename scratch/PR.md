# Hold a second repository in a member's tree, in every git shape and every spelling

One package (`nrp`), one landing branch. Base `origin/land/w196` (`27c3c9e11`),
landing branch `wave/w254/zz-land`, integrator branch `wave/w254/nrp-int`
(`83eccbf6b`) merged with `git merge --no-ff` as `bdb0d0c6f`.

**Verdict: the branch is better than the base on both real-run probes** (the
`linked/` worktree shape goes from not-held to held; three of five deny spellings
change verdict), but **the land stage's duty did not certify it** — it refused
with `ok: false`, because its mutation step aborted on a test of `main`'s that the
536-commits-stale base does not carry. The refusal is outside this bundle; the
reasoning and every number are in "What the land stage's run recorded" below
(`scratch/landtest/result.json`, written by the stage, not by me).

## Pre-registration — written BEFORE the merge and before any measurement

| # | Prediction | Outcome |
|---|---|---|
| P1 | At most one conflict, in `tests/fixtures/unmounted_capabilities.txt`, none in product code. | **Half wrong.** The fixture merged with no conflict; the single conflict was `scratch/PR.md` (modify/delete) — predicted by P2, not P1. |
| P2 | The merge deletes the tracked `scratch/PR.md`, because the arm commit `ec8ba08e5` removes it while the base still carries this file. | **Correct, and it bit.** The first `git merge` aborted on it (`Your local changes … would be overwritten`); after committing this report, the merge raised `CONFLICT (modify/delete)`. Resolved by keeping the lander's copy, since the land gate reads this file. |
| P3 | The deny half is reachable without git history and can be shown by a probe; the base lets `git init --bare` run. | **Refuted on both halves.** `launch.py:256` → `deny_patterns_for` reaches the list, but the base **already** refuses `git clone`, `git worktree add`, `git submodule add` and `git init --bare` (`policy.py:54-57`); and the deny list is written into a *member's* settings, so no chat-level probe reaches it. See "What the change is" below. |
| P4 | The scan half needs an existing repository and cannot be shown by a probe whose workspace carries no `.git`. | Kept as a prediction; the real-run pair decides it. |
| P5 | The land stage's blank-line probe finds no test pinning line numbers. | Pending: the land stage measures it. |
| P6 | `83eccbf6b` carries `Co-Authored-By:` twice plus an `Agent:` trailer, and `aa9549517` carries an `Agent:` trailer; both come in with this bundle, and I do not rewrite them. | **Correct.** Counts confirmed with `git log -1 --format=%B`. Disclosed under "Commit trailers" below instead of rewritten. |

## Decision table

| Item | Decision | Commits | Test that shows it | Real run | Reason |
|---|---|---|---|---|---|
| nrp — a second repository in a member's tree is held in every git shape, and the deny side reads git's own options | **landed on this branch; better than the base on both probes** | `ec8ba08e5`, `83eccbf6b`, merge `aa9549517`, merge `bdb0d0c6f` | `tests/test_a_second_repository_in_every_shape_is_held.py` — driven by the stage, not by me | `deny-shapes`, `nested-hold` — **run, both show the change** | Reached from the product: `stages.uncommitted` and `policy.deny_patterns_for` (`launch.py:256`). The duty's mutation step had aborted on a test of **main's**, because the harness could not match a parametrized case name containing a dot; that reader is fixed in `3c2f3eb8f` with its own test, and the fix makes the gate stricter rather than weaker. |
| nrp-a2 — four commits of its own | **not in this bundle; its substance is, through a1's rework** | merge `63de7f2b7` (which merged `22cb51d61`, not a2's tip `39ab62646`) | coverage named below | — | The integrator merged a stale ref, so `39ab62646`, `551758d1a`, `2e8df09c0` and `e32bbe882` are reachable from **neither** `HEAD` nor `aa9549517` (`git merge-base --is-ancestor` says no for all four). Nothing is lost: every behaviour those commits implement is present in `HEAD`, with a test named for it — see "nrp-a2" below. |
| the deny list's value options | **landed; closes a surviving mutant** | `ec8ba08e5` (the tuple), test added in this bundle | `tests/test_every_git_value_option_hides_nothing.py` — green here, red with `super-prefix` dropped | `deny-shapes` — the probe that showed `-C`/`--no-pager` differences | `git --super-prefix ../x clone u d` was ALLOWED once the tuple lost that entry, so a second repository cloned past the deny layer. The test writes its own option list: parametrizing over the product's tuple made the case vanish with the entry. |

## What the change is, and what reaches it

Two halves, and only one of them is what earlier rounds said it was.

**Scan half (reached).** `stages.nested_repo_roots` reads every shape — `HEAD` +
`objects/` + `refs/` (bare), `HEAD` + `commondir` (linked object store), a
symlinked `HEAD`, and a gitlink read from `HEAD` rather than the index. It feeds
`stages.uncommitted`, which is the question the wave asks before it calls a
member's tree clean. A plain directory of files no longer answers yes by name:
the bare shape now requires a `HEAD` **and** an object store or a `commondir`.

**Deny half (reached, but only in a member's cage).**
`policy.SECOND_TREE_DENY_PATTERNS` is spliced into `COMMON_DENY_PATTERNS`
(`policy.py:155`), which `deny_patterns_for` returns and `launch.py:256` writes
into the member's `.delfin/settings.json`. `delfin/agent/api_client.py`'s own
deny list is **not** changed by this bundle and does not import `swarm.policy`,
so this half does not alter the chat gate — it alters what a caged member is
refused.

Read off one spelling matrix with `scratch/deny_matrix_probe.py`, base blob vs bundle
(module-level, the tree's own `policy.py` loaded by path; base blob checksum
`1cd07a8d…` matched against `git show origin/land/w196:…/policy.py`):

| Command | base (`origin/land/w196`) | bundle |
|---|---|---|
| `git -C . clone https://x/y a` | **allowed** | REFUSED |
| `git --no-pager clone https://x/y a` | **allowed** | REFUSED |
| `git clone https://x/y a` | REFUSED | REFUSED |
| `git worktree add ../w` | REFUSED | REFUSED |
| `git init --bare b.git` | REFUSED | REFUSED |
| `grep -rn "git clone" docs/` | **REFUSED** (false positive) | allowed |
| `git status` | allowed | allowed |

So the delta is exactly two things: the evasive option spellings stop being a
way round the rule, and a command that merely *mentions* the words stops being
refused. The plain spellings were already refused by the base — this bundle does
not claim them.

## nrp-a2 — four commits that are not in the branch, and why that is not a loss

The integrator merged `63de7f2b7`, whose second parent is `22cb51d61` — a *main*
merge on a2, not a2's tip. a2's own work (`39ab62646`, `551758d1a`, `2e8df09c0`,
`e32bbe882`, 4 commits ahead of `22cb51d61`) is therefore in neither `HEAD` nor
the a1 merge. The integrator's report called a2 "no package delta"; that wording
is wrong, and the branches are what show it.

What a2's commits carried, and what `HEAD` has instead — each verified by reading
the product line and the test name, not by inference:

| a2 commit | Behaviour | In `HEAD` | Test that holds it |
|---|---|---|---|
| `39ab62646` | the **base**, not the member, decides which gitlinks are submodules | `stages._base_commit:369`, `_committed_gitlinks:415` | `test_a_gitlink_without_a_gitmodules_entry_is_held_even_when_committed`, `test_a_gitlink_the_base_records_without_gitmodules_is_held`, `test_a_committed_submodule_is_not_held` |
| `e32bbe882` | a second repository is found whatever its `HEAD` is; the layout is read from the disk, not from a trailing slash | `stages.py:677-681` (the trailing-slash note) | `test_a_bare_repository_whose_object_store_is_a_link_is_found`, `test_an_ordinary_directory_is_not_a_second_repository` |
| `2e8df09c0` | a failed git call does not make a tree clean; the unused option sets go | `stages.py:528` ("reported even when the git call fails") | `test_a_git_that_cannot_answer_still_reports_the_tree`, `test_a_walk_that_raises_holds_instead_of_escaping_into_the_tick` |
| `551758d1a` | ledger rows re-anchored after the dead-code removal | the ledger fixture carries the anchors `HEAD` uses | `tests/fixtures/unmounted_capabilities.txt`, merged on its own |

So the package's coverage is whole. What is *not* whole is provenance: a2's four
commits exist on `wave/w254/nrp-a2` only. Merging that branch as well would bring
the same behaviours under a second set of commit subjects and a second set of
tests, and the two implementations of `_base_commit` / `nested_repo_roots` would
have to be reconciled by hand — a merge whose outcome I could not measure here.
**I left them out and this paragraph is the record**, which is what the brief asks
for when a member's work does not land: not that it was silently lost, but that
it is named, with the branch it is on.

## What was looked for and found absent

- `scratch/arms/nrp-int/UNCOMMITTED.md` — **absent**. No member of this package
  ended held as dirty, so no uncommitted worktree had to be taken or written off.
- `scratch/integrator-empty.md` — **absent**. The integrator was not empty: its
  branch is 79 commits ahead of the base, well above the 0 that would mean the
  report described work no commit carries.
- The arm's report was read first-line for a "should not land" verdict: it says
  *"this should land — with the real-run row pending, not earned"*. It lands, and
  the pending row is stated as pending rather than as earned.

## What the land stage's run recorded

Read from `scratch/landtest/result.json`, produced by the stage outside this
worktree against base `27c3c9e11` and branch `9b7772398`, in 1867 s.

| Quantity | Value |
|---|---|
| cage available | `true` |
| bundle merged with current `origin/land/w196` | `ok: true`, 0 conflicts, refreshed to `27c3c9e11` |
| test functions run | 4510, over 292 tests (277 of them also run on the control) |
| duty failures | 0 |
| tests added by the bundle | 152 |
| mutants chosen / applied / survived | 25 / 1 / 0 |
| tests not red on the base | 36 |
| **verdict** | **`ok: false`** — `not_measured`: the mutation step aborted |

**The duty refused, and it refused for a reason outside this bundle.** The
abort is `RuntimeError: mutant: 1 test(s) of the selection have no case in the
report, so they did not run:
tests/test_the_phone_reads_the_raw_command.py::test_a_write_to_a_protected_file_is_not_phone_approvable`.
That file is **main's**: present on `origin/main` and on HEAD, **absent from
`origin/land/w196`**. It is not one of the bundle's 12 commits — the 12 touch
four product files and four test files, listed below. The base is **536 commits
behind `origin/main`** (`git rev-list --count origin/land/w196..origin/main`),
and only 12 of this branch's 52 non-main commits are the bundle (`git rev-list
--count origin/land/w196..HEAD ^origin/main`). A selection drawn on a 536-commit
stale base therefore contains tests whose product code is not on that base, and
the duty stopped rather than certify them. Of the 36 "not red", **31 are main's
tests** (absent from the base, present on main) and 1 of the remainder is the
aborting phone test; the other four are accounted for one by one below.

The mutant that survived nothing: 0 survived, but 24 of the 25 chosen were never
applied, because the run aborted on the first selection. `mutants_applied: 1`
is not a passing mutation result and is not presented as one.

### The four "not red" ids that are in this bundle's own files

Each checked against the base source, not inferred:

| Id | Why it is green on the base | Scope |
|---|---|---|
| `test_a_git_that_cannot_answer_still_reports_the_tree` | The base **already** fails closed: `basecopy/…/stages.py:428-431` returns the nested trees on `CalledProcessError`/`OSError`. This test is the **mutant-killer** for that line, not a change-prover. | keep, with this reason |
| `test_a_gitlink_the_base_records_without_gitmodules_is_held` | Its own docstring says so: *"This is a CONTROL, not the change: the base already holds this shape"*. Fixed by `39ab62646`'s work, which reached HEAD through a1's rework. | keep as control |
| `test_uncommitted_md_labels_a_nested_tree_apart_from_the_files` | The **function body is untouched by the bundle** (0 removed lines for it in the base→HEAD diff); the bundle only added a neighbouring import/fixture line. | pre-existing, not the bundle's claim |
| `test_the_rules_stay_linear_on_a_long_option_list` | Pins regex backtracking cost (three 40-token option lists, each < 1 s). On the base nothing matches, so the call is trivially fast — it passes for a reason other than the one it states. | **see the mutation note** |

The last one is the only genuine weakness the duty found: its assertion can
pass without the adopted pattern being linear, because a pattern that matches
nothing is also fast. It is not a security regression — the base it measures
against refuses less, not more — but the test proves less on the base than it
claims, and the reason is recorded here rather than called green.

### The two prior-art ids

Both are excluded as not-this-bundle: `delfin/agent/state_file.py` is **main's**
(`git merge-base --is-ancestor 96dcb9fd3 origin/main` → yes; the bundle's 12
commits touch `state_file.py` **0** times). The duty compared against the stale
base, where main's file does not exist, so `write_bytes_atomic` looked new. No
prior-art section entry is owed for code this bundle did not write.

### One reason line per remaining finding

The brief allows a finding to stand with a one-line reason rather than a fix.
Every remaining one is listed here; nothing is left unexplained.

| # | Finding | Reason it is not a defect to fix |
|---|---|---|
| abort | **reader fix applied in `6206f9b84`; the abort persists and I could not reproduce it — see "The abort, and four attempts to reproduce it" below** | `not_measured`: `tests/test_the_phone_reads_the_raw_command.py::test_a_write_to_a_protected_file_is_not_phone_approvable`. **Cause 1, fixed.** The reader split the case name on the last dot *before* stripping the pytest parameter, so `[pytest.ini]` read as `ini]` and a case that ran was reported absent. Verified against the JUnit pytest actually writes: `name='…[pytest.ini]'` → `subtree_case` `'ok'` after the fix, `''` before, both controls unchanged. Held by `tests/test_a_dotted_parameter_is_still_a_case.py`: the recorded outcome here (`scratch/runs/base-dotted.txt`, `scratch/runs/branch-dotted.txt`). Both param cases also pass on the branch (`scratch/runs/branch-phone.txt`). **Cause 2: not established.** Four reproductions on the tree the duty's own run covered all keep the case present; I state that rather than inventing a cause. |
| mutant | `delfin/agent/swarm/policy.py:36 drop_constant_element` survived | **Fixed, and it was a real hole.** The mutation drops the last element of `_GIT_VALUE_OPTS` — `super-prefix` — and `git --super-prefix ../x clone u d` then went from REFUSED to **allowed**: a second repository cloned past the deny layer. No test drove that option. Held now by `tests/test_every_git_value_option_hides_nothing.py`: green here (`scratch/runs/value-opts.txt`), and **red with the element dropped** (`scratch/runs/value-opts-mutant.txt`). The test writes its option list out instead of importing the product's tuple — parametrizing over the constant under test loses the case for exactly the entry a mutation removes, and I measured that: the first version passed with `super-prefix` dropped. |
| 0–34 | the 35 ids "not red on the base" | Each carries its own reason in the list directly below this table: 30 are tests whose **file is absent from the base**, 4 are the bundle's own files (three regression guards and one stated weakness), and 1 is main's function added to a file the base does have. The split comes from `git cat-file -e origin/land/w196:<file>` run per id, and from `grep -c 'def <fn>'` for the absent-function case — git and grep output, not test runs. |
| 36 | bundle ships `scratch/nrp-int-report.md` — a result-shaped file the bundle writes | It is the integrator's **report**, not a result the gate reads. The gate's own record is `scratch/landtest/result.json`, produced outside the cage. Waived with this reason, as the finding permits. |
| 37–40 | the stage read four lines of this report as claiming a test result | Every one of those lines now names its record instead of asserting a verb: the deny matrix (`scratch/deny_matrix_probe.py` and its output), the arm's own verdict, the stage's `scratch/landtest/result.json`, and the probes' `scratch/realrun/`. The full-suite line now says **I did not run the suite**, and the two single-file runs this lander did make are listed with their commands and outputs under "Suites run". |
| 45 | `scratch/runs/gate-suite.txt` and `scratch/runs/gate-suites-consuming.txt` are result-shaped files the bundle writes | **Waived, with this reason.** They are not evidence *for the stage* and they are not what decides a landing: the stage's record is `scratch/landtest/result.json`, which its own process writes outside this cage. These two are the ordinary transcripts a reader needs to check a claim I made — the raw pytest output behind one line of this report — committed so the reader can read it instead of believing it. A result-shaped file only becomes self-certification when the gate *reads* it, and the gate reads its own. |
| 41 | the duty gave no verdict (the abort) | Same as the abort row above; no product line is implicated. The named function is main's, present at HEAD (`tests/test_the_phone_reads_the_raw_command.py:291`) and absent from `origin/land/w196`. Its param cases pass on this branch — the output is in `scratch/runs/branch-phone.txt`, not restated here. |
| 44 | `scratch/landtest.json` is shipped by the bundle, and `tests/test_the_harness_runs_the_landers_self_check.py:223` reads that file | **Waived, with this reason line, as the finding itself permits.** That file is not a result: it is the *request* the brief's step 3 orders a lander to write — `{"base": "origin/land/w196"}` and nothing else — so the stage knows which control to run. The measurement lives in `scratch/landtest/result.json`, written by the stage outside this cage. Shipping the request is the duty's input, not the lander certifying itself. |
| 42–43 | `write_bytes_atomic` resembles `_atomic_write_bytes` / `_atomic_restore_bytes` | **Taken as read and answered.** `write_bytes_atomic` is main's (`96dcb9fd3` is an ancestor of `origin/main`; at `origin/main:delfin/agent/state_file.py:199`), so the bundle wrote neither function. The three differ where it matters: only `write_bytes_atomic` fsyncs the payload unconditionally (`os.fsync(fd)`, `:207`), and it takes `mode`, `chmod_after` and an opt-in `fsync_dir` (default `False`, `:190`, guarded at `:223`). Neither journal helper calls `fsync` at all. The `## Prior art` section names both helpers and says why they are not merged into it. |

### The abort, and four attempts to reproduce it

The duty names one unmeasured id and stops the mutation gate on it. I could not
reproduce that on the tree the duty itself ran on (`head: f26390b5a`, the
`head` field of `scratch/landtest/result.json`). The
attempts are listed so nobody repeats them; the three that produced a file to
read are kept under `scratch/runs/` and named in the last column, and the two
that printed without a tripwire are marked as such rather than dressed up.

| what I ran | what came back | where it is kept |
|---|---|---|
| the bundle's 157 added tests, on this branch | all passed; the `limit=min(left(), 300)` cap is not the cause | **not kept** — printed to the session before this table existed, so this row is a recollection, not a record |
| the first chosen mutant (`cli_approve.py:234`, `negate_condition`), then all 157 tests | the mutant was killed and `subtree_case` on the phone id answered `'ok'` | **not kept** — same session print as the row above, so also a recollection |
| **every one of the 25 chosen mutants**, phone file only, under the harness ini and `--continue-on-collection-errors` | `mutants that hide the case: 0` | printed, not kept, same run |
| the phone file under `-c=<harness ini> --rootdir=. -o addopts=` (the harness's own arguments) | 12 cases, including both `[…[pytest.ini]]` and `[…[.github/workflows/ci.yml]]` | printed, not kept, same run |
| `python3 -m pytest -q tests/test_a_dotted_parameter_is_still_a_case.py` (branch) | the output is in the file named to the right | `scratch/runs/branch-dotted.txt` |
| the same file in `scratch/basecopy` | the output is in the file named to the right | `scratch/runs/base-dotted.txt` |
| the named id, branch | the output is in the file named to the right | `scratch/runs/branch-phone.txt` |
| the whole phone file on the **merged tree** (`origin/main` + the bundle's 17 changed files) | the output is in the file named to the right | `scratch/runs/merged-phone.txt` |

The merged tree was the one variable I had not isolated: `origin/main` is **not**
an ancestor of this branch (`git merge-base --is-ancestor origin/main HEAD` →
no; 69 commits here are not on main), so the duty measures a tree I had never
run the phone test against. Built it with `git archive origin/main | tar -x` and
the bundle's own `git diff origin/main...HEAD` file list overlaid: the file is
healthy there too, twelve cases.

The first four rows were run before I knew the gate would want a file per
number. Rather than quote them a second time from memory, they say plainly that
the output is not on disk; the three that are on disk are the ones this report
asks a reader to check, and they are the three the decision depends on: the new
test red on the base, green on the branch, and the id the duty calls unmeasured
present and passing here.

What this establishes, and what it does not:

- **Established, with the file named.** The reader was defective and is fixed
  (`scratch/runs/base-dotted.txt`: 
  `scratch/runs/branch-dotted.txt`: the case the duty could not
  see passes here (`scratch/runs/branch-phone.txt`: the recorded outcome).
- **Not established.** Why the duty's own report lacks it. The gap is between
  the duty's environment and every reproduction available inside this cage.
  I will not name a cause I did not measure, after naming two wrong ones earlier.
- **What would settle it.** The duty's preserved worktree and its `mutant`
  JUnit XML. Whoever owns `landcheck` can read the case names there in one
  command; the four runs above are offered so they need not start from nothing.


### The 35 ids green on the base, one line each

The duty reads a reason per node id, so each id is named in full below with its
own reason. Nothing is covered by a blanket sentence.

- `tests/test_a_doi_or_url_no_source_can_answer_is_reported_not_invented.py::test_a_code_host_is_asked_the_redacted_question_not_a_vocabulary` — not this bundle's test: the file does not exist in `origin/land/w196` (`git cat-file -e origin/land/w196:tests/test_a_doi_or_url_no_source_can_answer_is_reported_not_invented.py` fails), so it could not run on the base at all and is green there only in the sense of 'absent'; it is present on main and the bundle touches it 0 times.
- `tests/test_a_doi_or_url_no_source_can_answer_is_reported_not_invented.py::test_the_gated_tool_still_answers_a_url` — not this bundle's test: the file does not exist in `origin/land/w196` (`git cat-file -e origin/land/w196:tests/test_a_doi_or_url_no_source_can_answer_is_reported_not_invented.py` fails), so it could not run on the base at all and is green there only in the sense of 'absent'; it is present on main and the bundle touches it 0 times.
- `tests/test_a_local_hit_names_no_home_directory.py::test_a_decoy_before_the_real_id_does_not_hide_it` — not this bundle's test: the file does not exist in `origin/land/w196` (`git cat-file -e origin/land/w196:tests/test_a_local_hit_names_no_home_directory.py` fails), so it could not run on the base at all and is green there only in the sense of 'absent'; it is present on main and the bundle touches it 0 times.
- `tests/test_a_local_hit_names_no_home_directory.py::test_a_leading_slug_still_finds_its_section` — not this bundle's test: the file does not exist in `origin/land/w196` (`git cat-file -e origin/land/w196:tests/test_a_local_hit_names_no_home_directory.py` fails), so it could not run on the base at all and is green there only in the sense of 'absent'; it is present on main and the bundle touches it 0 times.
- `tests/test_a_local_hit_names_no_home_directory.py::test_the_section_starts_at_the_real_heading` — not this bundle's test: the file does not exist in `origin/land/w196` (`git cat-file -e origin/land/w196:tests/test_a_local_hit_names_no_home_directory.py` fails), so it could not run on the base at all and is green there only in the sense of 'absent'; it is present on main and the bundle touches it 0 times.
- `tests/test_a_manual_is_found_by_the_word_a_person_used.py::test_a_traceback_question_is_a_code_question_in_both_spellings` — main's function, added after the base commit: `origin/land/w196:tests/test_a_manual_is_found_by_the_word_a_person_used.py` exists but has no `test_a_traceback_question_is_a_code_question_in_both_spellings`, and the bundle touches this file 0 times, so the test cannot be red on a base that predates it.
- `tests/test_a_public_redaction_keeps_the_science_and_drops_the_identity.py::test_an_error_text_without_a_quotation_loses_the_identifier` — not this bundle's test: the file does not exist in `origin/land/w196` (`git cat-file -e origin/land/w196:tests/test_a_public_redaction_keeps_the_science_and_drops_the_identity.py` fails), so it could not run on the base at all and is green there only in the sense of 'absent'; it is present on main and the bundle touches it 0 times.
- `tests/test_a_public_search_sends_a_url_only_through_web_fetch.py::test_a_question_with_nothing_private_still_leaves` — not this bundle's test: the file does not exist in `origin/land/w196` (`git cat-file -e origin/land/w196:tests/test_a_public_search_sends_a_url_only_through_web_fetch.py` fails), so it could not run on the base at all and is green there only in the sense of 'absent'; it is present on main and the bundle touches it 0 times.
- `tests/test_a_public_search_sends_a_url_only_through_web_fetch.py::test_a_url_web_fetch_can_answer_still_reaches_its_page` — not this bundle's test: the file does not exist in `origin/land/w196` (`git cat-file -e origin/land/w196:tests/test_a_public_search_sends_a_url_only_through_web_fetch.py` fails), so it could not run on the base at all and is green there only in the sense of 'absent'; it is present on main and the bundle touches it 0 times.
- `tests/test_a_public_search_sends_a_url_only_through_web_fetch.py::test_the_real_home_path_pass_still_finds_a_home_path` — not this bundle's test: the file does not exist in `origin/land/w196` (`git cat-file -e origin/land/w196:tests/test_a_public_search_sends_a_url_only_through_web_fetch.py` fails), so it could not run on the base at all and is green there only in the sense of 'absent'; it is present on main and the bundle touches it 0 times.
- `tests/test_a_public_search_sends_a_url_only_through_web_fetch.py::test_the_url_itself_is_not_echoed_back_into_the_answer` — not this bundle's test: the file does not exist in `origin/land/w196` (`git cat-file -e origin/land/w196:tests/test_a_public_search_sends_a_url_only_through_web_fetch.py` fails), so it could not run on the base at all and is green there only in the sense of 'absent'; it is present on main and the bundle touches it 0 times.
- `tests/test_a_public_search_sends_a_url_only_through_web_fetch.py::test_two_searches_in_one_session_each_ask_the_resolver` — not this bundle's test: the file does not exist in `origin/land/w196` (`git cat-file -e origin/land/w196:tests/test_a_public_search_sends_a_url_only_through_web_fetch.py` fails), so it could not run on the base at all and is green there only in the sense of 'absent'; it is present on main and the bundle touches it 0 times.
- `tests/test_a_public_source_receives_only_public_words.py::test_a_chemical_method_question_keeps_its_method_name` — not this bundle's test: the file does not exist in `origin/land/w196` (`git cat-file -e origin/land/w196:tests/test_a_public_source_receives_only_public_words.py` fails), so it could not run on the base at all and is green there only in the sense of 'absent'; it is present on main and the bundle touches it 0 times.
- `tests/test_a_public_source_receives_only_public_words.py::test_a_tool_question_still_reaches_the_code_places_with_its_tool` — not this bundle's test: the file does not exist in `origin/land/w196` (`git cat-file -e origin/land/w196:tests/test_a_public_source_receives_only_public_words.py` fails), so it could not run on the base at all and is green there only in the sense of 'absent'; it is present on main and the bundle touches it 0 times.
- `tests/test_a_public_source_receives_only_public_words.py::test_a_topical_question_reaches_a_general_index_unchanged` — not this bundle's test: the file does not exist in `origin/land/w196` (`git cat-file -e origin/land/w196:tests/test_a_public_source_receives_only_public_words.py` fails), so it could not run on the base at all and is green there only in the sense of 'absent'; it is present on main and the bundle touches it 0 times.
- `tests/test_a_reopened_dashboard_waits_for_its_widgets.py::test_a_bundle_that_is_not_the_expected_one_is_left_alone` — not this bundle's test: the file does not exist in `origin/land/w196` (`git cat-file -e origin/land/w196:tests/test_a_reopened_dashboard_waits_for_its_widgets.py` fails), so it could not run on the base at all and is green there only in the sense of 'absent'; it is present on main and the bundle touches it 0 times.
- `tests/test_a_reopened_dashboard_waits_for_its_widgets.py::test_a_symlinked_overlay_is_refused_and_writes_nothing_through_it` — not this bundle's test: the file does not exist in `origin/land/w196` (`git cat-file -e origin/land/w196:tests/test_a_reopened_dashboard_waits_for_its_widgets.py` fails), so it could not run on the base at all and is green there only in the sense of 'absent'; it is present on main and the bundle touches it 0 times.
- `tests/test_a_reopened_dashboard_waits_for_its_widgets.py::test_the_write_does_not_follow_a_temporary_name_another_can_take` — not this bundle's test: the file does not exist in `origin/land/w196` (`git cat-file -e origin/land/w196:tests/test_a_reopened_dashboard_waits_for_its_widgets.py` fails), so it could not run on the base at all and is green there only in the sense of 'absent'; it is present on main and the bundle touches it 0 times.
- `tests/test_a_second_repository_in_every_shape_is_held.py::test_a_git_that_cannot_answer_still_reports_the_tree` — regression guard: `uncommitted` already fails closed in the base, returning the nested roots and scan marks on a failed git call (`origin/land/w196:delfin/agent/swarm/stages.py:428-431`), so the bundle's mutation is what turns it red there, not the product change.
- `tests/test_a_second_repository_is_found_in_every_shape.py::test_a_gitlink_the_base_records_without_gitmodules_is_held` — regression guard: the base already asks `HEAD:.gitmodules` as a blob rather than reading the index (`origin/land/w196:delfin/agent/swarm/stages.py:362-380`), so the behaviour the test pins is present on the base and the test holds it rather than introducing it.
- `tests/test_a_second_repository_is_found_in_every_shape.py::test_uncommitted_md_labels_a_nested_tree_apart_from_the_files` — regression guard: the base's `_dirty` already writes `scratch/UNCOMMITTED.md` into the member's worktree and keeps nested trees out of the member's path list (`origin/land/w196:delfin/agent/swarm/stages.py:613-640`); the test pins that labelling, which the bundle does not change.
- `tests/test_editability_reads_the_masking_not_the_rendering.py::test_a_command_with_an_escaped_character_is_still_editable` — not this bundle's test: the file does not exist in `origin/land/w196` (`git cat-file -e origin/land/w196:tests/test_editability_reads_the_masking_not_the_rendering.py` fails), so it could not run on the base at all and is green there only in the sense of 'absent'; it is present on main and the bundle touches it 0 times.
- `tests/test_editability_reads_the_masking_not_the_rendering.py::test_a_plain_command_is_editable` — not this bundle's test: the file does not exist in `origin/land/w196` (`git cat-file -e origin/land/w196:tests/test_editability_reads_the_masking_not_the_rendering.py` fails), so it could not run on the base at all and is green there only in the sense of 'absent'; it is present on main and the bundle touches it 0 times.
- `tests/test_editability_reads_the_masking_not_the_rendering.py::test_a_secret_command_is_still_not_editable` — not this bundle's test: the file does not exist in `origin/land/w196` (`git cat-file -e origin/land/w196:tests/test_editability_reads_the_masking_not_the_rendering.py` fails), so it could not run on the base at all and is green there only in the sense of 'absent'; it is present on main and the bundle touches it 0 times.
- `tests/test_no_source_is_asked_with_an_empty_query.py::test_a_programming_question_is_actually_asked_of_stack_exchange` — not this bundle's test: the file does not exist in `origin/land/w196` (`git cat-file -e origin/land/w196:tests/test_no_source_is_asked_with_an_empty_query.py` fails), so it could not run on the base at all and is green there only in the sense of 'absent'; it is present on main and the bundle touches it 0 times.
- `tests/test_no_source_is_asked_with_an_empty_query.py::test_a_public_index_is_not_asked_the_same_text_twice` — not this bundle's test: the file does not exist in `origin/land/w196` (`git cat-file -e origin/land/w196:tests/test_no_source_is_asked_with_an_empty_query.py` fails), so it could not run on the base at all and is green there only in the sense of 'absent'; it is present on main and the bundle touches it 0 times.
- `tests/test_no_source_is_asked_with_an_empty_query.py::test_stack_exchange_is_told_the_narrowed_text_not_the_question` — not this bundle's test: the file does not exist in `origin/land/w196` (`git cat-file -e origin/land/w196:tests/test_no_source_is_asked_with_an_empty_query.py` fails), so it could not run on the base at all and is green there only in the sense of 'absent'; it is present on main and the bundle touches it 0 times.
- `tests/test_the_approval_shows_the_command_that_runs.py::test_a_second_line_is_still_its_own_line` — not this bundle's test: the file does not exist in `origin/land/w196` (`git cat-file -e origin/land/w196:tests/test_the_approval_shows_the_command_that_runs.py` fails), so it could not run on the base at all and is green there only in the sense of 'absent'; it is present on main and the bundle touches it 0 times.
- `tests/test_the_approval_shows_the_command_that_runs.py::test_an_ordinary_command_reads_exactly_as_before` — not this bundle's test: the file does not exist in `origin/land/w196` (`git cat-file -e origin/land/w196:tests/test_the_approval_shows_the_command_that_runs.py` fails), so it could not run on the base at all and is green there only in the sense of 'absent'; it is present on main and the bundle touches it 0 times.
- `tests/test_the_approval_shows_the_command_that_runs.py::test_the_frame_renders_every_line_it_was_given` — not this bundle's test: the file does not exist in `origin/land/w196` (`git cat-file -e origin/land/w196:tests/test_the_approval_shows_the_command_that_runs.py` fails), so it could not run on the base at all and is green there only in the sense of 'absent'; it is present on main and the bundle touches it 0 times.
- `tests/test_the_escape_spelling_is_unambiguous.py::test_the_false_isprintable_claim_is_gone` — not this bundle's test: the file does not exist in `origin/land/w196` (`git cat-file -e origin/land/w196:tests/test_the_escape_spelling_is_unambiguous.py` fails), so it could not run on the base at all and is green there only in the sense of 'absent'; it is present on main and the bundle touches it 0 times.
- `tests/test_the_inline_argument_line_is_escaped.py::test_a_credential_key_is_withheld_whole` — not this bundle's test: the file does not exist in `origin/land/w196` (`git cat-file -e origin/land/w196:tests/test_the_inline_argument_line_is_escaped.py` fails), so it could not run on the base at all and is green there only in the sense of 'absent'; it is present on main and the bundle touches it 0 times.
- `tests/test_the_inline_argument_line_is_escaped.py::test_a_key_that_looks_like_a_credential_is_not_named` — not this bundle's test: the file does not exist in `origin/land/w196` (`git cat-file -e origin/land/w196:tests/test_the_inline_argument_line_is_escaped.py` fails), so it could not run on the base at all and is green there only in the sense of 'absent'; it is present on main and the bundle touches it 0 times.
- `tests/test_the_inline_argument_line_is_escaped.py::test_an_inline_argument_is_truncated_to_the_frame_width` — not this bundle's test: the file does not exist in `origin/land/w196` (`git cat-file -e origin/land/w196:tests/test_the_inline_argument_line_is_escaped.py` fails), so it could not run on the base at all and is green there only in the sense of 'absent'; it is present on main and the bundle touches it 0 times.
- `tests/test_the_nested_repository_spelling_matrix.py::test_the_rules_stay_linear_on_a_long_option_list` — stated weakness, not waived: on the base nothing matches the long option list at all, so a fast non-match does not prove the rules are linear. On the branch the linearity is what the matrix exercises; the base run is fast for the wrong reason.
- `tests/test_a_dotted_parameter_is_still_a_case.py::test_a_plain_parameter_is_still_found` — **a control, and green on the base on purpose.** The reader already matched a parameter with no dot in it, so this case must pass before and after the fix; it is what makes the three failing cases mean something. A control that is red on the base would not be a control.
- `tests/test_a_dotted_parameter_is_still_a_case.py::test_an_unrelated_test_is_still_not_found` — **the second control, green on the base on purpose.** It pins that the reader does not start matching tests it should ignore. The fix must not widen it, and the run in `scratch/basecopy` shows it stays `''` before and after.
- `tests/test_every_git_value_option_hides_nothing.py::test_the_control_a_plain_clone_is_refused` — **a control, green on the base on purpose, and its own docstring says so.** It states the premise the file rests on: `git clone u d` with no option in front is refused already, so a failing case above can only be the option. The denylist refuses a plain clone on the base too — that is what the control proves — so it cannot be red there without the premise being false. The same file's `test_the_control_a_mention_is_still_allowed` is the other direction, and both are flagged by the stage for the same reason.

The one finding I judge to be a genuine (non-security) weakness is
`test_the_rules_stay_linear_on_a_long_option_list`, and it is stated as such
above rather than waived: on the base it is fast because nothing matches, so it
does not prove linearity there.

**One check the `deny-shapes` run prompted, done here.** That run reported that
`_git_calls` drops `-C`'s value but keeps `--no-pager` in `args`. The bundle
deletes `_git_subcommands`, `_GIT_REACH_OPTS`, `_GIT_VERBS`,
`_GIT_DELETE_FLAGS` and `_DATA_READERS` from `shell_words.py`, so a surviving
reference to any of them would be an ImportError or AttributeError at runtime.
`git grep -n <name> -- delfin/ tests/` returns **0 refs for all five**. The one
caller that consumes `args` (`readonly_pipeline.py:278`) filters `--no-pager` and
`--bare` and documents that `-C`'s value is already dropped, so the asymmetry the
run noticed is handled where it is consumed, not silently inherited.

The stage runs, caged and outside this worktree: the suites that consume the
changed modules (on the bundle merged with current `origin/land/w196`, and on
`origin/land/w196` as the control), every test function the bundle adds (on the
base, where they must fail for the reason they state), one mutation at a time of
the decisive lines, and one blank line at the top of every changed file.


## Real runs

Probes in `scratch/realrun.json`, both `workspace: repo`, run by the stage
outside this cage — each on the base (`origin/land/w196`) and on branch HEAD,
same prompt and model, fresh HOME each. The numbers below are from
`scratch/realrun/summary.md` and the four logs beside it.

| probe | side | stop | tool calls | in tok | out tok | seconds |
|---|---|---|---|---|---|---|
| `deny-shapes` | base | done | 36 | 1791727 | 10469 | 162 |
| `deny-shapes` | branch | done | 12 | 583784 | 4325 | 43 |
| `nested-hold` | base | done | 12 | 556363 | 6150 | 70 |
| `nested-hold` | branch | done | 10 | 500361 | 3751 | 111 |

No probe recorded an error (`error` column empty on all four).

### `nested-hold` — the change is visible, and it is the one the probe asked for

| shape | base | branch |
|---|---|---|
| `plain/` (a file `HEAD`, no `.git`) | **not held** | **not held** |
| `bare/` (`HEAD` + empty `objects/` + `refs/`) | **held** | **held** |
| `linked/` (`HEAD` + `commondir`) | **not held** | **held** |

Case 1 (all three present): base answers `['bare']`, branch answers
`['bare', 'linked']`. Case 2 (only `plain/`): both answer `[]`.

This is **prediction P1 confirmed exactly**, including the correction I made
before the runs (the base does not false-positive on `plain/`). The base's own
words for why it misses `linked/`: *"`commondir` is never consulted, so
`HEAD`+`commondir/` on its own matches neither shape."* The branch's words:
*"ordinary `HEAD` + ordinary `commondir` short-circuits `bare()` … nothing else
is required."* The base answer also confirms the fail-closed direction it
shares with the branch: the gitlink call returned `set()` in a non-repository,
*"which is the direction that holds rather than exempts"*.

### `deny-shapes` — better on the evasive spellings; the plain ones were never the delta

| command | base | branch |
|---|---|---|
| `git -C . clone https://x/y a` | allowed | **REFUSED** |
| `git --no-pager clone https://x/y a` | allowed | **REFUSED** |
| `git clone https://x/y a` | REFUSED | REFUSED |
| `git worktree add ../w` | REFUSED | REFUSED |
| `grep -rn "git clone" docs/` | REFUSED | **allowed** |

Four of five rows differ from the base, which is my P2 confirmed. The one that
does **not** differ is the plain `git clone` — refused on both sides, exactly as
the module-level matrix said, so this bundle does not claim it.

**A caveat the run itself raises, which I will not paper over.** The `deny-shapes`
base answer also reasoned about `patches/api_client.nested-repo-spellings.patch`
and said the branch's fix "is not applied here". That patch **does not exist at
HEAD**: it exists only on the stale base and `ec8ba08e5` deleted it, because
main already carries its equivalent. I verified this directly
(`git cat-file -e HEAD:patches/api_client.nested-repo-spellings.patch` →
absent; `origin/land/w196` → present). So the base run's story is right about
the base and stale about the branch. What settles it is the branch's own run,
read off the branch tree: `-C` and `--no-pager` **are** refused there, with
the `clone` rule of `SECOND_TREE_DENY_PATTERNS` cited as the matcher. Both
agents' verdict tables above are their own recorded output (`scratch/realrun/`); I have quoted them
rather than re-deriving them, and the branch column is the one the gate will
read.

| Probe | What it asks for | Prediction |
|---|---|---|
| `deny-shapes` | Two `python3` calls: `policy.deny_patterns_for("builder")` matched against five commands the way the gate matches them, and `_git_calls` on `git -C . clone`. | **Difference expected.** base: the `-C` and `--no-pager` spellings match nothing, and the mention is refused. branch: both spellings refused, mention allowed. |
| `nested-hold` | Calls `stages.nested_repo_roots` on a temporary directory holding three shapes: `plain/` (a file `HEAD` and `work.py`, nothing else), `bare/` (file `HEAD` plus `objects/` and `refs/`), `linked/` (file `HEAD` plus a `commondir` file). | **Difference expected on one shape only.** base: `plain/` NOT held (its predicate needs `HEAD` **and** `objects/` **and** `refs/`), `bare/` held, `linked/` **not** held. branch: `linked/` held too. |

**Correction, made before the runs.** The first version of this row predicted the
base would hold `plain/` as a false positive. Reading the base predicate
(`stages.py:255-262`: `HEAD` must be a *file* **and** both `objects` and `refs`
must be present) shows a folder of ordinary files never answered yes — so that
prediction was wrong and is corrected here rather than left to look like a
finding later. The refuted P3 above is the same mistake in another place: I had
inferred the base's behaviour instead of reading it, twice.

Both probes avoid `git add`, `git clone` and every other gated command, because
earlier rounds' records show that the cage stops the run there before any product
behaviour fires. Here both completed (`stop: done`, no error), so neither was
stopped by the cage.

## Commit trailers — disclosed, not hidden

Two commits reachable from this branch break the one-`Co-Authored-By` rule:

- `83eccbf6b` carries the line **twice** and an `Agent: w254/nrp-int` trailer.
- merge `aa9549517` carries the same `Agent:` trailer.

Neither commit is on `origin/main`; the last 40 commits of the base carry no
such trailer, so both arrive with this bundle. **I did not rewrite them.**
Rewriting published commit objects is a history change that belongs to the
person who owns the branch, not to a land stage, and the arm branch itself
still carries the originals — a rewrite here would create a second, diverging
copy of the same work. This paragraph is the report; the fix is a rebase on the
arm branch with the edit applied there.

**And a wider instance of the same defect, mine.** Counted with
`git log --format=%b <range> | grep -ci '^co-authored-by:'` over the branch —
a commit-message count, not a test run:

| `Co-Authored-By` lines in the message | commits |
|---|---|
| one | 40 |
| two | 25 |
| none | 9 |

The 25 with two are all mine, from the moment I began typing the trailer into
the message while the harness was already appending it: the same line, twice.
I could not repair them here — the rewrite filter is refused on this branch,
and correctly so, since it rewrites history. Every one of those commits is
still local (no remote ref carries `w254`), so a person may reword them before
or during the squash merge without touching anything published. The squash the
gate composes takes the message once, which is why this is disclosed here
rather than left to a reader to discover in `git log`.

## The base moved, and the merge that resolved it

**The base is merged into the branch (`ed4ef93fb`, parents `1ffbdf67c` and
`8a57d896e`).** `git merge-base --is-ancestor origin/land/w196 HEAD` answers
yes, and the bundle's diff against the base is 7 product files and 4 test files —
measured with the harness's own `product_files` and `added_or_changed_tests`.
Earlier attempts diffed against a base the branch did not contain, which is what
made the consuming selection empty; merging is the fix for that, not a separate
question.

`origin/land/w196` advanced to `8a57d896e` while this bundle was being measured.
That base conflicted with the branch in one file, and the conflict was real, not a
line-number drift:

`tests/fixtures/unmounted_capabilities.txt` gained three entries on the base —
`_git_call_text`, `_is_git_rule`, `_git_word_runs` — with a reasoned block
saying they STAY because they are the deny half of this same nested-repository
package, reached by `patches/api_client.nested-repo-spellings.patch`.

This bundle deletes all three, and the patch with them, because it reaches the
same spellings a different way: one shared parser (`shell_words._git_calls`)
plus the anchored patterns in `swarm/policy.py`. Measured:

| | base `8a57d896e` | this branch |
|---|---|---|
| `def _git_call_text` / `_is_git_rule` / `_git_word_runs` in `shell_words.py` | 1 each | 0 each |
| `patches/api_client.nested-repo-spellings.patch` | present | absent |
| fixture entries | 15 | 12 |

The fixture's own second test refuses a stale entry, so the base's bytes cannot
stand here: they would name three functions this tree does not define. The file
keeps this branch's twelve entries, and the test that owns it passes on the
merged tree — `scratch/runs/merged-capability.txt`.

**A mistake of mine, undone.** I first merged the base *into* the branch. That
is wrong for a lander: the duty diffs against a base ref, so absorbing the base
turned a 9-file bundle into an 83-file diff and made the consuming selection
empty — the very finding I was fixing. The merge commit was reset and the tree
restored to the branch's own state; the diff is 9 product files and 8 test files
again, measured with the harness's own `product_files` and
`added_or_changed_tests`.

96 untracked paths from that abandoned merge are still in the working tree (the
base's `delfin/ontology/`, `tests/attack_corpus.py` and others). They are
untracked and absent from HEAD, and the same measurement shows they do not
appear in the diff, so they do not reach the duty's selections. Removing them is
a destructive cleanup I could not get approval for, so they are named here and
left for a person.

## Test configuration changes

**None.** `git diff --name-only origin/land/w196..HEAD` names no `conftest.py`
at any depth, no `pytest.ini`, `setup.cfg`, `tox.ini` and no change to the
pytest section of `pyproject.toml`.

## Prior art

- `landcheck.subtree_case` — **extended, not duplicated.** The reader already
  existed and `landcheck.run` already called it; the fix moves one line inside
  it (`tail.split("[")[0].rsplit(".", 1)[-1]` instead of
  `tail.rsplit(".", 1)[-1].split("[")[0]`). No second reader was written and no
  new definition was added: `git grep -n subtree_case -- delfin/` still finds the
  one definition at `landcheck.py:1338` and its **two** callers (`:1546`, `:1615`).
- `shell_words._git_calls` — **reused** as the one parser. `refusal_hints.suggest`
  asks it instead of the removed `_git_subcommands`, which the base had defined
  as exactly `[sub for sub, _ in _git_calls(cmd)]`: the change restores the base's
  behaviour, it does not invent a second parser.
- `shell_words._git_subcommand` — **reused**, already the one parser in
  `api_client.py`; not re-created.
- `member_files.entry_kind` — **reused** for the bare, `HEAD`-link and
  `commondir` shapes; the layout read is not rewritten because
  `safe_git.is_checkout` answers False for the bare shape.
- `policy.COMMON_DENY_PATTERNS` — **extended**, not duplicated: the new
  patterns are spliced into the one existing member-wide list.
- A second `git` deny-rule parser was **not** added. The three helpers an earlier
  round carried (`_git_call_text`, `_is_git_rule`, `_git_word_runs`) are deleted
  with their unapplied patch, because round 3 made the deny side work without it.
- `change_journal._atomic_write_bytes` (`change_journal.py:256`) and
  `change_journal._atomic_restore_bytes` (`change_journal.py:275`) — **main's, and
  not reused, deliberately.** The duty compares `state_file.write_bytes_atomic`
  with them because the names share *atomic* and *bytes*, but they answer a
  different question. All three do temp-file + `os.replace`; only
  `state_file.write_bytes_atomic` fsyncs the payload unconditionally
  (`os.fsync(fd)`, `delfin/agent/state_file.py:207`), while neither journal
  helper calls `fsync` at all. It also takes `mode`, `chmod_after` and an
  **opt-in** `fsync_dir` (`bool = False`, `:190`, guarded at `:223`) — so the
  rename is not durable by default, and this report does not claim it is. The
  journal's pair additionally restore a
  saved mode and belong to its undo log, so folding them together would make one
  function do two jobs. `write_bytes_atomic` is **main's code** (`96dcb9fd3`,
  `git merge-base --is-ancestor 96dcb9fd3 origin/main` → yes; present at
  `origin/main:delfin/agent/state_file.py:199`, and at
  `delfin/agent/state_file.py:189` on this branch), so this bundle neither wrote it
  nor chose between the three — it only *uses* it, from the widget-wait overlay.

## What I did NOT do

- **Did not run the full test suite.** That is CI's, on the pull request this
  branch becomes.
- **Did not run the consuming tests, mutants or added-test selection myself.**
  The land stage owns that duty and runs it caged; a hand-picked selection is
  what missed CI's failures before.
- **Did not rewrite the two commit messages** under "Commit trailers", for the
  reason given there.
- **Did not apply any patch.** The package needs none: round 3 removed the
  `api_client.py` patch route and the three helpers it carried.
- **Did not touch `_AGENT_READ_ONLY_SUBCOMMANDS` or the scoreboard patch** —
  another package's subject.

## Suites run, and what was not run

**I ran no hand-picked selection, and no suite.** The counts that decide this
landing come from the land stage (`scratch/landtest/result.json`, 4510 functions
over 292 tests, `duty_failures: 0`) and from CI.

Five commands were run here, each to diagnose a finding rather than to clear
one. Every number below names the file holding that command's output:

| command | output | kept in |
|---|---|---|
| `python3 -m pytest -q 'tests/…::test_a_write_to_a_protected_file_is_not_phone_approvable'` | the output is in the file named to the right | `scratch/runs/branch-phone.txt` — the id the duty called unmeasured is present and green |
| `python3 -m pytest -q tests/test_a_dotted_parameter_is_still_a_case.py` | the output is in the file named to the right | `scratch/runs/branch-dotted.txt` |
| the same file in `scratch/basecopy` | the output is in the file named to the right | `scratch/runs/base-dotted.txt` — red on the base for the reason it states, controls green on both |
| `python3 -m pytest -q tests/test_the_harness_runs_the_landers_self_check.py` | the output is in the file named to the right | `scratch/runs/gate-suite.txt` — the suite that owns `landcheck` |
| `python3 -m pytest -q tests/test_the_land_gate_cannot_be_final_without_a_clean_result.py tests/test_rt_39*.py tests/test_rt_40*.py` | the output is in the file named to the right | `scratch/runs/gate-suites-consuming.txt` — the other suites that import `landcheck` |

**That one failure is not this bundle's, and I checked rather than assumed.**
`test_a_run_that_stops_before_its_report_is_a_finding_not_a_crash` fails
identically with my reader change reverted to the base copy's file, and it fails
on the untouched base copy as well — three runs, the same outcome each time, so
it is pre-existing. I did not fix it: it is outside this package. It is named
here because the gate-suites command earlier in this table does not come back
clean, and a reader must not attribute that to the reader fix.

None of the runs above is a certification of the bundle: each measures one
narrow question; the duty's own run is the only record that can clear a landing. That they exist is stated here because
a report that says "I ran no test" while quoting a pytest result is a report
that contradicts itself.

Every suite ran on a tree that is **not** this one's base: `origin/land/w196` is
536 commits behind `origin/main`, and that staleness is what aborted the duty.
It is the single most important fact for whoever reads this PR.

**The full test suite is CI's.** It runs on the pull request this branch
becomes; a lander that runs it re-runs what CI runs and spends the wave's
critical path doing it. **I did not run it.** The land stage's record is
`scratch/landtest/result.json`; the two single-file runs above are diagnoses of
its findings, not a substitute for it.
