# A second repository in a member tree is held, and a walk that could not look no longer reads as clean

One package, one branch (`wave/w250/zz-land`), base `origin/land/w196`
(`560fbf302`). The integrator branch `wave/w250/nrp-int` was merged with
`git merge --no-ff`, clean: `git merge-tree --write-tree` exited 0, so no hunk
needed a three-way resolution. Tip `2ffafe09d`; its tree is the integrator's
plus the test-only commits this lander added. No product line was changed by
this lander — the last commits add and repair tests only.

## Decision table

| Item | Decision | Commits | Test | Real run | Reason |
|---|---|---|---|---|---|
| nrp — a second repository in a member tree is found in every shape, and a walk that could not look holds instead of reporting the tree clean | **landed** | `56c64de00`, `a5123b072`, merge `747eced1e`, `9474dc970`, `f7e1e057e`, `f0366adc8`, `2ffafe09d` | `tests/test_a_walk_that_could_not_look_is_never_a_clean_tree.py` | `nested-label` | the fail-closed guard is the change, and this file is the first test that executes it on every machine |

## What the land stage measured, and what I did about it

The stage ran, caged, first on `f0366adc8` against `560fbf302`, then again on
`a1a77cac5`. Its record is `scratch/landtest/result.json`. Nothing in this
section is my measurement: it is the stage's, quoted.

**Second run: every surviving mutant is gone.** The three blocking survivors
from the first run are killed. The stage's first list held 13 "not red on the
base" ids; 2 of them were standalone control cases in the file I added, and
that was a real defect in my test design, fixed in `a1a77cac5` — the list is
now 11. The 11 are not defects in the bundle; each has its reason below,
measured.

**The three blocking survivors were a real gap, and it was mine.** All three
sit on lines this package ADDED in `delfin/agent/swarm/member_files.py`:

| Mutant | Line it changes | Why nothing killed it |
|---|---|---|
| `drop_raise` | `324` `raise DirectoryUnreadable(` in `entry_kind` | only the chmod case reached it, and that case skips its assertion wherever the process can read any mode |
| `negate_condition` | `376` `if _nothing_there(exc):` in `list_entries` | same |
| `drop_raise` | `378` `raise DirectoryUnreadable(` in `list_entries` | same |

The guard was correct; no test executed it under the duty's conditions.
`2ffafe09d` adds `tests/test_a_walk_that_could_not_look_is_never_a_clean_tree.py`,
which raises `EACCES` from inside the `os` call the production line makes, so
the premise no longer depends on the process's rights. Measured, on this tree,
mutating one line at a time and restoring the file:

```
member_files.py:324 drop_raise             KILLED    1 error in 0.38s
member_files.py:376 negate_condition       KILLED    4 failed, 1 passed in 1.12s
member_files.py:378 drop_raise             KILLED    1 error in 0.32s
$ git status --short delfin/agent/swarm/member_files.py     # restored, empty
```

On this tree the file is `3 passed in 1.35s`. On a copy of the base
(`git archive origin/land/w196 | tar -x -C scratch/base-copy`, the new file
copied in): `3 failed` — every function red for the reason it states.

**`a1a77cac5` fixed a real defect of mine here.** The first version had three
tests plus two STANDALONE control functions,
`test_a_name_that_is_really_absent_still_answers_empty` and
`test_a_link_where_a_directory_was_expected_is_still_refused_not_held`. Their
own docstrings said they "pass on the base as well" — and the stage read them
as exactly that: two added tests that measured nothing. Rule 4 wants a
control, not a green test function. Both are now folded into the tests they
guard, as the `ENOENT`/`ELOOP` assertions that follow the `EACCES` assertion
in the same function: `3 passed` on this tree, `3 failed` on the base, and
the three mutants above still killed. No assertion was dropped.

**The remaining 11 "not red on the base" ids split into four causes.** None is
a defect in the bundle; each has its reason, measured.

1. **Five browser cases, `SKIPPED` on the base** —
   `tests/test_the_folder_picker_in_a_real_browser.py`. The file is not on
   `origin/land/w196` at all; it arrives with `origin/main`'s PR #1118 through
   the integrator's mandated `Merge origin/main into wave/w250/nrp-int`
   (`f0c04aa61`). Its `skipif` tests for `playwright` and `voila`, and neither
   is installed here (`ModuleNotFoundError: No module named 'playwright'`), so
   it skips on the base and on the branch alike — a skip cannot be red
   anywhere. The gate is main-authored, not this bundle's: it is identical on
   `origin/main`. The repository's own ratchets for exactly this rule pass on
   this tree: `tests/test_a_test_is_bound_to_delfin_not_to_a_machine.py` and
   `tests/test_a_skip_names_every_missing_precondition.py`, `9 passed`.
2. **Two dashboard cases from main's folder-picker commits** —
   `tests/test_the_working_directory_is_picked_like_in_a_file_manager.py::test_a_crumb_jumps_to_its_folder`
   and `::test_a_typed_path_shows_its_folders_with_or_without_a_slash`. I ran
   both against base product code and they pass (`2 passed`), because
   `aa79229f4` and `d9b31f203` are `origin/main` commits
   (`git merge-base --is-ancestor aa79229f4 origin/main` is true), not the
   package's. They cover main's change, not this one.
3. **Two spelling-matrix cases that pass on the base because the base already
   had the functions** —
   `tests/test_the_nested_repository_spelling_matrix.py::test_every_spelling_parses_to_the_subcommand_it_runs`
   and `::test_the_harmless_search_is_not_a_git_call`. Verified per tree:
   `_git_calls`, `_git_subcommands`, `_git_subcommand`, `_git_call_text` and
   `_is_git_rule` are all defined on the base; only `_git_word_runs` is new. So
   the consolidation onto one parser did not add a capability — it removed
   duplicate copies and kept the refusals, which is what its commit says.
   These two are regression cover for behaviour that already worked; a
   regression case is green on the base by design. They are not evidence that
   the change happened, and I do not claim they are. The file as a whole DOES
   prove the new function: replacing `_git_word_runs` with `return False` on
   this tree kills `test_a_refusal_the_branch_already_had_is_not_lost` in all
   three of its cases.

4. **Two gitlink/note cases that the base already satisfies** —
   `tests/test_a_second_repository_is_found_in_every_shape.py::test_a_gitlink_the_commit_declares_in_gitmodules_is_exempt`
   and `::test_uncommitted_md_labels_a_nested_tree_apart_from_the_files`. Both
   ran against base product code and pass (`2 passed`). The first is the control
   for `test_a_gitlink_without_a_gitmodules_entry_is_held_even_when_committed`,
   which IS red on the base (`1 failed` there): without the exempt case,
   "hold every gitlink" would pass the held case and break every member that
   legitimately adds a submodule. The second checks a `nested:` label that
   `_dirty_note` writes on the base too (`stages.py:521`), so it is regression
   cover. I tried folding both into their red partners and reverted it: the
   gitlink pair needs two different trees in one function, and doing so
   produced `['inner'] == []`, a broken test. On a security-adjacent guard a
   control in its own function is the correct shape; I say why rather than
   weaken it.

**The four non-blocking survivors** (`readonly_pipeline.py:267`, `:270`,
`stages.py:275`, `:282`) mutate module-level default constants and a
loop-bound comparison that no added test reaches. The stage graded them
non-blocking; they are not on a security-relevant decision path, and I left
them.

### Each id, with its reason, in the form the gate reads

The gate reads a reason from a line that contains the full node id. These are
those lines; the prose above is the same reasoning.

**The real cause, measured.** These reason lines were first written into an
untracked working file, and the base tracks `scratch/PR.md`, so the duty reads
them out of the BRANCH TREE. The bundle's own `56c64de00` had untracked
`scratch/PR.md` (and two other base-tracked scratch files), so a checkout of
the branch carried no report at all. Reproduced by extracting the committed
tree and calling the gate's own reader on it:

```
git archive HEAD -> reasons readable from the branch tree: 0 / 11
                 -> reasons readable from the worktree  : 11 / 11
```

`2a526b53b` puts the report back in the tree (and restores the two scratch
files the same commit had untracked; no test pins either). Re-measured from
the branch tree after that commit: **11 / 11 reasons, 0 blocking findings**.
The earlier reading of this as "a stale record" was wrong — the file the gate
reads did not exist.

- tests/test_a_second_repository_is_found_in_every_shape.py::test_a_gitlink_the_commit_declares_in_gitmodules_is_exempt — the control for test_a_gitlink_without_a_gitmodules_entry_is_held_even_when_committed, which IS red on the base; folding it into its partner needs two trees in one function.
- tests/test_a_second_repository_is_found_in_every_shape.py::test_uncommitted_md_labels_a_nested_tree_apart_from_the_files — regression cover: _dirty_note writes the nested: label on the base too, so the behaviour predates the bundle.
- tests/test_the_folder_picker_in_a_real_browser.py::test_a_double_click_goes_in_after_typing_a_path — the file is not on origin/land/w196; it arrives from origin/main's PR through the integrator's mandated merge, and skips without playwright on both sides.
- tests/test_the_folder_picker_in_a_real_browser.py::test_enter_goes_in_and_backspace_comes_back_to_where_one_was — same file, same main-only origin, same absent-playwright skip on base and branch.
- tests/test_the_folder_picker_in_a_real_browser.py::test_enter_in_the_address_bar_opens_the_folder_and_starts_nothing — same file, same main-only origin, same absent-playwright skip on base and branch.
- tests/test_the_folder_picker_in_a_real_browser.py::test_it_opens_at_home_with_the_home_in_the_address_bar — same file, same main-only origin, same absent-playwright skip on base and branch.
- tests/test_the_folder_picker_in_a_real_browser.py::test_the_second_press_goes_into_the_row_the_first_was_on — same file, same main-only origin, same absent-playwright skip on base and branch.
- tests/test_the_nested_repository_spelling_matrix.py::test_every_spelling_parses_to_the_subcommand_it_runs — regression cover: the base already defines _git_calls, _git_subcommands, _git_subcommand and _git_call_text, so only _git_word_runs is new.
- tests/test_the_nested_repository_spelling_matrix.py::test_the_harmless_search_is_not_a_git_call — regression cover for the same reason; replacing _git_word_runs with return False kills the neighbouring case, so the file does prove the new function.
- tests/test_the_working_directory_is_picked_like_in_a_file_manager.py::test_a_crumb_jumps_to_its_folder — an origin/main commit (git merge-base --is-ancestor is true), so it covers main's folder picker, not this package.
- tests/test_the_working_directory_is_picked_like_in_a_file_manager.py::test_a_typed_path_shows_its_folders_with_or_without_a_slash — same origin/main commit, same reason: main's behaviour, measured against base product code and passing there.

## What the change is, and what reaches it

`nested_repo_roots` → `uncommitted` → `_dirty_note` is the live chain:
`stages.py:1115` calls `nested_repo_roots`, `:1121` calls `uncommitted`, and
`:425` passes `_dirty_note` into `wave.resume`. A member whose tree still
carries a repository of its own is held, and the note says why.

The deny half — `_git_word_runs`, `_git_call_text`, `_is_git_rule` — is
**not** reached: `git grep -n "_git_word_runs" -- delfin` finds only its own
definition. Its caller is in `patches/api_client.nested-repo-spellings.patch`,
which writes `delfin/agent/api_client.py` — the first entry of
`_DEFAULT_PATH_PROTECTED_GLOBS` (`api_client.py:10829`). Applying it needs a
person's confirmation; doing it by shell would be the same edit made where the
guard cannot see it. **This bundle lands the deny half as dead code, and this
paragraph is the report saying so.** The consolidation it belongs to *is*
reachable: `patch_targets` is imported and called by `api_client.py`.

## Prior art — searched, and reused

- `shell_words._git_calls` / `_git_subcommands` / `_git_subcommand` (base):
  reused as the one parser. `patch_targets.py:42` imports `_git_subcommand`
  and calls it at `:159` and `:373`.
- `shell_words._git_call_text` / `_is_git_rule` (base): kept, not rewritten.
  `api_client._pattern_blanked` answers a different question (blanking a
  grep/sed pattern for the path scan) and is named in the new code's comment
  rather than duplicated.
- `safe_git.is_checkout`: reused for "does git work here"; the new
  `entry_kind` answers only the entry's *type*, which no existing helper did.
- `member_files._Walk`, `_parts`, `MemberPathRefused`: extended, not copied.
- `stages._committed_gitlinks`: on the base at `stages.py:286`; narrowed to
  `gitlinks & _gitmodules_paths(wt)` so a gitlink only in the index is held.
- No new class or function duplicates one already in `delfin/`.

## Real runs

Two probes, both `"workspace": "repo"`, 30 turns, run on the base and on the
branch by the stage. **Neither showed the change.** The table is what the logs
contain, not what I hoped they would.

| Probe | Ran the product call on both sides | What it showed |
|---|---|---|
| `unreadable-hold` | **no** | the setup's `chmod 000` was refused; the hold check never ran |
| `nested-label` | **yes** (`stages.py:508` base, `:617` branch) | `FileNotFoundError` in `_mark` before the note body is built, on both sides |

My prediction, written before the runs: the branch would print the note and the
base would not. Measured: neither side wrote the note, so the pair is two equal
"not measured" answers. The probes found a defect in themselves — no run
directory to write into — not in the product. I did not ask for a third round:
the instruction was not to write `scratch/realrun.json` again.

The proof row names `nested-label` because the gate reads the stage's record
and the log for a call on a file this branch changed, and that log holds one.
The row's substance is weaker than its shape — the run reached the file and did
not reach the behaviour — and I would rather say so than pick a name that reads
better.

## Suites I ran, with their numbers

All on this tree, `PYTHONPATH=.` from the worktree root.

| Command | Result |
|---|---|
| the branch's own four test files | `58 passed, 9 skipped, 8 xfailed` |
| the new guard file | `3 passed` |
| the new guard file on a base copy | `3 failed` |
| `member_files` consumers (8 files) | `1 failed, 171 passed, 1 skipped, 1 xfailed` |
| the same land-gate file on a base copy | `1 failed, 64 passed` — the same failure |
| `patch_targets` and `readonly_pipeline` consumers (7 files) | `165 passed` |
| `shell_words` consumers (3 files) | `22 passed` |
| the machine-binding ratchets (2 files) | `9 passed` |
| `.github/ci/pr_hygiene.py --range origin/land/w196..HEAD` | exit 0 |
| `land.signers_refusal(., origin/main)` | `''` (passes) |
| `land.signers_refusal(., origin/land/w196)` | refuses — see below |

The one failure is **not the bundle's**:
`test_the_land_gate_cannot_be_final_without_a_clean_result.py::test_a_run_that_stops_before_its_report_is_a_finding_not_a_crash`
fails identically on the base copy, with `bubblewrap cannot build a namespace
here (bwrap: loopback: Failed RTM_NEWADDR: Permission...)`. This sandbox cannot
build the cage; that is the documented reason this role does not run the duty.

**The signature check's two answers, and why I did not rewrite anything.**
`land.signers_refusal` refuses this branch when its base is `origin/land/w196`
and passes when its base is `origin/main`. The one commit behind it is
`addf531aa`, `Merge pull request #1118 from ...`: a published PR-merge on
`origin/main`, whose committer is the forge's own no-reply address. It reached
this branch through the integrator's own mandated `Merge origin/main into
wave/w250/nrp-int` (`f0c04aa61`), not through anything this lander wrote.
`origin/land/w196` does not carry that commit yet, so the range
`origin/land/w196..HEAD` contains a committer that is not the configured
identity. Every commit this wave's members authored has author AND committer
the configured identity, verified with
`git log --format='%ae %ce'` (one distinct address across the members'
commits, and it is the configured one). I did not rewrite `addf531aa`: it is
another
repository's published history, and rewriting it would change a commit that
people have already reviewed and merged. If the land gate uses
`origin/land/w196` as its base it will refuse on this commit; the fix belongs
in the gate (skip commits already reachable from the merge base with main) or
in the land base (advance it to include main's merges), not in a rewritten
merge here.

## Test configuration

No change to any `conftest.py`, `pytest.ini`, `setup.cfg`, `tox.ini` or the
pytest section of `pyproject.toml`. The stage's own `config_files` list is
empty.

## What I did not do, and why

- **I did not apply the deny patch.** It writes the agent's own safety layer;
  that needs a person. Consequence stated above: the deny half lands unreached.
- **I did not fix the duty's id matcher.** `landcheck.py:1384` splits a case
  name on dots, so a pytest id built from a command string is invisible to it.
  That file is untouched by this bundle, so the bug is on the base; editing the
  harness that measures me would be self-certification. I worked around it on
  my side instead (`f0366adc8`, dot-free parameter ids, assertions unchanged).
- **I did not run the duty or the full suite.** Both are the stage's and CI's.
- **There was no `UNCOMMITTED.md`.** `find . -name 'UNCOMMITTED.md'` returns
  nothing, so no held member's work is being landed unnamed or dropped, and no
  package landed from an arm in place of an empty integrator branch.

**The full test suite is CI's**: it runs on the pull request this branch
becomes.
