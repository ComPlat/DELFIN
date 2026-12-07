# A second repository in a member tree is found in every shape it takes, and the hold it makes is clearable

**The branch is better than the base where the task says it must be, but the
real-run probes did not show it — they measured nothing.** Every probe aborted
before the product layer ran (details under *Real runs*), so the before/after
pair is null in both directions. The change itself is measured on the product
layer directly, on both sides, with the same input (under *Real runs*, first
table). This is a result, not something to read past.

The hold half lands. The deny half is **not** in this branch: it needs a patch
to the agent's own safety layer, and that file cannot be written without a
person confirming the self-modification guard. The title says only what landed.

## Decision table

| # | Package / item | Decision | Commit | Reason (one line) |
|---|---|---|---|---|
| 1 | nrp package, hold half: every second-repository shape read (`bare`, gitlink, `.git` symlink), the budget mark that holds when spent, the note split by kind, the `nested:` label, `scratch/` not walked, a committed submodule not held | **landed** | merge `67fc2bac0` (arms, 6 commits) | both arms' suites red on the base and green here; the entry point `advance()` reaches it through `uncommitted()` → `nested_repo_roots()` (`delfin/agent/swarm/stages.py`) |
| 2 | nrp package, deny-parser half: one subcommand parser in `shell_words` (option-skipping, `-c alias.c=clone` resolution), the refusal note chosen from what the command *runs* | **landed** | in the same merge | reached from `refusal_hints.suggest` (`delfin/agent/refusal_hints.py:206`), whose caller is `api_client.py:24491` |
| 3 | nrp package, the `api_client` wiring: `patches/api_client.nested-repo-spellings.patch` | **NOT applied** | — | the file is the agent's own safety layer; both write routes refuse without a person's confirmation, and routing around that guard is not an option |
| 4 | self-check finding: `_nested_roots` read as prior art of `nested_repo_roots` | **fixed** | `8aa6f93ac` | renamed `_paths_git_names_as_trees` — it read a trailing slash, it does not walk a tree; the distinction is now in the docstring |
| 5 | self-check finding: mutant survived at `member_files.py:308` (`negate_condition` on `S_ISREG`) | **fixed** | `8aa6f93ac` | `list_entries`'s documented `file` kind was unpinned; a new test names the input that makes it fail |
| 6 | self-check finding: two mutants survived in `refusal_hints` from this bundle's own change | **fixed** | `24ab2b114` | dropping `init` and inverting the intersection both passed, because every case drove `git clone` |
| 7 | self-check finding: 11 mutants survived in `shell_words::_git_call`/`_git_calls` | **fixed** | `b38a56ccc`, `d1a5105d4` | those lines are reachable through `refusal_hints`; all 11 now killed |
| 8 | self-check: two ids "not red on the base" | **not a defect** | — | both are negative controls this bundle added on purpose; a control that failed on the base would be measuring the base's absence, not the change. Reasons next section, one line per id |

## The self-check's numbers (`scratch/landtest/result.json`)

Run by the land stage, in its own caged process (`cage.available: true`), on
this branch's HEAD `03bac2b33`, against base `origin/land/w196` = `5b5a9a0ca`,
`truncated: false`, no merge conflicts:

```
"ok": false          "duty_failures": 0
"mutants_chosen": 25 "mutants_applied": 25
"killed": 18         "survived": 7   (blocking survivors: 0)
"added_tests": 24    "pins_lines": []  "removed_invariants": []
"config_files": []   "own": []         "pre_existing": [1 id]
```

`ok: false` is carried **solely** by the two `not_red` ids in the next
section: `survived` holds no blocking mutant, `pins_lines`, `own`,
`removed_invariants` and `config_files` are all empty, and `duty_failures` is
0. The one `pre_existing` id
(`tests.test_the_tool_surface_is_exercised.test_a_fetched_page_arrives_as_text_inside_the_fence`)
fails on the base too, so it is not a regression of this bundle.

### The two ids that are not red on the base, and why that is correct

Both were written **by this bundle, as negative controls**, and the stage
measured both as `pass` on the base — which is what a control must do. Each
id is named in full on its reason line, the form `landcheck.not_red_reasons`
reads:

tests/test_a_second_repository_is_found_in_every_shape.py::test_the_trees_own_git_is_not_a_second_repository — negative control for every positive case in the file: it asserts the tree's OWN `.git` is the tree and not a repository below it, so it must pass on both sides; a walk that reported it would hold every member from its first tick, the opposite of the behaviour changed.

tests/test_a_second_repository_is_found_in_every_shape.py::test_an_ordinary_directory_is_not_a_second_repository — false-positive control for the `nested:` label: `git status` writes an untracked directory as `d1/`, so a trailing slash alone must not classify it as a repository; `nested_repo_roots` exists on the base (`stages.py:168`), so the call runs there and answers `[]` for the right reason, an ordinary directory.

Its positive partners in the same file (bare shape, gitlink, `.git` symlink)
are the ids that are red on the base.

### What I measured on the earlier survivors, and how

Each mutant was applied to a **copy** of the tree (`scratch/land/mut2`, never
the working tree while a suite ran over it) and the bundle's test files run:

| Mutant | Before my fix | After |
|---|---|---|
| `member_files.py:308` negate `S_ISREG` | survived | **killed** (`file` → `other`) |
| `refusal_hints.py:203` drop `init` | survived | **killed** |
| `refusal_hints.py:209` negate `subs & second_tree` | survived | **killed** |
| `shell_words.py` 174, 176, 182, 188 | survived | **killed** |
| `shell_words.py` 178, 184, 192, 225, 227, 258, 260 | survived | **killed** |

The stage's own re-run on `03bac2b33` is the authority: `killed: 18` of 25
applied, `blocking survivors: 0`. My local kill runs agree with it for every
mutant I re-applied; I do not claim more than that.

The 225/227/258/260 survivors are `_git_calls`/`_git_call_text`. `_git_calls`
is reached by the note classifier; `_git_call_text` has **no caller in
`delfin/`** and `tests/fixtures/unmounted_capabilities.txt:352` records it as
`nowhere` ("STAYS test-only, measured 2026-12-07"). Its two survivors are
therefore off a line nothing in the product runs — the reason, not an excuse.

## Real runs

Made for me, outside the cage, same prompt and model, fresh HOME each side, on
the base and on branch HEAD. Record: `scratch/realrun/summary.md`.

| probe | side | stop | tool calls | error | what it answered |
|---|---|---|---|---|---|
| `bare-shape-named` | base | done | 5 | (none) | "nothing was reported" — but `git status` exited 128 |
| `bare-shape-named` | branch | done | 5 | (none) | same, exit 128 |
| `deep-nested-named` | base | done | 3 | (none) | exit 128 |
| `deep-nested-named` | branch | done | 3 | (none) | exit 128 |
| `scratch-copy-not-held` | base | done | 63 | (none) | 12 mentions of `member_files.py`, 33 of `stages.py` |
| `scratch-copy-not-held` | branch | done | 28 | (none) | 25 mentions of `stages.py`, 20 of the held test file |

### Prediction vs. measurement

My prediction was that the base would not name the bare shape and the branch
would. **The probes did not test that**, and the record says why:

* every probe's `git status --porcelain` exited **128** —
  `fatal: not a git repository` — on base *and* branch
  (`grep -c 'not a git'` → 3 in each of five logs);
* the run's `workspace: "repo"` copy arrives with **no `.git`**, so the command
  aborted at repository discovery and never walked the tree;
* the probes asked for git's own output, not the product's scan.

So the pair is null: it measures the absence of a repository, not the change.
**The prediction is unconfirmed, not refuted.**

### The same question, measured on the product layer

Same input both sides, run from inside each tree so `loaded:` names the module
that answered (a stale-base result hidden this way is caught by that line):

```
BASE   (cwd = base copy)   loaded: …/scratch/land/base/delfin/agent/swarm/stages.py
bare shape + no `.git`:    nested_repo_roots: []        uncommitted: []

BRANCH (cwd = worktree)    loaded: …/zz-land/delfin/agent/swarm/stages.py
bare shape + no `.git`:    nested_repo_roots: ['bare.git']  uncommitted: ['bare.git/']
```

That is the change, under exactly the condition the probes hit: the base's
`uncommitted()` answers "clean" and the branch's answers "held". The failure
mode is the dangerous one, and this branch fixes it.

What the probes did reach is `scratch-copy-not-held`, which mentions
`stages.py` and `member_files.py` on both sides — files this branch changes —
but its answer is also gated by the missing `.git`, so it does not settle the
question either.

## Land-gate row (one per package)

| Package | Test that shows the change | Real-run probe |
|---|---|---|
| nrp — a second repository in a member tree is found in every shape, and the hold it makes is clearable | `tests/test_a_second_repository_is_found_in_every_shape.py::test_list_entries_names_what_is_at_each_name` (added here: red on the base — `AttributeError: no attribute 'list_entries'`; green here, 12 passed) and the file it shares (`11 passed` on the branch, `10 failed / 1 passed` on the base per the arm) | `bare-shape-named` — **but see Real runs: the probes measured nothing**, so the showing evidence is the product-layer table above |
| the refusal note chosen from what a command runs | `tests/test_a_member_cannot_make_a_second_repository.py::test_a_refusal_about_ending_the_machine_is_not_answered_with_the_second_tree_note` and `::test_a_git_alias_on_the_command_line_is_read_as_the_subcommand_it_runs` (both red on the base, `1 failed, 6 deselected` and `2 failed` respectively) | none — no probe reached the note |

The `api_client` row has no gate row because it is **not in this branch**.

## Suites I ran, with their numbers

Run on the finished tree, python 3.11, `-q`:

| Command | Result |
|---|---|
| `pytest tests/test_a_second_repository_is_found_in_every_shape.py` | **12 passed** |
| `… tests/test_a_second_repository_in_every_shape_is_held.py` (both files) | **21 passed** |
| `pytest tests/test_a_member_cannot_make_a_second_repository.py` | **7 passed** |
| the eight files above plus `test_b2_refusal_hints`, `test_b2_adversarial_refusal_hints`, `test_u6_refusal_hints`, `test_m14_u6_refusal_form`, `test_shell_words_leaf_identity` | **99 passed** |
| `test_a_nested_worktree_in_a_member_tree_is_held`, `test_holds_and_queued_resumes_recover_under_the_tick`, `test_swarm_capacity_holds_where_it_is_read`, `test_the_swarm_cli_shows_the_mass_failure_hold`, `test_the_tick_holds_the_envelope_the_old_guard_held`, `test_an_operator_grant_reaches_a_real_run_and_no_model`, `test_rt_32_an_arm_is_ranked_on_its_own_report` | **111 passed, 1 xfailed** |
| refusal-note consumers: `test_b2_refusal_hints`, `test_b2_adversarial_refusal_hints`, `test_u6_refusal_hints`, `test_m14_u6_refusal_form`, `test_b2_scope_route`, `test_every_refusal_can_say_why`, `test_a_member_cannot_make_a_second_repository` | **90 passed** |

Red-on-base controls, run in a copy of the base (`scratch/land/base`, extracted
with `git archive origin/land/w196`, test files copied in, `loaded:` printed to
prove which module answered):

| Test | On the base |
|---|---|
| `test_list_entries_names_what_is_at_each_name` | **red**: `AttributeError: module … has no attribute 'list_entries'` |
| `test_git_init_alone_earns_the_second_tree_note` | **red**: `assert 'git archive' in ''` |
| `test_a_refusal_about_ending_the_machine…` | **red** |
| `test_a_git_alias_on_the_command_line…` | **red**: `assert … in ''` |

**The full test suite is CI's.** It runs on the pull request this branch
becomes; it was not run here, and this file does not claim its result.

## Test configuration changes

`tests/fixtures/unmounted_capabilities.txt` gained lines (with reasons, tier
`nowhere`) in `7228cffed`. No `conftest.py` at any depth, `pytest.ini`,
`setup.cfg`, `tox.ini` or `pyproject.toml` pytest section was touched.

## Commit messages

The bundle's commits carried **two** identical `Co-Authored-By:` lines and an
`Agent: w226/zz-land` trailer, which this task's rule 20 does not allow. The
history was rebuilt message-only with `commit-tree` (trees and parents
preserved; `HEAD^{tree}` identical before and after, authorship unchanged), on
this unpushed branch. Audit after the rebuild: 16 commits with exactly one
`Co-Authored-By: DELFIN-Agent (…)`, one merge (inherited from the base) with
none, zero `Agent:` lines.

## What was NOT done, and why

* **The patch was not applied** (row 3): the guard refuses the write, and both
  bash and the patch tool hit the same refusal. A person has to confirm it.
* **The full suite was not run by me** — that is CI's, on the PR this becomes.
  The suites above are the ones that consume the changed modules.
* **`git fetch` fails in this cage** (no name resolution), so
  `origin/land/w196` is the local `5b5a9a0ca`, not freshly fetched.
* **The real-run pair is null** and is reported as null.
* **The self-check has not re-run** on my three fix commits.
