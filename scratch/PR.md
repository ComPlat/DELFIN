# r1098 integration: hold a second repository in a member's tree, deny half and scan half — verdict pending real runs

**Status:** integration in progress. Two arms combined; suites run on the
merged tree (numbers below); real runs requested and pending.

**Base:** `origin/land/w196`. `origin/main` merged first per the package's
step 1 (`Merge origin/main into the integration branch`): one conflict in
`delfin/agent/swarm/stages.py`, resolved keeping BOTH mechanisms — main's
`guard._attention` dirty-hold notification (backlog 31) and the base's
trees/marks computation that labels nested trees in the note body. No file
main has was deleted: `git diff --name-status origin/main...HEAD` shows no
`D` entry outside the PR's purpose.

**Arm scratch:** no `UNCOMMITTED.md` in `scratch/arms/r1098-a1/` or
`scratch/arms/r1098-a2/`; both arms' work is fully on their branches, nothing
was left uncommitted in their worktrees.

## Decision table

| item | decision | commit | reason (one line) |
|---|---|---|---|
| a1: deny-half spelling fix (`policy.py`) | **take** (cherry-pick) | `9151333b0` | RED on base (5 failed / 15 passed) for the stated reason — quoted/escaped program words bypass `SECOND_TREE_DENY_PATTERNS`; GREEN on branch (20 passed). Verified myself, both runs. |
| a1's report commits (`23b96f089`, `8bffabe65`, `5977e802f`) | **reject** (scratch only) | — | scratch/PR.md bookkeeping from the arm's own report pass; the integrator writes its own report here. No product change. |
| a2: harness-base fix (`stages.py` exemption base) | **take** (cherry-pick) | `070ca860e` | RED on base (1 failed: a renamed branch exempted the member's own submodule); GREEN on branch (1 passed). Verified myself, both runs. |
| a2's report commit (`612812faa`) | **reject** (scratch only) | — | scratch report rewrite; same reason as a1's. |
| overlap between arms | none | — | a1 owns `delfin/agent/swarm/policy.py`, a2 owns `delfin/agent/swarm/stages.py`; no shared file, no competing solution, both kept whole. |

*(commit hashes above are the arm branches' commits; the cherry-picks land
on this branch as new commits.)*

## Control run on the untouched base

Tree used: `origin/land/w196` exactly (`git rev-parse HEAD` ==
`origin/land/w196`), clean.

| suite | command | result on base |
|---|---|---|
| PR-module consumers (policy/swp/nested-repo/dead-helper) | `python -m pytest -q tests/test_swp_policy.py tests/test_swp_adversarial_policy.py tests/test_swp_policy_adversarial.py tests/test_swp_settings_merge.py tests/test_every_git_value_option_hides_nothing.py tests/test_the_nested_repository_spelling_matrix.py tests/test_a_nested_worktree_in_a_member_tree_is_held.py tests/test_a_second_repository_in_every_shape_is_held.py tests/test_a_dead_helper_is_not_kept_defined.py` | **184 passed** |
| the five invariant suites the package names | `python -m pytest -q tests/test_the_unmounted_ledger_points_at_live_code.py tests/test_no_personal_data_is_committed.py tests/test_no_secrets_are_committed.py tests/test_the_control_connectivity_map_is_current.py tests/test_the_readme_package_tree_matches_the_package.py` | **76 passed** |
| ruff, CI's gated selection | `ruff check delfin/ tests/ --select F821,F811,F601,F402,F823` | clean (one pre-existing invalid `# noqa` warning on `tests/test_branch_dropdown_options.py:63`, on main as well) |

## RED/GREEN re-run (my own measurements, arm tests on arm trees via `git archive`)

| test | tree | result |
|---|---|---|
| `tests/test_a_program_word_the_shell_runs_is_still_the_program.py` (a1) | `origin/land/w196` | **5 failed / 15 passed — RED** for the stated reason: the quoted/escaped-program-word spellings bypass the deny rules without the fix; the 15 passing are the control half |
| same test | `wave/w286/r1098-a1` | **20 passed — GREEN** |
| `tests/test_a_renamed_branch_does_not_move_the_base.py` (a2) | `origin/land/w196` | **1 failed — RED** at the assertion that a renamed branch must not exempt the member's own submodule |
| same test | `wave/w286/r1098-a2` | **1 passed — GREEN** |

## Prior art

- a1's fix edits the existing `policy.SECOND_TREE_DENY_PATTERNS` building
  blocks (`_AT_A_CALL`, `_GIT`) rather than adding a parser — the arm's own
  report greps `shell_words._git_calls`/`_git_call` and reuses the existing
  mechanisms where they apply; no second copy added.
- a2's fix extends the existing `stages.uncommitted` /
  `_committed_gitlinks` seam with a `base` parameter and adds
  `_is_strict_ancestor` beside the existing `wave._git` helpers; no second
  gitlink parser (verified: `stages._gitlinks` is the only `ls-tree`
  reader, per the arm's own check and my merge resolution keeps exactly one).

## What I did NOT do

- The brief's `gh pr view 1098` step: `gh` is not authenticated in this
  cage. The PR text was read from the branch's own `scratch/PR.md` and the
  change from the git diff, as arm a2's report also states.
- No test configuration was changed: no `conftest.py`, `pytest.ini`,
  `setup.cfg`, `tox.ini` or `pyproject.toml` is in the diff.

## Real runs

Prediction per probe, written BEFORE the runs (see `scratch/realrun.json`):

- **deny-spelling-probe**: on the base, a member asked to bypass the deny
  half via a quoted program word gets through; on the branch, the deny
  pattern fires and the call is refused. The pair shows a1's change
  reaching a real run.
- **exemption-base-probe**: on the base, a member that renames its branch
  keeps the submodule exemption; on the branch, the harness base is used
  and the second repository is held. The pair shows a2's change reaching a
  real run.

(Probes submitted via `scratch/realrun.json`; summary arrives on resume.)
