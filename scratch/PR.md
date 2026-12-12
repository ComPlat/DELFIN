# A real-run probe's `repo` workspace is a real git repository, built from the side's own commit

A probe that asks for `"workspace": "repo"` was handed a `git archive` unpacked
into a plain directory. An archive carries no `.git`, so `git status`,
`git log -1` and `git commit` all exited 128 with `fatal: not a git
repository` — a probe whose task was "what does the history say" or "commit
your fix" could not do the task at all, whatever the member's change was.

The workspace is now a git repository of its own: the objects are packed in the
side's repository (`pack-objects`, through `safe_git`, so the repository's own
program-naming config is neutralised) and indexed in the workspace
(`index-pack`), then the side's commit is checked out detached. It keeps the
whole history at that commit, has an object store of its own and **no remote**,
and a probe that commits there cannot reach the member's branches. The run's
HOME also gets a neutral git identity, so a probe asked to commit can.

Not a clone and not a worktree, on purpose: both share state with the
repository they come from, and that repository is the member's tree (see
`## Prior art`).

## Packages

One package in this wave.

| package | decision | commits | measured effect |
|---|---|---|---|
| rrg — "the real-run `repo` workspace is a real git repository" | **landed** | `e7db6b01d`, `9bb92d6a7`, `f94abea6e`, `86f0f93b7`, `0300cab78`, `1642cfa25`, merge `9fcabd010`, `10d110644` | `tests/test_the_realrun_repo_workspace_is_a_git_repository.py`: **7 failed** on `origin/main` (`c7a2bf67e`), **7 passed** on the branch. `tests/test_a_repo_workspace_step_that_fails_says_which_one.py`: **8 failed** on `origin/main`, **8 passed** on the branch. Consuming set (27 files): base 28 failed / branch 21 failed, the difference being exactly those 7 ids and **no regression** (see below). |

The report's first line said SHOULD LAND, and it is the only package. No
`scratch/integrator-empty.md` and no `scratch/arms/*/UNCOMMITTED.md` exists in
this worktree, so nothing landed without a member's work.

## The land duty's findings, and what was done about them

The duty ran on `origin/main` `c7a2bf67e` (`scratch/landtest/result.json`)
and refused the branch: `ok: false`, `mutants_applied: 13`, seven survivors,
all **blocking** and all on lines this branch added.

| finding | what it was | what was done |
|---|---|---|
| `realrun.py:446` `drop_raise` | `_commit_of`'s refusal of an empty sha, dropped | killed — `test_a_ref_that_is_not_a_commit_raises_instead_of_returning_empty`, `test_an_empty_sha_from_a_zero_exit_still_raises` |
| `realrun.py:490` `negate_condition` | `if dest.exists():` inverted, so a stale workspace is reused | killed — `test_a_workspace_that_already_exists_is_replaced_not_reused` |
| `realrun.py:498` `drop_raise` | `git init` failure, dropped | killed — `test_git_init_failing_in_the_workspace_raises` |
| `realrun.py:503` `drop_raise` | `pack-objects` failure, dropped | killed — `test_pack_objects_failing_raises_and_leaves_no_workspace` |
| `realrun.py:508` `drop_raise` | `index-pack` failure, dropped | killed — `test_index_pack_failing_raises` |
| `realrun.py:512` `drop_raise` | `checkout --detach` failure, dropped | killed — `test_checkout_failing_raises` |
| `realrun.py:659` `drop_raise` | `_one`'s refusal of a repo probe with no repository, dropped | killed — `test_a_repo_probe_without_a_repository_is_refused_before_it_runs` |

Each dropped raise leaves a silent wrong tree: a workspace that is not at the
side's commit, or an empty one, and the probe then reports `git log` /
`git status` from it — evidence a person reads. The first test file drove only
the success paths on a real repository, so it was green under all seven.

Re-measured here, not taken on trust: all seven mutations applied at once to
`realrun.py` → `8 failed, 7 passed`; code restored → `15 passed`.

## Predictions, written before the measurements

| # | prediction | outcome |
|---|---|---|
| P1 | the new failure-path test file fails on `origin/main` because `_workspace`/`_commit_of` do not exist there | **held** — `8 failed in 2.92s` on the archive of `origin/main` |
| P2 | the consuming set's failing ids on the branch are a subset of the base's | **held** — base 28, branch 21, `comm -13` (regressions) empty |
| P3 | each of the seven mutants is killed by exactly the test that names it | **held** — all 7 killed, `8 failed` under mutation vs `15 passed` clean |

The 21 remaining failures in the consuming set are **pre-existing and
host-bound**: every one carries `bwrap: loopback: Failed RTM_NEWADDR:
Permission denied — the code was not run`. They are identical on `origin/main`
and on the branch (`diff` of the two failing-id sets: no output), and they are
the reason the land duty runs outside this sandbox.

## Suites run, with their numbers

All on the finished tree at `10d110644` unless stated.

| suite | result | where |
|---|---|---|
| `tests/test_the_realrun_repo_workspace_is_a_git_repository.py` — branch | **7 passed** | this tree |
| same file, `origin/main` archive (`c7a2bf67e`) | **7 failed in 2.74s** | `scratch/base-cur/` |
| `tests/test_a_repo_workspace_step_that_fails_says_which_one.py` — branch | **8 passed** | this tree |
| same file, `origin/main` archive | **8 failed in 2.92s** | `scratch/base-cur/` |
| both files together, 7 mutants applied | **8 failed, 7 passed** | this tree |
| both files together, restored | **15 passed** | this tree |
| consuming set, 27 files that import or reference `realrun` — branch | **21 failed, 485 passed, 19 skipped, 1 xfailed** in 335 s | `scratch/branch-consumers.log` |
| same 27 files, `origin/main` archive | **28 failed, 476 passed, 21 skipped, 1 xfailed** in 335 s | `scratch/base-cur-consumers.log` |
| `comm -13` of the two failing-id sets | **empty — no regression** | `scratch/base-cur-consumers.ids` vs `scratch/branch-consumers.ids` |
| invariant suites: `no_personal_data_is_committed`, `a_pull_request_carries_no_agent_trailer_and_no_personal_path`, `a_test_is_bound_to_delfin_not_to_a_machine`, `the_duplication_census_freezes_its_number`, `the_entry_point_dispatch_reaches_the_import_map`, `every_entry_point_carries_the_principles` | **76 passed** in 214 s | this tree |
| `.github/ci/pr_hygiene.py --range origin/main..HEAD` | **exit 0** — `no Agent: trailer, no personal path` | this tree |

**The full test suite is CI's.** It runs on the PR this branch becomes. It was
not run here: the land duty runs the selection that consumes the change, and a
lander that re-runs the whole suite spends the wave's critical path on what CI
runs anyway.

**Test configuration changed: none.** No `conftest.py` at any depth, no
`pytest.ini`, `setup.cfg`, `tox.ini` and no `[tool.pytest]` section;
`result.json` reports `config_files: []`.

## The real-run rows — a null result, and why, measured

Prediction written before the runs: **both sides would fail identically**, and
for a reason that is not this change.

`scratch/realrun.json` asks for two probes. Their commands must answer
differently when the change works, and here they do:

| side | `dir(realrun)` filtered to `workspace` |
|---|---|
| branch `10d110644` | `['_workspace']` |
| `origin/main` archive | `[]` |

**Why the earlier pair could not show the change.** The runner builds a probe's
workspace from *its own* tree, not from the side's. With the probes the arm
used (`git-status-in-repo`, `git-history-count`, `git-commit-in-workspace`, all
`"workspace": "repo"`), all six runs answered `fatal: not a git repository`
with exit 128, on both sides.

Measured, not inherited — the stage's harness is at its own checkout (the
`harness` path in this wave's settings), at `548b14982` (an ancestor of
`origin/main`):

- `delfin/agent/swarm/realrun.py` there contains **no** `_workspace` and **no**
  `_commit_of`;
- its `repo` branch is still `subprocess.run(["cp", "-a", f"{code}/.", str(ws)], check=True)`;
- `wave.refresh_harness` (`wave.py:1388-1412`) pins that checkout to
  `origin/main` at each start.

So a `repo` probe on the **base** side AND on the **branch** side is built by
main's `cp -a` code. The pair measures the harness on both sides and cannot
measure this change; it becomes measurable only once this branch is on main or
in the harness. That is the null result, and it is why the two probes above
were chosen instead: they read the module where the change lives, so the answer
differs between the sides.

Expected per probe:

| probe | base (`origin/main`) | branch (`10d110644`) |
|---|---|---|
| `has-workspace-builder` | `[]` and "no builder" | `['_workspace']` and "yes" |
| `workspace-builder-signature` | `AttributeError: _workspace` | `(dest: pathlib.Path, repo: pathlib.Path, sha: str) -> None` and `1` |

## Prior art

Searched with `git grep -n -i -E 'def .*(workspace|commit_of|_archive)' -- delfin`
and `git grep -n -i -E 'pack-objects|index-pack|--detach|checkout --detach' -- delfin`.

| existing definition | reused? | why |
|---|---|---|
| `realrun._archive` (`realrun.py:426`) | **reused, unchanged** | It builds the *code* copy every run needs (`git archive`, 5 s / 19 MiB). The repository workspace is built only when a probe asks for `repo`, so the archive stays the default. |
| `swarm/landcheck.worktree_of(...)` (`landcheck.py:850`) | **not reused** | It is `git worktree add --detach`, and its own docstring says it "shares the repository's object store". That is the isolation the probe workspace exists to give; a probe's `git prune` would reach the member's objects. |
| `agent/held_branch.py:201` (`git checkout --quiet --detach`) | **not reused** | Moves the HEAD of an existing checkout (the person's). This code moves a throwaway workspace's HEAD and nothing else. |
| `branch_cage._GITCONFIG` | **reused** | The neutral `[user]` block for code DELFIN runs on a person's behalf. This branch first wrote a second copy; `1642cfa25` replaces it with the constant, so one identity serves every run. |
| `safe_git.run` | **reused** | Every git call in the new code goes through it, including `pack-objects` in the member's tree — the repository's own program-naming config is neutralised there. |

## What this branch does not do

- **It cannot make a `repo` probe show the change during this wave.** The stage
  runner is pinned to `origin/main` (above). No spelling of a `repo` probe gets
  around that, and no workaround was attempted.
- **It does not run the full suite** — that is CI's, on the PR.
- **It does not touch `_archive`.** The archive path is unchanged for every
  probe that does not ask for `repo`.

## Commit hygiene

Every commit in the range is authored and committed by the configured identity,
and carries exactly one `Co-Authored-By: DELFIN-Agent (...)` line and no
`Agent:` trailer. The repo's own `.github/ci/pr_hygiene.py` (the script CI runs
on a pull request) passes: exit 0.

Note for whoever reads the branch before it is pushed: the agent tool layer
appends an `Agent:` trailer to every commit it makes, so the messages were
rebuilt with `git commit-tree` — messages only, each commit from its own tree,
so the final tree is byte-identical (`a72d383ef...`) and the `--no-ff` merge
stayed a two-parent merge.
