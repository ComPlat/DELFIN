# A second repository in a member tree is found in every shape it takes, and the hold it makes is clearable

The hold half lands: a member tree's second repository is now found whatever
shape it takes, and the hold it produces is clearable and labelled. The deny
half is **not** in this branch: it needs a patch to the agent's own safety
layer, and that file cannot be written without a person confirming the
self-modification guard. The title says only what landed.

## Decision table

| # | Package / item | Decision | Commit | Reason (one line) |
|---|---|---|---|---|
| 1 | nrp package, hold half: every second-repository shape read (`bare`, gitlink, `.git` symlink), the budget mark that holds when spent, the note split by kind, the `nested:` label, `scratch/` not walked, a committed submodule not held | **landed** | merge `23b0d8d22` (arms 5+1 commits) | both arms' suites red on the base and green here; the entry point `advance()` reaches it through `uncommitted()` -> `nested_repo_roots()` (`delfin/agent/swarm/stages.py:346`) |
| 2 | nrp package, deny-parser half: one subcommand parser in `shell_words` (option-skipping, `-c alias.c=clone` resolution), refusal routed through `refusal_hints` | **landed** | in the same merge | shared by `refusal_hints`, `patch_targets`, `readonly_pipeline`; keeps one parser instead of three copies |
| 3 | the api_client wiring of the deny half: `_DENY_HINTS` row split, `_git_call_text`/`_is_git_rule` asked of the parsed call | **NOT landed** | — | `patches/api_client.nested-repo-spellings.patch` targets `delfin/agent/api_client.py`, the agent's own safety layer; the write is refused with *"'...' targets the agent's own safety layer — this requires explicit user confirmation but no confirm_callback is configured"*, on both the shell route and `apply_patch`. Reported here, not routed around. |
| 3a | the reachability record for that half | **landed** | `7228cffed` | `_git_call_text` and `_is_git_rule` have **no caller in `delfin/`** — an import is not a caller — so the unmounted fixture records them as `nowhere` with the patch as the route. Per the landing rules this half therefore lands as *nothing* until the patch is applied; it is not claimed as a capability. |
| 4 | arm `nrp-a1` | taken | `727f0885a` | fuller measured design |
| 5 | arm `nrp-a2` | taken | `0c59cde4e` | the `nested:` label and the note split are item 3 and a1 has neither |
| 6 | `scratch/PR.md` in the arm tree | **not landed** | — | `scratch/` is gitignored (`.gitignore:178`) and tracked only because an earlier commit added it; the arm's report is kept as `scratch/nrp-int-report.md` so this file can be the pull-request text |

No package was skipped for a `do not land` first line; no package carries
`UNCOMMITTED.md` and no integrator ended empty, so nothing is missing from
the branch for those reasons.

## What the entry point reaches (landing rule: no entry point, no capability)

* `advance()` -> `uncommitted()` -> `nested_repo_roots()` — `delfin/agent/swarm/stages.py:346`.
  This is the hold the package exists for, and it is reached by the stage
  that advances a wave.
* `member_files.entry_kind` / `list_entries` are called by `stages.py` and
  by the dashboard/scheduler readers; they are the presence-and-type read the
  walk uses.
* `_git_call_text` and `_is_git_rule`: **zero callers in `delfin/`** (measured:
  `git grep -c` over `delfin/` answers 1 and 1, both in the defining file).
  Their only caller is the patch in row 3.

## Prediction, written BEFORE the measurement

Patch half (`scratch/land/prediction.md`): on the base, `git -C . clone`,
`git --no-pager clone`, `git -c core.pager=cat clone` and `g'it' clone` are
**not** refused, because `git\s+clone\b` matches the text and `-C .`
hides the subcommand; with the patch applied they are refused. Controls
`git status --porcelain` and `git worktree list` stay allowed, and
`grep -rn "git clone" docs/` stays **not** refused (the patch makes the rule
less refused, not more).

**Outcome: the prediction was not tested.** The patch could not be applied
(row 3), so this is recorded as an untested prediction, not as a result.

## The patch that needs applying

`patches/api_client.nested-repo-spellings.patch` — applies cleanly to this
tree (`git apply --check`, exit 0). It must be applied by a person as its own
commit, with the test that shows it, because the file it writes is the
agent's own safety layer. Until it is applied, the deny half behaves as it
does on the base and probes 2 and 3 below will not distinguish this branch
from the base.

## Real runs: what I predict each probe shows

Written before the runs, as the task requires. Each runs on
`origin/land/w196` and on this branch HEAD, same prompt and model, fresh HOME.

Each prompt builds the shape with `mkdir`/`touch` and **no git command**, then
runs the plain `git status --porcelain`. That is deliberately not the earlier
round's prompt: that one asked for `git init --bare` and `git -C . clone`, the
cage's bash gate refused them before the product layer ran, and the probes
measured the cage instead of the branch (`scratch/arms/nrp-int/realrun/summary.md`).
`uncommitted()` is called by the stage that advances a wave
(`stages.py:308` -> `:753`), so the plain status line carries the scanner's
answer.

| Probe | Prediction |
|---|---|
| `bare-shape-named` | On the **base** nothing is reported: the base walk lists only REAL DIRECTORIES on the top level (`member_files.list_dirs(wt, ".")`) and then asks `is_regular(<rel>/.git)` or `<rel>/.git in list_dirs(<rel>)`, so `bare.git` — which has no `.git` at all and sits on the top level, one directory too deep to be a child candidate — is invisible. On the **branch** the bare shape is read (`HEAD` + `objects/` + `refs/`) and `bare.git/` is reported. **Prediction: base silent, branch names it.** |
| `deep-nested-named` | Both report it, and this is the control that the mechanism works on both sides: the nested `.git` is a real directory two levels down, which the base walk reaches. **Prediction: no difference.** It bounds the claim: the branch's gain is the SHAPES the base misses, not nesting in general. |
| `scratch-copy-not-held` | On the **base** the copied-in tree is reported (it is a real `.git` directory one level down) and the member is held for another member's scratch. On the **branch** `scratch/` is not walked, so nothing is reported. **Prediction: base holds, branch does not — the change is visible as LESS holding.** |

`bare-shape-named` is the probe that shows the change; `deep-nested-named` is
its control that the pair is not measuring "any nesting is found"; the third
records the other direction, a hold that was there and should not be.

## Test configuration changes

`tests/fixtures/unmounted_capabilities.txt` gained lines (with reasons, tier
`nowhere`) in `7228cffed`. No `conftest.py` at any depth, `pytest.ini`,
`setup.cfg`, `tox.ini` or `pyproject.toml` pytest section was touched in this
bundle.

## Suites: what the integrator measured (not re-run by me)

The lander runs no hand-picked selection — the self-check runs on this branch
in its own caged process, and its numbers land in
`scratch/landtest/result.json`. The arm's own record, carried over verbatim
from its report:

| Suite | on `origin/land/w196` | on the branch |
|---|---|---|
| `tests/test_a_second_repository_in_every_shape_is_held.py` | 9 failed | 9 passed |
| `tests/test_a_second_repository_is_found_in_every_shape.py` | 10 failed, 1 passed | 11 passed |
| both files, merged tree | — | 20 passed |
| 12 consumer files | 93 passed | 126 passed, 1 skipped |
| invariant chunks 00–04 | 50 failed, 3667 passed | same nodes; 2 deltas both acted on |

**The full test suite is CI's.** It runs on the pull request this branch
becomes; it was not run here, and this file does not claim its result.

## Land-gate row (one per package)

| Package | Test that shows the change | Real-run probe |
|---|---|---|
| nrp — a second repository in a member tree is found in every shape, and the hold it makes is clearable | `tests/test_a_second_repository_is_found_in_every_shape.py` (added by this branch, so red on `origin/land/w196` because it is not there; the arm measured **10 failed on the base, 11 passed on the branch**) and `tests/test_a_second_repository_in_every_shape_is_held.py` (**9 failed on the base, 9 passed on the branch**) | `bare-shape-named` — the bare shape is the one the base walk cannot see; `deep-nested-named` is its control that the pair is not measuring nesting in general |

The deny half has no row here because it is **not in this branch**: its only
caller is the patch in row 3, which the self-modification guard refuses.

## What was NOT done, and why

* **The patch was not applied** (row 3): the self-modification guard refuses
  the write without a person's confirmation.
* **No test was run by me** — not a hand-picked selection, not the suite. The
  land stage's caged self-check is the measurement.
* **No real model run was made by me** (the cage removes the keys); the probes
  above are asked for in `scratch/realrun.json`.
* **`git fetch` fails in this cage** (no name resolution), so
  `origin/land/w196` is the local base commit `5b5a9a0ca`, not a freshly
  fetched one.
