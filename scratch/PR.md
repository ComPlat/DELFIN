# A second repository in a member tree is held, in every git shape and every spelling

One package (`nrp`), one landing branch (`wave/w254/nrp-int`, tip `83eccbf6b`),
base `origin/land/w196` (`27c3c9e11`). This file is the lander's report and
becomes the pull-request text.

## Pre-registration — written BEFORE the merge and before any measurement

Recorded here first, so the gap between prediction and data is the finding.

| # | Prediction | Basis |
|---|---|---|
| P1 | Merging `wave/w254/nrp-int` onto `origin/land/w196` produces at most one conflict, in `tests/fixtures/unmounted_capabilities.txt`, and no conflict in product code. | The integrator reports two union resolutions of exactly that file and a clean tree otherwise. |
| P2 | The merge will DELETE the tracked `scratch/PR.md`, because the arm commit `ec8ba08e5` removes it and the base still carries the previous wave's copy. A delete-vs-modify conflict is the honest outcome; the lander keeps its own copy, because the land gate reads this file. | `git ls-tree` shows `scratch/record_final_geometry.py` only under the branch; `git ls-files` shows four files under `scratch/` at the base. |
| P3 | The deny-layer half of the package IS reachable without git history, so a real-run probe can show the change even in a cage that refuses `git add`: on the base `git init --bare` is not on the deny list and the command runs; on the branch it is refused and the refusal names the second-tree route. | `SECOND_TREE_DENY_PATTERNS` is matched against command TEXT by `matches_bash_deny`; no repository is needed to be refused. |
| P4 | An existing git repository is what the *scan* half needs (`stages.uncommitted` calls `nested_repo_roots` then `git status`), so the scan half cannot be shown by a probe whose workspace carries no `.git`. I predict those probes stay null and say so. | The integrator's round 2: all six runs stopped before a repo existed. |
| P5 | The land stage's blank-line-at-top probe finds no test that pins line numbers, because the tests assert on returned paths and status strings, not on source offsets. | The new tests read `uncommitted()`'s return value. |
| P6 | Two commits in the bundle violate the one-`Co-Authored-By` rule: `83eccbf6b` carries the line twice plus an `Agent:` trailer, and merge `aa9549517` carries an `Agent:` trailer. Neither reachable commit is on `origin/main`, so both come in with this bundle. I predict I do NOT rewrite them, and disclose them instead. | `git log --format=%B` over `origin/land/w196..wave/w254/nrp-int`, and the same audit over the base's last 40 commits found none. |

## Decision table

| Item | Decision | Commits | Test | Real run | Reason |
|---|---|---|---|---|---|
| (filled in after the land stage) | | | | | |

## What the land stage measured

(filled in from scratch/landtest/result.json)
