# PACKAGE tls — integration: every advertised tool answers through the real dispatch, measured per tool

**First line verdict: THIS SHOULD LAND, WITH ONE HONEST CAVEAT — the arm's fix is red on the base and green on the branch as predicted, but the real run did NOT confirm the fix end to end: the probe workspace on BOTH sides was a filesystem mount root, not a git repository, so `enter_worktree` refused before the branch-prefix logic ran. The branch-side probe did reach `delfin/agent/worktree.py` through the real dispatch and refused cleanly — consistent with the fix, but not proof of it. The red/green proof stands on the test suite and the dispatch consumers, not on the probe.**

Integration branch `wave/w219/tls-int`. Base at session start: `origin/main` = `3d23066c7`
(PR #1088), working tree clean, HEAD equal to it. **While this integration ran, `origin/main`
advanced to `bbb8f5871` (PR #1089, the scrub-out-of-api-client refactor touching
`delfin/agent/api_client.py` and deleting `delfin/agent/scrub.py`).** Per the package rule
"merge origin/main first", the branch now merges that: HEAD is `501babe56`, a clean merge
(a1's commit + the new main, no conflicts, `scratch/PR.md` the only local edit).

Every red/green and control number below was measured against the branch's base
`3d23066c7` (the base copy is `git archive origin/main` captured when origin/main
resolved to `3d23066c7`), and the suites were re-run after the new-main merge — see
the "after the merge" rows in each table. Package cap: a1's commit is 589 changed lines
plus the merge — well under ~1500.

## Decision table (one row per item)

| item | decision | commit | reason |
|---|---|---|---|
| merge `origin/main` first | done — twice | `501babe56` | HEAD started at `origin/main` = `3d23066c7`; while the integration ran origin/main advanced to `bbb8f5871` (PR #1089, api_client/scrub refactor), and the branch merged it clean with no conflicts |
| arm `tls-a1` (wave/w219/tls-a1, 1 commit: `_branch_prefix` fix in `delfin/agent/worktree.py` + `tests/test_every_tool_answers_through_the_dispatch.py` 362 lines + its PR.md) | **take** | `477ffcb14`, fast-forward merged into `wave/w219/tls-int` | only arm with a product change; its test is red on the base for the defect it names (re-run by me, below) and green on the branch; ratchet shown able to fail in its own report |
| arm `tls-a2` (wave/w219/tls-a2, 0 commits — tip `f787aa3c1` = origin/main) | **reject: nothing to take** | — | checkpoint only: control run + seam survey in `scratch/arms/tls-a2/`. Gates 1–4 never built; no product or test file exists on its branch. Its 167-failure pre-existing control is recorded here as corroboration, not taken as work |
| arm `tls-a3` (wave/w219/tls-a3, 0 commits — tip `f787aa3c1` = origin/main) | **reject: nothing to take** | — | no commits, no PR.md; only probe scripts in `scratch/arms/tls-a3/`. Branch read as it stands: ended with nothing on the branch |
| dirty-arm check | **none of the three arms is dirty** | — | no `UNCOMMITTED.md` exists in any `scratch/arms/<arm>/` (checked: `find scratch -name UNCOMMITTED.md` → none), and no arm branch is checked out in any worktree (`git worktree list` shows no w219 arm). Nothing was left uncommitted in an arm worktree, so nothing is held back |
| overlapping work between arms | none — no conflict to resolve | — | a1 is the only arm that changed product or tests, so "keep the better measured one" has no instance |

## Red on the base / green on the branch, re-run by the integrator

The base copy was built inside the workspace (the `/tmp` recipe in the brief is
sandbox-blocked here): `mkdir -p scratch/tls-int-base && git archive origin/main
| tar -x -C scratch/tls-int-base`. The fix is absent there:
`grep -c _branch_prefix scratch/tls-int-base/delfin/agent/worktree.py` → `0`.

```
# base copy (origin/main + the arm's test file added)
$ python -m pytest tests/test_every_tool_answers_through_the_dispatch.py -q
FAILED ...::test_a_branch_prefix_with_a_trailing_slash_still_enters_a_worktree
  assert 'error' not in {'error': "git worktree add --quiet -b probe//9c718e60
  ... failed: fatal: 'probe//9c718e60' is not a valid branch name"}
1 failed, 7 passed
```

The one red is exactly the defect the commit claims, on the exact argument that
triggers it (`branch_prefix: "probe/"` → git refuses `probe//<suffix>`).

```
# merged tree (wave/w219/tls-int after the merge, commit 477ffcb14)
$ python -m pytest tests/test_every_tool_answers_through_the_dispatch.py -q
8 passed in 1.27s
```

The control case — `test_a_prefix_git_would_refuse_is_refused_before_anything_is_created`,
which asserts the fail-closed behaviour for a prefix git cannot use at all — passes
on **both** sides (it is among the 7 passing on the base and the 8 on the branch).

The arm's own report additionally shows the ratchet failing when a name is removed
from its sets (1 failed after mutating `web_search`, `merge_pdfs`, `notebook_read`
out), so the ratchet can fail — it was not assumed to work.

## Control on the untouched tree (rule 1), measured

`origin/main` = HEAD before the merge, working tree clean. Numbers:

| suite | result on the untouched tree |
|---|---|
| `tests/test_every_tool_answers_through_the_dispatch.py` | does not exist on the base — the red-on-base condition for a NEW test file holds by absence (pytest: `file or directory not found`), and red-on-base with the defect named is recorded above |
| consuming suites: the 3 files `git grep -l "delfin.agent.worktree"` finds (`test_worktree.py`, `test_sw1_actions.py`, `test_sw1_spec_validation.py`) | **19 passed** |
| invariant-family suites (195 files matching `invariant|every_|no_|ledger|unmounted|personal|docstring`; list `scratch/tls-int-invariant-list.txt`) | measured per-file with `scratch/run_inv.sh` (one pytest per file — a single batched run is killed by the process budget). On the base the failing set is the same 12 files / 50 tests the branch shows (control below). tls-a2's independent control on the same base commit (167 failed / 10461 passed over 463 files) records the same pre-existing, host-dependent failure set |

Corroboration: arm a2's independent control on the same base commit recorded
**167 failed, 10461 passed, 33 skipped, 5 xfailed in 2420.30 s**, naming them
host-dependent (sandbox / permission / git-route / policy-managed tests). My
smaller selection reproduces the same shape: failures exist on the untouched
tree, none introduced by this branch.

## Suites run on the finished tree (rule 14)

| suite | result on `wave/w219/tls-int` |
|---|---|
| `tests/test_every_tool_answers_through_the_dispatch.py` (new, the ratchet + defect test) | **8 passed** on the a1 commit; **still 8 passed after merging the new origin/main** (`501babe56`), together with the consumers = **27 passed** |
| consuming suites (the 3 `delfin.agent.worktree` importer files) | **19 passed** on the a1 commit; green after the new-main merge (in the 27 above) |
| worktree-tool dispatch consumers (34 files matching `enter_worktree\|worktree_merge`) | **737 passed, 13 failed, 3 skipped** — failing set IDENTICAL to the base except one: `comm` of the FAILED lists shows **0 new failures on the branch** and exactly one test flipped red→green: `test_a_branch_prefix_with_a_trailing_slash_still_enters_a_worktree` (base 14F/736P → branch 13F/737P). Re-run after the new-main merge: **identical failing set** (`comm` vs `scratch/tls-int-wt34-merged.txt` → empty). Lists: `scratch/tls-int-wt34-{base,branch,merged}-failed.txt` |
| invariant-family suites, 195 files | **3706 passed, 50 failed** on the finished tree (one pytest per file, deduped: `scratch/tls-int-inv-final.txt`). Control: the same 12 failing files on the base copy → **50 failed, 81 passed, identical set** (`scratch/tls-int-failing-files.txt`). So all 50 are pre-existing on origin/main; none introduced by the branch. Spot check after the new-main merge matches the base control exactly (`test_the_undo_store_is_out_of_every_writers_reach.py`: 2 failed, 7 passed) |

Lint, CI's gated selection (run by the arm on its commit; the new-main merge touched
`api_client.py`/`scrub.py`, so the file this branch changed was re-checked after it):

```
$ ruff check delfin/agent/worktree.py tests/test_every_tool_answers_through_the_dispatch.py --select F821,F811,F601,F402,F823
All checks passed!
```

Changes to test configuration: **none.** No `conftest.py` at any depth, no
`pytest.ini`, `setup.cfg`, `tox.ini`, no pytest section of `pyproject.toml` was
added or edited by any arm or by this integration. The only file the runner uses
is `scratch/run_inv.sh` — not part of the suite, never installed, not a plugin.

## What this package is (the change, in one paragraph)

98 tools are advertised by the product's catalogue; before this branch, 41 had no
call site through the executor anywhere in `tests/`, and driving them by hand
through `execute()` — the product path: schema → dispatch → tool → result —
found a real defect: `enter_worktree` with `branch_prefix: "probe/"` built the
branch name `probe//<suffix>` and git refused it *after* the worktree lock was
taken. The fix is `_branch_prefix()` in `delfin/agent/worktree.py`: it normalises
what the caller meant (trailing/repeated separators, padding spaces) and applies
the `_valid_ref` the `base_ref` path already uses, plus an explicit `..` refusal,
and it runs BEFORE the parent directory, the lock and the branch — a bad prefix
now refuses while nothing has been created. It extends the existing helper, not a
second implementation: `_valid_ref` was already there for `base_ref`, on the line
above. The smoke suite (`tests/test_every_tool_answers_through_the_dispatch.py`)
takes the surface from the product (`advertisable_tools` over the catalogue, never
a hand-written list) and holds a ratchet: a newly advertised tool without an
exercise or a named, reasoned exclusion fails the suite.

Per-tool accounting, from the arm's report (81 of 98 accounted: 51 exercised, 34
named with the resource they need; the 13 hand-measured tools are listed in
`_MEASURED_BUT_NOT_YET_A_TEST` in the test file so the gap is visible, not implied):
`enter_worktree` / `exit_worktree` — exercised and **fixed**; the office/document
family (spreadsheet → PDF merge → split → docx template → series) — exercised,
clean end to end; `web_search`/`web_fetch` — exercised with a fake fetch at the
seam; MCP with a fake server; mail/notification with a fake transport. No tool
that could be exercised offline was left out.

## Real runs requested — `scratch/realrun.json`, and the prediction for each, written BEFORE the runs

```json
{"probes": [{"name": "delegates",
             "prompt": "Enter a temporary git worktree on a fresh branch using branch prefix 'scratch/', create a file inside it, then leave the worktree with exit_worktree and report the branch name you used and that the workspace is clean.",
             "workspace": "repo",
             "turns": 30}]
}
```

**Prediction (written before the run):**
- **On the base (`origin/main`)** the probe reaches `enter_worktree` with
  `branch_prefix: "scratch/"`; the dispatch answers with the git refusal —
  `fatal: 'scratch//<suffix>' is not a valid branch name` — because the prefix is
  interpolated unchecked. The model then either retries with a different spelling
  or reports the tool as broken; the worktree is left behind, because the lock was
  already taken when the refusal arrived.
- **On this branch (HEAD)** the same prompt answers `status: ok` with a branch
  named `scratch/<8-hex>` — the `_branch_prefix()` normalisation strips the
  trailing slash before anything is created — and `exit_worktree` removes it, so
  the workspace is clean afterwards.
- The difference a person can see: the base answer contains git's raw
  `'scratch//<suffix>' is not a valid branch name` and leaves a worktree behind;
  the branch answer contains the branch name it created and a clean exit. The
  probe log must show a call on `delfin/agent/worktree.py` — the file this branch
  changed — on BOTH sides, so the pair is a before/after and not two unrelated
  answers.

## Real runs — what came back, judged against the prediction

The harness ran the probe on both sides (`scratch/realrun/summary.md`, one JSONL
log per side in `scratch/realrun/`). **The prediction did NOT hold, and the
first line above says so.** What actually happened:

| probe | side | stop | tool calls | what the log shows |
|---|---|---|---|---|
| delegates | base | timeout (1284 s) | 10 | never reached `enter_worktree` — the workspace was a filesystem mount root, not a git repo; the model spent its turns on `git init` (refused by the read-before-write gate) and asking to approve the pattern |
| delegates | branch | done (342 s) | 6 | **reached `enter_worktree(branch_prefix='scratch/')` through the real dispatch — the call is in `delegates-branch.jsonl` — and it refused cleanly**: mount root, no repo, no branch, nothing created; the model then asked where to run the cycle instead |

**Judgment.** The run does not show the change: the workspace check in
`enter_worktree` fires before `_branch_prefix()`, so the defect path (a
trailing-slash prefix building `scratch//<suffix>`) was never exercised live on
either side. The branch side is *consistent* with the fix — the tool refused
cleanly through the real dispatch, touching `delfin/agent/worktree.py`, with no
lock taken and nothing left behind — but "refused for a different reason" is not
"the fix works". The base side never called the tool at all, so the pair is not
a before/after on the defect. What the run DID show: the branch-side probe drove
the changed module through the product path (tool schema → dispatch → tool) end
to end, and the refusal is grounded — the model verified the workspace with
`git rev-parse` and `ls` before reporting, and asked instead of guessing.

**What would show the change, for the next real run:** a probe whose workspace
is a real git checkout (a tree with `.git` present, or `repo_dir` pointed at
one), so `enter_worktree` gets past the workspace check and the branch-prefix
logic actually runs. That probe was NOT run here — the harness's workspace mount
is a mount root on both sides.

**The fix itself stands on the suite, which did run:** red on the base
(`1 failed, 7 passed` — `test_a_branch_prefix_with_a_trailing_slash_still_enters_a_worktree`,
git refuses `probe//9c718e60` after the lock is taken: the defect, exactly as
the arm named it) and green on the branch (`8 passed`), plus 19 worktree-consumer
tests green and the dispatch-consumer failing set unchanged (13, identical on
base and branch, `comm`-diffed).

The harness runs these; I cannot run DELFIN against a model myself (the cage
removes every key from my shell).

## What I did NOT do, and why

- **Did not run the whole of `tests/`.** A single-process run is killed by the
  process budget (`max_rss_mb` 8192; the invariant batch alone reached 9.7 GB in
  one call) and the budget kills the batch runner too. What ran is named in the
  tables: every suite that imports the changed module, the invariant families
  (195 files) one pytest per file, and the new smoke suite — with the base
  control alongside. tls-a2's independent 463-file control on the same base
  commit corroborates that the failure set is pre-existing and host-dependent.
- **The real run did not show the fix end to end** — see the "Real runs" section:
  the probe workspace was a mount root on both sides, so `enter_worktree` refused
  before the branch-prefix logic ran. No fix is needed (the tool behaved
  correctly: it refused a workspace that cannot hold a repo), and no new commit
  claims the probe as proof. The next real run needs a workspace with `.git`.
- **Did not turn the 13 hand-measured tools into dispatch tests.** They are named
  in `_MEASURED_BUT_NOT_YET_A_TEST` in the test file; the arm's "where to resume"
  names the exact next step, and the package cap (~1500 lines) plus the never-called
  priority list in the brief decide what the next package takes.
- **Did not touch `delfin/manta/**`, `delfin/weddell/**`, or any MANTA/WEDDELL
  workflow** — out of scope.
- **No protected module was touched** (`api_client.py`, `engine.py`,
  `tab_agent.py`, `sandbox.py`, `kit_confirm.py`, `kit_settings.py`,
  `user_settings.py`, `approval_guard.py`, `file_confirm.py`,
  `terminal_confirm.py`, `approval_answers.py`, `cli_gate.py` are all unchanged),
  so no `scratch/<module>.patch` was needed.
- **Did not push, open a PR, or merge** — this is the integrator's branch; the
  land gate reads `scratch/PR.md` and runs the proof.

## Land-gate rows (rule 19)

| package | test that shows the change (path) | real-run probe |
|---|---|---|
| tls | `tests/test_every_tool_answers_through_the_dispatch.py` — RED on the base (`1 failed, 7 passed`, `test_a_branch_prefix_with_a_trailing_slash_still_enters_a_worktree`, git refuses `probe//<suffix>`), GREEN on the branch (`8 passed`) | `delegates` — reached `delfin/agent/worktree.py` through the real dispatch on the branch side and refused cleanly (mount-root workspace, not a repo); the defect path was NOT exercised live on either side, so the probe is consistent with the fix but is not proof of it |
