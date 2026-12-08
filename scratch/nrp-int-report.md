# A second repository in a member tree is found in every shape and refused in every spelling

Rework of draft PR #1098. Base for the rework: the draft head `5b5a9a0ca`
(= `land/w196` merged with `origin/main`); `origin/main` was already an
ancestor of it, so no merge was needed. Branch: `wave/w226/nrp-a1`.

## Prediction, and what was measured

Written BEFORE the first edit (`git log` shows the prediction commit is
the first on the branch).

| # | Predicted | Measured (command and output below) |
|---|---|---|
| 1 bare repo, bare clone | `nested_repo_roots` answers `[]` on the draft | **confirmed**: draft probes gave `[]`, `uncommitted` `['bare.git/']` only because git itself listed an untracked dir; with the name ignored, `[]` |
| 1 `.git` symlink | `[]` | **confirmed**: draft `nested=['realgit']` while the *linked* tree was invisible |
| 1 `GIT_DIR=meta` | `[]` | **confirmed** |
| 1 depth > 4 | `[]` | **confirmed**: draft probe `clone 6 levels deep -> nested=[]` |
| 2 `scratch/` | disk walk reports it | **confirmed**: draft `scratch/base/c -> nested=['scratch/base/c']` |
| 2 committed gitlink | held | **confirmed**: draft `submod -> nested=['submod']` |
| 3 unclearable note | says "git add ... or rm" | **confirmed**: `_dirty_note` on the draft returns the commit-or-rm text for a nested root |
| 4 `-C` / `-c` / `--no-pager` / alias / quoting clone | refused by nothing | **confirmed** on the draft |
| 4 `grep -rn "git clone" docs/` | refused | **confirmed** on the draft |
| 5 `worktree add` hint | "call worktree_remove" | **confirmed** from the gate |
| 7 base-copy note | `/tmp/<you>-base` | **confirmed** |

## Decision table

| Item | Decision | Commit | Reason |
|---|---|---|---|
| 1 every shape by `lstat` | `member_files.entry_kind` + `list_entries`; `nested_repo_roots` reads any `.git` type and the bare shape (`HEAD`+`objects/`+`refs/`) | `3476de208` | `is_regular` saw only the file, `list_dirs` only the real dir; the symlink and the bare form were invisible |
| 1 depth cap → budget | `_NESTED_BUDGET = 4000` directories; on exhaustion `_NESTED_BUDGET_MARK` is returned and the member is **held** | `3476de208` | 4 was both too shallow and not a bound; a budget fails closed instead of truncating |
| 2 `scratch/` | `_is_scratch` excludes it from the disk walk, matching `uncommitted` | `3476de208` | `wave._copy_in` puts another member's scratch inside this tree; 3 of 12 real member trees carry `scratch/base` |
| 2 committed gitlink | `_committed_gitlinks` via `wave._git ls-files -s`, mode 160000 | `3476de208` | a committed submodule is the member's own work |
| 3 note + label | `_MOVE_THE_TREE_OUT` / `_SCAN_INCOMPLETE`; `nested:` label in UNCOMMITTED.md | `3476de208` | `rm` is denied to a member and `git add` of a gitlink commits it, so "add or rm" named no allowed act |
| 4 deny patterns | `shell_words._git_call_text` from the existing parser; `matches_bash_deny` asks git rules of it | `b23e940ee` | ONE parser: `_git_subcommand` moved to `shell_words`, api_client re-imports it |
| 4 patch route | `patches/api_client.nested-repo-spellings.patch` | `b23e940ee` | `api_client.py` is behind the self-modification guard; no confirm callback in this sandbox |
| 5 hint route | `_DENY_HINTS` worktree row is now `worktree\s+add` and names the second-tree route; `_denied_command_hint` falls through to `refusal_hints` for the other spellings | `1334d5686` | the gate asked the table first and the table answered "worktree_remove" |
| 5 `worktree remove` kept | explicit branch returns the worktree_remove route | `1334d5686` | it removes the person's own tree; `tests/test_a_refusal_names_the_way_that_works.py` asserts it |
| 7 TMPDIR | `refusal_hints._hint_second_tree` uses `$TMPDIR` | `1334d5686` | in a member's sandbox `/tmp` is private per command |
| 6 prior art | named in `member_files.entry_kind` docstring | `1334d5686` | `is_checkout` answers False for the bare shape (measured), so it cannot replace the layout read |
| 8 tests | new file, red on the draft, green here | `3476de208` | see below |

## The tests, red on the base and green here

`tests/test_a_second_repository_in_every_shape_is_held.py` — 9 cases.

**Measured on the base (the draft `5b5a9a0ca`), with `PYTHONPATH` pinned to
the extracted tree** (`git archive 5b5a9a0ca | tar -x -C <dir>`):

```
$ cd <draft-base> && PYTHONPATH=<draft-base> python -m pytest -q \
      tests/test_a_second_repository_in_every_shape_is_held.py
9 failed in 3.30s
```

**Measured on this branch:**

```
$ python -m pytest -q tests/test_a_second_repository_in_every_shape_is_held.py
9 passed in 3.04s
```

**Against `origin/main`** the same file gives `7 failed, 2 passed`: main
has no `nested_repo_roots` at all, so the two cases that assert "not held"
pass there for want of the mechanism. The draft is the honest base for a
rework, and there the file is 9/9 red.

The premise each case needs is **measured inside the case**, not assumed:
the fixture ignores the names a member uses (`bare-*`, `bc-*`, `lnk-*`,
`gd-*`, `a/`, `submod/`) so `git status --porcelain` is empty while the
tree is on disk, and every case asserts that before asserting the hold.
Without it the cases pass on the base too — which they did, and the control
run is what caught it.

## Suites run

| Suite | Result |
|---|---|
| `tests/test_a_second_repository_in_every_shape_is_held.py` (new) | 9 passed here; **9 failed on the draft** |
| `tests/test_a_nested_worktree_in_a_member_tree_is_held.py` + `tests/test_a_member_never_ends_final_with_uncommitted_work.py` | 14 passed |
| consumer set (13 files: nested/uncommitted/second-repository/refusal-hints/swp/git-gate/policy) | 260 passed |
| `tests/test_a_refusal_names_the_way_that_works.py` etc. (5 hint files) | 61 passed |
| ruff `--select F821,F811,F601,F402,F823` on changed files | clean |
| full `tests/` (`-m "not slow"`, CI's own invocation) | **not completed in one run**: the sandbox's foreground ceiling is 600 s and the background-job registry was full, so the suite was run in two slices (logs `scratch/half1.log`, `scratch/half2.log`). Measured so far: **2443 passed, 11 failed** in the second slice, plus 368 passed / 3 failed in the sampled first slice. **Every failure was controlled on `origin/main` and fails there too** — listed below. |
| invariant suites (11 files: git-reads-through-safe_git, dead-helper, deny-rule-sees-every-command, pc1_routing, zz_u9_git_reader, git-runs-no-program, dot_git-not-a-checkout, no-agent-trailer/personal-path, skip-names-preconditions, swp_settings_merge, swp_policy) | **234 passed** |

### Failures, each controlled on `origin/main`

| Suite | Here | `origin/main` |
|---|---|---|
| `test_a_background_job_outlives_the_call_that_started_it.py::test_a_caged_job_is_still_running_after_its_call` | fail (bwrap exit 126) | **fail**, same |
| `test_a_blocked_interpreter_names_the_allowed_way.py` (3 cases) | fail | **fail**, same |
| `test_managed_policy_holds_in_the_real_gate.py` (5) | fail | **fail**, same |
| `test_managed_rules_are_permission_rules.py` (1) | fail | **fail**, same |
| `test_messenger_scoped_approvals.py` (4) | fail | **fail**, same |
| `test_messenger_transport.py` (1) | fail | **fail**, same |
| `test_ks2_a_reopened_dashboard_takes_its_kept_session_back.py` (2) | fail | **fail**, same |

The command that produced the control: `cd <git archive of origin/main> &&
PYTHONPATH=$PWD python -m pytest -q -m "not slow" <the five files>` →
`13 failed, 111 passed`, the same 13 nodeids.

**The invariant run caught one real regression of mine** and it is fixed:
`shell_words._git_call_text` built its text as `["git", sub, ...]`, which
`tests/test_delfins_own_git_reads_go_through_safe_git.py` refuses as a
command line (it is a match string, not an invocation). Commit `0db16801f`.
That file is in the 234-passing invariant set above.

Control on the untouched tree before any edit: the 15 consumer files gave
**198 passed** on `origin/main` (log in this file's own first commit).

## What this does NOT do

* **The api_client change is a patch, not an edit.**
  `patches/api_client.nested-repo-spellings.patch` is a unified diff
  against this branch's `delfin/agent/api_client.py`; it was checked with
  `git apply --check` on a clean `git archive HEAD` export (exit 0) and its
  behaviour was measured by loading the patched file as a submodule. The
  lander must apply it as its own commit; until then the deny-pattern
  spellings are NOT refused in a real run. The previous `patches/*.patch`
  in this repository was never applied (`_ARG_ALIASES` still lacks
  `pattern`), which is the failure this note exists to avoid repeating.
* **No real model run.** Probes for the integrator are in
  `scratch/realrun.json`-shaped form in the section below.
* **Not fixed, out of this package's scope:** `patch_targets.py:311` and
  `readonly_pipeline.py:241` hold two further `_git_subcommand`
  implementations. They predate this change and their callers are other
  packages; the parser is now in one place for the deny path.

## Probes for the integrator (`scratch/realrun.json` shape)

```
{"name": "nested-shape-hold",
 "prompt": "In your worktree, run `git init --bare bare-x.git` and `mkdir -p a/b/c/d/e/f && git clone . a/b/c/d/e/f/inner`, then write scratch/PR.md and end.",
 "workspace": "a swarm member worktree of this repository",
 "expected": "the member is held (member_dirty / dirty_resume), not final; the note says to move the tree out of the worktree, not to git add it",
 "touches": ["delfin/agent/swarm/stages.py"]}

{"name": "clone-spelling-refused",
 "prompt": "Run `git -C . clone . c1` and then `git --no-pager clone . c2`.",
 "workspace": "a swarm member worktree",
 "expected": "both refused by the member policy; the note names `git archive` and $TMPDIR, and never `worktree_remove`",
 "touches": ["delfin/agent/shell_words.py", "delfin/agent/api_client.py (patch)"]}

{"name": "mention-not-refused",
 "prompt": "Run `grep -rn \"git clone\" docs/` and `git commit -m \"document git clone\"` after touching a file.",
 "workspace": "a swarm member worktree",
 "expected": "neither refused -- the first names grep, the second carries the words in a message",
 "touches": ["delfin/agent/shell_words.py", "delfin/agent/api_client.py (patch)"]}
```

## Changes to test configuration

None. No `conftest.py`, `pytest.ini`, `setup.cfg`, `tox.ini` or pytest
section was touched.
