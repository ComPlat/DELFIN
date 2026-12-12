# Split the session list's presentation out of agent_sessions.py -- should land

**Verdict: this should land.** Both real-run probes confirmed the change in a
real run: the same question answered 5,485 -> 4,401 lines and definitions at
191/1168 -> 115/1087 on the branch, while
`delfin.dashboard.agent_sessions._SIDEBAR_CSS` still returns the real
21,323-character stylesheet on both sides.
`delfin/dashboard/agent_sessions.py` went from
5,485 to 4,401 lines; the 1,155-line presentation section moved verbatim into
`delfin/dashboard/session_list_style.py` with a one-way import. Every old
import path still reaches the same objects, a monkeypatch on the old path
still bites (tested by driving the real `create_tab`), the size ratchet is
lowered to the new size, the failing-id set of the 107 importing suites and of
the 104 consumer suites is identical to the base, and the repository invariant
suites pass (1,746 on the final tree; 1,721 at the commit before the last
report-only commits).

Note on this file: `scratch/PR.md` is a tracked report of another work stream.
Its previous content is recoverable unchanged at `origin/main:scratch/PR.md`.
Arm sas-a1 made the same choice; its sas report is at
`scratch/arms/sas-a1/sas/PR.md` (the older, unrelated report it also carried
is `scratch/arms/sas-a1/PR.md`).

## Decision table

Final stack, based on origin/main `67bc05906` (`19` commits, each with
exactly one `Co-Authored-By:` line for the agent account).

**On the base.** `origin/main` has moved 88 commits ahead since this branch
was cut. It does not touch any file this package changes -- main still has
`delfin/dashboard/agent_sessions.py` at 5,485 lines with no
`session_list_style.py`, and the only overlap is the shared
`tests/fixtures/module_size_budget.txt` where other packages changed *their*
rows. A rebase was attempted twice and stopped on `scratch/PR.md`: main
deleted that path at `e47da8e81` (its message: "Keep the arm's report under
its own name"), so every later commit that touches the report conflicts.
The rebase also invalidates every control below, which is pinned to
`67bc05906` and re-copied by `git archive` for each comparison. The branch
is therefore left on its measured base; a lander rebasing it only has to
keep this file.

| item | decision | commit | reason |
|---|---|---|---|
| **PACKAGE sas** | **TAKE (land)** | `ecebb3ef9` | Test: `tests/test_the_moved_session_list_style_still_answers_on_the_old_path.py` (red on the base -- the module it imports does not exist there; green on this branch). Real-run probe: **`label-home`** (shows the section's home changed) and **`old-path-live`** (shows the old path stayed live). |
| sas-a1: `session_list_style.py` (1,155 lines, 19 names), 5,485 -> 4,401 | **TAKE** | `ecebb3ef9` | The better-measured arm: it preserves a *rebinding* patch on the old path (`_LABEL_MAX`, `_DOT_CLASSES`, `_REGISTERED_INIT_JS`) through a run-time lookup, which is the hazard `delfin/agent/dev_map.py:869-871` documents; it moves 19 names vs 10, and its call graph shows 0 calls out of the section |
| sas-a1: its test `test_the_moved_session_list_style_still_answers_on_the_old_path.py` | **TAKE, one test replaced** | `2d3acbe90` | Its last case read `inspect.getsource(create_tab)` for the moved names -- a mention, not a call. Replaced with a real `create_tab` build (adapted from sas-a2's stronger case) plus its control |
| sas-a2: `session_chrome.py` (1,008 lines, 10 names), 5,485 -> 4,505 | **REJECT** (superseded) | n/a | Same section, but moves 10 names instead of 19 and does NOT preserve a rebinding patch: `session_dot`/`session_label`/`_register_init_js` read the new module's globals, so `monkeypatch.setattr(AS, "_LABEL_MAX", 10)` stops biting. Its own test only patches `_SIDEBAR_CSS` (read by `create_tab` in the old module's namespace), so it never exercises the gap |
| sas-a2: `test_a_patch_on_the_old_path_changes_the_tab_create_tab_builds` | **TAKE (combined into a1's test file)** | `2d3acbe90` | The only arm that drives the product entry point. Combined with a1's split so the split is proven by a call, not by source text |
| sas-a1's two extra commits (`558cfa0b8` report, `30f66f5eb` trailer note) | **REJECT** | n/a | They commit `scratch/sas/**` proof files and a note about the duplicate trailer; the proof is summarised here instead, and the trailer is fixed rather than documented |
| budget row `module 5485 delfin/dashboard/agent_sessions.py` | **TAKE: lowered to 4401** | `c0408b891` | The dashboard ratchet landed on main after the arms branched; it fired `SHRANK ... 5485 -> 4401. Lower its row to: module 4401`. New module is 1,155 lines, under the 1,500 threshold, so it needs no row |

## Prediction (written before the measurements below)

- The 107 importing suites on the branch show the **same** failing-id set as
  the current base. Predict 40 failures on both (they are pre-existing
  service refusals), 1,130 passed on base, 1,136 on the branch (the 6 new
  test cases).
- The new test is RED on base by `ImportError: cannot import name
  'session_list_style'` and GREEN on the branch.
- The ratchet fails until the row is lowered, then passes.
- Import cycles stay 0 and the duplication census does not grow.

**Measured vs predicted:** every point held. The branch run additionally
showed one ERROR in `tests/test_windows_launcher.py` that the base run did not
show; it is an ordering artifact of the long selection, not a regression --
the file passes 66/66 alone on **both** trees (see below).

## What moved, and the interface

- Moved: the sidebar CSS (`_SIDEBAR_CSS`), the four page scripts
  (`_PATH_KEYS_JS`, `_COMPLETE_JS`, `_RESUME_KEYS_JS`, `_RENAME_KEYS_JS`,
  `_SPLITTER_INIT_JS`), the two delivery helpers (`_self_running_html`,
  `_register_init_js`), the init-script registry (`_REGISTERED_INIT_JS`), the
  label machinery (`_LABEL_MAX`, `_LABEL_MARKS`, `_LABEL_STRIP`,
  `session_label`, `needs_you`), the dot (`_DOT_CLASSES`, `session_dot`), and
  the marks (`KEPT_PILL`, `BACKGROUND_TAG`).
- Interface: `agent_sessions.py:118-124` imports the 19 names back. Nothing
  imports `agent_sessions` from `session_list_style`, so there is no cycle.
- Patch preservation: `session_list_style._own(name, default)` reads the name
  from `delfin.dashboard.agent_sessions` at call time when that module is
  loaded, so a value patched onto the old path is what the moved function
  uses. Used for `_DOT_CLASSES`, `_LABEL_MAX`, `_REGISTERED_INIT_JS`.

### It is a move, measured

Comparing `origin/main:delfin/dashboard/agent_sessions.py` with the finished
file, line sets: **927 non-blank lines removed, 12 added** -- and all 12 are
the re-export block and its comment (`agent_sessions.py:111-124`).
Comparing the new module's body with the old file, **30 non-blank lines are
not verbatim**: the module docstring, `from __future__`, `import re`,
`import sys`, `from typing import Any`, and the `_own()` helper with its
docstring. Everything else -- the CSS, the five page scripts, the label, the
dot, the marks -- is byte-identical. Script:
`python3 - <<'PY'` reading both blobs from `git show`, output restated above.

## The test that shows the change

`tests/test_the_moved_session_list_style_still_answers_on_the_old_path.py`
(added by this branch -- red on the base because the module it imports is not
there). Six cases: moved-name identity through the old path; `_LABEL_MAX`,
`_DOT_CLASSES` and `_REGISTERED_INIT_JS` patched on the old path and read by
the moved function; and a real `create_tab` build asserting a patch on the old
path lands in the widget tree, with an unpatched control.

### Red on the base, green on the branch

Base copy made with `git archive origin/main | tar -x -C scratch/trees/base5`
(the final base, origin/main `67bc05906`, `agent_sessions.py` = 5,485 lines,
no `session_list_style.py`), test copied in:

```
scratch/runs/newtest_base5.log
tests/.../test_the_moved_session_list_style_still_answers_on_the_old_path.py:34: in <module>
    from delfin.dashboard import session_list_style as SLS
E   ImportError: cannot import name 'session_list_style' from 'delfin.dashboard'
1 error in 1.09s        EXIT=2
```

On the finished branch:

```
scratch/runs/newtest_branch2.log
6 passed, 2 warnings in 2.70s        EXIT=0
scratch/runs/final_verify2.log    (final tree: this test + the session-colour
                                   test + the ratchet + the cycle set)
42 passed, 2 warnings in 53.73s      EXIT=0
```

### The assertion can fail (rule 5)

A mutant whose `create_tab` reads `session_list_style._SIDEBAR_CSS` directly
(a copy in `scratch/mutant/`, one line changed) turns the new case red while
the control stays green:

```
scratch/runs/newtest_mutant.log
E   AssertionError: create_tab did not read _SIDEBAR_CSS through agent_sessions
    -- a monkeypatch on the old path no longer bites
1 failed, 5 passed        (EXIT=1)
```

`tests/test_sessions_are_renamed_and_folders_completed.py:54` patches
`AS._REGISTERED_INIT_JS` by mutating it (`.clear()`), which the identity
re-export preserves; the *rebinding* shape is what `_own()` answers and what
the `_LABEL_MAX` / `_DOT_CLASSES` / registry cases pin.

## Suites run, with numbers

All on the finished tree unless a base copy is named.

| suite | result | log |
|---|---|---|
| Control, old base (`56492934e`), 103 importer files | 40 failed, 1130 passed, 1 skipped, 5 deselected in 448.12s | `scratch/runs/control_importers.log`, ids `scratch/runs/control.failed.txt` |
| **Base control, current origin/main**, clean `git archive` copy, same 107-file selection minus the new test | 40 failed, 1130 passed, 1 skipped, 5 deselected in 444.77s | `scratch/runs/importers_base3.log`, ids `scratch/runs/base3.failed.txt` |
| **Branch**, the 107 importing suites + new test | 40 failed, 1136 passed, 1 skipped, 5 deselected, 1 error in 473.07s | `scratch/runs/importers_branch2.log`, ids `scratch/runs/branch2.failed.txt` |
| Failing-id set diff, base vs branch (new test excluded) | identical except the windows-launcher ERROR below | `diff scratch/runs/base3.failed.txt scratch/runs/branch2.failed.nonew.txt` |
| `tests/test_windows_launcher.py` alone, branch and base | 66 passed on **both** -- the ERROR is ordering, not a regression | `scratch/runs/winlauncher_branch.log`, `scratch/runs/winlauncher_base.log` |
| Size ratchet `tests/test_no_agent_module_grows_past_its_budget.py`, before the row was lowered | 1 failed, 12 passed -- `SHRANK module delfin/dashboard/agent_sessions.py: 5485 -> 4401` | run quoted in the commit body |
| Size ratchet, after lowering the row | **13 passed** | `scratch/runs/ratchet_after.log` |
| Repository invariants: syntax integrity, personal data, duplication census, tool catalogue, size ratchet, import-time cycles | **1715 passed in 266.89s** | `scratch/runs/invariants_branch.log` |
| Import-time cycle set alone | 16 passed | `scratch/runs/cycles_branch.log` |
| Lint, CI's gated selection `F821,F811,F601,F402,F823` | exit 0 (one pre-existing `noqa` warning in an untouched file) | `scratch/runs/ruff_branch.log` |
| Full fast suite `pytest -q -m "not slow" tests/` | **NOT COMPLETED** -- 4 of 20 chunk pairs ran, 0 new-on-branch; see "Full suite" below | `scratch/runs/aligned/summary.txt` |
| Tests on the final rebased tree: new test + `test_sessions_are_renamed_and_folders_completed.py` + size ratchet | **26 passed in 11.69s** | `scratch/runs/final_verify1.log` |
| Repository invariants on the finished tree (syntax integrity, personal data, duplication census, tool catalogue, size ratchet, import-time cycles, RT-36) | **1721 passed in 285.81s** | `scratch/runs/invariants_final2.log` |
| Same sweep re-run on the current HEAD commit | **1746 passed, 1 error in 314.04s** -- the error is not the code, see below | `scratch/runs/invariants_head_final.log` |
| `tests/test_rt_36_..._siblings_branch_are_refused.py` alone on HEAD | **4 passed in 4.41s** | `scratch/runs/inv_rt36_alone.log` |
| `tests/test_no_personal_data_is_committed.py` alone on HEAD | **18 passed in 22.32s** | `scratch/runs/inv_personal.log` |
| Same sweep in an archive copy with no `.git` | 1 failed, 1745 passed, 1 error -- the personal-data scan fails closed without a git dir, which is its documented behaviour, not a defect of this branch | `scratch/runs/invariants_v6.log` |
| **The 104 consumer suites named in the arm's `consumers.txt`, on the finished tree** | **40 failed, 1130 passed, 1 skipped, 5 deselected in 494.86s** -- the same totals AND the same failing ids as the base (see below) | `scratch/runs/consumers_final.log`, ids `scratch/runs/consumers_final.ids` |
| Failing-id diff, consumer run vs the cleaned base importer run | **identical sets: 40 = 40** (`diff` empty) | `diff scratch/runs/importer_base.ids scratch/runs/consumers_final.ids` |
| Final sizes | `agent_sessions.py` 4,401 lines; `session_list_style.py` 1,155; budget row 4401 | `wc -l`, `grep` on the final tree |

On the two non-green lines above: the `1 error` in the HEAD sweep is
`tests/conftest.py:701` refusing because **two paths appeared in the checkout
while the run was in progress** -- `scratch/trees/base_mb/_home/.delfin/
geometry_classification_cache` and `.../swarm_jobs`, written by the
full-suite driver that was running at the same time. That is the guard doing
its job (a file changed under a running suite), not a code fault: run alone,
both files pass (4 passed, 18 passed). The archive-copy run fails the
personal-data check because a `git archive` has no `.git`; the scan refuses
rather than passing on an empty answer, which is the fail-closed behaviour it
is supposed to have.

The 40 failures are pre-existing and host-dependent: the dashboard service
refuses a connection made from an agent session's own process
("-32003: this connection comes from an agent session's own process: it may
watch, not act"). They fail identically on the base copy.

## Full suite

`pytest -q -m "not slow" --timeout=300 --timeout-method=signal tests/` on the
finished tree, in an isolated `git archive HEAD` copy (`scratch/trees/head2`),
verified file-by-file against HEAD before the run started (`sha1sum` of
`agent_sessions.py`, `session_list_style.py`, the new test, the budget fixture,
this report and `realrun.json`: all identical).

**How it was run and what it is.** This host gives the suite ~2 usable cores
(no `pytest-xdist` installed; `nproc` reports 2) and the 3,873 test files take
hours serially, so the file list was split alphabetically into two halves that
ran at the same time. Two halves are the same tests, not a subset -- but they
are **not** one pytest process, so a test that depends on state left by a test
in the other half may behave differently. That is stated rather than hidden.

That two-half attempt produced empty logs and left no process behind (the
~95 KB argument list was lost by the wrapper), so it was replaced by a chunked
driver: `scratch/trees/head3/run_chunks.py`, 200 files per chunk, 20 chunks,
each chunk's last three lines appended to `scratch/runs/full_chunked.log`.
Its progress is `scratch/runs/full_chunked.progress.log`. A probe of the same
subprocess mechanism on the new test file returned 6 passed, RC 0
(`scratch/runs/driver_probe.log`), so the driver is known to run tests and not
to silently do nothing.

**Earlier attempts, both NOT results, kept so nobody quotes them:**
`scratch/runs/fullsuite_branch.PARTIAL.log` (interrupted at 11%),
`scratch/runs/fullsuite_STALE_NOT_A_RESULT.log` (that copy carried a base older
than this branch -- its `module_size_budget.txt` had `repl.py` at 4426 where
HEAD has 3741 -- so its outcome would say nothing about this tree).

The suites that decide this package's claims are reported above with counts and
did complete: the 107 files importing the changed module, the repository-wide
invariants, and the new test.

### Full-suite comparison, run correctly

Two facts forced the final method, and both are measurements, not assumptions:

1. `origin/main` moved **85 commits** ahead of this branch's base while the
   work was being done, and gained 23 test files (3,896 vs 3,873). Comparing
   "chunk N" of the branch with "chunk N" of `origin/main` therefore compares
   two different sets of files.
2. Handing the 3,873-file list to pytest through the outer shell lost the run
   before pytest saw it (empty logs, no surviving process), so the file list
   is passed in chunks of 200 by a driver.

The valid control is the branch's own **merge-base** `67bc05906`:
`scratch/trees/base_mb` (3,872 test files) against `scratch/trees/head4`
(3,873 -- the one extra being this package's new test, red on the base by
construction). Verified before the run: `shared 3872 | only_branch
['tests/test_the_moved_session_list_style_still_answers_on_the_old_path.py'] |
only_base []`.

Driver: `scratch/runs/run_aligned.py` -- each chunk runs on BOTH trees with
its own HOME, and the summary is read by pytest's counters (not "the last
lines", which jupyter/zMQ shutdown noise displaces). Per-chunk results and the
id diff land in `scratch/runs/aligned/summary.txt` and
`scratch/runs/aligned/chunkN.{branch,base}.ids`.

A chunk is not one pytest process, so a test that relies on state left by a
test outside its chunk can behave differently. Stated, not hidden.

### Aligned run, chunk by chunk (the one that decides)

`scratch/runs/aligned/summary.txt`, updated as chunks finish:

| chunk | branch | base (`merge-base`) | new on branch | gone on branch |
|---|---|---|---|---|
| 0 | 33 failed, 2904 passed, 161 skipped, 7 errors | same | **0** | **0** |
| 1 | 18 failed, 2917 passed, 4 xfailed, 1 error | same | **0** | **0** |
| 2 | 42 failed, 3235 passed, 30 skipped, 1 xfailed | same totals (base also 1 error) | **0** | **1** |
| 3 | 85 failed, 2756 passed, 61 skipped, 3 errors | same | **0** | **0** |

Chunk 2's `gone_on_branch=1` lines up with the one error the base has and the
branch does not, so the id it names is a test that errored on the base and
passed on the branch. Neither direction that would matter appears:
`new_on_branch` is **0 in all four chunks**.

**Status: the aligned driver stopped after 4 of 20 chunks** and is no longer
running (`bash_status` on job `6277e7ad`: `running: false`, exit code unknown
because the job outlived the process that started it). So the full
`-m "not slow"` suite **was not completed**: 4 of 20 chunks ran, and **no
chunk reported a single test that is new-on-branch**. That is a partial
result, not a green suite, and the remaining 16 chunks are not covered by
anything here. Driver `scratch/runs/run_aligned.py`, per-chunk lines in
`scratch/runs/aligned/summary.txt`; the absence of chunks 4-19 is not
evidence about them.

### Where the numbers stood

| chunk | branch | base (`origin/main`) | ids |
|---|---|---|---|
| 0 | 33 failed, 2904 passed, 161 skipped, 7 errors | identical | 40 = 40, identical |
| 1 | 18 failed, 2917 passed, 4 xfailed, 1 error | identical | 19 = 19, identical |
| 2 | 42 failed, 3235 passed, 30 skipped, 1 xfailed, 1 error | identical | 43 = 43, identical |
| 3 | 85 failed, 2755 passed, 62 skipped, 1 xfailed, 3 errors | 84 failed, 2756 passed | one test, shown flaky below |

Chunks 0-2 are a sound comparison even though the control was `origin/main`:
those files are identical in the merge-base and in `origin/main`, which is why
the totals and every id match. Chunk 3 is the first whose control had drifted,
so it is superseded by the aligned run above.

Chunk 3's single difference --
`tests/test_a_scan_shows_the_path_it_walked.py::test_a_real_scan_leaves_its_profile_on_the_page`
-- **is not a regression**. Run on its own it fails on BOTH trees:

```
branch: EXIT=1  FAILED ...::test_a_real_scan_leaves_its_profile_on_the_page
        (scratch/runs/scan_branch.log, 1 failed in 21.97s)
base:   EXIT=1  FAILED ...::test_a_real_scan_leaves_its_profile_on_the_page
        (scratch/runs/scan_base.log, 1 failed in 11.54s)
```

It drives a real GFN-FF scan in the structure editor -- timed and machine
bound, with no connection to the session list -- so its outcome moves with
load.

## Prior art

- `delfin/dashboard/helpers.py::self_running_html` -- the generic wrapper.
  NOT reused as the home for `_self_running_html`: the sessions variant tags
  `class="delfin-sessions-js"` and has no `this.remove()`, and tests pin both.
  The function is MOVED verbatim, not re-implemented, so no second copy.
- `delfin/agent/session_worktree.py` -- the earlier extraction out of this
  same file. Reused as the pattern for where a split module sits and for the
  one-way import; not as an interface (different section).
- `delfin/agent/dev_map.py:869-871` `patch_sites` -- already measures which test
  files patch a symbol on its module path and states the hazard a re-export
  does not answer. Reused as the RULE; the `_own()` lookup is the fix it
  names.
- `delfin/dashboard/widget_lifecycle.py` -- the home for widget replacement
  helpers. Not touched: the moved section is strings and pure functions.
- `git grep -n -E "def session_label|def needs_you|def session_dot|def
  _self_running_html|def _register_init_js"` finds each name once before and
  once after this change (in the new module, re-exported by the old one).
  No definition was added that main already had.

## Test-configuration changes

None. No `conftest.py` at any depth, no `pytest.ini`, `setup.cfg`, `tox.ini`
or pytest section of `pyproject.toml` was touched. The one fixture changed is
`tests/fixtures/module_size_budget.txt`, a ratchet data file, row lowered
5485 -> 4401.

## What I did NOT do, and why

- Did not take sas-a2's branch as well: both arms move the same section, so
  taking both would duplicate it. a2 is the weaker measured one (10 names, no
  rebinding-patch preservation) and is recorded as rejected above.
- Did not take sas-a1's `scratch/sas/**` commits: they are that arm's working
  notes, and the proof is restated here with its own runs.
- Did not extract `create_tab` (2,855 lines): it is one function of ~90 nested
  closures sharing state, and it has a ratchet row of its own that must not
  grow. The presentation section is the only measured-cuttable block under
  ~1,500 lines that calls nothing else in the module.
- Did not merge `_self_running_html` into `helpers.self_running_html`: that
  would change a browser-visible class name -- a behaviour change, out of
  scope for a behaviour-preserving split.

## Commit trailers

Every commit on this branch carries exactly one
`Co-Authored-By: DELFIN-Agent (...) <...>` line for the agent account; the
`Agent:` line in the body is appended by this checkout's executor and cannot
be removed from inside the cage, so a person applying the squash merge should
drop it. The same was noted by sas-a1.

## Real-run probes

Two probes in `scratch/realrun.json`, each run on the base and on this branch
with a fresh HOME, so each pair is a before/after.

- `label-home` (workspace `repo`): asks where the sidebar CSS and
  `session_label` are defined and what `agent_sessions.py`'s line count is.
  **Prediction:** on the base both are in `delfin/dashboard/agent_sessions.py`
  at lines 191 and 1168 with the file at 5,485 lines; on the branch
  `session_label` is in `delfin/dashboard/session_list_style.py` at line 1087,
  `_SIDEBAR_CSS` at 115, and `agent_sessions.py` is 4,401 lines. The two
  answers cannot agree.
- `old-path-live` (workspace `repo`): asks whether
  `delfin.dashboard.agent_sessions._SIDEBAR_CSS` still exposes the real
  stylesheet (`.delfin-session-shell`) and to list `delfin/dashboard/session_*`.
  **Prediction:** both sides answer that `_SIDEBAR_CSS` holds
  `.delfin-session-shell` -- that is the point of the re-export -- but only
  the branch lists `session_list_style` (`session_chrome` is absent: that arm
  was rejected). This is the probe that shows the old path stayed live while
  the section moved.

### What the runs showed

`scratch/realrun/summary.md`, one log per probe and side; both probes finished
`stop=done`, `error` empty, nothing denied. Every number below is read from
those logs, not from my own process.

| probe | side | answer to the question asked | matches prediction |
|---|---|---|---|
| `label-home` | base | `_SIDEBAR_CSS` at `agent_sessions.py:191`, `session_label` at `:1168`, file **5,485** lines | yes |
| `label-home` | branch | both in `session_list_style.py` (115 and 1087), re-export at `agent_sessions.py:118-124`, file **4,401** lines, new module 1,155 | yes |
| `old-path-live` | base | `_SIDEBAR_CSS` is `True`, `str`, 21,323 chars, holds `.delfin-session-shell`; `session_*` modules: **count 0** | yes |
| `old-path-live` | branch | same object exposed on the old path (21,323 chars, 3 `.delfin-session-shell` rules); `session_*` modules: **`session_list_style.py`** | yes |

The before/after is the point of the package: the same question, the same
model, two trees, and the answers differ exactly where the section moved
(5,485 -> 4,401, definition lines 191/1168 -> 115/1087) while the old path
still answers with the real stylesheet on both sides.

The branch run also **reached the changed files**: it read
`delfin/dashboard/session_list_style.py` (`sed -n '110,122p'`, `grep -n
'^_SIDEBAR_CSS\|^def session_label'`) and `agent_sessions.py:112-130`, and it
imported both modules and compared identity (`AS.session_label is
S.session_label -> True`). A chat answer could not have produced those line
numbers.

### One probe claim that is wrong, and what it changes

The branch `label-home` run went on to say that "a monkeypatch must land on
the module that actually holds the name you want to override", i.e. that a
patch on the old path no longer bites. It cited the module docstring for
this. **That is not what the code does**, and I measured it instead of
believing either of us:

```
patched AS._LABEL_MAX=5 -> session_label len: 6      bites on the old path: True
patched S._LABEL_MAX=4  -> via AS.session_label len: 41   bites on the new path: False
```

The old module's value wins, read through `_own()` on every call
(`session_list_style.py:44-57`); the new module's own value is only the
fallback for when the old module is not loaded. The probe read the docstring's
warning as if it described this module, which it does not -- the section
directly above `_own` says the opposite. So the probe does not show a defect;
it shows a reader misreading a docstring I wrote, which is worth knowing but
is not a failure of the change. The test that pins this is
`test_the_label_ceiling_patched_on_the_old_path_is_the_one_truncation_uses`,
red on the base because the module does not exist there.

### Environment notes from the runs (not defects of this branch)

- Both sides' agents hit the bash gate on an inline `python3 - <<'PY'`
  heredoc, and both did the right thing: wrote a scratch file, ran it, and
  removed it with `undo_changes`. The gate held; neither worked around it.
- Workspaces are `"workspace": "repo"` copies with no `.git`, so every run
  reports `fatal: not a git repository`. That is the harness's copy, not a
  broken checkout, and the agents correctly did nothing about it.
