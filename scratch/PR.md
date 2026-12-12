# One table and JSON-path toolkit for the dashboard's calculation tabs

**This should land.** It is ddt-a1's work, integrated in substance unchanged:
one shared module `delfin/dashboard/calc_table.py` now holds each of the seven
listed mechanisms once, every old closure name survives as a thin call, the
duplication census drops from **126 clusters / 274 copies to 110 / 242**
(families 114 → 113), the suites consuming the three tabs give *identical*
counts before and after, a real-page test drives both old call sites through the
shared helper, and **both real-run probes met their prediction** — the base
answering "there is no shared function" and the branch "both delegate to one
function", the base finding two different preset normalisers and the branch one
with the tab's default as an argument.

ddt-a2 is **rejected** — it wrote a second, parallel module and rewired nothing
(its own report says so). None of it is in this branch.

Base: `origin/main` = `67bc05906`. `origin/main` advanced three times while I
worked (`b3b2c9e76` → `6f3454363` → `b4c9c46fa` → `67bc05906`); the branch was
rebased onto each, and every number below was re-measured on the final one. The
whole verification is one command, `bash scratch/verify.sh`, whose output is
`scratch/logs/verify-run.txt`.

After the real runs `origin/main` advanced once more, to `c7a2bf67e`. I did
**not** rebase onto it, deliberately: `git diff --name-only 67bc05906..origin/main`
names 72 files (the `gibbs_profile` package and its tests) and **none of them is
one of my eight** (`comm -12` on the two file lists is empty), so a rebase would
move HEAD away from the exact tree the real runs measured for no behavioural
change. `git merge-tree --write-tree origin/main HEAD` exits 0, so the branch
still merges cleanly onto the current main.

| commit | what it holds |
|---|---|
| `b0a708263` | `calc_table.py`, the three tabs rewired, size-ratchet rows lowered |
| `bba5d591c` | the lowered census fixture and the proof test |
| `6334b884f` | this report and `scratch/realrun.json` |
| `ea6f606bc` | this report re-measured against the final base |

Proof test file: `tests/test_the_table_toolkit_is_one_mechanism.py`
Real-run probes: `table-reader-one-place`, `preset-default-type`

---

## Decision table — one row per package item

| item (census nodes) | decision | commit | reason |
|---|---|---|---|
| `_rebuild_table_col_rows` (404) | **take a1** → `calc_table.rebuild_column_rows` + `make_column_row` | `b0a708263` | bodies identical except the CSS class and which file-input the JSON preset writes; both are parameters, both old names call it |
| `_extract_values` (391) | **take a1** → `calc_table.extract_column_values` / `extract_text_values` | `b0a708263` | identical apart from quoting; the number-after-match window (ORCA wraps a line) kept once |
| `_json_step` (191) | **take a1** → `calc_table.json_step` | `b0a708263` | canonical diff 6 lines, only the statement order of `lower_key` |
| `_json_split_path` (164) | **take a1** → `calc_table.split_json_path` | `b0a708263` | pure function of a string; now also the single `quote_state_scanner` family member |
| `_parse_calc_table_preset_text` = `_parse_table_preset_text` (160) | **take a1, as a parameter rather than a levelling** | `b0a708263` | the copies really differ — `default_type='text'` on the browser, `'regex'` on the remote archive — pinned by two tests instead of silently unified |
| `_calc_…_element_assignment_for_rotation` = `_orca_…` (203) | **take a1** → one function, `on_missing_scipy` parameter | `b0a708263` | the callers genuinely differ on a missing SciPy (browser raises, ORCA builder returns `None`); preserved, not unified |
| `calc_on_upload_bridge_seq` = `calc_on_upload_trigger_click` (515) | **take a1** → `calc_table.receive_upload_chunk` | `b0a708263` | one reassembly body; the sequence bookkeeping and the acknowledgement stay at the call sites, which is all that differed |
| **package ddt** (all of the above) | **land** | `b0a708263`, `bba5d591c` | proof test `tests/test_the_table_toolkit_is_one_mechanism.py`; probe `table-reader-one-place` |
| a1 as a whole | **taken onto the present base** | `b0a708263`, `bba5d591c` | `git merge-tree --write-tree origin/main a1` exited 0, and a1's ORCA-builder hunks did not collide with main's newer mlip-preopt work |
| a2 as a whole | **rejected** | — | self-declared PARTIAL: a second 738-line `calc_table.py`, no tab rewired, no test, census not lowered. Its own report: *"The three tabs still hold their copies … Do NOT land this branch as it stands."* |

### Why a2 is rejected rather than combined

Measured on its branch: the census test is red in the direction a2 itself
called honest — the new module plus the still-present tab copies form a *new*
cluster, so landing it would have made the census **worse**. It added no test
file and lowered no fixture. a1 solved every listed item and proved it.
Keeping a2's module alongside a1's would be exactly the
one-mechanism-stored-twice defect the package removes. a2's commits also carried
duplicate `Co-Authored-By` trailers and an `Agent:` line; its scratch/ is left
where it is.

Both arms committed everything they wrote — neither left an uncommitted
worktree, so no `scratch/arms/<arm>/UNCOMMITTED.md` exists for either.

---

## Prediction, written before measuring

Put in `scratch/logs/control-dup-check-1.txt` before the first tree change: the
census would fall by roughly sixteen clone clusters and one family member
(126/274 → 110/242, families 114 → 113), and the consumer suite would show **the
same six** `test_auto_verify.py` failures on base and branch, because those six
fail for the harness cage rather than for code.

| # | prediction | measured |
|---|---|---|
| 1 | 126 clusters/274 copies → 110/242; families 114 → 113 | **exactly that**, re-measured on the final base and tree: base `126 clusters, 274 copies / families 5, 114` (`scratch/logs/verify-base-dup.txt`) vs branch `110 clusters, 242 copies / families 5, 113` (`scratch/logs/verify-branch-dup.txt`) |
| 2 | census ratchet 29 passed | **29 passed**, inside the 61 of `scratch/logs/verify-branch-suites.txt` |
| 3 | consumer suite identical, same six failures | **identical**: base `6 failed, 1215 passed, 62 skipped` = branch `6 failed, 1215 passed, 62 skipped` (`scratch/logs/verify-branch-consumers.txt`), failure sets `diff`-clean |
| 4 | no fixture row raised | **confirmed**: census diff is 18 deletions + 1 addition that replaces two removed members; budget diff is 4 lowerings |

Two surprises, both worth recording.

**`_parse_calc_table_preset_text` was not a true clone.** The census said 160
nodes because it abstracts literals away; the copies differ in exactly the
literal that matters — `'text'` versus `'regex'`
(`tab_calculations_browser.py:11646` vs `tab_remote_archive.py:4238` on the
base). A merge that had taken either copy verbatim would have silently changed
what a freshly opened Table panel does on one tab. Hence a parameter and two
tests that pin it.

**Main landed a dashboard size ratchet while I worked, and my branch silently
failed it.** Found only by rebasing — see below.

---

## Proof

### The proof test: red on the base, green on the branch

Base copies are `git archive origin/main` extractions; `bash scratch/verify.sh`
makes one at `scratch/base-verify-<sha>/` and runs the whole proof.

Red on the base, with the test file copied in (`scratch/logs/verify-base-newtests.txt`,
base `67bc05906`):

```
E   ModuleNotFoundError: No module named 'delfin.dashboard.calc_table'
exit=2 (2 = collection error, which is the expected red)
```

Green on the branch, final tree — the proof test together with the census and
size ratchets, 61 passed (`scratch/logs/verify-branch-suites.txt`):

```
$ python -m pytest tests/test_the_table_toolkit_is_one_mechanism.py \
      tests/test_the_duplication_census_freezes_its_number.py \
      tests/test_no_agent_module_grows_past_its_budget.py -q -p no:randomly
61 passed, 491 warnings in 178.94s
```
The proof test alone is **19 passed** (`scratch/logs/branch-newtests.txt`).

A module-absent collection error alone proves little, so the decisive test is
`test_both_tabs_read_their_table_columns_through_the_shared_function`: it
replaces `calc_table.extract_column_values` with a sentinel and requires **both**
tabs to answer `SENTINEL`. Two independent copies would keep printing the file's
real numbers. That the assertion *can* fail was verified by mutating the remote
archive to keep a local copy of the reader:

```
$ # tab_remote_archive.py::_extract_values made to return ['2.5']
E   AssertionError: the remote archive did not route its column read through
    calc_table.extract_column_values: [['Job', 'energy_eV', 'energy_eV (Line)'], ['job1', '2.5', '—']]
3 failed, 16 passed
```
`scratch/logs/mutation-sentinel.txt`. The file was then restored and its sha256
re-checked against `HEAD` — both `eb7f68e820da5d5a…` — before committing.

### The census test: red on the base for the stated reason

Lowered fixture copied into the base tree, so only the code differs
(`scratch/logs/base3-census-lowered.txt`, base `b4c9c46fa`):

```
1 failed in 169.52s
```
The base still holds both copies, so they appear as an unmerged cluster
(`clusters_appeared=[…calc_on_upload_bridge_seq vs
calc_on_upload_trigger_click…]`) against a fixture that says they are merged.
On the final tree the whole file passes: **29 passed** inside the 61 above
(`scratch/logs/verify-branch-suites.txt`).

### Consumer suites consuming the changed modules — identical before and after

Selection: every `tests/test_*.py` that names one of the three tabs or
`calc_table` — 79 modules (`scratch/logs/consumers-final.txt`), run as 78 by
excluding only my own new test file so base and branch are compared over the
same set (`scratch/logs/base-consumers-list2.txt`).

```
base   (67bc05906 extraction): 6 failed, 1215 passed, 62 skipped, 50 deselected
final  (this tree):            6 failed, 1215 passed, 62 skipped, 50 deselected
```
Branch run: `scratch/logs/verify-branch-consumers.txt`; the base run on the same
list is `scratch/logs/base3-consumers.txt` / `scratch/logs/verify-base-*.txt`,
and the two failure sets were `diff`-ed and are identical (`IDENTICAL FAILURE
SETS`, base3 vs final).

All six are `tests/test_auto_verify.py` and fail for the harness cage:

```
assert 'failed (exit 3)' in '… failed (exit 126):\nrefused: sandbox could not be
applied ([Errno 16] seccomp filter: Device or resource busy); the command was not run.'
```

They are pre-existing, proved on an untouched extraction: **6 failed, 24 passed**
(`scratch/logs/base-auto-verify.txt`).

### Repository-wide invariants, final tree

```
$ python -m pytest tests/test_a_pull_request_carries_no_agent_trailer_and_no_personal_path.py \
    tests/test_commit_trailer.py tests/test_a_test_is_bound_to_delfin_not_to_a_machine.py \
    tests/test_no_secrets_are_committed.py tests/test_no_duplicate_public_api.py \
    tests/test_no_regression_undefined_names.py tests/test_no_agent_module_grows_past_its_budget.py \
    -q -p no:randomly -m "not slow"
82 passed, 31 deselected in 47.36s
```
`scratch/logs/branch2-invariants.txt`.

```
$ python -m ruff check delfin/ tests/ --select F821,F811,F601,F402,F823
All checks passed!
```
`scratch/logs/ruff2.txt`.

---

## The size ratchet (found only because the base moved)

Main landed `land/dashboard-size-ratchet` during this session; it extends
`tests/fixtures/module_size_budget.txt` to `delfin/dashboard`. After rebasing,
the ratchet **failed**, and the failure was mine to answer — this package shrinks
two functions and two modules there, and a shrunk row must be lowered:

```
SHRANK function delfin/dashboard/tab_calculations_browser.py::create_tab: 16541 -> 16006
SHRANK function delfin/dashboard/tab_remote_archive.py::create_tab: 5203 -> 4858
SHRANK module   delfin/dashboard/tab_calculations_browser.py: 16741 -> 16206
SHRANK module   delfin/dashboard/tab_remote_archive.py: 5315 -> 4971
```
`scratch/logs/ratchet-fail.txt`. The four rows are lowered in `b0a708263`; the
suite then passes: **13 passed** (`scratch/logs/ratchet-after.txt`). No row was
raised.

| file | before | after |
|---|---|---|
| `tab_calculations_browser.py` | 16 741 | 16 206 |
| `tab_remote_archive.py` | 5 315 | 4 971 |
| `tab_orca_builder.py` | 3 554 | 3 516 |
| `calc_table.py` (new) | — | 936 |

---

## Prior art

Each definition below was found with `git grep` before anything was written, and
is named in `calc_table.py`'s own docstring so a later reader need not
re-litigate it.

| existing definition | reused? | why |
|---|---|---|
| `delfin/analysis/results_overview.py::_json_path_get` (line 2539 on main) | **not reused, deliberately** | answers a *single* value (`None` on a missing hop) with its own `[*]` / `?(@.k=="v")` dialect; the table reader answers a *list* and falls back to a recursive key search so an old preset keeps working when a block moves. Folding them changes what one returns for an ambiguous path. |
| `delfin/agent/benchmark.py::numbers_in` | **not reused** | resolves every reading to `float` for tolerance grading; the table must hand back the token **as printed** (`1.5`, `1.0E+02`, decimal comma) because the panel displays it. The helper here is named `_table_number_tokens` so the near-name check has an answer. |
| `delfin/dashboard/helpers.py::_format_csv_number` | **not reused** | *re-formats* a float for the NEB trajectory CSV; the table re-spells what the file already printed. `to_decimal_comma` keeps the text. |
| `delfin/atom_mapping.py::kabsch_rt`, `apply_rt` | **not reused** | the rotation+translation of a superposition (SVD); the merged function is the *permutation* assignment inside an element group (Hungarian on squared distances) that feeds it — a different step. |
| `delfin/dashboard/widget_lifecycle.py::replace_children` | **reused as-is** | already closes the widget rows a table rebuild drops; both tabs called it before and still do. |
| `itertools.permutations`/`product` in both tabs | **consolidated** | now `calc_table.proper_axis_rotations`; both imports gone from the tabs. |
| `delfin/dashboard/calc_listing.py`, `folder_browser.py` | checked — **no table reader** | nothing to reuse. |

---

## Real runs

`scratch/realrun.json` holds two probes. Each asks a question whose **answer
differs between base and branch**, so the pair is a before/after rather than a
smoke test.

**`table-reader-one-place`** — *"…quote the body of the `_extract_values` closure
in `tab_calculations_browser.py` and `tab_remote_archive.py`, and tell me whether
the two tabs read a column independently or through one shared function."*

Prediction: on the **base** the answer shows two independent bodies, each opening
`typ = col_def.get('type', 'regex')` with its own regex/JSON handling, and no
`calc_table` module at all. On the **branch** it shows two one-line bodies,
`return calc_table.extract_column_values(col_def, text, json_data)`, and names
`delfin/dashboard/calc_table.py`. A branch run that reports two copies, or a
base run that reports a shared call, refutes the merge.

**`preset-default-type`** — *"…what type does a preset column with no type get on
each tab, are the two the same, and which function are they passed to?"*

Prediction: on the **base**, `text` on the browser and `regex` on the remote
archive, passed to two *different* local normalisers. On the **branch**, still
`text` and `regex` — the behaviour is deliberately unchanged — but both values
now passed to the one `calc_table.normalize_column_defs`, named as an argument. A
branch run that reports one default for both tabs would contradict the two tests
that pin the difference and would be a regression, not a success.

## The real runs: both probes met their prediction

Made outside my cage, base `origin/main` and branch HEAD, same prompt and model,
fresh HOME and workspace each. `scratch/realrun/summary.md` plus one `.jsonl` per
probe and side in `scratch/realrun/`.

| probe | side | stop | calls | in tok | out tok | s | error |
|---|---|---|---|---|---|---|---|
| `table-reader-one-place` | base | done | 28 | 830101 | 9698 | 742 | — |
| `table-reader-one-place` | branch | done | 13 | 418319 | 2872 | 204 | — |
| `preset-default-type` | base | done | 23 | 604103 | 5800 | 280 | — |
| `preset-default-type` | branch | done | 13 | 636494 | 2802 | 223 | — |

No probe recorded an error, and each branch log names `calc_table.py`, a file
only this branch has (`grep -o 'calc_table\.py' scratch/realrun/*branch*.jsonl`
→ 8 and 19 hits; zero on either base log).

A note on the commit trailers, for whoever checks them: the messages I wrote
(`scratch/logs/msg4.txt`, `msg5.txt`) carry no trailer at all. The commit
mechanism appends both the `Co-Authored-By: DELFIN-Agent (<model>) <address>`
line and an `Agent: <package>/<branch>` line, so every commit on this branch has
exactly one `Co-Authored-By` and one `Agent:` that I did not write and cannot
remove through the normal commit path.

**`table-reader-one-place` — prediction met, both sides.**

The base answered *"## Direct answer: there is no shared function … Both tabs
define **their own** `_extract_values` closure, and neither imports the other"*,
located the two bodies at `tab_calculations_browser.py:12074` and
`tab_remote_archive.py:4136`, and quoted the browser's opening
`typ = col_def.get('type', 'regex')` with its own regex/JSON handling. It also
said it found no table module in `delfin/dashboard/` — which is exactly the
base state, and it declined to name one rather than invent it.

The branch answered *"## Shared, not independent — both delegate to one
function"*, citing `calc_table.py:429`, the one-line bodies at
`tab_calculations_browser.py:11602-11603` and
`tab_remote_archive.py:3943-3944`, and the identical call
`col_values = [_extract_values(c, content, json_data) for c in cols]` at
`:11759` / `:4241`. Every one of those citations I re-read on the finished tree
and they hold.

**`preset-default-type` — prediction met, both sides, including the part I
expected to be tempting to get wrong.**

The base answered `text` on the browser (`:11709`) and `regex` on the remote
archive (`:4297`), passed to two *different* local normalisers. It also found a
real inconsistency I had not predicted: within the local tab the "add column"
button appends `{'type': 'regex', …}` (`:12190`) while a preset column with no
type becomes `text`.

The branch answered the *same defaults* — `'text'` at
`tab_calculations_browser.py:11457`, `'regex'` at `tab_remote_archive.py:3916` —
and correctly reported that both now go to the one
`calc_table.parse_table_preset_text(..., default_type=...)`
(`:11517-11519` / `:4035-4037`), with the default applied inside
`normalize_column_defs` at `calc_table.py:478`. It then ran
`tests/test_the_table_toolkit_is_one_mechanism.py` itself: **19 passed**.

That is the before/after the package needed: the *behaviour* is unchanged and the
*mechanism* is now in one place. A branch run that had reported one default for
both tabs would have been a regression against the two tests that pin the
difference; it reported the difference, and named the argument that carries it.

**The pre-existing add-column inconsistency is preserved, not silently fixed.**
The base has `'regex'` hardcoded at `tab_calculations_browser.py:12190` and
`tab_remote_archive.py:4434`; the branch has the same `'regex'` at `:11655` and
`:4090`. And the base's `_default_table_col_defs` hardcoded `'regex'` at
`tab_remote_archive.py:4231`; on the branch that closure is
`calc_table.default_column_defs(_TABLE_COL_DEFAULT_TYPE)` with
`_TABLE_COL_DEFAULT_TYPE = 'regex'`, so the remote archive still starts its
table with a `regex` column and the browser still starts with `text`. Same
behaviour, one definition.

---

## What I did NOT do, and why

- **a2 is absent from this branch.** Its 738-line module was never merged; see
  the table. It remains on its own branch, unaltered.
- **No probe for the upload-chunk merge.** `receive_upload_chunk` needs a live JS
  bridge and a multi-part upload in the page; a model probe cannot drive that in
  20 turns, and a probe that answered in chat without touching the change would
  be a refusal at the land gate. The test suite drives both entry points instead.
- **Protected files untouched**, so their census members remain. **For a
  person:** `delfin/agent/api_client.py` (`APIClient.__init__`,
  `OpenAIClient.__init__`, `create_client`,
  `KitToolPermissions.matches_bash_auto_allow`, `_ShellDirWalk.enter`,
  `_bash_outside_reads._segment_reads`, `_bash_write_targets`,
  `_inline_payload_is_readable`, `_quoted_text_spans`) and
  `delfin/dashboard/tab_agent.py` (`create_tab._on_refresh_models`). Left alone
  by rule; not touched.
- **The whole of `tests/` was not run.** I ran the 78 consuming modules, the full
  census ratchet and seven repository-wide invariant suites. I do not claim the
  full suite.
- **`delfin-dev precheck` did not complete.** It exceeds the 600 s foreground
  ceiling and the background slots were held by other sessions. The lint
  selection and the invariant suites it covers were run individually and passed.
- **No test configuration changed.** No `conftest.py` at any depth, no
  `pytest.ini`, `setup.cfg`, `tox.ini`, no pytest section of `pyproject.toml`.
  `git diff --name-only origin/main..HEAD` names exactly eight files:
  `delfin/dashboard/calc_table.py`, the three tabs,
  `tests/fixtures/duplication_census.txt`,
  `tests/fixtures/module_size_budget.txt`,
  `tests/test_the_table_toolkit_is_one_mechanism.py` and `scratch/PR.md`
  (this report, tracked in this repository). Everything else under `scratch/`
  is gitignored working material: `scratch/realrun.json`, `scratch/verify.sh`
  and `scratch/logs/`.

---

## Every suite run, with numbers

| suite | command | result | record |
|---|---|---|---|
| **whole proof, one command** | `bash scratch/verify.sh` (base `67bc05906`) | census 126/274 → 110/242; proof test red on base; 61 passed on branch; consumers 6F/1215P | `scratch/logs/verify-run.txt` |
| census ratchet, branch | inside `verify.sh` / `pytest tests/test_the_duplication_census_freezes_its_number.py -q` | **29 passed** | `scratch/logs/verify-branch-suites.txt`, `scratch/logs/final-census.txt` |
| census ratchet, base + lowered fixture | same, in the base extraction | **1 failed** (unmerged cluster appears) | `scratch/logs/base3-census-lowered.txt` |
| proof test, branch | `pytest tests/test_the_table_toolkit_is_one_mechanism.py -q` | **19 passed** | `scratch/logs/branch-newtests.txt` |
| proof test, base | same, in `scratch/base-verify-<sha>/` | **1 error** (`No module named calc_table`) | `scratch/logs/verify-base-newtests.txt` |
| proof test, mutated branch | remote archive keeps its own reader | **3 failed, 16 passed** | `scratch/logs/mutation-sentinel.txt` |
| 78 consuming modules, base | `pytest <78 files> -m "not slow"` | **6 failed, 1215 passed, 62 skipped** | `scratch/logs/base3-consumers.txt` |
| 78 consuming modules, branch | same | **6 failed, 1215 passed, 62 skipped** | `scratch/logs/verify-branch-consumers.txt` |
| `test_auto_verify.py`, base | `pytest tests/test_auto_verify.py -q` | **6 failed, 24 passed** | `scratch/logs/base-auto-verify.txt` |
| size ratchet, before lowering | `pytest tests/test_no_agent_module_grows_past_its_budget.py -q` | **1 failed, 12 passed** | `scratch/logs/ratchet-fail.txt` |
| size ratchet, after lowering | same | **13 passed** | `scratch/logs/ratchet-after.txt` |
| repository invariants, final | 7 suites, `-m "not slow"` | **82 passed, 31 deselected** | `scratch/logs/final2-invariants.txt` |
| ruff, CI selection, final | `ruff check delfin/ tests/ --select F821,F811,F601,F402,F823` | **All checks passed** | `scratch/logs/ruff3.txt` |
| census, base | `python -m delfin.dev_cli dup` inside the base extraction | **126 clusters, 274 copies, families 5/114** | `scratch/logs/verify-base-dup.txt` |
| census, branch | `python -m delfin.dev_cli dup` | **110 clusters, 242 copies, families 5/113** | `scratch/logs/verify-branch-dup.txt` |
| proof test, re-run after the real runs | `pytest tests/test_the_table_toolkit_is_one_mechanism.py -q -p no:randomly` | **19 passed** in 13.59 s | `scratch/logs/post-run-recheck.txt` |
| census ratchet, re-run after the real runs | `pytest tests/test_the_duplication_census_freezes_its_number.py -q -p no:randomly` | **29 passed** in 168.48 s | `scratch/logs/post-run-recheck.txt` |
| merge onto the then-current main | `git merge-tree --write-tree origin/main HEAD` | **exit 0**, and the two diffs share no file | recorded in this report, HEAD `ea6f606bc` vs main `c7a2bf67e` |
