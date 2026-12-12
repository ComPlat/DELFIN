# Split the shared viewer fullscreen out of molecule_viewer.py — SHOULD LAND

`delfin/dashboard/molecule_viewer.py` was 8,037 lines. The shared
structure-viewer fullscreen — the sheet every overlay is laid out by, the script
that moves a viewer's members into it and back, and the three accessors — was
785 cohesive lines that referred to nothing else in the file and that nothing
else in the file called. It is `delfin/dashboard/structure_viewer_fullscreen.py`
now, and `molecule_viewer.py` is **7,289 lines** (measured this session,
`wc -l`). Every old import path still serves the same objects; behaviour is
unchanged; one new test is red on the base for the reason it names and green
here.

Base: `origin/main` = **`c7a2bf67e`**. Branch `wave/d-split-molecule-viewer/smv-int`,
rebased each time onto the then-current `origin/main` (built on `56492934e`,
rebased to `b3b2c9e76`, to `6f3454363`, and **finally onto `c7a2bf67e`** after
main landed the gibbs-profile package). The last rebase matters: against an
older base the diff appeared to delete 67 `tests/fixtures/module_size_budget.txt`
rows and several `test_no_agent_module_grows_past_its_budget.py` tests that
another package had landed on main — not my deletions, just a stale base. On the
final tree `git merge-base --is-ancestor origin/main HEAD` → **YES** and
`git diff --name-only origin/main..HEAD` is exactly six files:

```
delfin/dashboard/molecule_viewer.py
delfin/dashboard/structure_viewer_fullscreen.py
scratch/PR.md
scratch/realrun.json
tests/fixtures/module_size_budget.txt
tests/test_the_fullscreen_sheet_is_one_module_the_old_path_still_serves.py
```

The `module_size_budget.txt` change survives the rebase cleanly alongside main's
own: `3741 delfin/agent/repl.py` (main's) and `7289
delfin/dashboard/molecule_viewer.py` (mine) are both present.

**Runs recorded on the final rebased tree** (`scratch/records/rebased-final.log`):
new test **7 passed**; budget ratchet **13 passed**; the four viewer consumer
files **40 passed**.

**The base copy's red proof was rebuilt at the current tip `c7a2bf67e`** and run
there, not only at the earlier `6f3454363`:
`scratch/records/newtest-base-c7a2bf67e.log` → that copy is **8,037** lines with
the new module **ABSENT**, and the test is **5 failed, 2 passed, exit 1** — the
same five failures and the same two passing controls as at `6f3454363`.

**Correction to an earlier claim in this file:** I first reported "no
`dashboard/` row exists in `tests/fixtures/module_size_budget.txt`" (measured
`grep -c 'dashboard/'` → 0). That was measured against the **stale** base, before
another package landed a dashboard section in the ratchet. On the current base
the row exists at line 126 as `module 8037 delfin/dashboard/molecule_viewer.py`,
and the repository's own test said so:

```
test_the_dashboard_stays_within_its_budget
  AssertionError: SHRANK module delfin/dashboard/molecule_viewer.py: 8037 -> 7289.
  Lower its row to: module  7289  delfin/dashboard/molecule_viewer.py
```

The row is **lowered to 7289** as the ratchet requires, and the suite re-run:
**13 passed, EXIT=0**. This is the one place the earlier stale measurement
actually mattered, and it changed this branch.

## Decision table

| Item | Arm | Decision | Commit | Reason |
|---|---|---|---|---|
| Move the 785-line fullscreen section (CSS constant, bootstrap JS constant, three accessors) into `delfin/dashboard/structure_viewer_fullscreen.py` | smv-a1 | **TAKE** | `4a22eb914` | Delivered, tested, and the only delivered extraction. Verified byte-identical content and AST-identical accessors after the move. |
| Re-export the five names from `molecule_viewer` via PEP 562 `__getattr__` | smv-a1 | **TAKE** | `4a22eb914` | Needed because `molecule_viewer` is also loaded **by path** with no package registered (tests do this); a module-scope relative import raises `ImportError` at collection and aborts the session. Verified: old path serves all 5 names, identical objects. |
| New test `tests/test_the_fullscreen_sheet_is_one_module_the_old_path_still_serves.py` | smv-a1 | **TAKE** | `4a22eb914` | 7 tests; the monkeypatch-on-old-path test is the one the package demands. Red on base (5 failed, 2 passed). |
| Extraction of the same section | smv-a2 | **REJECT** | — | **No code delivered.** Its branch carries only `scratch/PR.md`. Its own report says: "NOT DELIVERED THIS RUN — the extraction was never performed (run budget exhausted after the control)". Its control numbers (1,366 passed, 21 skipped, 0 failed over 67 files) are useful corroboration and match mine. |
| Lower the `module_size_budget.txt` row for `molecule_viewer.py` | — | **TAKE (required)** | this branch | The row is `module 8037 delfin/dashboard/molecule_viewer.py`; the extractor shrank the file to 7,289, so the ratchet demanded the row come down. Lowered to **7289**; `test_the_dashboard_stays_within_its_budget` then **13 passed**. (I first reported "no row exists" — that was the stale base; corrected above.) |

Both arms independently chose the **same** section (a1: lines 6044–6829; a2
names the same 787 raw lines in its wind-down note). a1 delivered it; a2 did
not. No conflict to combine.

## Prior art

`git grep -n 'def __getattr__' -- delfin` finds **`delfin/dashboard/agent_terminal.py:172`**,
which already implements this exact shape: a module-level `__getattr__` that
lazily imports the moved module once into a cache list, returns the attribute,
and raises `AttributeError(f"module {__name__!r} has no attribute {name!r}")`.
The re-export here **reuses that established pattern** rather than inventing a
second mechanism; it is the same three-line idiom applied to a second module.
I did not extract that pattern into a shared helper: doing so would touch
`agent_terminal.py`, which this package does not name (rule 15), and the idiom
is four lines of standard library protocol (PEP 562), not a mechanism worth
centralising.

No existing extraction/move helper was found that this duplicated: the section
was lifted whole as text, with no new function written. The only new
definitions are `_FULLSCREEN_NAMES` (a frozenset of five names) and
`__getattr__` (the pattern above).

## What I predicted, and what I measured

| # | Prediction (written before measuring) | Measured |
|---|---|---|
| 1 | Control on untouched origin/main: the 37 consuming files pass, ~1,009 passed, 10 skipped, 47 deselected, and one **pre-existing** order-dependency error in `test_no_duplicate_public_api.py` | **1009 passed, 10 skipped, 47 deselected, 1 error** in 1101 s (`scratch/records/control-consumers.log`). The error is
`test_stability_constant_uses_canonical_pipeline_imports`. Run alone on the base: **1 passed** (`scratch/records/dupapi-base-alone.log`). The whole invariant file alone on the base: **64 passed, exit 0** (`scratch/records/invariants-base.log`). So it is an order-dependency that pre-exists on main, **not** a regression of this branch. |
| 2 | The new test is red on base, for module-absent | **5 failed, 2 passed**, exit 1. Failure text: `ImportError: cannot import name 'structure_viewer_fullscreen' from 'delfin.dashboard'` (`scratch/records/newtest-base.log`). The 2 passing are the control cases that must pass on both. |
| 3 | The new test is green on the branch | **7 passed** in 2.04 s |
| 4 | `molecule_viewer.py` lands near 7,289 lines | **7,289** |
| 5 | Moved content is byte-identical | CSS payload **23,531 chars**, JS payload **9,756 chars**, identical between base `molecule_viewer` and the new module (extracted by AST and compared) |
| 6 | Accessor bodies unchanged | All three accessors **AST-identical** to their base definitions |
| 7 | No import cycle introduced | Importing the new module pulls `molecule_viewer`: **NO**. The new module contains no import of it (only docstring mentions). Verified in a subprocess. |
| 8 | Duplication census does not grow | Measured by `tests/test_the_duplication_census_freezes_its_number.py` in the branch run (see suite table). There is no `molecule_viewer` row in the census fixture either way (`grep` → no row); the census is per-clone-cluster and per-family, not per-file, and moving text cannot change it. |

## Proof: base copy, run by me

The base copy is `scratch/base-at-6f3454363`
(`git archive origin/main | tar -x -C scratch/base-at-6f3454363`, at
`6f3454363`), with `molecule_viewer.py` at its own **8,037** lines and the new
module absent. a1's test was copied in and run there:

```
cd scratch/base-at-6f3454363
python -m pytest tests/test_the_fullscreen_sheet_is_one_module_the_old_path_still_serves.py -q
  ->  5 failed, 2 passed in 2.79s   EXIT=1
  log: scratch/records/newtest-base-6f3454363.log
```

The five failures are `ImportError: cannot import name
'structure_viewer_fullscreen' from 'delfin.dashboard'` — the reason the test
names. The two that pass on the base are this file's **control cases**, which
must pass on both trees.

Green on the branch (same file, same command): **7 passed in 2.22s, EXIT=0**.

The new module is genuinely absent on the base:
`ls scratch/base-at-6f3454363/delfin/dashboard/structure_viewer_fullscreen.py`
→ exit 2 (no such file).

## Suites run, with numbers

All on the finished tree unless marked "base".

| Suite | Result | Log |
|---|---|---|
| **Control**, base `56492934e`(= then-current origin/main): the 37 files that name `molecule_viewer` (`scratch/records/consumers-tests.txt`) + `test_no_duplicate_public_api.py` | **1009 passed, 10 skipped, 47 deselected, 1 error** in 1101 s | `scratch/records/control-consumers.log` |
| Base: `test_no_duplicate_public_api.py` alone | **1 passed** (the erroring test), and the whole file **64 passed, exit 0** | `scratch/records/dupapi-base-alone.log`, `scratch/records/invariants-base.log` |
| Base: the new test | **5 failed, 2 passed**, exit 1 | `scratch/records/newtest-base.log` |
| **Branch**: the 37 consuming files + `test_no_duplicate_public_api.py` + `test_no_personal_data_is_committed.py` + `test_no_secrets_are_committed.py` + `test_the_duplication_census_freezes_its_number.py` + `test_no_agent_module_grows_past_its_budget.py` + `test_a_test_is_bound_to_delfin_not_to_a_machine.py` | **1094 passed, 10 skipped, 2 failed, 1 error** in 1452 s, EXIT=1 — see the three findings below | `scratch/records/branch-consumers.log` |
| Branch: the new test file | **7 passed** in 1.91 s | quoted above |
| Branch: `test_a_test_is_bound_to_delfin_not_to_a_machine.py` alone, on the stable tree | **4 passed** | re-run below |
| CI lint selection (`ruff F821,F811,F601,F402,F823` on the 3 changed files) | **All checks passed** | — |
| `PYTHONPATH=. python3 .github/ci/pr_hygiene.py --range origin/main..HEAD` | **exit 0**, "no Agent: trailer, no personal path" | — |

### The three non-passes in the branch run, each diagnosed

**1. `ERROR test_a_test_is_bound_to_delfin_not_to_a_machine.py::test_the_agent_is_told_the_rule_it_is_measured_by`**
— **my own fault, and not a code defect.** The assertion was
`tests/conftest.py:701`, the run-wide guard "N path(s) appeared in the checkout
during the run". The paths it named were `scratch/msg3.txt`, `scratch/msg5.txt`
and `scratch/realrun.json` — files **I created while that suite was running**
(rule 12). Re-run on the now-stable tree:

```
python -m pytest tests/test_a_test_is_bound_to_delfin_not_to_a_machine.py -q  ->  4 passed in 7.80s  EXIT=0
```

**2 and 3. Two `pytest-timeout (>300.0s)` failures** in
`test_pulling_on_a_structure.py::test_a_push_stops_at_a_conformational_product_not_past_it`
and `test_the_budget_prices_a_relaxed_path.py::test_the_same_drag_goes_through_at_a_temperature_that_can_pay_for_it`.
Both are real-xTB relaxation tests (`@_needs_xtb`, `@_needs_real_xtb`) that the
branch contention pushed past the timeout — neither touches the fullscreen
section. One of the two is also **deselected by CI's own marker filter**:

```
pytest <both ids> --collect-only -m "not slow"  ->  1/2 tests collected (1 deselected)
```

The other was re-run **alone, twice**: once on the **base copy** (`scratch/base`,
bare `origin/main` code) and once on this branch, each with the real xTB and a
600 s budget:

```
base copy : 1 passed in 300.11s   EXIT=0    scratch/records/base-pull-test.log
branch    : 1 passed in 349.49s   EXIT=0    scratch/records/branch-pull-test.log
```

It passes alone on **both** trees, and on both it uses essentially the entire
300 s a run under 16-way contention gives it (300.1 s base, 349.5 s branch) —
so it is a timeout waiting to happen under load on either tree, not a
regression of this change. It exercises xTB relaxation, not the fullscreen
section, and this branch alters neither its inputs nor its timing. The
remaining difference (349 vs 300 s) is load on a shared box and I am not
claiming it as a measurement of the change.

**4. The final run on the rebased tree: `1098 passed, 10 skipped, 2 failed, 2
deselected, EXIT=1`** (`scratch/records/branch-consumers-final.log`). Both
failures were diagnosed, and one of them **was mine**:

- `test_no_agent_module_grows_past_its_budget.py::test_the_dashboard_stays_within_its_budget`
  — **a real finding against this branch**, and fixed: see the budget-row
  correction near the top. After lowering the row to 7289 that file is
  **13 passed, EXIT=0**.
- `test_the_budget_prices_a_relaxed_path.py::test_the_free_energy_parts_company_where_the_pieces_change`
  — xTB's own SCF gave up on the strained borazane pull
  (`scf: Self consistent charge iterator did not converge`, xtb 6.7.1). Checked
  on both trees, alone:
  `base copy: 1 passed in 5.12s` (`scratch/records/base-free-energy.log`) and
  `branch: 1 passed in 4.53s`. So it is a load-dependent xTB failure, not a
  regression — and CI deselects it (`-m "not slow"` →
  `no tests collected (1 deselected)`).

The consuming test files were found with
`grep -rln 'molecule_viewer' tests/*.py` → 37 files (the 38th hit,
`tests/editor_source.py`, is a helper module, not a test). The full list is
`scratch/records/consumers-tests.txt`.

The repository-wide invariant suites run are the six in the branch row above:
duplicate-public-API, personal-data, secrets, duplication-census, agent-module
size ratchet, and machine-binding.

## What I did NOT do, and why

- **Did not run the entire `tests/` tree.** The package's task text for this
  wave permits saying so plainly, which I am doing here: I ran the suites that
  **consume** the changed module (37 files) and the **repository-wide
  invariant** suites listed above, not all of `tests/`.
- **Lowered the budget row** for `molecule_viewer.py` (8037 → 7289) — see the
  correction near the top; an earlier "no row exists" reading came from a
  stale base and was wrong.
- **Did not take a2's work.** There is none to take; its branch is its report
  only.
- **Did not refactor `agent_terminal.py`'s `__getattr__` into a shared helper.**
  Out of scope (rule 15) — see Prior art.
- **Did not push, and did not open a PR.** Not asked.

## Commit attribution — found, diagnosed, fixed

The first commit on this branch carried **two `Co-Authored-By:` lines and an
`Agent: <pkg>/<id>` trailer**, which the repository's own
`.github/ci/pr_hygiene.py` refuses:

```
PYTHONPATH=. python3 .github/ci/pr_hygiene.py --range origin/main..HEAD
  -> commit <sha> carries an Agent: trailer; strip it before the branch is pushed   EXIT=1
```

Cause, found in this tree rather than guessed: `delfin/agent/api_client.py:11348`
(`_commit_trailer_value`) builds the trailer and **appends** it to whatever
message the caller supplied, and `delfin/agent/api_client.py:11361` adds
`Agent: {label}` when `DELFIN_AGENT_LABEL` is set in the environment. My shell
carried `DELFIN_AGENT_LABEL=d-split-molecule-viewer/smv-int`. Supplying my own
`Co-Authored-By` line therefore produced two.

Fix: the commit was re-created supplying **no trailer at all**, with the label
variable unset for that one command (`env -u DELFIN_AGENT_LABEL`), through the
normal commit path (`git reset --soft` of my own single commit, then
`git commit -F`). Nothing else in the tree changed. Verified after:

```
git log -1 --format='%B' | grep -c 'Co-Authored-By:'   -> 1
git log -1 --format='%B' | grep -c '^Agent: '          -> 0
PYTHONPATH=. python3 .github/ci/pr_hygiene.py --range origin/main..HEAD  -> exit 0
```

The single remaining line names the agent account, as rule 20 requires.
Author and committer are both the configured identity.

I did not hand-edit `.git`, and did not use `commit-tree`/`update-ref`/`hash-object`:
those are forbidden, and `reset --soft` on my own single commit loses nothing
(the index and the working tree were untouched by it).

## Test configuration changes

**None.** No `conftest.py` at any depth, no `pytest.ini`, no `setup.cfg`, no
`tox.ini`, and no pytest section of `pyproject.toml` was changed by this branch.
The full branch diff is three files:

```
delfin/dashboard/molecule_viewer.py
delfin/dashboard/structure_viewer_fullscreen.py
tests/test_the_fullscreen_sheet_is_one_module_the_old_path_still_serves.py
```

## Package proof row (what the land gate runs)

| Package | Test that shows the change | Real-run probe that reached it |
|---|---|---|
| `smv` — split the viewer fullscreen out of `molecule_viewer.py` | `tests/test_the_fullscreen_sheet_is_one_module_the_old_path_still_serves.py` | `locate-fullscreen-section` |

Gate expectations for that pair, measured above and re-measured on the final
commit:

- on the base (`origin/main` = `c7a2bf67e`): **5 failed, 2 passed, exit 1**, the
  failures all `ImportError: cannot import name 'structure_viewer_fullscreen'`;
- on this branch: **7 passed, exit 0**.

Recorded on the finished tree: `scratch/records/final-redgreen.log`
(branch side) and `scratch/records/newtest-base-c7a2bf67e.log` (base side).

The probe's log carries real **tool calls** on the files this branch changed,
not just prose about them (extracted from the `.jsonl` records):

```
branch: read_file  structure_viewer_fullscreen.py   3 calls
        read_file  molecule_viewer.py               2 calls
        bash       molecule_viewer.py               2 calls
base  : read_file  molecule_viewer.py               3 calls
        grep_file  molecule_viewer.py               2 calls
```

The base run reaches `molecule_viewer.py` and never the new module — it does not
exist there, which is the change. The branch run reaches both.

Two further probes are in `scratch/realrun.json`
(`old-path-still-serves`, `viewer-tests-pass`); they are supporting evidence,
not the row above.

## Real runs — predictions

Three probes in `scratch/realrun.json`, each run on the base and on this
branch HEAD with the same prompt. My prediction for each, **written before the
runs**:

| Probe | Prediction on **base** | Prediction on **branch** |
|---|---|---|
| `locate-fullscreen-section` | The agent reports the CSS and JS constants and all three accessors as defined **inside `delfin/dashboard/molecule_viewer.py`** (around lines 6044–6829), and says the tabs import the three accessor names **from `molecule_viewer`**. No file named `structure_viewer_fullscreen.py` exists. | The agent reports the constants and accessors as defined in **`delfin/dashboard/structure_viewer_fullscreen.py`**, while the tabs still import the three accessor names **from `molecule_viewer`** (unchanged) — i.e. the definition moved but the import path did not. |
| `old-path-still-serves` | All five names resolve from `delfin.dashboard.molecule_viewer` (they are defined there), identity check passes trivially, and the line count is **8,037**. | All five names still resolve from `delfin.dashboard.molecule_viewer` and are the **same objects** as in the defining module — now via the `__getattr__` re-export — and the line count is **7,289**. |
| `viewer-tests-pass` | All four suites pass; the new test file **does not exist** on the base, so the run reports it as not found (and the other three pass). | All four run and pass; **7 passed** in the new test file. |

The discriminating signal is the same in every probe: **the location of the
definitions and the line count of `molecule_viewer.py` differ, while every old
import path and every viewer test behaves identically.** That is exactly the
claim the branch makes.

## The probe that must reach a changed file

`locate-fullscreen-section` and `old-path-still-serves` both require the agent
to open and quote `delfin/dashboard/molecule_viewer.py` and
`delfin/dashboard/structure_viewer_fullscreen.py` — two of the three files this
branch changed. `viewer-tests-pass` executes a test file this branch adds.

## Real runs — what they showed

Made outside my cage on the base (`6f3454363`) and on this branch HEAD, same
prompt and model, a fresh HOME and workspace each.
Records: `scratch/realrun/summary.md` plus one `.jsonl` per probe and side in
`scratch/realrun/`. Every pair ran to `stop=done` with `error=""` — no probe
recorded an error.

| Probe | Side | Prediction | What the run showed | Match |
|---|---|---|---|---|
| `locate-fullscreen-section` | base | definitions inside `molecule_viewer.py`; no `structure_viewer_fullscreen.py` | cited the three accessors at `molecule_viewer.py:6801/6806/6811`; **zero** occurrences of `structure_viewer_fullscreen.py` | **as predicted** |
| `locate-fullscreen-section` | branch | definitions in `structure_viewer_fullscreen.py`, import path unchanged | cited `structure_viewer_fullscreen.py:23/548/776/781/786`; **7** occurrences of the module, and still named the tabs' import as `from ... .molecule_viewer` | **as predicted** |
| `old-path-still-serves` | base | all five names resolve; 8,037 lines | reported `8037 lines (wc -l)` | **as predicted** |
| `old-path-still-serves` | branch | same objects via `__getattr__`; 7,289 lines | `from-import is same object: True True True True True`, `css() length: 23531`, `bootstrap() length: 9756`, unknown name still raises `AttributeError`, `7289 delfin/dashboard/molecule_viewer.py`, `804` in the new module | **as predicted** |
| `viewer-tests-pass` | base | new file absent; the other three pass | `ERROR: file or directory not found: tests/test_the_fullscreen_sheet_is_one_module_the_old_path_still_serves.py`; three files → **29 passed** | **as predicted** |
| `viewer-tests-pass` | branch | all four pass, 7 in the new file | `7 passed`, `21 passed`, `2 passed`, `6 passed` → **36 passed, 0 failed, 0 skipped**, every file exit 0 | **as predicted** |

**No prediction was contradicted, so there is nothing to fix from the runs and
no un-run fix to declare.** The base/branch difference is exactly the claim:
the definitions moved, the line count fell 8,037 → 7,289, and every old import
path and every viewer test is unchanged.

I spot-checked the probes' citations against the real files rather than
trusting the agent text — all exact:

- `scratch/base-at-6f3454363/delfin/dashboard/molecule_viewer.py:6801/6806/6811`
  are the three accessor `def`s; the new module is **ABSENT** there; the file is
  **8,037** lines.
- this branch: `molecule_viewer.py:6044` starts the explanatory comment, `:6060`
  `_FULLSCREEN_NAMES`, `:6070` `def __getattr__`, `:6081` the `AttributeError`;
  `structure_viewer_fullscreen.py:23/548/776/781/786` are the two constants and
  the three functions.
- the four caller sites (`tab_calculations_browser.py:88`,
  `tab_orca_builder.py:50`, `tab_remote_archive.py:76`, `tab_submit.py:55`) are
  **byte-identical on both trees** — the import path did not change, as claimed.

Two caveats I am not hiding:

- Probe 3 ran in a workspace that is not a git repository, so the base run could
  only report the new test as "not found", not why. The *why* is proven
  independently in `## Proof: base copy, run by me` above, in a real `git
  archive` copy of the base: 5 failed, 2 passed, `ImportError: cannot import name
  'structure_viewer_fullscreen'`.
- The base agent in probe 2 appended a self-check caveat listing the four caller
  sites as unsupported. I verified all four by hand (above); they are correct,
  so the caveat is a false alarm from the agent's own verifier, not a defect.
