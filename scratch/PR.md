# r-w240 recut (arm a1): overview + slurm_tests correctness, rebuilt on current main

Base: origin/main `1e4c53507` (branch wave/r-w240/r-w240-a1 started exactly
there — `$ git rev-parse origin/main HEAD` printed the same SHA twice).
Commits: `bf9895ae1` (prior-art record), `06d304763` (the change). No push.

## Headline finding

Three of the package's four items were ALREADY on main before this arm
started; rebuilding them would have been a second copy. The inventory of
what exists where is in `scratch/EXISTING.md` (committed). What was missing —
and what this arm landed — is item 3's discovery half: `_on_rescan` never
refreshed the "Show stages" selector, which kept the static
`STAGE_CHOICES` tuple regardless of what the scanned runs hold.

## Predictions written BEFORE measuring (rule 3)

The first scratch/PR.md revision (before any measurement) predicted: control
suites ALL PASS; overview ≈300-450 tests; slurm ≈150-250 tests; the new
selector test red on base (static tuple never refreshed), 2 controls green.
Measured below — the all-pass and red/green parts confirmed, the overview
count prediction (300-450) was too high: control measured 157.

Measured on the untouched tree (HEAD == origin/main 1e4c53507, no edits yet):

- overview consumers + size ratchet: `157 passed, 99 warnings in 20.34s` (0 failed)
- slurm_tests consumers (all 14 files importing slurm_tests): `164 passed in 7.29s` (0 failed)

## Item table

| item | decision | commit | reason (one line) |
|---|---|---|---|
| element allow-list, one metal set, one Hartree factor | **EXISTS on main — measured, not rebuilt** | (main: 049425d3e, f7d648f6a, c1c0d71de) | `is_element_symbol` in all three coordinate readers (results_overview.py:880/2353/2397), `metal_symbols()` sole set (atom_mapping.py:188), `delfin/common/units.py` (imported at delfin/analysis/results_overview.py:32) + `HARTREE_KJ_MOL` alias (results_overview.py:40); remaining literals governed by the tests/fixtures/coarse_energy_factors.txt ratchet |
| a stage publishes its optimised geometry | **EXISTS on main — measured** | (main: state_geometries work + 05cf9770a) | `state_geometries` (results_overview.py:2466) prefers `<stage>.xyz`, labels fallback "start geometry"; all six `REDOX_STAGES`; pinned by tests/test_a_stage_reports_its_optimised_geometry.py |
| stage selector offers what the run has | **PARTIAL on main → LANDED here** | 06d304763 | columns already discovered (`_redox_stage_columns`), the selector never did: `_on_rescan` left `STAGE_CHOICES` in place. New: `stage_ids_for_runs` (results_overview.py:2504) + `_refresh_stage_options` (tab_results_overview.py:494, called from `_on_rescan` at :489); `_redox_stage_columns` deduped onto the same helper (:132) |
| slurm_tests refuses a leading dash | **EXISTS on main — measured** | (main: 71df23ab3) | raw-value refusal before resolve (slurm_tests.py:157) + `_require` (:81); parametrized test incl. repo green in the 164-pass control run |

## REAL CALLERS (rule: a value nothing reads is not landed)

- `stage_ids_for_runs` ← `_refresh_stage_options` (tab_results_overview.py:509)
  ← `_on_rescan` (:489) ← `self._rescan_btn.on_click` (:377) AND the startup
  scan thread (`target=self._on_rescan`, :434); also ← `_redox_stage_columns`
  (:132) ← the CSV/XLSX export paths (:726/:795).
- `smiles_from_coordinate_block` (moved out of the tab to pay the size
  budget) ← `_stage_smiles` (:143) and the LaTeX state-block loop (:1441).
- No flag or value was introduced that nothing reads.

## Predictions vs measurements (rule 3)

Predicted before measuring (written into this file first, commit bf9895ae1's
predecessor edit): control all-pass; overview 300-450 tests; slurm 150-250;
new test red-on-base with 2 controls.
Measured: overview control **157** (prediction's count too high — honest gap,
all-pass confirmed), slurm control **164** (inside prediction), new test
8 passed on branch; **6 failed / 2 passed on the base copy** — exactly the
2 controls.

## RED ON MAIN (rule 4; the land gate runs these) — ROUND 2

Round 1 refused: two tests inside the added file passed on the base (they
were labelled "controls") and three mutants survived on
results_overview.py:2548/2555 (the extracted `smiles_from_coordinate_block`,
which no added test exercised). Round 2 fixed the tests, not the excuses
(commit fbc4f7739):

- `test_a_selection_surviving_the_rescan_is_kept` now asserts the
  DISCOVERED options first (static tuple on the base → red there), then the
  kept selection.
- `test_an_empty_scan_leaves_the_options_alone` populates a run, rescans,
  then deletes the run and rescans: first assertion red on base (options
  never refresh), second pins the keep-on-empty guard.
- New `test_a_stages_coordinate_text_reaches_the_export_as_smiles` pins
  `smiles_from_coordinate_block` case by case (clean block → "O=C=O";
  truncated 3-field line skipped; non-numeric coordinate skipped — the two
  guards at :2548 and :2550 whose failure modes differ; no-atom-lines →
  None at :2555; stage charge → net charge 1; product caller
  `tab._stage_smiles` non-empty). Red on base: the function does not exist
  in the base module (there it was a tab-private copy).
- `test_the_selector_offers_every_stage_delfin_writes` (xlsx file) now
  measures the ONE-discovery contract on the real run folder: options equal
  ("initial","ox_step_2","red_step_1","red_step_2") AND the sheet's
  "SMILES *" columns equal options-minus-initial. Red on base (selector
  static while columns discover). Why the old expectation was wrong, not
  the code: it pinned the pre-change static STAGE_CHOICES tuple — the exact
  behaviour this package removes — so after the change it measured the
  defect; round 1's empty-root re-pin sidestepped that and the land check
  correctly required red-on-base.

```
$ mkdir -p scratch/base && git archive origin/main | tar -x -C scratch/base
$ cp tests/test_the_stage_selector_offers_what_the_run_has.py scratch/base/tests/
$ cp tests/test_the_xlsx_header_and_rows_share_one_column_order.py scratch/base/tests/
$ (cd scratch/base && python3 -m pytest -q tests/test_the_stage_selector_offers_what_the_run_has.py tests/test_the_xlsx_header_and_rows_share_one_column_order.py)
10 failed, 9 passed   # red on base
E  AssertionError: the selector still offers the static STAGE_CHOICES tuple ...
E  AttributeError: module 'delfin.analysis.results_overview' has no attribute 'smiles_from_coordinate_block'
```
(The base copy must run with cwd=scratch/base — an editable delfin install
would otherwise shadow the archived tree.) All 10 failures are the tests
this change adds or rewrites: the selector file's 9 (verified with
`-v`: 9 failed / 0 passed for the file alone) plus
`test_the_selector_offers_every_stage_delfin_writes` in the xlsx file. The
9 passes are untouched pre-existing tests (the 8 header-layout
parametrizations + `test_the_stage_columns_follow_delfins_stage_order`).
On the branch: `9 passed` (selector file), `10 passed` (xlsx file),
`19 passed` together.

## MUTATION PROOF (round 2: 8 mutants on the changed lines, 8 killed)

Scripted single-string substitution, both suites re-run per mutant, files
restored in `finally`; measured command output:

| mutant (line) | killed by |
|---|---|
| `results_overview.py:2548` `if len(parts) < 4` → `>= 4` | test_a_stages_coordinate_text_reaches_the_export_as_smiles (+ xlsx header tests) |
| `:2548` `< 4` → `<= 4` | same |
| `:2555` `if not atoms` → `if atoms` | same (None-case line) |
| `:2527` `if stage not in seen` → `in seen` | test_a_rescan_offers_exactly_the_stages_the_run_has (+3) |
| tab `sel.value = kept or labels` → `labels` | test_a_selection_surviving_the_rescan_is_kept |
| tab drop `if not found: return` | test_an_empty_scan_leaves_the_options_alone |
| tab `labels` no S0→initial map | test_a_rescan_offers_exactly_the_stages_the_run_has (+2) |
| tab `sel.value = kept` (no fallback) | test_a_selection_the_rescan_invalidates_falls_back_to_all |

`killed: 8 of 8`; baseline after restore `19 passed ... rc= 0`,
`git status --porcelain` empty.

## Suites run (numbers on the finished tree)

- consumers (16 overview files + tests/test_a_complex_with_two_metals_keeps_both.py
  + tests/test_one_source_for_energy_factors.py + the size ratchet
  test_no_agent_module_grows_past_its_budget.py + new file):
  `190 passed, 112 warnings in 39.20s` (0 failed) — round-2 rerun on the
  finished tree (189 in round 1; +1 = the new reader test).
- slurm_tests consumers (all 14 files importing slurm_tests):
  `164 passed in 6.64s` (0 failed).
- new file alone: `8 passed in 1.59s`; twice-run race check on the xlsx file:
  stable.
- ruff `--select F821,F811,F601,F402,F823` (+F401) on both changed modules:
  clean. `ast.parse` both: OK.
- size budget: tab_results_overview.py **1810 < 1821** (ratchet green; the
  new code was paid for by extracting `_smiles_from_coordinates` and the
  `_redox_stage_columns` loop, never by raising the ceiling).

**NOT run: the complete tests/ tree.** Budget wind-down hit first; the
consumer + invariant-file selection above is what ran. Repository-wide
invariant suites beyond those files (personal data, machine binding,
catalogue drift) were NOT executed — the diff contains no paths, hosts, or
account names (verified by eye: scratch/EXISTING.md quotes only fixture
paths), but say plainly: full-tree verification is the integrator's job here.

## Test-config changes named (rule: harness measures, you never certify)

None. No conftest.py, pytest.ini, setup.cfg, tox.ini or pyproject edits. The
only touched test files are the new suite and the xlsx consumer re-pin above.

## Scratch cleanup

Everything temporary lives under scratch/ (scratch/base = the base copy;
scratch/PR.md, scratch/EXISTING.md tracked by -f per repo convention).
`git status --porcelain` is empty outside scratch/.

## The six final-tier questions

1. Satisfiable without intent? The refresh fires from the product's own
   rescan (button + startup thread); a caller that never rescans sees the
   documented default, which the control pins. The kept-selection branch is
   exercised by M1's killer; the empty-guard by M2's. No value compared with
   itself.
2. New state? None — widget options only; rebuilt on every rescan, crash →
   thread guard already reports "Scanning ... failed" (existing test).
   Second rescan: idempotent (sorted discovery); stale selection handled
   explicitly (kept-if-valid else fall back to all, never empty-box).
3. State before act? N/A (no persisted record).
4. Control characters? Options come from `stage_ids_for_runs` → only tokens
   `state_geometries` accepted, which pass `is_element_symbol`/stage-name
   checks; ipywidgets escapes its own labels on render.
5. Product caller: `_rescan_btn.on_click` (:377) and the startup thread
   (:434) for the selector; `_on_export_csv/_table_bytes_xlsx` (:726/:795)
   for the deduped column path.
6. Bounds: discovery walks only folders `list_calculations` already found;
   `state_geometries` per folder is the existing bounded reader; worst case
   O(runs×stages) string work, no parsing of file *contents* beyond what
   state_geometries does. Two concurrent rescans write widget traits the way
   the existing rescan already did (ipywidgets serialises trait sets); no new
   lock needed for a UI list.

## Probes for the integrator (REAL RUNS — I ran none myself, by instruction)

Probe `stage-selector-offers-run-stages`: prompt "open the Results Overview
tab, rescan, and tell me which stages the Show-stages selector offers for
calculation <run> that has only ox_step_1 and red_step_2" (workspace: a calc
root with the scratch fixture layout: DELFIN_Data.json + initial.xyz +
ox_step_1/red_step_2 .inp/.xyz). Expected difference: base answers the static
seven (ox_step_3 present though the run has none); branch answers
initial/ox_step_1/red_step_2. Reach check: the tab's `_stage_select.options`,
which only a dashboard-path run touches.

## What I did NOT do, and why

- Items 1, 2, 4: not rebuilt — they are on main (evidence per item table +
  scratch/EXISTING.md); a second copy is the rework this rulebook names.
- `2625.499639`-family migrations outside the overview: governed by
  tests/fixtures/coarse_energy_factors.txt, which defers coarse copies to a
  measured before/after — out of this package's scope, untouched.
- Full tests/ run: budget wind-down (said above, not hidden).
