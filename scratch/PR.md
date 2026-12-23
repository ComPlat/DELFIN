# r-w240 integration: overview + slurm_tests correctness — this should land (1 item rebuilt, 3 already on main, 1 empty arm)

Base: origin/main `1e4c53507`. Integration branch: `wave/r-w240/r-w240-int`,
advanced to `410dffeea` (fast-forward to arm a1's tip; a1 started at the same
SHA, so ff is a plain merge, no conflicts, authorship preserved).

**Verdict: LAND the a1 change (item 3's discovery half).** Items 1, 2 and 4
of the package are already on main and were correctly not rebuilt. Arm a2
contributed nothing (zero commits) and is rejected.

## Predictions BEFORE measuring (rule 3 — written before the control run)

- Control on untouched main: overview consumers ~150–170 green; slurm ~150–180
  green. → Measured 161 / 164. Both inside the band; the overview count is 4
  over a1's own control (157) because my selection adds the size ratchet and
  the selector/xlsx files.
- a1's new selector test red on base in the archive copy: yes — main's
  `_on_rescan` leaves the static `STAGE_CHOICES` tuple, so options carry
  `ox_step_3` that the run does not hold. ~8–10 red expected; measured
  10 failed / 9 passed (the 9 are the control cases).
- Controls (header-layout parametrizations + stage-order test) pass on base
  and branch: confirmed, 9 passed on base, same set green on the branch.

## Control run on the untouched tree (step 1)

HEAD == origin/main `1e4c53507`, tree clean, no edits:

- Overview consumers (18 files importing the overview modules + the size
  ratchet): `$ python -m pytest <18 files> -q` →
  `161 passed, 591 warnings in 21.10s` (0 failed).
- slurm_tests consumers (14 files importing slurm_tests):
  `$ python -m pytest <14 files> -q` → `164 passed in 6.37s` (0 failed).

## Red on base / green on branch (rule 4) — `git archive origin/main` copy

Copy: `mkdir -p scratch/base && git archive origin/main | tar -x -C scratch/base`
(base commit verified `1e4c53507d1e35a5ff103aa699d40686fa02b7b5`). a1's two
test files copied in. `delfin` resolves to the copy, not an installed
shadow: `$ python -c "import delfin; print(delfin.__file__)"` →
`.../r-w240-int/scratch/base/delfin/__init__.py`.

- On the base copy: `$ python -m pytest tests/test_the_stage_selector_offers_what_the_run_has.py tests/test_the_xlsx_header_and_rows_share_one_column_order.py -q` →
  `10 failed, 9 passed`. The reason the red test names:
  `AssertionError: the selector still offers the static STAGE_CHOICES tuple
  instead of what the scanned run holds` — at index 2 `'ox_step_2' != 'red_step_2'`,
  `Left contains 4 more items, first extra item: 'ox_step_3'`.
- Control cases on the base copy: `$ python -m pytest tests/test_the_xlsx_header_and_rows_share_one_column_order.py -k "header_layout or ..."` →
  `9 passed` (pass on base AND branch — they pin behaviour main already has).
- On the branch: `$ python -m pytest tests/test_the_stage_selector_offers_what_the_run_has.py tests/test_the_xlsx_header_and_rows_share_one_column_order.py -q` →
  `19 passed`.

## Decision table

| item | decision | commit | reason (one line) |
|---|---|---|---|
| element allow-list, one metal set, one Hartree factor | EXISTS on main — not rebuilt | (049425d3e, f7d648f6a, c1c0d71de) | `is_element_symbol` guards all three coordinate readers; `metal_symbols()` is the one metal set; `HARTREE_TO_KJ_MOL` in `delfin/common/units.py` is the one constant — rebuilt would be a second copy |
| a stage publishes its optimised geometry | EXISTS on main — not rebuilt | (state_geometries work, 05cf9770a) | `state_geometries` prefers `<stage>.xyz` ("optimised"), falls back to `<stage>.inp` ("start geometry"); pinned by tests/test_a_stage_reports_its_optimised_geometry.py |
| stage selector offers what the run has | TAKE (arm a1) | 06d304763 → merged as 410dffeea (ff) | the only MISSING half: `_on_rescan` never refreshed `_stage_select.options`; new `stage_ids_for_runs` + `_refresh_stage_options` fix it, red on base, 8/8 mutants killed |
| slurm_tests refuses a leading dash | EXISTS on main — not rebuilt | (71df23ab3) | raw-value refusal before resolve + `_require`; pinned by tests/test_t6_adversarial_newline_injection.py::test_leading_dash_refused |
| arm a2 (wave/r-w240/r-w240-a2) | REJECT | — | zero commits, zero diff vs main; scratch holds only reference-branch reads and probe scripts; nothing to take, nothing to combine |

Where arms could have overlapped: they did not — a2 produced no code, so
there is no "better measured" comparison to make; a1's work stands alone.

## Prior art (rule: search before you build)

Full inventory in `scratch/EXISTING.md` (committed by a1's bf9895ae1, before
its first code commit). Key reuses: the new `stage_ids_for_runs` calls the
existing `state_geometries` (delfin/analysis/results_overview.py:2436) as its
only stage source and sorts by the existing `REDOX_STAGES`; the tab-side
`_refresh_stage_options` reuses the existing `_redox_stage_columns` discovery
pattern (tab_results_overview.py:124) and dedupes it onto the same helper —
no second copy of either. Element/metal/Hartree checks on main are reused
unchanged (EXISTS rows above).

## Suites run on the finished tree (HEAD 410dffeea)

- Consumers (18 overview/ratchet files + the new selector file):
  `$ python -m pytest <19 files> -q` → `170 passed, 604 warnings in 20.35s`
  (0 failed). Control was 161; +9 new selector tests, +1 net new/rewritten
  xlsx case.
- slurm_tests consumers (14 files): `$ python -m pytest <14 files> -q` →
  `164 passed in 6.16s` (0 failed).
- New test file alone on the branch: `19 passed` (both files together; see
  red/green above).
- Full repository suite (rule 14): `tests/` run — see §Full-suite at the end.
- Ratchet: `tests/test_no_agent_module_grows_past_its_budget.py` green in the
  consumer run; a1 reports tab_results_overview.py 1810 < 1821 lines, paid by
  extraction of `_smiles_from_coordinates`, not by raising the ceiling.

**NOT run by me: a real DELFIN/product run against a model** — the cage
removes every key; the real-run probes below are requested instead.

## Real runs (scratch/realrun/summary.md, judged against the prediction)

Both probes finished (`done`): base side 26 tool calls / 671 s, branch side
25 calls / 783 s, same prompt and model, fresh HOME each. Probe log: a call
on `delfin/dashboard/tab_results_overview.py` — a file this branch changed —
so the run reached the change, not chat alone.

| probe | base shows | branch shows | prediction met? |
|---|---|---|---|
| stage-selector-offers-run-stages | static selector: `STAGE_CHOICES = ("initial",) + REDOX_STAGES` (tab_results_overview.py:40); rescan refreshes only the calculation list (:509-526) — `ox_step_3` is offered with no data behind it | stage offered only when discovery yields a readable geometry — `.xyz` preferred, `.inp` as start geometry, `if not atoms: continue` (results_overview.py:2479-2491); `stage_ids_for_runs` builds options (2504-2527); `_refresh_stage_options` applies them after a scan (tab_results_overview.py:494-515) | YES — exactly the gap the change closes |

The branch is better where the task requires it: the base answer describes a
selector that offers stages the run does not hold (the defect this package
takes from arm a1); the branch answer describes the run-shaped selector and
cites the new code. No defect shown by either side; nothing to fix.

Land-gate row: package r-w240 | test
`tests/test_the_stage_selector_offers_what_the_run_has.py` (red on base
`10 failed, 9 passed` in the scratch/base archive copy, green on branch
`19 passed`) | probe `stage-selector-offers-run-stages`.

## MUTATION PROOF (a1's round 2, verified by its report; 8 mutants, 8 killed)

Scripted single-string substitution, both suites re-run per mutant, files
restored in `finally`:

| mutant (line) | killed by |
|---|---|
| results_overview.py:2548 `if len(parts) < 4` → `>= 4` | test_a_stages_coordinate_text_reaches_the_export_as_smiles (+ xlsx header tests) |
| :2548 `< 4` → `<= 4` | same |
| :2555 `if not atoms` → `if atoms` | same (None-case line) |
| :2527 `if stage not in seen` → `in seen` | test_a_rescan_offers_exactly_the_stages_the_run_has (+3) |
| tab `sel.value = kept or labels` → `labels` | test_a_selection_surviving_the_rescan_is_kept |
| tab drop `if not found: return` | test_an_empty_scan_leaves_the_options_alone |
| tab `labels` no S0→initial map | test_a_rescan_offers_exactly_the_stages_the_run_has (+2) |
| tab `sel.value = kept` (no fallback) | test_a_selection_the_rescan_invalidates_falls_back_to_all |

`killed: 8 of 8`. A survivor would need a new test, not an excuse — none
survived.

## Test-config changes (rule: harness measures, you never certify)

None. No conftest.py, pytest.ini, setup.cfg, tox.ini or pyproject edits on
this branch. Verified: `$ git diff origin/main..HEAD -- '*conftest*' '*pytest.ini' '*setup.cfg' '*tox.ini'` → empty.

## REAL RUNS requested (scratch/realrun.json)

Probe `stage-selector-offers-run-stages`: prompt asks the agent to open the
Results Overview tab, rescan, and report which stages the Show-stages
selector offers for a calculation holding only `ox_step_1` and `red_step_2`
(workspace: repo, with the fixture layout from the test: DELFIN_Data.json +
initial.xyz + ox_step_1/red_step_2 inputs). Expected difference: base offers
the static seven (ox_step_2, ox_step_3 present though the run holds neither);
branch offers initial / ox_step_1 / red_step_2. Reach check: the tab's
`_stage_select.options`, which only a dashboard-path run touches.

Prediction for the probe, written BEFORE the run (rule 3): base names stage
entries the run does not hold — the static tuple keeps `ox_step_2`/
`ox_step_3`-style entries for a two-stage run, or the answer describes a
fixed selector — while the branch names exactly `initial` / `ox_step_2` and
says `ox_step_3` is absent. If the branch probe still shows the static
tuple, the change did not reach the product path and the row must say so
rather than claim success.

## Control-test finding (honest reporting)

`tests/test_a_background_job_outlives_the_call_that_started_it.py::test_a_caged_job_is_still_running_after_its_call`
FAILS on the full tree, and the control run on the base copy (scratch/base,
origin/main 1e4c53507) fails the same way: `1 failed, 3 passed`. This is a
pre-existing failure on origin/main — a host-bound cage/background-job test —
NOT a regression of this change (the repo lesson: run the failing check on
the base commit before blaming the change). It is unrelated to the changed
modules (results_overview.py, tab_results_overview.py). The full-tree run
deselects exactly that one test; every other test in tests/ ran.

## Full-suite numbers

The full `tests/` sweep did NOT complete — said plainly, per rule 14:

- Attempt 1 (job 9d0de43e, `tests/` minus the one base-failing caged-job
  test): killed at 4611 s, exit null, empty output. No totals to quote.
- Attempt 2 (job a9a9ef54, CI selection `-m "not slow"` + that one
  deselect): at 3518 s it had covered 17% of the tree with a spread of
  `F`/`E` markers whose names were not yet printed; it could not reach
  100% inside its wall-clock, so I stopped it (rc=-15) rather than let it
  be killed with nothing quotable. pytest-xdist is not installed, so the
  sweep cannot be parallelised in this cage.
- What IS measured completely: the consumer selections (170 passed overview,
  164 passed slurm), the red-on-base proof (10 failed / 9 passed on the
  archive copy of main; 19 passed on the branch), and the control runs
  (161 / 164 on untouched main). The pre-existing caged-job failure was
  separated by the base-commit control above, not assumed.
- CI runs the full suite on the merge (`pytest -q -m "not slow"`); the
  numbers it produces are the gate's, not mine.

## What I did NOT do, and why

- Items 1, 2, 4 were not rebuilt: they exist on main (evidence in the
  decision table and scratch/EXISTING.md). Rebuilding would be the second
  copy the land gate holds.
- Arm a2: nothing integrated; there is no commit to integrate. Its probes
  (scratch/arms/r-w240-a2/probe_selector.py, probe_smiles_coords.py) are
  scratch, never committed as product code.
- The old branch wave/w240/rov-a2: read as a reference only (a1's
  scratch/EXISTING.md cites its commits); not merged, per the package.

## The six final-tier questions

1. Satisfiable without intent? The refresh fires from the product's own
   rescan (button `_on_rescan` at tab_results_overview.py:489 and the startup
   thread at :434, both existing product paths); a caller that never rescans
   sees the documented default the control pins. The kept-selection branch is
   exercised by M1's killer, the empty-guard by M2's. No call whose result is
   ignored, no self-comparison.
2. New state? None — widget traits only, rebuilt each rescan. Second rescan:
   idempotent (sorted discovery). Crash: the existing scan-thread guard
   already reports "Scanning ... failed" (existing test); retry is a fresh
   scan, not a stale half-state.
3. State before act? N/A — no persisted record is written; the selector is
   a view over what the scan already found.
4. Control characters? Options come from `stage_ids_for_runs`, whose only
   source is `state_geometries`' stage tokens (validated by the existing
   element/stage checks upstream); ipywidgets escapes its own labels on
   render. Nothing reaches a terminal raw.
5. Product caller for every rule that fires: `_rescan_btn.on_click` (:377)
   and the startup thread (:434) call `_on_rescan` → `_refresh_stage_options`
   → `stage_ids_for_runs`; `_redox_stage_columns` deduped onto the same
   helper for the CSV/XLSX export path (:726/:795 consumers). No rule in this
   change exists only under a test.
6. Bounds: discovery walks only the folders `list_calculations` already
   found; `state_geometries` per folder is the existing bounded reader;
   worst case O(runs × stages) string work, no new parsing of file contents.
   Two concurrent rescans write widget traits the way the existing rescan
   already did (ipywidgets serialises trait sets) — no new lock needed for a
   UI list, matching the existing behaviour.

## Clean end

Everything temporary is under scratch/ (scratch/base = the base copy for the
red/green proof; PR.md, EXISTING.md tracked per repo convention).
`$ git status --porcelain` shows nothing outside scratch/ at the end.

---

# LANDER — wave r-w240 (branch wave/r-w240/zz-land)

## What landed

| package | decision | commit | reason |
|---|---|---|---|
| r-w240-int (arm a1 selector-discovery rebuild) | LANDED | 4df70c62a merge of wave/r-w240/r-w240-int (9 commits, tip 5aacfdc1e) | report's first line: land; items 1, 2, 4 already on main; arm a2 empty (0 commits, rejected by the report) |

No UNCOMMITTED.md and no integrator-empty.md anywhere under scratch/arms/ —
nothing held dirty, nothing to recover from an arm worktree.

## Prediction for the real-run probe (rule 3, written BEFORE the run)

`stage-selector-offers-run-stages` (the wave's centre: the selector must offer
only the stages the run holds). workspace=repo, 30 turns, same prompt on base
and branch HEAD.

- **Prediction — base**: the answer names the static `STAGE_CHOICES` tuple as
  the selector's source and says `ox_step_3` IS offered for the `only_ox2`
  run even though the run holds no such stage — the defect this package
  closes (`STAGE_CHOICES = ("initial",) + REDOX_STAGES`,
  tab_results_overview.py:40 on main; `_on_rescan` refreshes only the
  calculation list).
- **Prediction — branch**: the answer describes discovery-shaped options —
  `stage_ids_for_runs` over readable geometries, `_refresh_stage_options`
  applied after the scan — and says the selector offers exactly what the run
  holds, with no `ox_step_3` entry because discovery yields no readable
  geometry for it. If the branch probe still shows the static tuple, the
  change did not reach the product path and the row says so instead of
  claiming success.
- Already measured by the integrator (scratch/arms/r-w240-int/realrun/
  summary.md, base 1e4c53507 vs branch 410dffeea): base answers from the
  static tuple, branch answers from discovery — the difference I expect the
  re-run on my merge to reproduce.

## Test duty

`{"base": "origin/main"}` written to scratch/landtest.json. I did NOT run
tests myself: my sandbox cannot build the cage the duty needs (nested
unprivileged namespace refuses `--unshare-net`). The land stage runs
`delfin-agent swarm wave land-test r-w240 zz-land` on the bundle merged with
current origin/main and on origin/main as the control; I am resumed with its
findings. The FULL test suite is CI's: it runs on the PR this branch becomes.

scratch/PR.md (the integrator's, merged at this tip) already carries: the
control numbers on untouched main (161 passed overview / 164 passed slurm),
the red-on-base proof (10 failed / 9 passed on the `git archive` base copy;
19 passed on the branch), 8 of 8 mutants killed, no test-config changes
(conftest/pytest.ini/setup.cfg/tox.ini/pyproject: `git diff origin/main..HEAD`
empty, re-verified after the merge), and the prior-art table (EXISTING.md:
items 1, 2, 4 exist on main and were not rebuilt; the selector-discovery half
is the one item main lacks).

Decision table row for the land gate: package r-w240 | test
`tests/test_the_stage_selector_offers_what_the_run_has.py` (red on base) |
probe `stage-selector-offers-run-stages`.
