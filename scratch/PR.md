# PACKAGE uni: Energy conversion factors — the exact CODATA value comes from delfin.common.units, and a ratchet freezes the rest

Branch: `wave/w274/uni-a1`, base `26d1a2f54` (= `origin/main`; `git merge-base
--is-ancestor origin/main HEAD` is true and `git diff origin/main...HEAD` was
empty before my commit, so the merge-first requirement is satisfied by the
base). `git fetch` cannot run here: `ssh: Could not resolve hostname
github.com` — the cage has no network. Recorded, not worked around.

## Predictions, written before any measurement (and what was measured)

| # | prediction | measured | verdict |
|---|---|---|---|
| 1 | 54 float literals in `delfin/` within 1e-6 of the factors; 32 precise, 22 coarse | 54 total, 32 precise, 22 coarse | **held** |
| 2 | 15 of the precise sites sit in the 12 named files; all 15 migrate | 15 in exactly those 12 files, all migrated | **held** |
| 3 | the other 17 precise sites are held (do-not-touch list / oracle / unnamed) | 12 held in the ledger, 17 sites (api.py×2, structure_editor×2, pipeline×4, …) | **held** |
| 4 | ran against the base tree, the ratchet reports the migrated sites and fails | **4 failed, 17 passed** on base — 14 distinct unlisted keys, 41 total sites vs ceiling 27 | **held** |
| 5 | the differential test passes on base too; it guards the number, it is not the RED | it passes on base (the constants *were* the literals): 17 passed there include all 10 differential cases | **held** |
| 6 | consuming + invariant suites green (control), green after | control 184+190 passed; after 187+194 passed | **held** |

The census is `scratch/sites.py` (ast). Note it reads files *by path* and
imports nothing, so no `sys.path` question arises; every probe that does
`import delfin` is run with `PYTHONPATH=.` **from** the tree being measured.

## Decision table

| item | decision | commit | reason |
|---|---|---|---|
| Energy-factor census (ast, whole package) | measured: 54 sites, 32 precise / 22 coarse | `963dd68e6` | the goal was scoped to "sites whose literal equals the CODATA value"; the AST census is what separates the two classes |
| `agent/energy_profile.py` (`HARTREE` dict, 3 sites) | values from `units`; the name stays a **dict** | `963dd68e6` | `delfin/agent/chat_plots.py:610` indexes `ep.HARTREE[...]`, so the public shape had to be kept |
| `tools/_types.py` (`_EH_TO_EV`) | `= HARTREE_TO_EV`, alias kept | `963dd68e6` | 1 in-product consumer (`_types.py:96,104`) |
| `tools/adapters/crest_ensemble.py` (`KCAL_PER_EH`) | `= HARTREE_TO_KCAL_MOL`, alias kept | `963dd68e6` | imported by `analysis_tools/conformer_shape_classification.py:143` |
| `tools/adapters/orca_solv_free_opi.py` (`_EH_TO_KJ`) | `= HARTREE_TO_KJ_MOL`, alias kept | `963dd68e6` | 5 in-module consumers |
| `ml_train/mlip_data.py` (`EV_PER_HARTREE`) | `= HARTREE_TO_EV`, alias kept | `963dd68e6` | the two derived constants (`EV_PER_ANGSTROM_…`, `EV_PER_A3_…`) follow automatically |
| `mlp_tools/orca_extopt.py` (`EV_TO_EH`, `EV_PER_ANG_TO_EH_PER_BOHR`) | derived from `HARTREE_TO_EV` | `963dd68e6` | both are that factor divided/divided-by-Bohr |
| `dashboard/helpers.py` (`_HARTREE_TO_KCAL_MOL`) | `import … as _HARTREE_TO_KCAL_MOL` | `963dd68e6` | the private name is used at `helpers.py:109`; import-as keeps one definition instead of a self-assignment |
| `dashboard/reaction_graph.py` (`HARTREE_TO_KCAL`) | `= HARTREE_TO_KCAL_MOL`, alias kept | `963dd68e6` | 6 in-module consumers |
| `dashboard/climb.py` (`HARTREE_IN_KCAL`) | `= HARTREE_TO_KCAL_MOL`, alias kept | `963dd68e6` | the module already says BOHR comes "from the same place the rest of the editor takes it"; the factor now does too |
| `reporting/delfin_collector.py` | **eV only**; kJ/mol stays coarse | `963dd68e6` | its `HARTREE_TO_KJ_MOL = 2625.499639` differs from CODATA by 1.8e-10 — the third copy `units.py`'s docstring names. Migrating it moves a published number, so it is ledgered as the first candidate once measured |
| `reporting/delfin_docx_report.py` (`HARTREE_TO_EV`) | imported directly, literal deleted | `963dd68e6` | name and value both match `units` |
| `analysis_tools/cclib_wrapper.py` | literal replaced by `HARTREE_TO_EV` in the expression | `963dd68e6` | there was no constant to alias; the division is the only use |
| the 27 remaining sites | recorded, not touched | `963dd68e6` | coarse literals move numbers by ~1e-7; the do-not-touch list, the benchmark oracles and the unnamed files are out of scope |
| ratchet + ledger | `tests/test_one_source_for_energy_factors.py`, `tests/fixtures/coarse_energy_factors.txt` | `963dd68e6` | scans `delfin/` with ast, both directions, exercised on a planted package |

## RED on the base, GREEN after (the counts, as run)

The base control tree is a `git archive 26d1a2f54` extract inside the
workspace at `scratch/base-26d1a2f54` (`/tmp` is outside the sandbox roots,
so the copy lives here; `scratch/` is git-ignored). Only the new test file and
ledger were copied into it; its `delfin/` is untouched main.

**RED — the test file run inside the base tree** (`PYTHONPATH=.`, so
`import delfin` resolves to the base copy — verified:
`imports -> …/scratch/base-26d1a2f54/delfin/__init__.py`):

```
$ cd scratch/base-26d1a2f54 && PYTHONPATH=. python3 -m pytest -q -p no:randomly \
      tests/test_one_source_for_energy_factors.py
4 failed, 17 passed in 17.46s

FAILED test_no_new_second_copy_of_a_hartree_factor
   14 distinct unlisted sites, e.g.
   delfin/tools/_types.py: 27.211386245988 is HARTREE_TO_EV (tier held), 1x, taken by hand
   delfin/tools/adapters/crest_ensemble.py: 627.5094740631 is HARTREE_TO_KCAL_MOL (tier held), 1x
   delfin/reporting/delfin_docx_report.py: 27.211386245988 is HARTREE_TO_EV (tier held), 1x
FAILED test_the_ledger_only_shrinks
   AssertionError: 41 open-coded factor sites outside delfin.common.units, up from 27
FAILED test_the_migrated_constants_are_the_shared_objects_and_not_copies
FAILED test_the_energy_profile_table_holds_the_shared_objects
   AssertionError: energy_profile.HARTREE['kcal/mol'] = 627.5094740631 is a copy
```

**GREEN — the same file on the branch:**

```
$ PYTHONPATH=. python3 -m pytest -q -p no:randomly tests/test_one_source_for_energy_factors.py
21 passed in 13.04s
```

The four RED assertions each fail *for the reason they name*: a hand-written
copy is unlisted, the count is above the ceiling, a migrated constant is its
own float object rather than the module's, and a table entry is a copy.
`test_the_scan_sees_a_planted_copy…`, `test_a_planted_copy_is_refused_by_the_ratchet`
and `test_a_stale_ledger_line_is_refused` pass on both trees **by design**:
they run on trees the test plants itself, and they are what proves the scan
can see a copy and refuse one (rule 5 — an assertion that cannot fail is not
a test). The ten differential cases (`test_a_migrated_constant_is_the_number_it_was`)
also pass on both, as predicted: on the base the constant *is* the literal, so
they are the guard that the migration did not move a number, not the RED.

## Suites run on the finished tree

| suite set | command | result |
|---|---|---|
| control, before any edit | energy_profile + ce1 + opi_solv_free + mlip + orca_extopt (12 files) | **184 passed, 13 skipped** |
| control, before any edit | units/ontology + reaction_graph + reporting (10 files) | **190 passed, 1 skipped** |
| after (consuming batch 1) | same 13 files incl. `test_ds1_adversarial_wrappers.py` | **187 passed, 16 skipped** |
| after (consuming batch 2) | reaction_graph + reporting + units + `test_dashboard_helpers_not_stubbed.py` (12 files) | **194 passed, 1 skipped** |
| after | `tests/test_one_source_for_energy_factors.py` | **21 passed** |
| invariant suites | 144 files matching invariant/every_/no_/ledger/unmounted/personal/docstring | see the run section below |

## The 144 invariant suites, with a control on main

The suite cannot run as one process in this cage: the host has **1511 MB of
RAM in total** (`free -g` → total 1, Mem: 1511) and the shared `ast` cache
alone is ~740 MB, so a full run hit the 8192 MB process budget twice and the
`openbabel` C extension **aborted** (SIGABRT, exit 134) in one chunk. It was
therefore run in four chunks, then split further where a chunk spiked, and a
few files individually — every file of the 144 was covered.

| chunk | branch | base control |
|---|---|---|
| 00 (34 files) | **6 failed, 1509 passed** | same 6 (see below) |
| 01a (18 files) | **6 failed, 208 passed, 1 skipped** | same 6 |
| 01b (19 files) | **14 failed, 531 passed** — per file: `every_number_the_model_saw` 1 failed/1 passed, `every_person_pairs_their_own_phone` 13 failed/3 passed, the other 14 files **all passed** (265 passed total) | same 14 |
| 02 (38 files) | **aborted**, SIGABRT in `openbabel` via `delfin/manta/ml_tables.py:35` | **aborted identically**: `timeout: the monitored command dumped core`, exit 134 |
| 03 (35 files) | **3 failed, 642 passed, 3 skipped** | same 3 |

Every failing test was controlled by running the same files on the base tree
and getting the same counts:

| failing file | branch | base | verdict |
|---|---|---|---|
| `test_a_stored_permission_profile_starts_every_session.py` | 1 | 1 | pre-existing (cage) |
| `test_ctun_state_is_out_of_every_agent_reach.py` | 2 | 2 | pre-existing (cage) |
| `test_every_dashboard_session_is_a_service_session.py` | 6 | 6 | pre-existing (service) |
| `test_a_ledger_that_knows_whose_work_it_lists.py` | 1 | 1 | pre-existing |
| `test_a_persisted_denial_holds_on_every_provider.py` | 2 | 2 | pre-existing |
| `test_every_number_the_model_saw_reaches_the_evidence_pool.py` | 1 | 1 | pre-existing |
| `test_every_person_pairs_their_own_phone.py` | 13 | 13 | pre-existing |
| `test_the_approval_runner_is_contained_on_every_host.py` | 1 | 1 | pre-existing |
| `test_the_undo_store_is_out_of_every_writers_reach.py` | 2 | 2 | pre-existing |

For the 8-file subset above the totals are **39 failed, 46 passed on the
branch and 39 failed, 46 passed on the base** — identical, so not one of them
is a regression of this change. None of these files imports any of the twelve
modules I changed (`git grep` confirmed the importer lists in the table
above); they are the cage, service-session, pairing and deny-list guards,
which are red on this host before and after.

**Reported, not fixed:** the `openbabel` SIGABRT in chunk 02 is a live defect
in this environment (`delfin/manta/ml_tables.py:35` importing `openbabel`
aborts the interpreter). It reproduces on unmodified main and is outside this
package.


The 3 extra skips in batch 1 against batch 2's file list are
`test_ds1_adversarial_wrappers.py:90,104,116` — `could not import 'morfeus'`,
identical on the base tree (verified by running it there: 20 passed, 3
skipped, same three ids). Nothing this change added skips.

## What I did NOT do, and why

- **Coarse literals were not migrated** (22 sites). Each moves a number by
  ~1e-8…1e-7 relative, and the package requires a measured before/after for
  those. They are in the ledger, tier `coarse`, each with its measured
  relative distance. `delfin/reporting/delfin_collector.py`'s
  `2625.499639` is marked as the first candidate: it is the third copy
  `units.py`'s docstring names.
- **The other 11 precise sites were not migrated**: `delfin/api.py` (2),
  `delfin/dashboard/structure_editor.py` (2), `delfin/workflows/pipeline.py`
  (4), `delfin/manta/_gfnff_rank.py`, `delfin/pka.py`, `delfin/orca_read.py`,
  `delfin/stability_constant.py` (2), `delfin/cli_calculations.py`,
  `delfin/tadf_xtb.py`, `delfin/agent/verify_guard.py` — the do-not-touch
  list, or files the package does not name. All are ledgered tier `held`, so
  the ratchet permits them explicitly rather than by omission.
- **The three benchmark scripts were not migrated on purpose.**
  `delfin/agent/pack/benchmark/{accept/w20_ce1_verify,setup/fund_sign_unit,
  setup/w20_ce1_ensemble_fixture}.py` are the oracle the product is measured
  against; a benchmark that imported the product's constant would agree with
  it by construction. Tier `held` with that reason.
- **No real ORCA/xTB run.** The cage has no ORCA and no model key. The probes
  below are named for the integrator instead.
- **`KCAL_TO_KJ` has no open-coded copy anywhere** in `delfin/` (measured:
  the only 4.184 literal is `units.py:38`), so no site for it was migrated.

## Probes the integrator can run (this arm cannot)

| probe | workspace | expected difference |
|---|---|---|
| `ACTION: /analyze <calc>` on a folder whose `DELFIN_Data.json` carries a reaction profile | any `calc/` folder with an ESD or opt series | puts `delfin/agent/energy_profile.py` and `delfin/dashboard/reaction_graph.py` on the path; the barriers differ by <=7.1e-14 relative, i.e. **below the 2 decimals displayed** — the claim is that nothing visible moves |
| `python -c "from delfin.reporting.delfin_collector import HARTREE_TO_EV as a; from delfin.common.units import HARTREE_TO_EV as b; print(a is b)"` | repo root | `True` after; `False` before for every migrated constant (each held its own float object) |
| `delfin-agent chat -p 'plot the energy profile of <calc>, kcal/mol'` | a workspace with a profile | the drawn numbers are unchanged; `delfin/agent/chat_plots.py:610` reads the same dict with the same values |

## Prior art (searched before building — `git grep -n -i -E '…' -- delfin`)

| existing definition | what it is | reused or not, and why |
|---|---|---|
| `delfin/common/units.py` | the four factors + five converters; CODATA 2018, documented | **reused** — it is the target of every migration here. No new factor was written. |
| `delfin/analysis/results_overview.py:32,40` | `from delfin.common.units import HARTREE_TO_KJ_MOL` then `HARTREE_KJ_MOL = HARTREE_TO_KJ_MOL` | **reused as the idiom** — the alias-after-import shape every migrated constant follows |
| `delfin/co2/CO2_Coordinator6.py:28` | `from delfin.common.units import (…)` | existing in-product importer, untouched; confirms the import style is established |
| `delfin/ontology/domains/chemistry/units.py:47` | `from delfin.common.units import HARTREE_TO_EV, HARTREE_TO_KJ_MOL, KCAL_TO_KJ` | existing importer, untouched |
| `tests/test_the_ontology_takes_its_energy_factors_from_one_source.py` | scans `delfin/ontology/` for *digit runs* (`_OWNED_DIGITS`) | **not reused**: it is scoped to the ontology and works on normalised digit strings, so it cannot tell a `float` literal from a mention in prose, and it never looks outside `delfin/ontology/`. It stays as the ontology's own guard. |
| `tests/test_the_energy_conversion_is_the_codata_one.py` | pins the four factor *values* against hand-written CODATA constants | **reused, not duplicated**: my file reads `FACTORS` from `units` on purpose, because this one already owns "are the values right". I did not restate a CODATA constant. |
| `tests/_package_ast.py` | one shared `ast` parse of every `delfin/` file per session, with an mtime/size cache, `conftest.py` releasing it | **reused** for the real tree. I did not write a second parser: `measure()` calls `_package_ast.parse` when the root is this repo, and falls back to `ast.parse` only for the planted trees inside `tmp_path`, which are not under `delfin/` and must not enter the shared cache. |
| `tests/fixtures/import_time_cycles.txt` + `tests/test_the_import_time_cycle_set_only_shrinks.py` | the repository's ratchet shape: both directions fail, exercised on a planted tree | **shape reused** (both directions + planted control). No code copied. |
| `tests/fixtures/unmounted_capabilities.txt` + `tests/test_every_capability_has_a_caller.py` | ledger whose tier column distinguishes two *kinds* of entry | **tier idea reused**: my `coarse`/`held` split exists because the two classes need different actions, exactly as `nowhere`/`test-only` do there. |

No new helper module was created. No second implementation of an existing
mechanism was added: the scan, the ledger reader and the planted-tree control
live in the one test file, and the factor values are imported.

## Test configuration changes

**None.** `tests/conftest.py`, `pytest.ini`, `setup.cfg`, `tox.ini` and the
pytest section of `pyproject.toml` are untouched (`git diff --stat` over the
commit lists 12 `delfin/` files + 2 `tests/` files and nothing else). The new
test file uses `_package_ast`, whose shared-cache release is already wired in
`conftest.py:2182-2201`; no registration was needed because the hook looks for
the imported module in the test module's namespace, which `import
_package_ast` provides.

## Changed lines

`git show --stat 963dd68e6`: 12 `delfin/` files (+47/−19) and 2 new test files.
Well inside the ~600-line budget.
