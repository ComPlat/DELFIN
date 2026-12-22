# r-w201-a1: Classic/manual job population and the OCCUPIER file rewrite each exist once

## Prediction BEFORE measuring (rule 3)

- Control run of the 36 consumer suites + the census freeze test on the
  untouched tree: I predict **all pass, 0 failures** (these are CI-gated
  suites on main). If anything fails here it is pre-existing and must be
  reported, not blamed on my change.
- After folding: I predict the clone-size rows
  `classic.py::_populate_classic_jobs|_populate_manual_jobs` (1213) and
  `cli.py` OCCUPIER rewrite (not currently in the fixture — the inline block
  in `main()` is too small to be a cluster member on its own) drop or
  disappear from `tests/fixtures/duplication_census.txt`.
- Mutation proof: 3 mutants on the folded shared code, all killed by the new
  tests + existing consumer tests.

## Control run (untouched tree) — MEASURED

$ python3 -m pytest -q -m "not slow" --timeout=300 --timeout-method=signal <36 consumer suites> tests/test_the_duplication_census_freezes_its_number.py tests/test_the_dup_command_is_the_door_beside_the_ratchet.py
> 1645 passed, 31 deselected, 1 warning, 1 error in 235.47s (0:03:55)

The single teardown ERROR is the conftest checkout-leak guard reporting
`scratch/populate_diff.txt` — a file this agent wrote INTO the workspace
while the suite ran (rule 12 reminder). It is not a suite failure: alone,
`pytest tests/test_the_dup_command_is_the_door_beside_the_ratchet.py` →
"3 passed in 1.52s". The final verification run must not write scratch
files concurrently. Consumer list: scratch/consumers_all.txt (36 files,
grep for `from delfin.cli import|import delfin.cli|delfin.cli.` and
`workflows.engine.classic|parallel_classic_manually`).

## ANALYSIS (done, drives the fold — verified on origin/main 263a267ae)

### Population fold (delfin/workflows/engine/classic.py)
`_populate_classic_jobs` (:2074) vs `_populate_manual_jobs` (:2403): 327 vs
325 lines, difflib ratio 0.902, 270 lines matched in blocks >=5; the full
n=1 diff is only ~12 real differences (scratch/populate_diff.txt):
1. `broken_sym = kwargs['broken_sym']` (classic) vs
   `ground_broken_sym = kwargs.get('ground_broken_sym','')` (manual) —
   used in initial run_IMAG + read_and_modify_file_1 args.
2. initial gate: classic `include_excited and calc_initial==yes`,
   manual `include_excited` only.
3. initial RuntimeError message text only.
4. run_IMAG `source_input='initial.inp'` vs `=output_initial`.
5. job prefix / initial id / descriptions: `classic_` vs `manual_`.
6. classic ox/red step deps add `esd_S0` fallback when no initial job;
   manual does not.
7. step multiplicity: classic parity
   (`1 if (total_electrons-charge)%2==0 else 2`), manual
   `_parse_int(config.get(f"multiplicity_{kind}{step}"), fallback=1)`;
   classic passes outer `broken_sym`, manual
   `_extract_manual_broken_sym(config.get(f"BrokenSym_{kind}{step}",""))`.
8. classic-only `elif` comment; nested `_filtered_neutral_properties` and
   `_add_job` byte-identical in both (also in
   delfin/workflows/engine/occupier.py::build_occupier_jobs → census 143).
Plan: one `_populate_redox_jobs(manager, config, kwargs, mode)` with a small
mode policy (prefix, initial gate, esd_S0 fallback flag, per-step
multiplicity/broken_sym resolver); `_populate_classic_jobs`/
`_populate_manual_jobs` stay as thin named wrappers because
delfin/parallel_classic_manually.py:10-11 re-exports them and
execute_*_workflows call them (product callers unchanged).

### OCCUPIER rewrite fold (delfin/cli.py)
Rich copy: `_apply_occupier_overrides` (:648) — sub Preferred Index, insert
`(Manual Override Applied: ...)`, retag FSPE lines (`<-- OVERRIDE` /
`<-- was PREFERRED (pre-override)`), refresh via `read_occupier_file`,
record auto-state. Weak copy inside `main()` (:2271-2287): re-reads
OCCUPIER.txt after the OCCUPIER phase and only re-subs the Preferred Index
— no marker, no retag, so the post-OCCUPIER file silently loses the
override provenance the rich copy guarantees. Plan: extract
`_rewrite_occupier_preferred_index(occ_path, preferred_index) -> bool`
(the read/subn/marker/retag/write block), call it from both sites; the
weak site's `logger.info("... (post-OCCUPIER)")` message wording kept via a
reason argument. This makes the post-OCCUPIER file identical in shape to
what `_apply_occupier_overrides` guarantees — the divergence is a defect,
and `tests/test_a_forced_recalc_keeps_a_good_output.py` (drives real
`cli.main(["--recalc","--occupier-override","initial_OCCUPIER=2",...])`
with fake orca) is the consumer already on this path.

## STATUS AT BUDGET WIND-DOWN (honest)

- DONE: control run (above), scratch/EXISTING.md committed (e3978f908),
  fold analysis above.
- NOT DONE (no code written yet, no claims made): the two folds, the new
  red-on-main test file(s), census fixture regeneration, mutation proofs,
  final suites, PR.md decision table. NOTHING below was measured or built.
- RESUME POINT: implement the OCCUPIER fold in delfin/cli.py first
  (smallest, consumer test exists), then the population fold in
  delfin/workflows/engine/classic.py, then write
  tests/test_the_two_mechanisms_exist_once.py driving: (a) real
  `cli.main` recalc+override with fake orca + a stand-in OCCUPIER phase
  that rewrites OCCUPIER.txt, asserting the post-OCCUPIER file carries the
  override marker AND retagged FSPE lines (RED on main: weak copy writes
  bare index, no marker); (b) `delfin.workflows.engine.classic`
  populators via a fake `_WorkflowManager` collecting WorkflowJobs,
  asserting classic/manual parity vs config-multiplicity behaviour AND
  that census `units_of`+`clone_clusters` over the file reports no
  classic/manual clone pair (RED on main: pair present, 1213). Check the
  clone_clusters similarity threshold before fixing that assertion.
  Then `delfin-dev dup --write` to regenerate tests/fixtures/
  duplication_census.txt (rows 54 and 70 must drop; the freeze test itself
  refuses a stale row).
- Land-gate row (planned, not yet real): test file
  tests/test_the_two_mechanisms_exist_once.py; probe names to be set when
  the tests exist.
