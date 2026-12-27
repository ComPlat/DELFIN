# OPI ORCA adapters deliver the geometry, gbw and convergence their contracts promise

**Branch:** `wave/v5-opi-outputs/v5-opi-outputs-a2` over `origin/main` 20a09bf1f.
**Scope files (only these product files edited):** `delfin/tools/adapters/orca_goat_opi.py`, `delfin/tools/adapters/orca_mlip_opt_opi.py`, `delfin/tools/adapters/orca_sp_opi.py` plus the new test file `tests/test_the_opi_adapters_deliver_what_their_contracts_declare.py`.

## Decision table

| finding | decision | commit | reason in one line |
|---|---|---|---|
| F1 GOAT temperature hard-coded 298.15 (`orca_goat_opi.py:404-408`) — CONFTEMP never read, `read_goat_ensemble` carried a dead `temperature_k` parameter | FIXED (code keeps the promise) | `660f2bb41` | temperature read from the run's own `<base>.inp` with `delfin.common.orca_input.block_value(parse_job(text), "goat", "conftemp")`; dead parameter dropped; non-numeric CONFTEMP refused (`badae29ea`) |
| F2 GOAT declares `produces_geometry=True` / `produces=("geometry","ensemble")` but set neither `geometry` nor `artifacts` (`:571-580`) | FIXED | `11ff172e7` | `geometry=res.global_minimum_file`, `artifacts["ensemble"]=res.ensemble_file` on success only; CREST is the pattern |
| F3 MLIP opt `done = ok and terminated_normally` reports a non-converged optimisation SUCCESS/meaningful (`orca_mlip_opt_opi.py:410`) | FIXED | `ef5ba0090` | also requires `res["geometry_converged"]`; FAILED with `ErrorKind.CONVERGENCE` and a named reason |
| F4 MLIP opt declares `produces_geometry=True` but only wrote `data["geometry"]` (a str) (`orca_mlip_opt_opi.py:418`) | FIXED | `b691f72fd` | `geometry=Path(res["geometry"])` when converged and the file is there; `artifacts["qc_output"]` |
| F5 SP declares `produces=("gbw","qc_output","property_json")` but passed no artifacts (`orca_sp_opi.py:513-526`) | FIXED | `80e3e4321` | on success `opi_chain.collect_artifacts(work_dir, base_name)` + `property_json` when present; pipeline wiring `autowire_kwargs` then injects `moread`; the non-positive CONFTEMP guard and the property_json/success-only gates are covered by `092882dc8` |

Sibling sites of the same pattern inside this wave's files, fixed too and listed:
- `orca_sp_opi.py` `property_json` (same `produces` tuple, never populated repo-wide — declared but no file anywhere in `delfin/` fills it) — filled for SP when `<base>.property.json` exists.
- `orca_mlip_opt_opi.py` `qc_output` artifact (declared in `produces`) — passed as `out_path` on success.
- No sibling site in `orca_goat_opi.py` beyond F1/F2.

## Prediction vs measurement

| check | predicted | measured |
|---|---|---|
| new test file, branch | all green | `15 passed in 2.05s` |
| new test file, `git archive origin/main` copy | the 10 finding tests red, the 5 controls+guard green | `10 failed, 5 passed in 2.18s` |
| mutants on changed lines | 12/12 killed | `killed=12 survived=0` |
| suites consuming the changed adapters | green | `139 passed, 21 skipped in 8.27s` |
| invariants (census/size/machine-binding/capability caller) | green | `53 passed in 130.11s` |
| CI ruff selection | clean | `All checks passed!` |

## Evidence (commands and key output)

### Red on origin/main
Base copy extracted with `git archive origin/main` into `scratch/base` (ignored), the new test copied in, run with cwd there:
```
$ python -m pytest tests/test_the_opi_adapters_deliver_what_their_contracts_declare.py -q -p no:cacheprovider
FAILED tests/...::test_goat_boltzmann_weights_use_the_conftemp_of_the_run
FAILED tests/...::test_a_non_numeric_conftemp_is_refused_not_guessed
FAILED tests/...::test_goat_step_delivers_its_geometry_and_ensemble_to_the_next_step
FAILED tests/...::test_a_normal_termination_without_geometry_convergence_is_not_success
FAILED tests/...::test_the_optimised_extopt_geometry_is_the_steps_geometry
FAILED tests/...::test_a_non_converged_extopt_step_hands_no_geometry_on
FAILED tests/...::test_a_non_positive_conftemp_is_refused_not_weighted[0.0]
FAILED tests/...::test_a_non_positive_conftemp_is_refused_not_weighted[-75.0]
FAILED tests/...::test_the_sp_step_hands_on_the_gbw_the_moread_wiring_reads
FAILED tests/...::test_the_sp_step_hands_on_the_property_json_only_when_orca_wrote_one
10 failed, 5 passed in 2.18s
```
Controls pass on both base and branch: `test_goat_without_conftemp_uses_the_manual_default_298_15`, `test_a_failed_goat_step_delivers_no_geometry_and_no_ensemble`, `test_a_converged_extopt_run_is_a_success`, `test_a_failed_sp_step_hands_on_no_gbw` (the 4 passed).
The pre-fix red of each finding was also observed on the branch before its fix:
- F1: `assert res.data["temperature_k"] == pytest.approx(400.0)` -> `Obtained: 298.15`
- F2: `assert res.geometry is not None` -> `assert None is not None`
- F3: `assert res.status is StepStatus.FAILED` -> `assert <StepStatus.SUCCESS> is <StepStatus.FAILED>`
- F4: `assert isinstance(res.geometry, Path)` -> `assert False ... isinstance(None, Path)`
- F5: `assert gbw == tmp_path / "w.gbw"` -> `assert None == (...)/'w.gbw'`

### Green on branch
```
$ python -m pytest tests/test_the_opi_adapters_deliver_what_their_contracts_declare.py -q -p no:cacheprovider
15 passed in 2.05s
```

### Mutation proof (`scratch/mutate.py`, restores each file in a finally)
```
$ python scratch/mutate.py
KILLED   M1 goat conftemp ignored (298.15 hard-coded): 4 failed, 11 passed in 2.20s
KILLED   M2 goat geometry not handed on: 1 failed, 14 passed in 2.19s
KILLED   M3 goat ensemble artifact dropped: 1 failed, 14 passed in 2.16s
KILLED   M4 mlip unconverged passes as success: 2 failed, 13 passed in 2.06s
KILLED   M5 mlip geometry not handed on: 1 failed, 14 passed in 2.04s
KILLED   M6 sp gbw artifact dropped: 1 failed, 14 passed in 2.12s
KILLED   M7 goat conftemp <= 0 swapped to < 0: 1 failed, 14 passed in 2.06s
KILLED   M8 goat conftemp non-positive raise dropped: 2 failed, 13 passed in 2.21s
KILLED   M9 sp property_json condition negated: 1 failed, 14 passed in 2.17s
KILLED   M10 sp property_json condition dropped: 1 failed, 14 passed in 2.31s
KILLED   M11 mlip done gate dropped: 2 failed, 13 passed in 2.13s
KILLED   M12 goat geometry only on success: 1 failed, 14 passed in 2.14s
killed=12 survived=0
```
The first proof round of the land check reported 3 survivors: the `kelvin <= 0`
guard at `orca_goat_opi.py:380-381` (`swap_operator`, `drop_raise`) and the
`prop.is_file()` condition at `orca_sp_opi.py:525` (`negate_condition`). Tests
added in `092882dc8` kill them: `test_a_non_positive_conftemp_is_refused_not_weighted`
(0 and -75 K refused) and
`test_the_sp_step_hands_on_the_property_json_only_when_orca_wrote_one` (the
artifact is present only when the file exists). That commit also adds
`test_a_goat_step_whose_launcher_reported_failure_hands_no_geometry_on`
(mutant M12, the success-only gate on the GOAT geometry hand-on).

### Suites consuming the changed files
```
$ python -m pytest tests/test_a4_adversarial_e2e.py tests/test_a4_e2e_energy.py tests/test_a4_e2e_status.py tests/test_mlp_goat_ensemble_reader.py tests/test_opi_mlip_opt.py tests/test_opi_orca_selfheal.py tests/test_orca_mlips_is_installed_like_every_tool.py tests/test_the_opi_adapters_deliver_what_their_contracts_declare.py tests/test_opi_orca_goat.py tests/test_opi_orca_sp_dft.py tests/test_opi_orca_chain.py tests/test_opi_orca_opt.py tests/test_opi_orca_mlips_goat.py tests/test_opi_mlp_extopt_builder.py -q
135 passed, 21 skipped in 8.46s
```
The 21 skips are the pre-existing module-level `pytest.importorskip("opi")` / private-fixture guards of those files (OPI is not installed in this interpreter: `python -c "import opi"` -> `ModuleNotFoundError`). The new test file runs without OPI (stand-in `opi.output.core.Output`); it is not skipped.

### Repository invariants
```
$ python -m pytest tests/test_the_duplication_census_freezes_its_number.py tests/test_no_agent_module_grows_past_its_budget.py tests/test_a_test_is_bound_to_delfin_not_to_a_machine.py tests/test_every_capability_has_a_caller.py -q
53 passed in 130.11s
$ python -m pytest tests/test_tool_contracts.py tests/test_tools_layer.py tests/test_or1_registry_discovery.py tests/test_the_tool_surface_is_exercised.py tests/test_tool_schema_budget.py -q
1 failed, 240 passed, 3 skipped in 10.73s
```
The one failure is pre-existing and network-bound: `test_the_tool_surface_is_exercised.py::test_a_fetched_page_arrives_as_text_inside_the_fence` fails identically on the origin/main copy (same command with cwd `scratch/base` -> `1 failed`), with `DNS lookup failed: [Errno -3] Temporary failure in name resolution`. Not touched by this change.

### Lint
```
$ ruff check delfin/tools/adapters/orca_goat_opi.py delfin/tools/adapters/orca_mlip_opt_opi.py delfin/tools/adapters/orca_sp_opi.py tests/test_the_opi_adapters_deliver_what_their_contracts_declare.py --select F821,F811,F601,F402,F823 --output-format concise
All checks passed!
```

## Test fixtures: provenance (SYNTHETIC, not real ORCA runs)

There are no trimmed real ORCA outputs in the repository for these three paths:
`ls tests/fixtures/orca611` shows only `butane_dlpno_ccsdt_pvtz`, `cas1_*`,
`ru_nh3_6_cpcm`, `synth_h2o`; the GOAT/opt fixtures the existing tests use
live in the private store (`tests/fixtures/orca611/butane_goat_gfn2` etc., via
`lc1_fixture_dir` -> SKIP without `DELFIN_PRIVATE_FIXTURES`). So every
output text the new tests write is **SYNTHETIC**, labelled in the file body,
and carries the license-guard marker line where it is written to disk. The
formats they imitate were measured on real runs and are documented in the
tree: `tests/test_mlp_goat_ensemble_reader.py` docstring (GOAT comment line
`<E> converged=true` measured on ORCA 6.0.1/6.1.1), `orca_mlip_opt_opi.py`
`read_mlip_opt` (the two phrases the manual names), `orca_sp_opi.py`
`read_orca_output`. The stand-in `opi.output.core.Output` is the pattern
`tests/test_opi_is_a_witness_when_it_is_there.py` uses.

**BLOCKED (real ORCA run):** a real GOAT run with `%goat conftemp 400` and a
real ExtOpt non-converged run were not run in the cage (no ORCA binary here);
the lander should run them if it wants the fixture text confirmed.

## Scientific rationale

- **CONFTEMP.** ORCA Manual 6.1.1, section 4.10.11, Table 4.10 (%goat block
  keywords): `CONFTEMP 298.15  temperature used to compute the free energy, in
  Kelvin.` Default 298.15 K. Only the default and the keyword's meaning are
  quoted from the manual; the value read is whatever the run's own `.inp`
  carries (thence the value the run used, because ORCA reads it from there).
  Limits: the option is listed under the GOAT-ENTROPY group; a run that sets
  it without GOAT-ENTROPY still has it in its `.inp` and it is still the
  temperature ORCA would use for the free energy. No threshold is chosen; the
  default 298.15 comes from the manual and `_boltzmann_weights` uses
  `R_GAS_KCAL_MOL_K = 0.0019872041` kcal/(mol K) which was already there.
- **Boltzmann weights** at T: `w_i = exp(-ΔE_i / RT) / Σ_j exp(-ΔE_j / RT)`
  with ΔE in kcal/mol, already the module's documented formula (matching
  ORCA's "% total" column, manual 4.10.3 "The final ensemble"). Non-numeric
  or non-positive CONFTEMP -> `ValueError` (fail closed, a weight is never
  computed at a guessed T). Limits: the formula is valid for energies that
  are relative enthalpies of conformers on one PES; it is unchanged.
- **"A normal termination is not convergence."** ORCA Manual 6.1.1,
  section 4.1.12 ("Some General Notes on Geometry Optimization"): "Even if
  the optimization does not converge, the ORCA output may still end with
  ****ORCA TERMINATED NORMALLY****. Therefore do not rely on the presence of
  this line as an indicator of whether the geometry optimization is
  converged! Rather ... rely on the fact that ... a successfully converged
  job will generate ... *** THE OPTIMIZATION HAS CONVERGED ***". The
  existing `read_mlip_opt` already looks for `THE OPTIMIZATION HAS CONVERGED`
  (line 264); F3 only requires that flag before success. Status reused:
  `StepStatus.FAILED` + `ErrorKind.CONVERGENCE` (already used by
  `delfin/tools/orca_opt_opi.py:1144-1147`), no new enum value. Limits:
  this gates the ExtOpt optimisation; a `run_type` other than opt/opt_freq
  is refused by `validate_mlip_opt` already.
- **GOAT global minimum as the step geometry.** ORCA Manual 6.1.1, section
  4.10.3 ("The final ensemble"): the ensemble is written to
  `BaseName.finalensemble.xyz`; the lowest-energy conformer (the global
  minimum) is the one the table calls `Lowest energy conformer`. The reader
  already reports `<base>.globalminimum.xyz` as `global_minimum_file`; the
  adapter now hands it on as `StepResult.geometry`. No new number or
  threshold.
- **No unit or sign convention changed** anywhere: all energies stay in Eh
  (absolute from the ensemble comment line), relative energies in kcal/mol,
  temperature in Kelvin, geometry paths are `Path`.

## What I did NOT do, and why

- Did not add a new step status or a new ErrorKind (reused `FAILED` +
  `ErrorKind.CONVERGENCE`).
- Did not touch `delfin/tools/opi_chain.py`, `delfin/tools/_wiring.py`,
  `delfin/tools/pipeline.py` (outside scope; only imported/extended
  behaviour used). `collect_artifacts` from `opi_chain` is imported, not
  rewritten.
- Did not add a `property_json` artifact to the GOAT or MLIP adapters (their
  `produces` tuples do not declare it).
- Did not commit `scratch/base` (it lives under ignored `scratch/`).

## Prior art

See `scratch/EXISTING.md` (committed with the bundle's first commit
`a128949ec`). Each reused definition is named there with `file:line`; no
second copy of the `%goat` block parser, the artifact collector or the
gbw→moread wiring was written.

## The six final-tier questions

1. **Can a rule or proof be satisfied without its intent?** The tests drive
   `run_step(...)` -> the registered adapter -> `execute`; they do not call
   helpers directly. The F1 test compares the reported weights against
   `_boltzmann_weights` at 400 K AND asserts they differ from 298.15 K weights
   (so a constant cannot pass). F5 feeds the real `autowire_kwargs` with the
   adapter's `artifacts["gbw"]` and asserts `moread` appears — a set-membership
   alone would not. No same-named local shadows an import.
2. **New state files / markers?** None. Only the existing `.inp` is read and
   existing StepResult fields are populated.
3. **State written before the act it records?** Not applicable; no new state.
   The temperature is read from the `.inp` the run wrote (before the run
   launched).
4. **Control characters stripped from text reaching a terminal?** This change
   adds no terminal/notice text; the error messages it adds carry file name,
   the offending CONFTEMP token read from an `.inp` and fixed English words —
   the same pattern `read_mlip_opt` already uses. The CONFTEMP token reaching
   `StepResult.error` is read from a file the run wrote in its own work_dir;
   no ESC/CR translation is introduced (the value is inserted with `{value!r}`
   — repr escapes control characters).
5. **Product caller that makes each rule fire?** `delfin.tools.run_step` ->
   registry adapter `execute` (the CLI/agent path to a step) for all five;
   `delfin/tools/pipeline.py:1718-1721` reads `result.geometry` and
   `_result_artifacts` / `_wiring.autowire_kwargs` reads `artifacts['gbw']`
   on the next ORCA step (tested through `autowire_kwargs` in F5).
6. **Bounds on CPU/memory/time for parsers?** `_conftemp_k` reads one file
   from the run directory (`<base>.inp`) — a few kB — with `parse_job`, the
   same reader `orca_recovery.py` uses on ORCA inputs; no unbounded loop.
   `collect_artifacts` stats three fixed `FileNotFound` checks on one folder.
   Two concurrent callers touch distinct work_dir directories (the adapter's
   contract); no shared mutable state was added.

## Change to test configuration

None: no `conftest.py`, `pytest.ini`, `setup.cfg`, `tox.ini` or
`pyproject.toml` was edited. Only a new test file was added.

## Probes for the integrator (real runs)

The lander's real-run stage ("A real run for a prompt") can reach the change
with a prompt that calls one of these step adapters; the record should show a
tool call on a file this branch changed. Named probes:

- name `run-orca-sp-opi-step`, workspace `repo`, prompt: "Use the registered
  DELFIN step `orca_sp_opi` (or `delfin.tools.run_step('orca_sp_opi', ...)`)
  on this H2O geometry with B3LYP/def2-SVP and show the returned StepResult
  artifacts and call `run_step` output"; expected difference: branch
  result has `artifacts['gbw']` (a Path inside the work dir) and prints it;
  base prints `{}`.
- name `read-orca-goat-opi-step`, workspace `repo`, prompt: "Run the
  `orca_goat_opi` step from `delfin.tools.run_step`, then report
  `result.geometry`, `result.artifacts` and `result.data['temperature_k']`";
  expected difference: branch has `geometry` = `<base>.globalminimum.xyz`
  and `artifacts['ensemble']`; base has `None` / `{}`.

Scratch probes used here (small, ignored): `scratch/probe1.py` (the
`%goat` `block_value` read: `'400.0'`, case-blind), `scratch/probe2.py`
(non-numeric CONFTEMP -> `StepStatus.FAILED | goat.inp: %goat conftemp 'hot'
is not a number of Kelvin`), `scratch/mutate.py`.

## Files outside my scope noticed (proposals)

Written to `scratch/proposals.json`.
