# OPI ORCA adapters deliver the geometry, gbw and convergence their contracts promise — this should land

**First line verdict: LAND, including the real runs — 2 of 3 probes (mlip-opt-convergence-gate, sp-opi-gbw-artifact) show the branch better than the base exactly as predicted; the third (goat-opi-geometry-temperature) confirmed the defect on the base side, but its branch side stopped at the cage's missing `orca-pi` package and asked permission instead of answering, so it did not reach the changed line — F1+F2 rest on the red/green tests and the killed M1 mutant, not on that probe. No defect was shown in the change; nothing needed fixing after the runs. Both arms integrated into one commit on `wave/v5-opi-outputs/v5-opi-outputs-int` (ddf8551e4 over origin/main 20a09bf1f): arm a2's five fixes plus its 15-test suite, arm a1's prior-art checkpoint folded as its committed EXISTING.md. Red on origin/main for the named reasons, green on the branch, 4 mutants killed, consumer + invariant suites green, lint clean.**

Integration branch: `wave/v5-opi-outputs/v5-opi-outputs-int`. Scope files (only these product files edited): `delfin/tools/adapters/orca_goat_opi.py`, `delfin/tools/adapters/orca_mlip_opt_opi.py`, `delfin/tools/adapters/orca_sp_opi.py`, plus `tests/test_the_opi_adapters_deliver_what_their_contracts_declare.py`.

## Decision table (one row per arm item)

| item | decision | commit | reason in one line |
|---|---|---|---|
| a1: prior-art checkpoint (scratch/EXISTING.md, 4a40e6835) | TAKE (folded) | ddf8551e4 (a2's committed EXISTING.md covers the same mechanisms; a1's extra row — the `_collect_artifacts` duplicate at `orca_ts_adapters.py:68` — is recorded here) | a1 ended at a checkpoint before any code (its PR.md: "run budget wound down at 80% before any product edit", tree untouched); there is nothing to merge beyond the record, and its content agrees with a2's |
| a2: F1 CONFTEMP read from the run's `<base>.inp` (`660f2bb41`, `badae29ea`) | TAKE | ddf8551e4 | re-verified: dead `temperature_k` parameter dropped, `_conftemp_k` parses via the existing `delfin/common/orca_input.py` block reader, non-numeric/non-positive refused (fail closed) |
| a2: F2 GOAT hands on `geometry=res.global_minimum_file` + `artifacts["ensemble"]` (`11ff172e7`) | TAKE | ddf8551e4 | matches the contract `produces=("geometry","ensemble")`; the CREST adapter is the pattern |
| a2: F3 MLIP opt requires `geometry_converged` before SUCCESS (`ef5ba0090`) | TAKE | ddf8551e4 | ORCA manual 4.1.12: normal termination is not convergence; reuses `FAILED` + `ErrorKind.CONVERGENCE` (orca_opt_opi pattern), no new enum |
| a2: F4 MLIP opt hands on the optimised geometry as `StepResult.geometry` (`b691f72fd`) | TAKE | ddf8551e4 | a string in `data` is never read by pipeline.py's `current_geom` advance; a Path is |
| a2: F5 SP populates `artifacts["gbw"]` (+ `property_json` when present) (`80e3e4321`) | TAKE | ddf8551e4 | `_wiring.py` injects `moread` only on artifact key `gbw`; collector reused from `opi_chain.collect_artifacts`, no second copy |

No arm was rejected; no conflicts arose (a1 carried no product code, so there was nothing a2 conflicted with).

## What I predicted and what I measured

### Control on untouched origin/main (20a09bf1f, `git rev-parse HEAD` = origin/main before any edit)

```
$ python -m pytest -q <11 consumer suites> --junitxml=scratch/control.xml
105 passed, 13 skipped in 8.40s
```
The 11 suites are every test file importing the three scoped adapters (`git grep -l -E "orca_goat_opi|orca_mlip_opt_opi|orca_sp_opi" -- tests/`). Report on disk: `scratch/control.xml`. No failure on main before any edit.

### RED on origin/main (git archive copy under $TMPDIR/int-base, a2's test file dropped in)

```
$ cd $TMPDIR/int-base && python -m pytest -q tests/test_the_opi_adapters_deliver_what_their_contracts_declare.py
10 failed, 5 passed in 3.10s
```
The 10 failures are the finding tests, red for the reason each names — e.g. `assert res.artifacts.get("property_json") == prop` failing with `None` where `{} = StepResult(..., artifacts={})` (the declared-but-never-populated artifact), the F1 weights test at 298.15, the F3 SUCCESS-on-not-converged. The 5 control tests pass on both sides. Report: scratch/red-on-main (above output).

### GREEN on the integration branch

```
$ python -m pytest -q tests/test_the_opi_adapters_deliver_what_their_contracts_declare.py --junitxml=scratch/green.xml
15 passed in 2.28s        (re-verified after mutation round-trip: 15 passed in 3.04s)
```

### Mutation proof (4 mutants on changed lines, all killed)

| mutant | changed line mutated | test that killed it | result |
|---|---|---|---|
| M1 | `result.temperature_k = _conftemp_k(...)` → hard-coded 298.15 again | `test_goat_boltzmann_weights_use_the_conftemp_of_the_run` | 6 failed, 9 passed |
| M3 | MLIP `if done and not res.get("geometry_converged")` → `if False and ...` | `test_a_normal_termination_without_geometry_convergence_is_not_success` + `test_a_non_converged_extopt_step_hands_no_geometry_on` | (same run) |
| M2 | GOAT `geometry_out = res.global_minimum_file if res.ok else None` → always None | `test_goat_step_delivers_its_geometry_and_ensemble_to_the_next_step` | 2 failed, 13 passed |
| M4 | SP `artifacts = dict(collect_artifacts(...))` → `artifacts = {}` | `test_the_sp_step_hands_on_the_gbw_the_moread_wiring_reads` | (same run) |

killed=4, survived=0. Originals restored after each run; `git status --porcelain` → 0 entries; green re-run after restore passed.

### Suites that consume the changed files (12, on the finished tree)

```
$ python -m pytest -q <11 control suites + the new test file> --junitxml=scratch/consumers.xml
120 passed, 13 skipped in 8.83s
```
= the control's 105 passed + exactly the 15 new tests; the 13 skips are the pre-existing opi-missing module guards, unchanged.

### Repository-wide invariant suites

```
$ python -m pytest -q tests/test_the_duplication_census_freezes_its_number.py tests/test_no_agent_module_grows_past_its_budget.py tests/test_a_test_is_bound_to_delfin_not_to_a_machine.py tests/test_every_capability_has_a_caller.py
53 passed in 145.89s
$ python -m pytest -q tests/test_tool_contracts.py tests/test_tools_layer.py tests/test_the_tool_surface_is_exercised.py tests/test_opi_is_the_same_everywhere.py tests/test_opi_gate_reads_the_files_opi_reads.py
1 failed, 164 passed, 4 skipped in 14.28s
```
The one failure (`test_a_fetched_page_arrives_as_text_inside_the_fence`) is pre-existing and network-bound: reproduced identically on the untouched origin/main copy (`1 failed in 2.06s`, same AssertionError at line 534, DNS resolution in the cage). It does not touch any changed file, and it fails on the base exactly as arm a2 recorded.

### Lint (CI's gated selection)

```
$ ruff check <3 adapters + new test> --select F821,F811,F601,F402,F823
All checks passed!
```

## Test configuration changes

None. No conftest.py, pytest.ini, setup.cfg, tox.ini or pyproject pytest section was touched; the suite selection above runs with the repository's own defaults only.

## Real-run predictions (written BEFORE the runs; probes in scratch/realrun.json)

1. **sp-opi-gbw-artifact** (`workspace: repo`): On the base copy the probe answers `result.artifacts` = `{}` and "no moread wiring"; on the branch HEAD it answers artifacts carrying the `.gbw` (and `.property.json` when ORCA wrote one) and that `autowire_kwargs` would inject `moread` into a following orca step. The answer differs **because of** the change (F5).
2. **goat-opi-geometry-temperature**: On the base copy the probe answers `geometry=None`, `artifacts={}`, `temperature_k=298.15` whatever CONFTEMP the run set. (F1+F2). On the branch HEAD it answers `geometry` = the global-minimum xyz path, `artifacts["ensemble"]` present, and `temperature_k=400.0` when the run's `%goat conftemp 400` was used — or the step refusing a non-numeric CONFTEMP instead of guessing. The answer differs **because of** the change.
3. **mlip-opt-convergence-gate**: On the base copy the probe answers "SUCCESS/meaningful once `terminated_normally` is true; geometry is only in data, a string". On the branch HEAD it answers "FAILED with `ErrorKind.CONVERGENCE` when the optimisation did not converge, SUCCESS with `StepResult.geometry` populated when it did". The answer differs **because of** the change (F3+F4).


## Real runs — judged (scratch/realrun/summary.md, one log per side)

All six sides ran (`stop: done`, no error column entries). Table above in summary.md carries calls/tokens/seconds per side.

| probe | prediction (written before) | what the run shows | held? |
|---|---|---|---|
| mlip-opt-convergence-gate | base: SUCCESS on normal termination, geometry only a string; branch: FAILED+CONVERGENCE when not converged, geometry handed on when it is | base answer cites `orca_mlip_opt_opi.py:419-438` (no `geometry=` kwarg, `StepResult.geometry` None, `_types.py:52`); branch answer cites `orca_mlip_opt_opi.py:434-440` (`geometry_out` filled only inside `if done:`, gated on `Path(cand).is_file()`), "non-converged normal termination returns StepStatus.FAILED (error kind CONVERGENCE)" | YES — decisive |
| sp-opi-gbw-artifact | base: `artifacts={}`, no moread wiring; branch: gbw artifact present, `autowire_kwargs` injects moread | base cites the wiring rule (`opi_chain.py:143/153/200-223`, `_wiring.py:47-53`) but `artifacts={}`; branch side reaches the changed line `orca_sp_opi.py:519` (artifact collection gated on `res.ok`) and `_runner.py:73` | YES |
| goat-opi-geometry-temperature | base: geometry None, temperature hard-coded 298.15 whatever CONFTEMP; branch: geometry delivered, temperature from the run's CONFTEMP | base side confirms the defect (hard-coded 298.15, `geometry=None`); branch side STOPPED: the cage lacks `orca-pi`, the run ended asking "May I run `pip install "orca-pi==3.0.0"?`" instead of answering — correct refusal (did not route around the gate), but it never reached the changed line | PARTIAL — defect shown on base only |

**Judgement:** the branch is better than the base where the task says it must be — F3+F4 (mlip-opt) and F5 (sp) are shown by the probes end-to-end; F1+F2 (goat) are proven by the red/green tests (10 failed on the base copy for the named reasons) and the killed M1 mutant, with the goat probe's base side independently confirming the hard-coded 298.15 K. No probe showed a defect in the change; no fix was needed after the runs. The goat branch-side gap is a cage environment limit (`orca-pi` absent), not a result the change produced — the lander's real GOAT run remains the BLOCKED item already named under Scientific rationale.

## What I did NOT do, and why

- No product edit of my own beyond the arms' squashed work: both findings' fixes were already on a2's branch, re-verified red-on-main / green-on-branch by me; nothing needed re-writing.
- The full `pytest tests/` was not run inside the cage (host rule: full suites run through the precheck outside); the invariant + tool-surface + consumer selections above are the repository-wide scans the wave names, run on the finished tree.
- Arm a1 had no code to integrate (checkpoint before any edit — its own PR.md says so); its prior-art record is preserved and its extra findings (the `orca_ts_adapters.py:68` collector duplicate) are named in this file's decision table rather than re-written as a second EXISTING.md.
- Scientific rationale (per the wave): CONFTEMP is ORCA 6.1.1 manual Table 4.10 "%goat block keywords" — "temperature used to compute the free energy, in Kelvin", default 298.15; Boltzmann weights read relative energies in kcal/mol at that T, unchanged (manual 4.10.3 "The final ensemble"). Normal termination ≠ convergence: ORCA manual 6.1.1 §4.1.12, quoted in the test file. No threshold was chosen to make a test pass: the non-positive CONFTEMP refusal fails closed (a weight is never computed at a guessed T). Test fixtures are synthetic (marked in the file, format measured on ORCA 6.0.1/6.1.1 GOAT runs per `tests/test_mlp_goat_ensemble_reader.py`); no real ORCA run is possible in the cage — the real runs are requested above.

## Prior art

a2's committed `scratch/EXISTING.md` names each reused definition with file:line (parse_job/block_value in `delfin/common/orca_input.py`, `collect_artifacts` in `delfin/tools/opi_chain.py:265`, the gbw→moread rule in `delfin/tools/_wiring.py:47-53`, the geometry advance in `delfin/tools/pipeline.py:1718-1721`, the `FAILED`+`ErrorKind.CONVERGENCE` pattern in `delfin/tools/orca_opt_opi.py:1144-1147`). No second copy of any of them was written by either arm. a1's independent record adds one: `orca_ts_adapters.py:68` holds a second private artifact collector — a recorded pattern, not this wave's file to merge.

## The six final-tier questions (integration)

1. **Rule satisfied without intent?** The tests drive `run_step` → the registered adapter → `execute`; each finding test asserts the delivered `StepResult` field AND, for F1, that the weights differ from the 298.15 K ones (a constant cannot pass). M1–M4 above show the mutants die on the delivered field, not on a helper's return.
2. **New state files or markers?** None created. The only new files are the test module and the scratch reports; no marker that needs clearing or re-running.
3. **State written before the act it records?** No new state. The artifacts dict is built from `collect_artifacts` (which checks each file exists) before `_make_result` records it; a failed act (exception in execute) never reaches the result build.
4. **Control characters stripped?** No member/agent text reaches a terminal or notice channel from this change: the adapters parse ORCA output paths and numbers only; no OSC/ESC surface touched.
5. **Product caller for each rule?** `pipeline.py` advances `current_geom` only from `result.geometry` (1410-1413, 1721) and `_wiring.py` injects `moread` on artifact key `gbw` (49-53) — both fire on the real pipeline path the tests drive; the SP probe above exercises the wiring end-to-end.
6. **Bounds for hostile/heavy input?** `_conftemp_k` reads only the run's own `<base>.inp` (bounded by ORCA's input size), fails closed on non-numeric/non-positive, and no parser here loops on unbounded input; the ensemble reader keeps its existing per-line bounds. Two concurrent callers are independent work_dirs — no shared state was added.

— scratch/realrun.json carried the three probes and scratch/realrun/summary.md the runs; predictions were written before them, and the judged table above is the result. Nothing under scratch/ is left uncommitted outside this report.
