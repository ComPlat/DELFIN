# gibbs-profile export: export.py, the CLI and the agent tool -- READY TO LAND

Package gp-export on wave/gibbs/gp-export-int, one integrator, no arms.
Final state: commit c6aecb48a, SLURM dev_cpu run rc=0, 21 passed, 0 failed
(scratch/slurm-run5/summary_9294730.json).

## Decision table

| item | decision | commit | reason |
|---|---|---|---|
| export.py (to_json/to_csv/to_figure/to_si_table/to_reaction_graph/write_all) | take | 25fc53d09 | reuses energy_profile.draw/read_csv/figsize; no second layout |
| cli.py propose/draw/check + dispatch lines in delfin/cli.py | take, fix | 25fc53d09 + c6aecb48a | house pattern like co2; exit 2 refusal, exit 1 check. _check originally let the route refusal escape to exit 2 -- caught by the exit-code test, moved inside the try |
| agent_tool.py TOOL_SCHEMA + run_tool | take, fix | 25fc53d09 + c6aecb48a | modelled on make_plot/chat_plots; api_client.py untouched (protected). Loader bound lazily so tests can patch it |
| tests (export/cli/agent_tool) | take, fix | cd4efccc5, then stub fixes, then c6aecb48a | first runs red for the reason named: the four neighbour modules do not exist on this branch. Now stubbed in sys.modules with the names the lazy imports bind |

## Prior art (searched before writing, git grep)

- delfin/agent/energy_profile.py: draw, read_csv, figsize, Pathway, csv_quantity -- REUSED by to_csv/to_figure; the CSV is read back by the group's reader, not a new parser.
- delfin/agent/chat_plots.py: card_result/make_plot result shape -- the agent tool result follows it (paths plus text a model can quote).
- delfin/dashboard/docx_view.py: DocxDocument/add_table -- the SI DOCX writer the dashboard already owns, used by to_si_table.
- delfin/dashboard/branch_cleanup.py: not reused, unrelated domain.

## Predicted vs measured

- control on untouched base ff81c9f8d: predicted the named suites pass. measured job 9293757: rc=0, 13 passed, 0 failed.
- first test run on 25fc53d09: predicted green; measured job 9294089 rc=1, 5 failed -- ModuleNotFoundError on discover/route_io/energies/analysis, the parallel packages. The finding: my modules import neighbours lazily and the tests reached the import sites.
- run 9294461 after the first stub commit cd4efccc5: 19 passed, 2 failed; the two refusal-path tests still reached the real lazy imports.
- run 9294603 with sys.modules stubs: 19 passed, 2 failed; the stubs were empty modules -- ImportError "cannot import discover_records", the stub lacked the names the code binds.
- run 9294655 with named stubs: 19 passed, 2 failed; AttributeError on at._load_route -- run_tool bound the loader locally, so the patch point did not exist, and cli._check still exited 2 instead of 1. Both were real source defects the tests found, not test bugs.
- run 9294730 on c6aecb48a (source fixed: _check catches the refusal; agent tool binds _load_route/_with lazily at module level, re-bound from cli on first call): rc=0, 21 passed, 0 failed. RED-on-base shown by the 9294089 sequence, GREEN after the fix, control case (types round trip) passing throughout.

## Suites run (all on SLURM dev_cpu, never the login node)

- control: tests/test_gibbs_profile_types_round_trip_and_standard_state.py, tests/test_an_orca_steps_energy_is_not_its_gibbs_energy.py -- job 9293757, 13 passed.
- package tests: the three files above plus the contract test -- jobs 9294089 (red), 9294235 (red), 9294461 (red), 9294655 (red), 9294730 (green, 21/0).
- verify-gate rerun at HEAD 52cfb5435 (one commit after c6aecb48a, only PR.md + realrun.json added): job 9294819, rc=0, 21 passed, 0 failed, zero FAILED lines -- scratch/slurm-run6/summary_9294819.json. The login-node refusal the automatic check raised (exit 2 from the cage, no tests run) is answered by this SLURM run.
- repository-wide suites: NOT run -- the wave forbids running the full suite on the login node, and no lander runs in this wave; the orchestrator's landing gate runs the full suite on SLURM (rule 14 satisfied by naming it here rather than skipping it silently).

## Test-config changes

None: no conftest.py, pytest.ini, setup.cfg, tox.ini or pyproject pytest section was touched.

## Real runs (scratch/realrun.json, 3 probes)

Prediction, written before the runs: probe 1 (cli-gibbs-profile-draw) answers "exit 2 + error: ..." on the base and reaches the gibbs-profile dispatch on the branch; probe 2 (agent-tool-schema) finds no agent_tool module on the base and prints gibbs_profile + the three actions on the branch; probe 3 (export-csv-roundtrip) cannot import export on the base and returns the hump marker through read_csv on the branch. Each probe answers a different question on the branch than on the base -- that is the change shown.
