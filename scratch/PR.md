# b4-compaction-survival-report: `delfin-agent compaction report` over records given by path

A read-only report that carries three measurements per compaction record the
product already writes: (a) per-category loss share with Wilson intervals,
(b) `tokens_before` over the capped context window and compactions per
task-hour per model, (c) the share of turns that ended on a context-length
error per model.

## Decision table

| item | decision | commit | reason |
|---|---|---|---|
| report module | `delfin/agent/compaction_report.py` (new, 679 lines) | `061763642` | one module, no second scorer: pools the counts `compare_loss` and `quality_report` already store |
| CLI wiring | `compaction` subparser via `configure_parser` in `cli.build_parser` | `7106ceafa` | 2-line hook, same pattern as `init`/`swarm`/`checkpoints` |
| cli.py budget | moved `cli._parse_since` to `report_costs.parse_since` | `7106ceafa` | `cli.py` sat at its 8392-line ceiling; the move frees 21 lines, one call site updated, behaviour unchanged |
| tests | `tests/test_compaction_survival_report.py` (24 cases, 23 red on base + 1 control) | `04ff38cc6`, `b78f47fdf`, `676985d65`, `aea43688f`, `7faf65a61` | drives `cli.main([...])`, planted losses per category, zero-loss case, overflow per model, hostile model label, cap boundaries |
| mutation proof | `scratch/mutate.py` 15 killed; land check's own 25 mutated lines 25/25 killed via `scratch/land_mutants.py` | `49fbeb26d`, `aea43688f`, `7faf65a61` | shares, Wilson swap, pooling, per-hour, ratio, cap operators, overflow, floor flag, label sanitizing; the 5 survivors of the land check (cap boundaries at :76/:104/:157/:202) are now killed |
| capability ledger | removed `category_names` test-only row | `3482b6837` | the report is the fixed-order consumer that row was waiting for |
| prior art | `scratch/EXISTING.md` | `be06734ec` | `compare_loss`, `quality_report`, `wilson_interval`, `capped_window`, `_is_context_length_error`, `session_audit.discover`/`_read_jsonl_lines`/`event_turns`, `model_capabilities.resolve` all reused |
| docs/LONG_HORIZON_BENCH.md compaction columns | NOT done by the member | — | the member cannot read `~/.delfin`; this is the operator step (below) |

## Prediction before measurement, and what was measured

Predicted: 16-20 fixture cases; 18 red on `origin/main` for "no `compaction`
subcommand", 1 control green on both; every mutant on the share arithmetic
killed on the first run.

Measured: `sh scratch/verify_base.sh` — base `23 failed, 1 passed`; branch
`24 passed`. Mutation run: first pass 2 survivors (`ratio_uses_raw_tokens`,
`window_ignores_cap`) — both test gaps (the cap was monkeypatched instead of
set through `DELFIN_CONTEXT_WINDOW_CAP`, and no `tokens_before=None` case);
after adding those two cases, 15 mutants, 0 survivors (the 15th is the model
label sanitizing added afterwards). The land check's own 25-mutant selection
(`PYTHONPATH=. python3 scratch/land_mutants.py`) then reported 5 survivors on
the cap boundaries (compaction_report.py:76 swap_operator, :104 negate and
swap, :157 negate, :202 swap); four boundary cases at the end of the test file
kill all five, `survivors=0`.

Control test, green on base and branch on purpose:
`tests/test_compaction_survival_report.py::test_control_the_reused_scorers_produce_the_record_shape`
— it pins the shape produced by `compaction_log.compare_loss` and
`compaction_quality.quality_report`, the two scorers the report reuses; it
exists to catch a change in those shared producers, and the land check's
mutation proof now stands for it (`survivors=0` on all 25).

## Evidence (command → key output)

```
$ sh scratch/verify_base.sh
== BASE (origin/main) ==
23 failed, 1 passed in 7.53s
== BRANCH ==
24 passed in 2.25s
```
```
$ PYTHONPATH=. python3 scratch/land_mutants.py
chosen=25
survivors=0: []
```
```
$ PYTHONPATH=. python3 scratch/mutate.py
mutants=15 survivors=0: []
```
```
$ python3 -m ruff check delfin/agent/compaction_report.py tests/test_compaction_survival_report.py delfin/agent/cli.py delfin/agent/report_costs.py --select F821,F811,F601,F402,F823 --output-format github
(no output, rc=0)
```
```
$ python3 -m pytest tests/test_no_agent_module_grows_past_its_budget.py -q
14 passed
```
```
$ git diff origin/main...HEAD --stat
delfin/agent/cli.py | 28 +-
delfin/agent/compaction_report.py | 679 ++++
delfin/agent/report_costs.py | 21 +
tests/fixtures/unmounted_capabilities.txt | 13 +-
tests/test_compaction_survival_report.py | 500 ++++
```

## Suites run (serially, file by file)

| suite | result |
|---|---|
| `tests/test_compaction_survival_report.py` | 24 passed (branch), 23 failed + 1 control on base |
| `tests/test_compaction_log.py` | 7 passed |
| `tests/test_compaction_loss.py` | 7 passed |
| `tests/test_the_compaction_record_carries_the_keep_list_loss.py` | 3 passed |
| `tests/test_kg3_compaction_quality.py` | 18 passed |
| `tests/test_lh_compaction_loss.py` | 7 passed |
| `tests/test_round_report.py` | 12 passed |
| `tests/test_round_report_counts_compactions.py` | 5 passed |
| `tests/test_the_scoreboard_says_whether_the_base_holds.py` | 13 passed |
| `tests/test_the_scoreboard_run_writes_nothing.py` | 3 passed |
| `tests/test_usage_report_by_attribution.py` | 19 passed |
| `tests/test_report_costs.py` | 7 passed |
| `tests/test_agent_cli.py` | 12 passed |
| `tests/test_the_watched_directory_is_the_one_the_run_stood_in.py` | 2 passed |
| `tests/test_a_read_only_tool_is_callable_in_default_mode.py` | 3 passed |
| `tests/test_cm1_read_only_gate.py` | 10 passed |
| `tests/test_h1f_adversarial_read_only_shapes.py` | 15 passed |
| `tests/test_the_quality_report_is_read_only_for_the_bash_gate.py` | 13 passed |
| `tests/test_no_agent_module_grows_past_its_budget.py` | 14 passed |
| `tests/test_every_capability_has_a_caller.py` | 6 passed (after ledger update) |
| `tests/test_the_unmounted_ledger_points_at_live_code.py` + `test_a_ceiling_below_its_ledger_refuses_the_row.py` | 19 passed |
| `tests/test_the_duplication_census_freezes_its_number.py` + `test_the_import_time_cycle_set_only_shrinks.py` | 45 passed |
| `tests/test_the_core_map_names_only_symbols_that_exist.py` | 3 passed |
| `tests/test_a_top_level_module_is_selected_by_its_path.py` | 1 passed |
| `tests/test_license_guard.py` + `test_every_file_has_a_licence_by_reuse.py` | 31 passed |
| `tests/test_functional_contracts.py` | 38 passed |
| `tests/test_a_tool_reaches_the_function_behind_it.py` | 7 passed |
| `tests/test_the_tool_surface_is_exercised.py` | 1 failed, 14 passed, 3 skipped — the 1 failure (DNS lookup "example.com") is pre-existing: identical on the `origin/main` copy |
| `tests/test_plan_mode_runs_a_read_only_command.py` | 7 failed, 98 passed — pre-existing: seccomp "Device or resource busy" on this host, identical on the `origin/main` copy |
| remaining compaction suites (13 files: `test_compaction_continuity`, `test_compaction_estimate`, `test_context_edit_compaction`, `test_engine_compaction`, `test_in_turn_compaction`, `test_in_turn_compaction_folds_its_summaries`, `test_llm_compaction`, `test_a_compaction_candidate_*`, `test_a_compaction_behind_a_working_state_block_*`, `test_a_compaction_that_failed_says_so`, `test_a_long_session_carries_its_recap_across_compactions`, `test_a_pinned_round_survives_the_in_turn_compaction`, `test_c4_task_state_carries_through_compaction`) | all passed (6,7,4,17,10,10,11,12,11,9,7,9,11) |

**Not run:** `tests/` completely (full suite). The full `delfin-dev precheck`
(350 invariant suites) was started in the background and killed at ~5% after
~9 minutes; it was too slow for this cage. The pin tests it selects for the
changed files were run individually (see the table; `select_pins` returned only
`tests/test_compaction_survival_report.py`).

## Prior art

See `scratch/EXISTING.md`: every function the report calls is listed there
with file:line. No second scorer, no second JSONL reader, no second Wilson
formula, no second context classifier.

## What was NOT done, and why

- **docs/LONG_HORIZON_BENCH.md compaction columns** — the member cannot read
  `~/.delfin` (sandbox hides it). Operator step: `delfin-agent compaction
  report --logs ~/.delfin/compaction_log --sessions ~/.delfin --json` and paste
  the three sections into the `_pending_` compaction columns.
- **read-only bash-gate entry in `api_client._AGENT_READ_ONLY_SUBCOMMANDS`** —
  `delfin/agent/api_client.py` is a protected path and the sibling `scoreboard`
  report has no such entry either. Needs an operator to add
  `("compaction\\s+report", ("--json",), ("--logs", "--sessions"), False)`.
- **test configuration changes**: none (`conftest.py`, `pytest.ini`,
  `setup.cfg`, `tox.ini`, `pyproject.toml` pytest section untouched).

## Real-run probes (for the integrator)

`scratch/realrun.json` holds two probes:
- `compaction-report-planted` — writes a planted one-line log and runs
  `delfin-agent compaction report --logs scratch/demo-logs --json`; the branch
  answers `"denials": {"n_lost": 1, "total": 2, ...}` and the base answers
  unrecognised arguments.
- `compaction-report-missing-logs` — `--logs` on a missing dir; branch exits 2
  with "does not exist", base refuses the subcommand.

## The six final-tier questions

1. **Can the proof be satisfied without its intent?** No: the shares are read
   from the record's own `lost`/`keep_list_loss` counts (planted per category
   and asserted exactly), and a mutant on `share = n_lost / total` is killed.
   The ratio test changes the cap through `DELFIN_CONTEXT_WINDOW_CAP` (the
   product's own switch), not a patched helper, so it reads the real
   `capped_window` path.
2. **New state files or markers?** None. The report is read-only and writes
   nothing (asserted in `test_the_report_writes_nothing`); the tests write
   only under `tmp_path` or a monkeypatched `_LOG_DIR`.
3. **State written before the act it records?** N/A — nothing is written.
4. **Control characters stripped before a terminal?** The table prints only
   category names, model strings and numbers. Model strings come from records;
   the report does not print record free-text (`note`, `lost` names).
5. **Product caller that makes each rule fire?** `cli.main(["compaction",
   "report", ...])` → `handler` → `collect` → `_loss_shares` / `_windows` /
   `_collect_sessions` / `_is_context_overflow`. Each is reached by a test
   through `cli.main`.
6. **Bounds on CPU/memory/time and concurrent callers?** `_MAX_FILE_BYTES` 8 MB
   per file, `_MAX_FILES` 2000 files, `_MAX_BUDGET_ROWS` 1000 rows in the JSON
   output; reads are ordinary file reads, no lock or shared state, so two
   concurrent callers cannot interfere.
