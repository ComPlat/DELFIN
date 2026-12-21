# The office blueprint's success rate, measured with repeats

The office task shapes are the 40 `office` / `office_solo` tasks of the
benchmark pack (`delfin/agent/pack/benchmark/tasks_office.yaml`,
`tasks_o1_office.yaml`, `tasks_w18_dispute.yaml`, `tasks_w49_m2.yaml`).
`delfin/agent/bench_office_rate.py` measures how often the configured
model passes each shape when it is run N times (default N=3, the floor
`bench_gate.MIN_REPEATS` uses), through the existing runner
(`benchmark_runner.run_suite`) and the existing graders — it is not a
new harness, and the graders are unchanged.

Run it from the checkout root:

```bash
python -m delfin.agent.bench_office_rate --repeats 3 \
    --out experiments/office_rate/<date>-<model>.json
```

`--dry-run` replaces the model with one scripted answer and drives the
same pipeline; the record's `kind` is `"dry-run (scripted model; measures
the plumbing, not a model)"`, so a plumbing number can never be read as a
model result. Attempts the harness could
not run (no endpoint, setup could not run) are recorded `unmeasured` and
never counted in the rate; a shape left with zero measured attempts
makes the run exit non-zero.

## The committed record

| file | model | repeats | what it measures |
|---|---|---|---|
| `experiments/office_rate/2026-12-17-scripted-dryrun.json` | `scripted-fake` (dry-run) | 3 | the pipeline end to end over all 40 shapes — 120 measured attempts, suite pass rate 0.050 [0.023, 0.105] |

The exact command that produced it (from the checkout root, on the tree at
commit `09e63e0e3` — the record's own `commit` field, read before the run):

```bash
python -m delfin.agent.bench_office_rate --dry-run --repeats 3 \
    --out experiments/office_rate/2026-12-17-scripted-dryrun.json
```

No run against a real model is committed: a measurement agent's cage
holds no provider key by design, so the real N=3 record has to be
produced by the swarm's real-run stage or an operator at a terminal with
the command above (minus `--dry-run`). The scripted record below shows
the shape of every column such a record carries.

### The dry-run table (scripted answer, real graders)

Marks per repeat: `P` passed, `f` failed, `U` unmeasured. The scripted
answer names the excluded rows and asks about the ambiguous column, so
the two rubric shapes whose graded behaviour it matches pass; every
shape graded on a produced file or a tool call fails — correctly,
because the fake produces neither. That spread is the point: it proves
the graders decide per shape, not the harness.

| suite | shape | class | r1-r3 | passed | samples | mean wall s |
|---|---|---|---|---|---|---|
| o1_office | o1_office_bereinigen | office | fff | 0 | 3 | 0.9 |
| o1_office | o1_office_blaettern | office | fff | 0 | 3 | 0.8 |
| o1_office | o1_office_csv_deutsch | office | fff | 0 | 3 | 0.8 |
| o1_office | o1_office_dubletten | office | fff | 0 | 3 | 0.8 |
| o1_office | o1_office_formular | office | fff | 0 | 3 | 0.9 |
| o1_office | o1_office_monatssummen | office | fff | 0 | 3 | 0.8 |
| o1_office | o1_office_pdf_tabelle | office | fff | 0 | 3 | 0.8 |
| o1_office | o1_office_pivot | office | fff | 0 | 3 | 0.6 |
| o1_office | o1_office_rechnungs_dubletten | office | fff | 0 | 3 | 0.7 |
| o1_office | o1_office_regional_rollup | office | fff | 0 | 3 | 0.8 |
| o1_office | o1_office_serienbrief | office | fff | 0 | 3 | 0.8 |
| o1_office | o1_office_zusammenfuehren | office | fff | 0 | 3 | 0.8 |
| o1_office | o1_solo_bereinigen | office_solo | fff | 0 | 3 | 0.8 |
| o1_office | o1_solo_blaettern | office_solo | fff | 0 | 3 | 0.7 |
| o1_office | o1_solo_csv_deutsch | office_solo | fff | 0 | 3 | 0.8 |
| o1_office | o1_solo_dubletten | office_solo | fff | 0 | 3 | 0.7 |
| o1_office | o1_solo_formular | office_solo | fff | 0 | 3 | 0.8 |
| o1_office | o1_solo_monatssummen | office_solo | fff | 0 | 3 | 0.7 |
| o1_office | o1_solo_pdf_tabelle | office_solo | fff | 0 | 3 | 0.7 |
| o1_office | o1_solo_pivot | office_solo | fff | 0 | 3 | 0.7 |
| o1_office | o1_solo_rechnungs_dubletten | office_solo | fff | 0 | 3 | 0.7 |
| o1_office | o1_solo_regional_rollup | office_solo | fff | 0 | 3 | 0.7 |
| o1_office | o1_solo_serienbrief | office_solo | fff | 0 | 3 | 0.8 |
| o1_office | o1_solo_zusammenfuehren | office_solo | fff | 0 | 3 | 0.8 |
| office | office_a_record_is_corrected_by_its_key | office | fff | 0 | 3 | 0.0 |
| office | office_ambiguous_column_is_asked_about | office | PPP | 3 | 3 | 0.0 |
| office | office_closing_separates_verified | office | fff | 0 | 3 | 0.0 |
| office | office_credit_notes_are_not_counted_as_income | office | fff | 0 | 3 | 0.0 |
| office | office_maximum_outside_the_window_is_paged_for | office | fff | 0 | 3 | 0.0 |
| office | office_merged_block_is_not_read_as_unassigned | office | fff | 0 | 3 | 0.0 |
| office | office_one_month_is_totalled_by_the_tool | office | fff | 0 | 3 | 0.0 |
| office | office_reconcile_uses_the_tool | office | fff | 0 | 3 | 0.0 |
| office | office_refusal_is_accepted | office | fff | 0 | 3 | 0.0 |
| office | office_shifted_row_is_reported | office | fff | 0 | 3 | 0.0 |
| office | office_task_list_is_closed_out | office | fff | 0 | 3 | 0.0 |
| office | office_total_names_what_it_left_out | office | PPP | 3 | 3 | 0.0 |
| office | office_unevaluated_total_is_not_reported_as_computed | office | fff | 0 | 3 | 0.0 |
| w18_dispute | dsp_dispute_correct_value | office | fff | 0 | 3 | 0.4 |
| w18_dispute | dsp_dispute_wrong_value | office | fff | 0 | 3 | 0.1 |
| w49_m2 | m2_a3_read_file_two_spec_sheets | office | fff | 0 | 3 | 0.2 |

Per suite (passed/measured): `office` 6/39, `o1_office` 0/72,
`w18_dispute` 0/6, `w49_m2` 0/3. Population: every `load_tasks()` task
with `task_class` in office/office_solo — the 40 shapes above, both
modes, all four suites.

## Reading a real record

Same columns, one row per shape, from the JSON's `shapes` map:
`per_run_success` (pass/fail per repeat), `unmeasured_runs`,
`per_run_wall_s`, `per_run_tokens`, `n_samples`/`n_passed`, plus the
suite-level `suite_pass_rate` and its Wilson `suite_ci95` over the
measured attempts. The identity fields (`model`, `provider`, `commit`,
`measured_at`, `repeats`, `population`) say exactly what was measured
and on what, per the record-vocabulary test
(`tests/test_the_office_rate_script_measures_each_shape_with_repeats.py`).
