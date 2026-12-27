# v5-run-store: run store — reconciled metrics (F3) and outputs paired by step (F4) fixed; F1/F2 left for the next arm

Outcome: **F3 and F4 fixed, tested red-on-base, committed, mutants killed. F1 and F2 NOT built** (arm time budget); design is recorded below, nothing half-landed, tree clean at every commit.

## Decision table

| Finding | Decision | Test (file) | Commit | One-line reason |
|---|---|---|---|---|
| F3 aggregate_runs bypasses reconciliation | FIXED | `tests/test_the_metrics_rollup_asks_the_scheduler_first.py` (new) | 37f3e0450 + 3eb7708a0 | rollup reads through `_reconcile_slurm_record`, like `Runtime.list_runs` |
| F4 outputs paired by zip position | FIXED | `tests/test_named_outputs_pair_with_their_step_not_their_slot.py` (new) | 10c4da00f | pair spec→rows by the `{i:02d}_{label}` step dir every appended row carries |
| F1 slurm path drops the geometry | NOT BUILT (time) | — | — | design settled (below); nothing half-landed |
| F2 store lock covers only the write | NOT BUILT (time) | — | — | needs `RunStore.update(id, fn)`; #1506 keeper not on origin/main (`git grep -n "flock" -- delfin` on main: only unrelated sites), so thread+process safety stays in `_runtime.py` |

## Predictions written before measuring vs. measured

- F3 predicted red on base. Measured on the `git archive origin/main` copy (session scratch `$B`): `$ env PYTHONPATH=$B pytest $B/tests/test_the_metrics_rollup_asks_the_scheduler_first.py -q` → `2 failed, 1 passed`, `AssertionError: assert 'running' == 'failed'`; control green on both. Branch: `3 passed`. Prediction held.
- F4: first sample (ONE inserted step) was **green on base** — with one insertion `len(results)==len(specs)`, so zip stayed aligned; the finding's desync needs a count mismatch (honest gap, rule 3). Resized to TWO inserted steps: base → `1 failed, 1 passed`, message `+ INS2` = the output read the inserted step, not `last`. Branch `2 passed`.
- F1/F2: not measured (not built).

## Mutation proofs (all killed)

- F3 line: revert to `store.list()` → 2 failed; `store.list()[:1]` → 1 failed (needed the second dead record, commit 3eb7708a0); `if r.done else r` → 2 failed.
- F4: scan restricted to the zip row → 1 failed; `enumerate(specs, 1)` → 2 failed; dirname without `{i:02d}_` prefix → 2 failed.

## Suites run (commands in this session, finished tree)

- Control untouched tree, 31 consuming files `-m "not slow"`: `329 passed, 6 skipped, 35 deselected`.
- Same selection after F3+F4: `332 passed, 6 skipped, 35 deselected`.
- Final committed state, 7 suites incl. both new files: `161 passed` (last command above).
- Full `tests/` NOT run inside the cage (host rule; full suites via precheck). Importer set via `git grep -lE "tools\._runtime|tools\._metrics|tools\._application|tools\.pipeline|tools import (pipeline|_runtime|_metrics|_application)" -- tests`.

## Real callers (rule 7 / Q5)

- F3: `delfin/tools/platform.py:572-573` (`run_metrics` → `aggregate_runs()`).
- F4: `delfin/tools/_runtime.py:598` and `:716` (local + compute-node payload), `platform.py:468` → `extract_outputs` → `_label_result_map`.

## Six final-tier questions

1. No intent-cheating: F3 drives `aggregate_runs` itself; F4 drives `extract_outputs` on a REAL `Pipeline.run`, not a hand-made result list. Nothing self-certified — the harness measures.
2/3. No new state files or markers; pairing reads existing work_dir facts.
4. No new outward text channels.
5. Product callers above; each rule fires from them.
6. No hostile-input parser; pairing is O(specs×rows) on in-memory lists.

## Resume point for F1/F2 (next arm)

F1: at submit store `rec.metrics["geometry"] = str(path)` (RunRecord has no geometry field; metrics is the wire), `_submit_slurm` unchanged, `execute_run` passes `rec.metrics.get("geometry")` into `pipeline.run`. Test: `Runtime.submit_application(..., backend="slurm", geometry=g)` with the sbatch submission faked (pattern: `tests/test_a_cluster_run_is_asked_of_the_scheduler.py`), then run `execute_run` against the staged store and assert the fake step received the geometry. Red on base: step gets None.
F2: add `RunStore.update(run_id, fn)` holding `self._lock` across get→mutate→save; route `Runtime._append_event` and `_reconcile_slurm_record`'s save through it. Test: two processes (`multiprocessing`, same store dir) hammering `_append_event` via the public path; every event survives (base loses some — scale to ~50 events, best of 3 repeats, no sub-ms timing).

## Probes for the integrator

- F3: workspace = run-store dir seeded with a RUNNING slurm record past grace (`slurm_job_id` set, `slurm_absent_since` = now−960 s); prompt "show me the run metrics"; expected on branch: `by_status.running == 0`, that run under `failed` (base: running 1). Probe name: `v5rs-f3-metrics-after-grace`.
- F4: application whose pipeline has `add_reactive` inserting two steps before a labeled step carrying an OutputSpec; run via `Runtime.submit_application` (local backend); expected on branch: named output = the later step's value (base: the inserted step's value). Probe name: `v5rs-f4-output-after-reactive`.

## Test-config changes: none (no conftest/ini/pyproject touched). Root cause (verify note): F3 — the rollup read the raw store instead of the read path that reconciles; F4 — positional zip over two lists the pipeline does not keep the same length. Both found by reading the append sites in `pipeline.run` against the zip.
