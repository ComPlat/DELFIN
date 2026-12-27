# v5-run-store: all four findings fixed — no lost events, slurm geometry, reconciled metrics, outputs paired by step

Outcome: **F1–F4 each fixed by its own red-on-base test through the public caller, committed separately, ≥3 mutants killed each.** Worktree clean; consuming suites 339 passed / 6 skipped (control 329 + 10 new, zero regressions); ruff gated selection exit 0 on the final tree.

## Decision table (finding → test → commit)

| Finding | Test (file) | Commit | One-line reason |
|---|---|---|---|
| F1 slurm path drops the geometry | `tests/test_the_slurm_path_receives_the_submitted_geometry.py` | 169b21764 (+ fe58d167c failure-path test) | submit stores `metrics["geometry"]`; `execute_run` reads it into `pipeline.run` |
| F2 store lock covers only the write | `tests/test_two_run_store_writers_keep_every_event.py` | 99c794afa (+ fe58d167c F821 fix) | `RunStore.update()` = thread RLock + keeper flock over get→mutate→save; every writer routed through it |
| F3 rollup bypasses reconciliation | `tests/test_the_metrics_rollup_asks_the_scheduler_first.py` | 37f3e0450 + 3eb7708a0 | `aggregate_runs` reads through `_reconcile_slurm_record`, like `Runtime.list_runs` |
| F4 outputs paired by zip position | `tests/test_named_outputs_pair_with_their_step_not_their_slot.py` | 10c4da00f | pair spec→rows by the `{i:02d}_{label}` step dir every appended row carries |

## Red-on-base evidence (base copy `git archive origin/main` under the session scratch `$B`, test file copied in)

- `$ env PYTHONPATH=$B pytest $B/tests/test_the_slurm_path_receives_the_submitted_geometry.py -q` → `1 failed, 2 passed` (fail = metrics carry no geometry; step got None).
- `$ env PYTHONPATH=$B pytest $B/tests/test_two_run_store_writers_keep_every_event.py -q` → `1 failed, 1 passed` (measured on unfixed code: **13 of 30 events lost**).
- `$ env PYTHONPATH=$B pytest $B/tests/test_the_metrics_rollup_asks_the_scheduler_first.py -q` → `2 failed, 1 passed` (`assert 'running' == 'failed'`).
- `$ env PYTHONPATH=$B pytest $B/tests/test_named_outputs_pair_with_their_step_not_their_slot.py -q` → `1 failed, 1 passed` (output read `INS2`, the inserted step, not `B`).
Every file keeps a control test that passes on base AND branch (local-backend geometry run; sequential appends; local run in metrics; pre-reactive output lookup).

## Predictions written before measuring vs. measured

- F1: predicted red at the metrics assert → measured exactly that (`metrics={... 'slurm_job_id': '4242'}` with no geometry). Held.
- F2: predicted missing events → measured 13/30 lost (test asserts the exact set of 30, no timing asserts; window widened by a post-read delay present on both sides). Held.
- F3: predicted `running==1` counted for a dead job → measured `2 failed` incl. persistence of the reconciled FAILED. Held.
- F4: first sample (ONE inserted step) was **green on base** — with one insertion `len(results)==len(specs)`, zip stays aligned; honest gap (rule 3). Resized to TWO inserted steps → red for the named reason. Reported as measured, not hidden.

## Mutation proofs (all killed; mutants applied to `git archive HEAD` copies)

- F1: write removed → 1 failed; `execute_run` read removed → 1 failed; metrics key renamed → 1 failed.
- F2: flock dropped → race test failed; `_append_event` reverted to get/save → race test failed; returned record not persisted → both tests failed.
- F3: revert to raw `store.list()` → 2 failed; `[:1]` truncation → 1 failed; skip-non-terminal → 2 failed.
- F4: scan restricted to the zip row → 1 failed; `enumerate(specs, 1)` → 2 failed; dirname without `{i:02d}_` prefix → 2 failed.

## Prior art (REUSE FIRST; full survey in scratch/EXISTING.md, commit 39aed67b4)

- Cross-process lock: **reused** `delfin/agent/file_lock.DeadlineLock` (the landed one-place keeper; same pattern as `endpoint_gate.py:238`). No new lock code.
- `_reconcile_slurm_record` / `Runtime.list_runs`: reused as the shared reconciling reader (F3), not re-implemented.
- The store's step-dir naming `{i:02d}_{label}` (all append sites incl. the scheduled path, `pipeline.py:1870`): reused as the pairing key (F4).
- MISSING and therefore built: `RunStore.update` (F2), `metrics["geometry"]` carry (F1). `threading.Lock`→`RLock` because `update` holds it while `save` re-takes it (self-deadlock otherwise — found by reading, not by a hung test).

## Suites run (finished tree)

- Consuming selection (`git grep -lE "tools\._runtime|tools\._metrics|tools\._application|tools\.pipeline|tools import (…)" -- tests`, 31 files, + 2 new files not in the glob at run time) `-m "not slow"`: control on untouched tree `329 passed, 6 skipped, 35 deselected`; final `339 passed, 6 skipped, 35 deselected`.
- `test_runtime + test_a_cluster_run… + both _runtime test files` → `37 passed`; `test_tools_layer + F4 file` → `113 passed`; `ruff … --select F821,F811,F601,F402,F823` → exit 0.
- Full `tests/` NOT run inside the cage (host rule; full suites run via precheck by the land duty).

## Real callers (rule 7 / Q5)

- F1: `platform.py`/`_runtime.submit_application(backend="slurm")` → `_submit_slurm` → sbatch payload → `execute_run` → `pipeline.run(geometry=…)`; test drives exactly this chain.
- F2: every record write on the product path now goes through `RunStore.update` (`_append_event` via `pipeline.on_step`, `_reconcile_slurm_record` via every read, `cancel`, `_submit_slurm`, `execute_run`).
- F3: `platform.py:572-573` `run_metrics` → `aggregate_runs()`.
- F4: `_runtime.py:598/:716` payload + `platform.py:468` → `extract_outputs` → `_label_result_map`.

## Six final-tier questions

1. Intent-cheatable? No — F2 races two real subprocesses against the real store; F4 runs a real `Pipeline.run`; F1 fakes only `sbatch`/`subprocess.run` (the external boundary), everything else is product code. The land gate re-runs the tests itself.
2/3. New file: `<run_id>.json.lock`, created by the first `update()` on that record, never needs clearing (flock dies with the holder; kernel-guaranteed — keeper docstring); it is `.lock`-suffixed so `RunStore.list()`'s `*.json` glob skips it. Written only during a lock acquisition, i.e. before the act it guards; a crash mid-section leaves a stale lock file but no held lock.
4. No new outward text channels.
5. Callers above — nothing is test-only.
6. No hostile-input parser; `update` bounds waiting with `_RECORD_LOCK_TIMEOUT_S=60` and raises `TimeoutError` on a wedged holder (fail closed, keeper policy). Two concurrent callers on a loaded machine serialise on the flock; critical section is one JSON read + callback + one atomic write.

## Not done / notes

- End-merge of origin/main could not run: `git fetch` blocked by the action watcher (no cross-family judge in the cage) — integrator merges before landing. Start-merge was a no-op (branched at origin/main tip 20a09bf1f).
- F4 pairing does not make reactively-inserted steps label-addressable (docstring in the finding said they resolve to None; that part is unchanged behaviour) — proposal filed for a `spec_label` stamp instead.

## Probes for the integrator

- `v5rs-f3-metrics-after-grace`: store dir seeded with a RUNNING slurm record past grace (`slurm_job_id` set, `slurm_absent_since` = now−960 s); prompt "show me the run metrics"; branch: `by_status.running == 0`, run under `failed` (base: running 1).
- `v5rs-f1-slurm-geometry`: submit an application needing a geometry with `backend="slurm"` (fake sbatch); branch payload sees the geometry, base starts geometry-less.
- `v5rs-f4-output-after-reactive`: application with `add_reactive` inserting two steps before a labeled step carrying an OutputSpec; branch: named output = the later step's value; base: the inserted step's value.

## Test-config changes: none (no conftest/ini/pyproject touched). Root causes: F1 the slurm branch never carried the argument the local branch passed; F2 the lock guarded only the write of a whole-record rewrite; F3 the rollup read the raw store instead of the read path that reconciles; F4 positional zip over lists the pipeline does not keep the same length.
