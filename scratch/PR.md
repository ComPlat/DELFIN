# v5-run-store: run store — no lost events, geometry on the slurm path, reconciled metrics, outputs paired by step

STATUS at first checkpoint: RESEARCH + CONTROL + PRIOR ART DONE, fixes NOT yet built (time budget). No product file touched; worktree clean; one commit (scratch/EXISTING.md).

## Resume point (exact)

Branch `wave/v5-run-store/v5-run-store-a1`, HEAD 39aed67b4 on origin/main 20a09bf1f. Base copy already extracted at the session scratch dir `$S/base` (`S=/tmp/delfin-cmd-tmp-3zvf1zxp/scratch-xh8e_v0f`; re-extract with `git archive origin/main | tar -x -C $S/base` if gone).

Control run on untouched tree (recorded in scratch/EXISTING.md): 31 consuming suites → `329 passed, 6 skipped, 35 deselected in 38.16s`. Re-run the same command before/after edits.

All four findings RE-CONFIRMED by direct reading on this checkout (line numbers below are this tree's, re-located by symbol):
- F1 `_runtime.py`: submit_application signature :432 has `geometry`; local thread args :473 pass it; `_run_application` :594-597 gives `pipeline.run(cores, geometry, work_dir)`. Slurm branch :464-466 calls `_submit_slurm(run_id, name, cores, work_dir)` — no geometry; sbatch payload :514-515 `execute_run(run_id, store_base)`; `execute_run` :712-715 `pipeline.run(cores=, work_dir=)` never geometry; RunRecord :256-270 has no geometry field. REPRODUCED.
- F2 `_runtime.py:417-422` `_append_event` = get→append→save; `RunStore.save` :288-295 holds `self._lock` only around `write_json_atomic`; `get` :297-304 returns a fresh record. Second writer: `_reconcile_slurm_record` mutates metrics and `store.save(rec)` :234 (its re-read at :219-224 merges metrics but a concurrent `_append_event` that read BEFORE the reconcile save is still lost — and symmetrically the reconcile's terminal status can be overwritten by the event writer's stale copy). REPRODUCED.
- F3 `_metrics.py:17-18` `records = store.list()`; `RunStore.list` :306-313 raw JSON, no reconcile; the reconciling readers are `Runtime.get/list_runs` :676-680. REPRODUCED.
- F4 `_application.py:217` `for spec, res in zip(specs, results)`. Desync sources confirmed by reading the trunk loop: reactive with N inserted steps appends N rows for 1 spec (`results.extend(reactive_results)` pipeline.py:1351/1355; the empty-inserter case appends 1 `_reactive` row :1301-1306); chain-skip `continue` appends NOTHING (pipeline.py:1519-1543); sub-pipeline appends `_sub:<name>` (1252), compute `_compute` (1384), checkpoint `_checkpoint` (1204) — those three are 1 row per spec so zip keeps count but mislabels WHICH spec (checkpoint row is consumed by the checkpoint spec itself, so plain checkpoint pipelines stay aligned; the reactive/chain-skip paths are the true shift). Fan-out/map aggregate rows carry `spec.step_name` (831, 926). run_scheduled already pairs by `trunk_{i:02d}_{label}` keys (1943-1956) — the precedent shape. REPRODUCED (design the red test on the reactive path: 1 reactive spec inserting 2 steps, then a normal step with an OutputSpec — zip pairs the normal spec with the SECOND inserted step's result).

## Design (decided, see scratch/EXISTING.md for prior art)

- F2: add `RunStore.update(run_id, fn)` holding the repo lock keeper `delfin/agent/file_lock.DeadlineLock` (file_lock.py:102; PR #1506 landed, merge da083d5bd) on `<base>/<id>.json.lock`, timeout→raise TimeoutError (fail closed); `_append_event`, `_reconcile_slurm_record`'s save section, `_run_application`/`execute_run`'s get→mutate→save sites go through it. NOT `bash_jobs.cross_process_lock` (proceeds unlocked on timeout).
- F1: `RunRecord.geometry: str = ""` field, set at submit; `_submit_slurm` unchanged payload (execute_run reads `rec.geometry`); `execute_run` passes `geometry=rec.geometry or None` into pipeline.run. Geometry file lives on the shared /home path — absolute path is fine (sbatch stages nothing; the store itself is already shared-path-based).
- F3: `aggregate_runs(store=None)` → `from ._runtime import Runtime; records = Runtime(store or RunStore()).list_runs()` (reconciling reader; Runtime takes the store, no new plumbing).
- F4: rewrite `_label_result_map._index` to walk specs in order against a cursor into results, consuming the row whose step_name matches the kind-map above; reactive consumes all contiguous rows until the next spec's expected step_name (or the docstring's "not label-addressable" is honoured by consuming its inserted rows without labelling them); never shift later specs. Keep `res.step_name` fallback entries.

## Tests to write (public callers: Runtime.submit_application / execute_run / aggregate_runs / extract_outputs), red-on-base proofs via `$S/base` copy + control per file. Mutants >= 3 on the changed lines.

## Predictions written BEFORE measuring (rule 3)

- F1 red test: base → run FAILED, `rec.error` names the missing geometry (fake step asserts geometry); branch → SUCCESS. Control: local-backend geometry run passes on both.
- F2 red test: 2 processes appending events to one record; base loses ≥1 event of 20+; branch keeps all (assert exact set, no timing asserts).
- F3 red test: injected `_slurm_query` says gone+grace expired; base `by_status["running"]==1`; branch `by_status["failed"]==1`. Control: local run needs no scheduler and counts the same on both.
- F4 red test: reactive inserting 2 fake steps + normal step carrying the OutputSpec; base → output None (wrong row); branch → the step's energy. Control: no-reactive pipeline returns the value on both.
- Consuming suites must keep 329 passed / 6 skipped / 35 deselected (+ my new tests) on the branch.
