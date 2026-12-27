# EXISTING — prior art for v5-run-store (re-checked on origin/main 20a09bf1f)

Control run BEFORE any edit (consuming suites, untouched tree):
`$ python3 -m pytest <31 files importing tools._runtime/_metrics/_application/pipeline> -q -m "not slow"`
→ `329 passed, 6 skipped, 35 deselected in 38.16s` (job 3a216b04, exit 0).
The 31 files are the output of
`$ git grep -lE "tools\._runtime|tools\._metrics|tools\._application|tools\.pipeline|tools import (pipeline|_runtime|_metrics|_application)" -- tests` → 32 files, minus `tests/conftest.py` (not runnable).

## Existing definitions the task touches

| name | file:line | purpose | verdict |
|---|---|---|---|
| `RunStore.save/get/list` | delfin/tools/_runtime.py:288-313 | JSON persistence; lock only around the atomic write | PARTIAL (F2: no locked read-modify-write) |
| `_append_event` | delfin/tools/_runtime.py:417 | get→append→save (unlocked cycle) | PARTIAL (F2 writer 1) |
| `_reconcile_slurm_record` | delfin/tools/_runtime.py:153-235 | mutates metrics + whole-record save | PARTIAL (F2 writer 2; F3 the reconciler aggregate bypasses) |
| `Runtime.get/list_runs` | delfin/tools/_runtime.py:676-680 | the reconciling readers | EXISTS (the path F3 must route through) |
| `Runtime.submit_application` | delfin/tools/_runtime.py:426 | geometry → local thread only | PARTIAL (F1) |
| `_submit_slurm` / `execute_run` | delfin/tools/_runtime.py:481,686 | slurm payload; no geometry anywhere | MISSING (F1 slurm half) |
| `aggregate_runs` | delfin/tools/_metrics.py:13 | rollup straight off `RunStore.list()` | PARTIAL (F3) |
| `_label_result_map` | delfin/tools/_application.py:207 | zip(specs, results) pairing | PARTIAL (F4; positional) |
| `_StepSpec.step_name/label` | delfin/tools/pipeline.py:226-246 | identity every spec carries | EXISTS (key F4 should pair on) |
| checkpoint/compute/sub/reactive appends | pipeline.py:1213/1394/1270/1355 | non-1:1 result rows | the F4 desync itself |
| `write_json_atomic` | delfin/agent/state_file.py:155 | atomic temp+rename write (already used by save) | EXISTS (reuse) |
| `file_lock.flock_with_deadline` / `DeadlineLock` | delfin/agent/file_lock.py:50,~330 | the repo's ONE lock keeper (PR #1506 landed, merge da083d5bd) | EXISTS — the wave rule names it; F2 uses it |
| `cross_process_lock` | delfin/agent/bash_jobs.py:441 | lease-based, proceeds UNLOCKED on timeout | EXISTS but wrong policy for a store (its own docstring in file_lock.py says the lease policy cannot be expressed by the shared keeper) — not reused |
| `chain_index` result pairing in `run_scheduled` | pipeline.py:1943-1956 | already pairs by `trunk_{i:02d}_{spec.label}` key, never zip | EXISTS — precedent for F4's fix shape |

## Task-part status

- F1 geometry on slurm path: **MISSING** (local half EXISTS and works).
- F2 locked read-modify-write: **MISSING** as a store method (`RunStore.update` does not exist anywhere: `git grep -n "with_update\|update_json\|locked_update\|json_lock\|store_lock" -- delfin` → empty). The lock *primitive* EXISTS (file_lock).
- F3 reconciled metrics: **MISSING** wiring (`aggregate_runs` → `RunStore.list`; the reconciling reader EXISTS but is bypassed).
- F4 identity pairing: **MISSING** in `_label_result_map` (the pattern EXISTS in run_scheduled's key scheme and in `_label_result_map`'s own `res.step_name` fallback).
