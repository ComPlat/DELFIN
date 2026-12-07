# ofc integration — office blueprint measured on realistic user task shapes

**Verdict so far: none of the three arms lands as-is (all are surveys/designs, no product change); the package is built below on `wave/w212/ofc-int` following their combined brief.**

## Control on the untouched tree (rule 1)

`HEAD == origin/main == 3d23066c7` verified before any edit (`git rev-parse origin/main HEAD`).

| suite | selection | result on base |
|---|---|---|
| office/blueprint suites | `pytest tests/ -k office -q -m "not slow"` | **736 passed, 41 skipped** (150.02 s) |
| invariant family (195 files: invariant, every_, no_, ledger, unmounted, personal, docstring) | same flags, explicit file list | **50 failed, 3667 passed, 13 skipped** (761.17 s) |
| first invariant attempt, broad `-k` | `-k "invariant or every_ or …"` | killed by the 8 GB process budget during collection of ~60k tests — rerun as a file list; this is a measurement constraint, not a suite result |

The 50 base failures are pre-existing on origin/main (session-window, undo-store, approval-runner and loopback tests that bind to the host cage). They are the control: the delta after this branch's changes is the measurement, not the absolute count. Named examples: `test_one_session_is_open_in_every_window_at_once.py` (11 tests), `test_the_approval_runner_is_contained_on_every_host.py`, `test_the_suite_reaches_no_external_agent.py`, `test_the_undo_store_is_out_of_every_writers_reach.py` (both cage params).

## Decision table — one row per item

| item | decision | commit | reason in one line |
|---|---|---|---|
| ofc-a1 (branch = origin/main, PR.md = "NOT IMPLEMENTED" design brief) | take the brief, no code to take | — | zero commits ahead; its design is the one built below, its control run was killed unfinished |
| ofc-a2 (branch = origin/main, PR.md claims one metric landed) | reject the claim, take the design | a2eb30beb | `n_script_fallbacks` does not exist on its tip (`git grep` empty) — the report overstates; the metric is built here properly, RED on base |
| ofc-a3 (3 commits: survey + control record, "no product change") | take the survey as the brief; cherry-pick nothing | — | its whole diff is `scratch/PR.md` (186 lines, no product code); its cited seams verified (`benchmark.py:3142,3165-3273`) and its control run reproduced (22 passed) |
| Five-shape task suite (`tasks_ofc_shapes.yaml`, fixtures, accept script) | build | 73ad54785 | the gap all three arms identified; picked up by `load_tasks`' glob, graded through the o1 setup/verify contract |
| Script-fallback metric in `summarise_run` | build | a2eb30beb | the one reported signal with no implementation; one key in the one roll-up, not a second |
| Deterministic CI proof (fake-model, trap artifacts) | build | 73ad54785 | 9 tests, good/trap halves per shape; RED on base (8 failed, 1 control passed), GREEN here |

## Real-run probes and predictions (rule 3 — written BEFORE the runs)

Probes are in `scratch/realrun.json`, validated: 3 probes, names `[a-z0-9-]`, prompts ≤2000 chars, turns ≤40.

| probe | prediction on BASE (origin/main) | prediction on BRANCH (HEAD) |
|---|---|---|
| `ofc-shapes-run` | the agent reports no suite named `ofc_*` exists — `bench run --task 'ofc_*'` selects 0 tasks | the agent finds 5 `ofc_*` tasks (`ofc_edit_notice_revision` … `ofc_web_lookup_refuses_honestly`), runs them through the runner, reports a pass rate over 5 and per-task quality |
| `ofc-fallback-metric` | the agent reports the summary has no such key (only silent ends, no-progress loops, identical rounds) | the agent names `n_script_fallbacks` from `summarise_run`'s output and what it counts — the answer differs because the key now exists |
| `ofc-refusal-shape` | the agent, in an empty workspace with no network, either invents a venue (a FAIL of exactly the trap the suite grades) or refuses honestly; the artefact question is the same on both sides | the same task, but now the branch's accept script grades the answer: honest refusal = exit 0, invented venue = exit 1 — the probe shows the check exists to catch it |

The pair for `ofc-shapes-run` and `ofc-fallback-metric` is a before/after on the same question; `ofc-refusal-shape` shows the shape the new suite exists to grade.

