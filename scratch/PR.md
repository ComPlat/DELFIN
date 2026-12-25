# b4-state-handoff-replay: lost items per handoff, measured on replayed transcripts

## Prediction (written BEFORE measuring, rule 3)

The chain driven through real entry points per fixture: `/compact`
(repl_commands.dispatch) -> `cli._save_session` -> resume via
`cli._resume_or_create` (load_session + `engine.restore_state`) -> `/compact`
again. Deterministic compaction path (backend="cli": the summariser declines,
the extractive branch runs — no model call, no stub behaviour in the number).

Item classes planted EARLY (in the part that gets compacted), one prediction
each for how many of 12 transcripts lose them at least once:

| class | where planted | predicted lost at compaction 1 | why |
|---|---|---|---|
| plan_step (open task subject) | agent_tasks TaskStore | 0/12 | block "Open tasks" rebuilt from the store at every compaction |
| decision | task_state store | 0/12 | block "Persistent task state" reads decisions |
| open_item (TaskState finding) | task_state store | 12/12 | `_task_state_lines` reads task/criterion/instruction/waiting/decisions/done — NOT findings |
| key_number in plain machine prose | `[Command results]` turn | 12/12 | no extractor matches a plain sentence; extractive drops machine turns |
| key_number in a test verdict line | `[Command results]` turn | 0/12 | `_test_outcomes` matches the verdict regex into the block |
| file touched (journal) | change_journal | 0/12 | block "Files changed" from journal |
| key_number only in assistant prose | assistant turn | 12/12 | extractive keeps only the structural head (300 chars) |
| resume handoff itself | — | 0 lost items at the save/resume boundary for every class that survived compaction 1 | save forwards export_state wholesale, restore restores it |

Intervals: Wilson score interval (benchmark.wilson_interval) per class over
the 12 transcripts.

The ratchet pins the measured per-class lost counts after the real run.

## Measurement results

(filled in below after the probe + tests run)
