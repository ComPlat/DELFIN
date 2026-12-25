# EXISTING — prior art for b4-state-handoff-replay (before first code commit)

Searches run: `git grep -n -i -E 'handoff|lost_items|lost items' -- delfin tests`,
`git grep -n -l -E 'task_state|working_state' -- delfin`, `git grep -n "restore_state(" -- delfin`,
`git grep -n -i -E 'wilson|confidence|interval' -- delfin/agent/longhorizon delfin/agent/bench_ab.py`,
`ls tests | grep -i -E 'longhorizon|replay|lh_'`.

## Existing pieces the task touches

| piece | file:line | purpose (one line) | status for this task |
|---|---|---|---|
| `replay.replay()` | delfin/agent/longhorizon/replay.py:97 | replays a scripted transcript through the real record writers and reduces via `metrics.measure` | PARTIAL — replays into *records*; does not drive compaction→save→resume; I extend, no second runner |
| `replay._emit/_writer_kwargs` | delfin/agent/longhorizon/replay.py:64,38 | one event through its real writer; malformed events skipped and reported | EXISTS — reused pattern for "a value the records cannot attest is reported, not guessed" |
| `runner.run_task()` | delfin/agent/longhorizon/runner.py:140 | replay + grade one task; the CLI `python -m ...runner` | EXISTS — my module reuses its session/metrics vocabulary; NOT duplicated |
| `metrics.measure()` | delfin/agent/longhorizon/metrics.py:165 | pure reducer of turn/tool/compaction records | EXISTS — reused unchanged |
| `metrics.compaction_loss` | delfin/agent/longhorizon/metrics.py:154 | per-category loss ONE compaction's own record attests | PARTIAL — per-compaction, from records only; the chain (handoff×class, over transcripts) is MISSING |
| `compaction_log.record_compaction/loss_categories` | delfin/agent/compaction_log.py:52,42 | the product's own compaction-loss record + category vocabulary | EXISTS — read by the new measurement for the records trail |
| `wilson_interval` | delfin/agent/benchmark.py:2343 | Wilson score interval for a binomial proportion | EXISTS — reused for the per-class intervals |
| `/compact` builtin | delfin/agent/repl_commands.py:233 (`dispatch` :2475) | REPL dispatch to the engine's own `_compact_history(force=True)` | EXISTS — the chain's compaction entry point |
| `AgentEngine._compact_history` | delfin/agent/engine.py:6295 | the product compactor (stage-1 trim, extractive/LLM summary, working-state block, recap carry) | EXISTS — driven, never reimplemented |
| working-state block | delfin/agent/working_state.py:386 | deterministic per-compaction state block (tasks, task-state, files, denials, instructions, tests) | EXISTS — the carrier whose gaps the measurement counts |
| `_task_state_lines` | delfin/agent/working_state.py:334 | reads task/criterion/instruction/waiting/decisions/done from TaskState — NOT `findings` | EXISTS — candidate systematic-loss site |
| `TaskState` | delfin/agent/task_state.py:58 | persistent per-workspace state store (task, phases, findings, decisions, done) | EXISTS — fixture writer side |
| `agent_tasks.TaskStore` | delfin/agent/agent_tasks.py:88 (create :178, `open_task_summary` :467) | the task-tool store behind the block's "Open tasks" | EXISTS — fixture writer side |
| `change_journal.record_change/list_changes` | delfin/agent/change_journal.py:406,898 | session file-change journal behind "Files changed" | EXISTS — fixture writer side |
| `cli._save_session` | delfin/agent/cli.py:1186 | the headless save: forwards `engine.export_state()` wholesale to `save_session` | EXISTS — the chain's save entry point |
| `session_store.save_session/load_session` | delfin/agent/session_store.py:1343,1628 | the session record a resume reads | EXISTS — driven |
| `cli._resume_or_create` | delfin/agent/cli.py:341 | headless resume: `load_session` + `engine.restore_state(**data)` + printed report | EXISTS — the chain's resume entry point (more faithful than SDK `Session.resume`, which only copies `engine_messages`, cli/sdk/__init__.py:103) |
| `AgentEngine.restore_state` | delfin/agent/engine.py:7978 | restores all declared fields, reports restored/missing/failed | EXISTS — driven |
| `benchmark_runner` ratchet pattern | tests/test_no_agent_module_grows_past_its_budget.py + tests/fixtures/module_size_budget.txt | pinned measured number, may only improve | EXISTS — shape reused for the handoff ratchet |
| `test_lh_compaction_loss.py` | tests/test_lh_compaction_loss.py | reducer half of per-compaction loss | EXISTS — one-boundary-only; the chain is what's missing |

## Task-part status

- replay through compaction→save→resume→compaction: **MISSING** (each boundary
  alone exists: tests/test_c4_..., tests/test_a_save_never_drops_..., tests/test_a_long_session_carries_...)
- known-task-state fixtures (plan steps, open items, key numbers, files,
  decisions): **MISSING** (tasks_w28_lh.yaml has lh_ metadata but no
  per-item ground truth for handoff survival)
- lost items per handoff × class, with intervals: **MISSING**
  (`compaction_loss` is per-category from one compaction's record, never
  per-item-class across the chain, and never over a population of transcripts)
- ratchet pinning the measured numbers: **MISSING** for handoff loss
- Wilson intervals: **EXISTS** (extend/reuse)
- no second runner: reuse `delfin/agent/longhorizon/` module family.

## Key code observations (measured, this session)

- `working_state._task_state_lines` (working_state.py:359-383) emits lines for
  task, success criterion, person's instruction, waiting_for, decisions, done —
  it never reads `st.findings`. A TaskState finding has no carrier into the
  working-state block.
- `_shorten_oldest_non_goal_messages` (engine.py:6003) only trims turns LONGER
  than its threshold, so items planted early in short machine turns are inside
  the compacted set, where the extractive branch (engine.py:6417-6470) keeps
  machine turns only when they match an error pattern, user turns clipped to
  400 chars, assistant text via `_summarize_output_for_handoff` (engine.py:6838,
  structural lines only).
- `_recap_body`/`_is_recap_row` (engine.py:5792,5810) carry a prior recap whole
  into the next one (`_recap_body` truncation at 3000 chars in the extractive
  branch, engine.py:6455) — the chain's recap erosion bound.
- The deterministic path without any stub: `backend="cli"` makes
  `_llm_summarize_old_messages` decline (engine.py:6126), so the extractive
  branch runs; settings' `agent.llm_compaction` (engine.py:6410) is the second
  switch. No model call anywhere in the chain.
