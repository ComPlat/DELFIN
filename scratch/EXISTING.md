# Prior art and coverage map — b4-compaction-survival-report

`git grep` over `delfin/` for the task's key words (compaction, loss, Wilson,
context window, context-length error, session records) before the first code
commit. Reused unless marked NOT reused.

## Existing definitions the task touches

| item | file:line | purpose | mark |
|---|---|---|---|
| `compaction_log.record_compaction` | `delfin/agent/compaction_log.py:52` | writes one compaction record; its `lost` map is `{"total", "n_lost", "lost"[:10]}` per category and `keep_list_loss` is `{"kept", "lost"[:5]}` per keep-list category | EXISTS — writer of the input the report pools |
| `compaction_log.read_compactions` | `delfin/agent/compaction_log.py:151` | parses one session's compaction JSONL (by session id under `_LOG_DIR`); the report reads paths given by the caller, so it reuses `session_audit._read_jsonl_lines` and not this | EXISTS, not reused (path-by-path) |
| `compaction_log.compare_loss` | `delfin/agent/compaction_log.py:171` | counts per-category facts examined vs lost for one compaction; its output is what `lost` records | EXISTS — reused, indirectly: the report sums the `lost` counts the writer stored, never a second scorer |
| `compaction_log.loss_categories` / `LOSS_CATEGORIES` | `delfin/agent/compaction_log.py:38,42` | the machine-loss vocabulary `("denials","tests","files","instructions")` | EXISTS — reused as the report's machine-category order |
| `compaction_quality.quality_report` | `delfin/agent/compaction_quality.py:72` | seven-category keep-list report for one compaction; its output is what `keep_list_loss` records | EXISTS — reused indirectly: the report sums the `keep_list_loss` counts stored |
| `compaction_quality.category_names` | `delfin/agent/compaction_quality.py:166` | the seven keep-list category names | EXISTS — reused as the report's keep-list order; was a `test-only` row in `tests/fixtures/unmounted_capabilities.txt`, removed because the report is the fixed-order consumer that row was waiting for |
| `context_window.capped_window` | `delfin/agent/context_window.py:17` | the model's window, capped by `agent.context_window_cap` / `DELFIN_CONTEXT_WINDOW_CAP` | EXISTS — reused for the denominator of `tokens_before / window` |
| `benchmark.wilson_interval` | `delfin/agent/benchmark.py:2343` | Wilson score interval `(lo, hi)` | EXISTS — reused for every per-category share interval and the overflow share |
| `transport_retry._is_context_length_error` | `delfin/agent/transport_retry.py:288` | the engine's context-length error classifier (re-exported by `api_client`) | EXISTS — reused to decide whether a turn ended on a context-length error |
| `session_audit.discover` | `delfin/agent/session_audit.py:706` | classifies a session store by content (events / metrics / sessions) | EXISTS — reused to find the session records under `--sessions` |
| `session_audit._read_jsonl_lines` | `delfin/agent/session_audit.py:163` | one JSONL reader that skips a torn line | EXISTS — reused by the report's `_jsonl` and `_safe_events` |
| `session_audit.event_turns` | `delfin/agent/session_audit.py:221` | parses a durable event log's turns (including `turn.ended`) | EXISTS — reused by the report's `_event_turns` |
| `model_capabilities.resolve` | `delfin/agent/model_capabilities.py:1051` | resolves a model's capabilities (window) without a live probe (`allow_live=False`) | EXISTS — reused to find the raw window before capping |
| `scoreboard` subcommand | `delfin/agent/scoreboard.py` + `cli.py:3375,6887` | the sibling read-only per-model report and the `configure_parser`-style wiring this report follows | EXISTS — pattern followed, not copied |
| `cli._parse_since` | `delfin/agent/cli.py:3409` (moved) | `--since` date parser | PARTIAL — moved to `report_costs.parse_since` so `cli.py` stays under its 8392-line ceiling; one call site updated, behaviour unchanged |

## Task parts

| part | mark | where built |
|---|---|---|
| (a) per-category share with Wilson intervals | MISSING | `compaction_report._loss_shares` / `_share`, reusing the stored `lost` and `keep_list_loss` counts |
| (b) budget: tokens_before / capped window, compactions per task-hour, per model | MISSING | `compaction_report._windows` (capped_window), `collect` per-model budget rows |
| (c) context-overflow share per model from session records | MISSING | `compaction_report._collect_sessions` + `_is_context_overflow` (engine classifier) |
| the `compaction report` CLI command | MISSING | `compaction_report.configure_parser` + `handler`, wired in `cli.build_parser` |
| docs/LONG_HORIZON_BENCH.md compaction columns | OUT OF SCOPE for a member | operator step named in `scratch/PR.md` (runs on the real `~/.delfin/compaction_log`) |
| read-only bash-gate entry in `api_client._AGENT_READ_ONLY_SUBCOMMANDS` | NOT DONE (protected path) | `api_client.py` is a protected path; the sibling `scoreboard` report has no such entry either. Named in PR.md for the integrator/operator. |
