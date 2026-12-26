# Prior art — b3-grounded-claims-measured

Base: origin/main @ 4b9299f359367c16e4953589394201d707580fc6 (branch tip equal).

Search commands run (before any edit):
- `git grep -n "_scan_claim_grounding\|_enforce_claim_grounding"` 
- `git grep -n -i "grounding_bench\|claim.*bench\|flagged rate" -- delfin tests scripts docs`
- `git grep -n "wilson" -- delfin tests scripts`
- `git grep -n "def load_.*labels\|def score_predictions" -- delfin/agent/critic_bench`
- `git grep -n "def configure_parser" -- delfin/agent/cli*.py`
- `git grep -n "def discover\|def saved_turns\|def audit_folder" -- delfin/agent/session_audit.py`
- `git grep -n "def read_events\|def sessions_dir" -- delfin/agent/service/eventlog.py`
- `git grep -n "def add_arguments\|def main\|def run" -- delfin/agent/bench_office_rate.py`

## Existing functions / detectors / switches the task touches

| kind | file:line | purpose (one line) | status in this task |
|---|---|---|---|
| checker (protected, CALL only) | delfin/agent/engine_parts/answer_caveats.py:524 `_scan_claim_grounding` | composite scan: location, quantity, arithmetic, URL flags for an answer against the session evidence | EXISTS — called by the benchmark, never edited |
| enforcement (protected, CALL only) | delfin/agent/engine_parts/answer_caveats.py:585 `_enforce_claim_grounding` | runs the scan and forces at most one [Verify] correction turn / appends caveat | EXISTS — not edited; this task only measures the scan it calls |
| quantity scanner | delfin/agent/verify_guard_quantities.py:364 `scan_for_unsourced_quantities` | unit-anchored physical-quantity claims flagged when not in the observed numbers pool | EXISTS — measured, not changed |
| claim parser | delfin/agent/verify_guard_quantities.py:239 `_claim_readings`, :281 `_claim_value`, :291 `_value_is_observed`, :322 `_restates_a_grounded_claim` | numeric readings/precision, rounding, difference grounding, same-answer unit conversion | EXISTS — measured as-is |
| claim vocabulary / regexes | delfin/agent/verify_guard_quantities.py:84 `_QUANTITY_PATTERNS`, :144 `_strip_non_claim_regions`, :75 `_QTY_MEASURED` | unit anchors and the regions that are not claims | EXISTS — reused for the claim count |
| hedge scoping | delfin/agent/verify_guard_scoping.py:147 `_is_hedged` | sentence-scoped hedge exemption | EXISTS — reused via `verify_guard` |
| observed numbers pool | delfin/agent/verify_guard_evidence.py:369 `reset_observed_numbers`, :429 `record_tool_numbers`, :483 `observed_numbers` | per-turn numbers the tools returned; None vs [] distinction; truncated ⇒ None | EXISTS — driven to build the evidence for each seeded case / recorded turn |
| claim extraction (provenance) | delfin/agent/verify_guard_sources.py:203 `_claims_in_answer` | the figures the quantity guard judges, as written | EXISTS (hedge-skipping, does NOT strip code blocks) — **not** reused for the denominator; the benchmark counts with `_strip_non_claim_regions` + `_QUANTITY_PATTERNS` + `_is_hedged`, same as the scanner |
| Wilson interval | delfin/agent/benchmark.py:2343 `wilson_interval` | Wilson score interval for a binomial proportion | EXISTS — reused for precision/recall/per-class intervals (same as bench_ab.py:105, bench_office_rate.py:222) |
| benchmark stats shape | delfin/agent/critic_bench/scoring.py:79 `score_predictions` | precision/recall/false-alarm scoring for critic bench | read as shape precedent; not reused (this task measures one binary flag per case with Wilson CIs and the checker is the real `_scan_claim_grounding`) |
| bench verb bodies | delfin/agent/cli_bench.py:30 `cmd_bench` | dispatch for bench run/list/audit/latest/compare/gate/set-baseline/nightly/history/trend/diff/schedule/ab | EXISTS — one new leaf subparser with its own `func` added; `cmd_bench` itself (row 391, zero slack) is NOT grown |
| bench parser block in cli.py | delfin/agent/cli.py:6265–6685 (inside `build_parser`, 5971–8148) | all bench subparsers | EXISTS — must be MOVED out because cli.py row 8392 is at ceiling (0 slack) and adding a subparser needs ~8 lines |
| parser extraction pattern | delfin/agent/cli_swarm.py:132 `configure_parser`, delfin/agent/cli_checkpoints.py:24 `configure_parser` | cli.py hands its subparser to a module that adds subcommands | EXISTS — reused (same pattern for `bench`) |
| size ratchet | tests/fixtures/module_size_budget.txt:9 module cli.py 8392, :45 function build_parser 2198, :56 function cli_bench.py::cmd_bench 391 | rows for cli.py / build_parser / cmd_bench | EXISTS — cli.py and build_parser rows lowered after the move; cmd_bench row unchanged |
| standalone measurement entry | delfin/agent/bench_office_rate.py:278 `add_arguments`, :300 `run`, :393 `main` | `python -m` measurement command with add_arguments/run/main | EXISTS (pattern only; explicitly says NOT a bench verb) — `grounding_bench.py` mirrors `add_arguments`/`run`/`main` and IS wired as `bench grounding` |
| recorded-session store | delfin/agent/session_audit.py:706 `discover` | classifies `.jsonl` stores by first record (`type`→events) and session `.json` | EXISTS — live reader reuses the event-log shape; `session_store` `.json` holds only user/assistant text (engine.py:5962), no tool outputs |
| session event log | delfin/agent/service/eventlog.py:72 `read_events`, delfin/agent/service/protocol.py:614 `DURABLE_EVENTS` | `<sid>.jsonl` with session.info / user.message / tool.ended{output,meta} / text.ended{text} / turn.ended | EXISTS — the live reader reads these files, no new session format |
| hpc guard moved commands | delfin/hpc_guard.py:223 `MOVED_COMMANDS` | `cmd_bench` moves onto a compute node | EXISTS — the new grounding verb has its own `func` and stays light (reads files only); no change |

## Task parts: EXISTS / PARTIAL / MISSING

| task part | status | reason |
|---|---|---|
| (a) seeded transcript set (≥60, 7 fixed classes, labels first) | **MISSING** | no seeded claim-grounding set anywhere: `git grep -i grounding_bench\|flagged rate` hits none; `tests/fixtures/*` has no claim-grounding corpus |
| (b) measurement command `delfin/agent/grounding_bench.py` + CLI caller under bench verbs, precision/recall/per-class confusion + Wilson | **MISSING** (pieces exist: `_scan_claim_grounding`, `wilson_interval`) | no module, no `bench grounding` verb |
| (c) live rate over recorded sessions by path, per model | **MISSING** (reader pieces exist: eventlog/session_audit) | nothing computes flagged share per model |
| checker change | **OUT OF SCOPE** | task: no checker change; misclassifications go to PR.md ranked list |
| bench parser block extraction | **PARTIAL** (pattern exists: cli_swarm/cli_checkpoints `configure_parser`) | bench subparsers still inline in `build_parser` at the module row ceiling |
