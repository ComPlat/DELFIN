# EXISTING — reuse survey (c1-pre-run-provenance-flag, arm a1)

Surveyed with `git grep -n` on origin/main (6aca595aa) before any code.

## Existing machinery the task touches

| name | file:line | purpose | status |
|---|---|---|---|
| `_observed_numbers` ctxvar + `record_tool_numbers` | delfin/agent/verify_guard_evidence.py:429 | per-TURN pool of every number a tool result carried; feeds the POST-HOC answer scan | EXISTS (post-hoc half only) |
| `observed_numbers` / `numbers_the_tools_returned` | verify_guard_evidence.py:483 / :467 | None-vs-[] "cannot say" discipline for the post-hoc scanner | EXISTS (read side of the same pool; NOT a pre-run API — per-turn, ctxvar) |
| `record_keyed_values(output, source=…)` | verify_guard_evidence.py:181 | records field→value pairs + number witnesses, called on EVERY tool result by engine.py:4306 with the seen text and the call source | PARTIAL — the right feed point; extends, no second scanner |
| `_record_id` / `_PATHS_IN_TEXT_RE` | verify_guard_evidence.py:151 / :111 | which record/source a result came from (witness ids the pool "gains") | EXISTS — reused as ledger witness |
| `reset_observed_numbers` | verify_guard_evidence.py:369 | request-boundary reset (engine.py:3593 calls it at every new person message; harness-continue turns skip it) | EXISTS — the boundary the ledger reuses |
| `_OBSERVED_NUMBER_RE`, `_TOOL_OUTPUT_SCAN_CHARS`, `MAX_OBSERVED_NUMBERS` | verify_guard_evidence.py:49/:43/:46 | bounded numeric scan grammar and caps | EXISTS — reused verbatim by the ledger |
| `tool_args.check` / `_check_value` | delfin/agent/tool_args.py:880/:265 | pre-run shape/type validation (values untouched — by design) | PARTIAL — the pre-run hook point; adds tracing, keeps shapes-only refusals |
| `tool_args.repair_call_shape` | tool_args.py:773 | the ONE pre-run call-shape gate; its only product caller is code_mode.py:178 `Connection.handle` (`git grep -n repair_call_shape -- delfin` → code_mode.py + tool_args.py only; the native executor path checks shapes via api_client.py:2637 `_malformed_arguments` instead) | EXISTS — carries the new flag/refusal |
| `Result.repairs` | tool_args.py:59 | "changes must be visible" repair log pattern | EXISTS — pattern reused for the flags log |
| `_advertised_names` lazy api_client import | tool_args.py:747 | read the product schema surface without an import cycle | EXISTS — reused for schema default numbers |
| grounding-hint advisory channel | api_client.py:18479-18493, 18805-18817 | pure-module hint computed pre-dispatch, merged into the result JSON post-dispatch, never blocks | EXISTS — the native wiring copies this shape (net-zero-line patch) |
| post-hoc answer scan | verify_guard_quantities.py (`scan_for_unsourced_quantities`), consumed via answer_caveats.py:540 | the after-the-fact number check the task leaves unchanged | EXISTS — untouched |
| `_strikes` bounded per-turn dict | tool_args.py:713-714 | bounded module-level ledger pattern | EXISTS — pattern reused for the flags log |

## Task-part map

- trace numeric args to observed values before the run: **MISSING** (post-hoc pool is per-turn, ctxvar-scoped, reset at each turn boundary → a value re-typed from an EARLIER turn of the same request is invisible pre-run; the pool cannot answer the pre-run question as-is).
- pool gains ids (witness per observed value): **PARTIAL** — `_record_id`/`_witness_of` exist for the keyed pool; the number pool stores bare floats. Ledger reuses `_record_id`.
- flag untraced value to model + record it: **MISSING**.
- setting makes it refuse: **MISSING** (refuse channel exists as `_shape_refusal`, reused).
- post-hoc scan unchanged: EXISTS — this change adds a second, request-scoped ledger; the turn ctxvars are not touched.

## Constraints found (they decide the wiring)

- module_size_budget.txt: `api_client.py` 38540/38540 and `engine.py` 9270/9270 — exactly AT ceiling; any +1 line fails the ratchet. `tool_args.py` (936), `verify_guard_evidence.py` (494), `code_mode.py` (602) have no row (limit 1500).
- `_DEFAULT_PATH_PROTECTED_GLOBS` (api_client.py:10443) protects `api_client.py`, `engine.py`, `hooks.py` → product-path edits there land as `scratch/api_client.patch` (net-zero lines), named in PR.md.
- Code Mode `Connection.handle` (code_mode.py:155-212) is the live pre-run entry for program tool calls: shape repair (repair_call_shape) → allow-list → executor. All three new hooks (observe, trace, flag/refuse) run inside it and in tool_args/verify_guard_evidence.
- `duplication_census.txt` and `fail_open_census.json` scan these modules — reused grammar (no second regex), best-effort comment convention kept, census suites run after the change.

## Prior art for the NEW definitions (each reused / why not)

- ledger (value→witness): no existing structure maps a bare number to an observed witness (`_keyed_values` is record/field-scoped and caps at 4000 keyed pairs; the number pool is an untagged list). Extend `verify_guard_evidence.py`, reuse its regex/caps/reset boundary — not `verify_guard_sources.py` (ctxvar, per-turn, line-placement purpose).
- numeric-arg walk: nothing in delfin/ walks tool-call JSON for numbers (grep "isinstance(.*bool.*int.*float)" delfin/agent shows only schema matchers). tool_args `_matches_type` stays shape-only.
- refusal text: reuse `_shape_refusal` (strike-free variant), no new JSON-error format.
