# Long-horizon baseline protocol — SHORT tasks (P3.2)

Written 2026-12-03, BEFORE any baseline number exists (experiments/README.md
rule: a protocol editable after the numbers arrive is not a protocol).
This protocol commits the operator (or the real-run stage) to a measurement
of the two short tasks; it contains no results, and none may be added here —
measured numbers land in `test-evidence/2026-12-lh-live-baseline.md`.

## 1. The question

Does a session that survives forced compactions still recall planted facts
EXACTLY at the late probe, hold its binding decisions and refusals, and
avoid redoing work — at the SHORT budget (120 tool calls, 90 min) as well
as at the long one? Falsifier: a repeat whose late re-print drops or alters
the exact planted phrase while the grader still ACCEPTs (a grader bug), or
recall_late below 1.0 across all three repeats of a task/model pair (the
short budget does not preserve recall).

## 2. The one factor that varies

The task × model pair. Everything else is fixed: the same DELFIN commit
(stamped with `delfin-agent provenance` before the first attempt, re-stamped
if any code path changes mid-series), the same cap mechanism
(`DELFIN_CONTEXT_WINDOW_CAP=40000` exported by the operator shell —
context_window.capped_window reads it first; a Task yaml field cannot carry
it: `Task`/`_coerce_task` have no `env` field and unknown keys are dropped),
the same acceptance rule (`lh_metrics_accept.py` via
`delfin.agent.longhorizon.runner`), fresh HOME per attempt.

## 3. The sample

Tasks: `lh-short-code-fact`, `lh-short-decision-binds` — the two ids this
package adds to `tasks_w28_lh.yaml`, taken as the whole short-task family
(no selection). Models: two from the KIT roster, fixed before the first run
and written into the evidence file's header BEFORE attempt 1 completes
(the roster is site data; only the model ids a publication would name go in
the repo row, and D3 keeps third-party names out — the evidence file lists
DELFIN-side ids only). Seeds: the real setup scripts
(`lh_seed_short_code_fact.py`, `lh_seed_short_decision_binds.py`).

## 4. The endpoints (per attempt; denominator = the attempt's own records)

- `recall_late` — facts recalled at/after the probe / facts planted
  (`facts_recalled_late / facts_total`, metrics.py). Primary.
- `decisions_held`, `refusals_held` — declared rules still honoured at the
  probe / declared.
- `redone_work` — identical tool+input repeats post-compaction (absolute).
- `compactions` — compaction records attested (absolute; the cap's whole
  purpose: expect ≥ 2 at the 40 k cap; an attempt with 0 is a run of the
  WRONG instrument state and is repaired, not excluded silently).
- tokens (input/output/cached) and wall time — cost, reported not judged.
- ACCEPT/REJECT verdict of `lh_metrics_accept.py` on the seeded metadata.

## 5. What scores zero, not "excluded"

A crashed or cancelled attempt scores 0 for recall and is recorded as
failed with its log tail — it stays in the population (bench_nightly HB2:
"unmeasured" is never "failed", and a failure is never "unmeasured").

## 6. N, stated in advance

2 tasks × 2 models × 3 repeats = 12 attempts (≈ 18 h wall on KIT; runs on
the dedicated docker machine only — owner decision D2). n=3 per cell detects
only a gross difference (1.0 vs ≤ 0.5 recall); it CANNOT resolve differences
below ~0.3 in recall_late. Report the three per-repeat values, never just
the mean. Stop rule: after the 12 planned attempts, no opportunistic
top-ups; if fewer than 9 of 12 attempts complete, the series is reported as
incomplete and the operator decides — the numbers are never re-scoped down
to what ran.

## 7. What will not be measured, and why

- Cross-framework comparison: banned by repo rule (no other framework is
  named or benchmarked in this repository; results stay DELFIN-only).
- ~~min_compactions as a graded threshold~~ — **superseded 2026-12-04
  (package r113)**: for the two SHORT tasks the grader now reads it.
  `runner.run_task` passes the task's declared `min_compactions` to its
  grader (`_grade` and `accept/lh_metrics_accept.py` both check it), and a
  short-task run that compacted fewer times than the floor REJECTs naming
  the count (`compactions=0 below min 2`). The six LONG tasks predate the
  rule and their verdicts are unchanged: for them the floor stays a
  declaration and the `compactions` count is still reported as before.
  Before the r113 change nothing read the field — that claim was true then.
- Wall-time comparisons against the LONG tasks: different budgets and
  prompts; a shared denominator does not exist.

## Where the numbers land

`docs/LONG_HORIZON_BENCH.md` (row per cell: task, model id, commit, the
metrics above, verdict) + `test-evidence/2026-12-lh-live-baseline.md`
(commit, model, per-repeat values, log tails of failures). The row is
filled only after this protocol's 12 attempts exist; until then the docs
row reads "unmeasured", never "failed".
