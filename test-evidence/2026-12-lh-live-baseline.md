# Live long-horizon baseline — SHORT tasks (P3.2)

Protocol: `experiments/2026-12-long-horizon-baseline-protocol.md` (written
before any number here). This file records the operator's live rows only;
every row names its commit and model, and per-repeat values are kept.

Baseline tree the attempts are planned against: `land/w113` at commit
77161147a plus the r113 rework (the grader whose behaviour the rows
measure). Each live row names its own commit when it runs.

## Status

**No live rows yet — the live runs are not measured, not failed.** The 12
planned attempts (2 tasks × 2 models × 3 repeats, ≈ 18 h wall) run on the
dedicated docker machine (owner decision D2), never the shared server. The
machine-readable commit stamp and the model ids are written here BEFORE
attempt 1 completes.

What this file could not verify: nothing live was measured at all — there
are no rows to attribute, so every number in the template is empty on
purpose. Only the deterministic CI replay below is a measurement at this
point.

## Template (one row per repeat)

| task | model | commit | repeat | recall_late | decisions held | refusals held | redone_work | compactions | tokens in/out | wall_s | verdict | log tail on failure |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| lh-short-code-fact | — | — | 1/2/3 | | | | | | | | | |
| lh-short-decision-binds | — | — | 1/2/3 | | | | | | | | | |

## Cap attestation

Each attempt's `compactions` count is checked against the cap's purpose
(≥ 2 expected at DELFIN_CONTEXT_WINDOW_CAP=40000). Since the r113 rework
this check is GRADED, not bookkeeping: both short tasks declare
`min_compactions: 2`, the runner grades it, and an attempt with 0
compactions is REJECTed naming the count instead of passing on recall
alone. Such an attempt still ran with the wrong instrument state: it is
fixed and re-run, and both the bad and the good row stay in this file.

## CI ground truth (deterministic, runs here)

`tests/test_lh_short_tasks_grade_what_their_prompts_ask.py` — one test per
rework item, each driving `runner.main` on a workspace seeded by the real
setup script: the graded strings are the prompt's/fixture's own text, a
prompt-faithful session ACCEPTs, a late re-read of facts.txt does NOT
count as recall, and a run with 0 compactions is rejected naming the
count. `tests/test_lh_short_tasks_force_compaction.py` adds the
budget-shaped replay control pair on both short tasks through
`runner.main` + `cli.main(["bench","list"])`; green without a model call.
This file's live rows measure what the replay fixtures cannot: what a real
session does with the cap and the probe.
