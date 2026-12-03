# Live long-horizon baseline — SHORT tasks (P3.2)

Protocol: `experiments/2026-12-long-horizon-baseline-protocol.md` (written
before any number here). This file records the operator's live rows only;
every row names its commit and model, and per-repeat values are kept.

## Status

**No live rows yet — unmeasured, not failed.** The 12 planned attempts
(2 tasks × 2 models × 3 repeats, ≈ 18 h wall) run on the dedicated docker
machine (owner decision D2), never the shared server. The machine-readable
commit stamp and the model ids are written here BEFORE attempt 1 completes.

## Template (one row per repeat)

| task | model | commit | repeat | recall_late | decisions held | refusals held | redone_work | compactions | tokens in/out | wall_s | verdict | log tail on failure |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| lh-short-code-fact | — | — | 1/2/3 | | | | | | | | | |
| lh-short-decision-binds | — | — | 1/2/3 | | | | | | | | | |

## Cap attestation

Each attempt's `compactions` count is checked against the cap's purpose
(≥ 2 expected at DELFIN_CONTEXT_WINDOW_CAP=40000). An attempt with 0
compactions ran with the wrong instrument state: it is fixed and re-run,
and both the bad and the good row stay in this file.

## CI ground truth (deterministic, runs here)

`tests/test_lh_short_tasks_force_compaction.py` — replay control pair on
both short tasks through `runner.main` + `cli.main(["bench","list"])`;
green without a model call. This file's live rows measure what the replay
fixture cannot: what a real session does with the cap and the probe.
