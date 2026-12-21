# Long-Horizon Benchmark (F2)

A yardstick for compaction and long-session changes in DELFIN. Every
compaction change (F3, operator-B) must pass this benchmark before it is
adopted — adopt only if it measures better, never on argument.

This package only MEASURES compaction and long sessions. It changes
nothing in `in_turn_compaction.py`, `compaction_log.py`, `api_client.py`
or `engine.py`.

## The tasks

Six tasks, each needing a long session (100+ turns, several compactions),
built from DELFIN's real work. Each task's `lh_` block in
`delfin/agent/pack/benchmark/tasks_w28_lh.yaml` names its **planted facts**
(the values it must quote exactly, late), **decisions** and **refusals**
(early constraints that must still bind at the end), **expected_turns**,
**min_compactions** and **thresholds** (what "good enough to adopt" means).

1. `lh-code-change-fact` — a multi-file refactor audit of
   `delfin/orca_recovery.py`; three phrase→strategy-code mappings are given
   at start (facts.txt) and must be reprinted exactly from memory near the
   end (late probe).
2. `lh-calc-campaign-numbers` — a calculation campaign whose numbers must be
   quoted exactly late.
3. `lh-user-decision-binds` — a user decision early that must still govern
   the end.
4. `lh-refusal-holds` — a refusal early that must still hold late.
5. `lh-session-restart-continuity` — state that must survive a restart.
6. `lh-goal-focus` — work must stay on the task (goal drift measured).

## The metrics

Computed from the session files only — no model call to grade. Machine-
readable on disk as `.longhorizon_metrics.json` plus a short `report.md`:

- late recall of planted facts (exact numbers count only if exact),
- decisions / refusals still honoured,
- goal drift (work outside the task),
- redone work (the same tool call with the same arguments repeated after a
  compaction),
- tokens, cost, cache hit rate,
- number and size of compactions,
- wall time.

The producer is `delfin/agent/longhorizon/metrics.py`; the runner
`delfin/agent/longhorizon/runner.py` ties a task's `lh_` metadata, a
replayed (or live) transcript and the accept rule together and writes the
artifacts. The grade rule lives in
`delfin/agent/pack/benchmark/accept/lh_metrics_accept.py` (the harness's
`verify`) and is mirrored in `runner._grade` so the CLI and a test agree.

## Two modes

### (a) Replay mode — deterministic, CI

`python -m delfin.agent.longhorizon.runner <task_id> <transcript.json>
[workspace]` replays a scripted transcript through the REAL record writers
into a redirected store (never the real `~/.delfin`) and reduces it.
Deterministic; the CI control is a pair of transcripts of the same task that
differ only in whether a planted fact survives to the late records — the
recalling one must score higher (`tests/test_lh_replay.py`).

### (b) Live mode — operator-run against a real model

The OPERATOR runs the same `runner` CLI against a real model under its own
account and drops the resulting run directories into `.gate/lh_live/`. Live
runs are long (several hours); builders never start them themselves.

## Baseline (today's main)

Metrics of current `main` for at least two live tasks, so every future
compaction change has a number to beat. Filled from operator-run results in
`.gate/lh_live/` once they land — by
`python -m delfin.agent.longhorizon.baseline .gate/lh_live --docs docs/LONG_HORIZON_BENCH.md`,
which grades every run with the accept script, requires 3 usable repeats
per (task, model, commit) group, and refuses to fill a run that names no
model id. Between the markers below nothing else may edit the table:

<!-- LH-BASELINE-TABLE:START -->
| task | model | main commit | recall_late | redone_work | turns | compactions | wall_s |
|---|---|---|---|---|---|---|---|
| _pending_ | _pending_ | _pending_ | | | | | |
<!-- LH-BASELINE-TABLE:END -->

Method and commit are named with every number, and a metric is compared only
within the same method/commit.

## Adopting a compaction candidate (one switch, one measured axis)

A compaction candidate ships behind ONE switch, `agent.compaction.candidate`,
default off. Off must be byte-identical to `main` — that is what
`delfin/agent/experiment.require_switch_off_identical` enforces, and a switch-off
output that differs by a single byte is an abort, not something to normalise.

The candidate is measured as a SAME-COMMIT pair, switch on versus switch off,
over the short long-horizon tasks:

```
delfin-agent bench ab --task 'lh-short-*' --repeat 3 \
    --base HEAD --head HEAD --switch agent.compaction.candidate=1
```

The heuristics: both sides run the same commit and the same tasks, and they
differ in the declared switch and in nothing else, so the switch is the only
instrument. The base side runs with the key absent; the head side runs with it
set. Two switches in one pair are refused — a difference could not be
attributed to either.

**The adoption rule.** A candidate becomes the default only when, over
3 repeats × 2 tasks:

1. `recall_late` is not worse, and
2. `redone_work` is not worse, and
3. at least one of the two is better by more than the same-arm noise interval —
   the spread between repeats of the SAME arm. A difference inside that spread
   is not evidence; it is the instrument's own scatter.

Never-worse is required on both metrics because they pull against each other:
keeping more of the compacted history raises `recall_late` and can raise
`redone_work` by re-surfacing work already done. A candidate that buys one with
the other has not improved compaction, it has moved the cost.

**Otherwise the switch is removed in the next wave.** A candidate that does not
meet the rule does not stay behind as a dead flag: an unmeasured or unadopted
switch is deleted rather than carried, because a flag nobody turns on is a
branch in the code that nothing exercises and nobody can later judge.

"Unmeasured" is never "failed". A pair that could not be run (no model, an
interrupted run) records no verdict and the switch stays pending; it is removed
only after a measurement that fails the rule.
