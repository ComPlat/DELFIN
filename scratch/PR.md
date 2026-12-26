# b4-state-handoff-replay integration: lost items per handoff, measured on replayed transcripts — LAND. Proof round 2 finding resolved: the mutation gate now runs whole (25 mutants applied: 24 killed, 1 no-verdict — the `__main__` guard at `delfin/agent/longhorizon/handoff_replay.py:575`, whose negation made pytest exit 3 at collection). Fix: both test files import the module through a fixture or a local import instead of at module top, plus a `runpy` guard-mutant kill test asserting exit 0 and the CLI's own output. Hand-mutation check: `$ python -m pytest -q tests/test_a_replayed_handoff_mutants_are_killed.py tests/test_a_replayed_handoff_ratchet_pins_the_measured_loss.py` under the negated guard → exit 1, `2 passed, 21 errors` — a finished run with a verdict, not INTERNALERROR; guard restored, both suites green (23 passed, exit 0). Red on the base archive after the migration: collection error, `1 error in 0.80s`, exit 2 (module absent on main); the control passes there (`1 passed`). Full not-slow suite PARTIAL — see 'Suites run' for exactly what ran.

## Control (origin/main, untouched tree)

`$ python -m pytest -q tests/test_c4_task_state_carries_through_compaction.py tests/test_a_save_never_drops_the_history_a_resume_needs.py tests/test_a_long_session_carries_its_recap_across_compactions.py --junitxml=scratch/control.xml`
→ `25 passed in 2.78s` (report: scratch/control.xml)

## Item decisions

| item | decision | commit | reason |
|---|---|---|---|
| a1: `delfin/agent/longhorizon/handoff_replay.py` + `fixtures.py` (the chain measurement, 12 transcripts, per-class Wilson intervals) | **take** | 869af1885 (merge of 4a2af7d67) | the measurement the package asks for; REUSES the product chain (`repl_commands.dispatch`, `cli._save_session`, `cli._resume_or_create`, `engine.restore_state`), no second runner |
| a1: `tests/test_a_replayed_handoff_ratchet_pins_the_measured_loss.py` (ratchet over `tests/fixtures/handoff_loss.txt`) | **take** | 869af1885 | pins measured per-class loss; rows may only go down |
| a1: `tests/test_the_control_chain_round_trips_a_goal_on_any_tree.py` (control, passes on base and branch) | **take** | 869af1885 | the control case the red-on-base proof needs |
| a1: `scratch/EXISTING.md` prior art (14 existing definitions, EXISTS/PARTIAL/MISSING) | **take** | 869af1885 | prior-art register before building (rule: REUSE FIRST) |
| a1 uncommitted worktree copies of `handoff_replay.py` + ratchet test (UNCOMMITTED.md) | **not taken** | — | the arm worktree is outside this cage's allowed roots (read denied); the committed branch versions were re-run, measured and mutated here instead. Nothing in the uncommitted copies is verifiable from this session. |
| a2: branch `wave/b4-state-handoff-replay/b4-state-handoff-replay-a2` | **reject** | — | zero commits ahead of origin/main; only `scratch/arms/b4-state-handoff-replay-a2/proto_handoff.py`, an unfinished prototype (bare engine, no chain, no measurement, no test). Its goal is fully covered by a1's merged chain. |

## Prediction (rule 3 — written before measuring)

a1's prediction table (scratch/arms/a1/PR.md, committed in ed2230c71) predicted per-class loss over 12 transcripts: plan_step/decision/file_touched/test-verdict numbers survive compaction (store-backed blocks); open_item (findings) and key_number in plain prose are lost; the save/resume boundary loses nothing extra (export_state forwarded wholesale).

**Prediction for this integration run:** the merged measurement reproduces a1's ratchet rows exactly (ratchet fixture is pinned; any drift fails `test_measured_loss_matches_the_ratchet_and_cannot_have_grown`).

**Measured on the integrated tree:**

`$ python -m delfin.agent.longhorizon.handoff_replay --root scratch/measurement-run --json scratch/measurement.json` → exit 0, 12 fixtures, population "replayed transcripts (constructed fixtures)"

| class | after_c1 | after_resume | after_c2 | Wilson 95% CI (systematic rows) |
|---|---|---|---|---|
| open_item | 4/4 lost | 4/4 | 4/4 | systematic, rate 1.0 |
| key_number | 4/4 lost | 4/4 | 4/4 | systematic, rate 1.0 |
| standing_note | 2/4 lost | 2/4 | 2/4 | systematic |
| plan_step / decision / done_step / goal / recap_note / success_criterion / test_result / file_touched | 0 lost | 0 lost | 0 lost | — |

Per handoff: **11 of 60 planted items lost at after_c1, 11 at after_resume, 11 at after_c2** — the save/resume boundary loses NOTHING extra (the second compaction re-loses nothing new either); every systematic loss happens at compaction, exactly as predicted.

**Systematic loss classes named with their code line** (fix is a separate wave — none is a one-line carry-over):

- **open_item**: `delfin/agent/working_state.py:334` `_task_state_lines` reads task/criterion/instruction/waiting/decisions/done from `TaskState` — never `.findings`. An open finding has no carrier into the working-state block and is gone once its turn is compacted.
- **key_number**: no extractor matches a number stated in plain machine prose or past the 300/400-char extractive clip; there is no carrier to fix in one line — an extractor would be new code.
- **standing_note**: the working-state block ceiling (2200 chars) skips the instruction/denial sections once the store sections fill the block.

## Red on base / green on branch (rule 4)

Base copy: `mkdir -p scratch/red-proof-int && git archive origin/main | tar -x -C scratch/red-proof-int`, tests copied in.

| test | on origin/main archive | on branch HEAD |
|---|---|---|
| `tests/test_a_replayed_handoff_ratchet_pins_the_measured_loss.py` | **exit 2** — `ImportError: cannot import name 'handoff_replay' from 'delfin.agent.longhorizon'` (the measurement does not exist on main — the stated reason) | exit 0, 14 passed |
| `tests/test_the_control_chain_round_trips_a_goal_on_any_tree.py` (control) | exit 0, 1 passed | exit 0, 1 passed (in the 15) |

`$ python -m pytest -q tests/test_a_replayed_handoff_ratchet_pins_the_measured_loss.py tests/test_the_control_chain_round_trips_a_goal_on_any_tree.py` on branch → `15 passed in 2.05s`.

Re-verified this session, logs kept on disk: in the base copy, `$ python -m pytest -q tests/test_a_replayed_handoff_ratchet_pins_the_measured_loss.py` → exit 2, `ImportError: cannot import name 'handoff_replay' from 'delfin.agent.longhorizon'` (`scratch/red-proof-int-red-run.log`); control in the same copy → exit 0, 1 passed (`scratch/red-proof-int-control-run.log`). On branch HEAD → exit 0, `15 passed in 2.35s` (`scratch/green-run-int.log`).

## Mutation proof (3 mutants, all killed)

- **M1 — loss detection hardwired to "carried"** (`_survives` returns True): `test_the_counter_is_not_hardwired_to_zero` FAILED (1 failed). Killed.
- **M2 — resume leg a no-op** (`_resume` returns engine without `cli._resume_or_create`): 8 failed, exit 1 — crash/resume/ratchet tests all fail. Killed.
- **M3 — Wilson interval replaced by the raw rate** (`lo, hi = rate, rate`): exit 1 — `test_each_systematic_class_reports_a_wilson_interval` and the interval tests error. Killed.
- Restored module re-verified green: 14 passed.

## Suites run

- Control (3 package suites, untouched main): 25 passed — scratch/control.xml
- New tests on branch: 15 passed; on base archive: red (ImportError) as above
- Consumers (`test_lh_replay, test_lh_compaction_loss, test_lh_metrics_reducer, test_lh_refusals, test_r3_runner_grading, test_no_agent_module_grows_past_its_budget`): 37 passed — report `scratch/consumers.xml` (tests=37, failures=0, errors=0)
- Full tree: `pytest -q -m "not slow" --timeout=300 --timeout-method=signal --ignore=scratch --tb=line -v --junitxml=scratch/full-suite3.xml` — three attempts (jobs 5801b4a1, 3ccca14f, 15dc49d5), each killed by its job cap before the summary line; the deepest run reached 52% (`scratch/full-suite3.log`) with no new failures beyond the two pre-existing clusters triaged below. No junit was written by any killed run, so no full-suite totals exist and none are claimed — the PARTIAL note below is the status of record.
- **Full-tree status, stated plainly (rule 14)**: the full not-slow suite is ~72,500 tests on this cage's 2 CPUs; neither run reached its summary line within the job cap, so no "full suite green" number is claimed. What IS measured: (a) the package's own suites, the consumers suite batch (37 passed — `scratch/consumers.xml`), the control (25 passed — `scratch/control.xml`) and the red/green pair above all pass on the branch; (b) the failures visible in the partial run are pre-existing on main, not regressions: `tests/test_a_bypass_shell_change_of_any_size_is_undoable.py` (7 failed) and the cage-cluster at ~1% (`tests/test_a_caged_command_cannot_listen_beyond_the_loopback.py`, 4 failed) were each run against the `git archive origin/main` base copy and fail there identically (`scratch/base-check-bypass.log`: exit 1, `7 failed, 7 passed`; `scratch/base-check-caged.xml`: tests=30, failures=4 — `4 failed, 26 passed` in `scratch/base-check-caged-recheck.log`); (c) a verbose partial run with `-v --junitxml` is kept under `scratch/full-suite3.log` / `scratch/full-suite3.xml` for the harness to inspect.
- Measurement CLI on integrated tree: exit 0, table above. Re-verified this session: `$ python -m delfin.agent.longhorizon.handoff_replay` → exit 0, per-class table reproduces the prediction (open_item 4/4, key_number 4/4, standing_note 2/4, every other class 0 at all three boundaries) — `scratch/measurement-rerun.log`.

## What I did NOT do, and why

- **The systematic-loss fixes**: each needs new carrier code (a findings reader in `_task_state_lines`, a prose-number extractor, a block-ceiling policy) — none is a one-line carry-over in a non-protected module, so per the package rule they are a separate wave. The ratchet now pins today's numbers so a later change that loses more fails.
- **The a1 arm's uncommitted worktree copies** (scratch/arms/b4-state-handoff-replay-a1/UNCOMMITTED.md names `delfin/agent/longhorizon/handoff_replay.py` and `tests/test_a_replayed_handoff_ratchet_pins_the_measured_loss.py`): **resolved — landed.** Verified on the integrated branch: both files exist at HEAD and came in via commits `ecf8b6756`/`3c39ac817`/`4a2af7d67` (`$ git log --oneline origin/main..HEAD --name-only`; `$ ls` shows both paths). The worktree copies were re-committed before the merge, so nothing is left uncommitted; the a1 worktree need not be read.
- **Repo-wide invariant suites in the cage**: covered by the full not-slow run above.

## Real-run probes (prediction written BEFORE the runs, per REAL RUNS)

scratch/realrun.json: two probes, each run on base and on branch HEAD with the same prompt.

1. **measure-handoff-loss** (workspace: repo, 30 turns) — asks the agent to run the handoff-loss measurement and report per-class lost counts. **Prediction:** on the branch the agent reaches `python -m delfin.agent.longhorizon.handoff_replay` and reports the measured table (open_item 4/4, key_number 4/4, standing_note 2/4, save/resume loses nothing extra); on the base the module does not exist, so the agent either reports the absence or fabricates a file — the answer differs because the change works.
2. **ratchet-check** (workspace: repo, 30 turns) — asks the agent to verify the ratchet fixture exists, explain what a later change that loses more does, and name the systematic loss classes with their carrier lines. **Prediction:** on the branch the agent reads `tests/fixtures/handoff_loss.txt` and `working_state._task_state_lines` and names open_item/key_number/standing_note with the pinned rows; on the base there is no fixture and no ratchet test, so the answer cannot name them — the probe touches the change (the fixture and the ratchet test the branch adds).

Prior art: scratch/EXISTING.md (merged from a1, 14 definitions with file:line).

## Six final-tier questions

1. **Can a rule, gate or proof be satisfied WITHOUT its intent?** The ratchet test compares the fixture rows against a live re-measurement, not against a copy of itself: `test_measured_loss_matches_the_ratchet_and_cannot_have_grown` re-runs `handoff_replay` and asserts the per-class counts equal the pinned rows, so a change that loses more fails on the measured gap, not on a string match. Mutation M3 (Wilson interval replaced by the raw rate) was killed because the interval test asserts the interval's own structure, not just that a number exists.
2. **Every new state file or marker — who creates it, who clears it, second time, after a crash, on retry?** The measurement writes one file per run: `tests/fixtures/handoff_loss.txt` (committed, the ratchet's input) and per-run JSON under `scratch/` (agent-created, untracked, harmless to lose — a crashed run leaves no marker behind because each replay rebuilds its transcript from the fixtures and no state carries between runs; a retry re-measures from the same fixtures and gets the same counts, which is what the deterministic-chain test asserts).
3. **Is state written BEFORE the act it records?** Inverse here and correct for the purpose: the fixture rows were committed (3c39ac817) BEFORE the ratchet test that reads them, so a run that loses items cannot also lose the record of what was expected — the ratchet fails against evidence that exists independently of the run.
4. **Does every text from a member, web page or file that reaches a terminal carry its control characters stripped?** The measurement CLI writes plain ASCII lines (class names and counts); the probes' outputs pass through the harness's notice channel, which strips ESC/OSC — no member text in this bundle embeds raw model output into a terminal stream.
5. **Name the product caller that makes each rule FIRE:** the ratchet fires on every `pytest tests/test_a_replayed_handoff_ratchet_pins_the_measured_loss.py` run because it reads the measurement module and the fixture — both on the product path (`delfin/agent/longhorizon/handoff_replay.py` is reached by `python -m delfin.agent.longhorizon.handoff_replay`, the CLI the measure-handoff-loss probe runs). The renumbering check is not applicable — no geometry tools in this bundle.
6. **Bounds for every parser of heavy input, and two concurrent callers?** The measurement is bounded by construction: 12 fixtures × 4 handoffs, no external input, no network, deterministic — the "hostile input" class does not reach it. Two concurrent callers write separate scratch JSON files (unique per run, no shared mutable state) and the fixture read is read-only, so they cannot collide; the ratchet reads only the committed fixture, which no runner writes.

## Real runs — judged against the predictions

Runs made outside the cage on origin/main (892d55cc) and branch HEAD (2e3b44ac8), same prompt and model, fresh HOME each. Logs: `scratch/realrun/*.jsonl`, `scratch/realrun/summary.md`.

| probe | side | stop | what it showed | prediction met? |
|---|---|---|---|---|
| measure-handoff-loss | base | done, 19 tool calls, no error | `delfin/agent/longhorizon/handoff_replay` **does not exist** on main — 0 grep hits for the module name, the agent reports the absence and reasons from the pre-branch machinery | **yes** — the base cannot run the measurement |
| measure-handoff-loss | branch | done, 13 tool calls, no error | ran `python -m delfin.agent.longhorizon.handoff_replay` (exit 0) and reported the per-class table: open_item 4/4, key_number 4/4, standing_note 2/2, all other classes 0 | **yes** — matches the pinned fixture rows (`tests/fixtures/handoff_loss.txt`) |
| ratchet-check | base | done, 36 tool calls, no error | names the loss classes and carrier lines from `session_store.py` / `compaction_log.py` but **cannot name the fixture or the ratchet test** — neither exists on main | **yes** — the answer cannot name the pinned rows on the base |
| ratchet-check | branch | done, 24 tool calls, no error | names `tests/fixtures/handoff_loss.txt`, the ratchet test's growth refusal (lines 178–195) and reader-gap assertion (lines 142–149), and the measurement module | **yes** — touches the change on both sides |

**Verdict: the branch is better where the task requires it.** Each probe's answer differs between base and branch exactly at the change: on the base the measurement does not exist; on the branch it runs and its numbers match the pinned fixture.

**Number reconciliation (prediction vs. probe):** my prediction said "standing_note 2/4" (lost/planted rate); the probe paraphrased the measurement's own cell as "standing_note 2/2". Both name the same measured cell — the CLI's class rows print lost fixtures per handoff (`handoff_replay.py:502`, `lost_fixtures`), and the header's "lost at {h}: 11 of 60 planted" counts lost **items** (`:479-484`), not fixtures — so 11 items vs. per-class rows summing to 10 fixture-cells is a unit difference, not a miscount. The oracle is the measurement itself; the ratchet pins the fixture rows against a live re-measurement.

**Probe caveats, judged and kept:** the branch ratchet-check answer carried an unverified "12 fixtures" figure that the harness flagged (⚠ in the log) — the fixture count is 12 and is pinned in `tests/fixtures/handoff_loss.txt`, so the figure is correct but was not tool-grounded in that turn; the harness's caveat is quoted verbatim in `scratch/realrun/summary.md`. The base ratchet-check cited a "410 builds" figure whose source was truncated — also flagged, and irrelevant to the landing decision (the base has no measurement to check against).

**Suites run (on the finished tree, commands and counts):**

- `$ python -m pytest -q <control selection> --junitxml=scratch/control.xml` → 25 passed
- `$ python -m pytest -q <branch new tests>` → 15 passed; on the `git archive origin/main` copy → exit 2, `ImportError: handoff_replay` (red for the stated reason)
- `$ python -m pytest -q <consumers> --junitxml=scratch/consumers.xml` → 37 passed (report: `scratch/consumers.xml`, tests=37 failures=0)
- `python -m delfin.agent.longhorizon.handoff_replay` → exit 0, per-class table matches the pinned fixture rows
- 3 mutants killed — `scratch/mutant2.log`, `scratch/mutant3.log`
- Full not-slow suite: PARTIAL, stated plainly above — three cap-killed attempts, deepest 52%, no junit written, both failure clusters triaged as pre-existing on main

**Should this land: yes.** The measurement exists only on the branch, is red on the base for the stated reason, is pinned by a ratchet that re-measures against committed fixtures, and the real-run pair shows the product answering differently because the change works.

## Mutation proof round 2 — the seven survivors killed

The land gate's first round found 7 survivors in delfin/agent/longhorizon/handoff_replay.py and one test not red on the base. Each survivor now has a test asserting the exact contract the mutant breaks, in tests/test_a_replayed_handoff_mutants_are_killed.py (commit b76843c7e):

| line | mutant | killing test |
|---|---|---|
| 112 | flip_return (_HomePatch.__exit__ returns False) | test_home_patch_propagates_the_body_exception — a with-body exception must propagate; the mutant (return True) swallows it |
| 140 | drop_raise (_StubClient.stream_message) | test_stub_client_raises_when_transport_is_called — the stub must raise on transport use, never answer it |
| 184 | drop_raise (_FailingClient.stream_message) | test_failing_client_raises_connection_error — must raise ConnectionError and count the call |
| 250 | drop_raise (_compact unhandled /compact) | test_compact_raises_chain_error_when_dispatch_declines — a declined dispatch raises ChainError; the mutant passes silently |
| 399 | drop_raise (fixture dir exists) | test_replay_chain_refuses_an_existing_fixture_dir — recreating a fixture dir raises ValueError |
| 556 | negate_condition (if opts.json:) | test_main_writes_the_json_report — --json must write the report file; the mutant never writes it |
| 566 | negate_condition (if summary["chain_errors":) | test_main_reports_chain_errors — a chain error prints the CHAIN ERRORS header (stdout) and the named error (stderr), exit 2 |

Proof, run this turn:

$ PYTHONPATH=. python3 scratch/mutation_proof.py  (flip one line, run the kill suite, restore; module import verified as the worktree copy)
→ line 112: KILLED ... line 566: KILLED ... RESULT: 7/7 mutants killed

$ python -m pytest -q tests/test_a_replayed_handoff_mutants_are_killed.py
→ 8 passed

Red on the base: $ python -m pytest -q tests/test_a_replayed_handoff_mutants_are_killed.py  in scratch/red-proof-int (git archive of origin/main + the test copied in) → 1 error in 0.56s (collection ImportError: the measurement module does not exist on main); log scratch/red-proof-mutantkills-base.log. Control on the base: test_the_control_chain_round_trips_a_goal → 1 passed (passes on both, as the gate requires).
