# Fault matrix: what the swarm does when a fault hits, per stage

Generated from the test ids in
`tests/test_a_fault_in_one_place_does_not_lose_the_swarm_state.py` and from the
probes recorded in `scratch/MEASURED.md`. This table is the inventory of
B-N2 WP-05; it is edited by hand when a cell's test changes, because the test
name is the cell's identity.

Three outcomes are possible, and no cell may be a fourth:

* **resumed** — the stage or the tick continues the member's work by itself;
* **held** — it stops the member and raises an attention item or a hold, so a
  person or the next pass sees it;
* **failed closed** — it refuses the action and says why, changing nothing.

"Silently lost" (no mark, no event, no resume) and "final without its checks"
(a `final` mark whose gate never ran) are the two failures this matrix exists
to catch.

| fault | arm / integrator (work) | lander (bundling) | review | fix | real run | tick / guard state |
|---|---|---|---|---|---|---|
| model endpoint 5xx / 400 | **resumed** after `ERROR_RESUME_AFTER_S`, `MAX_ERROR_RESUMES` times, then **held** as `endpoint-failed` | same | same | same | n/a | **held**: `mass-failure` when two members share the normalised error |
| model timeout / empty reply | **held**: `empty`/`max_tokens` stop with no `PR.md` -> ask once, then `no-deliverable` (`held as no-deliverable`) | same | **held**: its report is `scratch/REVIEW.md` | same | n/a | **held**: model `unhealthy` after `model_unhealthy_min` |
| HTTP 429 | **held** for the reset the error names (`_quota_reset_wait_s`), not retried every 15 min | same | same | same | n/a | **held**: daily-quota hold; no new member on that provider |
| member process killed mid-turn | **resumed** — no result line -> `killed` branch resumes it | same | same | same | same | **held**: reported `ended` at `stall_ended_min` if the stage does nothing |
| disk full on a stage write | **failed closed** — the marker write raises, the pass reports it (`stage_error`) and nothing is finalized | same | same | same | same | **failed closed**: `_save` raises and `guard.loop` logs `tick failed` and continues |
| git lock held (`index.lock`) | **resumed** — `uncommitted` still reads the worktree; the dirty resume fires | same | same | same | n/a | unaffected |
| worktree deleted | **resumed** — worktree rebuilt **on its own branch** (`_worktree_back`), commits kept; before: the whole pass aborted | same | same | same | n/a | **held**: the run stays in the answer; one bad run no longer skips the others |
| real-run cage unavailable | n/a | n/a | n/a | n/a | **failed closed** — `CageUnavailable` -> `{"error": ...}`, `realrun_refused` counted, member resumed, never final | unaffected |
| guard state file corrupt | unaffected | unaffected | unaffected | unaffected | unaffected | **held** — every named model held as `state-unknown` until the holds are re-earned; envelope decided on the pass's own reading |
| tick restarted mid-pass | unaffected | unaffected | unaffected | unaffected | unaffected | **failed closed** — the second pass returns `{"busy": True}` and changes nothing |
| clock jumps backwards | **held** — a stall's age goes negative, so no stall is raised until the clock catches up (never a false "resumed") | same | same | same | same | the envelope counter still needs two readings |

## Cells with a test in this package

| cell | test |
|---|---|
| guard state corrupt, model hold survives | `test_a_corrupt_guard_state_still_holds_the_model_it_held` |
| guard state corrupt, said to a person | `test_a_corrupt_guard_state_holds_and_says_why` |
| guard state corrupt, envelope still stops | `test_a_corrupt_guard_state_does_not_reset_the_host_envelope` |
| worktree deleted, other runs still advanced | `test_a_run_whose_worktree_is_gone_does_not_stop_the_other_runs` |
| worktree deleted, rebuilt on its own branch | `test_a_run_whose_worktree_is_gone_comes_back_on_its_own_branch` |

Every other cell is measured by a probe in `scratch/` (see
`scratch/MEASURED.md`) and is pinned by an existing suite named in
`scratch/PR.md`'s suite list; it is **not** covered by a new test here. That is
the honest state of this table, not a claim that all cells are tested.

## The torn-state rows, measured cell by cell (from wave/w211/flt-a3)

These rows measure the guard-state cells through the tick's own entry
point; the base→branch column is the red/green pair each test was run for.

| Fault | Where it lands | Answer | Test | Base → branch |
|---|---|---|---|---|
| guard state file torn by a kill mid-write | the starter's own gate (`wave.held_by_mass_failure`) and `guard.held` | **held** — every model refused as `holds-unknown` | `test_the_swarm_survives_each_injected_fault.py::test_a_torn_guard_state_file_does_not_lift_the_models_hold` | RED → GREEN |
| guard state file torn by a kill mid-write | the tick's `_load` | **held** — the torn bytes are quarantined, not overwritten | `...::test_the_torn_guard_state_keeps_its_bytes_aside` | RED → GREEN |
| disk full at the moment the state is written (`ENOSPC`) | `guard.tick` | **closed** — the pass returns its own shape with `held` naming the reason; it neither escapes nor reports a clean pass | `...::test_a_full_disk_on_the_state_write_closes_the_pass_and_says_why` | RED → GREEN |
| a tick restarted mid-pass (a second pass while one runs) | `guard.tick`'s `_flock` | **closed** — `{"busy": True}`, nothing done | `...::test_a_second_tick_while_one_runs_refuses_rather_than_doing_half_a_pass` | GREEN (control) |

### Why the torn rows mattered

One torn write used to lift *every* model hold at once, because
`guard.model_holds` answered `{}` for a file it could not parse and
`held_by_mass_failure` then said "free" — the shape of the 2026-12-01 field
case, where one model answered the same HTTP 400 to 36 members and the queue
kept starting them. After the fix the state file cannot answer "empty" for
"torn": either the bytes are quarantined and their absence is recorded in
the state, or the file is unreadable and `held` refuses every model with
`holds-unknown`. Both exits are visible to a person rather than silent.
The fix routes through the state-file helpers that already existed
(`read_json_for_write`, `quarantine`, `write_json_atomic`); the guard was
the one state file that did not use them, and the fix extends those
helpers instead of adding a second implementation.
