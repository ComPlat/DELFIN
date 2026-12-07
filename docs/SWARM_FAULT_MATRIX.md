# Fault matrix: what the swarm does when a fault hits, per stage

One table, and every cell says where its answer was measured. Generated from
the test ids in `tests/test_a_fault_in_one_place_does_not_lose_the_swarm_state.py`
and from the tests named in its cells; it is edited by hand when a cell's test
changes, because the test name is the cell's identity.

Three outcomes are possible, and no cell may be a fourth:

* **resumed** — the stage or the tick continues the member's work by itself;
* **held** — it stops the member and raises an attention item or a hold, so a
  person or the next pass sees it;
* **failed closed** — it refuses the action and says why, changing nothing.

"Silently lost" (no mark, no event, no resume) and "final without its checks"
(a `final` mark whose gate never ran) are the two failures this matrix exists
to catch.

**Not measured** means exactly that: nobody has driven the fault through the
product and recorded the answer. A cell is never *not measured* because the
answer is unknown to the reader — the row says so only when no run exists.

| fault | arm / integrator (work) | lander (bundling) | review | fix | real run | tick / guard state |
|---|---|---|---|---|---|---|
| model endpoint 5xx / 400 | **resumed** after `ERROR_RESUME_AFTER_S`, `MAX_ERROR_RESUMES` times, then **held** as `endpoint-failed` — `test_an_expired_error_member_is_held_not_final`, `test_a_plain_endpoint_error_still_gets_its_error_resume` | same | same | same | n/a | **held**: `mass-failure` when two members share the normalised error — `test_two_same_errors_give_one_mass_failure_event_and_a_hold` |
| model timeout / empty reply | **held**: `empty`/`max_tokens` stop with no `PR.md` -> ask once, then `no-deliverable` — `test_a_reviewer_that_ends_empty_without_its_report_is_resumed_then_held` | same | **held**: its report is `scratch/REVIEW.md` (**not measured**) | same | n/a | **held**: model `unhealthy` after `model_unhealthy_min` — `test_a_model_that_never_answers_becomes_unhealthy` |
| HTTP 429 | **held** for the reset the error names (`_quota_reset_wait_s`), not retried every 15 min — `test_a_quota_error_that_names_its_reset_waits_for_the_reset` | same | same | same | n/a | **held** for the reset it names; a new member is refused at the reserve — `test_a_quota_error_that_names_its_reset_waits_for_the_reset` (tick) and `test_the_swarm_stops_starting_members_before_the_daily_quota_is_spent` (start) |
| member process killed mid-turn | **resumed** — no result line -> `killed` branch resumes it — `test_a_member_that_died_before_its_first_turn_is_started_again_once`, `test_a_member_killed_during_its_first_turn_is_still_an_outside_kill` | same | same | same | same | **held**: named as an `ended` stall at `stall_ended_min` when the stage does nothing — `test_a_member_killed_mid_turn_is_named_instead_of_lost` |
| disk full on a stage write | **failed closed** — the marker write raises, the pass reports it (`stage_error`) and nothing is finalized (**not measured** through the pass: the guard's half below is) | same | same | same | same | **failed closed**: the pass answers `held` naming the write, tells a person through the attention inbox, and the loop logs WHY — `test_a_full_disk_on_the_state_write_is_told_to_a_person`, `test_the_loop_logs_why_a_tick_was_held` |
| git lock held (`index.lock`) | **resumed** — `uncommitted` reads the worktree with `git status --porcelain`, which takes no index lock (**not measured** through the pass: measured by reading, and a fixture that plants the lock is refused by this repository's write gate, so no test drives it) | same | same | same | n/a | unaffected (**not measured**) |
| worktree deleted | **resumed** — worktree rebuilt **on its own branch** (`_worktree_back`), commits kept; before: the whole pass aborted — `test_a_run_whose_worktree_is_gone_comes_back_on_its_own_branch` | same | same | same | n/a | **held**: the run stays in the answer; one bad run no longer skips the others — `test_a_run_whose_worktree_is_gone_does_not_stop_the_other_runs` |
| real-run cage unavailable | n/a | n/a | n/a | n/a | **failed closed** — `CageUnavailable` -> `{"error": ...}`, `realrun_refused` counted, member resumed, never final — `test_a_cage_lost_mid_duty_is_reported_as_the_cage` (the land gate's own cage) | unaffected (**not measured**) |
| guard state file torn (unparseable) | unaffected (**not measured**) | unaffected (**not measured**) | unaffected (**not measured**) | unaffected (**not measured**) | unaffected (**not measured**) | **held** — every named model refused as `holds-unknown` (the kind code value in `guard.HOLD_UNKNOWN`), the bytes quarantined, the envelope decided on the pass's own reading — `test_a_corrupt_guard_state_still_holds_the_model_it_held`, `test_the_torn_guard_state_keeps_its_bytes_aside`, `test_a_corrupt_guard_state_holds_and_says_why`, `test_a_corrupt_guard_state_does_not_reset_the_host_envelope` |
| guard state torn and no hold ever re-earned | unaffected | unaffected | unaffected | unaffected | unaffected | **held, then released** — the marker is stamped and lapses after `MASS_FAILURE_WINDOW_S`, a person can end it sooner with `swarm wave clear-stop`, and neither path may refuse for ever — `test_a_torn_state_with_no_holds_gives_the_swarm_back`, `test_a_lapsed_torn_state_does_not_stop_a_host_inside_its_envelope`, `test_clear_stop_lifts_the_torn_state_marker` |
| tick restarted mid-pass | unaffected | unaffected | unaffected | unaffected | unaffected | **failed closed** — the second pass returns `{"busy": True}` and changes nothing — `test_a_second_tick_while_one_runs_refuses_rather_than_doing_half_a_pass` |
| a non-write `OSError` inside the pass | unaffected | unaffected | unaffected | unaffected | unaffected | **failed closed** — it reaches `guard.loop`'s `tick failed:` line with its own class and message, instead of being answered as a state write that never failed — `test_an_oserror_that_is_not_the_state_write_reaches_the_loop` |
| clock jumps backwards | (**not measured** anywhere) the intent is **held**: a stall's age goes negative, so no stall is raised until the clock catches up, never a false "resumed" | — | — | — | — | the envelope counter still needs two readings (**not measured**) |

## Where each answer was measured

| cell | test |
|---|---|
| guard state torn, the hold survives | `test_a_corrupt_guard_state_still_holds_the_model_it_held` |
| guard state torn, said to a person | `test_a_corrupt_guard_state_holds_and_says_why` |
| guard state torn, envelope still stops | `test_a_corrupt_guard_state_does_not_reset_the_host_envelope` |
| guard state torn, bytes kept | `test_the_torn_guard_state_keeps_its_bytes_aside` |
| guard state torn with no holds, the swarm comes back | `test_a_torn_state_with_no_holds_gives_the_swarm_back` |
| guard state torn and lapsed, no false stop | `test_a_lapsed_torn_state_does_not_stop_a_host_inside_its_envelope` |
| guard state torn, a person lifts it | `test_clear_stop_lifts_the_torn_state_marker` |
| disk full on the state write, told to a person | `test_a_full_disk_on_the_state_write_is_told_to_a_person` |
| disk full, the loop says why | `test_the_loop_logs_why_a_tick_was_held` |
| a non-write `OSError` is not a state write | `test_an_oserror_that_is_not_the_state_write_reaches_the_loop` |
| tick restarted mid-pass | `test_a_second_tick_while_one_runs_refuses_rather_than_doing_half_a_pass` |
| member killed mid-turn is named | `test_a_member_killed_mid_turn_is_named_instead_of_lost` |
| worktree deleted, other runs still advanced | `test_a_run_whose_worktree_is_gone_does_not_stop_the_other_runs` |
| worktree deleted, rebuilt on its own branch | `test_a_run_whose_worktree_is_gone_comes_back_on_its_own_branch` |

All but one live in
`tests/test_a_fault_in_one_place_does_not_lose_the_swarm_state.py`; the
endpoint, quota, empty-ending and cage rows name the suites that already
proved them, cited rather than copied.

## Why the torn rows mattered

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

## Why the marker needed an exit

Failing closed is right, and a fail-closed state that nothing can leave is a
deadlock. The marker was dropped only when `_holds` had re-earned a hold from
the members' logs, and holds are earned by FAILING members — so while the
marker stood, no member started, no member failed, and no hold was ever
re-earned. Measured 2026-12-07: torn `{"model_holds": {}}`, five ticks, every
model refused the whole time, not one member running, and every later tick
with an envelope breach counted as a second strike and stopped the swarm.

The marker now carries `holds_unknown_since` (`guard._torn_since`,
`guard._torn_stands`) and lapses after `MASS_FAILURE_WINDOW_S` — the longest a
hold of any kind may stand — so its refusal is bounded by the same window its
own holds would be. Three exits, in order of preference: the members re-earn a
hold from their own logs (unchanged), a person runs
`delfin-agent swarm wave clear-stop` (`guard.clear_stop`), or the window
expires. Both lapsed paths say so in the attention inbox and name the remedy,
so a swarm that came back is never mistaken for one that was never stopped.
