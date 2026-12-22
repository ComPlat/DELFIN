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
| a hold's cause fixed by a person | unaffected | unaffected | unaffected | unaffected | n/a | **released** — `swarm wave release-hold MODEL --reason` through the tick's own lock and writer; the release is recorded IN the store (`hold_releases`), so no tick resurrects the hold from the covered failures, and a NEWER failure re-earns it; releasing an unheld model is refused — `test_the_verb_releases_the_hold_and_the_tick_never_resurrects_it`, `test_a_release_waits_for_the_tick_and_survives_its_next_save`, `test_a_failure_newer_than_the_release_re_earns_the_hold`, `test_a_release_of_a_model_that_is_not_held_is_refused` (the hand-edit under the tick is shown to stay useless by `test_hand_editing_the_store_under_the_tick_resurrects_the_hold`) |
| model timeout / empty reply | **held**: `empty`/`max_tokens` stop with no `PR.md` -> ask once, then `no-deliverable` — `test_a_reviewer_that_ends_empty_without_its_report_is_resumed_then_held` | same | **held**: its report is `scratch/REVIEW.md` (**not measured**) | same | n/a | **held**: model `unhealthy` after `model_unhealthy_min` — `test_a_model_that_never_answers_becomes_unhealthy` |
| HTTP 429 | **held** for the reset the error names (`_quota_reset_wait_s`), not retried every 15 min — `test_a_quota_error_that_names_its_reset_waits_for_the_reset` | same | same | same | n/a | **held** for the reset it names; a new member is refused at the reserve — `test_a_quota_error_that_names_its_reset_waits_for_the_reset` (tick) and `tests/test_the_swarm_stops_starting_members_before_the_daily_quota_is_spent.py` (start) |
| member process killed mid-turn | **resumed** — no result line -> `killed` branch resumes it — `test_a_member_that_died_before_its_first_turn_is_started_again_once`, `test_a_member_killed_during_its_first_turn_is_still_an_outside_kill` | same | same | same | same | **held**: named as an `ended` stall at `stall_ended_min` when the stage does nothing — `test_a_member_killed_mid_turn_is_named_instead_of_lost` |
| disk full on a stage write | **failed closed** — the marker write raises, the pass reports it (`stage_error`) and nothing is finalized (**not measured** through the pass: the guard's half below is) | same | same | same | same | **failed closed**: the pass answers `held` naming the write, tells a person through the attention inbox, and the loop logs WHY — `test_a_full_disk_on_the_state_write_is_told_to_a_person`, `test_the_loop_logs_why_a_tick_was_held` |
| git lock held (`index.lock`) | **resumed** — `uncommitted` reads the worktree with `git status --porcelain`, which takes no index lock (**not measured** through the pass: measured by reading, and a fixture that plants the lock is refused by this repository's write gate, so no test drives it) | same | same | same | n/a | unaffected (**not measured**) |
| worktree deleted | **resumed** — worktree rebuilt **on its own branch** (`_worktree_back`), commits kept; before: the whole pass aborted — `test_a_run_whose_worktree_is_gone_comes_back_on_its_own_branch` | same | same | same | n/a | **held**: the run stays in the answer; one bad run no longer skips the others — `test_a_run_whose_worktree_is_gone_does_not_stop_the_other_runs` |
| real-run cage unavailable | n/a | n/a | n/a | n/a | **failed closed** — `CageUnavailable` -> `{"error": ...}`, `realrun_refused` counted, member resumed, never final — `test_a_cage_lost_mid_duty_is_reported_as_the_cage` (the land gate's own cage) | unaffected (**not measured**) |
| guard state file torn (unparseable) | unaffected (**not measured**) | unaffected (**not measured**) | unaffected (**not measured**) | unaffected (**not measured**) | unaffected (**not measured**) | **held** — the store is quarantined, its holds are marked lost (`holds_unknown`), every start is refused as `hold-store-unreadable`, said once per episode; the envelope counter is not reset by the loss — `test_a_damaged_hold_store_stops_the_door_and_a_healthy_one_does_not`, `test_a_store_the_tick_cannot_read_is_never_overwritten`, `test_the_tick_says_once_that_the_store_it_read_was_damaged`, `test_a_corrupt_guard_state_does_not_reset_the_host_envelope` |
| guard state torn and no hold ever re-earned | unaffected | unaffected | unaffected | unaffected | unaffected | **held, then released** — the lost-holds mark expires with the holds it stood for, and a person can end it sooner with `swarm wave clear-stop`, which keeps the holds the store does know — `test_the_lost_holds_mark_expires_with_the_holds_it_stood_for`, `test_clear_stop_lifts_the_torn_state_marker`, `test_clear_stop_keeps_the_holds_the_store_does_know` |
| tick restarted mid-pass | unaffected | unaffected | unaffected | unaffected | unaffected | **failed closed** — the second pass returns `{"busy": True}` and changes nothing — `test_a_second_tick_while_one_runs_refuses_rather_than_doing_half_a_pass` |
| a non-write `OSError` inside the pass | unaffected | unaffected | unaffected | unaffected | unaffected | **failed closed** — it reaches `guard.loop`'s `tick failed:` line with its own class and message, instead of being answered as a state write that never failed — `test_an_oserror_that_is_not_the_state_write_reaches_the_loop` |
| clock jumps backwards | (**not measured** anywhere) the intent is **held**: a stall's age goes negative, so no stall is raised until the clock catches up, never a false "resumed" | — | — | — | — | the envelope counter still needs two readings (**not measured**) |

## Where each answer was measured

| cell | test |
|---|---|
| guard state torn, envelope still stops | `test_a_corrupt_guard_state_does_not_reset_the_host_envelope` |
| guard state torn, a person lifts it | `test_clear_stop_lifts_the_torn_state_marker`, `test_clear_stop_keeps_the_holds_the_store_does_know` |
| a model hold, its cause fixed, a person lifts it | `tests/test_a_person_can_release_a_model_hold_after_fixing_its_cause.py` (verb, race, events/attention, refusal, re-earn) |
| disk full on the state write, told to a person | `test_a_full_disk_on_the_state_write_is_told_to_a_person` |
| disk full, the loop says why | `test_the_loop_logs_why_a_tick_was_held` |
| a non-write `OSError` is not a state write | `test_an_oserror_that_is_not_the_state_write_reaches_the_loop` |
| tick restarted mid-pass | `test_a_second_tick_while_one_runs_refuses_rather_than_doing_half_a_pass` |
| member killed mid-turn is named | `test_a_member_killed_mid_turn_is_named_instead_of_lost` |
| worktree deleted, other runs still advanced | `test_a_run_whose_worktree_is_gone_does_not_stop_the_other_runs` |
| worktree deleted, rebuilt on its own branch | `test_a_run_whose_worktree_is_gone_comes_back_on_its_own_branch` |

These live in
`tests/test_a_fault_in_one_place_does_not_lose_the_swarm_state.py`; the
endpoint, quota, empty-ending, cage and hold-store rows name the suites that
already proved them (the hold store's in
`tests/test_a_foundation_fail_open_refuses_and_the_healthy_path_still_holds.py`),
cited rather than copied.

## Why the torn rows mattered

One torn write used to lift *every* model hold at once, because
`guard.model_holds` answered `{}` for a file it could not parse and
`held_by_mass_failure` then said "free" — the shape of the 2026-12-01 field
case, where one model answered the same HTTP 400 to 36 members and the queue
kept starting them. The guard now reads its store through the state-file
helpers (`read_json_for_write`, `quarantine`; `_save` through
`write_json_atomic`), marks the lost holds in the store itself
(`guard._lost_holds`) and lets that mark expire with the holds it stood for
(`guard._lost_holds_expired`). This bundle adds three things on top of that
one mechanism: the envelope counter is not reset by a damaged store, the
`clear-stop` command the notice names ends the mark, and a state write that
cannot happen is a held pass told to a person (`guard._CannotRecord`) rather
than an exception out of `tick`.
