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
