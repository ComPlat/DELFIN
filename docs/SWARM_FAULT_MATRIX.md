# The swarm's fault matrix: what fails where, and what the tick does

The swarm runs unattended, so the expensive fault is the one nothing
notices. This table fixes, for each fault, the answer the product gives.
There are exactly three answers and a fourth is a defect:

| Answer | Meaning |
|---|---|
| **resumed** | the member is started again and goes on |
| **held** | it is parked with a named hold or an attention item, and a person is told why |
| **closed** | it fails, loudly, and nothing pretends it finished |

Two answers are defects wherever they appear: **lost** (the member is
silently not there any more) and **final** without its checks.

Every measured row names the test that measures it. `RED` means the test
fails on the base for the reason written beside it; `GREEN` is a control
that already passed, kept so a later change cannot break the row silently.

## The matrix

| Fault | Where it lands | Answer | Test | Base → branch |
|---|---|---|---|---|
| guard state file torn by a kill mid-write | the starter's own gate (`wave.held_by_mass_failure`) and `guard.held` | **held** — every model refused as `holds-unknown` | `test_the_swarm_survives_each_injected_fault.py::test_a_torn_guard_state_file_does_not_lift_the_models_hold` | RED → GREEN |
| guard state file torn by a kill mid-write | the tick's `_load` | **held** — the torn bytes are moved aside, not overwritten | `...::test_the_torn_guard_state_keeps_its_bytes_aside` | RED → GREEN |
| disk full at the moment the state is written (`ENOSPC`) | `guard.tick` | **closed** — the pass returns its own shape with `held` naming the reason; it neither escapes nor reports a clean pass | `...::test_a_full_disk_on_the_state_write_closes_the_pass_and_says_why` | RED → GREEN |
| a tick restarted mid-pass (a second pass while one runs) | `guard.tick`'s `_flock` | **closed** — `{"busy": True}`, nothing done | `...::test_a_second_tick_while_one_runs_refuses_rather_than_doing_half_a_pass` | GREEN (control) |

## Why the torn row mattered

One torn write used to lift *every* model hold at once, because
`guard.model_holds` answered `{}` for a file it could not parse and
`held_by_mass_failure` then said "free". That is the shape of the 2026-12-01
field case, where one model answered the same HTTP 400 to 36 members and the
queue kept starting them. After the fix the state file cannot answer "empty"
for "torn": either the bytes are quarantined and their absence is recorded in
the state, or the file is unreadable and `held` refuses every model with
`holds-unknown`. Both exits are visible to a person rather than silent.

All five callers ask "is there a hold?" and read the answer for truth, so the
new kind fails closed at every one of them: `wave.py:1385` (skip the start),
`wave.py:1512`/`1527` (the resume queue), `capacity.py:576` (the caps) and
`stages.py:644` (which records the hold under its kind for the report).

`agent/state_file.py` already held this mechanism for every other state file
(`read_json_for_write`, `quarantine`, `write_json_atomic`); the guard was the
one state file that did not use it. The fix extends those helpers instead of
adding a second implementation.

## Not in this table

These faults were in scope and are **not** covered here. They are named so
the gap is readable rather than implied, and because drafting them found two
more defects that are real:

- **model endpoint 5xx / timeout / empty reply / 429** — already measured by
  `test_an_endpoint_error_never_becomes_a_final_member.py` and
  `test_the_swarm_stops_starting_members_before_the_daily_quota_is_spent.py`,
  which predate this package and pass on it.
- **member process killed mid-turn**, **worktree deleted**, **real-run cage
  unavailable**, **clock jump** — drafted, then removed rather than left
  unmeasured. Two findings survived:
  - `wave.py` runs `git worktree add -b <branch>` for a member whose worktree
    is missing. When the branch still exists — exactly the
    resume-after-deleted-worktree case — git exits 255 and the start raises.
    Reproduced directly: a second `worktree add -b` for an existing branch
    gives `fatal: a branch named '...' already exists`.
  - the plain `write_text` this package replaced in `guard._save` truncates
    before it writes, which is how the torn file in the first row is
    produced in the first place.
