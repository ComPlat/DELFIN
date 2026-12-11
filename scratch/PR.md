# A held lander is said once, and after its deadline it reaches a person

Base `origin/main` = **ea7273fad**. PR #1178's `proposal.py` is NOT on this base
(no such file in the tree), so this arm takes DO 2's `emit_attention` route; the
`proposal.proposal` branch is written and guarded, and is DR-1 below.

## Decision table

| item | decision | commit | test that shows it |
|---|---|---|---|
| DO 1 — one hold helper all four sites call | `_land_hold(run, tid, kind, key, *, findings, result)` in `delfin/agent/swarm/stages.py`. Records `land_selfcheck_held` ONLY when `(kind, key)` differs from the marker's. State in `<tid>.held`, written with `delfin.agent.state_file.write_json_atomic` (the writer `wave._write_task_list` already uses, `wave.py:1536`) | this branch's commit | `test_a_held_lander_is_said_once_over_seven_hours_of_ticks` |
| DO 1 — all four sites wired | `:1788` (duty_failing), `:2061` (not_asked), `:2306` (no_result), `:2331` (findings) call `_land_hold` instead of `wave.record` | same | the four above + `test_a_changed_findings_set_is_a_new_hold_and_is_said_again` |
| DO 2 — deadline | `agent.swarm.land_hold_deadline_h`, default **6**, `0` = off, read through `land._swarm_settings()` (`_land_hold_deadline_h`); documented in `docs/ORCHESTRATING_WAVES.md` settings table | same | `test_a_held_lander_reaches_a_person_after_its_deadline`, `test_the_person_is_told_only_after_the_deadline` |
| DO 2 — one item, once | `_land_hold_tell`: `proposal.proposal(...)` when that module exists, else `attention.emit_attention("session_state", ...)` — the kind and path `guard._attention` uses (`guard.py:363`). `escalated` stamped, so exactly once | same | `test_a_held_lander_reaches_a_person_after_its_deadline` |
| DO 3 — clean result / new HEAD / new key ends it | `_land_hold_release` called from `_self_check_hold`'s clean branch and from `_mark_final` (the one writer every final path passes); a key change releases inside `_land_hold` | same | `test_a_clean_result_for_the_head_ends_the_hold_and_removes_the_marker`, `test_a_changed_findings_set_...` |

## Prediction vs measured (prediction written first)

| # | prediction | measured |
|---|---|---|
| P1 | base records **210** held events over 210 passes | **210** — exact |
| P2 | base tells a person **0** times | **0** — exact |
| P3 | branch: **1** event, **1** item, item only after hour 6 | **1 / 1**; 0 items at 5 h 58 min, 1 at 6 h 02 min — exact |
| P4 | a changed findings set → **2** events on the branch | **2** (base: 117) — exact |
| P5 | the clean control is green on base AND branch | **green on both** — exact |

**PROOF NUMBER (replay of w275's held shape, 7 h of 2-minute ticks):**
held events **210 → 1**; time until a person is told **never → 6 h**.
Both are the assertions' own messages from the runs below, not estimates.

## RED/GREEN (both run; counts as printed)

* **Base** — `scratch/basecopy`, a `git archive ea7273fad` copy with the helper
  absent (`grep -c "_land_hold(" → 0`): **`4 failed, 1 passed in 35.60s`**.
  Failures: `210 held events for 210 passes`, `0 attention items over 7 h`,
  the deadline test, and `117 held events` on the changed-set test. The 1 pass
  is the control.
* **Branch**: **`5 passed in 34.41s`**.

The first base result was `AttributeError: module 'stages' has no attribute
'_now'` — **not** a valid RED (a missing seam is a crash, not the behaviour).
The fixture now patches `stages._now` and `stages.time.time`, so the base fails
on its numbers exactly as claimed.

The clean case is a real control: its shared half asserts only what the base
also guarantees (a clean record adds no held event), and the marker-removal half
runs only if a marker exists — which the base never writes.

## Suites run, with numbers

| suite | branch | base control |
|---|---|---|
| the package test | `5 passed in 34.41s` | `4 failed, 1 passed in 35.60s` |
| consuming suites — the **20** test files whose AST imports `delfin.agent.swarm.stages` (`scratch/stages_importers.txt`) | `1 failed, 297 passed, 1 xfailed in 237.44s` | `5 failed, 293 passed, 1 xfailed in 246.44s` |
| repo-wide invariants — `test_no_secrets_are_committed.py` plus every `*invariant*`, `*personal*`, `*unmounted*`, `*docstring*` test file (`scratch/invariant_suites.txt`) | `184 passed, 3 skipped in 116.24s` | not re-run (they scan the branch's own tree) |
| ruff, CI's gated selection `F821,F811,F601,F402,F823` | `All checks passed!` | n/a |

The single branch failure,
`test_a_run_that_stops_before_its_report_is_a_finding_not_a_crash`, is
**pre-existing and host-bound**: it fails identically on the base copy (in both
lists) with `bwrap: loopback: Failed RTM_NEWADDR` — the cage this host cannot
build. Not a regression.

## Prior art (searched before building)

| existing definition | reused or not, and why |
|---|---|
| `delfin/agent/state_file.py:143 write_json_atomic` | **reused**. The brief's `delfin/state_file.py` does not exist; this is the module, and `wave.py:1536` already imports it. |
| `delfin/agent/attention.py:527 emit_attention` | **reused**. Its kinds are closed (`ATTENTION_KINDS`, `attention.py:78`) — an invented `land_hold` raised `ValueError`, so the existing `session_state` kind is passed, the same as `guard._attention`. |
| `guard._attention` (`guard.py:360`) | **not copied** (DO 2 forbids it). It truncates and swallows errors; `_land_hold_tell` calls `emit_attention` itself and records `land_hold_tell_failed`, leaving `escalated` unstamped so the next tick retries — fail closed. |
| `land._swarm_settings()` (`land.py:58`) | **reused** for the deadline, as `_land_test_slot` reads `land_check_max_parallel` (`stages.py:2135`). |
| `wave.record` (`wave.py:2280`) | **reused**; it owns the keyword `kind`, so the payload carries the hold kind under `hold=`. |
| `rework.py` escalation floor, `lead.py` triage | surveyed; both concern verdicts and approvals, not a silent hold's deadline — not applicable. |

No second implementation of any of these was written.

## What I did NOT do, and why

* The `proposal.proposal` path is **unexercised** (module absent on this base).
* `landcheck.py` and `guard.py` untouched, as required.
* **Full `tests/` was not run** — this is that statement. What ran is named in
  the table: the 20 importers of the changed module, and the invariant /
  personal / docstring / unmounted suites.

## Decision requests

**DR-1 — `proposal.proposal` signature.** #1178 is not on main, so
`proposal.proposal(run, tid, kind=..., question=..., options=...)` is
unverified against the real definition. (a) keep the guarded import as written
(correct on both trees, shape is a guess until #1178 lands) or (b) attention
only. **Recommendation: (a)**, and re-check the signature against #1178's
definition when it merges.

## Real-run probe for the integrator

* **probe name**: `hd-held-once`
* **command**: one `delfin-agent swarm wave tick` over a COPY of one held run
  (w275 `zz-land` shape), `agent.swarm.land_hold_deadline_h` unset.
* **workspace**: a copy of that run dir under a scratch waves root.
* **expected difference**: base appends one `land_selfcheck_held` per pass and
  an empty inbox; the branch appends exactly one, writes `zz-land.held`, and
  after 6 h adds exactly one `session_state` attention item naming run, member,
  findings count and result file.

## Test configuration

No change to `conftest.py` at any depth, `pytest.ini`, `setup.cfg`, `tox.ini`,
or the pytest section of `pyproject.toml`.
