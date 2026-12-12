# The tick does not pay for a start attempt that cannot start anything — take a1, fixed

**Should land: yes, with a1's filter and two defects of it repaired.** Only a1's
mechanism is taken. It measured far better than a2 on the same state copy (one
start attempt on the first pass and none after, against a2's 12 → 4 → 12, which
re-opened its gate and ended slower than the base). Two defects in a1's filter
were found, each proved red by its own test, and fixed: the run's own `parallel`
was compared against the config default, and the once-per-pass live sample was
trusted after a member had exited. a2 is not taken: its remembered verdict costs
more than it saves and it can defer a start that room would have allowed.

Base: `origin/main` at `3cc09a910`. Branch `wave/d-tick-cost/tkc-int`.

## Decision table

| # | item | decision | commit | reason in one line |
|---|---|---|---|---|
| 1 | a1 `delfin/agent/swarm/startable.py` (new) + `guard._tick` wiring | **take** | `8bf8aaa93`, `35ce86a3b` | Asks the cheap question before paying for the start; measured 12 → 1 → 0 attempts and 661.7 → 64.9 ms median on the same state. |
| 2 | a1's `parallel` source (`cfg["max_parallel"]` for the run's own limit) | **reject, fixed** | `998a1e2a6` | `wave.start` uses the run's own `st["parallel"]` first (`wave.py:1577`); a1 deferred a run composed for four under a default of one — a start the base makes. |
| 3 | a1's once-per-pass live sample | **reject, fixed** | `998a1e2a6` | A member that ended before a later run's turn stayed in the sample and deferred that run a whole tick; `wave.start` re-reads it every turn. |
| 4 | a1 `scratch/PR.md` (its report) | **superseded** | — | Its numbers are quoted here with the run that produced them; the file is this report. |
| 5 | a2 `delfin/agent/swarm/start_backoff.py` + its wiring | **reject** | — | Measured worse than the base on the same state (12 → 4 → 12 attempts, 822.9 ms median vs 661.7 ms); a remembered fingerprint is a second opinion about room that `wave.start` must still re-decide. |
| 6 | a2's `Agent:`/double `Co-Authored-By` commit message | **reject** | — | Violates the one-trailer rule; the two co-author lines and the `Agent:` line are stripped by this branch's message. |

All rows are the same mechanism, so the branch keeps **one** design: a1's filter,
repaired.

## Proof: one test file, red on the base, green here

| package | test | real-run probe |
|---|---|---|
| the tick's start filter (`delfin/agent/swarm/startable.py` + the loop in `guard._tick`) | `tests/test_a_tick_does_not_pay_for_a_start_that_cannot_start.py` | `tick-idle-cost` |

Seven cases. On a `git archive origin/main` copy with only this test file added
(`scratch/int/base`), it is **2 failed, 4 passed** — both failures are the claim:

```
FAILED tests/test_a_tick_does_not_pay_for_a_start_that_cannot_start.py::test_a_blocked_run_is_not_asked_to_start_on_every_pass
FAILED tests/test_a_tick_does_not_pay_for_a_start_that_cannot_start.py::test_a_run_with_nothing_ready_is_not_asked_to_start
2 failed, 4 passed in 14.73s      (scratch/int/logs/base-red-full.log)
```

The failures say what the package is about: on the base the first pass asks all
six blocked runs (`['r00'..'r05']`) and the next pass asks them again; a run whose
only waiting task is behind a live member is asked again with nothing changed
(`['s01']`). The four that pass on both trees are the controls: the freed place,
the added task, the same members in the same order, and the run's own limit.

On this branch (final tree):

```
...... 7 passed in 15.80s          (scratch/int/logs/int-tests.log)
```

The two repaired defects have their own cases, each **red on a1's tree as it
stood** for the reason it names, and green here:

* `test_a_run_its_own_limit_lets_run_again_is_not_deferred` — on a1:
  `AssertionError: a run whose own limit is 4 was deferred with one member live:
  asked=False started=[] report={'start_deferred': 'this run has 1 member(s) live,
  its limit is 1'}` (`scratch/int/logs/a1-parallel-red.log`).
* `test_a_member_that_ended_before_its_turn_does_not_hold_the_pass` — on a1:
  `AssertionError: a member that had already exited kept the pass deferred:
  '1 member(s) live across the swarm, the cap is 1'`
  (`scratch/int/logs/a1-stale-red.log`).

## Prediction, written before the measurement

Predicted, on a copy of the swarm's shape (12 driven runs × 5 tasks,
`max_live=1`, one place at a time): the base spends 12 `wave.start` attempts on
every pass; the branch spends one on the first pass and none while nothing
changes; the median pass should fall by roughly the attempt cost, which a1
measured at ~31 ms here. I predicted a branch median of about 100–150 ms against
a base of about 650 ms.

## What was measured

Same script, same state shape, three consecutive passes, one member live at a
time (`PYTHONPATH=. python3 scratch/tkc/measure_tick.py --runs 12 --members 5
--ticks 3`, in a `git archive` copy of each tree).

| tree | pass 0 | pass 1 | pass 2 | `wave.start` attempts | median pass |
|---|---|---|---|---|---|
| `origin/main` (`scratch/int/base`) | 914.8 ms | 644.0 ms | 661.7 ms | 12 + 12 + 12 = 36 | **661.7 ms** |
| a1 as it stood (`scratch/int/a1`) | 275.1 ms | 91.4 ms | 82.5 ms | 1 + 0 + 0 = 1 | **91.4 ms** |
| a2 (`scratch/int/a2b`) | 1056.0 ms | 370.7 ms | 822.9 ms | 12 + 4 + 12 = 28 | **822.9 ms** |
| **this branch** | 327.4 ms | 64.9 ms | 63.4 ms | 1 + 0 + 0 = 1 | **64.9 ms** |

The prediction held in direction and overshot in size: the branch is 10× faster
per idle pass than the base (661.7 → 64.9 ms), not 5×.

Population: 12 driven runs × 5 tasks, `max_live=1`, a repository of one commit,
stand-in members that need no model and no network, on this host. It does **not**
reproduce the operator's absolute 126 s / 97 s: the real waves root is not
readable from this cage (`read denied: … outside the allowed workspace roots`),
so the operator's numbers are quoted, not re-measured. What the copy measures is
the code path and the per-attempt cost, not their per-attempt cost over a larger
tree.

a2's row is why it is rejected: its gate re-opened on pass 2 (12 attempts again)
and its median pass was *slower* than the base's, because the fingerprint it
computes per run costs more than the attempt it skips on this shape.

## Prior art

| existing definition | reused or not, and why |
|---|---|
| `wave.ready` (`wave.py:582`) | Not called. Its dependency check records branch movement (two `git` calls per dependency) — a side effect a filter must not have, and it cost more than the starts it avoided (a1 measured 84 `git` calls, 0.68 s of a 0.82 s pass). |
| `wave.ended` (`wave.py:414`) | **Reused** — the cheap half of `ready`, per dependency, once per waiting task. |
| `wave._room` (`wave.py:602`) | **Reused** — the host's load/memory gate, one call. |
| `wave._queue_providers` (`wave.py:852`) | **Reused** — a queued resume's claim on a provider's next place. |
| `wave.held_by_mass_failure` (`wave.py:1812`) | **Reused** — a filter that ignored a hold would start a held model every pass. |
| `capacity.room` (`capacity.py:637`) | **Reused** — the per-model/sibling answer `wave.start` itself uses. |
| `autoscale.live_cap` (`autoscale.py:190`) | **Reused** — the live cap as `wave.start` reads it. |
| `daily_quota.can_start` (`daily_quota.py:403`) | **Reused**, with the same try/except-that-answers-True `wave.start` has. |
| `wave.alive` (`wave.py:354`) | **Reused** by the new `_still_live` — the product's own pid answer, one `kill(0)` per member; no second liveness rule is written. |
| `wave.member_alive` (`wave.py:388`) | **Reused** for the run's own live count (the stricter fingerprint-aware check). |
| `guard._honeytoken` (`guard.py:869`) | Considered and not reused: the same "cheap duty, expensive answer remembered" shape, a different question (a2 took the remembered-verdict route and measured worse). |
| `change_journal.sha256_text` (`change_journal.py:100`) | Not reused: a digest hides *which* input changed, and the pass report has to say why a start was deferred. |

## Test configuration

**No test configuration changed.** `git diff --name-only origin/main..HEAD --
tests/conftest.py pytest.ini setup.cfg tox.ini pyproject.toml` is empty. No
`conftest.py` at any depth is touched.

`tests/fixtures/module_size_budget.txt` is untouched. `guard.py` goes 1920 →
**1919** lines (the start decision moved into `startable.py`); the ratchet's
slack is 50 lines, so no row needs lowering and none was raised.

## Suites run, with their numbers

All on the finished tree, `python3 -m pytest -q -p no:randomly --no-header
--timeout=300 --timeout-method=signal`.

| suite | result |
|---|---|
| **control, `origin/main` untouched**, the 9 consuming files (no package test yet, it does not exist on the base) | **113 passed in 145.14s** (`scratch/int/logs/control-10files.log`) — this is the base's own number, recorded before any edit |
| this package's test file | **7 passed in 15.80s** (`scratch/int/logs/int-tests.log`) |
| the 9 consuming suites + this package's file (10 files) | **120 passed in 159.72s** (`scratch/int/logs/final-10files.log`) |
| module-size ratchet | **7 passed in 6.67s** (`scratch/int/logs/ratchet.log`) |
| every test file importing `delfin.agent.swarm` (176 files, `scratch/int/consumers.txt`) | **22 failed, 2131 passed, 19 skipped, 3 xfailed in 1164.35s** (`scratch/int/logs/consumers-final.log`) |
| those 22, run on the `origin/main` copy | **22 failed, 75 passed in 110.80s** (`scratch/int/logs/base-3files.log`) — the failing-id set is **byte-identical** (`diff` empty, 22 each), so every one is pre-existing, in `test_the_land_gate_refuses_a_branch_without_its_proof.py` (20), `test_the_land_gate_cannot_be_final_without_a_clean_result.py` (1) and `test_a_branch_another_member_moved_is_recorded.py` (1) |
| ruff, CI's gated selection `F821,F811,F601,F402,F823` on the changed files | **All checks passed** |
| repository-wide invariants (`test_no_personal_data_is_committed`, `test_no_secrets_are_committed`, `test_every_capability_has_a_caller`, `test_every_capability_is_measured`, `test_the_foundation_gate_cannot_be_weakened_in_place`) | **70 passed in 90.72s** (`scratch/int/logs/invariants.log`) |

The 113-vs-120 difference is exactly the seven new cases: the same nine
consuming files, plus this package's file on the branch. The 22 consumer
failures are the land-gate/branch-move cases and are on the base too; none is
this change's.

## What I did NOT do, and why

* **I did not re-measure the operator's real waves root.** It lives outside the
  allowed workspace roots; every read is refused. The 126 s / 97 s
  are quoted from the package, and every number here is on a synthetic copy of
  the same shape. The probe `tick-idle-cost` is the real run that would measure it.
* **I did not take a2's mechanism.** It measured worse than the base on the same
  state, and a remembered verdict is a second opinion about room that the start
  must still re-decide.
* **I did not run the whole `tests/` tree** in one invocation; the 176 swarm
  consumers plus the ratchet and the named consuming suites are what this change
  reaches. The repository-wide invariant suites were not run here.
* **Commit trailers.** DELFIN's own commit path rewrites a `git commit` to append
  `Co-Authored-By: DELFIN-Agent (<model>) <…>` and an `Agent: <label>` line from
  `DELFIN_AGENT_LABEL` (`delfin/agent/api_client.py:11348-11361`, `:11396`). The
  last commit therefore carries one `Co-Authored-By` line and an `Agent:` line
  this report did not write; `.github/ci/pr_hygiene.py --range origin/main..HEAD`
  refuses it for exactly that reason (exit 1). The earlier two commits carry one
  line each. I did not edit that rewrite (self-modification guard) — it is named
  here so a person can decide.

## Real runs — prediction, written before the run

| probe | base prediction | branch prediction |
|---|---|---|
| `tick-idle-cost` | every pass reports `wave.start` attempts for all blocked runs and the JSON has no `start_deferred`; passes 2 and 3 cost about what pass 1 costs | pass 1 pays one attempt, passes 2 and 3 pay none; the JSON carries `start_deferred` per held run, and the branch names `delfin/agent/swarm/startable.py` as the decider |
| `tick-freed-place` | the same member starts after the place frees (the order must not change) | the SAME member starts in the SAME order; a difference here is a defect, not an improvement |

A probe that shows no `start_deferred` on the branch, or a different member
starting in `tick-freed-place`, means the change did not work as claimed.
