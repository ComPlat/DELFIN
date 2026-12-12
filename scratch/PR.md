# The tick does not pay for a start attempt that cannot start anything

The tick called `wave.start` for every driven run with a waiting task, on every
pass. That call is the whole start — task validation, two `git` calls, the
deny-pattern `ls-tree`, a task-list write — and when nothing could be launched
it picked nothing. This bundle puts the cheap question in front of it, in a new
module reached from the tick's own loop.

One integrator branch (`wave/d-tick-cost/tkc-int`, six commits) bundled onto
`origin/main` with `git merge --no-ff`, plus this worktree's merge commit and
the commits that write this text. `git log --oneline origin/main..HEAD` is the
list: the bundle's six, the merge, and this report.

## Decision table — one row per package

| package | test | real run |
|---|---|---|
| the tick's start filter (`delfin/agent/swarm/startable.py` + the loop in `guard._tick`) | `tests/test_a_tick_does_not_pay_for_a_start_that_cannot_start.py` | `tick-decision` |
| the two repairs to the arm's filter (`startable.start_or_why_not`) | `tests/test_a_tick_does_not_pay_for_a_start_that_cannot_start.py` | `tick-decision` |

Both rows are one mechanism, so one test file carries both; its two repair
cases are `test_a_run_its_own_limit_lets_run_again_is_not_deferred` and
`test_a_member_that_ended_before_its_turn_does_not_hold_the_pass`.

## What was measured, on this finished tree

**The proof: red on the base, green here.** The base is `git archive
origin/main | tar -x -C scratch/base-tree`, the bundle's test file copied onto
it, run with `PYTHONPATH=.`:

```
$ cd scratch/base-tree
$ PYTHONPATH=. python3 -m pytest -q -p no:randomly --no-header \
    tests/test_a_tick_does_not_pay_for_a_start_that_cannot_start.py
FAILED ...::test_a_blocked_run_is_not_asked_to_start_on_every_pass
FAILED ...::test_a_run_with_nothing_ready_is_not_asked_to_start
FAILED ...::test_a_member_that_ended_before_its_turn_does_not_hold_the_pass
3 failed, 4 passed in 15.37s
```

The third failure is an `ImportError: cannot import name 'startable'` — the
module does not exist on the base, which is the change under test. The `4
passed` are the controls: the case where the place frees, the added task, the
same members in the same order, and the run's own limit.

The integrator recorded **2 failed, 4 passed** against its older base
`3cc09a910`. Against current `origin/main` it is **3 failed, 4 passed**: the
third case reaches the new module directly and now fails there too. More red,
not less.

On this branch:

```
$ PYTHONPATH=. python3 -m pytest -q -p no:randomly --no-header \
    tests/test_a_tick_does_not_pay_for_a_start_that_cannot_start.py
.......                                                                  [100%]
7 passed in 15.21s
```

**The merge.** `git merge-tree --write-tree origin/main wave/d-tick-cost/tkc-int`
exited 0 with no unmerged paths; `git merge --no-ff` then applied it with no
conflict, so no three-way hunk resolution was needed. Current `origin/main`
(`b3b2c9e76`) had moved 42 commits past the integrator's base and touched
neither `guard.py`, `wave.py` nor `capacity.py` in that span
(`git log 3cc09a910..origin/main -- delfin/agent/swarm/` is empty).

**The measured effect** — the package's own numbers, on a synthetic copy of the
swarm's shape (12 driven runs × 5 tasks, `max_live=1`, stand-in members that
need no model or network). Quoted from the integrator's report, **not re-run
here**; the population is that copy, not the operator's real waves root:

| tree | `wave.start` attempts | median pass |
|---|---|---|
| `origin/main` | 12 + 12 + 12 | 661.7 ms |
| branch | 1 + 0 + 0 | 64.9 ms |

**Prior art.** The land stage's own mechanical comparison
(`delfin.agent.swarm.prior_art`) over every function this bundle adds to
`delfin/` against every definition on `origin/main`:

```
$ PYTHONPATH=. python3 -c "..."   # prior_art.candidates over 5 new defs
new defs: 5; existing defs: 20576
0 candidate(s)
```

The definitions the module builds on were found by search and are reused, not
re-implemented. Under `## Prior art` below.

**Pull-request hygiene.** CI's required step:

```
$ PYTHONPATH=. python3 .github/ci/pr_hygiene.py --range origin/main..HEAD
pull request hygiene: no Agent: trailer, no personal path
exit=0
```

It exited 1 before this worktree's rewrite: four of the six bundled commits
carried an `Agent: <wave>/<id> via <provider>` trailer, which that check
refuses. The messages were rebuilt with `git commit-tree`, keeping each tree,
its parents, both identities, both dates and the existing co-author line; two
commits hashed identically before and after, which is the evidence that only
the trailer changed. The branch was moved with `git update-ref`, so the
previous head is still reachable as `@{1}`. `git diff --stat <old-tip> HEAD` is
empty.

**Test configuration: none changed.** Neither a `conftest.py` at any depth, nor
`pytest.ini`, `setup.cfg`, `tox.ini`, the pytest section of `pyproject.toml`,
nor `tests/fixtures/module_size_budget.txt` is touched
(`git diff --name-only origin/main...HEAD -- …` is empty).

## Prediction for the real runs, written before they run

| probe | base prediction | branch prediction |
|---|---|---|
| `tick-decision` | reading `_tick`, the agent finds `wave.start` called inline for every driven run with a waiting task, and no module deciding whether the start is worth paying for | the agent finds `startable.start_or_why_not` as the one call the loop makes, and `startable.why_not` naming the caps, holds and dependencies that defer a run |
| `tick-deferred` | a run that cannot start anything leaves no per-run reason in the tick's report; the agent can name none | the tick's report carries `start_deferred` for the held run, with the text naming why |

A `tick-decision` answer on the branch that still describes `wave.start` being
called inline means the change did not reach the loop. A `tick-deferred` answer
that finds no `start_deferred` on the branch means the report half did not
work.

## What I did NOT do, and why

* **I did not run the consuming suites or the full suite.** The land stage's
  test duty runs them on the bundle merged with current main and on main as the
  control, which is the measurement that decides this branch; the full suite is
  CI's, on the pull request this branch becomes. I ran the package's own test
  file only, because "nothing red lands" is about the test the package claims.
* **I did not re-measure the operator's absolute per-pass cost.** Their waves
  root is outside this sandbox's readable roots; the 661.7 → 64.9 ms figures are
  the integrator's, on the synthetic copy described above.
* **I did not take the second arm's mechanism** (`start_backoff`): the report
  measured it slower than the base on the same state (822.9 ms median against
  661.7 ms) because it recomputes a per-run fingerprint every pass.
* **I did not resolve any merge hunk three-way**, because there were none; see
  the merge row above.

The **full test suite is CI's**: it runs on the pull request this branch
becomes, not here.

## Prior art

| existing definition | reused or not, and why |
|---|---|
| `wave.ended` (`delfin/agent/swarm/wave.py`) | **Reused** — the cheap half of `ready`, per dependency, once per waiting task. |
| `wave.ready` (`wave.py`) | Not called. It records branch movement (two `git` calls per dependency), a side effect a filter must not have, and the arm measured that cost at 84 `git` calls and 0.68 s of a 0.82 s pass. |
| `wave._room` (`wave.py`) | **Reused** — the host's load and memory gate, one call. |
| `wave._queue_providers` (`wave.py`) | **Reused** — a queued resume's claim on a provider's next free place. |
| `wave.held_by_mass_failure` (`wave.py`) | **Reused** — a filter that ignored a hold would start a held model every pass. |
| `wave.alive` / `wave.member_alive` (`wave.py`) | **Reused** — the product's own liveness answers, rather than a second rule. |
| `capacity.room` (`capacity.py`) | **Reused** — the per-model and sibling answer `wave.start` itself uses. |
| `autoscale.live_cap` (`autoscale.py`) | **Reused** — the live cap as `wave.start` reads it. |
| `daily_quota.can_start` | **Reused**, with the same try/except-that-answers-True `wave.start` has. |
| `change_journal.sha256_text` | Not reused: a digest hides *which* input changed, and the pass report has to say why a start was deferred. |
| `guard._honeytoken` (`guard.py`) | Considered and not reused: a remembered verdict is a second opinion about room that the start must still re-decide — the route the rejected arm took. |
