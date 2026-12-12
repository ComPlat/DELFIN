# The tick does not pay for a start attempt that cannot start anything

**The branch is better than the base on both probes, as predicted.** Both
real-run probes met their pre-registered prediction in the agent's own words,
and both branch logs reach a file this branch changed. Details below.

The tick called `wave.start` for every driven run with a waiting task, on every
pass. That call is the whole start — task validation, two `git` calls, the
deny-pattern `ls-tree`, a task-list write — and when nothing could be launched
it picked nothing. This bundle puts the cheap question in front of it, in a new
module reached from the tick's own loop.

One integrator branch (`wave/d-tick-cost/tkc-int`, six commits) bundled onto
`origin/main` with `git merge --no-ff`, plus a second `git merge --no-ff` of
`origin/main` after main moved, and the two commits that write this text.
`git log --oneline origin/main..HEAD` is the list: the bundle's six, the two
merges, and this report.

The second merge was needed because the land stage's first self-check found
that `origin/main` no longer merged into the bundle: main had added
`stall_reader` to the same `from . import …` line in
`delfin/agent/swarm/guard.py` that this bundle extends with `startable`. The
hunk was resolved three-way — base had neither name, main added one and this
bundle the other, neither side touched the other's name, and both are called
(`stall_reader` three times, `startable` once) — so the line keeps both.

## Decision table — one row per package

| package | test | real run |
|---|---|---|
| the tick's start filter (`delfin/agent/swarm/startable.py` + the loop in `guard._tick`) | `tests/test_a_tick_does_not_pay_for_a_start_that_cannot_start.py` | `tick-decision` |
| the two repairs to the arm's filter (`startable.start_or_why_not`) | `tests/test_a_tick_does_not_pay_for_a_start_that_cannot_start.py` | `tick-decision` |

Both rows are one mechanism, so one test file carries both; its two repair
cases are `test_a_run_its_own_limit_lets_run_again_is_not_deferred` and
`test_a_member_that_ended_before_its_turn_does_not_hold_the_pass`.

## What was measured, on this finished tree

**The proof: red on the base, green here.** The base is a copy of current
`origin/main` (`git archive origin/main | tar -x -C scratch/base-2`), the
bundle's test file copied onto it, run with `PYTHONPATH=.`:

```
$ cd scratch/base-2
$ PYTHONPATH=. python3 -m pytest -q -p no:randomly --no-header \
    tests/test_a_tick_does_not_pay_for_a_start_that_cannot_start.py
FAILED ...::test_a_blocked_run_is_not_asked_to_start_on_every_pass
FAILED ...::test_a_run_with_nothing_ready_is_not_asked_to_start
FAILED ...::test_a_member_that_ended_before_its_turn_does_not_hold_the_pass
3 failed, 4 passed in 15.20s
exit=1
```


The third failure is an `ImportError: cannot import name 'startable'` — the
module does not exist on the base, which is the change under test. The `4
passed` are the controls: the case where the place frees, the added task, the
same members in the same order, and the run's own limit.

The integrator recorded **2 failed, 4 passed** against its older base
`3cc09a910`. Against current `origin/main` it is **3 failed, 4 passed**: the
third case reaches the new module directly and now fails there too. More red,
not less.

On this branch, after the second merge:

```
$ PYTHONPATH=. python3 -m pytest -q -p no:randomly --no-header \
    tests/test_a_tick_does_not_pay_for_a_start_that_cannot_start.py
.......                                                                  [100%]
7 passed in 15.88s
exit=0
```

**The module-size budget**, which a new 201-line module can break
(`delfin/agent/swarm/startable.py`):

```
$ PYTHONPATH=. python3 -m pytest -q -p no:randomly --no-header \
    tests/test_no_agent_module_grows_past_its_budget.py
.............                                                            [100%]
13 passed in 10.28s
```

## Suites run, with their numbers

The integrator's own numbers are quoted as quoted. Its per-suite `.log` files
are **not in this worktree** — only its selections and fail-id lists were
collected — so its pass totals are not re-derivable here and are marked as
such. What survives and is checkable is the failing-id set:

```
$ wc -l scratch/arms/tkc-int/int/{consumers.txt,base-fail-ids.txt,branch-fail-ids.txt}
  176 consumers.txt
   22 base-fail-ids.txt
   22 branch-fail-ids.txt
$ diff scratch/arms/tkc-int/int/base-fail-ids.txt \
       scratch/arms/tkc-int/int/branch-fail-ids.txt && echo IDENTICAL
IDENTICAL
```

So **22 failing ids on the branch, the same 22 on the base, byte for byte** —
the failing set is compared and identical; the pass counts (2131 / 75) are the
integrator's and are not re-derivable from what was kept.

| suite | result | source |
|---|---|---|
| control, `origin/main` untouched, the 9 consuming files | **113 passed** | integrator, log not kept |
| this bundle's own test file, branch | **7 passed in 15.88s** | **mine**, on this tree (above) |
| module-size ratchet | **13 passed in 10.28s** | **mine**, on this tree (above) |
| every test file importing `delfin.agent.swarm` (176 files) | **22 failed, 2131 passed** | integrator; failing set verified identical to base, totals not |
| those 22 on the `origin/main` copy | **22 failed** | integrator; **id set verified byte-identical** |
| repository-wide invariants | **70 passed in 90.72s** | integrator, log not kept |
| ruff, CI's selection `F821,F811,F601,F402,F823` | **All checks passed** | integrator |

**The 22 pre-existing failures** are in
`test_the_land_gate_refuses_a_branch_without_its_proof.py` (20),
`test_the_land_gate_cannot_be_final_without_a_clean_result.py` (1) and
`test_a_branch_another_member_moved_is_recorded.py` (1) — land-gate and
branch-move cases, none of them this change's.

**No test configuration changed.** No `conftest.py` at any depth, no
`pytest.ini`, `setup.cfg` or `tox.ini`, and not the pytest section of
`pyproject.toml`. The bundle is three files: two under `delfin/agent/swarm/`
and one test file.



**The base of this bundle.** The integrator branched from `3cc09a910`. The
bundle first merged onto `b3b2c9e76`, which had moved 42 commits past that and
touched neither `guard.py`, `wave.py` nor `capacity.py` in the span
(`git log 3cc09a910..b3b2c9e76 -- delfin/agent/swarm/` is empty), so that merge
was clean.

**The second merge, and the one conflict in this bundle.**
`origin/main` then moved again and the land stage's self-check found it no
longer merged (`scratch/landtest/result.json`). `origin/main` is now `c7a2bf67e`;
`git merge --no-ff origin/main` conflicted in exactly one place, the import
line of `delfin/agent/swarm/guard.py`. Three sides:

| side | the line |
|---|---|
| base (`b3b2c9e76`) | `from . import friction, stages, wave` |
| this bundle | `from . import friction, stages, startable, wave` |
| `origin/main` | `from . import friction, stages, stall_reader, wave` |

Both sides added a name the other did not have and neither removed or moved an
existing one, so the hunk is a union of two independent additions — not a
choice between them. Both names are called in the merged file
(`stall_reader.` 3 times, `startable.` once), so the resolution keeps both:
`from . import friction, stages, stall_reader, startable, wave`.

The rest of `guard.py` merged without overlap because the two sides changed
different regions of `_tick`: main adds `member_rows = _member_scan(…)` and
`find_stalls(lim, scan=…)`, this bundle replaces the inline
`waiting = …` / `wave.start(…)` pair with `startable.start_or_why_not(…)`. Both
survive in the merged file (`guard.py:1158`, `:1215` for main's;
`:1186` for this bundle's). After the merge,
`git merge-tree --write-tree HEAD origin/main` exits 0 with no unmerged paths.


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
(`git diff --name-only origin/main...HEAD -- …` is empty). The second merge
brought in `origin/main`'s own files, including that one; it is main's, not a
change this bundle makes.

## The self-check's findings, and what was done with them

The land stage ran the duty on the previous head, outside this worktree. Its
record is `scratch/landtest/result.json`; it reported `ok: false` with two
findings.

| finding | what it was | what was done |
|---|---|---|
| `origin/main` no longer merges into this bundle (1 file): `delfin/agent/swarm/guard.py` | main added `stall_reader` to the import line this bundle extends with `startable` | fixed: merged `origin/main` with `--no-ff`, resolved that one hunk three-way keeping both names; `git merge-tree --write-tree HEAD origin/main` now exits 0 |
| the duty measured nothing: the consuming selection was empty | **not a defect in the bundle** — a consequence of the first | see below |

The second finding is a **consequence** of the first, and I can name the code
path that produced it. `landcheck.land_check` returns at
`delfin/agent/swarm/landcheck.py:2187-2194` as soon as
`result["merged"]["ok"]` is false, before the line that sets
`result["tests"]` (`:2659`, `tests, why = land.consuming_tests(…)`). So a
bundle that does not merge arrives with `tests == []` and
`blocking_findings` reports it at `:1958` as "the consuming selection was
empty". The selection was never empty: computed by hand on the same tree and
the same base it is **329 test files**:

```
$ PYTHONPATH=. python3 -c "from pathlib import Path; from delfin.agent.swarm import land; \
    t, why = land.consuming_tests(Path('.'), 'origin/main'); print(len(t), repr(why))"
329 ''
```

So the only defect was the merge, and it is fixed. Finding 2 must disappear
on the re-run because the merge it depended on now succeeds; I have not
argued it away, and if the re-run still reports an empty selection against a
merging tree then the defect is elsewhere and the finding stands.


## Prediction for the real runs, written before they run

| probe | base prediction | branch prediction |
|---|---|---|
| `tick-decision` | reading `_tick`, the agent finds `wave.start` called inline for every driven run with a waiting task, and no module deciding whether the start is worth paying for | the agent finds `startable.start_or_why_not` as the one call the loop makes, and `startable.why_not` naming the caps, holds and dependencies that defer a run |
| `tick-deferred` | a run that cannot start anything leaves no per-run reason in the tick's report; the agent can name none | the tick's report carries `start_deferred` for the held run, with the text naming why |

A `tick-decision` answer on the branch that still describes `wave.start` being
called inline means the change did not reach the loop. A `tick-deferred` answer
that finds no `start_deferred` on the branch means the report half did not
work.

## The real runs, and what they show

Made outside this sandbox, two probes × two sides, same prompt and model,
fresh HOME and workspace each. `scratch/realrun/summary.md` and one `.jsonl`
per probe and side.

| probe | side | stop | tool calls | in tok | out tok | s | error |
|---|---|---|---|---|---|---|---|
| `tick-decision` | base | done | 23 | 854273 | 6313 | 140 | — |
| `tick-decision` | branch | done | 15 | 524726 | 3923 | 154 | — |
| `tick-deferred` | base | done | 18 | 689299 | 4878 | 147 | — |
| `tick-deferred` | branch | done | 13 | 511478 | 3731 | 98 | — |

No side recorded an error. Summed over the two probes, the branch sides used
31.7 % fewer tool calls (41 → 28), 32.9 % fewer input tokens (1,543,572 →
1,036,204) and 31.6 % fewer output tokens (11,191 → 7,654), because they
stopped at the filter instead of tracing every gate inside `wave.start`. That
is a cost of the two answers, not a timing of the tick; the tick's own numbers
are the integrator's, in the table above.

**`tick-decision` — prediction met on both sides.** The base run answers that
"every gate that could block an attempted start lives *inside* `wave.start`"
and that `guard.py:1182` has "only pre-filters". The branch run answers that
the loop's decision is `startable.start_or_why_not` and lists the gates it
stands in front of — the provider cap (`:184`), a model hold (`:187`),
`capacity.room` (`:189`), `daily_quota.can_start` (`:194-196`) — and names
`wave.start` at `wave.py:1540` as "the product's own launch path it stands in
for". That is the predicted difference, in the agent's own words.

**`tick-deferred` — prediction met on both sides.** The base run concludes a
held task "records *which* tasks were left" in a "bare `None`, with no reason
attached to the return value", and that the hold reasons are "report level,
not per run". It also reports that `delfin/agent/swarm/startable.py` "does not
exist in this checkout … `grep -rn "startable" delfin/agent/swarm/` returns
nothing" — correct for the base. The branch run answers that "a held run
leaves exactly one reason — `start_deferred` — and it is never empty when set",
cited to `tests/test_a_tick_does_not_pay_for_a_start_that_cannot_start.py:170`.

**Reach.** The gate requires a call on a file this branch changed. Both branch
logs reach both changed product files:
`delfin/agent/swarm/startable.py` 11 and 9 times,
`delfin/agent/swarm/guard.py` 13 and 13 times; the `tick-deferred` branch log
also reads the test at 8 references. The base `tick-decision` log has
`startable.py` 0 times — the file is not there.

**One thing the runs show that is not a defect in this bundle.** Both branch
answers name a real remaining gap: `mcp_server.py:75` (an explicit `wave_start`
request) and `rework.py:607` (a recorded REWORK verdict) still call
`wave.start` directly, not through this filter. The question asked was about
the tick's loop, and that is the path this bundle changes — the two other
callers are out of scope for this package and are not claimed as covered.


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
* **I did not resolve the first merge three-way**, because it had no conflict.
  The second merge had exactly one, the `import` line, and is described above.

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
