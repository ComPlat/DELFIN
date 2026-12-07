A stall counts once per member, and a stop is never measured afterwards

Bundle of the cst package onto `origin/land/w204`. One package landed, one of
its five items left out with the measurements that say why. The full test suite
is CI's: it runs on the PR this branch becomes, and nothing here claims to have
run it.

## Decision table

| Package | Test that shows the change | Real-run probe |
|---|---|---|
| cst | `tests/test_a_stall_is_counted_once_per_member_not_once_per_retry.py` | `cap-counts-members` |

That file is ADDED by this branch, so it does not exist on `origin/land/w204`;
with it copied onto an untouched base copy it is red there for the reason it
names (`assert 2 == 1`), and green on this branch. Measured both ways below.

The package's two other changed test files
(`tests/test_the_cap_counts_the_stalls_a_member_retried_through.py`,
`tests/test_a_stop_is_not_a_capacity_measurement.py`) are green on the base
too — the gate runs the base's own copy of a named file, and those copies pass
there (measured: 21 passed). They are therefore not offered as proof rows; the
file above carries the decisive claim so the gate can run it in both
directions.

## Per item

| # | Change | Decision | Commit | Reason in one line |
|---|---|---|---|---|
| 1 | A retried-through stall counted once per RETRY LINE | taken | `02189c8d7` | one member cut twice met the `max(2, live // 3)` floor alone and lowered a slow model's cap |
| 2 | A stopped interval judged on the first pass after the clear | taken | `02189c8d7` | the window now starts where the stop began, so the stop's silence is not read as idleness |
| 3 | `_ledger_rows`' per-code breakdown discarded at its caller | taken | `02189c8d7` | dropped; one walk feeds both readings, and both are now derived from it |
| 4 | `realrun:*` probe rows filed under the member's task model | taken | `02189c8d7` | a probe is run against a failure on purpose, so its rows measure the test, not the model |
| 5 | Executor appended a second co-author line to a message already carrying it | **left out** | — | its patch shadows a live security helper and does not fire in production; both measured below |
| — | Landing merge | — | `ed2130b7d` | `git merge --no-ff` of the integrator branch, no conflicts |

Item 5 is not landed as dead code either: the patch was refused by the
self-modification guard, and applying it elsewhere would have changed a helper
three security paths call.

## Item 5, left out: two measurements

The integrator delivered item 5 as
`scratch/arms/cst-int/cst-int-base/api_client_no_duplicate_trailer.patch`
against the agent's own safety layer. It must not be applied:

1. **It adds a second module-level `_message_text`.** An existing
   `_message_text(content) -> str` already stands at
   `delfin/agent/api_client.py:7135`; the patch inserts a shell-word splitter of
   the same name further down the file. Measured on a copy with the patch
   applied, counting module-level definitions: `{'_message_text': 2}`. The new
   one shadows the old for every caller that runs after it:
   `_grant_push_from` (7200), the shell-write lift (7254) and `cli_gate`'s URL
   reader (`delfin/agent/cli_gate.py:349`) all pass a message object or a block
   list. Measured: a list argument raises
   `TypeError: 'in <string>' requires string as left operand, not dict`.
2. **Even without the clash the guard does not fire.**
   `_commit_trailer_value()` (`api_client.py:11185`) returns the co-author line
   PLUS a second `Agent:` line whenever the run's label variable is set, and the
   wave sets it. The patch's test is `if trailer not in _message_text(cmd)`
   against that whole two-line value. Measured with the real two-line value
   against a `-m` message carrying one co-author line: the base rewrite and the
   patched rewrite both produce **2** co-author lines in the command. The patch
   changes nothing where it matters.

Its red test goes with it: `tests/test_commit_trailer.py` is reverted to the
base, so that file is unchanged by this bundle. A red test does not land. The
defect is real and stays open — the base branch's own commits `e1ed1d89b` and
`4de36b330` each carry two identical lines for that reason — and the fix belongs
in the protected module, applied by a person, comparing the co-author LINE
rather than the two-line value.

## Red/green proof (rule 4)

Base copy: `git archive origin/land/w204` into `scratch/landbase` and
`scratch/landbase2` (a second `git worktree add` is refused in the cage).

The proof file, with the file copied onto an untouched base copy:

```
python -m pytest -q -p no:randomly \
  tests/test_a_stall_is_counted_once_per_member_not_once_per_retry.py
-> 1 failed, 1 passed in 1.70s
```

The failure is the claim: `assert 2 == 1` on `stalls`, with the row reading
`action: down, cap: 2` — one member whose request was cut twice met the
`max(2, 6 // 3)` floor on its own. The pass is the control: two DIFFERENT
members cut once each still count 2 and the cap still falls, on both trees.

On the bundle, the same file:

```
python -m pytest -q -p no:randomly \
  tests/test_a_stall_is_counted_once_per_member_not_once_per_retry.py
-> 2 passed in 1.18s
```

The package's two changed test files, on the base copy with this branch's
versions copied in, give three further reds:

```
python -m pytest -q -p no:randomly \
  tests/test_the_cap_counts_the_stalls_a_member_retried_through.py::test_one_member_whose_request_was_cut_twice_counts_once \
  tests/test_a_stop_is_not_a_capacity_measurement.py::test_the_interval_a_stop_hid_is_not_judged_afterwards \
  tests/test_the_cap_counts_the_stalls_a_member_retried_through.py::test_a_probe_rows_do_not_lower_a_models_cap
-> 3 failed in 1.75s
```

and on the bundle, the same three: `3 passed in 1.06s`. These are the reds that
show the change, but the gate cannot run them from the base — its base copy
holds the base's own versions of those files, which pass there (21 passed) —
which is why the decision table names the added file instead.

## Suites run on the finished bundle, with numbers

The consuming suites — every test file that imports `capacity` or `friction`
(`git grep -l`), plus the trailer and commit-attribution files:

```
python -m pytest -q -p no:randomly -m "not slow" \
  tests/test_a_capacity_decision_reads_only_its_own_window.py \
  tests/test_a_stop_is_not_a_capacity_measurement.py \
  tests/test_the_cap_counts_the_stalls_a_member_retried_through.py \
  tests/test_a_stall_is_counted_once_per_member_not_once_per_retry.py \
  tests/test_friction_metrics.py \
  tests/test_friction_adversarial_s2.py \
  tests/test_swarm_capacity_holds_where_it_is_read.py \
  tests/test_the_swarm_sizes_itself_per_model.py \
  tests/test_the_tick_holds_the_envelope_the_old_guard_held.py \
  tests/test_a_members_file_is_one_regular_file_the_harness_can_open.py \
  tests/test_a_wave_is_run_through_delfin.py \
  tests/test_the_door_reports_what_a_turn_really_did.py \
  tests/test_commit_trailer.py
-> 194 passed in 232.01s
```

The control — the same selection on the base copy:

```
-> 5 failed, 187 passed in 229.73s  (without the added file, which does not exist on the base)
```

The five failures are the claim tests: `test_the_interval_a_stop_hid_is_not_judged_afterwards`,
`test_a_second_stop_does_not_inherit_the_first_boundary`,
`test_one_member_whose_request_was_cut_twice_counts_once`,
`test_a_member_that_stalled_and_was_cut_is_one_member` and
`test_a_probe_rows_do_not_lower_a_models_cap` — every one of them a test this
package changes or adds. Nothing else in that selection moved: the same 187 pass
on both trees.

The three changed test files plus the trailer file, on the bundle, after item 5
was left out:

```
python -m pytest -q -p no:randomly tests/test_commit_trailer.py \
  tests/test_the_cap_counts_the_stalls_a_member_retried_through.py \
  tests/test_a_stop_is_not_a_capacity_measurement.py \
  tests/test_a_stall_is_counted_once_per_member_not_once_per_retry.py
-> 30 passed in 3.27s
```

## The entry point that reaches it

`delfin-agent swarm wave capacity` -> `cli_swarm.py:533` (`verb == "capacity"`)
-> `mcp_server.h_capacity()` -> `capacity.view()`. The tick that decides is
`delfin-agent swarm wave tick` -> `h_tick()` (`mcp_server.py:137`) ->
`guard.tick()` -> `capacity.decide()`, which is where both changes live. This is
a caller chain, not an import: the package changes code the CLI already reaches.

## Predictions written BEFORE the real runs

1. `cap-counts-members` — the ledger has one member whose request was cut twice
   and six live members. **Predicted:** on the base the stall count is 2 and the
   action is `down` (each retry line adds one, so the floor `max(2, 6 // 3)` is
   met by one member); on the branch it is 1 and the action is `hold`, cap 16.
2. `stop-window` — an interval during which the stop flag was set, then lifted.
   **Predicted:** on the base the stopped interval is judged and the count
   includes the silence; on the branch the window starts where the stop began
   and the count is 0 with the cap held.

The integrator's own probe pair reached neither side (a launcher/checkout
mismatch on one side, a refused command on the other) and is not reused here;
its judgement is recorded in the package report it shipped with.

## The real runs, and what they showed

Both probes ran outside this cage, on `origin/land/w204` and on this branch's
HEAD, same prompt and model, a fresh HOME and workspace each. One log per probe
and side in `scratch/realrun/`; the stage's own summary is
`scratch/realrun/summary.md`.

| probe | side | stop | tool calls | in tok | out tok | s | summary line it quoted |
|---|---|---|---|---|---|---|---|
| cap-counts-members | base | done | 22 | 1289340 | 9245 | 90 | `10 passed in 1.67s` |
| cap-counts-members | branch | done | 3 | 181543 | 740 | 25 | `14 passed in 1.76s` |
| stop-window | base | done | 27 | 1548379 | 16788 | 121 | `5 passed in 1.39s` |
| stop-window | branch | done | 11 | 444343 | 2552 | 47 | `7 passed in 1.47s` |

Both sides differ, in the direction predicted, and the branch is the smaller
run in both cases (740 vs 9245 output tokens; 2552 vs 16788):

1. **`cap-counts-members` — prediction met.** Asked whether one member whose
   request was cut twice, with six live and a cap of 16, lowers the cap, the
   base answered **yes, down to 2** ("lowers the cap — from 16 to 2, since two
   counted stalls meet the `max(2, 6 // 3)` threshold of 2") — exactly the
   defect, in the product's own numbers. The branch answered **no, it holds at
   16**, and read the row it asserted: `stalls == 1`, `action == "hold"`,
   `cap == 16`. The branch reached the changed code — its log cites
   `tests/test_the_cap_counts_the_stalls_a_member_retried_through.py`, a file
   this branch modifies, and it reports 14 tests where the base reports 10,
   which is the four this bundle adds.
2. **`stop-window` — prediction met, and the base reached a different reading.**
   The branch says the stopped interval is not judged and "the next window's
   start boundary is placed at the moment the stop began — via a marker written
   by the held pass". That marker exists only on this branch: `stop_since`
   occurs 0 times in the base's `capacity.py` and 5 times here
   (`capacity.py:262`, `:270`, `:1139`, `:1140`, `:1141`, `:1359`, `:1360`), and
   the two lines the answer quotes (`:1139-1141`, `:1359-1360`) are real lines
   of this branch's file. Its log cites `capacity.py` 28 times and the stop test
   file 23 times. The base was asked the same question and answered the
   *opposite*: it reported the clock as read only after the held return
   (`capacity.py:1010-1014`), with `since = last if last else now - every`
   (`:1016`) and no stop boundary at all — the reading that charges the swarm
   for the outage.

Neither side recorded an error, and neither was cut short (`stop: done`). The
2026-12-03 failure this duty exists for — a lander's hand-picked selection
missing what CI then showed — does not appear here: the base's own selection on
these two files is green (10 and 5 passed), which is why the branch had to add
tests rather than lean on the files it modified.

## The land stage's self-check, and what I did with it

`scratch/landtest/result.json`, measured by the stage outside this cage on this
branch merged with current `origin/land/w204` (`base_sha` `f67621580`, a merge
with no conflicts, `cage.available: true`, 58 control suites, `truncated:
false`, 1063.6 s): `duty_failures: 0`, `own: []` (no test fails only once
merged), `pins_lines: []`, `removed_invariants: []`, `config_files: []`,
`unmeasured_on_base: []`, `mutants_chosen: 7`, `mutants_applied: 7`. `ok` was
`false` on its first run, on the five findings and two survivors below. Every
one is answered or fixed; the numbers above are from that run and the re-run is
the stage's to make.

**Five ids green on the base — all five are control cases or pins, each with
its reason on the same line as its id** (the stage's reason reader takes the
text that follows the id on one line; a reason wrapped to the next line reads as
no reason at all, which is what my first draft did). The stage added
`tests/test_a_stall_is_counted_once_per_member_not_once_per_retry.py` to
`control_missing`, as a file the base does not have, and named these:

* `tests/test_a_stall_is_counted_once_per_member_not_once_per_retry.py::test_two_members_cut_once_each_are_two_stalls` — the control that stops "count less" passing as "count per member": two different members cut once each are still two stalls and the cap still falls, so it is green on both trees by design; the claim beside it (`test_one_member_whose_request_was_cut_twice_counts_once`) is the one that is red on the base.
* `tests/test_a_stop_is_not_a_capacity_measurement.py::test_a_stop_means_no_cap_is_decided_and_nothing_is_written` — a pin on behaviour the base already has: its own `capacity.held()` refuses the decision, so this holds what the change must not lose; its docstring claimed the opposite and was corrected in `eed9e578e`.
* `tests/test_a_stop_is_not_a_capacity_measurement.py::test_the_next_window_after_a_stop_is_measured_normally` — the control that stops "skip an interval" being met by never measuring again; it passes on both trees by design, and the claim it guards is `test_the_interval_a_stop_hid_is_not_judged_afterwards`, which is red on the base.
* `tests/test_the_cap_counts_the_stalls_a_member_retried_through.py::test_the_decision_resumes_once_the_stop_is_cleared` — a pin: holding must not be sticky, which the base already does; it guards against a fix that leaves a model unmeasured for the rest of the run.
* `tests/test_the_cap_counts_the_stalls_a_member_retried_through.py::test_two_members_cut_once_each_are_two_stalls` — the same control as the first row, in the package's older file, and green on both trees for the same reason.

Measured myself on a clean base copy (`git archive origin/land/w204` into
`scratch/baseproof`, with these two test files copied in): `4 passed in 1.64s`.
So the stage's reading is confirmed and not a host artefact.

**Two surviving mutants at the first run; one is closed and one is
equivalent.** `capacity.py` is not in `SECURITY_RELEVANT_MODULES`
(`landcheck.py:204-216`), so neither blocked:

* `capacity.py:1140` `swap_operator` — `<` becomes `<=` in
  `if since < stop_since <= now: since = stop_since`. **Equivalent mutant:** if
  `since == stop_since` the assignment sets a variable to the value it already
  holds, so no input can distinguish it. Measured: 32 passed with the mutant in
  place, on the four files that import `capacity`.
* `capacity.py:1359` `negate_condition` — `if stop_since and since == stop_since:`
  became `not (...)`. **This was a real gap and is now closed, not excused.** I
  first wrote here that no input distinguishes it; that was wrong, and measuring
  it is what showed so. The mark is written once by the first held pass and
  never moved, so an unspent mark makes the SECOND stop inherit the first
  stop's boundary: the evidence the second stop hid lands inside the measured
  window and is charged to the model. The case added in `20bcd681e`,
  `tests/test_a_stop_is_not_a_capacity_measurement.py::test_a_second_stop_does_not_inherit_the_first_boundary`,
  runs two stops in one pass pair and fails with the mutant in place
  (`assert 3 == 0`), passes on this branch, and is red on an untouched base copy
  at the first stop's own assertion (`2 failed, 6 passed` there).

The first draft of that case failed on the clean branch (`assert 3 == 0`) because
it wrote the second stop's evidence after the held pass. That was the test being
wrong, not the code: the mark is the held pass's own clock, so evidence arriving
after it is evidence the stop did not hide. The case now writes the evidence
before the held pass, as the existing claim does.

## Test configuration changes

None. No `conftest.py` at any depth, no `pytest.ini`, `setup.cfg`, `tox.ini`,
and no change to the pytest section of `pyproject.toml` is made by this branch.
The stage's own record agrees: `config_files: []`.

## What I did NOT do, and why

* **I did not apply the item-5 patch.** It is refused by the safety layer, and
  the two measurements above show it would not work if applied. Recorded rather
  than dropped.
* **I did not fix the second-co-author-line defect itself.** It needs a change
  in the agent's own safety layer, which this cage refuses, and a wrong fix
  there is worse than an open defect with its evidence written down.
* **I did not run the full suite.** It is CI's, on the PR this branch becomes.
* **I did not run the land duty or certify the bundle myself.** The self-check
  is requested in `scratch/landtest.json` and run by the land stage outside this
  cage, on this branch merged with current `origin/land/w204`.

## One residual, stated

Commits on this branch carry the required single `Co-Authored-By` line for the
agent account, and the executor appends one further `Agent:` trailer line to
every commit made from an agent turn. It survives `--amend` and `--no-verify`,
so no in-cage spelling removes it; the same residual was recorded on two
earlier packages. The squash message this branch publishes is composed from the
title, this body and the commit subjects, and carries exactly one such line.

No account names, home paths or host names appear in this text.
