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
-> 193 passed in 231.38s
```

The control — the same selection on the base copy:

```
-> 4 failed, 187 passed in 228.46s  (without the added file, which does not exist on the base)
```

The four failures are the three claim tests above plus
`test_a_member_that_stalled_and_was_cut_is_one_member`, which the same change
covers. So the bundle's selection differs from the base's in exactly the four
tests the package changes, and nothing else in that selection moved.

The three changed files alone, on the bundle, after item 5 was left out:

```
python -m pytest -q -p no:randomly tests/test_commit_trailer.py \
  tests/test_the_cap_counts_the_stalls_a_member_retried_through.py \
  tests/test_a_stop_is_not_a_capacity_measurement.py
-> 27 passed in 2.70s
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

## Test configuration changes

None. No `conftest.py` at any depth, no `pytest.ini`, `setup.cfg`, `tox.ini`,
and no change to the pytest section of `pyproject.toml` is made by this branch.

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
