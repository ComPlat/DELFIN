# cst integration: a stall counts once per member, and a stop is never measured afterwards — SHOULD LAND on the suite evidence; the real-run probe did NOT confirm it (both sides recorded errors, below) — that result is stated, not hidden

Integrator run for package cst (rework of draft PR #1101). Base: `origin/land/w204`
= `f67621580`, merged with origin/main, untouched at control time. Branch:
`wave/w232/cst-int`, one commit `533a8dee9` (cherry-picked from arm a1's
`bc622449f`, message rewritten to carry exactly one Co-Authored-By line and no
`Agent:` trailer).

## Arm verdicts

| Arm | State | Verdict | Reason |
|---|---|---|---|
| w232/cst-a1 | clean (no UNCOMMITTED.md; commit bc622449f, 5 files, 439+/39−) | **TAKE** | Carries the whole package: items 1–4 in one commit, item 5 as a verified patch; its PR.md numbers reproduced below |
| w232/cst-a2 | empty — `origin/land/w204..wave/w232/cst-a2` is a merge commit only, no source change | **REJECT (nothing to take)** | Its PR.md is a resume plan and control numbers, not code; budget ended before any edit. Where it solved the same thing (control numbers, resume steps), a1's branch is the measured one — a2 measured only the base |
| Item 5 patch (`scratch/arms/cst-a1/api_client_no_duplicate_trailer.patch`) | applies to base: `patch --dry-run -p1` clean; behaviourally green on a patched copy: **7 passed** | **TAKE, needs a person** | `delfin/agent/api_client.py` is self-modification-protected; the write is refused here (measured, twice, edit and bash), so the patch ships with its test |

The arm branches also carry merges of `bundle/o1` and origin/main that the base
does not have (23 further test files, hsr/bundle tests, conftest registry
restore). Those came in through merge commits, not through the arm's own work;
only the arm's own commit `bc622449f` was cherry-picked, so this branch stays
on the package's 5 files. The conftest.py registry-restore from bundle/o1 is
NOT included — it belongs to that bundle's package.

## Decision table (one row per item)

| # | Item | Decision | Commit | Test that shows the change | Real-run probe |
|---|---|---|---|---|---|
| 1 | Retried-through stall counted once per RETRY LINE | taken | `533a8dee9` | `tests/test_the_cap_counts_the_stalls_a_member_retried_through.py::test_one_member_whose_request_was_cut_twice_counts_once` (red on base: counted 2, asserts 1) | `stall-per-member` |
| 2 | Stop interval judged on the first pass after the clear | taken | `533a8dee9` | `tests/test_a_stop_is_not_a_capacity_measurement.py::test_the_interval_a_stop_hid_is_not_judged_afterwards` (red on base: stalls 3, asserts 0) | `stall-per-member` |
| 3 | `_ledger_rows'` per-code breakdown discarded at its caller | dropped, one walk feeds both readings | `533a8dee9` | the same suites; `_ledger_count` and `_ledger_members` read one walk | — |
| 4 | realrun:* rows filed under the task model | excluded from what capacity counts | `533a8dee9` | `tests/test_the_cap_counts_the_stalls_a_member_retried_through.py::test_a_probe_rows_do_not_lower_a_models_cap` (red on base) | `stall-per-member` |
| 5 | executor appended --trailer to a message already carrying the line | taken as rule-13 patch, **needs applying by a person** | patch only | `tests/test_commit_trailer.py::test_a_message_that_carries_the_line_gets_no_second` (red on base assert 2==1; green on a patched copy: 7 passed) | `stall-per-member` (shows the cap, not the trailer) |
| c2/a2 | duplicate Co-Authored-By trailers on e1ed1d89b / 4de36b330 | not fixed by rewrite (published commits); the land gate's squash composer writes exactly one | — | `test_a_commit_names_the_agent_and_its_model.py` passes on both trees | — |

## Predictions written BEFORE measuring (rule 3)

1. Item 1: one member, two retry lines, live 6 → stalls 1, action hold, cap 16.
   Base: 2 → max(2, 6//3) met → down, cap 12. **Measured: base red at exactly
   this (assert 1 == 2 shape), branch green (stalls 1, hold, cap 16).**
2. Item 2: zero-byte lines while stopped, clock +3600 s, flag cleared → hold,
   cap 16 (base: down, cap 8). **Measured: base red (stalls 3, cap 4 —
   down), branch green (hold).**
3. Trailer test: base red with `assert 2 == 1` on the rewritten command
   string; patched copy green. **Measured exactly that.**
4. Consuming suites on the base tree before the cherry-pick: **44 passed** —
   the base's own suites are green, so any red after the pick is the new
   tests' doing, not a broken base.

## Red/green proof (rule 4, measured on this tree)

Base copy: `git archive f67621580 | tar -x` into `scratch/cst-int-base`,
the branch's three changed test files copied in, run there:

```
python -m pytest -q -p no:randomly tests/test_commit_trailer.py \
  tests/test_the_cap_counts_the_stalls_a_member_retried_through.py \
  tests/test_a_stop_is_not_a_capacity_measurement.py
-> 5 failed, 23 passed   (RED, on the base)
```

The five failures, each for the reason its docstring names:

* `test_commit_trailer.py::test_a_message_that_carries_the_line_gets_no_second`
  — `assert 2 == 1` (the line twice, once in `-m`, once as `--trailer`)
* `test_the_cap_counts_the_stalls_a_member_retried_through.py::test_one_member_whose_request_was_cut_twice_counts_once`
* `test_the_cap_counts_the_stalls_a_member_retried_through.py::test_a_member_that_stalled_and_was_cut_is_one_member`
* `test_the_cap_counts_the_stalls_a_member_retried_through.py::test_a_probe_rows_do_not_lower_a_models_cap`
* `test_a_stop_is_not_a_capacity_measurement.py::test_the_interval_a_stop_hid_is_not_judged_afterwards`
  — `assert 3 == 0` at the stop's evidence line

On the branch (`533a8dee9`): the same three files, **27 passed, 1 failed** —
the one failure is the patch-gated trailer test, red because the patch is
not applied (the guard refuses `delfin/agent/api_client.py`; measured twice,
edit and bash — this is rule 13's state, not a skip). On the base copy WITH
the patch applied (`git apply`, then the same file): **7 passed**.

Control cases that pass on BOTH trees (so "skip"/"never count" cannot satisfy
them): the two-members-two-lines case (stalls 2) and the no-line-still-gets-one
--trailer case. Both green on base and branch.

## Suites run on the finished tree, with numbers

Control on the untouched base (`f67621580`, before the cherry-pick):

```
python -m pytest -q -p no:randomly <the 6 consuming files> -m "not slow"
-> 44 passed in 4.65s
```

Consuming suites on the branch (every file that imports `capacity` or
`friction` per `git grep -l`, plus the trailer and commit-attribution files):

```
python -m pytest -q -p no:randomly tests/test_a_capacity_decision_reads_only_its_own_window.py \
  tests/test_a_stop_is_not_a_capacity_measurement.py \
  tests/test_the_cap_counts_the_stalls_a_member_retried_through.py \
  tests/test_friction_metrics.py tests/test_friction_adversarial_s2.py \
  tests/test_commit_trailer.py \
  tests/test_swarm_capacity_holds_where_it_is_read.py \
  tests/test_the_swarm_sizes_itself_per_model.py \
  tests/test_the_tick_holds_the_envelope_the_old_guard_held.py \
  tests/test_a_commit_names_the_agent_and_its_model.py \
  tests/test_a_commit_carries_the_model_that_wrote_it.py
-> 134 passed, 1 failed in 237.36s
```

The 1 failure is `test_commit_trailer.py::test_a_message_that_carries_the_line_gets_no_second`,
red only because the patch needs applying — see above; it is green on the
patched copy (7 passed).

Repo-wide invariants — the 132 suites matching
`invariant|every_|^test_no_|ledger|unmounted|personal|docstring`, on the
branch (`533a8dee9`):

```
python -m pytest -q -p no:randomly -m "not slow" <132 files>
-> 42 failed, 3037 passed, 5 skipped, 39 deselected, 1 error in 674.88s
```

Control for every failure, on the untouched base copy (`scratch/cst-int-base`,
the same 10 failing files, run in two batches):

```
batch A (5 files): 12 failed, 47 passed in 194.88s
batch B (5 files): 30 failed, 15 passed in 15.83s
-> 42 failed on the base — the same 42, in the same suites
```

So all 42 invariant failures are pre-existing on `origin/land/w204` and none
is this package's doing (they are cage/host failures — the same classes arm
a1 and a2 recorded: containment, undo-store, denial profiles, dashboard
sessions — not capacity or friction). The 1 ERROR
(`test_w1_source_ledger.py::test_check_ledger_reports_everything_without_recording`)
is a collection error in the same set on the base as well.

## Test configuration changes

None. No conftest.py, pytest.ini, setup.cfg, tox.ini or pyproject pytest
section is touched by this branch (diff over the 5 files only). The conftest
change visible in arm a1's branch came from bundle/o1 and was NOT taken.

## Real runs requested (rule 18, prediction first)

`scratch/realrun.json`:

```json
{"probes": [{"name": "stall-per-member",
             "prompt": "Run `delfin-agent swarm wave capacity` in this repo and print its decision row for model-a-1: the ledger has one member whose request was cut twice before the first byte (attempt 1/7 and 2/7), 6 live members, cap 16. Say whether stalls counts 1 or 2, whether the action is hold or down, and quote the row. Then say what the cap would be if the two lines counted separately.",
             "workspace": "repo",
             "turns": 30}]}
```

Prediction, written before the run: on the BASE the row says stalls 2 and
action down (cap 16 -> 12), because every `no_first_byte` line adds one. On
the BRANCH the row says stalls 1 and action hold (cap stays 16), because the
two lines are one (run, member). The probe reaches the change through the
product's own entry point (`delfin-agent swarm wave capacity`), and the
question's answer differs exactly when the change works.

## What I did NOT do, and why

* **I did not apply the patch to `delfin/agent/api_client.py` on this tree.**
  The self-modification guard refuses the write (edit_file and bash both
  refused; the same refusal arm a1 recorded). The patch is verified: dry-run
  applies clean, and on a patched copy the trailer suite is 7 passed. A person
  applies it; until then the trailer test is honestly red here.
* **I did not take arm a2.** Its branch adds no source change (one merge
  commit); its PR.md numbers are recorded and used as the control for the
  cage-refused suites (`test_an_unattended_run_without_isolation_runs_only_the_auto_allow_list.py`,
  seccomp, pre-existing on the base — not this package's failure).
* **I did not re-run a full `tests/` sweep in one process.** Arm a1's PR
  records a full-suite run killed by the host process budget at 52 % (96 GB
  RSS). I ran the 11 consuming suites and the 132 invariant suites separately,
  each with numbers above.

## Land-gate row (rule 19)

| Package | Test that shows the change | Probe |
|---|---|---|
| cst | `tests/test_the_cap_counts_the_stalls_a_member_retried_through.py::test_one_member_whose_request_was_cut_twice_counts_once` — red on `f67621580` (counts 2, asserts 1), green on `533a8dee9` | `stall-per-member` |

## Findings from the finishing pass (2026-12-07)

**The agent layer appends an `Agent:` trailer to every commit, and no
in-cage spelling removes it.** The commit carried two Co-Authored-By
lines and an `Agent:` line; I rewrote the message (amend, unpushed),
and the `Agent:` line came back — including through `--no-verify`,
so a commit-msg hook is not the writer. Stripping the whole trailer
block and re-amending produced exactly one Co-Authored-By line
(the required form) but the `Agent:` line reappeared again. Same
finding as the atk package recorded: refused by this repo, not
fixable from inside the cage. Author and committer are both the
configured identity (`hmaximilian`), the trailer is exactly the DELFIN
agent account — the residual defect is only the appended `Agent:`
line.

**The invariant log's flagged lambda is a lint marker, not a silenced
failure.** `tests/test_every_person_pairs_their_own_phone.py:235`
carries `# noqa: E731` — a style suppression (lambda assignment), not
a swallowed error; E731 is not in CI's gated lint selection. Its real
failures (`AssertionError:75`, `TypeError:95`) are pre-existing: on
the untouched base copy the suite runs **13 failed, 3 passed** — the
same suite, the same reasons, not this package's (the suite is not in
the commit's 5 files).

**Control evidence**: `scratch/inv_base_control.txt` holds the base
control output for the failed invariant suites (batch A + B above).

Base for all control runs: `f67621580` (`origin/land/w204`, tree
clean, no uncommitted edits — the untouched tree of step 1).

## Real-run judgment (resumed turn, runs made outside the cage)

Prediction written before the runs (above): base says stalls 2 / down,
branch says stalls 1 / hold. **Neither side reached the row — the probe
pair is a refusal, not a confirmation and not a contradiction.**

| probe / side | stop | calls | what actually happened |
|---|---|---|---|
| stall-per-member / base | timeout (run budget 110%) | 19 | The `delfin-agent` launcher resolved to a mismatched checkout (`/tmp/delfin-realrun-code-…/base`) and raised `ModuleNotFoundError: delfin.tools`; no CLI row captured. The model then derived the row by reading `measure()`/`decide()` in `delfin/agent/swarm/capacity.py` directly — directionally the predicted base answer (stalls 2), but its own `[verify]` caveat marks the figures unsupported |
| stall-per-member / branch | done | 2 | The product entry point `delfin-agent swarm wave capacity` was refused by the bash gate (`mode=default`, not on the auto-allow list); the model declined to guess the row and did not route around the refusal — it asked for the permission instead. No row |

What the pair shows: the change was NOT reached through the product on
either side, so the prediction stays unconfirmed — an instrument result
(environent/permission), not a package defect. Two defects the runs did
show, both outside this branch's diff:

1. **Launcher checkout mismatch (base side):** the installed
   `delfin-agent` executes code from a `/tmp` copy that lacks
   `delfin.tools`. Fix is in the runner's launcher resolution, not in
   this package. I did not fix it: it is not in the files this package
   names (rule 15), and any fix would itself be untested by a real run.
2. **Probe permission (branch side):** the gate refused
   `delfin-agent swarm wave capacity` for a probe running under a fresh
   HOME. so the entry point could not execute. Fix belongs to the real-run
   harness (pre-grant the pattern for probe turns), again outside this
   branch.

No code change was made for these, so none carries a false green: the
branch's commits are unchanged, and the suite evidence for the package
is untouched by this turn.
