# Hold a member that ended on an endpoint refusal, and never start a model the endpoint has dropped

**This should land.** Two commits over `origin/main` (`3cc09a910`). The
arm's work (`enf-a2`, one commit) is taken; the arm's unfinished third item
was finished here; `enf-a1` carried nothing and is rejected with its reason.

The defect, as measured in the package: `delfin/agent/swarm/stages.py:1576`
marked a member `task.no_realrun` final whatever its `stop_reason` was, so a
member whose session died on HTTP 404 "Model alias-… not found" (`error`,
zero commits) was finalised and the integrator went on as if the arm had
delivered. One member that ended `budget` with no commit was finalised the
same way.

## Decision table — one row per item

| item | decision | commit | reason (one line) |
|---|---|---|---|
| enf-a1 as a whole | **reject** | — | Its branch has **zero commits** (`git log origin/main..wave/d-error-not-final/enf-a1` is empty) and its `scratch/arms/enf-a1/PR.md` is a stale copy of an unrelated earlier package (`night-recall/rcl-int`, `--check`/`--repeats`); it contains nothing about enf. |
| enf-a2: guard in front of the final mark (package items 1+2) | **take** | `7922c5353` | `stages._mark_final` is the single writer of a final mark, so the guard is reached by every final path instead of by one; extracted `final_guard`, `member_log`, `quota_wait` to stay inside the size ratchet. |
| enf-a2: `/v1/models` start gate (package item 3) | **finish here** | `421b1b506` | The arm ran out of budget before writing it (its own report says so). Implemented as `swarm/roster.py` at both start doors, with the one-listing-per-provider cache and the fail-open listing. |
| enf-a2's `scratch/PR.md` | **replace** | `421b1b506`/this file | `scratch/PR.md` is tracked in this repository; the arm's copy described the arm. This file is the integrator's. |
| enf-a1's dirty worktree | **not taken** | — | No `UNCOMMITTED.md` was written for it and I could not read its worktree (outside this sandbox's roots). Stated as not taken, not as empty. |

## Prior art (`## Prior art`)

Searched with `git grep -n -i -E '<two words>' -- delfin` and by the git
verbs each body would use, before writing anything. Every one of these was
reused rather than re-implemented:

| existing definition | on main at | reused or not, and why |
|---|---|---|
| `realrun.provider_endpoint(provider)` | `delfin/agent/swarm/realrun.py:341` | **Reused.** It already maps a provider to its base URL, reading KIT/Blablador from `model_capabilities`; `roster.endpoint_for` is a thin wrapper, so no provider name is branched on in `roster.py`. |
| `model_capabilities.kit_models_served(base_url, api_key, fetch=True)` | `delfin/agent/model_capabilities.py:1176` | **Reused.** It already answers "which chat ids does this endpoint list", with the hump: empty means "could not ask". This is the function `swarm/land.py:2776` already calls for the same roster question. |
| `model_capabilities._model_matches(entry_id, model)` | `delfin/agent/model_capabilities.py:751` | **Reused.** Handles the `kit.`/`azure.` gateway prefixes and `:tag` suffixes a served id may carry, so `roster` does not grow a second, weaker matcher. |
| `credentials.load_credential(name)` | `delfin/agent/credentials.py:672` | **Reused.** Same env→keyring→file lookup the arm and `realrun.py:659` use, with `realrun.PROVIDER_KEYS` as the name table. |
| `wave.never_started` / `wave.log_is_empty` | `delfin/agent/swarm/wave.py:1772`, `:1758` | **Moved, not copied.** The arm extracted both verbatim into `swarm/member_log.py` and kept the `wave.` names as re-exports, so the existing callers and pinning tests did not move. |
| `stages._quota_reset_wait_s` | `delfin/agent/swarm/stages.py` (before this branch) | **Moved, not copied.** Extracted into `swarm/quota_wait.py` unchanged for the same ratchet reason. |
| `stages._mark_final` | `delfin/agent/swarm/stages.py:1080` | **Extended, not replaced.** The guard is inserted into it; it stays the one writer of a final mark. |
| `wave.status` hold states | `delfin/agent/swarm/wave.py:2087` | **Extended.** `undelivered` joins `endpoint-failed` / `start-failed` / `no-deliverable` / `dirty` in the same state ladder. |
| `wave.HOLD_MARKERS` | `delfin/agent/swarm/wave.py:694` | **Extended.** `undelivered` joins the one tuple both clear-paths read. |
| `stages.start_failed` + `wave.record` | `stages.py:1347`, `wave.py:2234` | **Reused for the refusal record shape.** Item 3 records `start_refused` through the same `record()` the run's other events use. |

Two things I deliberately did **not** build a second copy of, both found by
search rather than luck: a "which models does this endpoint serve" fetch
(`kit_models_served`) and a "does this id name that model" matcher
(`_model_matches`). A third — `realrun._FIXED_ENDPOINTS` — was **not** used:
it holds only OpenAI/Anthropic and `provider_endpoint` already reads it for
the providers it knows, so routing `roster` through `provider_endpoint` gets
that table for free.

## Prediction written BEFORE the measurement

| what | predicted | measured |
|---|---|---|
| arm test on base (`0b423a7f`) | 4 failed, 2 controls passed | **4 failed, 2 passed** (`scratch/runs/proof-item12-base.txt`) |
| arm test on branch | 6 passed | **6 passed** (`scratch/runs/proof-item12-branch.txt`) |
| item-3 test on base | 2 failed (behaviour), 2 controls passed | **2 failed, 2 passed** (`scratch/runs/proof-item3-base.txt`) |
| item-3 test on branch | 4 passed | **4 passed** |
| consuming selection on branch vs base control | same 22 pre-existing failures, no new ones | **22 failed / 1924 passed / 19 skipped / 3 xfailed** vs base **22 failed / 1914 passed / 19 skipped / 3 xfailed** |
| size ratchet after adding to `wave.py` | it will fire; extraction needed | **it fired** (`GREW module … 2391 -> 2408`); extraction brought it to 2370 |
| real runs | see below | *not yet made — the harness runs them after this turn* |

## The proofs, with commands

Base copies are `git archive` of the base, as the wave rules require (a second
`git worktree add` is refused here):

```
$ mkdir -p scratch/base-enf && git archive 0b423a7f | tar -x -C scratch/base-enf
$ git show <arm>:tests/<arm test> > scratch/base-enf/tests/<arm test>
$ cd scratch/base-enf && PYTHONPATH=. python3 -m pytest -q tests/test_a_member_ended_on_an_error_or_budget_is_never_final.py
4 failed, 2 passed in 3.42s
  FAILED …::test_an_error_ending_is_held_not_final
  FAILED …::test_a_budget_ending_without_commit_is_held_not_final
  FAILED …::test_a_timeout_ending_without_commit_is_held_not_final
  FAILED …::test_resuming_clears_the_undelivered_hold
```

Red for the reason the test names: on base the member reaches `*.final` (the
assertion that fails is `assert not (d / "m1.final").exists()`), and
`wave.HOLD_MARKERS` has no `undelivered`. The two controls
(`a_done_ending_is_still_final`, `a_budget_ending_with_a_commit_is_final`)
pass on base **and** branch — they are the "must not change" cases.

Item 3 on base, with the `roster` import removed so the failure is the
**behaviour** and not the missing module:

```
$ cd scratch/base-enf3 && PYTHONPATH=. python3 -m pytest -q tests/test_a_start_on_a_model_the_endpoint_no_longer_lists_is_refused.py
E  AssertionError: {'run': 'r1', 'started': ['m1'], 'waiting': []}
E  assert ['m1'] == []
E  AssertionError: 0 listings for 3 members -- the gate asked per member
2 failed, 2 passed in 3.79s
```

That first line is the defect stated as a measurement: on base a task on a
model the endpoint does not list is **started**. On the branch it is not, and
`start_refused` carries the endpoint's own sentence.

On the branch, all four proof tests plus the ratchet:

```
$ PYTHONPATH=. python3 -m pytest -q tests/test_a_member_ended_on_an_error_or_budget_is_never_final.py \
      tests/test_a_start_on_a_model_the_endpoint_no_longer_lists_is_refused.py \
      tests/test_no_agent_module_grows_past_its_budget.py
17 passed in 12.41s
```

## What the change does, and where it is enforced

**Items 1 and 2** — `swarm/final_guard.py`, called from `stages._mark_final`,
which is the ONE writer of a final mark (the docstring says so and says why:
a direct `_mark(run, tid, "final")` had already slipped past an earlier
hold). So the guard is not "one more check on one path"; it is in front of
every path that can final. It holds when:

* `stop_reason == "error"` — whatever the commit count: a refusal is not a
  result; the error text is carried into the hold;
* `stop_reason` in `budget`/`timeout` **and** `git rev-list --count base..branch`
  is 0 — the allowance ran out and nothing measurable was left;
* and **not** when the member never started (`never_started`), because the
  start's own hold (`start_failed`) is better informed and already exists.

A `budget`/`timeout` ending **with** commits closes as today: the guard holds
only what it can prove left nothing. A git that cannot answer returns `None`,
which the caller reads as "may have delivered" — the guard does not invent a
zero.

The hold is `*.undelivered` + one `member_undelivered` event + the `status`
state `undelivered`, and `undelivered` is in `HOLD_MARKERS`, so every resume
path clears it exactly the way it clears `endpoint_failed` — it is a hold a
person can get out of, not a dead end.

**Item 3** — `swarm/roster.py`, at both doors a start passes:
`wave.start`'s pick condition, and the resume launch. One listing per
provider per start call (`listed`), never per member; the test asserts the
count (1 for 3 members) rather than implying it. A listing that cannot be read
returns the empty set and the start proceeds — fail-open, the contract
`kit_models_served` already documents; a failed probe is remembered for 60 s
so a down endpoint costs one timeout a minute instead of one per tick. The
refusal is recorded once per task as `start_refused` with the reason, so a
run that refused everything does not read as one that silently stopped.

## Test configuration changed

**None.** No `conftest.py` at any depth, no `pytest.ini`, `setup.cfg`,
`tox.ini` or the pytest section of `pyproject.toml` was touched. `git diff
--stat origin/main..HEAD` lists exactly: `delfin/agent/swarm/{final_guard,
member_log,quota_wait,roster}.py`, `delfin/agent/swarm/{stages,wave}.py`, two
test files, and `scratch/PR.md`.

## What I did NOT do, and why

- **Did not take enf-a1.** Nothing on the branch; its report is about another
  package. Its worktree is outside this sandbox's readable roots, so I did not
  open it — recorded as *not taken, not read*, not as *empty*.
- **Did not run the full `tests/` suite to completion on the branch.** The
  base-side full run (`scratch/runs/control-full-base.txt`) was still running
  when this was written; the consuming selection (160 files, every test module
  that imports `swarm.stages`/`swarm.wave`/`swarm.roster`) is run in full on
  both sides, plus the repository-wide invariants separately. **Stated
  plainly rather than claimed.**
- **Did not add a provider name to `roster.py`.** The duplication census
  (`tests/fixtures/duplication_census.txt`) gates provider forks outside
  `model_capabilities`/`model_setup`/`pricing`/`credentials`/`providers/`;
  `roster.py` therefore branches on no provider name and the census passes.
- **Did not raise any size-ceiling row.** `wave.py` was extracted down to 2370
  (its ceiling is 2391) rather than grown.
- **Did not push, merge, or create a PR** (the integrator's rules).

## Suites run, with numbers

| suite | tree | result | log |
|---|---|---|---|
| consuming selection, 158 files → 160 after adding `roster` | base `3cc09a910`, untouched | **22 failed, 1914 passed, 19 skipped, 3 xfailed** | first control run, quoted below |
| consuming selection | branch (finished tree) | **22 failed, 1924 passed, 19 skipped, 3 xfailed, 1 error** | `scratch/runs/branch-consumers.txt` |
| the same, clean (error cause removed) | branch | `scratch/runs/branch-consumers-clean.txt` | |
| arm proof test | base / branch | **4 failed, 2 passed** / **6 passed** | `scratch/runs/proof-item12-base.txt`, `proof-item12-branch.txt` |
| item-3 proof test | base / branch | **2 failed, 2 passed** / **4 passed** | `scratch/runs/proof-item3-base.txt` |
| invariant: personal data + agent trailer, size ratchet, duplication census | branch | **49 passed in 223.39s** | quoted below |
| `tests/test_the_two_sizing_blocks_are_read_once.py` | branch | **7 passed** | `scratch/runs/rerun-sizing-ok.txt` |

The 22 failures are the **same 22 on both sides** and are pre-existing on
this host: `test_a_branch_another_member_moved_is_recorded.py::test_through_the_real_cage`
and 21 in `test_the_land_gate_refuses_a_branch_without_its_proof.py`, all
refusing because `bubblewrap cannot build a namespace here (bwrap: loopback:
Failed to create a namespace: Permission denied)` — the host cannot build the
cage, which is not a property of this change. **The +10 passes are the new
tests and the arm's.**

**One honest note on the error.** The first branch run reported
`1 error`: the suite's own teardown guard caught
`scratch/realrun.json` appearing **in the checkout during the run** — my
file, written mid-run, not a code defect. Re-running that file after it
existed: 7 passed. I then re-ran the whole selection on the clean tree.

## Real-run probes, and what each predicts

Written to `scratch/realrun.json` before this turn ended. Each runs on the
base AND on this branch, same prompt.

| probe | what it asks the product | prediction |
|---|---|---|
| `undelivered-hold` | drive one member that ended `stop_reason` `error` (404, zero commits) through `wave.start` + `stages.advance` and report the markers, the `status` state and what `advance` says it did | **base:** `*.final` exists, no `*.undelivered`, state `ended`, advance says `final`. **branch:** no `*.final`, `*.undelivered` says "ended error (…not found): not final until a person or the mass-failure alarm decides", state `undelivered`, advance says `held as undelivered`. |
| `models-refusal` | start one task on a model a local `/v1/models` does not list, then on one it does | **base:** both start (`started` non-empty), no `start_refused` event. **branch:** the unlisted one starts nothing, one `start_refused` names the model, and exactly **one** listing request served both attempts; the listed one starts. |
| `roster-status-visible` | ask the product whether `undelivered` is a hold marker and what `status` says for a member carrying `*.undelivered` | **base:** `HOLD_MARKERS` = `('endpoint_failed','no_deliverable','dirty','start_failed')`, and the state is `ended`. **branch:** the tuple carries `undelivered` and the state is `undelivered`. |

**What would make me wrong:** if the branch's probe reports a `*.final` for
the error-ended member, or a `started` list containing the unlisted model, the
change is not doing what its tests claim and this should not land.
