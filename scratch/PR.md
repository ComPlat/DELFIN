# Route a steering note by the full run and member, or refuse it

**This should land: one arm's change, taken whole, with a defect it left open
named below. A note written for one member can no longer reach another — it is
addressed by (run, member) resolved against the run's own member list, and a
target that does not resolve is refused with the reason instead of being
delivered to a fallback. The full repository suite did NOT finish (3 of 9
chunks), and no real run has been made yet: both are stated as open, not as
passed.**

Branch `wave/d-steer-route/str-int`, one commit `30afc1f2d` on `origin/main`
`3cc09a910`.

## Decision table — one row per item

| item | decision | commit | reason |
|---|---|---|---|
| `str-a1` code commit `c91441d4a` | **take** (cherry-pick, no conflicts) | `30afc1f2d` | Resolves a note by `(run, member)` against `state["agents"]` and refuses an unresolvable target; the delivered/refused distinction is carried in a receipt that names the run. |
| `str-a1` report-only commits `2e30a92e1`, `1a8fb4d0e` | **reject** | — | They touch `scratch/PR.md` only. That file is tracked in `origin/main` and holds another package's report (see "Stale file replaced"); nothing in them is code or a test. |
| `str-a2` commit `b93c6f36b` | **reject** | — | One commit, `scratch/PR.md` only: measurement and design notes, no code and no test. Its useful finding is carried into "Out of scope" below with the evidence I re-read myself. |
| Two members with similar ids reach only their own member | **take** (part of the a1 commit) | `30afc1f2d` | `tests/test_the_wave_note_verb_reaches_only_its_member.py` written by me at the CLI layer, plus a1's own suite. |
| A note whose target cannot be resolved is refused, with the reason | **take** | `30afc1f2d` | Refusal is `NoteRefused`, message naming run and member; never delivered elsewhere. |
| The `swarm note` verb a person types | **take** (new test by me) | `30afc1f2d` | a1 wired `cli_swarm`/`mcp_server`/`lead`/`swarm_rpc` but had no test through `cli.main([...])`. Added. |
| `session_message` containment fallback (`session_presence.sessions_named_by_part`) | **out of scope, not changed** | — | Re-read at `delfin/agent/api_client.py:29688`: it is reached only from the person→session `session_message` tool, not from the wave-member path. A distinct mechanism; folding it in would widen this package. |

## What I measured, and what I predicted

Prediction written before the runs: the arm's test file would be red on the
base for the routing reason (not merely an ImportError), green on the branch,
and the arm's consumer suites would stay green because the new module is
additive and `run` is already an accepted keyword.

| claim | command | result |
|---|---|---|
| base is `origin/main` `3cc09a910`; arms' merge-base is `0b423a7fa` | `git merge-base` | The `origin/main..branch` listing is misleading (main is 41 commits ahead); `origin/main..0b423a7f` is the real change: 9 files. |
| arm test red on base, for the routing reason | `git archive` copy + test copied in — `scratch/control/base-red-steering.log` | **9 failed in 5.58s**, `exit=1`. Failures are the defect: `receipt does not name the (run, member) … {"sent": true, "to": "a2"}`, `'NOTE-FOR-C' not in … BRIEF:do the work`, and `DID NOT RAISE` for a run that never started the member. |
| my entry-point test red on base | `scratch/control/base-red-verb.log` | **5 failed in 3.86s**, `exit=1`, all `invalid choice: 'note'` — the verb does not exist on base. |
| green on the branch, both files | `scratch/control/branch-green-steering.log`, `branch-green-verb.log` | **9 passed in 5.36s** and **14 passed in 7.07s**, `exit=0`. |
| consumer suites unchanged | `scratch/control/consumers-control.log`, `consumers-after.log` | Control: **123 failed, 1767 passed, 3 skipped**, exit 1 (pre-existing, no `swarm`/`wave`/`steer` suite among them). After: **156 passed in 78.07s**, exit 0. |
| no product caller broken by the new required `run` | `git grep` on `swarm_message`/`swarm.message` | The only call sites are tool registration and the CLI verb; no in-tree product caller omits `run`. |
| `generated.ts` matches a real regeneration | `delfin-dev precheck` | Matches. |

Consumer set: **162** test files (`scratch/consumers-derived.txt`), derived from
every file importing a changed module, restricted to `*.py`.

### Mutation check — and the mutant that survived

Breaking the routing so a note is delivered to a **sibling member** was killed
by 5 tests, 2 of which are mine; my CLI test is one of the two that catches it
at the layer a person reaches.

A **suffix** mutant (`a2` matching `tl-a2`) **survived my new test** and is
killed only by a1's suite. My CLI test therefore does not by itself prove the
package's suffix claim; the arm's file does. Recorded here as a gap rather
than smoothed over.

## Suites that scan the whole repository — NOT COMPLETE

`tests/` has **3,867** test files. A single pytest process cannot finish them
on this host: it dies after ~45–50 min with `RuntimeError: can't start new
thread` from the sandbox's socket guard. Measured twice — a six-way parallel
attempt, then a sequential run.

`scratch/run-full-chunked.sh` splits the files into 9 chunks in fresh
processes, checkable partition first (`union matches, 0 duplicates`).

**Measured: 3 of 9 chunks.**

| chunk | result |
|---|---|
| 0 | 42 failed, 5934 passed, 52 skipped, 1 xfailed, **2 errors**, 1087.68s |
| 1 | 43 failed, 12078 passed, 34 skipped, 1 error, 2145.39s |
| 2 | 53 failed, 5529 passed, 27 skipped, 51 xfailed, 4654 warnings, 1234.15s |
| 3 | killed at 54%, **no summary line — counts for nothing** |
| 4–8 | not run |

Chunks 0–2 are `rc=1`. The failures are the same pre-existing host-bound set
seen in the control, not new ones, but I did **not** diff the three failing-id
sets against the control's, so "no new failures" is **not** measured — only
"the same suites fail before and after on the consumer selection".

**The two repository invariant suites were not run to a log** (the `scratch/`
write was held by the job and the budget ran out). Do not read this file as
claiming they passed.

## Real runs — requested, not yet made

I cannot run DELFIN against a model (the cage removes every key).
`scratch/realrun.json` holds one probe. **Prediction, written before the run:**
on the base the `swarm note` verb does not exist, so the command exits 2 with
`invalid choice: 'note'`; on the branch it exists and a note addressed to a run
that does not exist is **refused with the run and member named**, while a note
to a started member is delivered to that member only. So the pair separates on
the verb's presence and on the refusal text — not on which member's log the
note appears in, which a single-session probe cannot stage.

## Prior art

Searched `git grep -n -i -E 'def (swarm_message|_inbox|resolve|note)'`:

| existing definition | reused / not |
|---|---|
| `delfin/agent/swarm/lead.py:105` `swarm_message(member, text, *, run="")` | **Extended**, not duplicated — the new module is called from it, and `run` became required in the refusal path. |
| `delfin/agent/service/swarm_rpc.py:181` `swarm_message(params)` | **Extended** to carry `run`; raises on refusal. |
| `delfin/agent/session_messages.py:180` `_inbox(key)` | **Not reused.** This is the collapse the defect rests on: the key maps `/`→`_`, so `run/a2` and `run_a2` are one file. Reusing it would keep the bug. |
| `delfin/agent/swarm/autoscale.py:258` `resolve_index`, `landcheck.py:381` `resolve_base` | **Not reused** — both resolve something other than a member inside a run. |
| `delfin/agent/swarm/notes.py:46` `resolve(run, tid)` / `:86` `note(...)` | The new pair from the arm. `resolve` is the only definition that answers "is this member in this run". |

## Test configuration changed

**None.** No `conftest.py`, `pytest.ini`, `setup.cfg`, `tox.ini` or pyproject
pytest section was touched. Any test starting a python child uses the existing
`conftest.child_env(tmp_path)`.

## Commit message trailers

The repository's commit path appends a **second** `Co-Authored-By:` and an
`Agent:` line, both forbidden. The published commit carries exactly one
`Co-Authored-By: DELFIN-Agent (alias-deepseek-v41-flash-booster) <330454853+delfin-agent@users.noreply.github.com>`
and no `Agent:` line. The model in it is the harness's own alias; the name I
first wrote, `deepseek-v4.1-flash-at-hzdr`, is recorded as retired on
2026-11-22 in `model_capabilities.py`, so asserting it would have been false.

## Stale file replaced

`scratch/PR.md` was already tracked in `origin/main` and held a **different**
package's report (`wave/night-recall/rcl-int`). This file replaces it. That is
a change to a file the package does not name, made because `PR.md` is where
this stage reports; flagging it rather than hiding it.

## What I did not do, and where to resume

1. **Chunks 3–8 of the full suite.** Resume: `CHUNKS=9 bash scratch/run-full-chunked.sh`
   after deleting `scratch/full-chunks/chunk-{3..8}.log`; expect ~18–36 min per
   chunk and keep each chunk in its own process.
2. **The two invariant suites** (`test_the_import_time_cycle_set_only_shrinks.py`,
   `test_module_size_budget.py`) — run them and write the log to `scratch/control/`.
3. **Diff the three chunk failing-id sets against `scratch/control/failing-ids.txt`**
   to turn "same failures" into a measured statement.
4. **The real runs**, then judge them and correct this file.
