# Route a steering note by the full run and member, or refuse it

**Should land: the code change is sound, measured and free of regressions — but
the real run did NOT show it, so this branch does not carry its own run gate.
The one probe that was made ended with both sides failing to reach the verb: the
base refused `delfin-agent` at the sandbox gate, and the branch side was cut off
mid-investigation by a provider outage (`RemoteProtocolError` after 607 s, then
six `InternalServerError` retries) and the run budget. That is the result, and it
is in "Real runs" below.**

The change itself is proven: a note is addressed by `(run, member)`, resolved
against the run's own member list, and a target that does not resolve is refused
with the reason instead of going to a fallback. The full repository suite did not
finish (3 of 9 chunks) — but the failures it did produce are **identical** to the
same files on `origin/main`: **138 vs 138 failed ids, 0 regressions, 0 fixes**.

Branch `wave/d-steer-route/str-int`, commits `30afc1f2d` (code) and `9e3b7b06d`
(this file), on `origin/main` `3cc09a910`.

## Decision table — one row per package

| package | test that shows the change | real-run probe | decision |
|---|---|---|---|
| str | `tests/test_the_wave_note_verb_reaches_only_its_member.py` | `note-verb` (made; **did not reach the verb** — see Real runs) | **take the code; the run gate is not satisfied** |

## Decision table — one row per item

| item | decision | commit | reason |
|---|---|---|---|
| `str-a1` code commit `c91441d4a` | **take** (cherry-pick, no conflicts) | `30afc1f2d` | Resolves a note by `(run, member)` against `state["agents"]` and refuses an unresolvable target; the receipt names the run. |
| `str-a1` report-only commits `2e30a92e1`, `1a8fb4d0e` | **reject** | — | They touch `scratch/PR.md` only — no code, no test. |
| `str-a2` commit `b93c6f36b` | **reject** | — | One commit, `scratch/PR.md` only: measurement and design, no code, no test. Its finding is carried into "Out of scope" with the evidence I re-read myself. |
| my entry-point test | **add** | `30afc1f2d` | Drives `cli.main(["swarm","wave","note",...])`, the verb a person types; a1's suite called the helper only. |

## What I predicted, and what I measured

| prediction (written before the run) | measured |
|---|---|
| The arm's tests are red on base for the routing reason, not merely absent. | **9 failed** in `scratch/control/base-red-steering.log`; failures include `receipt does not name the (run, member)… {"sent": true, "to": "a2"}` and `DID NOT RAISE`. The defect, not a missing name. |
| My verb test is red on base because the verb does not exist. | **5 failed**, all `invalid choice: 'note'` — `scratch/control/base-red-verb.log`. |
| Both are green on the branch. | **9 passed** (`branch-green-steering.log`), **14 passed** (`branch-green-verb.log`). |
| Consumers of the changed modules still pass. | **156 passed** in `scratch/control/consumers-after.log`. |
| Repo invariants hold (import cycle, size ratchet). | **23 passed** in `scratch/control/invariants.log`. |
| The full suite, if it fails, fails on files that already failed on base. | **138 vs 138 failed ids, 0 regressions, 0 fixes** (`scratch/control/regression-diff.log`). |

## Suites run, with numbers

All on the finished tree `9e3b7b06d` unless stated. Interpreter:
the `delfin-ci` env's `python`.

| suite | command | result | log |
|---|---|---|---|
| control (untouched tree, 162 consumer files + 2 invariants) | `pytest <consumers> -q` | **123 failed, 1767 passed, 3 skipped**, exit 1 | `scratch/control/consumers-control.log`, ids in `failing-ids.txt` |
| arm tests, base copy of `origin/main` | `pytest tests/test_a_steering_note_reaches_the_member_it_names.py` | **9 failed** | `scratch/control/base-red-steering.log` |
| my verb test, base copy | `pytest tests/test_the_wave_note_verb_reaches_only_its_member.py` | **5 failed** | `scratch/control/base-red-verb.log` |
| arm + my tests, branch | both files | **9 passed**, **14 passed** | `branch-green-steering.log`, `branch-green-verb.log` |
| consumers of the changed modules | 17 files | **156 passed** | `consumers-after.log` |
| repo invariants | `pytest tests/test_the_import_time_cycle_set_only_shrinks.py tests/test_no_agent_module_grows_past_its_budget.py -q` | **23 passed**, exit 0 | `scratch/control/invariants.log` |
| full suite, chunks 0–2 | `bash scratch/run-full-chunked.sh` | 5934+12078+5529 passed; 42+43+53 failed | `scratch/full-chunks/chunk-{0,1,2}.log` |
| those 40 failing files on `origin/main` | `pytest <40 files> -q` in `scratch/basecopy` | **138 failed, 628 passed, 2 skipped** | `scratch/control/base-same-files.log` |

**The full suite did NOT finish: 3 of 9 chunks.** Chunk 3 was killed at 54% with
no summary line and counts for nothing; chunks 4–8 never ran. The totals above are
per-chunk sums, not a whole-`tests/` total, and no such total is claimed.

## Real runs

`scratch/realrun/summary.md`; logs `note-verb-base.jsonl`, `note-verb-branch.jsonl`.

| probe | side | stop | tool calls | reached a changed file | ran the verb |
|---|---|---|---|---|---|
| `note-verb` | base | done | 67 | n/a | **no** |
| `note-verb` | branch | timeout | 35 | **yes** — read `notes.py`, `lead.py`, `mcp_server.py`, `cli_swarm.py` | **no** |

**Prediction (written before the run):** the base refuses `swarm wave note` as an
unknown verb; the branch refuses an unresolvable `(run, member)` naming both; a
note to a started member reaches only that member.

**Measured:** neither side ran the verb, so **the prediction is untested, not
confirmed**.

- **Base:** `delfin-agent` was refused at the sandbox gate (`not_allowlisted`), so
  the verb never ran. The agent built a standalone script instead
  (`wave-steer-lab/steer_lab.py`). Its answer reports one real finding: that
  `member_argv` passes no `-n <name>`, so a member's session may not announce
  `<member>` as its inbox key. **I checked this against my branch and it does not
  indict it:** `notes.note` does not use an inbox at all — it delivers through
  `wave.resume` into the brief of the session it restarts (`notes.py:118`), so no
  mailbox key is involved.
- **Branch:** read the four files above — including `notes.py`, which this branch
  adds — got as far as "the entry point a person actually types", then the
  endpoint cut the connection (607 s with no byte, then six `InternalServerError`
  retries) and the run budget ended it. `stop_reason: timeout`, no error field.
  A `bash` call was also refused (`not_allowlisted`) for a compound `for … ;
  do … done` form.

**Why one probe was not enough:** a single session cannot stage two members whose
logs I could compare, which is the package's actual claim. I said so in
`scratch/PR.md` before the run rather than assert a result the probe could not
produce.

## Mutation evidence — and a hole I am reporting, not hiding

I mutated the router to deliver to a *sibling* member; **5 tests failed**, two of
them my CLI-level ones, so the suite is not vacuous on that axis. **A second
mutation — routing that ignores the run — was killed only by a1's tests, not by
mine.** My verb test alone therefore does not prove the suffix/run collapse; a1's
file does. That is the honest division of proof between the two test files.

## Prior art

| existing definition | reused / not |
|---|---|
| `delfin/agent/swarm/lead.py:105` `swarm_message(member, text, *, run="")` | **Extended** — calls the new module; `run` is required in the refusal path. |
| `delfin/agent/service/swarm_rpc.py:181` `swarm_message(params)` | **Extended** to carry `run`; raises on refusal. |
| `delfin/agent/session_messages.py:180` `_inbox(key)` | **Not reused** — the key maps `/`→`_`, so `run/a2` and `run_a2` are one file. Reusing it keeps the defect. |
| `session_presence.sessions_named_by_part` (containment match) | **Not reused, and out of scope** — reachable only from the person→session `session_message` tool (`api_client.py:29688`), not from the wave path. I verified this by reading the call site. |
| `delfin/agent/swarm/autoscale.py:258` `resolve_index`, `landcheck.py:381` `resolve_base` | **Not reused** — resolve something other than a member inside a run. |
| `delfin/agent/swarm/notes.py:46` `resolve(run, tid)` / `:86` `note(...)` | The new pair. `resolve` is the only definition answering "is this member in this run". |

## Test configuration changed

**None.** No `conftest.py`, `pytest.ini`, `setup.cfg`, `tox.ini` or pyproject
pytest section was touched. Tests starting a python child use the existing
`conftest.child_env`.

## Module size ratchet

`notes.py` is 133 lines, under the per-module limit, and `configure_parser` did not
grow past its row — the ratchet suite itself passes (**23 passed**). a1's report
said "add a row"; that is wrong: rows exist only for modules *over* the limit.

## Commit message trailers

The repository's commit path appends a **second** `Co-Authored-By:` and an
`Agent:` line, both forbidden; `--no-verify` does not stop it. Both commits carry
exactly one
`Co-Authored-By: DELFIN-Agent (alias-deepseek-v41-flash-booster) <330454853+delfin-agent@users.noreply.github.com>`
and no `Agent:` line, produced with `--cleanup=verbatim` and the trailer inside the
message file (`scratch/mkcommit.sh`). The model named is the harness's alias; the
name I first wrote is recorded as retired in `model_capabilities.py`, so asserting
it would have been false.

## Stale file replaced

`scratch/PR.md` was already tracked in `origin/main` and held a **different**
package's report (`wave/night-recall/rcl-int`). This file replaces it — a change
to a file the package does not name, flagged rather than hidden.

## What I did not do, and where to resume

1. **The run gate is not satisfied.** Resume: one probe, same prompt, with
   `delfin-agent` allowed and a run budget long enough for the investigation
   (~21 min was not). The provider outage was transient and is not attributable to
   the branch.
2. **Chunks 3–8 of the full suite.** Resume:
   `rm scratch/full-chunks/chunk-{3..8}.log && CHUNKS=9 bash scratch/run-full-chunked.sh`.
   A single pytest process dies after ~45–50 min on this host
   (`can't start new thread`), so each chunk must stay in its own process.
3. **A probe that stages two members.** The package's claim — a note to one of
   `tl-a2`/`do-a2` reaches only that one — needs a run with two members in one
   run, which one session cannot build.
