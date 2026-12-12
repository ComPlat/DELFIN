# Route a steering note by the full run and member, or refuse it

A wave member is addressed by its full `(run, member)` pair. A bare member id is
one address for the same id in every run that composes it, and the presence key
it used to be written to is a lossy filename (`run/a2` and `run_a2` are one
file), so a note meant for one member could reach another run's member without
saying so. `delfin/agent/swarm/notes.py` resolves the pair exactly against the
run's own member list and refuses everything it cannot resolve **with the
reason**, delivering to nobody. Three entry points reach it, so it is a
capability and not dead code.

## Decision table — one row per package

| package | test that shows the change | real-run probe | decision |
|---|---|---|---|
| `str` | `tests/test_the_wave_note_verb_reaches_only_its_member.py` | `note-verb` (requested in `scratch/realrun.json`) | **landed** — 3 package commits plus two landing merges |

## Decision table — one row per item

| item | decision | commit | reason |
|---|---|---|---|
| `str-a1` code commit `c91441d4a` | **take** (as integrated, no conflict) | `30afc1f2d` | Resolves a note by `(run, member)` against `state["agents"]` and refuses an unresolvable target; the receipt names the run. |
| `str-a1` report-only commits `2e30a92e1`, `1a8fb4d0e` | **reject** | — | `scratch/PR.md` only: no code, no test. |
| `str-a2` commit `b93c6f36b` | **reject** | — | One commit, `scratch/PR.md` only: measurement and design, no code, no test. |
| the integrator's entry-point test | **take** | `30afc1f2d` | Drives `cli.main(["swarm","wave","note",...])`, the verb a person types; the arm's suite drove the helper only. |
| the land merge | **keep one branch** | `74884acb4` | `git merge --no-ff wave/d-steer-route/str-int` on this worktree's own branch; no second branch was created. |
| the base sync | **merge current main** | `d26e6cd3e` | `origin/main` advanced 5 commits mid-landing (the dashboard size ratchet); merged before judging the bundle, no conflict. |

## What I predicted, and what I measured

Predictions below are written **before** the land duty's run. The "measured"
column is filled from the duty's own record (`scratch/landtest/result.json`) —
never from a result I wrote myself.

| prediction (written before the duty ran) | measured |
|---|---|
| The bundle applies to current main with no conflict, and main's ratchet rows survive. | **Confirmed by the merge itself:** `git merge` exit 0; `tests/fixtures/module_size_budget.txt` is 138 lines and `tests/test_no_agent_module_grows_past_its_budget.py` is 255 lines, byte-identical to main's after the merge. |
| The added tests are RED on `origin/main` for the reason each states: the `note` verb does not exist, so argparse answers `invalid choice: 'note'` (exit 2) and nothing is delivered; and a bare member id is accepted instead of refused. | **Pending** — the duty runs every added test function on the base. |
| The added tests PASS on the merged branch. | **Pending** — the duty runs them on the bundle. |
| The suites that consume the changed modules still pass on the bundle. | **Pending** — the duty runs them; a hand-picked selection by me is exactly what this stage replaces. |
| Mutating the routing (deliver to a sibling; ignore the run) is killed by the added tests. | **Pending** — the duty mutates the decisive lines one at a time. |
| The size ratchet still holds on the bundle. | **Measured on the merged tree:** `configure_parser` 337 lines against its 344 ceiling, `notes.py` 133 against the 1500 module limit, no other touched file near a limit. |

## Prior art

Searched with `git grep -n -i -E` over `delfin/` for the concept and for the
names a solution's body would use (`resolve`, `note`, `_inbox`, `member`, `run`).

| existing definition | reused / not |
|---|---|
| `delfin/agent/swarm/lead.py:105` `swarm_message(member, text, *, run="")` | **Extended** — calls the new module; `run` is now part of the address. |
| `delfin/agent/service/swarm_rpc.py:181` `swarm_message(params)` | **Extended** to carry `run`; raises on refusal. |
| `delfin/agent/session_messages.py:180` `_inbox(key)` | **Not reused** — the key maps `/`→`_`, so `run/a2` and `run_a2` are one file. Reusing it keeps the defect. |
| `session_presence.sessions_named_by_part` (containment match) | **Not reused, out of scope** — reachable only from the person→session `session_message` tool, not from the wave path. |
| `autoscale.py:258` `resolve_index`, `landcheck.py:381` `resolve_base` | **Not reused** — both resolve something other than a member inside a run. |
| `delfin/agent/swarm/notes.py:46` `resolve(run, tid)` / `:86` `note(...)` | **The new pair.** `resolve` is the only definition answering "is this member in this run". |

## Changes to test configuration

**None.** No `conftest.py` at any depth, `pytest.ini`, `setup.cfg`, `tox.ini` or
pyproject pytest section is touched by this bundle; `git diff --name-only
origin/main HEAD` over the 11 changed paths shows no such file. Tests that start
a python child use the existing `conftest.child_env`.

## Real runs

Requested in `scratch/realrun.json`; the probe runs on the base and on this
branch's HEAD, same prompt and model, fresh HOME each. Probe name: `note-verb`.

**Prediction (written before the run):** on the base, asking for the command
that steers one named member of one named run yields no such verb (argparse
`invalid choice`), and a note to a member id that does not exist in the run is
not refused with the run and member named. On this branch, the same question
yields `delfin-agent swarm wave note RUN MEMBER TEXT`; a note to a non-existent
member is **refused** with the run and the member named, exit code non-zero; and
the run's log carries a `note_sent` line naming the `(run, member)` pair that
received it.

The integrator's own probe did **not** reach the verb on either side: the base
was refused at the sandbox gate (`not_allowlisted`), and the branch side was cut
off by a provider outage (607 s, then six `InternalServerError` retries) and the
run budget. That is carried here as a prediction still to be measured, **not** as
a result. The probe requested above is the re-run.

## Suites and measurements run

On the merged tree `d26e6cd3e`, by me — reading and measuring only. Every row
names its command and its output:

| what | command | result |
|---|---|---|
| size ratchet, measured on the bundle | `python3` + `ast` over the five touched modules (output: `cli_swarm.py configure_parser 337`, `cli_swarm.py file 1166`, `mcp_server.py file 476`, `notes.py file 133`, `swarm_rpc.py file 299`, `lead.py file 263`) | every value under its limit; the only row, `configure_parser`, is 337 against a ceiling of 344 |
| syntax of every changed python file | `ast.parse` over the 9 changed `.py` files | all nine print `OK` |
| main's ratchet rows survive the merge | `git show :tests/fixtures/module_size_budget.txt \| wc -l` against `git show origin/main:…`; same for the ratchet test; then `git diff --cached --stat origin/main -- …` | 138 vs 138 and 255 vs 255; the staged diff against main for those two paths is empty |
| no existing test uses the old signature | `grep -rn 'swarm_message(\|"swarm.message"' tests/*.py` | only `tests/test_a_steering_note_reaches_the_member_it_names.py` calls them, with the new shape |
| the bundle is exactly the package's files | `git diff --stat origin/main HEAD` | 11 files, +892/−250; no file outside the package's list except `scratch/PR.md` |

**Not run by me, and why:** the consumer suites, the added test functions on the
base, the mutation set and the blank-line probe are the land duty's, run caged
in its own process. I did not run them by hand — my sandbox cannot build the
cage the duty needs, and a hand-picked selection by a lander is the selection
that missed the failures CI later showed. The **full test suite is CI's**; it
runs on the pull request this branch becomes.

## What I did not do, and why

1. **Did not run the full test suite.** It is CI's by the wave's own rule; the
   lander that ran it spent hours of the critical path re-running CI.
2. **Did not cherry-pick `str-a1` or `str-a2` separately.** The integrator
   already integrated a1's code commit, and a2's single commit carried no code
   or test — both reports were `scratch/PR.md`-only.
3. **Did not apply a patch.** No report names a `scratch/*.patch` for this
   package, and no such file exists under `scratch/`.
4. **Did not revert the two intended meaning changes.** `lead.swarm_message`'s
   `run` defaults to `""` and a call without it is now refused; a `swarm.message`
   request without `run` is refused at the protocol boundary. Both are the point
   of the change, and no caller in `delfin/` passes a bare member id.
5. **Did not claim the package's original probe as evidence.** It did not reach
   the verb on either side; the re-run is requested instead.

Co-Authored-By: DELFIN-Agent (deepseek-v4.1-flash-at-hzdr, alias-deepseek-v41-flash-booster) <330454853+delfin-agent@users.noreply.github.com>
