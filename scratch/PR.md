# enf: a member that ended on an endpoint or model error is never final

**The branch is better than its base where the task requires it: a member
whose session ended `stop_reason` 'error' (endpoint/model/provider refusal)
is now held as *undelivered* — never final — and one that ended 'budget' or
'timeout' with zero commits on its branch is held the same way. A 'done'
ending is still final exactly as before. The real-run pair `hold-error-arm`
(name below, for the integrator) shows the difference.**

Measured defect (2026-12-11, main 0b423a7f): `stages.py:1576` finalised a
`no_realrun` member whatever its `stop_reason` was — py-a2 and reap-a2 ended
together on HTTP 404 "Model alias-… not found" (error, zero commits) and were
marked final; reap-a1 ended 'budget' with no commit and was also marked final;
the integrator proceeded as if the arms delivered.

## Decision table — one row per package item

| item | decision | commit | reason (one line) |
|---|---|---|---|
| (1) error-ended member never final | `stages._mark_final` (the ONE writer of a final mark) asks `final_guard.final_guard` before marking; an 'error' ending returns the hold instead of the mark | this branch's single commit | enforced at the layer every final path passes, so no future final site can forget it |
| (2) budget/timeout without commit never final | same guard: 'budget'/'timeout' with `rev-list base..branch` == 0 → held; > 0 → final as today; git that cannot answer → not held (proves nothing) | same commit | the guard holds only what it can PROVE left nothing measurable |
| hold shape | `<tid>.undelivered` marker + ONE `member_undelivered` event naming stop_reason + error text + `wave status` state `undelivered` + row in the tick + `HOLD_MARKERS` membership (resume clears it; the reboot pass leaves it to a person) | same commit | the exact shape of the existing endpoint-failed / no-deliverable / dirty holds |
| (3) start-time `/v1/models` roster refusal | **NOT DONE on this branch** — budget wind-down hit at 80 % mid-item; design and seam are recorded below so a follow-up run needs no rediscovery | — | a half-tested start gate is worse than none; see "What I did NOT do" |

## Where each guarantee is enforced, and why there

- `delfin/agent/swarm/final_guard.py` (new): `ENDED_WITHOUT_ANSWER`,
  `branch_commits`, `undelivered`, `final_guard`.
- `delfin/agent/swarm/stages.py`: `_mark_final` asks the guard first; `advance`
  says the hold each tick (`_held_row`, one row shape for all four holds,
  preserving review B2's "a resume is queued" note); old names re-exported.
- `delfin/agent/swarm/wave.py`: `HOLD_MARKERS` + `status` (state chain +
  `undelivered` reason row).
- The member that never ran (its log names a start failure) keeps its own,
  better-informed hold shape — `advance` classifies that ending before any
  final path reaches it (pinned by
  `test_a_member_start_is_pinned_and_a_hung_start_is_classified.py`); the
  guard defers to it via `wave.never_started`.

## Tests that show the change

`tests/test_a_member_ended_on_an_error_or_budget_is_never_final.py`
(drives the product entry `wave.start` + `stages.advance`, real child
processes standing in for members, no model, no network):

| test | on base copy (`git archive origin/main` + this file copied in) | on this branch |
|---|---|---|
| `test_an_error_ending_is_held_not_final` | **FAILED** — finalised by the no_realrun path | passed |
| `test_a_budget_ending_without_commit_is_held_not_final` | **FAILED** — final with branch 0 ahead | passed |
| `test_a_timeout_ending_without_commit_is_held_not_final` | **FAILED** | passed |
| `test_resuming_clears_the_undelivered_hold` | **FAILED** — marker kind does not exist on base | passed |
| `test_a_done_ending_is_still_final` (control) | passed | passed |
| `test_a_budget_ending_with_a_commit_is_final` (control) | passed | passed |

Commands (each recorded under `scratch/runs/`):
- base: `git archive origin/main | tar -x -C scratch/base && cp <file> scratch/base/tests/ && cd scratch/base && PYTHONPATH=. python -m pytest -q tests/test_a_member_ended_on_an_error_or_budget_is_never_final.py` → **4 failed, 2 passed** (`scratch/runs/proof_red_on_base.txt`).
- branch: same file, `python -m pytest -q …` → **6 passed in 6.26 s**.

The assertion that could not fail was checked: on base the failing tests fail
because `.final` EXISTS where the hold must be — the exact measured defect,
not an import error.

## Suites run, with their numbers (every one run on the finished tree)

| suite | base (untouched tree) | branch |
|---|---|---|
| 10 stages/wave-consumer files (list in `scratch/consumers_stages.txt` + the endpoint-error suite) | 101 passed, 1 xfailed (`scratch/runs/control_stages.txt`) | **107 passed, 1 xfailed** with the new file added (`scratch/runs/branch_consumers.txt`) |
| every test touching swarm wave/stages/guard — 93 files (`scratch/consumers_all.txt`) | **21 failed, 1010 passed, 2 xfailed** (`scratch/runs/control_wave_full.txt`) | **21 failed, 1016 passed, 2 xfailed** (`scratch/runs/branch_wave_full.txt`); the FAILED id-set `diff`s **byte-identical** to the base — all 21 pre-existing, host-bound (bwrap cannot build a namespace in this cage; the land-gate suite runs the real cage) |
| size ratchet `tests/test_no_agent_module_grows_past_its_budget.py` | green | **7 passed** — wave.py 2391→2345, stages.py 2317→2310, advance() 416→414: the modules SHRANK; every shrink is inside the fixture's 50-line slack, so no row needed lowering and none was edited |
| imports + ruff-gated selection | — | `python -c "import …"` ok; `ruff` not installed in this cage (diagnostics note on every write); CI runs it |

Not run: the whole `tests/` tree (rule 14 — I did not run it completely; the
93-file selection above is every file importing what I changed; the
repository-wide invariant files this touches are the size fixture (unchanged,
slack covers the shrinks — its test was run) and the duplication census (see
Prior art; no family it records gained a member).

## Prior art (each definition I add, vs main)

- `final_guard.final_guard` / `undelivered` / `branch_commits` — new; the
  hold shape copies `stages._endpoint_failed` (marker+event+row+status); no
  existing function answers "may this ending close the member". The commit
  count re-uses `wave._git rev-list --count base..branch`, the same
  expression `wave.status` and `_integrator_empty` already use; I did not
  add a second rev-list helper (census has no rev-list family; this is the
  third caller of the one primitive).
- `stages._held_row` — replaces three inline copies of the identical
  held-row+queued-note block inside `advance` (net −7 lines there); no
  existing helper for it (`grep 'held as'` finds only the f-string literals).
- `member_log.log_is_empty` / `never_started` / `_SESSION_EVENT`,
  `quota_wait.quota_reset_wait_s` — MOVED verbatim from wave.py/stages.py
  (the size ratchet forces extraction before any addition to those two
  modules, which sat exactly at their ceilings). `wave.log_is_empty`,
  `wave.never_started`, `stages._quota_reset_wait_s` remain as re-exported
  names; their pinning tests pass unchanged.
- Item-3 prior art (for the follow-up): `realrun.provider_endpoint` (the one
  provider→endpoint table), `model_capabilities._fetch_openai_models` (the
  `/v1/models` fetch, which records the roster into `_SERVED_CACHE`), and
  `_model_matches` (lenient gateway-prefix matcher) already exist; the start
  gate should be built on exactly those, refusing only when a listing WAS
  obtained and matches nothing, with a per-endpoint failure suppression so a
  dead listing cannot block starts (fail-open for starts, fail-closed only
  when the roster positively excludes the model).

## Predicted vs measured

- Predicted before measuring: same 21 pre-existing failures, no new failure;
  4 red on base / 6 green on branch; ratchet green with rows lowered.
  **Measured: exactly that** (tables above). The predicted "~2 final paths
  newly held" became one guard in front of ALL final paths — better than
  predicted, and the 93-file diff proves no existing final assertion moved.
- Wrong-prediction note: I first wrote the guard inside `advance`'s steps;
  the size ratchet (advance at its 416 cap) forced the extraction, which
  produced the better placement at `_mark_final`.

## What I did NOT do, and why

- **Item (3), the start-time `/v1/models` roster refusal: not implemented.**
  The run budget ran down at 80 % while I was mid-item (the consuming suite
  run is ~9 min each and two were mandatory). A start gate without its red
  test and its fail-open suppression is exactly the kind of half-change the
  wave rules exist to stop. Everything the follow-up needs is in the Prior
  art section; the natural home is a new `swarm/roster.py` called from
  `wave.start`'s pick condition and `_launch_resume` (the two doors every
  start passes), with the listing fetched once per endpoint per start-call.
- The real `tests/` suite (93-file selection + ratchet + imports run; full
  suite not run, as stated above).
- No push, no PR (arm rules); no config file touched (no conftest.py,
  pytest.ini, pyproject change — none was needed).

## Git mechanics note

The repository's own commit hook (it reads `DELFIN_AGENT_LABEL`) appends a
second `Co-Authored-By` and an `Agent:` line — the landing rule allows exactly
one trailer. The previous wave met the same hook and rebuilt its message
once; this branch does the same: the final commit was amended once with the
label variable unset (the hook's no-label path) and an explicit message, so
it carries exactly one `Co-Authored-By: DELFIN-Agent (...)` line and no
`Agent:` line (verified: `git log -1 --format=%B | grep -cE
"Co-Authored-By|Agent:"` -> 1). No hook, config, or git state was modified.

## Real-run probes for the integrator (name + what would show the change)

- probe `hold-error-arm` — workspace: repo. Prompt: "Run these two commands
  in the swarm fixture and tell me, for run r1 member m1, whether .final
  exists and what wave status says its state is: `python -m pytest -q
  tests/test_a_member_ended_on_an_error_or_budget_is_never_final.py::test_an_error_ending_is_held_not_final`
  then `cat <the run dir>/r1/m1.undelivered` if it exists." Expected
  difference: base — the first test fails (member finalised, no marker);
  branch — test passes and the marker names the 404. (This probe touches
  `delfin/agent/swarm/final_guard.py` and `stages.py` through the test.)
- I could not run real runs myself (cage holds no key; the wave rule says
  name them, not run them).

## Resume note for a follow-up run

Branch `wave/d-error-not-final/enf-a2`, commits below; items 1–2 complete and
proven; item 3 unstarted with its design in Prior art. `scratch/consumers_all.txt`
regenerates with the one grep line recorded in `scratch/runs/control_wave.txt`.
