# Approvals a job files outside a session are listed in the approval model, and an ended job's request is marked stale

The bundle's behaviour holds, but its reach is narrower than its name promised: `delfin-agent ops approvals` lists the rows, and **nothing in `delfin/dashboard/` calls this model** — the dashboard's panel renders a live session's requests from `live_tab`'s `_sync_approvals`, and a request filed by a job carries no session key, so these rows do not reach it. That is the result of the real run below, and the claims in the code and the test are corrected to say so.

**The full test suite is CI's.** It runs on the pull request this branch becomes. It is not run here.

## Decision table

| package | decision | commits | measured effect | test that shows the change | real-run probe |
|---|---|---|---|---|---|
| `w278/eap-int` — a job's ELN-write/lab requests listed in the approval model, ended filers marked stale | **LAND** | branch `wave/w278/zz-land`, one commit over `origin/main` (`bdff9aa73`); the integrator's `f08b3a816` applied with `git cherry-pick -n`, its code kept, its message rewritten, three defects fixed, and two tests rewritten after the duty's run 2 | 5 files, +390/−1. `tests/test_the_dashboard_lists_a_job_approvals.py` 8 passed on the bundle; on an `origin/main` copy 7 of the 8 fail and the one declared control passes; the line-311 mutant is killed by `test_a_row_is_not_called_ended_when_the_question_cannot_be_answered` | `tests/test_the_dashboard_lists_a_job_approvals.py` | `lists-a-job-approval` |

The report's first line is "This should land", so it was bundled.

## What I predicted, and what the runs measured

| probe | prediction written before the run | base (measured) | branch (measured) | gap |
|---|---|---|---|---|
| `lists-a-job-approval` | The base answers "not listed": `pending_approvals()` never reads the ELN-write or lab ledger, so a request filed by a job appears in no model. The branch answers "listed, `source_kind` says what it is", and for a filer that has ended, `job_ended: true` with `offer: "remove"`. I expected the branch's answer to be an unqualified yes. | Answered **not visible**: it confirmed on the base that `operator.view()`'s `snap.get("approvals")` and `tab_lab.py:143` read only the store's approvals, and listed what it could not verify instead of guessing. | **Partially better, and it found a real limitation I had not predicted.** It confirmed the rows exist and that `delfin-agent ops approvals` (`delfin/agent/cli.py:8593-8596`) prints `source_kind`, `job_ended` and `offer` verbatim. It then showed they reach **no session row**: the lab rows carry no `session_key`/`session_id`, while the model reads `r.get("session_key") or names.get(sid)` (`ops_interface.py:356-358`). It also noted the ledgers' TTLs — `240 s` (`eln_write.py:57`), `300 s` (`approvals.py:40`) — after which `pending()` drops the row. | The capability is real but **narrower than my prediction**. My prediction was wrong on reach, not on behaviour. |

Both probes ran to completion with no error (`stop: done`; 119 tool calls on the base, 42 on the branch). The branch run reached the changed file directly rather than answering from memory, which is what the row in the table claims.

**What follows from the gap:** the model is reachable only through `delfin-agent ops approvals`. I did not wire it into the dashboard panel, because that panel renders the *live session's* requests and a job-filed request has no session to attach to — that is a separate design change, not a defect in this bundle. The commit message, the module comment and the test's docstring now say so instead of claiming the dashboard shows these rows.

## What the integrator reported, and what reading found

Three statements in `scratch/arms/eap-int/PR.md` do not survive the code, and each is fixed in the bundle:

1. **`_asker_is_gone` was reported "reused" — it was not.** The branch added a second `_job_ended` doing the same pid + `proc_start` + host check. `delfin/agent/terminal_confirm.py:378` already answers that question and `delfin/agent/service/bridge.py:1097` already reuses it; `delfin/agent/ops_interface.py:309` now delegates to it.
2. **`eln_write.pending()` was reported "reused, read not copied" — it was copied.** The branch read `store.snapshot()` and re-applied `status == "pending"` by hand, dropping the `expires` filter both real readers apply, so an expired request would have been listed for a person whose grant then refuses it. Both ledgers are now read through their own `pending()` readers.
3. **`job_ended` could never fire in production.** No filing path recorded who filed, so the check always saw no pid; the branch's test passed only by hand-writing a pid onto the record. `delfin/lab/store.py` now records the filer (`filer_identity`: pid, `proc_start`, host, read through `delfin/agent/proc_identity.py`) at both filing sites.

A fourth correction came from the real run: the "dashboard" framing, above.

## A report claim about a sibling branch was wrong

`wave/w278/eap-a2` is rejected in the report as "no commits, branch equals base". It is **2 commits and 602 lines ahead** of `origin/main` (`git log --oneline origin/main..wave/w278/eap-a2 | wc -l` → 2; `git diff --stat origin/main...wave/w278/eap-a2` → 3 files, +602/−3: `delfin/dashboard/approvals_area.py` +300, `delfin/dashboard/live_tab.py` +59/−3, and a 246-line test that a request filed outside the dashboard is shown there). It implements the same gap a second way, as a new dashboard panel. It is **not landed**: it is a competing second implementation of the same capability, and the bundle already carries the model change. The branch is untouched.

## Prior art

- `delfin/agent/terminal_confirm.py:378` — `_asker_is_gone(record)`: the pid + `proc_start` + host liveness question. **Reused**, not re-implemented; `delfin/agent/ops_interface.py:309` delegates to it.
- `delfin/agent/service/bridge.py:1097` — already reuses that same function for its own records; the precedent the bundle follows.
- `delfin/lab/eln_write.py` and `delfin/lab/approvals.py` — each already has a `pending()` reader carrying its own `status` + `expires` filter. **Reused** through `module.pending()`; the bundle does not copy their filter.
- `delfin/agent/proc_identity.py` — `process_start(pid)`: the one reader of a process's start identity. **Reused** by `store.filer_identity`.
- `delfin/agent/scratch.py:53` — builds the same `{pid, proc_start, ...}` record inline for scratch jobs. **Not reused as a helper**: it is a local dict literal inside `scratch.py`, not a shared definition, and importing it into `delfin/lab/` would make the lab store depend on the scratch-job module.
- `delfin/agent/file_confirm.py`, `terminal_confirm.py` — the two session-facing sources `pending_approvals()` already read. **Extended, not replaced.**

## Self-check (the land stage's duty)

`scratch/landtest/result.json`, base `origin/main` = `3b603eccf`:

- **Run 1 refused, correctly, and the cause was mine.** The duty reported `git diff 3b603eccf...HEAD failed: fatal: ... no merge base` and `the duty measured nothing`. Cause: a `git commit-tree` **without `-p`**, which made a parentless commit. Fixed by rebuilding the tree on `origin/main`'s index and committing with that parent. `git merge-base HEAD origin/main` now returns `3b603eccf`.
- **Run 2 found two things, both now fixed in the bundle.** Its numbers: 1769 test cases run, 2 mutants chosen, 2 applied, 1 killed, 1 survived, `truncated: false`, `control_missing` = this file alone (expected: the base does not have it).

### The two "not red on the base" ids, and what was wrong with them

Both were green on the base for a reason that was a defect in the test, not a statement about the change. Both are now tests that fail on the base.

- `tests/test_the_dashboard_lists_a_job_approvals.py::test_an_agent_session_still_cannot_grant` — **its own fault, not a control.** It never listed anything, so it measured the grant's refusal in isolation and passed on the base untouched. Folded into `test_a_job_request_is_offered_for_removal_and_never_granted_by_a_session`, which first requires the job's row to be listed and offered the removal click, and only then asserts the grant refuses.
- `tests/test_the_dashboard_lists_a_job_approvals.py::test_the_control_row_is_still_listed` — **a control, and kept as one, but it was vacuous before.** It looped over the rows without filing any, so the loop body never executed and the assertion could not fail. It now publishes a real session-facing question through `terminal_confirm.publish_waiting` (the product's own writer, with `_PENDING_DIR` redirected because that path is fixed at import) and asserts that row is listed with its `tool` and `summary` and is **not** offered for removal. It passes on the base because it protects what must not change: it fails if either session-facing source is dropped, or if the job-ended mark is widened onto a row filed by a live process.

The surviving mutant is `delfin/agent/ops_interface.py:311`, `flip_return`, on the fail-closed `return False` of `_job_ended`'s `except` branch. The duty recorded it `blocking: false`; the bundle now kills it anyway with `test_a_row_is_not_called_ended_when_the_question_cannot_be_answered`, which makes the liveness check raise and requires the row to stay unmarked and unoffered. Measured: mutating line 311 to `return True` fails exactly that one test (`1 failed, 7 passed`), and the restored source passes `8 passed`. That test is red on the base for the same reason the others are: the job's row is not listed there at all.

## Suites I ran, and their numbers

All on the finished tree (`bdff9aa73`), `-p no:cacheprovider --timeout=300`.

| selection | result |
|---|---|
| `tests/test_the_dashboard_lists_a_job_approvals.py` | **8 passed in 1.98s** |
| same file on a copy of current `origin/main` (`3b603eccf`, `git archive origin/main`, test file copied in) | **7 failed, 1 passed** — the one pass is `test_the_control_row_is_still_listed`, the declared control |
| line 311 mutated (`return False` → `return True` in `_job_ended`'s `except`) against this file | **1 failed, 7 passed** — the failure is `test_a_row_is_not_called_ended_when_the_question_cannot_be_answered`; source restored afterwards, `git diff` on it is empty |
| `ops_interface` consumers: `test_a_session_message_names_its_sender_only_when_signed.py`, `test_a_supervisor_reads_sessions_as_data_and_never_approves.py`, `test_an_agent_session_cannot_act_as_the_operator.py`, `test_hg1_ops_stalls_lists_sessions_with_stall_class.py`, `test_ux2_ops_health_never_approves.py` | **169 passed in 7.81s** (including the bundle's 8) |
| lab consumers: the 45 test files matching `delfin.lab.(store\|eln_write\|approvals)` or `from delfin.lab import` | **691 passed, 3 skipped, 1 xfailed in 159.65s** |

One earlier run of the ops selection reported `168 passed, 1 error`: the error was `tests/conftest.py`'s checkout-leak guard catching **my own** `scratch/lab_consumers.txt`, written while the suite ran. The file was removed and the selection re-run clean (the 169-passed line above). No product or test file was involved.

Test configuration: **no change** to any `conftest.py`, `pytest.ini`, `setup.cfg`, `tox.ini`, or the pytest section of `pyproject.toml`. The bundle touches 5 files: `delfin/agent/ops_interface.py`, `delfin/lab/store.py`, `delfin/lab/eln_write.py`, `delfin/lab/approvals.py`, and the one new test it adds (two more test functions were added to that file this round).

## What I did not do, and why

- Did not run the full suite: it is CI's (above).
- Did not land `wave/w278/eap-a2`: second implementation of the same capability.
- Did not wire `pending_approvals()` into the dashboard panel: that panel's model is the live session's requests, and these rows have no session. Separate design change.
- Could not fetch `origin` from this cage; the base used was the locally available `origin/main`.
- `scratch/oi.bak` (mutation-check backup, gitignored, outside the commit) is still on disk; deleting it needs a person's confirmation.
