# apr: a person approves exactly the command that runs; an ELN settle is refused as text

Package `apr`, arm a1. Base: `origin/main` @ 820346440 (branch `wave/w192/apr-a1`
is level with it: `git rev-list --left-right --count HEAD...origin/main` = `0 0`).

## Prediction (written BEFORE measuring)

| # | Claim | Predicted |
|---|---|---|
| 1 | `answer_command` refuses `--settle` on main | **No** — every spelling returns `None` |
| 2 | same, control `eln approve` | **Yes** — `_ANSWER_ROOMS` already names `eln` |
| 3 | the terminal frame hides a second command line | **No** — it splits the preview into lines |
| 4 | `approval_answers.preview_line` collapses hidden lines | **Yes** — `" ".join(subject.split())` |
| 5 | classifier outage is counted per shape | **No** — only `failures`/`down`, no threshold/429/empty split |

## Control: the base tree, before any edit

Command (run on the untouched tree, `PYTHONPATH=.` so the worktree's code is what
runs, not an installed DELFIN):

```
python3 -m pytest -q --timeout=300 -p no:cacheprovider <149 consuming test files>
```

Result: **74 failed, 2709 passed, 4 skipped, 2 errors in 300.57s**.

Every one of the 74 is this cage, not the code: the suite's own output carries
`refused: the kinds a sandbox cannot be applied ([Errno 16] seccomp filter: Device
and resource busy)` / `the cage supervisor could not take over (the child reported
no listener number)`. 24 occurrences of "command was not run", across 14 files
(`test_permission_rules_hold_in_the_real_gate`, `test_allow_rules_apply_per_repository`,
`test_every_person_pairs_their_own_phone`, …). These are the control numbers a
later run is compared against — see "What I ran" at the end.

The consuming set was derived, not guessed:

```
grep -rlE "(from|import).*\b<module>\b" tests/*.py
  approval_guard 17 · kit_confirm 16 · terminal_confirm 39 · file_confirm 19
  approval_answers 7 · cli_gate 15 · action_classifier 22 · security_events 54
  → 149 unique files (scratch/consumers.txt)
```

## Decisions

| Item | Decision | Commit | Reason |
|---|---|---|---|
| (filled as work lands) | | | |
