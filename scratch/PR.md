# ofc integration — office blueprint measured on realistic user task shapes

**Verdict so far: none of the three arms lands as-is (all are surveys/designs, no product change); the package is built below on `wave/w212/ofc-int` following their combined brief.**

## Control on the untouched tree (rule 1)

`HEAD == origin/main == 3d23066c7` verified before any edit (`git rev-parse origin/main HEAD`).

| suite | selection | result on base |
|---|---|---|
| office/blueprint suites | `pytest tests/ -k office -q -m "not slow"` | **736 passed, 41 skipped** (150.02 s) |
| invariant family (195 files: invariant, every_, no_, ledger, unmounted, personal, docstring) | same flags, explicit file list | **50 failed, 3667 passed, 13 skipped** (761.17 s) |
| first invariant attempt, broad `-k` | `-k "invariant or every_ or …"` | killed by the 8 GB process budget during collection of ~60k tests — rerun as a file list; this is a measurement constraint, not a suite result |

The 50 base failures are pre-existing on origin/main (session-window, undo-store, approval-runner and loopback tests that bind to the host cage). They are the control: the delta after this branch's changes is the measurement, not the absolute count. Named examples: `test_one_session_is_open_in_every_window_at_once.py` (11 tests), `test_the_approval_runner_is_contained_on_every_host.py`, `test_the_suite_reaches_no_external_agent.py`, `test_the_undo_store_is_out_of_every_writers_reach.py` (both cage params).
