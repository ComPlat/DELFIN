# C4: interactive friction per permission mode — one host window, and the reproducible record

Measured 2026-12-17 at commits `3e19f8106` (per-mode rates), `ea44c3441`
(the `log_files` count and the absent-store line) and `f12823849` (the merge
into the landing branch), on the host the wave ran on (a container under the
agent cage), and re-measured on `ea44c3441` with the same numbers. The
report is `delfin.agent.friction_report` (`per_mode` and `log_files` fields
and their text lines), reached through the product entry point
`delfin.agent.cli.main(["friction", "--since", "7d", "--json"])`.

This is a one-host count of one window, NOT a first record of a tracked
number: there is no previous saved report to take a delta against, and the
window measured no interactive friction at all (see below).

## Command and window

```
python3 -m delfin.agent.cli friction --since 7d --json
```

Window: the 7 days before the run (run at 2026-12-17T22:14:26Z; window
start 2026-12-10T22:14:26Z; re-run at 2026-12-17T22:52:34Z, same counts).
Population: the `audit.log` stores reachable from the agent cage on that
host — the JSON store the dashboard and the TUI/terminal write their gate
decisions and approval dialogs into. The person's own `~/.delfin` is hidden
from the cage by design, so the population is the reachable stores only;
each was copied into a private temporary HOME and read by the command above.
One store opened in the window (`log_files` = 1); the other two stores' newest
records predate the window start and were not opened (`log_files` = 0).

## The numbers of that window (counts only)

| store | opened in window | audited calls in window | asks | denials | modes in window |
|---|---|---|---|---|---|
| store 1 (4 records, 2026-12-14) | yes (`log_files` 1) | 4 | 0 | 0 | `bypassPermissions`: 4 calls, asks 0.0/100, denials 0.0/100 |
| store 2 (6 records, last 2026-12-10T05:22:46Z) | no (`log_files` 0) | 0 | 0 | 0 | none (before window start) |
| store 3 (2215 records, last 2026-12-10T05:13:25Z) | no (`log_files` 0) | 0 | 0 | 0 | none (before window start) |

Sum over the reachable stores for the window: 4 audited calls, 0 asks, 0
denials, all 4 in `bypassPermissions` and all carrying `decision: error`.
So this window measured interactive friction in NO asking mode — an
interactive-friction rate could not be read from it.

## The reproducible source

The host stores above are not in the repository and cannot be re-run from a
clone. The reproducible source of the report's numbers is
`tests/test_the_friction_report_rates_asks_and_denials_per_permission_mode.py`:
it writes the audit record shapes through the product writer
(`audit_log.append`) into a temporary HOME and reads the report through
`cli.main(["friction", "--since", "7d", "--json"])`. It runs on any machine.

The shape it pins on a synthetic log: a mode with 4 calls, 2 asks and 1
denial reports 50.0 asks per 100 audited calls and 25.0 denials per 100; a
mode with an ask but no call reports `None` (no rate), never 0.0; denials
are bucketed with the existing `friction_report.bucket_of` keys.

## What the committed suite verifies, per record shape

- `tests/test_the_friction_report_rates_asks_and_denials_per_permission_mode.py`
  (11 tests) drives `cli.main(["friction", "--since", "7d", "--json"])` over
  an audit log written with `audit_log.append`.
- One call is counted once: the per-file `apply_patch` records are one call
  (`api_client.py:19241`) and the `bash_background` completion record
  (`event: completed`, `api_client.py:19289`) is not a second call.
- Only the five permission modes (`managed_policy.MODES`) get a `per_mode`
  row; records with mode `hook`, `trust`, `process_budget`, `auto_install`,
  a sandbox mode like `firejail`, or no mode (an undo record) stay in
  `actions`, `refusals_by_mode` and `buckets`.
- A dialog record with `by: changed` (`terminal_confirm.audit_changed_run`,
  `terminal_confirm.py:179`) reports a run of an already-changed command and
  is not an ask.
- An absent store reports `log_files` 0 and the text line "the store is
  absent, not the use quiet", also when slow-turn buckets are present — a
  hidden or fresh home is not read as a quiet week.
- A planted secret, a path and a command text appear in neither JSON nor
  text output; the text report names only mode, counts and bucket/kind names.

## What was NOT verifiable from there

- The person's own `~/.delfin/audit.log` counts for the last 7 days: hidden
  from the cage by design (not measured), and the reachable stores' window
  holds only 4 calls, so this is a one-host count, not a statement about
  users in general.
- A window with real asks and denials in an asking mode on any host: not
  reachable from the cage. The positive shape above is measured on the
  synthetic log only.
- The dashboard's answered dialogs separately from the TUI's: both write
  `mode` and `kind`, and the answering surface is not broken out here.
