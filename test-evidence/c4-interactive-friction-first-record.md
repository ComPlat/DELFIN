# C4: interactive friction per permission mode, as a rate per 100 tool calls — first record

Measured 2026-12-17 at commits `3e19f8106` (per-mode rates) and `ea44c3441`
(the `log_files` count and the absent-store line), on the swarm host (a
container under the agent cage), and re-measured on `ea44c3441` with the
same numbers. The report is `delfin.agent.friction_report` (`per_mode` and
`log_files` fields and their text lines), reached through the product entry
point `delfin.agent.cli.main(["friction", "--since", "7d", "--json"])`.

## Command and window

```
python3 -m delfin.agent.cli friction --since 7d --json
```

Window: the 7 days before the run (run at 2026-12-17T22:14:26Z; window
start 2026-12-10T22:14:26Z; re-run at 2026-12-17T22:52:34Z, same counts).
Population: the readable `audit.log` stores on this host — the JSON store
the dashboard and the TUI/terminal write their gate decisions and approval
dialogs into. The person's own `~/.delfin` is hidden from the agent cage by
design, so the population measured is the readable stores found on the
host; each was copied into a private temporary HOME and read by the
catalogued CLI command above. Each of the three readable stores is a file
the window opened (`log_files` = 1 in the JSON report).

## The numbers (counts only, as committed)

| store | log_files | audited tool calls in window | asks | denials | modes in window |
|---|---|---|---|---|---|
| A (4 records, 2026-12-14) | 1 | 4 | 0 | 0 | `bypassPermissions`: 4 calls, asks 0.0/100, denials 0.0/100 |
| B (6 records, last 2026-12-10T05:22:46Z) | 1 | 0 | 0 | 0 | none (before window start) |
| C (2215 records, last 2026-12-10T05:13:25Z) | 1 | 0 | 0 | 0 | none (before window start) |

Sum over the readable DELFIN stores for the window: 4 audited tool calls,
0 asks, 0 denials, all in permission mode `bypassPermissions` (those 4
records carry `decision: error`). Counts only: no command, path, reason or
subject text appears in this record.

The same command on a synthetic log (the committed suite) gives the
positive shape: a mode with 4 calls, 2 asks and 1 denial reports 50.0 asks
per 100 and 25.0 denials per 100; a mode with an ask but no call reports
`None` (no rate), never 0.0; denials are bucketed with the existing
`friction_report.bucket_of` keys.

## Verified behaviour (synthetic log, the committed suite)

- `tests/test_the_friction_report_rates_asks_and_denials_per_permission_mode.py`
  (8 tests) drives `cli.main(["friction", "--since", "7d", "--json"])` over
  an audit log written with `audit_log.append`.
- An absent store reports `log_files` 0 and the text line "the store is
  absent, not the use quiet" — a hidden or fresh home is not read as a
  quiet week.
- A dialog record (`event: dialog`) is never counted as a tool call in the
  denominator; the out-of-window records of 40 days ago count in no mode.
- A planted secret, a path and a command text appear in neither JSON nor
  text output; the text report names only mode, counts and bucket/kind names.

## What was NOT verifiable from there

- The person's own `~/.delfin/audit.log` counts for the last 7 days: that
  directory is hidden from the agent cage (not measured), and the 7-day
  window of the readable stores holds only 4 calls, so this record is a
  small sample of this host's interactive use, not a statement about users
  in general.
- The dashboard's own answered dialogs separately from the TUI's: both
  write `mode` and `kind`, and the answering surface is not broken out here.
  The counts above are per permission mode only.
