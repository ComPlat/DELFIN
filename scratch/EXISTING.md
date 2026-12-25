# Prior art for the supervisor session split (b1-split-supervisor-sessions)

Search commands: `git grep -n -E 'supervisor_sessions|class Session|class HostedSession|class Client' -- delfin tests`,
`git grep -n "re-exports\|__getattr__" -- delfin`, plus the recent split commits
(5db7a49c4 topo_isomers, cb9a2ab56 api_client, 85a50cc06 molecule_viewer) for the
repository's established split pattern.

## What already exists

| Part of the task | Status | Where / why |
|---|---|---|
| The three classes `Session` (465-791), `HostedSession` (833-941), `Client` (985-1050) | EXISTS | `delfin/agent/service/supervisor.py:465,833,985` (AST-measured on origin/main 94d273f77) |
| Helpers only the three classes use: `_HostPipe` 794-804, `_HostProc` 807-830, `_gist` 323-329, `_answer_gist` 332-342, `_tool_gist` 345-358, `_asked_gist` 361-373, `_start_ticks` 245-250, `WorkerFailed` 458-462 | EXISTS | Same file; each is read only from inside the move set (scratch/MAP.md, section "Module names read by the moved classes that are also read outside them") |
| A split-pattern precedent: module imported by the old path, names re-exported, identity pinned by a test | EXISTS | `delfin/manta/topo_isomers.py` + `delfin/manta/_topo_isomer_helpers.py` (5db7a49c4), `delfin/agent/api_client.py` + `delfin/agent/local_tools/code_language.py` (cb9a2ab56), `delfin/dashboard/molecule_viewer.py` + `delfin/dashboard/static_viewer.py` (85a50cc06, PEP 562 `__getattr__`) |
| The size ratchet row for supervisor.py | EXISTS | `tests/fixtures/module_size_budget.txt:17` `module\t2963\tdelfin/agent/service/supervisor.py` |
| Duplication-census rows for supervisor paths | MISSING (no rows) | `grep -c "service/supervisor" tests/fixtures/duplication_census.txt` returns 0; the census leaves it untouched, so a new module under the same tree changes nothing |
| Fail-open census entry for supervisor | MISSING (not scanned) | `tests/fixtures/fail_open_census.json` `modules` has no `delfin/agent/service/...` key; the scanner's module list (`auto_guard._GUARD_MODULES`) does not include the service package, so the new module is not scanned either |
| Import-cycle fixture entries for supervisor | NONE | `tests/fixtures/import_time_cycles.txt` contains no supervisor line; the new module must add none (it imports from `. import eventlog, protocol` and from its own helper section only — no import of `supervisor`) |
| A BY-PATH comparison helper for old vs new tree behaviour | EXISTS | `delfin/agent/quality.py:310` `export_rev` (extracts a revision into a directory) and `tests/support/render_equality.py` `render` / `renders_identical` |
| A test harness that starts the real supervisor on its own socket | EXISTS | `tests/tui_service.py` `ServiceProcess` (spawns `python -m delfin.agent.service.supervisor` with its own HOME and a short `/tmp` socket) — reused by `tests/test_the_agent_service_stops_cleanly_and_tells_windows_the_truth.py` |
| A test that drives create -> read -> apply -> end through the service client | EXISTS (partial) | `tests/test_the_agent_service_stops_cleanly_and_tells_windows_the_truth.py` drives create through `ServiceProcess.client()`; the new test will drive the full sequence and record the message sequence |
| `_same_process` (258-285) and `_a_hidden_dashboard_kernel` (409-435) | EXISTS, MUST STAY | Open PRs #1520 edits these lines; the task forbids moving/reformatting them; the moved classes call `_start_ticks` which is called by `_same_process` and `HostedSession` |

## What this package builds (only what is MISSING)

- New module `delfin/agent/service/supervisor_sessions.py` holding the three classes
  plus the private helpers only they use, copied verbatim.
- Re-export block at the bottom of `supervisor.py` importing the moved names from the
  new module so `dir(supervisor)` and every importer stay unchanged.
- New test `tests/test_the_supervisor_sessions_moved_out_of_supervisor.py`: identity
  through the old path, red-on-main because the new module does not exist, no back
  import, by-path load, identical message sequence of create/read/apply/end against a
  real supervisor in tmp_path on main and branch, and patch-bites for the two patched
  constants.
- Budget row lowered for `delfin/agent/service/supervisor.py`.
