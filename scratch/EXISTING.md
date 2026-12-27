# EXISTING — every copy of the mechanism (map before first code commit)

Mechanism A: build a remote `python3 -c` command string from a script + argv
(`"python3 -c " + shlex.quote(script) + " " + " ".join(shlex.quote(str(v)) ...)`).
Mechanism B: root-containment preamble inside the remote scripts.

Command used: `git grep -n "python3 -c" -- delfin/` and
`git grep -n "Path escapes root" -- delfin/` inside the worktree
(branch at origin/main 20a09bf1f).

## Mechanism A copies (all lines in delfin/remote_archive.py unless named)

| file:function:line | what differs | decision |
|---|---|---|
| remote_archive.py:build_remote_list_command:146 | `shlex.quote(value)` without `str()` (values already str) | MERGE |
| remote_archive.py:build_remote_text_preview_command:185 | same shape, args (root, rel, int) | MERGE |
| remote_archive.py::write_remote_text_file:300 | args (root, rel, payload_b64) | MERGE |
| remote_archive.py::read_remote_text_chunk:339 | args incl. ints | MERGE |
| remote_archive.py::search_remote_file:398 | args incl. query | MERGE |
| remote_archive.py::line_col_from_remote_file_offset:447 | args incl. ints | MERGE |
| remote_archive.py::list_remote_folder_files:570 | 7 args incl. "1"/"0" flags | MERGE |
| remote_archive.py::remote_mkdir:605 | returns None after run | MERGE |
| remote_archive.py::remote_rename:638 | returns None after run | MERGE |
| remote_archive.py::remote_duplicate:674 | returns output.strip() | MERGE |
| remote_archive.py::_remote_copy_or_move:749 | args (root, items_json, target_rel, mode) | MERGE |
| remote_archive.py::remote_delete:806 | args (root, items_json) | MERGE |
| delfin/ssh_transfer_jobs.py:656 (`build_transfer_cleanup_command` region) | appends to an ssh **list** command (`command.append(...)`), does not return a string; different transport contract | KEEP — different job: it feeds a list-based ssh invocation in the transfer-jobs module, not the string-based `_run_ssh_command`; merging would change that module's return shape. Out of package scope anyway ("touch only files your package names"). |
| delfin/analysis_tools/pre_gxtb_sp_workflow/*.sbatch, install_qm_tools.sh | local shell `python3 -c '...'` in batch scripts | KEEP — shell scripts, not Python string-building for SSH. |
| delfin/agent/api_client.py (comments), permission_rules.py, swarm/policy.py, verify_guard_evidence.py, dashboard/tab_agent.py:10050, pack/*.md | text *mentioning* `python3 -c` in security-pattern comments/allow-rules | KEEP — documentation/guard patterns, not a command builder. |

Keeper (to add): `_remote_python_command(script, *args) -> str` in
delfin/remote_archive.py — matches build_remote_list_command's exact recipe;
`str()` on each arg is byte-identical to the no-str variant when args are str.

## Mechanism B copies (containment preamble in remote scripts)

`raise SystemExit("Path escapes root.")` (exact message) at lines 291
(write_remote_text_file), 323 (read_remote_text_chunk), 363
(search_remote_file), 421 (line_col_from_remote_file_offset), 492
(list_remote_folder_files), 598 (remote_mkdir), 628 (remote_rename),
657 (remote_duplicate).
Other messages, NOT the same text: 100 (build_remote_list_command) and 165
(build_remote_text_preview_command) say "Remote path escapes configured
root."; 706 (_remote_copy_or_move) says "Target escapes root."; the
per-item checks in _remote_copy_or_move:727 and remote_delete:790 append
`": escapes root"` to an errors list instead of exiting.

Decision on B: the preambles differ in variable names (`target` vs `base`
vs `path`), argv indices, imports, and error text, and the scripts run on a
REMOTE host — a substitution that changed one byte changes what executes
there. The task allows a shared preamble constant "used only where the
script text stays byte-identical after substitution"; after checking each,
no two scripts share the full preamble text verbatim (import lines, argv
index and base/target naming all differ), so a constant would only hold the
2-line check itself (`if os.path.commonpath([X, root]) != root:` + raise),
whose subject name varies → it cannot be a byte-identical constant either.
Decision: **B stays at the call sites (KEEP)**; only Mechanism A gets the
keeper. This is recorded honestly rather than forcing a substitution.

## Tests that consume the module (must stay green)

- tests/test_remote_archive.py (9 tests, patches _run_ssh_command)
- tests/test_a_remote_table_reads_the_whole_file.py (runs the real scan script locally through a sh -c _run_ssh_command fake)
- tests/test_backspace_goes_up_and_never_deletes_the_open_folder.py
- tests/test_the_table_toolkit_is_one_mechanism.py (source-grep invariant tests)
- tests/test_the_send_step_has_one_name.py
- tests/fixtures/duplication_census.txt (records the clone-size 106 row)
- tests/fixtures/module_size_budget.txt — no row for delfin/remote_archive.py (rows exist only for tab_remote_archive.py)
- delfin/dashboard/tab_remote_archive.py — product caller, READ ONLY this wave
- pre-existing on untouched tree (unrelated): tests/test_allow_rules_apply_per_repository.py 5+ fails on permission-rule state, nothing to do with remote_archive (control run, see PR.md).
