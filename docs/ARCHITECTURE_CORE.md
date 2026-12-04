# Agent core: measured map and extraction plan

Generated tables in this document come from `delfin-dev map` (read-only:
it parses with `ast` and reads git history through `delfin.agent.safe_git`,
and never imports or executes what it maps). Regenerate them with

    delfin-dev map --write-docs

which rewrites the block between the generated markers from one run on the
tree it finds. Everything outside those markers is prose and is edited by
hand. This document is step 1 of the core decomposition (user decision
2026-12-03): it maps what is inside the giant modules and orders the
extractions. **No behaviour changes here** — extractions happen in later
waves, each pinned by characterization tests.

Two properties make the numbers trustworthy, and both were bought with a
measured defect:

- **A symbol is cited by name, never by line.** A line range is wrong the
  moment a line is inserted above it. Measured on this tree, 376 of the
  3,154 commits in the month to 2026-12-04 touched one of these five files
  (`git log --since=2026-11-04 --until=2026-12-04 --oneline -- <five>`),
  and one blank line at the top of `api_client.py` invalidates 17 of the
  18 citations the old span pin could parse — so that pin would have gone
  red for a fifth of all work, for a reason that means nothing. The check
  that guards this document
  (`tests/test_the_core_map_names_only_symbols_that_exist.py`) therefore
  asserts that each named symbol exists in the named module, and it stays
  green when a blank line moves everything in `api_client.py`.
- **Fan-in is counted from the imported name, never from the alias.** The
  first version stored `a.asname or a.name`, which lost every
  `from . import api_client as ac`: fan-in read 614 for `api_client.py`
  where the tree has 883 importing files, and 194 for `engine.py` where it
  has 249. Every count below is split product / tests / scripts, because
  a symbol with 289 test importers and 5 product importers is a different
  risk from the reverse.

<!-- generated: delfin-dev map --write-docs; do not edit by hand -->

### The five core modules, measured

*One run of `delfin-dev map` on this tree. Fan-in is files that import the module under any spelling (module level, deferred, alias, relative), split product / tests / scripts.*

| module | lines | top-level symbols | functions > 300 L | fan-in (product / tests / scripts) |
|---|---|---|---|---|
| `delfin/agent/api_client.py` | 39335 | 925 | 9 | 883 (56 / 824 / 3) |
| `delfin/agent/engine.py` | 10576 | 48 | 3 | 249 (10 / 239 / 0) |
| `delfin/agent/cli.py` | 8339 | 145 | 3 | 198 (10 / 188 / 0) |
| `delfin/agent/repl.py` | 5269 | 48 | 1 | 107 (6 / 101 / 0) |
| `delfin/agent/subagents.py` | 6632 | 224 | 1 | 136 (14 / 121 / 1) |

### Import graph

Edges that run when a module is first imported: **9008**. All edges, deferred ones (inside a function, a method, a class body or an `if TYPE_CHECKING:` block) included: **15709**.

Cycles containing one of the five, computed from **import-time edges only**: **0**. From all edges: **1** (518 modules).

A deferred import is not a cycle: it is the standard way a cycle is *broken* (`def f(): from .other import thing`). Counting those together with the import-time ones produced the earlier claim of a 370-module cycle shared by all five modules, which was an artefact of the measurement and not a property of the tree. The risk that is real, and that the extraction must avoid: a NEW module that imports `api_client` at top level while `api_client` re-exports from it creates an import-time cycle, because a compatibility re-export IS an import-time import. Every step below therefore adds the re-export only after the new module imports nothing from `api_client`.

### Module-level state, classified

*Not every module-level name is a cache. A `ContextVar` carries per-thread state, a lock serialises, a singleton is reached into, and a container literal is only runtime state when something mutates it -- a lookup table that is never written costs a move nothing. The `mutated` column is measured by searching the whole tree for a write to that name (`x[k] = v`, `x = v`, `x.append(..)`, `global x`, `del x`).*

| module | ContextVar | thread-local | lock | singleton | mutated container | constant table | never-mutated others |
|---|---|---|---|---|---|---|
| `delfin/agent/api_client.py` | 6 | 1 | 2 | 1 | 7 | 191 | 213 |
| `delfin/agent/engine.py` | 0 | 0 | 0 | 0 | 0 | 29 | 9 |
| `delfin/agent/cli.py` | 0 | 0 | 0 | 0 | 0 | 2 | 9 |
| `delfin/agent/repl.py` | 0 | 0 | 0 | 0 | 0 | 3 | 16 |
| `delfin/agent/subagents.py` | 0 | 0 | 0 | 0 | 6 | 29 | 55 |

The names that make a module stateful, with the write that proves it (first one the tree holds):

| name | kind | module | mutated at |
|---|---|---|---|
| `_SHADOWED_BY_WORKSPACE` | mutable-container | `delfin/agent/api_client.py` | `delfin/agent/api_client.py:7208` |
| `_RULE_CALL` | contextvar | `delfin/agent/api_client.py` | `delfin/agent/api_client.py:9511` |
| `_MODE_PIN` | contextvar | `delfin/agent/api_client.py` | `delfin/agent/api_client.py:10453` |
| `_FRAMEWORK_WORKTREE_MERGE` | contextvar | `delfin/agent/api_client.py` | `delfin/agent/api_client.py:10462` |
| `_PERSON_OUTPUT` | contextvar | `delfin/agent/api_client.py` | `delfin/agent/api_client.py:10478` |
| `_TRAILER_MODEL` | contextvar | `delfin/agent/api_client.py` | `delfin/agent/api_client.py:10487` |
| `_GATE_DRY_RUN` | contextvar | `delfin/agent/api_client.py` | `delfin/agent/api_client.py:10730` |
| `_APPROVAL_LATCHED` | thread-local | `delfin/agent/api_client.py` | `delfin/agent/api_client.py:10865` |
| `_LOCAL_PROJECT_LOCK` | lock | `delfin/agent/api_client.py` | `delfin/agent/api_client.py:10869` |
| `_SLOW_TEST_WS` | mutable-container | `delfin/agent/api_client.py` | `delfin/agent/api_client.py:14374` |
| `_ENDPOINT_TTFT_S` | mutable-container | `delfin/agent/api_client.py` | `delfin/agent/api_client.py:15035` |
| `_MCP_WITHHELD_REPORTED` | mutable-container | `delfin/agent/api_client.py` | `delfin/agent/api_client.py:30750` |
| `_doc_executor` | singleton | `delfin/agent/api_client.py` | `delfin/agent/api_client.py:31112` |
| `_GIT_ROOTS_CACHE` | mutable-container | `delfin/agent/api_client.py` | `delfin/agent/api_client.py:31363` |
| `_OVERLAY_SAID` | mutable-container | `delfin/agent/api_client.py` | `delfin/agent/api_client.py:31382` |
| `_BG_SUBAGENT_SEM_LOCK` | lock | `delfin/agent/api_client.py` | `delfin/agent/api_client.py:34196` |
| `_CODEX_FULL_AUTO` | mutable-container | `delfin/agent/api_client.py` | `delfin/agent/api_client.py:38688` |
| `_CANCELLED` | mutable-container | `delfin/agent/subagents.py` | `delfin/agent/subagents.py:737` |
| `_NOTES` | mutable-container | `delfin/agent/subagents.py` | `delfin/agent/pack/benchmark/accept/sa0_expert_cannot_spawn.py:22` |
| `_REPLIES` | mutable-container | `delfin/agent/subagents.py` | `delfin/agent/subagents.py:776` |

(3 further stateful names are in the JSON report.)

### The biggest symbols

*Cited by name and list position; the mapper reports the span, this document deliberately does not print one.*

- `delfin/agent/api_client.py`: `stream_message` (3478 L), `_run_permission_gate` (1340 L), `_dispatch` (560 L), `_execute_bash` (465 L), `_classifier_second_opinion` (427 L)
- `delfin/agent/engine.py`: `stream_response` (1793 L), `__init__` (359 L), `_compact_history` (308 L)
- `delfin/agent/cli.py`: `build_parser` (1882 L), `cmd_bench` (391 L), `_run_once` (364 L)
- `delfin/agent/repl.py`: `read_boxed` (463 L)
- `delfin/agent/subagents.py`: `run_subagent` (696 L)

### Extraction candidates, with what a move would cost

*Fan-in per symbol: files that name it in an import, files that reach it as an attribute of an imported module (`ac.X`), and the files that only mention it in prose -- a grep counts those, a move does not have to carry them. Patch count is how many test files patch the symbol on its module path; see the monkeypatch rule below.

Test files that patch ANY private attribute on each module, which is the population the monkeypatch rule below applies to: `api_client.py` 158, `engine.py` 10, `cli.py` 45, `repl.py` 6, `subagents.py` 49.

| module | symbol | import (P/T/S) | attribute (P/T/S) | prose (P/T/S) | patched by (test files) |
|---|---|---|---|---|---|
| `delfin/agent/api_client.py` | `_scrubbed_bash_env` | 2 / 1 / 0 | 0 / 12 / 0 | 0 / 0 / 0 | 0 |
| `delfin/agent/api_client.py` | `_redact_tool_result` | 0 / 1 / 0 | 0 / 4 / 0 | 0 / 0 / 0 | 0 |
| `delfin/agent/api_client.py` | `_bash_isolation_argv` | 0 / 1 / 0 | 2 / 37 / 0 | 0 / 0 / 0 | 13 |
| `delfin/agent/api_client.py` | `_bash_outside_reads` | 0 / 1 / 0 | 0 / 5 / 0 | 0 / 0 / 0 | 0 |
| `delfin/agent/api_client.py` | `_bash_write_targets` | 0 / 13 / 0 | 2 / 8 / 0 | 0 / 0 / 0 | 0 |
| `delfin/agent/api_client.py` | `_ShellDirWalk` | 0 / 0 / 0 | 0 / 0 / 0 | 0 / 0 / 0 | 0 |
| `delfin/agent/api_client.py` | `_SedBody` | 0 / 0 / 0 | 0 / 0 / 0 | 0 / 0 / 0 | 0 |
| `delfin/agent/api_client.py` | `KitToolPermissions` | 5 / 289 / 3 | 1 / 214 / 0 | 0 / 0 / 0 | 0 |
| `delfin/agent/api_client.py` | `_LocalProjectConsent` | 0 / 0 / 0 | 0 / 0 / 0 | 0 / 0 / 0 | 0 |
| `delfin/agent/api_client.py` | `_GateRound` | 0 / 0 / 0 | 0 / 0 / 0 | 0 / 0 / 0 | 0 |
| `delfin/agent/api_client.py` | `StreamEvent` | 1 / 71 / 0 | 0 / 2 / 0 | 0 / 0 / 0 | 0 |
| `delfin/agent/api_client.py` | `_BaseClient` | 0 / 1 / 0 | 0 / 2 / 0 | 0 / 0 / 0 | 0 |
| `delfin/agent/engine.py` | `_content_parts` | 0 / 0 / 0 | 0 / 0 / 0 | 0 / 0 / 0 | 0 |
| `delfin/agent/engine.py` | `_merge_user_rows` | 0 / 0 / 0 | 0 / 0 / 0 | 0 / 0 / 0 | 0 |
| `delfin/agent/engine.py` | `_added_lines` | 0 / 0 / 0 | 0 / 0 / 0 | 0 / 0 / 0 | 0 |
| `delfin/agent/engine.py` | `_ends_announcing` | 0 / 0 / 0 | 0 / 0 / 0 | 0 / 0 / 0 | 0 |
| `delfin/agent/engine.py` | `is_continue_request` | 0 / 0 / 0 | 0 / 0 / 0 | 0 / 0 / 0 | 0 |
| `delfin/agent/api_client.py` | `_DocToolExecutor` | 3 / 124 / 0 | 0 / 115 / 0 | 0 / 0 / 0 | 0 |
| `delfin/agent/api_client.py` | `_doc_executor` | 4 / 106 / 1 | 1 / 110 / 0 | 0 / 0 / 0 | 1 |
| `delfin/agent/engine.py` | `_compact_history` | - | - | - | 0 |
| `delfin/agent/engine.py` | `_compaction_status_line` | - | - | - | 0 |
| `delfin/agent/engine.py` | `compact_for_next_role` | - | - | - | 0 |
| `delfin/agent/engine.py` | `_capped_context_window` | 0 / 2 / 0 | 0 / 1 / 0 | 0 / 0 / 0 | 1 |

### The permission gate lives in the executor, not in `KitToolPermissions`

| gate method | held by | lines |
|---|---|---|
| `_run_permission_gate` | `_DocToolExecutor` (delfin/agent/api_client.py) | 1340 |
| `_gate_write_path` | `_DocToolExecutor` (delfin/agent/api_client.py) | 341 |
| `_classifier_second_opinion` | `_DocToolExecutor` (delfin/agent/api_client.py) | 427 |

Those 2108 lines are the decision itself, and they sit in `_DocToolExecutor`, not in `KitToolPermissions` (963 L). A step that moves only `KitToolPermissions` moves the tables and leaves the gate behind. The permission step must move these methods too, or it is not the permission step.

### The rule every move obeys

1. **A compatibility re-export is not enough for a patch.** A `from new import X` in the old module keeps *callers* working, but a test that patches the old module's attribute stops taking effect silently: the function now resolves `X` in its own module globals, and the patched value in `api_client` is never read. So a step moves the patches with the code -- `patch("new.module.X")` -- and carries a test asserting the patch still bites (patch the new location, call through the old public entry, assert the patched value was used). On this tree `_bash_isolation_argv` is patched from 12 places and `KitToolPermissions` from 289 test files, so this is not a corner case.

2. **A re-export must not import back.** The new module imports nothing from `api_client`; the old one imports from the new. The reverse is an import-time cycle (measured: import-time cycles containing these five are 0 today).

3. **Patch where it is looked up.** State moved with a function (a `ContextVar`, a lock, a singleton) moves too, and the test that patched the old module is rewritten with it.

<!-- /generated -->
## 3. Extraction plan (ordered, one swarm package per step)

Rules every step obeys:

- **A compatibility re-export keeps callers working; it does NOT keep
  patches working.** 158 test files patch a private attribute on
  `api_client` (13 of them `_bash_isolation_argv` alone, 35
  `_landlock_functional`). After a move the caller resolves the name in its
  new module, so `monkeypatch.setattr("delfin.agent.api_client.X", ...)`
  silently stops being read while the test still passes. A step therefore
  moves the patches with the code, and carries a test that proves a patch
  still bites (patch the new location, call the old public entry, assert
  the patched value was used).
- **The new module imports nothing from `api_client`.** The old module
  imports from the new; the reverse is an import-time cycle, and the
  import-time graph is what breaks an import (deferred imports are how a
  cycle is *broken*, not evidence of one).
- Characterization tests record the behaviour BEFORE the move, and they
  call through `cli.main` / the tool dispatch, never the helper.
- Nothing that co-changes (the git pairs in the generated block) moves
  together.

1. **`delfin/agent/scrub.py` — secret scrubbing.** Move
   `_scrubbed_bash_env`, `_redact_tool_result` (pure-ish, security leaf).
   Pin: existing secret tests + a dispatch-level test that a tool result
   containing a key pattern comes out redacted. Must NOT move:
   `KitToolPermissions` (different responsibility).
2. **`delfin/agent/shell_sandbox.py` — bash analysis.** `_bash_outside_reads`,
   `_bash_write_targets`, `_bash_isolation_argv`, `_ShellDirWalk`, `_SedBody`.
   Pure functions over argv/text. Measured fan-in is smaller than a grep
   suggests and the difference matters: `_bash_isolation_argv` has 3 product
   files that reach it (`boundaries`, `cli_gate`, `api_client` itself) and
   several more that only name it in prose — a move must carry the calls,
   not the comments. Pin: gate tests driving `bash` through the tool
   dispatch. Must NOT move with them: the executor that calls them.
3. **`delfin/agent/permissions.py` — the permission decision, which is NOT
   just `KitToolPermissions`.** `KitToolPermissions`, `_LocalProjectConsent`,
   `_GateRound` **and the gate methods `_run_permission_gate`,
   `_gate_write_path`, `_classifier_second_opinion`**. The first version of
   this plan named only the three classes and left the decision itself —
   measured at 2,108 lines — inside `_DocToolExecutor`, to be moved with
   the executor in step 5. That would have split the gate from the tables
   that describe it, in the one part of the tree where a wrong move is a
   security bug. The generated table below prints the size of each gate
   method so this cannot silently happen again. Pin: the existing gate suite
   plus dispatch-level allow / deny / ask tests.
4. **`delfin/agent/messages.py` — message normalisation.** `StreamEvent`,
   `_BaseClient` helpers, engine `_content_parts`, `_merge_user_rows`,
   `_added_lines`, `_ends_announcing`, `is_continue_request`. Pure
   functions; safe first engine slice. Pin: round-loop characterization
   through `AgentEngine.stream_response`.
5. **`delfin/agent/tool_docs.py` — the doc executor.** `_DocToolExecutor`
   plus the `_doc_executor` singleton — the largest symbol in the tree.
   Moved alone, AFTER step 3 has taken the gate out of it. Pin: doc-tool
   tests driven through the dispatch.
6. **`delfin/agent/schemas.py` — tool schemas & deferral.** Schema
   construction and `ToolSurfaceContext` out of the `OpenAIClient` region.
   Pin: a request-level test that a deferred tool does / does not join the
   provider payload.
7. **`delfin/agent/providers/` — one adapter per file.** `CLIClient`,
   `APIClient`, `OpenAIClient` (minus what steps 4/6 moved out),
   `CodexCLIClient`; `create_client` stays as the factory facade. Pin:
   provider tests through `create_client` and `stream_message`.
8. **`delfin/agent/context.py` — assembly & compaction.** engine
   `_compact_history`, `_compaction_status_line`, `compact_for_next_role`,
   `_capped_context_window`. Pin: compaction characterization through a
   driven engine turn (the recap-header rule is the named defect class).
9. **`delfin/agent/session.py` — session/settings persistence.** engine
   `_load_settings` plus the state and transcript members; must land after
   the scrubbers (step 1), because settings can carry credentials.
10. **engine round loop.** `stream_response` split into assemble → call →
    dispatch → record, only after 4/6/8 have landed; this is the step that
    finally shrinks `AgentEngine`.

Rejected ordering: starting from `AgentEngine` (biggest class) — its fan-in
and its co-changing commits with `api_client.py` make any early cut there
high-risk; the plan cuts the leaves and the security core first, where a
wrong move is cheapest to catch.
