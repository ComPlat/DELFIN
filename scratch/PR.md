# prompt_loader.py split, step 1 — arm a2 taken whole (memory recall selection → memory_selection.py), arm a1 rejected; this should land.

Base: origin/main @ 4b9299f35. Integration branch: wave/b1-split-prompt-loader/b1-split-prompt-loader-int, HEAD 767b91029 (merge of arm a2, no conflicts).

## Decision table

| item | decision | commit / ref | reason in one line |
|---|---|---|---|
| Arm a2: cluster map + C05 move (19 helpers, 411 lines → delfin/agent/memory_selection.py), identity/patch-bite/golden test file (394 lines), memory-bearing golden fixture, ratchet row 3607→3220 | **take (whole, merged)** | merge 767b91029 of wave/b1-split-prompt-loader/b1-split-prompt-loader-a2 | Best measured: red-on-base shown in a git-archive copy (15 failed, 3 controls passed), green on branch (18 passed), 24 landcheck mutants killed + 3 hand-made, golden generated on main first, base = current origin/main tip so the merge is clean. |
| Arm a1: SPLITPLAN cluster map + C7 move (250 lines → memory_subjects.py) | **reject** | wave/b1-split-prompt-loader/b1-split-prompt-loader-a1 @ ba8212a3c | Its pinning test file was never written (watcher outage, honestly reported in its own PR.md) and no mutation proof was run; its C7 move is a subset of a2's C05 (same helpers at lines 161–410 vs 161–571). Taking a1 would move the same code twice into two modules. Its SPLITPLAN.md remains useful evidence for later steps and is preserved in scratch/arms/b1-split-prompt-loader-a1/. |
| a1's report numbers (35 passed / 31 passed consumers etc.) | **not re-verified, not landed** | — | Only a2 landed; a1's numbers describe a branch that is not part of this one. |

Where arms overlapped (the memory-recall cluster), the rules say keep the better measured one: a2 measured everything a1 promised and a1 did not.

## Red on main / green on branch (re-run by me, this session)

- `$ cp tests/test_the_memory_recall_split_keeps_the_old_path_live.py scratch/base-main-copy/tests/` (test copied into the `git archive origin/main` extraction at scratch/base-main-copy)
  `$ cd scratch/base-main-copy && python -m pytest tests/test_the_memory_recall_split_keeps_the_old_path_live.py -q`
  → `15 failed, 3 passed` — red for the reason the test names: `ModuleNotFoundError: cannot import name 'memory_selection'` (the module does not exist on main). The 3 that pass on both are the controls.
- Same file on the merged tree: `$ python -m pytest tests/test_the_memory_recall_split_keeps_the_old_path_live.py -q` → `18 passed`.

## Control runs on origin/main (before any edit)

- core suites: `95 passed in 15.19s` (scratch/control-core.xml)
- golden surface: `12 passed in 4.02s` (scratch/control-golden.xml)
- import-time cycles: `16 passed in 29.77s` (scratch/control-cycles.xml)
- duplication census + fail-open census: `41 passed in 51.04s` (scratch/control-census.xml)

## Identical behaviour (1)–(8), re-verified on the merged tree

1. moved blocks: a2's `scratch/move_equivalence.py` → `nodes compared: 19, ast.dump identical: True, normalised diff empty: True` (its report).
2. ast.dump identity: same script, `identical: True`.
3. public surface: base copy `main dir: 47`; merged tree `branch dir: 47`, each imported from its own `__file__` (shown in the transcript, `module.__file__` printed, no `python -I`, tree first on PYTHONPATH).
4. identity through the old path: `identity: True` for `_drop_superseded_subjects`, `_topical_tokens`, `_filter_memory_index`, `_fit_memory_index` (`getattr(pl,n) is getattr(ms,n)`); the full 19-name assertion is `test_the_old_path_and_the_new_module_are_one_object` in the new test file (green here).
5. no patch lost: a2's scan found no test patching any moved name; the patch-bite test `test_a_patch_on_the_old_path_bites_the_recall_chain` monkeypatches `prompt_loader._filter_memory_index` and drives `_load_external_memory_context` (green).
6. no import-time cycle: `$ PYTHONPATH=. python3 -c "import delfin.agent.memory_selection"` → `prompt_loader imported too: False`; `import_time_cycles.txt` unchanged vs main.
7. ratchets follow: module row 3607→3220 (matches `wc -l`, measured), `compose_sections` row untouched at 729, duplication/fail-open census fixtures byte-unchanged vs main (`git diff origin/main --` empty), new module 426 lines < 1500 so no row.
8. line ranges re-measured on CURRENT origin/main: budget fixture line 15 and the wc -l above were taken on the merged tree, not from an older map.

## Mutation proof (on the merged tree, this session)

`$ PYTHONPATH=. python3 scratch/mut24_int.py` → `24 mutants, control rc 0, killed=24 survived=0` (landcheck's own mutant set on delfin/agent/memory_selection.py, killed by the new test file).

## Suites run on the merged tree (consumers + repo-wide)

- core + new: `113 passed in 15.95s` (test_agent_prompt_loader, golden surface, budget ratchet, the new split test file)
- repo-wide invariants: `57 passed in 89.34s` (cycles, duplication census, fail-open census)
- consumer sweep: `git grep -l "prompt_loader|memory_selection" -- tests/` → 122 files, run in one pytest session, `--timeout=300`: **5 failed, 6 errors, rest passed** (scratch/consumers-run.log). Control on the untouched base copy: the SAME 5 + 6 fail there (`5 failed, 61 passed, 6 errors`) — test_a_failure_needs_a_control, test_a_suggested_command_is_offered_as_a_shell_escape, 3× test_the_verifier_tries_to_refute_a_claim, 6× ERROR test_w04_prompt_identity. Pre-existing on main, host-bound (credential-store redactor refuses writes in a bare archive copy / no store), unrelated to this change: reported, not fixed.
- golden per surface: `tests/test_the_built_prompt_surface_is_pinned_byte_for_byte.py` 12 passed before and after; a2 added a memory-bearing golden generated on origin/main first (bytes identical main vs branch, 53839 == 53839).

## REAL CALLER

Nothing new to call: the moved helpers are called by `PromptLoader._gather_memory_entries` (prompt_loader, unchanged) on the product prompt-build path; the re-export block is exercised by every consumer suite above. The golden drives `PromptLoader.build_system_prompt` via `delfin.agent.prompt_surface` — the same builder the engine calls.

## Prior art

a2's scratch/EXISTING.md (committed): reuses `tools/split_extract.py` for the move, `tests/test_the_report_evidence_split_keeps_the_old_path_live.py` as the test pattern, `prompt_surface` golden pattern + pinned environment, all four ratchet fixtures, the `memory_entry` re-export precedent. No second copy of any detector or helper was written.

## What I did NOT do

- Did not run the full tests/ suite (the cage rule: serial, file-by-file consumers + invariant suites only).
- Did not take arm a1's move (rejected above); its SPLITPLAN stays in scratch/arms/a1/ as evidence for later extraction steps (C8, C10, C6, C4, C5, C3 — then compose_sections, which keeps its own 729-line ratchet row).
- Did not touch delfin/agent/pack/** prompt texts, skill_safety.py, skill_share.py, engine.py, delfin/manta/**, delfin/weddell/**, viewer or ChemDarwin paths.
- Did not push; did not stash; did not `git worktree add`.

## Test configuration changes

None. No conftest.py, pytest.ini, setup.cfg, tox.ini or pyproject pytest section was touched (verified: the merged diff vs origin/main is 3 product files + 4 scratch/test files + the fixture, listed in the merge stat).

## Final-tier answers

1. Proof without intent? The identity test compares `is` on both import paths — a shadowed name makes it false, not true. The golden is a committed byte file rendered on main, compared against a fresh branch render; a no-op branch cannot produce the 53,839 bytes. Mutants were applied to the real module file and the real test run killed them.
2. New state files? Only the read-only fixture `tests/fixtures/prompt_surface_memory/memory_prompt.txt`, created once in the commit, never rewritten at run time. Crash/retry: idempotent, the test child writes its store under tmp_path.
3. State before act? The move adds no runtime writes; nothing records before the act.
4. Control characters? No new notice channel; the golden's memory text passes the existing fence (`untrusted.wrap_as` in `_fence_notes`).
5. Product caller that fires every rule? `PromptLoader._gather_memory_entries` calls the moved helpers through the re-export on every prompt build; the golden drives the builder the engine calls. No rule in this PR only tests reach.
6. Bounds? No new parser — the same regexes compiled once, inputs bounded by the unchanged memory index budgets; the test child has timeout=300, fixed TZ/state, separate tmp per run; concurrent runs use separate tmp_path/HOME/DELFIN_STATE.

REAL RUNS — prediction for each probe (before the runs):

- probe "delegates" (workspace "empty", 30 turns): prediction — on the base the prompt build renders the memory-recall section with the helpers defined in prompt_loader.py; on the branch the same bytes come out (golden pinned) and the recall helpers resolve through memory_selection.py. The answer to "which module defines the recall selection" differs; the built prompt bytes do not. A run that asks about a memory note's supersede behaviour answers differently only if the run seeds a store — with workspace "empty" I expect the visible difference to be the loaded module set, not the answer text.
- probe "recall-surface" (workspace "repo", 20 turns): prediction — on the branch a probe that seeds a two-note memory store (one superseded subject) and asks the agent what its external memory says gets the collapsed newest-note answer with the supersede note on both, because the moved code is byte-identical; the probe shows the change by naming delfin/agent/memory_selection.py as where recall selection lives (a file the branch adds), which the base cannot do.

Real-run request written to scratch/realrun.json. I cannot run DELFIN against a model in the cage; the runs are made by the harness.

## Real runs — judged against the predictions (summary: scratch/realrun/summary.md, logs: scratch/realrun/*.jsonl)

All three probes finished on both sides (same prompt and model, fresh HOME each; base 4b9299f35, branch HEAD a0059b969).

| probe | side | stop | key evidence | judgment vs prediction |
|---|---|---|---|---|
| delegates | base | done, 7 calls | `ls` on delfin/agent/memory_selection.py: "does not exist"; helpers located at prompt_loader.py:334/535 only | as predicted: the new module is absent on base |
| delegates | branch | done, 5 calls | probe ran `python -c "import delfin.agent.prompt_loader as pl, delfin.agent.memory_selection as ms; print(pl.__file__); print(pl._filter_memory_index is ms._filter_memory_index)"` through a real tool call → branch tree path, `True`; re-export block prompt_loader.py:124-136 | as predicted: identity through the old path holds on the branch; the probe names memory_selection.py as where recall selection lives — base cannot |
| recall-surface | base | done, 17 calls | cites prompt_loader.py:334/535 as the only definition site; confirms memory_selection.py absent | as predicted: prompt bytes identical, module set differs |
| recall-surface | branch | done, 27 calls | names delfin/agent/memory_selection.py as the definition site; re-export lines prompt_loader.py:124-136; internal uses at 473/600 | as predicted: the branch can name the new module as where recall selection lives |
| memory-recall-split-patch | base | done, 10 calls | patch on `prompt_loader._filter_memory_index` judged unanswerable vs memory_selection ("ms never imports") | as predicted: on base the moved-module side of the patch question cannot exist |
| memory-recall-split-patch | branch | done, 8 calls | patch bites through the re-export at call time; identity flips True→False, matching `test_a_patch_on_the_old_path_bites_the_recall_chain` | as predicted: the patch-bite behaviour the new test pins is visible in the real product |

What the runs show overall: the built prompt is byte-identical (golden 53839 bytes on both sides) and the change is visible in the product — the recall selection helpers resolve through memory_selection.py on the branch and do not exist there on the base, exactly the difference the package set out to make. The branch is better than the base where the task requires; nothing to fix.

Two watcher warnings in the run logs flagged figures the probe itself then re-verified by a fresh file read in the same turn (a line number and a count); both were corrected inside the run, so the final answers stand on tool-backed citations.

No suite ran after the real runs: no code changed after HEAD a0059b969 (verified: `git status --porcelain` empty outside scratch/ before this report edit), so every suite number above still describes HEAD.

Verdict: land it — arm a2's move, integrated; decision table, red-on-main/green-on-branch proof, mutation proof (24 mutants, killed=24, survived=0), and three real-run probes that each show the change.
