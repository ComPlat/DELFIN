# b1-split-prompt-loader: map prompt_loader.py and move its largest leaf (C05)

Base: `origin/main` `4b9299f359367c16e4953589394201d707580fc6` (merged into the
branch before building, plain merge).  Branch:
`wave/b1-split-prompt-loader/b1-split-prompt-loader-a2`, 11 commits over
origin/main.  Non-scratch diff: 5 files, +1843/−410
(`delfin/agent/memory_selection.py` new 426 lines, `delfin/agent/prompt_loader.py`
3607 → 3220 lines, one ratchet row, one new fixture, one new test file that
grew to 394 lines with the 11 mutant-killer tests).  With the tracked scratch
docs the full diff is 9 files, +2298/−410.

## Decision table

| item | decision | commit | reason |
|---|---|---|---|
| (a) cluster map + tiling proof | committed `scratch/SPLITPLAN.md`, `scratch/EXISTING.md`; proof script `scratch/tile_check.py` (on disk, untracked — see `21bef3045`) | `8e66b1748` | 19 clusters tile lines 1–3607 exactly; proof against origin/main text (`tiling: every line in exactly one cluster: True`) |
| (b) best leaf C05 → new module | moved 19 top-level helpers (411 lines, 409 unit lines) to `delfin/agent/memory_selection.py` via the repo's `tools/split_extract.py` | `63e147eed` | largest leaf, no patched name, no back-edge; re-exported in `prompt_loader` |
| ratchet row | `module 3607` → `module 3220` for `prompt_loader.py` | `63e147eed` | new module 426 lines < 1500, no row |
| identity / patch-bite / prompt golden test | `tests/test_the_memory_recall_split_keeps_the_old_path_live.py` (18 tests: 7 original + 11 branch killers for the moved helpers) | `64e7b079e`, `1a42924e6`, `9293b2b82` | red on origin/main for the named reason; the 3 controls pass on both |
| memory-bearing prompt golden | `tests/fixtures/prompt_surface_memory/memory_prompt.txt`, rendered from the origin/main tree | `64e7b079e` | the 4 `prompt_surface` goldens render an EMPTY memory store; C05 feeds memory recall only when a store has notes |
| tiling script base fix | reads `git show origin/main:delfin/agent/prompt_loader.py` | `2172fd3ad` | after the move the working tree no longer holds the 3607 lines the map tiles |

## (a) Cluster map — `scratch/SPLITPLAN.md`

$ `PYTHONPATH=. python3 scratch/tile_check.py | head -3`
```
total lines: 3607
tiling: every line in exactly one cluster: True
unplaced top-level/class names: []
```
19 clusters (C01–C19), each with lines, per-cluster names, AST-scanned patched
names from `tests/`, module-level deps, target module and extraction order
(leaves first).  Only one patched name exists on `prompt_loader` at all:
`PromptLoader.__init__` (`tests/test_a_manifest_is_checked_not_believed.py:86`,
`patch.object`) — C07, stays.  No C05 name is patched anywhere:
```
$ PYTHONPATH=. python3 <ast scan over tests/ for setattr/patch on the 19 C05 names>
patch/rebind hits on C05 names: 0
```
(`scratch/patch_scan.txt` carries the earlier full scan; the merged base was
re-scanned after `git merge origin/main`, same result.)

## (b) The move — C05 → `delfin/agent/memory_selection.py`

* C05 = lines 161–571 (411 lines), 19 names: `_CLOSED_CLASS`, `_topical_tokens`,
  `_SUBJECT_SIMILARITY`, `_RECENCY_TOKENS`, `_subject_signature`,
  `_same_subject`, `_names_a_different_subject`, `_created_at`,
  `_supersede_note`, `_drop_superseded_subjects`, `_MEMORY_INDEX_BUDGET_SHARE`,
  `_MEMORY_INDEX_MIN_CHARS`, `_RELATIVE_RELEVANCE_FLOOR`,
  `MEMORY_CONTEXT_HARD_CAP`, `_INDEX_POINTER_RE`, `_INDEX_COUNT_RE`,
  `_pointer_name`, `_fit_memory_index`, `_filter_memory_index`.
* External references are function-local imports (`memory_store._tokenize`,
  `_normalise_text`, `_parse_frontmatter`; `memory_entry._memory_body_only`),
  so the new module imports only `re` + `from .memory_entry import
  _memory_body_only` at module level. No back-edge.
* The move was produced by the repository's existing
  `tools/split_extract.py` (dry run first: `19 units, 409 lines; imports from
  []; header ['_memory_body_only', 're']`), not a hand copy.
* `prompt_loader.py` re-exports all 19 names (block above the existing
  `memory_entry` re-export, `# noqa: F401`).
* `git diff origin/main --stat`:
```
 delfin/agent/memory_selection.py          | 426 +++++++++
 delfin/agent/prompt_loader.py             | 431 +--------
 tests/fixtures/module_size_budget.txt     |   2 +-
 tests/fixtures/prompt_surface_memory/memory_prompt.txt | 979 ++++
 tests/test_the_memory_recall_split_keeps_the_old_path_live.py | 256 ++++
```

## Identical behaviour (1)–(8)

**(1)+(2) normalised diff + ast.dump** — `scratch/move_equivalence.py` compares
every moved node against `git show origin/main:delfin/agent/prompt_loader.py`:
```
$ PYTHONPATH=. python3 scratch/move_equivalence.py
nodes compared: 19
ast.dump identical: True
normalised diff empty: True
identical: True
```
`identical: True` — the per-block script collapses blank lines and leading
comment runs; no moved statement text was edited.

**(3) public surface** — `scratch/public_surface.py` imports each tree from its
own path in a fresh interpreter (tree first on `sys.path`, no `python -I`) and
prints `module.__file__`:
```
$ PYTHONPATH=. python3 scratch/public_surface.py
main  file: .../scratch/base_main/delfin/agent/prompt_loader.py
branch file: .../delfin/agent/prompt_loader.py
main names: 47 branch names: 47
only in main: []
only in branch: []
same name set: True
```

**(4) identity test** — `tests/test_the_memory_recall_split_keeps_the_old_path_live.py`:
`test_the_old_path_and_the_new_module_are_one_object` asserts `old is new` for
all 19 names.  Branch: `18 passed` (whole file).  In the `git archive
origin/main` copy (`scratch/base_main`), with the branch test file copied in:
```
$ cd scratch/base_main && PYTHONPATH=. python3 -m pytest tests/test_the_memory_recall_split_keeps_the_old_path_live.py -q
15 failed, 3 passed
FAILED ...::test_the_recall_helpers_now_live_in_their_own_module   (ImportError: cannot import name 'memory_selection')
FAILED ...::test_the_old_path_and_the_new_module_are_one_object
FAILED ...::test_the_new_module_imports_alone_and_not_back_from_prompt_loader
FAILED ...::test_the_memory_bearing_prompt_matches_the_golden_rendered_on_main   (fixture missing)
FAILED ...::test_same_subject_rejects_empty_and_distinct_subjects        (same ImportError)
FAILED ...::test_the_collapse_returns_the_single_entry_list_as_it_came   (same ImportError)
FAILED ...::test_two_notes_on_one_subject_collapse_to_the_newest_with_a_note
FAILED ...::test_two_unrelated_notes_are_returned_untouched
FAILED ...::test_tied_timestamps_show_both_notes_and_say_so
FAILED ...::test_fit_memory_index_returns_the_chunk_untouched_under_the_allowance
FAILED ...::test_fit_memory_index_trims_in_ranked_order_with_one_count_line
FAILED ...::test_fit_memory_index_drops_an_old_count_line_and_omits_zero_hidden
FAILED ...::test_fit_memory_index_keeps_a_fact_typed_straight_into_the_index
FAILED ...::test_filter_memory_index_leaves_the_chunk_alone_when_nothing_was_dropped
FAILED ...::test_filter_memory_index_drops_withheld_pointers_and_names_the_count
```
The 3 that pass on both are the controls (`test_a_patch_on_the_old_path_bites_the_recall_chain`,
`test_the_golden_really_exercises_the_moved_collapse`,
`test_a_partial_match_note_survives_the_relevance_floor`); the mutation proof
stands in for them (`mutation_proof.judge` above).

**(5) no patch is lost** — no test patches any C05 name (scan above), so no
patch had to move.  The moved caller still resolves through the old module at
call time because the caller is in `prompt_loader` and reads the re-exported
name from its own globals.  Patch-bite test
`test_a_patch_on_the_old_path_bites_the_recall_chain` monkeypatches
`prompt_loader._filter_memory_index` and drives
`PromptLoader._load_external_memory_context` over a two-note store: it records
`calls == 1`.  Plus `test_a_partial_match_note_survives_the_relevance_floor`
asserts `_RELATIVE_RELEVANCE_FLOOR == 0.1` and the partial-match note survives.

**(6) no new import-time cycle** — fresh interpreter, new module alone:
```
$ PYTHONPATH=. python3 -c "import delfin.agent.memory_selection as m; print('prompt_loader imported:', 'delfin.agent.prompt_loader' in sys.modules)"
prompt_loader imported: False
```
`tests/fixtures/import_time_cycles.txt` unchanged (`git diff origin/main -- ...`
empty).  The cycle ratchet suite passes: 57 passed together with the two census
suites.

**(7) ratchets** — `tests/fixtures/module_size_budget.txt:15`
`module\t3607\tdelfin/agent/prompt_loader.py` → `module\t3220\t...`.
`memory_selection.py` is 426 lines (< 1500, no row).  `duplication_census.txt`
and `fail_open_census.json` contain no `prompt_loader` row today (`grep -c
prompt_loader` = 0) and `prompt_loader` is not in `auto_guard._GUARD_MODULES`,
so the new path adds no row to either; totals unchanged.  No other map pins a
module list this move touches.

**(8) ranges re-verified on current origin/main** — after `git merge
origin/main` (base `4b9299f35936`): `wc -l = 3607`,
`module_size_budget.txt:15` still `3607`, `compose_sections` still 741 /
row 729 (N.B. the task brief says `compose_sections` "alone is 729 lines (own
row)"; the row in `module_size_budget.txt:48` is 729 and the function spans
741 lines in source — not moved by this PR).  C05 boundaries re-checked at
lines 161–571 before moving.

## Prompt golden

`tests/test_the_built_prompt_surface_is_pinned_byte_for_byte.py` (the 4
surfaces) passes unchanged before and after the move:
```
before: 12 passed in 4.76s
after:  12 passed in 4.93s
```
It renders with `memory_context=""` and an empty store, so it does not reach
C05.  I therefore added a memory-bearing golden generated from the
origin/main tree (`scratch/mem_surface_gen.py` rendered the same bytes with
`scratch/base_main` on `PYTHONPATH` and with `.`; main len 53839 == branch len
53839, identical: True).  It is deterministic and machine-independent: pinned
`FAKE_FENCE_KEY` and fixed clock via `prompt_surface._pin_fake_environment()`,
fixed `created_at` timestamps, `HOME`/`DELFIN_STATE` to `tmp_path`,
`TZ=UTC` (checked across UTC, Pacific/Auckland, Pacific/Honolulu,
Asia/Tokyo — the date prefix is stable only with TZ pinned, so the child
sets TZ=UTC), and the same bytes with the child cwd in a tmp dir
(`cwd-independent: True`).  No host path, no account name, no key
(`grep -nE "/home/|/tmp/|/Users/|qmchem|hmaximilian"` on the fixture: no
output).

## Mutation proof (the land check's own 24 mutants, all killed)

The land check draws one mutant per decisive line the bundle adds
(`delfin.agent.swarm.landcheck.mutants`): 24 on
`delfin/agent/memory_selection.py`.  Each was applied to the working tree
one at a time and the added test file run against it (control: `rc 0`
unmutated):
```
$ PYTHONPATH=. python3 scratch/mut24.py
24 mutants
control rc 0
KILLED delfin/agent/memory_selection.py:128 negate_condition ...
...
killed=24 survived=0
```
The same set judged by the land check's own proof function:
```
judge: {'stands': True, 'applicable': True, 'why': '', 'applied': 24,
        'killed': 24, 'survived': 0, 'blocking_survived': 0,
        'on_changed_lines': 24, 'min_mutants': 3}
red_on_base: mutation_proof
```
(History: the first round had 11 of these 24 surviving — the golden alone did
not exercise the subject-collapse short-circuits, the index-fitting branches
or the pointer filter.  Per the rules I added branch tests for each
(`test_same_subject_rejects_empty_and_distinct_subjects`,
`test_the_collapse_returns_the_single_entry_list_as_it_came`,
`test_two_notes_on_one_subject_collapse_to_the_newest_with_a_note`,
`test_two_unrelated_notes_are_returned_untouched`,
`test_tied_timestamps_show_both_notes_and_say_so`,
`test_fit_memory_index_returns_the_chunk_untouched_under_the_allowance`,
`test_fit_memory_index_trims_in_ranked_order_with_one_count_line`,
`test_fit_memory_index_drops_an_old_count_line_and_omits_zero_hidden`,
`test_fit_memory_index_keeps_a_fact_typed_straight_into_the_index`,
`test_filter_memory_index_leaves_the_chunk_alone_when_nothing_was_dropped`,
`test_filter_memory_index_drops_withheld_pointers_and_names_the_count`)
and re-ran all 24: 24 killed, 0 survived.  The 105 mutants drawn on the
scratch proof scripts were spurious: `landcheck.product_files` treats any
changed `.py` outside `tests/` as product code, so the scratch scripts were
untracked in commit `21bef3045` and remain on disk.)

Three hand-made mutants beyond the generated set, all killed:
```
M1 drop re-export of _filter_memory_index    rc=1 KILLED  (test_the_recall_helpers_now_live_in_their_own_module)
M2 swap _RELATIVE_RELEVANCE_FLOOR 0.1 -> 0.9 rc=1 KILLED  (test_a_partial_match_note_survives_the_relevance_floor)
M3 change _supersede_note returned value     rc=1 KILLED  (test_the_memory_bearing_prompt_matches_the_golden_rendered_on_main)
```

## Suites run (serially, file by file; not the full suite in the cage)

| suite | result |
|---|---|
| `tests/test_the_memory_recall_split_keeps_the_old_path_live.py` | 18 passed |
| `tests/test_the_built_prompt_surface_is_pinned_byte_for_byte.py` | 12 passed |
| `tests/test_no_agent_module_grows_past_its_budget.py` | 14 passed |
| `tests/test_agent_prompt_loader.py` | 69 passed |
| `tests/test_the_import_time_cycle_set_only_shrinks.py`, `tests/test_the_duplication_census_freezes_its_number.py`, `tests/test_no_silent_fail_open_in_a_security_module.py` | 57 passed |
| moved-name tests: `test_a_pointer_spelling_variant_is_still_a_pointer.py` (3), `test_a_recalled_memory_is_the_one_that_answers_the_task.py` (4), `test_a_task_that_matches_no_memory_injects_no_bodies.py` (3), `test_a_word_that_tells_two_subjects_apart_is_not_recency.py` (3), `test_an_index_trimmed_twice_carries_one_count.py` (3), `test_memory_context_hard_cap.py` (5), `test_memory_context_nudge_integration.py` (6), `test_recalled_notes_are_fenced_as_data.py` (6), `test_the_memory_index_does_not_eat_the_whole_budget.py` (7) | all passed (40) |
| invariant scanners: `test_no_personal_data_is_committed.py` (18), `test_no_secrets_are_committed.py` (34), `test_every_advertised_tool_is_reachable_through_the_dispatch.py` (2), `test_the_core_map_names_only_symbols_that_exist.py` (3), `test_a_dead_helper_is_not_kept_defined.py` (1), `test_the_code_is_english_and_the_matchers_are_german.py` (41), `test_a_prompt_module_triggers_on_what_a_user_writes.py` (293), `test_a_prompt_head_that_does_not_move.py` (5), `test_prompt_token_budget.py` + `test_memory_context_budget.py` (19) | all passed (416) |

I did **not** run the full `tests/` suite in the cage (the task forbids it);
this is stated plainly.  No test-configuration file (`conftest.py`,
`pytest.ini`, `setup.cfg`, `tox.ini`, `pyproject.toml` pytest section) was
changed.

## Real-run probes for the integrator (`scratch/realrun.json` style)

I cannot run against a model.  Probes that would show the move on the product
path (a call touches `delfin/agent/prompt_loader.py` and the new
`delfin/agent/memory_selection.py`):

1. prompt: `"how often should I repeat the tests?"`
   workspace: a checked-out project whose `~/.delfin/projects/<slug>/memory/`
   holds a memory titled "Test repeats rule"; expected difference: none in the
   built prompt bytes (same memory block before/after), and the `import` line
   in a traceback / stack shows `memory_selection._drop_superseded_subjects`.
2. prompt: `"what is the virtualenv for the quantum package?"`
   workspace: same store; expected difference: none in bytes; the module
   file of `_filter_memory_index` is `delfin/agent/memory_selection.py`.
3. `delfin-agent chat -p "summarise"` on the branch: expected `prompt_loader`
   `__file__` unchanged, `memory_selection.py` loaded in the process.

## Prior art

`scratch/EXISTING.md` lists every existing mechanism found; reused:
`tools/split_extract.py` (the move), `tools/SPLIT_README.md` (procedure),
`tests/test_the_report_evidence_split_keeps_the_old_path_live.py` (test
pattern), `tests/fixtures/prompt_surface` + `delfin.agent.prompt_surface`
(golden pattern and pinned environment), `tests/fixtures/module_size_budget.txt`,
`import_time_cycles.txt`, `duplication_census.txt`, `fail_open_census.json`
(ratchets), `memory_entry.py` re-export precedent, `memory_store` helpers
(not re-implemented — C05 keeps its lazy imports).

## Six final-tier questions

1. **Proof without intent?** The identity test compares `getattr(pl, name) is
   getattr(ms, name)` for the same 19 names; a same-named local shadow would
   make `is` false, not true.  The golden is a committed byte file rendered
   from a different tree (`scratch/base_main`), compared against a fresh child
   render of the branch — a stub cannot produce the 53,839 bytes.  The
   mutation proof drove the real prompt path.  The one weak spot: `hasattr`
   alone in `test_the_recall_helpers...` is weaker than `is`; the `is` test
   right after carries the intent.
2. **New state file/marker?** The fixture `tests/fixtures/prompt_surface_memory/memory_prompt.txt`
   is read-only test data; created once in the commit, never rewritten at
   run time.  Nothing else new persists.  Second run: idempotent (child writes
   its store under `tmp_path`).
3. **State written before the act?** No new runtime state is written by the
   product change — the move adds no writes.
4. **Control characters in notices?** The golden contains memory text that
   already passes the existing fence logic (`untrusted.wrap_as` in
   `_fence_notes`); this PR adds no new terminal/notice channel.  The test
   only reads subprocess stdout.
5. **Product caller that fires each rule?** `PromptLoader._gather_memory_entries`
   (in `prompt_loader`, unchanged) calls `_drop_superseded_subjects`,
   `_topical_tokens`, `_filter_memory_index`, `_fit_memory_index` through the
   re-export.  The golden drives `PromptLoader.build_system_prompt` via
   `delfin.agent.prompt_surface`, the same builder the engine calls.
6. **Bounds on parsers / concurrency?** The new module has no new parser; it is
   the same pure helpers (regexes compiled once).  The test's child has
   `timeout=300`; readings are deterministic (fixed state, TZ=UTC).  Two
   concurrent test runs use separate `tmp_path`, separate HOME/DELFIN_STATE.

## What I did NOT do

* Did not run the full `tests/` suite (forbidden in the cage).
* Did not touch `delfin/agent/pack/**`, `skill_safety.py`, `skill_share.py`,
  `engine.py`, `delfin/manta/**`, `delfin/weddell/**`, or any viewer/ChemDarwin
  path.
* Did not push, did not stash, did not `git worktree add`.
* Did not change `prompt_loader.py` beyond the re-export block and removing
  the moved lines.
* `compose_sections` (C17) is not moved (kept for a later step).

## Honest note

One scratch probe script (`scratch/` step) called `memory_store.save_typed_memory`
without setting `DELFIN_STATE`, so it attempted a write to the cage-hidden
`~/.delfin` store (path printed: `.../.delfin/projects/-repo-f4cceba84d9e/memory/project_repeat-rule.md`).
The cage hides `~/.delfin` and `delete_typed_memory` returned `None`; I could
not confirm whether the file exists or remove it.  Tests themselves all use
`tmp_path` + `DELFIN_STATE`.
