# SPLITPLAN — delfin/agent/prompt_loader.py (3,607 lines, origin/main 4b9299f35)

Base: `origin/main` 4b9299f359367c16e4953589394201d707580fc6 (merged into the branch
before building).  `wc -l delfin/agent/prompt_loader.py` = 3607, the exact row in
`tests/fixtures/module_size_budget.txt:15`.

## Tiling

Every line 1..3607 is in exactly one cluster.  Proof: `scratch/tile_check.py`
(reads the file, computes the coverage vector, prints
`tiling: every line in exactly one cluster: True` and
`unplaced top-level/class names: []`).

| id  | lines     | per | names | patched names (AST scan of tests/) | module-level deps (other clusters) | target module | order |
|-----|-----------|-----|-------|------------------------------------|------------------------------------|---------------|-------|
| C01 | 1–36      | 36  | `PromptSection` | none | none | stays | — |
| C02 | 37–79     | 43  | `_LANGUAGE_RULE_NAMES`, `_CRITICAL_RULES`, `_ROLE_TO_RULE_CATEGORY` | none | none | stays | — |
| C03 | 80–92     | 13  | `AVAILABLE_ON_DEMAND` | none | none | stays | — |
| C04 | 93–160    | 68  | `_declared_memory_domain`, `_read_text`, `_parse_yaml`, `_fence_notes`, `_notes_fence_overhead` | none | none | stays | — |
| C05 | 161–571   | 411 | `_CLOSED_CLASS`, `_topical_tokens`, `_SUBJECT_SIMILARITY`, `_RECENCY_TOKENS`, `_subject_signature`, `_same_subject`, `_names_a_different_subject`, `_created_at`, `_supersede_note`, `_drop_superseded_subjects`, `_MEMORY_INDEX_BUDGET_SHARE`, `_MEMORY_INDEX_MIN_CHARS`, `_RELATIVE_RELEVANCE_FLOOR`, `MEMORY_CONTEXT_HARD_CAP`, `_INDEX_POINTER_RE`, `_INDEX_COUNT_RE`, `_pointer_name`, `_fit_memory_index`, `_filter_memory_index` | **none** | **none** (all external uses are lazy function-local imports: `memory_store._tokenize`, `_normalise_text`, `_parse_frontmatter`, and `memory_entry._memory_body_only`) | **`delfin/agent/memory_selection.py` (LEAF)** | **1 (moved this PR)** |
| C06 | 572–579   | 8   | `_has_body` | none | none | stays | — |
| C07 | 580–765   | 186 | `PromptLoader` (`__init__`, `_session_toolsets`, `_hidden_tool_groups_note`, `_foreign_project_context`, `reset_session_prompt_state`, `_user_model_section`, `_cached_read`, `_load_profile_context`, `_load_relevant_playbook_context`) | 1: `PromptLoader.__init__` (`tests/test_a_manifest_is_checked_not_believed.py:86`, `patch.object`) | C04 `_read_text` | stays (class) | — |
| C08 | 766–1313  | 548 | `_gather_memory_entries`, `_load_external_memory_context`, knowledge/episode loaders | none | C04 `_fence_notes`, `_notes_fence_overhead`; C05 8 names | stays | after C05 |
| C09 | 1314–1529 | 216 | commit attribution, session env, withheld config | none | none | stays | — |
| C10 | 1530–1659 | 130 | repo-map/chemistry/decomposition/briefing/lessons loaders | none | C04 `_fence_notes` | candidate next | 3 |
| C11 | 1660–1787 | 128 | injection predicates, `_should_skip_section` | none | none | candidate next | 4 |
| C12 | 1788–1875 | 88  | language rule, critical anchor, disclosure note | none | C02, C03 | stays | — |
| C13 | 1876–2034 | 159 | pack file loaders (shared/role/spec/preset) | none | none | candidate next | 5 |
| C14 | 2035–2176 | 142 | generated blocks, workspace region blocks | none | none | candidate next | 6 |
| C15 | 2177–2579 | 403 | lazy-module triggers, detect/compact/strip | none | none | candidate next | 7 |
| C16 | 2580–2711 | 132 | template/routing/mode loaders | none | C04 `_parse_yaml` | candidate next | 2 |
| C17 | 2712–3452 | 741 | layer constants + `PromptLoader.compose_sections` (729) | none | C01 `PromptSection`, C04 `_declared_memory_domain`, C06 `_has_body` | stays (needs 2–4 first) | — |
| C18 | 3453–3570 | 118 | `build_system_prompt`, `prompt_size_report`, stable prefix | none | C19 `estimate_tokens` | stays | — |
| C19 | 3571–3607 | 37  | `estimate_tokens`, `format_prompt_size_report` | none | none | stays | — |

### Why C05 is the best leaf

* **Largest leaf**: 411 lines, no field of `deps` to another cluster for its own
  top-level nodes (`scratch/clusters.json`), and the four external symbols it
  calls (`_tokenize`, `_normalise_text`, `_parse_frontmatter`,
  `_memory_body_only`) are imported **inside its functions**, so the new module
  imports neither `prompt_loader` nor a cycle — verified by importing
  `delfin.agent.memory_selection` alone in a fresh interpreter.
* **No patched names**: AST scan of `tests/` for `patch(...)`,
  `patch.object(...)`, `monkeypatch.setattr(...)` on `delfin.agent.prompt_loader`
  or on a `prompt_loader` module alias found only
  `PromptLoader.__init__` (C07) and `pl.Pipeline`/`pl.run_step` in unrelated
  modules (`tests/test_jc*.py` import `delfin.pipeline` as `pl`).  No test
  patches a C05 name — so no patch-migration work and no patch-bite risk.
* **No back-edge**: nothing in C05 refers to `PromptLoader`, `PromptSection`,
  `PromptLoader` methods or C04 names; the only free names are builtins, `re`,
  `Exception` and the four lazy `memory_store`/`memory_entry` symbols.
* **Feeds the built prompt**: C05 is the memory-recall selection and index
  fitting used by `PromptLoader._gather_memory_entries` and
  `_load_external_memory_context` (C08), so the byte-for-byte prompt goldens
  cover the move; the 4-surface golden renders with an empty memory store, so a
  C05-only surface is covered by the existing tests that import its constants
  and by `test_recalled_notes_are_fenced_as_data.py` etc.

### Extraction order (leaves first)

1. **C05 → `delfin/agent/memory_selection.py`** (this PR; 411 lines, leaf).
2. C16 (132, dep only C04 `_parse_yaml`) → `delfin/agent/prompt_templates.py`.
3. C10 (130, dep only C04 `_fence_notes`) → `delfin/agent/prompt_context_block.py`.
4. C11 (128, leaf) → `delfin/agent/prompt_predicates.py`.
5. C13 (159, leaf) → `delfin/agent/prompt_pack_loader.py`.
6. C14 (142, leaf) → `delfin/agent/prompt_workspace_blocks.py`.
7. C15 (403, leaf) → `delfin/agent/lazy_triggers.py`.
8. C08 (548, depends on C05) → `delfin/agent/memory_context_block.py`.
9. C17 (`compose_sections`, 741) last, after its dependencies (C01/C04/C06) or
   kept as the `PromptLoader` class body.
10. C09, C18, C19 as small tails.

## Test consumers of C05 (readers, not patchers)

`git grep -l -w <name> tests/`: `_SUBJECT_SIMILARITY` (1 file),
`_MEMORY_INDEX_BUDGET_SHARE` (1), `MEMORY_CONTEXT_HARD_CAP` (3),
`_fit_memory_index` (1), `_filter_memory_index` (4).  All read the name through
`delfin.agent.prompt_loader`; the re-export in prompt_loader keeps them green and
the identity test `old.X is new.X` pins that they are the same objects.

## Ratchets touched by the move

* `tests/fixtures/module_size_budget.txt:15` — `module 3607 delfin/agent/prompt_loader.py`
  drops to the new actual line count; `memory_selection.py` is 411 lines (<1500,
  no row).
* `tests/fixtures/duplication_census.txt` / `tests/fixtures/fail_open_census.json`
  — no `prompt_loader` rows today (`grep -c prompt_loader` = 0), so nothing to
  rename; the new module has no duplicated mechanism and no fail-open handler.
* `tests/fixtures/import_time_cycles.txt` — unchanged (new module has no cycle).

## Tiling proof command

```
$ PYTHONPATH=. python3 scratch/tile_check.py
total lines: 3607
tiling: every line in exactly one cluster: True
unplaced top-level/class names: []
```
