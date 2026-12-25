# EXISTING — prior art for package b1-split-prompt-loader (REUSE FIRST)

Search basis: `git grep -n` over `tools/`, `tests/`, `delfin/` for the task's
key words (split, extract, re-export, cluster map, memory selection).

## Existing mechanisms the task touches

| mechanism | where | purpose | status |
|---|---|---|---|
| `tools/split_extract.py` | `tools/split_extract.py:1-330` | Mechanical extractor: moves whole top-level units verbatim into a new module, writes the needed import block, replaces them in the shim by a re-export `from <new> import (...)` line. Symtable-based reference closure, `--dry-run` writes nothing. | **EXISTS — reused** for the C05 move (`--shim delfin/agent/prompt_loader.py --module delfin/agent/memory_selection.py --names ... --dry-run`, then without `--dry-run`). Not a second copy: the move is produced by it. |
| `tools/split_depgraph.py` | `tools/split_depgraph.py` | Dependency graph helper for split planning (MANTA). | EXISTS; not needed here (our cluster map is computed by `scratch/tile_check.py` over one file; `split_depgraph.py` maps inter-module deps for the smiles plan). |
| `tools/SPLIT_README.md` | `tools/SPLIT_README.md` | Documents the pure-move workflow (plan → closure check → step → registry). | EXISTS — followed as the procedure. |
| `tests/test_the_report_evidence_split_keeps_the_old_path_live.py` | tests:1-140 | Precedent test for a pure move: moved names live in the new module, old path hands back the SAME objects (`is`), and a patch on the old path still bites through the product entry point. | **EXISTS — pattern reused** for the identity + patch-bite test of this move (`tests/test_the_memory_recall_split_keeps_the_old_path_live.py`). |
| `tests/test_a_pure_move_renders_the_same_page.py` | tests:1-120 | Precedent for "a pure move renders byte-identically": comparison instrument rendered before/after in a throwaway repo. | EXISTS — the analogous instrument here is the prompt-surface golden + `ast.dump` equivalence script. |
| `tests/fixtures/prompt_surface/*/prompt.txt` | 4 surfaces | Byte-for-byte golden of the built system prompt per surface. | EXISTS — run unchanged to prove the move did not alter the built prompt. |
| `tests/fixtures/module_size_budget.txt` | lines 15, 48 | Ratchet of module/function line ceilings. | EXISTS — row 15 (`module 3607 delfin/agent/prompt_loader.py`) lowered in the same commit. |
| `tests/fixtures/import_time_cycles.txt` | file | Import-time cycle ratchet. | EXISTS — unchanged (new module imports nothing from `prompt_loader`). |
| `tests/fixtures/duplication_census.txt` | file | Duplication census, pinned by `tests/test_the_duplication_census_freezes_its_number.py`. | EXISTS — no `prompt_loader` row; new module has no duplicated mechanism. |
| `tests/fixtures/fail_open_census.json` | file | Fail-open handler census. | EXISTS — no `prompt_loader` row; new module has no broad handler. |
| `delfin/agent/memory_entry.py` | `memory_entry.py:128-133` re-exports | `_memory_body_only`, `_memory_entry_chunk`, `_memory_entry_header` already live outside `prompt_loader` and are re-exported into it. | EXISTS — extended by analogy: `memory_selection.py` is the second such split; `prompt_loader` re-exports the moved names the same way. |
| `delfin/agent/memory_store.py` | `memory_store.py:_tokenize` (405+), `_normalise_text`, `_parse_frontmatter`, `bm25_scores`, `filter_memory_index`, `domain_visible`, `memory_text_domain` | Memory store helpers the moved C05 code calls lazily. | EXISTS — NOT re-implemented; C05 keeps its function-local `from .memory_store import ...` lines verbatim. |
| `delfin/agent/dup_census.py` | `delfin/agent/dup_census.py` | Generator of `duplication_census.txt`. | EXISTS — measured to check no new duplicate from the move. |

## Task parts

| part | status |
|---|---|
| (a) cluster map + tiling proof script + SPLITPLAN.md | **MISSING → built** (`scratch/tile_check.py` + `scratch/SPLITPLAN.md`) |
| (b) move best leaf C05 → `delfin/agent/memory_selection.py` | **MISSING → built** via `tools/split_extract.py` |
| re-export so `delfin.agent.prompt_loader.X is memory_selection.X` | **PARTIAL (exists as a mechanism)** — `tools/split_extract.py` inserts it; nothing to build |
| identity test red on main | **MISSING → built** `tests/test_the_memory_recall_split_keeps_the_old_path_live.py` |
| prompt-surface golden unchanged | **EXISTS** — run, not rebuilt (no golden covers memory-bearing surface; see PR.md: the new test drives `_gather_memory_entries` with a seeded store and asserts byte-identical prompt output before/after the move) |
| ratchet row update | **EXISTS** — lower row 15 |
