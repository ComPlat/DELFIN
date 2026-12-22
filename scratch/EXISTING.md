# EXISTING — prior art for "Classic and manual job population and the OCCUPIER file rewrite each exist once"

Measured on origin/main (263a267ae) via `git grep` / `read_file`, before any code commit.

## Classic / manual job population

| existing | file:line | purpose | status |
|---|---|---|---|
| `_populate_classic_jobs` | delfin/workflows/engine/classic.py:2074 | builds classic ox/red WorkflowJobs (prefix `classic_`, parity multiplicity, `calc_initial` gate, `esd_S0` fallback dep) | PARTIAL — clone of the row below (census clone-size 1213, tests/fixtures/duplication_census.txt:54) |
| `_populate_manual_jobs` | delfin/workflows/engine/classic.py:2403 | builds manual ox/red WorkflowJobs (prefix `manual_`, per-step `multiplicity_*`/`BrokenSym_*` config) | PARTIAL — the other half of the same clone pair |
| `_filtered_neutral_properties` (×3: inside both populators + `build_occupier_jobs._filtered_neutral_properties` in delfin/workflows/engine/occupier.py) | census row tests/fixtures/duplication_census.txt:70 (clone-size 143) | IP/EA property filter from `properties_of_interest` + step sets | EXISTS as a triplicated nested helper — extend: lift to one shared module-level function |
| `_parse_int`, `_extract_manual_broken_sym`, `_step_enabled` | delfin/workflows/engine/classic.py:2730, :2837 (and `_step_enabled` in same module) | scalar/config helpers already shared | EXISTS — reuse as-is |
| `_parse_step_set` | imported at delfin/workflows/engine/classic.py:27 | step-set parsing | EXISTS — reuse as-is |
| `execute_classic_workflows` / `execute_manually_workflows` | delfin/workflows/engine/classic.py (~1892, ~2010) | product entry points, one call each to the populators; themselves a census clone pair (clone-size 291, fixture:59) | EXISTS — the two entry points and their call sites stay; the task names *population*, so the execute wrappers are out of scope beyond what population requires |
| `delfin/parallel_classic_manually.py:10-11` | re-exports `_populate_classic_jobs/_populate_manual_jobs` | legacy import surface | EXISTS — must keep re-exporting working names (no behaviour change) |

## OCCUPIER file rewrite (preferred-index rewrite of OCCUPIER.txt)

| existing | file:line | purpose | status |
|---|---|---|---|
| `_PREFERRED_INDEX_RE`, `_OVERRIDE_MARKER_RE`, `_FSPE_LINE_RE` | delfin/cli.py (module level, near top) | regexes for the Preferred Index line, the override marker, the FSPE listing | EXISTS — reuse as-is |
| `_apply_occupier_overrides` | delfin/cli.py:649 | full rewrite: sub Preferred Index, insert marker, retag FSPE lines, refresh artifacts via `read_occupier_file`, record in override map + state json | EXISTS (rich copy) |
| inline post-OCCUPIER re-apply block inside `main()` | delfin/cli.py:2271-2287 | after the OCCUPIER phase, re-reads OCCUPIER.txt and re-subn the Preferred Index — a WEAKER second copy: no marker, no FSPE retag, no original-index capture | PARTIAL/dupe — this is the second existence the package names; fold into a single rewrite function both call |
| `_occ_overrides_pending_rewrite` producer | delfin/cli.py:854 (set by `_apply_occupier_overrides`) | carries overrides across the OCCUPIER phase | EXISTS — keep the key and its lifecycle |
| `read_occupier_file` | delfin (imported by cli.py) | artifact refresh after the rewrite | EXISTS — reuse |

## Census / ratchet machinery (measurement, don't rebuild)

| existing | file:line | purpose | status |
|---|---|---|---|
| `delfin/agent/dup_census.py` (`census`, `clone_clusters`, `compare`, `render`, `load`) | delfin/agent/dup_census.py:747,1104,1172,1294,1125 | measures clone clusters over delfin/ | EXISTS — measure with it |
| `tests/test_the_duplication_census_freezes_its_number.py` | whole file | ratchet: fixture only goes DOWN via `delfin-dev dup --write` | EXISTS — regenerate fixture with the sanctioned command after folding |
| `tests/test_override_downstream.py` | tests/test_override_downstream.py | consumer tests of `_PREFERRED_INDEX_RE`/`_OVERRIDE_MARKER_RE`/downstream logic | EXISTS — run before/after |

## Marking of the task's parts

1. Classic+manual job population exists once → **PARTIAL** (build: one shared population mechanism; per-mode differences become policy).
2. OCCUPIER file rewrite exists once → **PARTIAL** (build: one rewrite function; `main()` block and `_apply_occupier_overrides` both call it).
3. Census reflects it, ratchet stays green → measure with EXISTS tooling.
