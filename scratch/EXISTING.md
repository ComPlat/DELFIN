# EXISTING.md — prior art on origin/main (1e4c53507) for r-w240 recut

Line numbers measured with `git grep -n` on this checkout (HEAD == origin/main).

## Item 1 — one element allow-list, one metal set, one Hartree factor: **EXISTS on main**

| what | where | purpose |
|---|---|---|
| `is_element_symbol` | delfin/atom_mapping.py:102 | the tree's one element allow-list check |
| used in `_parse_xyz` | delfin/analysis/results_overview.py:880 | hostile first column is not an atom |
| used in `_parse_xyz_file` | delfin/analysis/results_overview.py:2353 | same, plain-XYZ reader |
| used in `_parse_orca_inp_xyz` | delfin/analysis/results_overview.py:2397 | same, ORCA `* xyz` reader |
| HTML escape in formula renderer | delfin/analysis/results_overview.py:1231 | `html.escape` before sub/sup markup |
| TeX escape table | delfin/analysis/results_overview.py:1239 | specials incl. `\textbackslash{}` |
| `metal_symbols()` | delfin/atom_mapping.py:188 | the one metal set (by category, incl. lanthanides/actinides) |
| metal set consumed | delfin/analysis/results_overview.py:404,941,1068,1331,1387,1450,1510,1619,1656,1788 | all overview metal checks read it |
| `HARTREE_TO_KJ_MOL` | delfin/common/units.py:32 | CODATA value, one source |
| imported + aliased | delfin/analysis/results_overview.py:32,39 | `HARTREE_KJ_MOL = HARTREE_TO_KJ_MOL` |
| remaining literals governed | tests/fixtures/coarse_energy_factors.txt + tests/test_one_source_for_energy_factors.py | two-directional ratchet; coarse copies pinned pending measured migration |
| landed by | commits 049425d3e ("a coordinate file is data, not HTML or LaTeX"), f7d648f6a ("units: one conversion"), c1c0d71de ("says unknown, not unbekannt") | the old arm's item-1 content already merged |

Tests on main covering it: tests/test_results_overview_hostile_input_is_neutralised.py, tests/test_the_energy_conversion_is_the_codata_one.py, tests/test_the_results_overview_reads_one_periodic_table.py.

## Item 2 — a stage publishes its optimised geometry: **EXISTS on main**

| what | where | purpose |
|---|---|---|
| `REDOX_STAGES` (all six) | delfin/analysis/results_overview.py:2334 | one stage-order list incl. ox_step_2/3 |
| `state_geometries` | delfin/analysis/results_overview.py:2436 | prefers `<stage>.xyz` (label "optimised"), falls back to `<stage>.inp` labelled "start geometry"; per-stage charge |
| fixture | tests/fixtures/results_overview/stand_in_run.py (`build_run`, `add_stage`, `zn_n_distance`) | .inp and .xyz deliberately differ |
| test | tests/test_a_stage_reports_its_optimised_geometry.py | pins the preference + label |

## Item 3 — the stage selector offers what the run has: **PARTIAL — the build**

| what | where | purpose | state |
|---|---|---|---|
| `STAGE_CHOICES` | delfin/dashboard/tab_results_overview.py:40 | static tuple ("initial",)+REDOX_STAGES | EXISTS (static default) |
| widget init `options=STAGE_CHOICES` | delfin/dashboard/tab_results_overview.py:353 | selector starts from the fixed list | EXISTS |
| `_redox_stage_columns` | delfin/dashboard/tab_results_overview.py:124 | discovery for the CSV/XLSX *columns* — the pattern to reuse: iterate rows, `state_geometries(row["path"])`, skip unreadable, order by REDOX_STAGES | EXISTS (columns only) |
| `_stage_geometries` | delfin/dashboard/tab_results_overview.py:480 | filter exports by selector value; "initial" means S0 | EXISTS |
| `_on_rescan` | delfin/dashboard/tab_results_overview.py:509 | refreshes `_calc_select` only — never touches `_stage_select.options`; no discovery over discovered runs; `_refresh_stage_options` does not exist anywhere (git grep, rc=1) | **MISSING — this arm builds it** |

## Item 4 — slurm_tests refuses a leading dash: **EXISTS on main**

| what | where | purpose |
|---|---|---|
| `_require` leading-dash refusal | delfin/agent/slurm_tests.py:81 | every allow-listed value refuses leading '-' |
| raw `repo` dash refusal BEFORE resolve | delfin/agent/slurm_tests.py:157 | resolve would rewrite "-watch" to "/.../-watch" past the allow-list |
| test | tests/test_t6_adversarial_newline_injection.py::test_leading_dash_refused (parametrized incl. repo) | green on main (164-pass control run) |
| landed by | commit 71df23ab3 ("Refuse a leading dash in the slurm repo before it is resolved") | merged |

## Reference branch

`wave/w240/rov-a2` (read via git show only, never merged): commits 3552edeef,
cdc4f6119, dc4b03739, 1685b165f. Items 1, 2, 4 of its content reached main via
the commits above. Only dc4b03739's selector-discovery half has no equivalent
on main — rebuilt here (its `_refresh_stage_options` shape, adapted so the
1821-line budget of tab_results_overview.py is not exceeded: the loop body is
a new module-level helper, and net lines stay <= budget via the extraction in
the same commit).
