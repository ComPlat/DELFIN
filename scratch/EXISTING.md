# EXISTING — r-n-split-calc-browser

Searched on origin/main (209590d2f) before the first code commit.

## Existing definitions the task touches

| name | file:line | purpose |
|---|---|---|
| `create_tab` | delfin/dashboard/tab_calculations_browser.py:205 | The whole Calculations Browser; 15,961 lines on main (budget ceiling 16,006). |
| `_calc_parse_xyz_line` | delfin/dashboard/tab_calculations_browser.py:6982 | Parse one XYZ coordinate line into `(symbol, vec)`. |
| `_calc_parse_xyz_lines` | delfin/dashboard/tab_calculations_browser.py:7005 | Parse lines, with `expected_atoms`/`allow_skip`; used by the frame-copy handler (line 9353) outside the alignment block. |
| `_calc_build_xyz_from_symbols_coords` | delfin/dashboard/tab_calculations_browser.py:7028 | Format `(symbols, coords)` as an XYZ block. |
| `_calc_parse_reference_xyz_input` | delfin/dashboard/tab_calculations_browser.py:7034 | Read the pasted reference box (multi-frame XYZ or bare lines). |
| `_calc_get_current_xyz_model` | delfin/dashboard/tab_calculations_browser.py:7048 | Read the loaded frame from the tab's `state` (`xyz_frames`, `xyz_current_frame`). |
| `_calc_kabsch_align` | delfin/dashboard/tab_calculations_browser.py:7062 | SVD superposition with optional atom mapping. |
| `_calc_sq_distance_matrix` | delfin/dashboard/tab_calculations_browser.py:7100 | Thin wrapper: delegates to `calc_table.square_distance_matrix`. |
| `_calc_element_assignment_for_rotation` | delfin/dashboard/tab_calculations_browser.py:7103 | Thin wrapper: delegates to `calc_table.element_assignment_for_rotation(..., on_missing_scipy='raise')`. |
| `_calc_generate_proper_axis_rotations` | delfin/dashboard/tab_calculations_browser.py:7115 | Thin wrapper: delegates to `calc_table.proper_axis_rotations`. |
| `_calc_random_rotation_matrices` | delfin/dashboard/tab_calculations_browser.py:7118 | Seeded random rotation matrices. |
| `_calc_rdkit_best_alignment_from_xyz` | delfin/dashboard/tab_calculations_browser.py:7137 | RDKit candidate alignment (returns None when rdkit missing). |
| `_calc_topology_mappings_from_xyz` | delfin/dashboard/tab_calculations_browser.py:7198 | Connectivity-based candidate mappings. |
| `_calc_invert_mapping` | delfin/dashboard/tab_calculations_browser.py:7259 | Invert an atom mapping. |
| `_calc_local_swap_optimize_mapping` | delfin/dashboard/tab_calculations_browser.py:7275 | Local same-element swap improvement. |
| `_calc_refine_alignment_with_mapping` | delfin/dashboard/tab_calculations_browser.py:7320 | Iterative refine with element reassignment. |
| `_calc_align_reference_to_target` | delfin/dashboard/tab_calculations_browser.py:7383 | Entry point: scores candidates, tries normal and inverted reference. |
| `calc_table.square_distance_matrix` | delfin/dashboard/calc_table.py:556 | Shared distance matrix (already used by browser + orca builder). |
| `calc_table.element_assignment_for_rotation` | delfin/dashboard/calc_table.py:571 | Shared Hungarian element assignment, parameterised error/no-answer on missing SciPy. |
| `calc_table.proper_axis_rotations` | delfin/dashboard/calc_table.py:628 | Shared 24 proper axis rotations. |
| `parse_xyz_frames` | delfin/dashboard/molecule_viewer.py:6711 | XYZ frame parser used by the reference input reader. |
| `_orca_kabsch_align` | delfin/dashboard/tab_orca_builder.py:91 | ORCA builder's separate Kabsch; different contract, not a clone of this section. |
| `map_atoms` / `kabsch_rt` | delfin/atom_mapping.py:469 / 376 | Builder atom mapping; separate caller/contract, not moved. |
| `module_size_budget.txt` rows | tests/fixtures/module_size_budget.txt:103,104,105,131 | Ratchet ceilings: `create_tab` 16006, module 16206 (measured 15961 / 16165 on main). |
| `duplication_census.txt` rows | tests/fixtures/duplication_census.txt:75..158 | Frozen clone census; none of the 16 alignment functions is a member on main. |
| `test_the_dashboard_stays_within_its_budget` | tests/test_no_agent_module_grows_past_its_budget.py:145 | Consumes the budget fixture. |
| `test_the_working_tree_matches_the_recorded_census` | tests/test_the_duplication_census_freezes_its_number.py:215 | Consumes the census fixture. |

## Task parts

| part of task | status | note |
|---|---|---|
| Cut the 16 alignment functions (main lines 6982-7551) into `delfin/dashboard/tab_calculations_browser_alignment.py` | MISSING on main | Old branch `wave/n-split-calc-browser/zz-land` did it at 58460cf6a on an older base; not on main. Three functions in the block now delegate to `calc_table`, and `_calc_get_current_xyz_model` takes `state` as a parameter in the module. |
| Keep 5 delegations in `create_tab` (parse_xyz_lines, build_xyz_from_symbols_coords, parse_reference_xyz_input, get_current_xyz_model, align_reference_to_target) so patches on the old path still reach the button | PARTIAL | Old branch's delegation shape applies; `_calc_get_current_xyz_model` wraps `_alignment._calc_get_current_xyz_model(state)`. |
| Lower budget fixture rows after shrink | MISSING | Shrink > SLACK (50) requires lowering lines in the same change (test docstring, compare() SHRANK branch). |
| Census fixture update if clusters change | TO VERIFY | Alignment functions are not in any cluster on main; run `delfin-dev dup --check` after the cut. |
| Test driving the real tab (REST/button click) proving files identical and patch paths | MISSING | Old test `tests/test_the_alignment_section_runs_from_its_own_module.py` on the old branch; adapt and extend with frame-copy delegation check and control test. |

## Existing analogous split (prior art reused as pattern, not code)

- `delfin/dashboard/calc_table.py` + `tests/test_the_table_toolkit_is_one_mechanism.py`: the previous dashboard split; thin wrappers keep old names alive in the tab.
- `delfin/dashboard/structure_viewer_fullscreen.py` + `tests/test_the_fullscreen_sheet_is_one_module_the_old_path_still_serves.py`: split module with old-path contract pinned by tests (used as the style for the red-on-base test).
- `delfin/agent/dup_census.py` (`delfin-dev dup --write` / `--check`): the fixture writer; `--write` refuses to raise the gated numbers.
