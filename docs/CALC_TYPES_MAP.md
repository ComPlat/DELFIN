# CALC TYPES MAP — which phase reads which CONTROL block

Scope: `delfin/cli.py` main chain (run order: structure → start.txt → method
(OCCUPIER | classic | manually) → ESD → hyperpol_xTB → tadf_xTB →
thermodynamics; CO2 has its own subcommand `delfin co2`,
cli.py:1061 `_run_co2_subcommand`).

Every claim of independence below is proven by
`tests/test_calc_types_dropdown.py`: each phase runs from a CONTROL holding
only that block plus `start.txt`, binaries stubbed (see the test file).

## 0. The Submit tab's entries and the keys their runs read

Every entry but the DELFIN workflow and CO2 has a small template in
`delfin/define.py` that holds the keys its run reads and nothing else; the
values are the big template's. The CONTROL field does not show it: it shows
a short field (`*_FIELD`) with what a person decides there, and at submit
the tab completes the field from the template
(`submit_form.completed_for_the_run`): every other key at the template's
value, a line of the field wins, a key the template lacks is added. The
job's CONTROL.txt is whole. A CONTROL in the field that names `method` (any
full CONTROL) is sent as it stands.

| entry | the field shows |
|---|---|
| every one of the four | `charge`, `multiplicity_global_opt`, `smiles_converter=AUTO`, `PRESET=STANDARD` (the builder and the funnel for whoever skips step 2), `implicit_solvation_model`, `solvent` |
| Global optimisation only | `global_optimizer`, `global_opt_method` |
| Fukui indices | `functional`, `main_basisset`, `disp_corr` |
| xTB hyperpolarizability | `hyperpol_xTB_engine`, `hyperpol_xTB_wavelengths` |
| xTB TADF screening | `tadf_xTB_excited_method` |

`tests/test_each_calculation_template_holds_what_its_run_reads.py` runs each
entry from its field and from the CONTROL it started from before (binaries
stubbed) and finds the same ORCA/xTB inputs and the same sbatch call; the
field completed is the template byte for byte, and with `PRESET=STANDARD`
no silently completed key sets the funnel another way than the preset.

| entry | template | run | keys |
|---|---|---|---|
| Global optimisation only | `GOAT_ONLY_TEMPLATE` | `delfin` main chain, classic with nothing after GOAT (`submit_form.only_global_optimisation`) | input, charge, solvation; structure steps 1-3; `global_optimizer`, `global_opt_method`, `global_opt_mlip_model`, `global_opt_time_limit`, `multiplicity_global_opt`, `xTB_method`, `XTB_preOPT`, `XTB_SOLVATOR`, `number_explicit_solv_molecules` (`pipeline.run_classic_phase`, `xtb_crest.XTB_GOAT`); `method`, `calc_initial`, `oxidation_steps`, `reduction_steps` and the module switches `only_global_optimisation` writes; `PAL`, `maxcore`, `parallel_workflows`, `pal_jobs` (global job manager) |
| Fukui indices | `FUKUI_TEMPLATE` | `delfin/cli_fukui.py` | input, charge, solvation; structure steps 1-3 (SMILES input); `multiplicity_0`, `multiplicity_global_opt`; the level of theory the bang line, basis, relativity and per-atom basis read (`xyz_io._build_bang_line`, `utils.resolve_level_of_theory`, `xyz_io.read_and_modify_file_1`); `print_MOs`, `print_Loewdin_population_analysis`; `PAL`, `maxcore`. `method=none`: the validator needs it, `cli_fukui` never reads it |
| xTB hyperpolarizability | `HYPERPOL_XTB_TEMPLATE` | `pipeline.run_hyperpol_xtb_phase` | input, charge, solvation; structure steps 1-3; `multiplicity_global_opt`, `method=none`; the `hyperpol_xTB*` block; `PAL`, `maxcore`, `parallel_workflows`, `pal_jobs` |
| xTB TADF screening | `TADF_XTB_TEMPLATE` | `pipeline.run_tadf_xtb_phase` | as hyperpolarizability, with the `tadf_xTB*` block and `xTB_method` |
| CO2 coordination | `CO2_COORDINATION_TEMPLATE` | full OCCUPIER chain, then `delfin co2` | the whole big template plus the CO2 block (section 7) |

Not in the xTB templates: a step 4 global optimisation. `XTB_GOAT` is called
from the method phases only, and `method=none` runs none of them.

## 1. hyperpol_xTB — INDEPENDENT (only start.txt)

- Phase reads: `delfin/cli.py:2298` (gate `hyperpol_xTB=yes`) →
  `delfin/workflows/pipeline.py:837 run_hyperpol_xtb_phase`.
- Keys read: `hyperpol_xTB`, `hyperpol_xTB_xyz` (default `start.txt`),
  `hyperpol_xTB_preopt`, `hyperpol_xTB_engine`, `hyperpol_xTB_bfw`,
  `hyperpol_xTB_wavelengths`, `hyperpol_xTB_energy_window`,
  `maxcore` (pipeline.py:846-868) — plus PAL/charge/multiplicity from ctx.
- Needs the DFT chain? **No.** It reads xyz from `hyperpol_xTB_xyz`/
  start.txt and calls xTB-family binaries only. No `method`, no
  OCCUPIER/classic/manually phase runs: with `method` empty and only
  hyperpol/tadf enabled, `method_token` stays `None` (cli.py:2222) and the
  OCCUPIER/classic/manually blocks (cli.py:2248/2272/2277) are skipped.
- Shared keys with the main chain: only resources (`PAL`, `maxcore`) and
  charge/multiplicity.

## 2. tadf_xTB — INDEPENDENT (only start.txt)

- Phase reads: `delfin/cli.py:2304` (gate `tadf_xTB=yes`) →
  `delfin/workflows/pipeline.py:1011 run_tadf_xtb_phase`.
- Keys read: `tadf_xTB`, `tadf_xTB_xyz` (default `start.txt`),
  `tadf_xTB_preopt`, `tadf_xTB_excited_method`, `tadf_xTB_bfw`,
  `tadf_xTB_energy_window`, `tadf_xTB_run_t1_opt`, `xTB_method`,
  `maxcore` (pipeline.py:1017-1031).
- Needs the DFT chain? **No.** Same reasoning as hyperpol_xTB; with
  `method` unset the DFT phases never start.
- Shared keys with the main chain: resources only (`PAL`, `maxcore`,
  `xTB_method` which the GOAT/GUPPY chain also names).

## 3. ESD — CONNECTED to the normal chain (stays attached)

- Phase reads: `delfin/cli.py:2281` (gate `esd_enabled`) →
  `delfin/workflows/pipeline.py:788 run_esd_phase` →
  `execute_esd_module` + `delfin/esd_input_generator.py`.
- Needs the DFT chain? **Yes.** cli.py:2281-2282: ESD runs only under
  `method_token in (None, "classic")` — it consumes the classic phase's
  excited-state jobs (`esd_added_to_classic`) and its inputs are ORCA
  inputs generated from the DFT workspace (ESD_T1_opt, TDDFT settings,
  deltaSCF settings feed ORCA %blocks in esd_input_generator.py:260, 862,
  1297, 2411).
- Electrical Properties (`elprop_*`) and TDDFT Settings (`TDDFT_*`) and
  deltaSCF Settings (`deltaSCF_*`) are read by `delfin/esd_input_generator.py`
  inside the ESD/ORCA input generation — they are ESD's own settings and
  stay in the normal template as its switch block (task point c). No part
  is independent: each feeds the ORCA inputs of the DFT chain.
- Shared keys with the main chain: `ESD_modul` gates inside the method
  resolution (cli.py:2197); `ESD_modus` bracket default is guarded in
  tests/test_new_control_template_head.py:78-82.

## 4. Electrical Properties — ESD-attached (see 3)

- Read by `delfin/esd_input_generator.py:260 generate_elprop_block`
  (`elprop_Dipole/Quadrupole/Hyperpol/Polar...`) into ESD's ORCA inputs.
- Needs the DFT chain? Yes (ORCA inputs of the ESD module). Shared keys:
  none outside the ESD block.

## 5. TDDFT Settings — ESD-attached (see 3)

- Read by `delfin/esd_input_generator.py` (alias table
  `delfin/config.py:103/112` maps `tddftnroots`/`esdnroots` →
  `TDDFT_nroots`); feeds TDDFT %blocks of the ESD outputs.
- Needs the DFT chain? Yes.

## 6. deltaSCF Settings — ESD-attached (see 3)

- Read by `delfin/esd_input_generator.py:862/1297` (`deltaSCF_DOMOM`,
  `deltaSCF_PMOM`, ...); `ESD_modus=deltaSCF` selects the mode.
- Needs the DFT chain? Yes.

## 7. CO2 coordination — own subcommand, needs the OCCUPIER chain

- Phase reads: `delfin/co2/CO2_Coordinator6.py` via
  `delfin/cli.py:1061 _run_co2_subcommand` (own argparse prog `delfin co2`),
  and inside the main chain at `delfin/cli.py:859` (override cascade) and
  `delfin/cli.py:1591` (workspace recovery, `CO2_coordination/CONTROL.txt`).
- Keys: `co2_coordination=on/off`, `co2_species_delta` (cli.py:864-866;
  colon-assignment dialect in config.py:118).
- Needs the DFT chain? **Yes — the FULL OCCUPIER chain.** The CO2
  workspace is recovered "from current DELFIN outputs" (cli.py:1602-1610
  `setup_co2_from_delfin`), and the cascade at cli.py:855-870 invalidates
  CO2 workspaces when OCCUPIER overrides upstream of the CO2 species
  change. It is the normal template plus its block at the bottom.

## 8. Thermodynamics — option of the normal chain

- Phase reads: `delfin/cli.py:2318` (gate
  `stability_constant=yes`, forced `calc_initial=yes` at cli.py:2205) →
  `delfin/stability_constant.py:1166 run_stability_constant_phase`.
  (Gate line refreshed from 2317 after the sanitizer commit shifted the
  block; verified against the shipped cli.py source this wave.)
- Needs the DFT chain? **Yes.** It runs initial-calculation + FREQ jobs;
  with `calc_initial=no` it forces the initial calculation (cli.py:2205),
  and it embeds into the OCCUPIER scheduler
  (`stability_constant_embedded_complete`, cli.py:2319).

## Summary table

| block | phase entry | DFT chain? | shared keys |
|---|---|---|---|
| hyperpol_xTB | cli.py:2298 → pipeline.py:837 | no — start.txt | PAL, maxcore |
| tadf_xTB | cli.py:2304 → pipeline.py:1011 | no — start.txt | PAL, maxcore, xTB_method |
| ESD | cli.py:2271 → pipeline.py:788 | yes (classic/None) | method gate cli.py:2197 |
| Electrical Properties | esd_input_generator.py:260 | yes (ESD inputs) | — |
| TDDFT Settings | esd_input_generator.py + config.py:103 | yes (ESD inputs) | — |
| deltaSCF Settings | esd_input_generator.py:862,1297 | yes (ESD inputs) | — |
| CO2 coordination | cli.py:1061, 859, 1591 | yes — FULL OCCUPIER chain | CO2 block |
| Thermodynamics | cli.py:2318 → stability_constant.py:1166 | yes (initial+FREQ) | calc_initial |

Conclusion for STEP 2: hyperpol_xTB and tadf_xTB are the independent
blocks (own dropdown entries + own small templates); CO2 gets its own
dropdown entry on the FULL normal template; ESD stays attached; thermo-
dynamics stays an option of the normal chain.
