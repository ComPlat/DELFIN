# WORKFLOW CONNECTIVITY — what a CONTROL file switches on, and how it is wired

<!-- GENERATED FILE - do not edit by hand.
     Source: delfin/workflow_connectivity.py (CONTROL_MODULES) plus
     delfin/define.py (TEMPLATE) and delfin/config.py (the alias table).
     Regenerate: python -m delfin.workflow_connectivity
     Pinned by: tests/test_the_control_connectivity_map_is_current.py -->

A CONTROL file is the only place a DELFIN run is configured. This map
answers, for every module one can switch on: which key switches it, the
code path from that key to the module, what the module is handed from the
step before it, and where its result goes. It is generated from the code
so it cannot drift: a renamed entry point or an unlisted template key
fails the test named above.

`delfin/define.TEMPLATE` writes **141 keys**. All of them are
central: the last table lists every one with the modules that read it.

## 1. Modules a CONTROL file switches on

| Module | Switch key | Values | Entry point the pipeline calls |
|---|---|---|---|
| SMILES / structure construction | `smiles_converter` | `QUICK`, `NORMAL`, `MANTA`, `ARCHITECTOR`, `MOLSIMPLIFY`, `MACE`, `RXEMBED`, `MOLASSEMBLER`, `METALLOGEN`, `MECOBI` | `delfin.workflows.pipeline:normalize_input_file` |
| global geometry optimisation (xTB/CREST) | `global_optimizer` | `GOAT`, `CREST` | `delfin.workflows.pipeline:run_classic_phase` |
| IMAG (imaginary-mode elimination) | `IMAG` | `yes` | `delfin.imag:run_IMAG` |
| classic redox phase | `method` | `classic` | `delfin.workflows.pipeline:run_classic_phase` |
| manually-written spin states | `method` | `manually` | `delfin.workflows.pipeline:run_manual_phase` |
| OCCUPIER (preferred spin state) | `method` | `OCCUPIER` | `delfin.workflows.pipeline:run_occuper_phase` |
| ESD (excited-state dynamics) | `ESD_modul` | `yes` | `delfin.esd_module:execute_esd_jobs` |
| hyperpolarisability (sTD-DFT-xTB) | `hyperpol_xTB` | `yes` | `delfin.workflows.pipeline:run_hyperpol_xtb_phase` |
| TADF xTB screening | `tadf_xTB` | `yes` | `delfin.workflows.pipeline:run_tadf_xtb_phase` |
| CO2 coordination | `co2_coordination` | `on`, `yes`, `true`, `1` | `delfin.cli:_run_co2_subcommand` |
| thermodynamics / stability constants | `stability_constant` | `yes` | `delfin.stability_constant:run_stability_constant_phase` |

## 2. What crosses each step boundary

| Module | Handed by the step before | Its result goes to |
|---|---|---|
| SMILES / structure construction | the SMILES line in input.txt (or CONTROL's SMILES key) | start.txt -- DELFIN coordinate format, the geometry every later step reads |
| global geometry optimisation (xTB/CREST) | start.txt | the optimised geometry written back to start.txt; XTB_OPT and XTB_preOPT select the pre-optimisation instead |
| IMAG (imaginary-mode elimination) | the step's .out/.inp and its .hess, in the step's own folder | a relaxed geometry copied back to the calling step (and, for OCCUPIER, to input_<step>_OCCUPIER.xyz) |
| classic redox phase | start.txt / initial.xyz, charge and multiplicity from CONTROL | initial/ox_step_N/red_step_N folders, each with its .inp/.out; the Gibbs energies the report is built from |
| manually-written spin states | multiplicity_N / BrokenSym_N per step from CONTROL | the same step folders as classic, using the stated spin states |
| OCCUPIER (preferred spin state) | start.txt, charge, and the OCCUPIER_sequence_profiles block | one *_OCCUPIER folder per step and OCCUPIER.txt, which names the preferred configuration every later step and the report use |
| ESD (excited-state dynamics) | start.txt / initial.xyz (the geometry the previous step left in the workspace), charge, solvent, metals and both basis sets | ESD/ with one input and output per state (S0, S1, T1, ...), plus ISC/IC/fluorescence/phosphorescence outputs the reports read |
| hyperpolarisability (sTD-DFT-xTB) | hyperpol_xTB_xyz (default start.txt), charge and multiplicity, in the CONTROL file's directory | hyperpol_xtb/ with the response run and hyperpol_xtb_summary.json |
| TADF xTB screening | tadf_xTB_xyz (default start.txt), charge and multiplicity | tadf_xtb/ with the singlet/triplet screening the TADF report reads |
| CO2 coordination | the finished run's preferred structures and co2_species_delta | CO2_coordination/ (its own workspace, entered with os.chdir), written back into the report |
| thermodynamics / stability constants | the initial step's Gibbs energy and FREQ output; embedded into the OCCUPIER scheduler when that method runs | stability_constant/ jobs and the logK the report reads |

## 3. Notes on individual modules

- **SMILES / structure construction** — MANTA is the current name for the GUPPY sampler; a legacy smiles_converter=GUPPY or a bare GUPPY=yes is read as MANTA (_apply_guppy_legacy, _resolve_smiles_converter).
- **global geometry optimisation (xTB/CREST)** — an empty global_optimizer means no global optimisation, which is what the two keys it replaced (XTB_GOAT=no, CREST=no) said. global_opt_method=mlip:<plugin> runs GOAT on an orca-mlips MLIP; the untouched list of choices is the xTB GOAT.
- **IMAG (imaginary-mode elimination)** — a key read but with no step to act on is reported, not silently ignored (delfin/imag.py:_refuse_rates_on_a_saddle family).
- **ESD (excited-state dynamics)** — reached in parallel inside the classic scheduler when method is classic (add_esd_jobs_to_scheduler), and as its own phase otherwise (run_esd_phase).  It reads the workspace, not the process directory -- see tests/test_a_control_run_writes_into_its_workspace.py.
- **thermodynamics / stability constants** — the template spells the switch thermodynamics=, which the alias table maps onto stability_constant; thermodynamics_mode and thermodynamics_reaction are aliases too.

## 4. Which modules the agent's tools reach

The map above says what a CONTROL *run* reaches. An agent reaches a
module by a different route, and the two are not the same count:
`delfin/tool_reach.py` lists, per module, the registered building blocks
(`delfin.tools._registry`) and the agent tools (`delfin/api.py`, the
tool catalogue). Both are checked against the code by
`tests/test_the_tool_reach_names_real_routes.py`, so a renamed tool shows
up as a missing route rather than an inflated figure.

| Module | Building blocks | Agent tools | Reachable by a tool |
|---|---|---|---|
| ESD (excited-state dynamics) | `esd`, `esd_opi`, `orca_tddft` | `pipeline_run` | yes |
| IMAG (imaginary-mode elimination) | `imag_fix`, `imag_opi` | — | yes |
| OCCUPIER (preferred spin state) | `occupier`, `occupier_opi` | — | yes |
| SMILES / structure construction | `smiles_to_xyz`, `obabel_from_smiles` | `geometry_build_smiles` | yes |
| global geometry optimisation (xTB/CREST) | `crest_conformers`, `xtb_goat`, `orca_goat_opi` | — | yes |
| hyperpolarisability (sTD-DFT-xTB) | — | `hyperpol` | yes |
| TADF xTB screening | — | `tadf_xtb` | yes |
| CO2 coordination | `co2_coordinator_opi` | `co2` | yes |
| thermodynamics / stability constants | — | — | **no — CONTROL run only** |
| classic redox phase | `orca_opt_freq`, `orca_sp`, `orca_freq` | `pipeline_run`, `run_orca_input`, `submit_calculation` | yes |

Reachable by a CONTROL run but by **no tool at all**: `thermodynamics / stability constants`.

## 5. Every template key, and who reads it

`by alias` means the key reaches its reader under another name
(`delfin/config.py:_CONTROL_KEY_ALIASES`); a scan for the literal name
would miss it, which is how two of these were once reported as unused.

| Key | Read as | Modules that read it |
|---|---|---|
| `input_file` | own name | `delfin/agent/api_client.py`, `delfin/agent/calc_policy_parity.py`, `delfin/agent/workflow_builder.py`, `delfin/analysis_tools/conformer_fragment_recognition.py` (+37 more) |
| `NAME` | own name | `delfin/agent/hooks.py`, `delfin/agent/workflow_builder.py`, `delfin/chemdarwin/cli.py`, `delfin/cli.py` (+8 more) |
| `SMILES` | own name | `delfin/agent/api_client.py`, `delfin/agent/calc_policy_parity.py`, `delfin/agent/source_apis.py`, `delfin/agent/workflow_builder.py` (+23 more) |
| `charge` | own name | `delfin/agent/briefing.py`, `delfin/agent/calc_policy.py`, `delfin/agent/chat_plots.py`, `delfin/agent/cli_new_workflow.py` (+121 more) |
| `implicit_solvation_model` | own name | `delfin/agent/workflow_builder.py`, `delfin/cli.py`, `delfin/cli_fukui.py`, `delfin/co2/CO2_Coordinator6.py` (+18 more) |
| `solvent` | own name | `delfin/agent/api_client.py`, `delfin/agent/briefing.py`, `delfin/agent/engine.py`, `delfin/agent/pack/benchmark/setup/a_small_calc_archive.py` (+71 more) |
| `PRESET` | own name | `delfin/common/control_validator.py`, `delfin/dashboard/submit_plan.py`, `delfin/workflows/pipeline.py` |
| `smiles_converter` | own name | `delfin/agent/workflow_builder.py`, `delfin/cli_fukui.py`, `delfin/common/control_validator.py`, `delfin/config.py` (+11 more) |
| `SELECTION` | own name | `delfin/common/control_validator.py`, `delfin/config.py`, `delfin/dashboard/submit_plan.py`, `delfin/workflows/constructor_funnel.py` (+2 more) |
| `SELECTION_SCOPE` | own name | `delfin/common/control_validator.py`, `delfin/config.py`, `delfin/workflows/selection.py` |
| `SELECTION_TOP_K` | own name | `delfin/common/control_validator.py`, `delfin/dashboard/submit_plan.py`, `delfin/workflows/selection.py` |
| `SELECTION_CONFORMERS_PER_ISOMER` | own name | `delfin/common/control_validator.py`, `delfin/workflows/selection.py` |
| `GUPPY_METHOD` | own name | `delfin/common/control_validator.py`, `delfin/config.py` |
| `GUPPY_OPT` | own name | `delfin/common/control_validator.py`, `delfin/config.py` |
| `GUPPY_KEEP` | own name | `delfin/common/control_validator.py` |
| `global_optimizer` | own name | `delfin/agent/workflow_builder.py`, `delfin/common/control_validator.py`, `delfin/config.py`, `delfin/dashboard/submit_form.py` (+8 more) |
| `global_opt_method` | own name | `delfin/common/control_validator.py`, `delfin/config.py`, `delfin/dashboard/goat_method.py`, `delfin/dashboard/submit_form.py` (+6 more) |
| `method` | own name | `delfin/agent/api_client.py`, `delfin/agent/bench_ab.py`, `delfin/agent/briefing.py`, `delfin/agent/calc_budget.py` (+121 more) |
| `oxidation_steps` | own name | `delfin/agent/workflow_builder.py`, `delfin/cli.py`, `delfin/cli_imag.py`, `delfin/cli_report.py` (+10 more) |
| `reduction_steps` | own name | `delfin/agent/workflow_builder.py`, `delfin/cli.py`, `delfin/cli_imag.py`, `delfin/cli_report.py` (+10 more) |
| `calc_potential_method` | own name | `delfin/agent/workflow_builder.py`, `delfin/cli_calculations.py`, `delfin/common/control_validator.py`, `delfin/recalc_control.py` (+1 more) |
| `E_ref` | own name | `delfin/analysis/results_overview.py`, `delfin/common/control_validator.py`, `delfin/config.py`, `delfin/recalc_control.py` (+3 more) |
| `multiplicity_0` | own name | `delfin/agent/calc_policy.py`, `delfin/cli.py`, `delfin/cli_fukui.py`, `delfin/cli_report.py` (+12 more) |
| `BrokenSym_0` | own name | `delfin/cli_imag.py`, `delfin/co2/chain_setup.py`, `delfin/common/control_validator.py`, `delfin/common/spin_parity.py` (+2 more) |
| `multiplicity_ox1` | own name | `delfin/cli.py`, `delfin/co2/chain_setup.py`, `delfin/common/control_validator.py`, `delfin/common/spin_parity.py` (+1 more) |
| `BrokenSym_ox1` | own name | `delfin/co2/chain_setup.py`, `delfin/common/control_validator.py`, `delfin/common/spin_parity.py`, `delfin/workflow_connectivity.py` |
| `multiplicity_ox2` | own name | `delfin/cli.py`, `delfin/co2/chain_setup.py`, `delfin/common/control_validator.py`, `delfin/common/spin_parity.py` |
| `BrokenSym_ox2` | own name | `delfin/co2/chain_setup.py`, `delfin/common/control_validator.py`, `delfin/common/spin_parity.py` |
| `multiplicity_ox3` | own name | `delfin/cli.py`, `delfin/co2/chain_setup.py`, `delfin/common/control_validator.py`, `delfin/common/spin_parity.py` |
| `BrokenSym_ox3` | own name | `delfin/co2/chain_setup.py`, `delfin/common/control_validator.py`, `delfin/common/spin_parity.py` |
| `multiplicity_red1` | own name | `delfin/cli.py`, `delfin/co2/chain_setup.py`, `delfin/common/control_validator.py`, `delfin/common/spin_parity.py` |
| `BrokenSym_red1` | own name | `delfin/co2/chain_setup.py`, `delfin/common/control_validator.py`, `delfin/common/spin_parity.py` |
| `multiplicity_red2` | own name | `delfin/cli.py`, `delfin/co2/chain_setup.py`, `delfin/common/control_validator.py`, `delfin/common/spin_parity.py` |
| `BrokenSym_red2` | own name | `delfin/co2/chain_setup.py`, `delfin/common/control_validator.py`, `delfin/common/spin_parity.py` |
| `multiplicity_red3` | own name | `delfin/cli.py`, `delfin/co2/chain_setup.py`, `delfin/common/control_validator.py`, `delfin/common/spin_parity.py` |
| `BrokenSym_red3` | own name | `delfin/co2/chain_setup.py`, `delfin/common/control_validator.py`, `delfin/common/spin_parity.py` |
| `OCCUPIER_method` | own name | `delfin/agent/workflow_builder.py`, `delfin/common/control_allowed_values.py`, `delfin/common/control_validator.py`, `delfin/copy_helpers.py` (+7 more) |
| `OWN_TREE_PURE_WINDOW` | own name | `delfin/agent/scrub.py`, `delfin/common/control_allowed_values.py`, `delfin/common/control_validator.py`, `delfin/occupier_auto.py` (+1 more) |
| `OWN_progressive_from` | own name | `delfin/common/control_allowed_values.py`, `delfin/common/control_validator.py`, `delfin/occupier_auto.py`, `delfin/workflow_connectivity.py` |
| `fob_equal_weights` | own name | `delfin/common/control_validator.py`, `delfin/occupier_flat_extraction.py`, `delfin/workflow_connectivity.py` |
| `OCCUPIER_compare` | own name | `delfin/agent/workflow_builder.py`, `delfin/common/control_allowed_values.py`, `delfin/common/control_validator.py`, `delfin/config_manager.py` (+2 more) |
| `occupier_selection` | own name | `delfin/common/control_validator.py`, `delfin/reporting/occupier_reports.py`, `delfin/reporting/occupier_selection.py`, `delfin/workflow_connectivity.py` |
| `occupier_precision` | own name | `delfin/common/control_validator.py`, `delfin/reporting/occupier_reports.py`, `delfin/reporting/occupier_selection.py`, `delfin/workflow_connectivity.py` |
| `occupier_epsilon` | own name | `delfin/common/control_validator.py`, `delfin/reporting/occupier_reports.py`, `delfin/reporting/occupier_selection.py`, `delfin/workflow_connectivity.py` |
| `clean_override_window_h` | own name | `delfin/common/control_validator.py`, `delfin/reporting/occupier_reports.py`, `delfin/reporting/occupier_selection.py` |
| `clean_quality_improvement` | own name | `delfin/common/control_validator.py`, `delfin/reporting/occupier_reports.py`, `delfin/reporting/occupier_selection.py` |
| `clean_quality_good` | own name | `delfin/common/control_validator.py`, `delfin/reporting/occupier_reports.py`, `delfin/reporting/occupier_selection.py` |
| `maxiter_occupier` | own name | `delfin/cli.py`, `delfin/common/control_validator.py`, `delfin/occupier.py`, `delfin/tools/occupier_opi.py` |
| `geom_opt_OCCUPIER` | own name | `delfin/common/control_allowed_values.py`, `delfin/common/control_orca_names.py`, `delfin/common/control_validator.py`, `delfin/occupier.py` (+4 more) |
| `pass_wavefunction` | own name | `delfin/common/control_validator.py`, `delfin/occupier.py`, `delfin/occupier_flat_extraction.py`, `delfin/tools/adapters/occupier_opi.py` (+1 more) |
| `approximate_spin_projection_APMethod` | own name | `delfin/common/control_allowed_values.py`, `delfin/common/control_validator.py`, `delfin/dashboard/tab_help.py`, `delfin/occupier.py` (+2 more) |
| `even_seq` | own name | `delfin/common/control_validator.py`, `delfin/config.py`, `delfin/copy_helpers.py`, `delfin/occupier.py` (+4 more) |
| `odd_seq` | own name | `delfin/common/control_validator.py`, `delfin/config.py`, `delfin/copy_helpers.py`, `delfin/occupier.py` (+4 more) |
| `keyword:basename` | own name | **none by name** — see the note below |
| `additions:basename` | own name | **none by name** — see the note below |
| `calc_prop_of_interest` | own name | `delfin/common/control_advisory_keys.py`, `delfin/common/spin_parity.py`, `delfin/dashboard/submit_form.py`, `delfin/doc_server/calc_indexer.py` (+5 more) |
| `properties_of_interest` | own name | `delfin/common/control_allowed_values.py`, `delfin/common/control_validator.py`, `delfin/common/spin_parity.py`, `delfin/doc_server/calc_indexer.py` (+6 more) |
| `reorganisation_energy` | own name | `delfin/common/control_allowed_values.py`, `delfin/common/control_validator.py`, `delfin/common/spin_parity.py`, `delfin/dashboard/tab_help.py` (+6 more) |
| `ESD_modul` | own name | `delfin/agent/workflow_builder.py`, `delfin/cli.py`, `delfin/common/control_advisory_keys.py`, `delfin/common/control_validator.py` (+10 more) |
| `ESD_modus` | own name | `delfin/agent/workflow_builder.py`, `delfin/common/control_advisory_keys.py`, `delfin/common/control_validator.py`, `delfin/config.py` (+8 more) |
| `ESD_T1_opt` | own name | `delfin/common/control_validator.py`, `delfin/config.py`, `delfin/esd_input_generator.py`, `delfin/tools/workflows.py` (+1 more) |
| `ESD_frequency` | own name | `delfin/common/control_advisory_keys.py`, `delfin/esd_input_generator.py`, `delfin/esd_module.py`, `delfin/tools/esd_opi.py` (+1 more) |
| `states` | own name | `delfin/agent/api_client.py`, `delfin/agent/calc_input_reach.py`, `delfin/agent/chat_plots.py`, `delfin/agent/generate_fact_tasks.py` (+22 more) |
| `ISCs` | own name | `delfin/agent/workflow_builder.py`, `delfin/common/control_allowed_values.py`, `delfin/common/control_validator.py`, `delfin/config.py` (+4 more) |
| `ICs` | own name | `delfin/agent/workflow_builder.py`, `delfin/common/control_allowed_values.py`, `delfin/common/control_validator.py`, `delfin/config.py` (+4 more) |
| `emission_rates` | own name | `delfin/agent/workflow_builder.py`, `delfin/common/control_validator.py`, `delfin/config.py`, `delfin/dashboard/tab_help.py` (+5 more) |
| `phosp_IROOT` | own name | `delfin/common/control_advisory_keys.py`, `delfin/esd_input_generator.py`, `delfin/recalc_control.py`, `delfin/tools/esd_opi.py` |
| `phosp_keywords` | own name | `delfin/common/control_advisory_keys.py`, `delfin/common/control_orca_names.py`, `delfin/esd_input_generator.py`, `delfin/recalc_control.py` (+1 more) |
| `fluor_keywords` | own name | `delfin/common/control_advisory_keys.py`, `delfin/common/control_orca_names.py`, `delfin/esd_input_generator.py`, `delfin/recalc_control.py` (+1 more) |
| `TROOTSSL` | own name | `delfin/common/control_advisory_keys.py`, `delfin/esd_input_generator.py`, `delfin/esd_module.py`, `delfin/esd_results.py` (+2 more) |
| `addition_S0` | own name | `delfin/common/control_advisory_keys.py`, `delfin/common/control_orca_names.py`, `delfin/esd_input_generator.py`, `delfin/recalc_control.py` (+1 more) |
| `DOHT` | own name | `delfin/common/control_advisory_keys.py`, `delfin/esd_input_generator.py`, `delfin/recalc_control.py`, `delfin/tools/esd_opi.py` |
| `ESD_LINES` | own name | `delfin/common/control_advisory_keys.py`, `delfin/esd_input_generator.py`, `delfin/tools/esd_opi.py` |
| `ESD_LINEW` | own name | `delfin/common/control_advisory_keys.py`, `delfin/esd_input_generator.py`, `delfin/tools/esd_opi.py` |
| `ESD_INLINEW` | own name | `delfin/common/control_advisory_keys.py`, `delfin/esd_input_generator.py`, `delfin/tools/esd_opi.py` |
| `ESD_NPOINTS` | own name | `delfin/common/control_advisory_keys.py`, `delfin/esd_input_generator.py` |
| `ESD_MAXTIME` | own name | `delfin/common/control_advisory_keys.py`, `delfin/esd_input_generator.py` |
| `hybrid1_geom_MaxIter` | own name | `delfin/common/control_advisory_keys.py`, `delfin/esd_input_generator.py`, `delfin/tools/esd_opi.py` |
| `elprop_Dipole` | own name | `delfin/common/control_advisory_keys.py`, `delfin/esd_input_generator.py` |
| `elprop_Quadrupole` | own name | `delfin/common/control_advisory_keys.py`, `delfin/esd_input_generator.py` |
| `elprop_Hyperpol` | own name | `delfin/common/control_advisory_keys.py`, `delfin/esd_input_generator.py` |
| `elprop_Polar` | own name | `delfin/common/control_advisory_keys.py`, `delfin/esd_input_generator.py` |
| `elprop_PolarVelocity` | own name | `delfin/common/control_advisory_keys.py`, `delfin/esd_input_generator.py` |
| `elprop_PolarDipQuad` | own name | `delfin/common/control_advisory_keys.py`, `delfin/esd_input_generator.py` |
| `elprop_PolarQuadQuad` | own name | `delfin/common/control_advisory_keys.py`, `delfin/esd_input_generator.py` |
| `deltaSCF_DOMOM` | own name | `delfin/common/control_advisory_keys.py`, `delfin/esd_input_generator.py`, `delfin/tools/esd_opi.py` |
| `deltaSCF_PMOM` | own name | `delfin/common/control_advisory_keys.py`, `delfin/esd_input_generator.py`, `delfin/tools/esd_opi.py` |
| `deltaSCF_keepinitialref` | own name | `delfin/common/control_advisory_keys.py`, `delfin/esd_input_generator.py`, `delfin/tools/esd_opi.py` |
| `deltaSCF_SOSCFHESSUP` | own name | `delfin/common/control_allowed_values.py`, `delfin/common/control_validator.py`, `delfin/esd_input_generator.py`, `delfin/tools/esd_opi.py` |
| `deltaSCF_keywords` | own name | `delfin/common/control_advisory_keys.py`, `delfin/common/control_orca_names.py`, `delfin/esd_input_generator.py`, `delfin/tools/esd_opi.py` |
| `deltaSCF_maxiter` | own name | `delfin/common/control_advisory_keys.py`, `delfin/esd_input_generator.py`, `delfin/tools/esd_opi.py` |
| `deltaSCF_SOSCFConvFactor` | own name | `delfin/common/control_advisory_keys.py`, `delfin/esd_input_generator.py`, `delfin/tools/esd_opi.py` |
| `deltaSCF_SOSCFMaxStep` | own name | `delfin/common/control_advisory_keys.py`, `delfin/esd_input_generator.py`, `delfin/tools/esd_opi.py` |
| `TDDFT_nroots` | own name | `delfin/agent/workflow_builder.py`, `delfin/common/control_allowed_values.py`, `delfin/common/control_validator.py`, `delfin/common/orca_input.py` (+5 more) |
| `TDDFT_maxdim` | own name | `delfin/common/control_allowed_values.py`, `delfin/common/control_validator.py`, `delfin/common/orca_input.py`, `delfin/common/tddft_settings.py` (+1 more) |
| `TDDFT_maxiter` | own name | `delfin/common/control_allowed_values.py`, `delfin/common/control_validator.py`, `delfin/common/orca_input.py`, `delfin/common/tddft_settings.py` (+2 more) |
| `TDDFT_TDA` | own name | `delfin/agent/workflow_builder.py`, `delfin/common/control_allowed_values.py`, `delfin/common/control_validator.py`, `delfin/common/orca_input.py` (+5 more) |
| `TDDFT_followiroot` | own name | `delfin/common/control_allowed_values.py`, `delfin/common/control_validator.py`, `delfin/common/orca_input.py`, `delfin/common/tddft_settings.py` (+2 more) |
| `TDDFT_SOC` | own name | `delfin/common/control_allowed_values.py`, `delfin/common/control_validator.py`, `delfin/common/orca_input.py`, `delfin/common/tddft_settings.py` (+3 more) |
| `TDDFT_additions` | own name | `delfin/common/control_allowed_values.py`, `delfin/common/control_orca_names.py`, `delfin/common/control_validator.py`, `delfin/common/tddft_settings.py` (+2 more) |
| `functional` | own name | `delfin/agent/api_client.py`, `delfin/agent/briefing.py`, `delfin/agent/engine.py`, `delfin/agent/generate_fact_tasks.py` (+57 more) |
| `disp_corr` | own name | `delfin/agent/workflow_builder.py`, `delfin/cli_fukui.py`, `delfin/co2/CO2_Coordinator6.py`, `delfin/co2/chain_setup.py` (+16 more) |
| `ri_jkx` | own name | `delfin/agent/workflow_builder.py`, `delfin/cli_fukui.py`, `delfin/co2/CO2_Coordinator6.py`, `delfin/co2/chain_setup.py` (+12 more) |
| `relativity` | own name | `delfin/agent/workflow_grader.py`, `delfin/cli.py`, `delfin/cli_fukui.py`, `delfin/co2/CO2_Coordinator6.py` (+14 more) |
| `aux_jk` | own name | `delfin/agent/workflow_builder.py`, `delfin/co2/CO2_Coordinator6.py`, `delfin/co2/chain_setup.py`, `delfin/common/control_allowed_values.py` (+4 more) |
| `aux_jk_rel` | own name | `delfin/common/control_allowed_values.py`, `delfin/common/control_validator.py`, `delfin/config.py`, `delfin/reporting/occupier_reports.py` (+1 more) |
| `main_basisset` | own name | `delfin/agent/api_client.py`, `delfin/agent/workflow_builder.py`, `delfin/cli_fukui.py`, `delfin/cli_report.py` (+23 more) |
| `main_basisset_rel` | own name | `delfin/common/control_allowed_values.py`, `delfin/common/control_validator.py`, `delfin/config.py`, `delfin/dashboard/lookup/providers.py` (+2 more) |
| `metal_basisset` | own name | `delfin/agent/workflow_builder.py`, `delfin/cli_report.py`, `delfin/co2/CO2_Coordinator6.py`, `delfin/co2/chain_setup.py` (+21 more) |
| `metal_basisset_rel` | own name | `delfin/common/control_allowed_values.py`, `delfin/common/control_validator.py`, `delfin/config.py`, `delfin/doc_server/calc_indexer.py` (+2 more) |
| `first_coordination_sphere_metal_basisset` | own name | `delfin/agent/workflow_builder.py`, `delfin/co2/CO2_Coordinator6.py`, `delfin/co2/chain_setup.py`, `delfin/common/control_advisory_keys.py` (+5 more) |
| `first_coordination_sphere_scale` | own name | `delfin/co2/CO2_Coordinator6.py`, `delfin/co2/chain_setup.py`, `delfin/common/control_advisory_keys.py`, `delfin/esd_input_generator.py` (+4 more) |
| `geom_opt` | own name | `delfin/agent/workflow_builder.py`, `delfin/cli_fukui.py`, `delfin/common/control_allowed_values.py`, `delfin/common/control_orca_names.py` (+10 more) |
| `freq_type` | own name | `delfin/agent/workflow_builder.py`, `delfin/common/control_allowed_values.py`, `delfin/common/control_validator.py`, `delfin/esd_input_generator.py` (+4 more) |
| `initial_guess` | own name | `delfin/agent/workflow_builder.py`, `delfin/cli_fukui.py`, `delfin/common/control_allowed_values.py`, `delfin/common/control_validator.py` (+6 more) |
| `temperature` | own name | `delfin/agent/api_client.py`, `delfin/agent/bench_ab.py`, `delfin/agent/cli.py`, `delfin/agent/run_manifest.py` (+23 more) |
| `maxiter` | own name | `delfin/agent/generate_fact_tasks.py`, `delfin/agent/job_fix.py`, `delfin/casscf_active_space.py`, `delfin/cli.py` (+18 more) |
| `qmmm_option` | own name | `delfin/common/control_advisory_keys.py`, `delfin/common/control_orca_names.py`, `delfin/occupier.py`, `delfin/tools/occupier_opi.py` (+1 more) |
| `print_MOs` | own name | `delfin/common/control_advisory_keys.py`, `delfin/common/orca_blocks.py`, `delfin/recalc_control.py` |
| `print_Loewdin_population_analysis` | own name | `delfin/common/control_advisory_keys.py`, `delfin/common/orca_blocks.py`, `delfin/recalc_control.py` |
| `PAL` | own name | `delfin/agent/api_client.py`, `delfin/agent/bench_holdout_glue.py`, `delfin/agent/calc_policy.py`, `delfin/agent/cluster_efficiency.py` (+41 more) |
| `maxcore` | own name | `delfin/agent/api_client.py`, `delfin/agent/calc_budget.py`, `delfin/agent/calc_input_reach.py`, `delfin/agent/calc_policy.py` (+67 more) |
| `parallel_workflows` | own name | `delfin/cli.py`, `delfin/common/control_advisory_keys.py`, `delfin/guppy_sampling.py`, `delfin/hyperpol.py` (+8 more) |
| `pal_jobs` | own name | `delfin/cli.py`, `delfin/common/control_advisory_keys.py`, `delfin/guppy_sampling.py`, `delfin/hyperpol.py` (+8 more) |
| `orca_parallel_strategy` | own name | `delfin/common/control_allowed_values.py`, `delfin/common/control_validator.py`, `delfin/occupier.py`, `delfin/recalc_control.py` |
| `enable_job_timeouts` | own name | `delfin/common/control_advisory_keys.py`, `delfin/recalc_control.py`, `delfin/workflows/scheduling/pool.py` |
| `job_timeout_hours` | own name | `delfin/common/control_advisory_keys.py`, `delfin/recalc_control.py`, `delfin/workflows/scheduling/pool.py` |
| `opt_timeout_hours` | own name | `delfin/common/control_advisory_keys.py`, `delfin/recalc_control.py`, `delfin/workflows/scheduling/pool.py` |
| `frequency_timeout_hours` | own name | `delfin/common/control_advisory_keys.py`, `delfin/recalc_control.py`, `delfin/workflows/scheduling/pool.py` |
| `sp_timeout_hours` | own name | `delfin/common/control_advisory_keys.py`, `delfin/recalc_control.py`, `delfin/workflows/scheduling/pool.py` |
| `enable_auto_recovery` | own name | `delfin/common/control_advisory_keys.py`, `delfin/occupier_flat_extraction.py`, `delfin/orca.py`, `delfin/recalc_control.py` (+1 more) |
| `max_recovery_attempts` | own name | `delfin/common/control_advisory_keys.py`, `delfin/orca.py`, `delfin/recalc_control.py` |
| `enable_adaptive_parallelism` | own name | `delfin/common/control_advisory_keys.py`, `delfin/recalc_control.py`, `delfin/workflows/scheduling/pool.py` |
| `enable_performance_metrics` | own name | `delfin/common/control_advisory_keys.py`, `delfin/recalc_control.py`, `delfin/workflows/scheduling/pool.py` |
| `thermodynamics` | read as `stability_constant` (alias) | `delfin/cli.py`, `delfin/common/control_allowed_values.py`, `delfin/common/control_validator.py`, `delfin/config.py` (+6 more) |
| `thermodynamics_mode` | read as `stability_constant_mode` (alias) | `delfin/common/control_allowed_values.py`, `delfin/common/control_validator.py`, `delfin/config.py`, `delfin/dashboard/submit_form.py` (+3 more) |
| `thermodynamics_reaction` | read as `stability_reaction` (alias) | `delfin/common/control_allowed_values.py`, `delfin/common/control_validator.py`, `delfin/config.py`, `delfin/dashboard/submit_form.py` (+2 more) |
| `n_explicit_solvent` | own name | `delfin/common/control_allowed_values.py`, `delfin/common/control_validator.py`, `delfin/recalc_control.py`, `delfin/stability_constant.py` (+1 more) |
| `logK_exp` | own name | `delfin/common/control_allowed_values.py`, `delfin/common/control_validator.py`, `delfin/recalc_control.py`, `delfin/stability_constant.py` (+1 more) |
| `thdy_smiles_converter` | own name | `delfin/common/control_allowed_values.py`, `delfin/common/control_validator.py`, `delfin/config.py`, `delfin/stability_constant.py` (+1 more) |
| `thdy_preopt` | own name | `delfin/common/control_allowed_values.py`, `delfin/common/control_validator.py`, `delfin/config.py`, `delfin/stability_constant.py` (+1 more) |

## 6. Keys read without a literal occurrence

These are read through a mechanism other than a literal key lookup:

- `keyword:basename` — parsed by shape, not by name: `delfin/common/orca_overrides.py:_OVERRIDE_KEY_RE` matches `keyword:<target>` for any job name, so the key is the prefix `keyword:` plus a target, and no literal `keyword:basename` appears in the code.
- `additions:basename` — parsed by shape, not by name: `delfin/common/orca_overrides.py:_OVERRIDE_KEY_RE` matches `additions:<target>` for any job name, so the key is the prefix `additions:` plus a target, and no literal `additions:basename` appears in the code.

