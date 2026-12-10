# Paper data layer

One generator, `build_paper_data.py`, produces every number and every main figure of the paper
from one eye reading. The old generators (`figures/make_fig_data.py`, `gen_si_data.py`) read June
data that no longer exist and are obsolete.

## Regenerate

```
R=~/agent_workspace/MANTA2/results
python data/build_paper_data.py \
    --rows       $R/rows_RV12_pcmbid6k_off.json \
    --realitygap $R/realitygap_RV12_pcmbid6k_off.txt \
    --builder    $R/archive_pcmbid6k_off \
    --pool       $R/pool_6000.txt \
    --eye-version EYE24
```

Default python (micromamba base: matplotlib 3.10, numpy, rdkit 2025.03) is sufficient; runtime about 20 s
plus about 2 min for the trajectory (14 full-pool rows files).

- `--builder` takes the archive directory of the SAME run as `--rows` (classified with the harness
  probe `builder_per_frame_classification.py`, cached privately) or an existing `bauer_frames_*.json`.
- `--landings FILE.json` replaces the built-in trajectory list: `[{"label": "L1", "rows": "rows_X.json", "series": "RVn reading"}]`.
- `--verdicts` lists the A/B verdict files summarised in `paper_numbers.json` (default: the four landing verdicts).

## Numbers in the text (`\PN`)

Every number of the manuscript is `\PN{key}` or `\PN[n]{key}` (n = 0..4 decimals, rounded half up);
the macro is defined in `pn_macros.tex` and reads `data/numbers.tex`, which `numbers_tex.py` writes from
`paper_numbers.json` + `curated_numbers.json` (every key with its definition and source as a comment).
`build_paper_data.py` writes `numbers.tex` at the end of every run; `make numbers`
(= `build_paper_data.py --numbers-only`) rewrites it from the existing JSON files without an eye reading.
`make loop-record` (= `build_paper_data.py --loop-record-only`) refreshes only the loop record -- verdict
census, landing verdicts (the eight landings by default), curated numbers -- in the existing `paper_numbers.json`
and `numbers.tex`, also without an eye reading; `make figures-loop` then redraws Fig. 4.

- key = JSON key, one dot-separated slug per nesting level (list items by `label`/`cls`/`operation`, else index);
  curated numbers under `curated.`; a few derived keys (`builder.probe_agreement_pct`, `ab.<run>.<rv>.delta_*`,
  `curated.and_gate.pass_pct_n<N>`, `config.n_<category>_switches`, ...) carry their formula in `numbers.tex`.
- The value is set through `\prelim`, i.e. orange while the data are preliminary; `\paperfinaltrue` in
  `manuscript.tex` removes the colour marks and the draft box.
- `make check-numbers` (part of `make all`): fails on an undefined key, a `numbers.tex` older than its inputs,
  and -- in final mode (`\paperfinaltrue` or `FINAL=1`) -- on any `\prelim{}` that still holds a digit.
- A number without a registry entry stays `\prelim{...}`; add it to `curated_numbers.json` only with a source.

## Outputs

| file | content |
|---|---|
| `data/paper_numbers.json` | every quoted number: `value`, `definition`, `source` (file name) |
| `data/numbers.tex` | one `\PN` key per scalar of `paper_numbers.json` + `curated_numbers.json` (generated) |
| `data/tables/headline_by_builder.csv` | frames, hard frames, clean/valid systems per builder path, bootstrap CIs |
| `data/tables/hard_classes_top12.csv` | per-frame rate of the 12 largest hard-finding classes: all, FF-free, legacy, clean-crystal floor |
| `data/tables/hard_classes_realitygap.csv` | the full realitygap table |
| `data/tables/isomers_theory_vs_realised.csv` | system counts, realised x theoretical isomers (capped at 12) |
| `data/tables/isomer_coverage_bins.csv`, `crystal_isomer_realised.csv` | isomer coverage and crystal isomer built, per builder |
| `data/tables/by_structural_class.csv`, `by_denticity.csv` | hard frames, clean and valid systems per SMILES-graph class |
| `data/tables/landing_verdicts.csv` | never-worse block of the landing verdicts |
| `data/tables/landing_trajectory_PRELIMINARY_mixed_eye.csv` | absolute counts per landing stage and eye reading |
| `figures/new/fig_a_hard_rate_by_builder` | central result: hard-finding rate per frame, clean systems, per-system ECDF |
| `figures/new/fig_b_hard_classes_vs_crystal` | hard-finding classes vs clean-crystal floor |
| `figures/new/fig_c_isomer_coverage` | Polya count vs realised, coverage, crystal isomer built |
| `figures/new/fig_d_structural_classes` | per class (CN, hapto, multinuclear) and per denticity |
| `figures/new/fig_e_landing_trajectory_PRELIMINARY_mixed_eye` | PRELIMINARY: series come from different eye readings |

## Definitions (short; full text in `paper_numbers.json`)

- wall times (`runtime.pool`, `runtime_pool_values.csv`, MANTA in `comparison_runtime_values.csv`): read from the loop run
  (`buildtime_<run>.json`); build-cache hits (repeat entries of an identical SMILES, served as a file copy in 2-4 s) are
  EXCLUDED. A hit is recovered per system as status ok without a `buildmem_<run>.json` entry and checked against
  `cached_total` of the run log (`loop_cache_hits`); if it cannot be recovered, no runtime table is written and the
  panels show "pending".

- hard frame: frame with at least one hard finding (`n_hard_frames` of the row); clean system: eye-read, no hard frame.
  Clean shares use all built systems as denominator (296 `formula_mismatch` rows are unread and count as not clean);
  the share over eye-read systems is also given.
- builder path: builder of the first frame of the system (either-or per system, 0 mixed systems).
- valid system: `topo_correct_frame` (at least one topology-correct realistic frame).
- isomers: `n_isomers_theory` (Polya count, capped), `n_isomers_built` (= realised AND in the expected set,
  valid frames only under the loop default `DELFIN_EYE_ISOMER_VALID_FRAME=1`), `isomer_coverage_pct`,
  `ccdc_isomer_realized` (crystal isomer built on a valid frame; None = not determinable).
- structural class from the SMILES graph only: multinuclear (>= 2 metal atoms) > hapto (metal bonded to two
  mutually bonded atoms) > CN = metal degree in the SMILES graph. Denticity = donor atoms of one ligand fragment.

## Eye version and freeze

Current numbers: eye EYE24, reading RV12 of `pcmbid6k_off` (champion with 39 switches, 27.09.2026),
pool_6000. These are working numbers. The final numbers come after the code freeze on 12.10.2026 from
ONE rerun of this script on the final reading of the full Batch.txt; figure e must be re-read with one eye
before it may leave PRELIMINARY.

## Licence

SMILES and refcodes are CCDC-derived. Nothing in this repository contains refcodes or coordinates:
only aggregates. Per-refcode intermediates are written to
`agent_workspace/MANTA2/results/paper_data_private/` (private). The script aborts if a pool refcode
appears in any JSON/CSV it writes.

## Final regeneration: one input file, one command (30.09./01.10.2026)

All inputs (MANTA reading of the full batch, competitor archives and readings, xTB spin readings and
CSVs, CREST/GOAT archives, determinism repeats) are named in **`data/final_inputs.yaml`**; it holds the
current best inputs (RV12 / RVB_* / RVB_*_xtb_s*), so the chain runs today. For the final data only the
paths in that file change (or a copy of it is passed):

```
make data                                     # data/final_inputs.yaml
make data FINAL=data/final_inputs_final.yaml  # another input file (FINAL=1 still means final mode)
make data SKIPFIG=1                           # without the main figures (PyMOL)
make                                          # check-numbers + PDF
```

`make data` = `data/make_paper_data.py`: build_paper_data.py --inputs, si_analyses.py --inputs,
figures/make_main_figures.py (warns if figures_config.yaml reads another rows file), check_numbers.py.
A `null` input = not measured yet: the analysis writes its skeleton table with status `pending` and a
placeholder panel; the build never fails on it.

## Per molecule (user decision 30.09.2026)

Every headline number exists per distinct input molecule (RDKit canonical SMILES, `data/per_molecule.py`)
under the key suffix `_per_molecule` (`pool.n_molecules`, `all.hard_frame_pct_per_molecule`,
`isomers.crystal_isomer_all_per_molecule.pct_of_determinable`, ...); the per-entry keys stay as the
secondary numbers. Repeat entries of one molecule are checked on every run (`per_molecule.check`,
`tables/per_molecule_repeat_check.csv`): identical coordinates in all repeat groups; eye fields differ
only where an entry is unread (formula_mismatch against its own crystal); crystal-anchored fields
(crystal isomer, M-L vs crystal) may differ between crystals of one molecule and enter as the mean over
the molecule's entries. Molecule -> refcodes map: private (`paper_data_private/molecules_<pool>.tsv`).
Tables: `*_per_molecule.csv`. The main figures still read the per-entry tables.

## Supplementary analyses (`data/si_analyses.py`, keys `si.*` in `si_analysis_numbers.json`)

| analysis | inputs (final_inputs.yaml) | tables | figure (figures/new/) |
|---|---|---|---|
| topk: crystal isomer among the first k frames | manta.rows (+ its eyepkg_/eyever_), bench.tools.*.rows, manta.clean_first | si_topk_crystal_isomer.csv | si_topk_crystal_isomer |
| cost: wall time per system / per clean frame | manta.run (build_/buildtime_/buildmem_), bench.tools.*.meta / mace.report, xtb.spin_csv | si_cost_per_tool.csv, si_cost_values.csv | si_cost_per_tool |
| chemspace: metal x ligand class | manta.decomposition, manta.rows, bench readings | si_chemspace_metal_ligand.csv, si_ligand_class_census.csv | si_chemspace_map |
| taxonomy: dominant hard class per class | manta.rows, pool, decomposition, bench readings | si_defect_taxonomy.csv | si_defect_taxonomy |
| xtb: per tool and spin slot | xtb.readings (start, s0..), xtb.spin_csv | si_xtb_spin_slots.csv, si_xtb_graph_changes.csv | si_xtb_spin_slots |
| determinism | manta.determinism_checks, bench.tools.*.repeat, mace.determinism, cross_machine | si_determinism.csv | si_determinism |
| stage1: competitors on the held-out set (21 119), freeze eye F | stage1.members, stage1.tools.*.{rows,archive,build,buildtime} | si_stage1_competitors.csv | -- (text only; a tool without a rows file is pending) |
| stage1_fair: the fair comparison of all tools on the held-out set (pre-registration + addenda 1-7), keys si.fair.* | stage1_fair.{members, class_b, rx_input, seen_pools, crystal_dirs, tools.*.{label,build}}; rows_RVF_<label>_nt6.json; {fair}/probe_, audit_f0_, distinkt_fair_<label>_ccdc_ (FREEZE2_AUSWERTUNG/fair_extern.sh) | si_fair_status.csv, si_fair_endpoints.csv, si_fair_paired.csv | -- (a tool without its re-read reading is pending; MANTA may run provisional on its main reading) |

Top-k uses Weddell's own isomer fingerprint (find_isomer_coverage with the switches of the reading's
eyever file) per frame of the eye package, cached privately (`paper_data_private/topk_cache/`); about
25 min for 5500 pool systems at 24 workers, the full batch scales linearly (cache makes reruns free).
For the full batch the ligand decomposition must exist: `bench_competitors/delfin_decomp.py POOL OUT.jsonl`.
