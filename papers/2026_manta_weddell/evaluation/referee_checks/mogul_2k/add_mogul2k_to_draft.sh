#!/usr/bin/env bash
# add_mogul2k.sh SUMMARY_JSON -- write curated_numbers.json entry "mogul_2k" (referee C, analysis 3) from
# REFEREE_C_2026_11_29/a3_mogul/mogul2k_summary.json; flat keys <tool>_<measure> like "mogul_sample".
set -euo pipefail
S=${1:?summary json}; C=${2:?curated_numbers.json of the draft}
jq --slurpfile s "$S" '
  ($s[0]) as $m
  | .mogul_2k = {
      value: ({n_sample: $m.n_sample, n_complete: $m.n_complete, n_frames: $m.pooled.n_frames,
               pooled_auc: $m.pooled.auc, pooled_auc_lo: $m.pooled.auc_ci[0], pooled_auc_hi: $m.pooled.auc_ci[1],
               threshold: $m.threshold, n_tools: ($m.tools|length)}
              + ([$m.tools|to_entries[] | .key as $t | .value
                  | {($t+"_mean"): .mean, ($t+"_lo"): .mean_ci[0], ($t+"_hi"): .mean_ci[1],
                     ($t+"_below_pct"): .below_pct, ($t+"_bond_pct"): .bond_pct, ($t+"_angle_pct"): .angle_pct,
                     ($t+"_torsion_pct"): .torsion_pct, ($t+"_clean_pct"): .clean_pct, ($t+"_auc"): .auc,
                     ($t+"_auc_lo"): .auc_ci[0], ($t+"_auc_hi"): .auc_ci[1]}
                    + (if .paired_manta_minus_tool then {($t+"_diff"): .paired_manta_minus_tool.diff,
                        ($t+"_diff_lo"): .paired_manta_minus_tool.ci[0], ($t+"_diff_hi"): .paired_manta_minus_tool.ci[1]} else {} end)]
                 | add)),
      definition: "post hoc (referee check, 29.11.2026), same scorer and score as mogul_sample (paper script mogul_sample.py imported, limit 3600 s): first frame of seven runs (MANTA, rxembed, Molassembler, MeCoBi with and without xTB, Architector with and without xTB; molSimplify and epic-MACE not included) for 2000 molecules drawn from the 10 225 eligible ones, stratified proportionally by SMILES class and fixed before any score; 14 000 frames, 7 unscorable, 0 timeouts; per-tool values over all scored frames; 95 % bootstrap CI over molecules, 2000 resamples, seed 20261124; auc as in mogul_sample, pooled over 13 991 frames",
      source: "agent_workspace REFEREE_C_2026_11_29/a3_mogul (mogul2k_summary.json), scorer MANTA2/ccdc_tools/score_geometry_realism.py",
      status: "measured" }' "$C" > "$C.tmp" && mv "$C.tmp" "$C"
jq '.mogul_2k.value | {n_sample, pooled_auc, manta_mean, rxembed_mean, molassembler_mean}' "$C"
