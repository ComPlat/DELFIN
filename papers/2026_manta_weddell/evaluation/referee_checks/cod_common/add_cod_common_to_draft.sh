#!/usr/bin/env bash
# add_cod_common_to_draft.sh COMMON_JSON CURATED_JSON -- write curated_numbers.json entry "cod_vs_csd_common" from the
# aggregate output of compare_cod.py (cod_vs_csd_common.json, no refcodes): per measure of the common set the level of
# each arm (cod, csd), the paired difference COD minus CSD with its 95 % bootstrap interval (d, lo, hi), the
# discordant counts (cod_only, csd_only) and the McNemar p value; plus the build status of the COD arm.
set -euo pipefail
J=${1:?cod_vs_csd_common.json}; C=${2:?curated_numbers.json of the draft}
jq --slurpfile j "$J" '
  ($j[0]) as $r
  | ($r.subsets.common.metrics
     | to_entries
     | map(select(.key != "capped"))
     | map(.key as $k | .value as $v
           | [ {key: ($k + "_cod"), value: $v.cod.est},
               {key: ($k + "_csd"), value: $v.csd.est},
               {key: ($k + "_n"), value: $v.cod.n},
               {key: ($k + "_d"), value: $v.cod_minus_csd.est},
               {key: ($k + "_lo"), value: $v.cod_minus_csd.lo},
               {key: ($k + "_hi"), value: $v.cod_minus_csd.hi} ]
             + (if $v.cod_minus_csd.cod_only == null then [] else
               [ {key: ($k + "_cod_only"), value: $v.cod_minus_csd.cod_only},
                 {key: ($k + "_csd_only"), value: $v.cod_minus_csd.csd_only},
                 {key: ($k + "_p"), value: $v.cod_minus_csd.mcnemar_p} ] end))
     | add | from_entries) as $m
  | .cod_vs_csd_common = {
      value: ($m + {
        n: $r.n_common,
        read: $r.cod_rows_on_common.read,
        unread: $r.cod_rows_on_common.None,
        st_ok: $r.cod_build_status_on_common.ok,
        st_timeout: $r.cod_build_status_on_common.timeout,
        st_empty: $r.cod_build_status_on_common.empty,
        st_oom: $r.cod_build_status_on_common.oom,
        repro_n: $r.paper_reproduction_n_metrics,
        repro_maxdev: $r.paper_reproduction_max_abs_dev }),
      definition: "referee check C1 (29.11.-01.12.2026, after the frozen numbers): MANTA rebuilt with the shipped COD tables (frozen code c3189ce42 without the two CSD table variables, same limits and recipe as the frozen build; label canon_manta_frzcod_common_srv) on the held-out common set (12 609 molecules), read by the final WEDDELL version F with the chain of the paper; against the MANTA of the paper (CSD tables). Measures and code as si.fair.common.* (draft fair_heldout.py functions); the CSD arm reproduces si.fair.common.manta.* (repro_n measures, max |dev| repro_maxdev). Per measure: <m>_cod, <m>_csd levels over all n molecules (an unread molecule counts as not reaching the measure; hard_frame_frac over the molecules read, iso over the molecules with determinable crystal isomer); <m>_d = COD minus CSD (points), <m>_lo/<m>_hi its 95 % percentile bootstrap interval over CSD families (B 2 000, seed 12); <m>_cod_only/<m>_csd_only discordant molecules, <m>_p McNemar. Build status of the COD arm on the common molecules: st_ok, st_timeout (7 200 s), st_empty, st_oom; read/unread rows.",
      source: "agent_workspace REFEREE_C_2026_11_29/a1_cod (build_cod.sh, chain_cod.sh, compare_cod.py, cod_vs_csd_common.json)",
      status: "measured" }' "$C" > "$C.tmp" && mv "$C.tmp" "$C"
jq -c '.cod_vs_csd_common.value | {n, read, st_timeout, clean_cod, clean_csd, clean_d, k2_005_cod, k2_005_d, k2_005_reg_cod, iso_d, f0_df_d}' "$C"
