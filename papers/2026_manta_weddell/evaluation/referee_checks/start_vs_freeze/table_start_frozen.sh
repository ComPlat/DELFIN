#!/usr/bin/env bash
# table_start_frozen.sh J -- aggregate table of an endpunkte.py output for analysis 2 (= FREEZE2 cod_csd/tabelle.sh,
# relabelled): arm csd = START (pre-loop build), arm cod = FROZEN build, diff = frozen - start; 95 % percentile, BCa and
# Bonferroni family-wise intervals (bootstrap over molecules), molecules entering the difference.  No refcodes.
J=${1:?json}
jq -c '{pool_entries, molecules, build_status: {start: .build_status.csd, frozen: .build_status.cod},
        build_transitions: (.build_transitions | {n, start: .csd, frozen: .cod, lost_in_frozen: .lost_in_cod, gained_in_frozen: .gained_in_cod})}' "$J"
echo -e "endpoint\tstart\tfrozen\tfrozen-start\t95% CI\tBCa\tfamily-wise\tn_molecules"
for s in eye_base ho_eye_base complete_case; do
  echo "== $s  $(jq -c --arg s $s '.subsets[$s] | {n_entries, n_molecules, percentile_bca_disagree}' "$J")"
  jq -r --arg s $s '.subsets[$s].endpoints | to_entries[] | def r: (.*100|round/100|tostring);
    [.key, (.value.csd.est|r), (.value.cod.est|r), (.value.diff_cod_minus_csd.est|r),
     "[" + (.value.diff_cod_minus_csd.lo|r) + ", " + (.value.diff_cod_minus_csd.hi|r) + "]",
     "bca[" + (.value.diff_cod_minus_csd.lo_bca|r) + ", " + (.value.diff_cod_minus_csd.hi_bca|r) + "]",
     "fw[" + (.value.diff_cod_minus_csd.lo_fw|r) + ", " + (.value.diff_cod_minus_csd.hi_fw|r) + "]",
     (.value.diff_cod_minus_csd.n|tostring)] | @tsv' "$J"
  echo "transitions (csd = start, cod = frozen; lost_in_cod = lost in frozen):"
  jq -c --arg s $s '.subsets[$s].transitions_per_entry' "$J"
done
