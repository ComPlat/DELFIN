#!/usr/bin/env bash
# tabelle.sh -- aggregate table of endpunkte_cod_csd.json (no refcodes): estimates per arm, paired cod - csd with
# 95 % percentile, BCa and Bonferroni family-wise intervals, molecules entering the difference.
J=${1:-endpunkte_cod_csd.json}
jq -c '{pool_entries, csd_family_roots, molecules, build_status, build_transitions}' $J
for s in eye_base ho_eye_base complete_case; do
  echo "== $s  $(jq -c --arg s $s '.subsets[$s] | {n_entries, n_molecules, percentile_bca_disagree}' $J)"
  jq -r --arg s $s '.subsets[$s].endpoints | to_entries[] | def r: (.*100|round/100|tostring);
    [.key, (.value.csd.est|r), (.value.cod.est|r), (.value.diff_cod_minus_csd.est|r),
     "[" + (.value.diff_cod_minus_csd.lo|r) + ", " + (.value.diff_cod_minus_csd.hi|r) + "]",
     "bca[" + (.value.diff_cod_minus_csd.lo_bca|r) + ", " + (.value.diff_cod_minus_csd.hi_bca|r) + "]",
     "fw[" + (.value.diff_cod_minus_csd.lo_fw|r) + ", " + (.value.diff_cod_minus_csd.hi_fw|r) + "]",
     (.value.diff_cod_minus_csd.n|tostring)] | @tsv' $J
  jq -c --arg s $s '.subsets[$s].transitions_per_entry' $J
done
