#!/usr/bin/env bash
# famcheck.sh -- counts only: CSD family roots (first 6 letters of the refcode) shared between the sources of the
# freeze construction tables and each family list. Prints no refcode.
set -uo pipefail
W=$HOME/agent_workspace; T=$W/ANALYSE_2026_10_20_ml_targets; D=$(mktemp -d)
jq -r .root "$T/v8/records_freeze_ccdc_.jsonl" | sort -u > "$D/ml"
zcat "$T/v9/realism_units_ccdc_.jsonl.gz" | jq -r .rid | cut -c1-6 | sort -u > "$D/rl"
lst() { sed 's/[;|,\t ].*//' "$1" | grep -v '^#' | cut -c1-6 | grep -E '^[A-Z]{6}$' | sort -u; }
lst $W/justus_batch/competitors/stages_v2/stage1_v2.txt > "$D/stage1"
lst $W/justus_batch/competitors/stages_v2/stage2_v2.txt > "$D/stage2"
lst $W/LOCKBOX2/lockbox2_all_ccdc_.txt > "$D/lockbox2"
lst $W/MANTA2/results/pool_6000.txt > "$D/pool6000"
lst $T/pool_dev300.txt > "$D/dev300"
lst $W/MANTA2/bench_competitors/bench_pool.txt > "$D/bench"
printf "%-9s %7s %10s %12s\n" list roots in_ml_v8 in_realism_v9
printf "%-9s %7s\n" ml_v8 $(wc -l < "$D/ml"); printf "%-9s %7s\n" real_v9 $(wc -l < "$D/rl")
for l in stage1 stage2 lockbox2 pool6000 dev300 bench; do
  printf "%-9s %7s %10s %12s\n" $l $(wc -l < "$D/$l") $(comm -12 "$D/ml" "$D/$l" | wc -l) $(comm -12 "$D/rl" "$D/$l" | wc -l)
done
rm -rf "$D"
