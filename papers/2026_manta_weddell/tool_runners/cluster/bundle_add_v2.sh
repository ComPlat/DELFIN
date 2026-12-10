#!/usr/bin/env bash
# bundle_add_v2.sh DEST -- copy the filtered universe v2 and its stages into a bundle directory.
# Called by prepare_bundle_competitors.sh and prepare_bundle_mace.sh (decision 01.10.2026).
#
#   DEST/v2/universe_v2/   universe_v2_filtered.txt (REFCODE;SMILES), census + removal logs,
#                          dup_groups.tsv (mapping), features.tsv
#   DEST/v2/stages_v2/     stage1_v2.txt (21 119), stage2_v2.txt + stage2_b00..b13.txt (blocks of
#                          10 000, each stratified), repeat_2000_<tool>.txt, specs_stage1_v2.jsonl,
#                          specs_stage2_v2.jsonl.gz, strata/feature tables, censuses
#   DEST/v2/calib/         calib.txt + specs_calib.jsonl (144 pool_6000 systems, speed factor F)
#   DEST/v2/census_v2/     membership_v2.csv (convertible per tool), conversion censuses, plan
# CCDC-derived content: private, never into a public repository.
set -euo pipefail
HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
DEST=$1
mkdir -p "$DEST/v2/universe_v2" "$DEST/v2/stages_v2" "$DEST/v2/census_v2"
for f in universe_v2_filtered.txt universe_v2_census.txt removed_dev_refcode.tsv \
         removed_same_smiles_as_dev.tsv removed_small.tsv removed_trivial.tsv strict_vs_literal.tsv \
         dup_groups.tsv features.tsv; do
    cp -p "$HERE/universe_v2/$f" "$DEST/v2/universe_v2/"
done
for f in "$HERE"/stages_v2/*; do
    case "$f" in *specs_stage2_v2.jsonl) continue ;; esac
    cp -p "$f" "$DEST/v2/stages_v2/"
done
mkdir -p "$DEST/v2/calib"
cp -p "$HERE/calib/calib.txt" "$HERE/calib/specs_calib.jsonl" "$DEST/v2/calib/"
for f in "$HERE"/census_v2/*; do
    cp -p "$f" "$DEST/v2/census_v2/"
done
( cd "$DEST/v2/stages_v2" && gzip -t specs_stage2_v2.jsonl.gz && sha256sum -c --quiet SHA256SUMS_stages_v2 )
