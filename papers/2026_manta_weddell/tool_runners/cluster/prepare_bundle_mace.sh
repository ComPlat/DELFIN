#!/usr/bin/env bash
# prepare_bundle_mace.sh -- the PRIVATE transfer bundle for the epic-MACE runs on JUSTUS 2
# (separate from the Architector/molSimplify bundle, prepare_bundle_competitors.sh).
#
#   bash prepare_bundle_mace.sh [OUTDIR]          (default ./dist)
#
# v2 (01.10.2026): plus v2/ = filtered universe, stage 1 / stage-2 blocks, repeat sets, specs,
# censuses (bundle_add_v2.sh); bundle name competitors_mace_v2_<date>.
# Contents: README_competitors.md (section 13 = MACE), heldout_20k.txt, heldout_extra.txt,
# repro500.txt, heldout_features.tsv, specs/ + shards/ (the SAME shards and specs as the other
# tools), mace_convert.py + mace_worker.py + run_shard_mace.py, competitors_array.slurm
# (TOOL=mace), collect_competitors.sh, tools/ (collect_bench_mace.py, compare_bench_archives.py ...),
# census_mace/ (conversion census), mace_pilot/ scripts and lists, env_mace/ (micromamba, 105
# conda packages, 2 wheels, epic-mace source of the commit, install/verify scripts),
# SHA256SUMS_code_mace, MANIFEST.sha256.  ~0.6 GB (mostly specs + lists; env ~0.2 GB).
# CCDC-derived content (refcodes, SMILES, specs, shards): private, never into a public repository.
set -euo pipefail
HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
OUTDIR=${1:-$HERE/dist}
NAME=competitors_mace_v2_$(date +%Y%m%d)
STAGE=$(mktemp -d)
trap 'rm -rf "$STAGE"' EXIT
mkdir -p "$OUTDIR" "$STAGE/$NAME"
( cd "$HERE" && sha256sum mace_convert.py mace_worker.py run_shard_mace.py \
      env_mace/verify_mace_env.py env_mace/mace_package_efb5778e.sha256 > SHA256SUMS_code_mace )
for f in README_competitors.md JUSTUS_CHECKLISTE_MORGEN.md heldout_20k.txt heldout_extra.txt repro500.txt \
         heldout_features.tsv heldout_features_batchv2.tsv \
         heldout_census.txt heldout_strata.csv mace_convert.py mace_worker.py run_shard_mace.py \
         bench_check.py competitors_array.slurm collect_competitors.sh SHA256SUMS_code_mace; do
    cp -p "$HERE/$f" "$STAGE/$NAME/"
done
mkdir -p "$STAGE/$NAME/specs" "$STAGE/$NAME/logs" "$STAGE/$NAME/mace_pilot"
cp -p "$HERE/specs/specs_heldout_20k.jsonl" "$HERE/specs/specs_heldout_extra.jsonl" "$STAGE/$NAME/specs/"
cp -rp "$HERE/shards" "$HERE/tools" "$HERE/census_mace" "$STAGE/$NAME/"
rm -rf "$STAGE/$NAME/tools/__pycache__"
cp -rp "$HERE/pilot_reference" "$STAGE/$NAME/"
bash "$HERE/bundle_add_v2.sh" "$STAGE/$NAME"
cp -p "$HERE/bundle_add_v2.sh" "$STAGE/$NAME/"
for f in select_pilot.py pilot_report.py run_pilot.sh pilot.txt pilot5.txt manta_source.tsv; do
    cp -p "$HERE/mace_pilot/$f" "$STAGE/$NAME/mace_pilot/"
done
mkdir -p "$STAGE/$NAME/env_mace"
for f in conda_explicit.txt conda_pkgs.md5 wheelhouse.sha256 install_mace_env.sh verify_mace_env.py \
         mace_package_efb5778e.sha256 micromamba-2.2.0-linux-64; do
    cp -p "$HERE/env_mace/$f" "$STAGE/$NAME/env_mace/"
done
cp -rp "$HERE/env_mace/conda_pkgs" "$HERE/env_mace/wheelhouse" "$HERE/env_mace/source" "$STAGE/$NAME/env_mace/"
for s in "$STAGE/$NAME"/shards/*/; do ( cd "$s" && sha256sum -c --quiet SHA256SUMS ); done
( cd "$STAGE/$NAME" && sha256sum -c --quiet SHA256SUMS_code_mace )
( cd "$STAGE/$NAME/env_mace/conda_pkgs" && md5sum -c --quiet ../conda_pkgs.md5 )
( cd "$STAGE/$NAME/env_mace/wheelhouse" && sha256sum -c --quiet ../wheelhouse.sha256 )
( cd "$STAGE/$NAME" && find . -type f ! -name MANIFEST.sha256 -print0 | sort -z | xargs -0 sha256sum > MANIFEST.sha256 )
tar cf "$OUTDIR/$NAME.tar" -C "$STAGE" "$NAME"
( cd "$OUTDIR" && sha256sum "$NAME.tar" > "$NAME.tar.sha256" )
ls -la "$OUTDIR/$NAME.tar"; cat "$OUTDIR/$NAME.tar.sha256"
