#!/usr/bin/env bash
# prepare_bundle_competitors.sh -- the PRIVATE transfer bundle for the competitor runs on JUSTUS 2.
#
#   bash prepare_bundle_competitors.sh [OUTDIR]          (default ./dist)
#
# v2 (01.10.2026): plus v2/ = filtered universe, stage 1 / stage-2 blocks, repeat sets, specs,
# censuses (bundle_add_v2.sh); bundle name competitors_v2_<date>.
# Contents: README_competitors.md, heldout_20k.txt, heldout_extra.txt, repro500.txt,
# heldout_features.tsv, specs/ (spec of every held-out system), shards/ (h20k, repro500,
# extra_b00..b06), bench_worker.py + bench_convert.py (byte-identical to the local pilot),
# run_shard.py, competitors_array.slurm, collect_competitors.sh, collect_manta_heldout.sh,
# tools/, vendor/, env/ (micromamba, conda_pkgs, wheelhouse, pins, install/verify scripts),
# SHA256SUMS_code, MANIFEST.sha256.  ~4.3 GB, mostly the wheelhouse (torch/tensorflow/CUDA
# wheels that molSimplify pulls in).
# CCDC-derived content (refcodes, SMILES, specs, shards): private, never into a public repository.
set -euo pipefail
HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
OUTDIR=${1:-$HERE/dist}
NAME=competitors_v2_$(date +%Y%m%d)
STAGE=$(mktemp -d)
trap 'rm -rf "$STAGE"' EXIT
mkdir -p "$OUTDIR" "$STAGE/$NAME"
( cd "$HERE" && sha256sum bench_worker.py bench_convert.py run_shard.py env/verify_bench_env.py > SHA256SUMS_code )
for f in README_competitors.md JUSTUS_CHECKLISTE_MORGEN.md heldout_20k.txt heldout_extra.txt repro500.txt \
         heldout_features.tsv heldout_features_batchv2.tsv \
         heldout_census.txt heldout_strata.csv bench_worker.py bench_convert.py bench_check.py \
         run_shard.py make_specs.py make_shards_competitors.py select_heldout.py select_repro.py \
         conversion_census.py competitors_array.slurm collect_competitors.sh collect_manta_heldout.sh \
         SHA256SUMS_code; do
    cp -p "$HERE/$f" "$STAGE/$NAME/"
done
mkdir -p "$STAGE/$NAME/specs" "$STAGE/$NAME/logs"
cp -p "$HERE/specs/specs_heldout_20k.jsonl" "$HERE/specs/specs_heldout_extra.jsonl" "$STAGE/$NAME/specs/"
cp -rp "$HERE/shards" "$HERE/tools" "$HERE/vendor" "$HERE/census" "$STAGE/$NAME/"
rm -rf "$STAGE/$NAME/tools/__pycache__"
cp -rp "$HERE/pilot_reference" "$STAGE/$NAME/"
bash "$HERE/bundle_add_v2.sh" "$STAGE/$NAME"
cp -p "$HERE/bundle_add_v2.sh" "$STAGE/$NAME/"
mkdir -p "$STAGE/$NAME/env"
for f in conda_explicit.txt conda_env_export.yml conda_pkgs.md5 pip_freeze_full.txt requirements_pip.txt \
         requirements_pip_all.txt wheelhouse.sha256 install_env.sh verify_bench_env.py \
         fetch_env_payload.sh micromamba-2.2.0-linux-64; do
    cp -p "$HERE/env/$f" "$STAGE/$NAME/env/"
done
cp -rp "$HERE/env/conda_pkgs" "$HERE/env/wheelhouse" "$STAGE/$NAME/env/"
for s in "$STAGE/$NAME"/shards/*/; do ( cd "$s" && sha256sum -c --quiet SHA256SUMS ); done
( cd "$STAGE/$NAME" && sha256sum -c --quiet SHA256SUMS_code )
( cd "$STAGE/$NAME" && find . -type f ! -name MANIFEST.sha256 -print0 | sort -z | xargs -0 sha256sum > MANIFEST.sha256 )
tar cf "$OUTDIR/$NAME.tar" -C "$STAGE" "$NAME"
( cd "$OUTDIR" && sha256sum "$NAME.tar" > "$NAME.tar.sha256" )
ls -la "$OUTDIR/$NAME.tar"; cat "$OUTDIR/$NAME.tar.sha256"
