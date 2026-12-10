#!/usr/bin/env bash
# collect_competitors.sh -- merge the chunk tars of one tool/run into archive_bench_<tool>_heldout.
#
#   bash collect_competitors.sh <OUTROOT> <DEST> <TOOL> [RUN] [SET ...]
#     OUTROOT  output root of the array jobs (contains <TOOL>_<SET>_<RUN>/tars/)
#     DEST     NEW directory (never overwritten)
#     TOOL     architector | molsimplify | mace   (mace: tools/collect_bench_mace.py; PY must be
#              python >= 3.11 -- e.g. the Architector env -- NOT the python-3.7 MACE env)
#     RUN      main (default) | repro
#     SET      shard sets to merge, default h20k (Architector) or h20k_L (molSimplify, MACE);
#              repro run: repro500; several sets
#              (h20k extra_b00 ...) go into ONE archive
#
# Label: bench_<tool>_heldout (RUN=main) or bench_<tool>_heldout_repro (RUN=repro); extra blocks
# are part of the same label.  Result: DEST/archive_<label>/ (+ _meta/), build_/buildtime_/
# summary_<label>.json, resubmit_<set>.txt.
set -euo pipefail
OUTROOT=${1:?OUTROOT}; DEST=${2:?DEST}; TOOL=${3:?TOOL}; RUN=${4:-main}; shift $(( $# < 4 ? $# : 4 ))
SETS=("$@"); [ ${#SETS[@]} -eq 0 ] && { [ "$RUN" = repro ] && SETS=(repro500) || { [ "$TOOL" = architector ] && SETS=(h20k) || SETS=(h20k_L); }; }
HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
PY=${PY:-python3}
LABEL=bench_${TOOL}_heldout; [ "$RUN" = main ] || LABEL=${LABEL}_$RUN
FIRST=${SETS[0]}
MORE=()
for s in "${SETS[@]:1}"; do MORE+=(--more "$OUTROOT/${TOOL}_$(basename "$s")_${RUN}/tars" "$HERE/shards/$s"); done
COLLECT=collect_bench.py; [ "$TOOL" = mace ] && COLLECT=collect_bench_mace.py
"$PY" "$HERE/tools/$COLLECT" "$OUTROOT/${TOOL}_$(basename "$FIRST")_${RUN}/tars" "$HERE/shards/$FIRST" \
      "$DEST" --label "$LABEL" "${MORE[@]}"
for s in "${SETS[@]}"; do
    r=$(tr -d '\n' < "$DEST/resubmit_$(basename "$s").txt")
    [ -n "$r" ] && echo "resubmit $s: sbatch --array=$r --export=ALL,\$COMMON,TOOL=$TOOL,SET=$s,RUN=$RUN competitors_array.slurm"
done
echo "archive: $DEST/archive_$LABEL   summary: $DEST/summary_$LABEL.json"
