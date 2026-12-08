#!/usr/bin/env bash
# collect_manta_heldout.sh -- the MANTA side of the head-to-head: cut the held-out systems out of
# the merged MANTA cluster archive (justus_batch/collect.sh -> <MERGED>/archive_justus_batch).
# MANTA is NOT rebuilt for the benchmark: these are exactly the frames of the Batch.txt run.
#
#   bash collect_manta_heldout.sh <MERGED> <DEST> [LIST] [LABEL]
#     MERGED  output dir of justus_batch/collect.sh (archive_justus_batch/, build_justus_batch.json)
#     DEST    directory for the subset (archive_<LABEL>/ must not exist in it)
#     LIST    default heldout_20k.txt (for the scaled-up run: a file with heldout_20k + the
#             extra blocks that the competitors ran, e.g. cat heldout_20k.txt <(head -10000 heldout_extra.txt))
#     LABEL   default bench_manta_heldout
set -euo pipefail
MERGED=${1:?MERGED}; DEST=${2:?DEST}
HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
LIST=${3:-$HERE/heldout_20k.txt}; LABEL=${4:-bench_manta_heldout}
SRC_LABEL=${SRC_LABEL:-justus_batch}
PY=${PY:-python3}
"$PY" "$HERE/tools/extract_subset.py" "$MERGED/archive_$SRC_LABEL" "$LIST" "$DEST" --label "$LABEL" \
      --build-json "$MERGED/build_$SRC_LABEL.json" --buildtime-json "$MERGED/buildtime_$SRC_LABEL.json"
