#!/usr/bin/env bash
# canon_par.sh SRC_LABEL DST_LABEL [JOBS] -- canon_archive.sh in parallel (xargs -P, default 32 jobs, nice 15).
# Resumable: a system whose DST file exists is skipped (files are written via .part + mv).
set -uo pipefail
R=$HOME/agent_workspace/MANTA2/results; S=$R/archive_$1; D=$R/archive_$2; J=${3:-32}
H=$(cd "$(dirname "$0")" && pwd)
[ -d "$S" ] || { echo "no $S"; exit 2; }
mkdir -p "$D"
find "$S" -maxdepth 1 -name '*.xyz' -printf '%f\n' | sort | while read -r f; do [ -e "$D/$f" ] || echo "$f"; done \
  | nice -n 15 xargs -P "$J" -I{} bash "$H/canon_one.sh" "$S/{}" "$D/{}"
rm -f "$D"/*.part
echo "fertig $2 $(find "$D" -maxdepth 1 -name '*.xyz' | wc -l) von $(find "$S" -maxdepth 1 -name '*.xyz' | wc -l)"
