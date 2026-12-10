#!/usr/bin/env bash
# distinct_one.sh LABEL RID -- distinct_one.py prep, distinct.py (parameters of fair_extern.sh), splice.
set -uo pipefail
H=$(cd "$(dirname "$0")" && pwd); PY=$HOME/micromamba/envs/delfin/bin/python
S=$HOME/agent_workspace/ANALYSE_2026_10_20_ml_targets/skripte; W=$H/full_v2/distinct; L=$1; RID=$2
export PYTHONDONTWRITEBYTECODE=1 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
"$PY" "$H/distinct_one.py" prep "$L" "$RID" || exit 1
DK_NUR_ENDPUNKT=1 DK_MAX_FRAMES=1000 nice -n 15 ionice -c3 "$PY" "$S/distinct.py" --thr 0.40 --workers 1 \
    --json "$W/one_${RID}_part.json" "fair=$L,$W/one_${RID}_rows.json,$W/one_${RID}_probe.jsonl" > "$W/one_${RID}.log" 2>&1 || exit 1
"$PY" "$H/distinct_one.py" splice "$L" "$RID"
