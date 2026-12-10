#!/usr/bin/env bash
# pipeline.sh DATA -- the frozen run order of PLAN.md, end to end, with the delfin python (the eye interpreter
# of harness/loop.py).  Waits before each step while the machine load is >= 270 (24 own processes on top must
# stay below 290).  Log: DATA/pipeline.log; done marker DATA/PIPELINE_DONE.
set -uo pipefail
D=${1:?data}
H=$(cd "$(dirname "$0")" && pwd)
PY=$HOME/micromamba/envs/delfin/bin/python
NI=(nice -n 15 ionice -c3)
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
log() { echo "[$(date -Is)] $*"; }
waitload() { while [ "$(cut -d. -f1 /proc/loadavg)" -ge 270 ]; do sleep 30; done; }
"$PY" -c "import PIL, stk" || { log "FATAL: no PIL/stk"; exit 2; }
cd "$H" || exit 2
step() { local name=$1; shift; [ -e "$D/STEP_$name" ] && { log "$name: done before"; return 0; }
         waitload; log "$name: start (load $(cut -d' ' -f1 /proc/loadavg))"
         "$@" || { log "FATAL $name rc=$?"; exit 3; }; touch "$D/STEP_$name"; log "$name: ok"; }
step draw "${NI[@]}" "$PY" prep.py draw "$D" 1000 24
step controls "${NI[@]}" "$PY" prep.py controls "$D" A 0 1000 10
step eyeA bash run_eye.sh "$D" A 24 80G
step select bash -c "'$PY' select_clean.py '$D' A 600 > '$D/select_A.json'"
step variants "${NI[@]}" "$PY" prep.py variants "$D" B "$D/kept.txt" "$D/poly_kept.json" 12 24
step eyeB bash run_eye.sh "$D" B 24 80G
step probe env PYTHONSAFEPATH=1 "${NI[@]}" "$PY" probe_ml.py "$D" B 24
step analyse bash -c "'$PY' analyse.py '$D' B '$H/defect_injection_numbers.json' > '$D/table_B.md'"
touch "$D/PIPELINE_DONE"
log "pipeline fertig"
