#!/usr/bin/env bash
# rx_distinct_parallel.sh -- distinct clean frames of rxembed (Nachtrag 7) for the _nt6 reading, run BESIDE the
# fair_extern.sh that is still busy with Molassembler (24.11.2026), with 16 workers.  Same call and flags as
# fair_extern.sh (distinct.py thr 0.40, DK_NUR_ENDPUNKT=1, DK_MAX_FRAMES=1000, nice 15, ionice idle).
# Guard against a second start: while this runs, out/distinkt_fair_<L>_ccdc_.json is a PLACEHOLDER whose head names
# the _nt6 rows file (fair_extern.sh's cache check then says "cached" and skips rxembed), but whose arm spec does not
# equal that rows file, so the draft's fair_heldout.load_distinct reads it as "stale" = pending, never as numbers.
# On success the real result replaces the placeholder; on failure the placeholder is removed.
set -uo pipefail
H=$(cd "$(dirname "$0")" && pwd); O=$H/out; R=$HOME/agent_workspace/MANTA2/results
S=$HOME/agent_workspace/ANALYSE_2026_10_20_ml_targets/skripte; PY=$HOME/micromamba/envs/delfin/bin/python
export PYTHONDONTWRITEBYTECODE=1 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
L=canon_cmp_rxembed_s1_v3b; W=${RX_WORKERS:-16}
ROWS=$R/rows_RVF_${L}_nt6.json; PRB=$O/probe_${L}_ccdc_.jsonl; D=$O/distinkt_fair_${L}_ccdc_.json
log() { echo "[$(date -Is)] $*" | tee -a "$O/rx_distinkt_parallel.log"; }
[ -s "$ROWS" ] && [ -s "$PRB" ] || { log "FATAL: rows or probe missing"; exit 2; }
if [ -e "$D" ]; then log "$D exists already -- nothing to do"; exit 0; fi
printf '{"placeholder": "rx_distinct_parallel.sh running since %s; rows %s", "arms": {"fair": "fair=%s,RUNNING_PLACEHOLDER,%s"}, "res": {"fair": {}}}\n' \
    "$(date -Is)" "$(basename "$ROWS")" "$L" "$PRB" > "$D"
log "distinkt $L: start ($W workers, rows $(basename "$ROWS")), placeholder $D"
if DK_NUR_ENDPUNKT=1 DK_MAX_FRAMES=1000 nice -n 15 ionice -c3 $PY "$S/distinct.py" --thr 0.40 --workers "$W" \
       --json "$D.par.tmp" "fair=$L,$ROWS,$PRB" > "$O/distinkt_fair_${L}_ccdc_.log" 2>&1 && [ -s "$D.par.tmp" ]; then
    mv "$D.par.tmp" "$D"; log "distinkt $L: done"
else
    rm -f "$D"; log "distinkt $L: FAILED (see log), placeholder removed"; exit 1
fi
