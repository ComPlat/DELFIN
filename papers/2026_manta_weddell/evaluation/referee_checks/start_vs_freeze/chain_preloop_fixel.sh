#!/usr/bin/env bash
# chain_preloop_fixel.sh [L0] -- 01.12.2026: the probe-based steps of chain_preloop.sh again with the geometry probe of the
# element-order fix (rw_probe.py, agent_workspace 8396ea06a).  chain_preloop.sh ran its probe on 30.11. with the old
# code; both arms' fixed probes exist next to the old ones (out_ccdc_/a2/probe_canon_<L0>_fixel_ccdc_.jsonl,
# FREEZE2_AUSWERTUNG/cod_csd/probe_canon_manta_frzdet_a_srv_fixel_ccdc_.jsonl; REFEREE_C_2026_11_29/probe_skip/fixel).
# Waits until chain_preloop.sh has finished (its eye reading), then: distinct.py on both arms with the fixed probes
# -> distinkt_<L0>_fixel_ccdc_.json, endpunkte.py -> endpunkte_start_frozen_<L0>_fixel.json and the table
# tabelle_start_frozen_<L0>_fixel.txt.  Writes only new files.
set -uo pipefail
H=$(cd "$(dirname "$0")/.." && pwd); O=$H/out_ccdc_/a2
M2=$HOME/agent_workspace/MANTA2; R=$M2/results; FZ=$HOME/agent_workspace/FREEZE2_AUSWERTUNG
PY=$HOME/micromamba/envs/delfin/bin/python
L0=${1:-manta_preloop_6k_srv}; L=canon_$L0; F=canon_manta_frzdet_a_srv; P=$R/pool_6000.txt
export PYTHONDONTWRITEBYTECODE=1 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
log() { echo "[$(date -Is)] $*"; }
while pgrep -f "chain_preloop.sh $L0" > /dev/null; do sleep 300; done
PRB=$O/probe_${L}_fixel_ccdc_.jsonl; FP=$FZ/cod_csd/probe_${F}_fixel_ccdc_.jsonl
for f in "$PRB" "$FP" "$R/rows_RVF_$L.json"; do [ -s "$f" ] || { log "FATAL: no $f"; exit 2; }; done
DK=$O/distinkt_${L0}_fixel_ccdc_.json
if [ ! -s "$DK" ]; then
    ( cd "$HOME/agent_workspace/ANALYSE_2026_10_20_ml_targets" && nice -n 15 ionice -c3 $PY skripte/distinct.py --thr 0.40 \
        --workers 32 --json "$DK.tmp" csd=$L,rows_RVF_$L.json,$PRB cod=$F,rows_RVF_$F.json,$FP ) > "$O/distinkt_${L0}_fixel.out" 2>&1 \
        && mv "$DK.tmp" "$DK"
    log "distinkt: $([ -s "$DK" ] && echo ok || echo FAILED)"
fi
OUTJ=$H/a2_loop/endpunkte_start_frozen_${L0}_fixel.json
DKA=(); [ -s "$DK" ] && DKA=(--distinkt "$DK")
( cd "$FZ/cod_csd" && nice -n 15 ionice -c3 $HOME/micromamba/bin/python -I endpunkte.py --pool "$P" \
    --ids-dev "$HOME/agent_workspace/ANALYSE_2026_10_20_ml_targets/v7/dev300_bank.ids" "${DKA[@]}" \
    --probe "$PRB" "$FP" --priv "$O/entries_${L0}_fixel_ccdc_.csv" --out "$OUTJ" \
    csd=$R/rows_RVF_$L.json,$R/build_$L0.json cod=$R/rows_RVF_$F.json,$R/build_manta_frzdet_a_srv.json ) > "$O/endpunkte_${L0}_fixel.log" 2>&1
log "endpunkte rc=$? -> $OUTJ"
bash "$H/a2_loop/table_start_frozen.sh" "$OUTJ" > "$H/a2_loop/tabelle_start_frozen_${L0}_fixel.txt"
log "chain_preloop_fixel fertig"
