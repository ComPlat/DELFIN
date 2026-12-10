#!/usr/bin/env bash
# chain_preloop.sh -- analysis 2 (referee C, 29.11.2026): reading of the pre-loop build of the 6000-entry development
# pool and its paired comparison with the frozen build of the same pool (frzdet_a), under ONE judge set-up.
# The frozen arm was read on 13./14.11.2026 by FREEZE2 pool_part.sh: canon_par.sh, eye_part.sh (WEDDELL F,
# eye_env_RVF_null6k_b.txt, library b632168c4; before the 27.11. SMILES-pool option, i.e. judge SMILES from
# MANTA2/Batch.txt) and cod_csd/probe_both.sh (rw_probe --crystal, distinct.py 0.40 A).  The start arm goes through
# exactly that: canon_par.sh, eye_part.sh with EYE_TEIL_POOL=off (= the frozen arm's set-up), rw_probe --crystal on
# pool_6000.txt, then distinct.py on both arms together and cod_csd/endpunkte.py (per molecule, paired bootstrap
# B = 10 000, seed 12).  endpunkte.py names its arms csd/cod: here csd = START (pre-loop), cod = FROZEN, so its
# 'diff_cod_minus_csd' = frozen minus start (renamed in table_start_frozen.sh).
set -uo pipefail
H=$(cd "$(dirname "$0")/.." && pwd); O=$H/out_ccdc_/a2; mkdir -p "$O"
M2=$HOME/agent_workspace/MANTA2; R=$M2/results; FZ=$HOME/agent_workspace/FREEZE2_AUSWERTUNG
RW=$HOME/agent_workspace/ANALYSE_2026_10_19_goodhart_sonde/reichweite; PY=$HOME/micromamba/envs/delfin/bin/python
L0=${1:-manta_preloop_6k_srv}; L=canon_$L0; F=canon_manta_frzdet_a_srv
# second argument: the pool of the start build (default pool_6000.txt; the 60-entry smoke pool restricts endpunkte.py
# to its entries); NO_DK=1 skips the distinct count (smoke: pipeline check only)
P=${2:-$R/pool_6000.txt}; EYE_PAR=${EYE_PAR:-48}; EYE_MEM=${EYE_MEM:-300G}
export PYTHONDONTWRITEBYTECODE=1 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
log() { echo "[$(date -Is)] $*"; }
waitload() { while [ "$(cut -d. -f1 /proc/loadavg)" -ge 270 ]; do sleep 120; done; }
while [ ! -s "$R/build_$L0.json" ] || pgrep -f "label $L0 " > /dev/null; do sleep 600; done
nok=$(jq '[.[]|select(.=="ok")]|length' "$R/build_$L0.json"); nf=$(find "$R/archive_$L0" -maxdepth 1 -name '*.xyz' | wc -l)
log "$L0: $(jq -r '[.[]]|group_by(.)|map("\(.[0]) \(length)")|join(", ")' "$R/build_$L0.json"); files $nf"
[ "$nok" -eq "$nf" ] || { log "FATAL: ok=$nok files=$nf"; exit 2; }
if [ ! -f "$O/canon_$L0.done" ]; then
    waitload; bash "$FZ/canon_par.sh" "$L0" "$L" 32 && touch "$O/canon_$L0.done" || { log "FATAL canon"; exit 2; }
fi
PRB=$O/probe_${L}_ccdc_.jsonl; pp=
if [ ! -s "$PRB" ]; then
    ( cd "$RW" && PYTHONSAFEPATH=1 nice -n 15 ionice -c3 $PY rw_probe.py "$PRB.tmp" "$R/archive_$L" "$P" --crystal \
        && mv "$PRB.tmp" "$PRB" ) > "$O/probe_$L0.log" 2>&1 &
    pp=$!
fi
if [ ! -s "$R/rows_RVF_$L.json" ]; then
    waitload
    EYE_TEIL_POOL=off nice -n 10 bash "$FZ/eye_part.sh" "$L" "RVF_$L" side2915 "$EYE_PAR" "$EYE_MEM" > "$O/eye_$L0.log" 2>&1
    log "eye rc=$?"
fi
[ -n "$pp" ] && { wait "$pp"; log "probe rc=$?"; }
[ -s "$PRB" ] && [ -s "$R/rows_RVF_$L.json" ] || { log "FATAL: probe or rows missing"; exit 2; }
grep -o '7f75025a[0-9a-f]*' "$R/eyever_RVF_$L.json" > /dev/null || { log "FATAL: eye stamp is not 7f75025a"; exit 2; }
FP=$FZ/cod_csd/probe_canon_manta_frzdet_a_srv_ccdc_.jsonl
DK=$O/distinkt_${L0}_ccdc_.json
if [ -z "${NO_DK:-}" ] && [ ! -s "$DK" ]; then
    waitload
    ( cd "$HOME/agent_workspace/ANALYSE_2026_10_20_ml_targets" && nice -n 15 ionice -c3 $PY skripte/distinct.py --thr 0.40 \
        --workers 32 --json "$DK.tmp" csd=$L,rows_RVF_$L.json,$PRB cod=$F,rows_RVF_$F.json,$FP ) > "$O/distinkt_$L0.out" 2>&1 \
        && mv "$DK.tmp" "$DK"
    log "distinkt: $([ -s "$DK" ] && echo ok || echo FAILED)"
fi
OUTJ=$H/a2_loop/endpunkte_start_frozen_$L0.json
DKA=(); [ -s "$DK" ] && DKA=(--distinkt "$DK")
( cd "$FZ/cod_csd" && nice -n 15 ionice -c3 $HOME/micromamba/bin/python -I endpunkte.py --pool "$P" \
    --ids-dev "$HOME/agent_workspace/ANALYSE_2026_10_20_ml_targets/v7/dev300_bank.ids" "${DKA[@]}" \
    --probe "$PRB" "$FP" --priv "$O/entries_${L0}_ccdc_.csv" --out "$OUTJ" \
    csd=$R/rows_RVF_$L.json,$R/build_$L0.json cod=$R/rows_RVF_$F.json,$R/build_manta_frzdet_a_srv.json ) > "$O/endpunkte_$L0.log" 2>&1
log "endpunkte rc=$? -> $OUTJ"
bash "$H/a2_loop/table_start_frozen.sh" "$OUTJ" > "$H/a2_loop/tabelle_start_frozen_$L0.txt"
log "chain_preloop fertig"
