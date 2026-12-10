#!/usr/bin/env bash
# chain_cod.sh -- analysis 1 (referee C, 29.11.2026): everything after the MANTA-COD build, the same chain the paper's
# held-out readings went through (FREEZE2_AUSWERTUNG part.sh / cmp_part.sh / fair_extern.sh / audit_f0_emit.sh,
# draft data/k2_registered.sh), with outputs in this analysis' private folder instead of FREEZE2_AUSWERTUNG/out:
#   0. wait for the build (build_<L0>.json written and no loop.py of this label running); ok systems == files
#   1. canonical frame order (FREEZE2 canon_par.sh)
#   2. probe rw_probe.py --crystal on the canonical archive (Batch_v2 SMILES of the build pool)  } in parallel
#   3. judge: FREEZE2 eye_part.sh (WEDDELL F, eye_env_RVF_null6k_b.txt, stage-1 SMILES pool)     }
#   4. re-read of the systems without a verdict (followup_reading_ref.sh) -> rows_RVF_<L>_nt6.json
#   5. emitted order (draft emit_map.py) and geometry audit of the EMITTED frame 0 (geom_audit.py, as audit_f0_emit.sh)
#   6. distinct clean frames (distinct.py thr 0.40, DK_NUR_ENDPUNKT=1 DK_MAX_FRAMES=1000, as fair_extern.sh)
#   7. COD digest, registered K2 (draft k2_registered.sh with inputs_cod.yaml), comparison (compare_cod.py)
# Each step is skipped when its output exists (rerunnable).  Load: nice 15 / ionice idle; waits while load >= 270.
set -uo pipefail
H=$(cd "$(dirname "$0")/.." && pwd); O=$H/out_ccdc_/a1; mkdir -p "$O"
M2=$HOME/agent_workspace/MANTA2; R=$M2/results; FZ=$HOME/agent_workspace/FREEZE2_AUSWERTUNG
S=$HOME/agent_workspace/ANALYSE_2026_10_20_ml_targets/skripte; RW=$HOME/agent_workspace/ANALYSE_2026_10_19_goodhart_sonde/reichweite
PY=$HOME/micromamba/envs/delfin/bin/python; PYB=$HOME/micromamba/bin/python
TAB=$HOME/agent_workspace/ANALYSE_2026_10_20_ml_targets/v8/geom_audit/geom_table_ccdc_.json
L0=manta_frzcod_common_srv; L=canon_$L0
POOL=$H/out_ccdc_/pool_common_ccdc_.txt; SPOOL=$FZ/out/stage1_pool_ccdc_.txt; IDS=$O/common_ids_ccdc_.txt
EYE_PAR=${EYE_PAR:-48}; EYE_MEM=${EYE_MEM:-300G}; W=${CHAIN_W:-32}
NI=(nice -n 15 ionice -c3)
export PYTHONDONTWRITEBYTECODE=1 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
log() { echo "[$(date -Is)] $*"; }
waitload() { while [ "$(cut -d. -f1 /proc/loadavg)" -ge 270 ]; do sleep 120; done; }
[ -s "$IDS" ] || cut -d'|' -f1 "$POOL" | sort > "$IDS"
# 0. build finished?
while [ ! -s "$R/build_$L0.json" ] || pgrep -f "loop.py --build-only --pool $POOL" > /dev/null; do sleep 600; done
nok=$(jq '[.[]|select(.=="ok")]|length' "$R/build_$L0.json"); nf=$(find "$R/archive_$L0" -maxdepth 1 -name '*.xyz' | wc -l)
log "$L0: $(jq -r '[.[]]|group_by(.)|map("\(.[0]) \(length)")|join(", ")' "$R/build_$L0.json"); files $nf"
[ "$nok" -eq "$nf" ] || { log "FATAL: ok=$nok files=$nf"; exit 2; }
# 1. canonical order
if [ ! -f "$O/canon.done" ]; then
    waitload
    bash "$FZ/canon_par.sh" "$L0" "$L" 48 && touch "$O/canon.done" || { log "FATAL canon"; exit 2; }
fi
log "canon: $(find "$R/archive_$L" -maxdepth 1 -name '*.xyz' | wc -l) files"
# 2. probe (background) + 3. judge
PRB=$O/probe_${L}_ccdc_.jsonl
pp=
if [ ! -s "$PRB" ]; then
    ( cd "$RW" && PYTHONSAFEPATH=1 "${NI[@]}" $PY rw_probe.py "$PRB.tmp" "$R/archive_$L" "$POOL" --crystal \
        && mv "$PRB.tmp" "$PRB" ) > "$O/probe.log" 2>&1 &
    pp=$!
fi
if [ ! -s "$R/rows_RVF_$L.json" ]; then
    waitload
    nice -n 10 bash "$FZ/eye_part.sh" "$L" "RVF_$L" side2913 "$EYE_PAR" "$EYE_MEM" > "$O/eye.log" 2>&1
    log "eye rc=$?"
fi
[ -n "$pp" ] && { wait "$pp"; log "probe rc=$?"; }
[ -s "$PRB" ] && [ -s "$R/rows_RVF_$L.json" ] || { log "FATAL: probe or rows missing"; exit 2; }
grep -o '7f75025a[0-9a-f]*' "$R/eyever_RVF_$L.json" > /dev/null || { log "FATAL: eye stamp is not 7f75025a"; exit 2; }
# 4. re-read
bash "$H/a1_cod/followup_reading_ref.sh" "$L" "RVF_$L" "$EYE_PAR" "$EYE_MEM" side2914 > "$O/followup_reading.out" 2>&1
ROWS=$R/rows_RVF_${L}_nt6.json
[ -s "$ROWS" ] || { log "FATAL: no $ROWS"; exit 2; }
# 5. emitted order + audit of the emitted frame 0
E=$O/emit_map_$L.json
[ -s "$E" ] || { waitload; "${NI[@]}" $PY "$HOME/draft_SMILES2xyz/data/emit_map.py" "$L" "$R/archive_$L0" "$IDS" "$E.tmp" "$W" \
    > "$O/emit_map.log" 2>&1 && mv "$E.tmp" "$E"; log "emit map: $([ -s "$E" ] && echo ok || echo FAILED)"; }
A=$O/audit_f0emit_${L}_ccdc_.jsonl
[ -s "$A" ] || { waitload; "${NI[@]}" $PY "$S/geom_audit.py" arm --arm "$L" --archive "$R/archive_$L0" --pool "$SPOOL" \
    --ids "$IDS" --table "$TAB" --first-frames 1 --keep-heldout --workers "$W" --out "$A.tmp" > "$O/audit_f0emit.log" 2>&1 \
    && mv "$A.tmp" "$A"; log "audit: $([ -s "$A" ] && wc -l < "$A" || echo FAILED)"; }
# 6. distinct clean frames
D=$O/distinkt_fair_${L}_ccdc_.json
[ -s "$D" ] || { waitload; DK_NUR_ENDPUNKT=1 DK_MAX_FRAMES=1000 "${NI[@]}" $PY "$S/distinct.py" --thr 0.40 --workers "$W" \
    --json "$D.tmp" "fair=$L,$ROWS,$PRB" > "$O/distinct.log" 2>&1 && mv "$D.tmp" "$D"; log "distinkt: $([ -s "$D" ] && echo ok || echo FAILED)"; }
# 7. digest, registered K2, comparison
CMP=(nice -n 15 $PYB -I "$H/a1_cod/compare_cod.py" "$HOME/draft_SMILES2xyz/data/final_inputs.yaml" "$L" "$R/build_$L0.json" "$ROWS" "$O" "$O/private")
"${CMP[@]}" "$O/cod_vs_csd_common.json" --digest-only > "$O/digest.log" 2>&1 || { log "FATAL digest"; exit 2; }
K=$O/private/fair_cache/k2_registered_$L.json
[ -s "$K" ] || { waitload; bash "$HOME/draft_SMILES2xyz/data/k2_registered.sh" --inputs "$H/a1_cod/inputs_cod.yaml" --tools manta_cod \
    --workers "$W" > "$O/k2_registered.log" 2>&1; log "k2 registered rc=$?"; }
"${CMP[@]}" "$O/cod_vs_csd_common.json" > "$O/compare.log" 2>&1; log "compare rc=$?"
cp "$O/cod_vs_csd_common.json" "$H/a1_cod/cod_vs_csd_common.json"
log "chain_cod fertig"
