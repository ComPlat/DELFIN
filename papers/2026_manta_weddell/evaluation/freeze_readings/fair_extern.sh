#!/usr/bin/env bash
# fair_extern.sh [LABEL ...] -- the two expensive per-system inputs of the fair held-out comparison (19.11.2026),
# cached in out/ and skipped when present for the same rows file:
#   1. geometry audit of FRAME 0 (pre-registration addendum 1, "first frame defect-free"): geom_audit.py arm mode,
#      --first-frames 1 --keep-heldout, crystal-calibrated table v8/geom_audit/geom_table_ccdc_.json
#      -> out/audit_f0_<L>_ccdc_.jsonl
#   2. distinct clean frames (addendum 7): distinkt.py thr 0.40, DK_NUR_ENDPUNKT=1 DK_MAX_FRAMES=1000
#      -> out/distinkt_fair_<L>_ccdc_.json  (its "arms" field names the rows file; a newer _nt6 reading redoes it)
# Rows: rows_RVF_<L>_nt6.json when the re-read (addendum 6) exists, else rows_RVF_<L>.json (provisional).
# MANTA (union of the freeze) is restricted to stage1 first (subset.py, as summe.sh).  Read by the draft's
# data/fair_heldout.py.  Load: one step at a time, FX_WORKERS (default 32) processes, nice 15, ionice idle.
set -uo pipefail
H=$(cd "$(dirname "$0")" && pwd); O=$H/out; R=$HOME/agent_workspace/MANTA2/results
S=$HOME/agent_workspace/ANALYSE_2026_10_20_ml_targets/skripte; PY=$HOME/micromamba/envs/delfin/bin/python
ST=$HOME/agent_workspace/justus_batch/competitors/stages_v2/stage1_v2.txt
TAB=$HOME/agent_workspace/ANALYSE_2026_10_20_ml_targets/v8/geom_audit/geom_table_ccdc_.json
W=${FX_WORKERS:-32}; [ "$W" -gt 48 ] && W=48
NI=(nice -n 15 ionice -c3)
export PYTHONDONTWRITEBYTECODE=1 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
LABELS=("$@"); [ ${#LABELS[@]} -eq 0 ] && LABELS=(canon_cmp_architector_s1 canon_cmp_architector_norelax_s1
    canon_cmp_molsimplify_s1 canon_cmp_mace_s1 canon_cmp_mace_ext_s1 canon_cmp_mecobi_s1_merged_fix1c
    canon_cmp_mecobi_norelax_s1_merged_fix1b canon_manta_freeze2_all)
log() { echo "[$(date -Is)] $*"; }
POOL=$O/stage1_pool_ccdc_.txt; IDS=$O/stage1_ids_ccdc_.txt
[ -s "$POOL" ] || sed 's/;/|/' "$ST" > "$POOL"
[ -s "$IDS" ] || sed 's/[|;].*//' "$ST" | sort -u > "$IDS"
for L in "${LABELS[@]}"; do
    ROWS=$R/rows_RVF_${L}_nt6.json; [ -s "$ROWS" ] || ROWS=$R/rows_RVF_$L.json
    PRB=$O/probe_${L}_ccdc_.jsonl; ARCH=$R/archive_$L
    for f in "$ROWS" "$PRB" "$ARCH"; do [ -e "$f" ] || { log "SKIP $L: no $f"; continue 2; }; done
    A=$O/audit_f0_${L}_ccdc_.jsonl
    if [ -s "$A" ]; then log "audit $L: cached"; else
        log "audit $L: start ($W workers)"
        "${NI[@]}" $PY "$S/geom_audit.py" arm --arm "$L" --archive "$ARCH" --pool "$POOL" --ids "$IDS" --table "$TAB" \
            --first-frames 1 --keep-heldout --workers "$W" --out "$A.tmp" > "$O/audit_f0_${L}_ccdc_.log" 2>&1 \
            && mv "$A.tmp" "$A" && log "audit $L: done $(wc -l < "$A")" || log "audit $L: FAILED (see log)"
    fi
    D=$O/distinkt_fair_${L}_ccdc_.json
    if [ "$L" = canon_manta_freeze2_all ]; then
        SW=$O/sub_fair_manta; mkdir -p "$SW"; SR=$SW/rows_$(basename "$ROWS")
        if [ ! -s "$SR" ] || [ "$ROWS" -nt "$SR" ]; then
            jq -r 'keys[]' "$R/build_canon_manta_freeze2_all.json" | sort > "$SW/all.ids"
            comm -23 "$SW/all.ids" "$IDS" > "$SW/drop.ids"
            "${NI[@]}" $PY "$S/subset.py" "$SW/drop.ids" "$ROWS" "$SR.tmp" && mv "$SR.tmp" "$SR"
        fi
        SP=$SW/probe_ccdc_.jsonl
        if [ ! -s "$SP" ] || [ "$PRB" -nt "$SP" ]; then
            [ -s "$SW/drop.ids" ] || { jq -r 'keys[]' "$R/build_canon_manta_freeze2_all.json" | sort > "$SW/all.ids"; comm -23 "$SW/all.ids" "$IDS" > "$SW/drop.ids"; }
            "${NI[@]}" $PY "$S/subset.py" "$SW/drop.ids" "$PRB" "$SP.tmp" && mv "$SP.tmp" "$SP"
        fi
        DROWS=$SR; DPRB=$SP
    else DROWS=$ROWS; DPRB=$PRB; fi
    if [ -s "$D" ] && grep -q "$(basename "$DROWS")" <(head -c 2000 "$D"); then log "distinkt $L: cached"; else
        [ -s "$D" ] && mv "$D" "$D.alt_$(date +%Y%m%d%H%M)"
        log "distinkt $L: start ($W workers, rows $(basename "$DROWS"))"
        DK_NUR_ENDPUNKT=1 DK_MAX_FRAMES=1000 "${NI[@]}" $PY "$S/distinkt.py" --thr 0.40 --workers "$W" --json "$D.tmp" \
            "fair=$L,$DROWS,$DPRB" > "$O/distinkt_fair_${L}_ccdc_.log" 2>&1 \
            && mv "$D.tmp" "$D" && log "distinkt $L: done" || log "distinkt $L: FAILED (see log)"
    fi
done
# emitted order (20.11.2026): the per-frame lists above are in canonical (md5) order; the first-frame endpoints need
# the emitted order -> emit map per label (draft data/emit_map.py) and the audit of the EMITTED frame 0
for L in "${LABELS[@]}"; do
    E=$O/emit_map_${L}.json
    if [ -s "$E" ]; then log "emit map $L: cached"; continue; fi
    if [ "$L" = canon_manta_freeze2_all ]; then OD=$R/archive_manta_freeze2_srv,$R/archive_manta_freeze2; else OD=$R/archive_${L#canon_}; fi
    "${NI[@]}" $PY "$HOME/draft_SMILES2xyz/data/emit_map.py" "$L" "$OD" "$IDS" "$E.tmp" "$W" > "$O/emit_map_${L}.log" 2>&1 \
        && mv "$E.tmp" "$E" && log "emit map $L: done" || log "emit map $L: FAILED (see log)"
done
bash "$H/audit_f0_emit.sh" "${LABELS[@]}"
log "fair_extern fertig"
