#!/usr/bin/env bash
# pool_part.sh -- evaluation of the pool builds at the freeze commit (12.11.2026; runs from frzdet_start.sh).
#   1. waits for build_manta_frzdet_{a,b}_srv.json and build_manta_frzcod_srv.json (written at the end of a build)
#   2. determinism: det_pairs.py on frzdet_a vs frzdet_b (same definition as null6k_a vs null6k_b)
#   3. COD vs CSD tables: canonical order + eye (eye_part.sh, the environment that read every dev arm) on
#      frzdet_a (CSD tables, = freeze recipe) and frzcod (shipped COD tables), then loop.py --compare COD CSD
# Writes out/pool_teil.fertig when every step ended with rc 0.  Load: canon 32 jobs, eye EYE_PAR (default 64).
set -uo pipefail
H=$(cd "$(dirname "$0")" && pwd); R=$HOME/agent_workspace/MANTA2/results; O=$H/out; mkdir -p "$O"
M2=$HOME/agent_workspace/MANTA2; PY=$HOME/micromamba/envs/delfin/bin/python
EYE_PAR=${EYE_PAR:-64}; EYE_MEM=${EYE_MEM:-400G}
A=manta_frzdet_a_srv; B=manta_frzdet_b_srv; C=manta_frzcod_srv
log() { echo "[$(date -Is)] $*"; }
for L in $A $B $C; do while [ ! -f "$R/build_$L.json" ]; do sleep 600; done; log "$L gebaut"; done
for L in $A $B $C; do
    nok=$(jq '[.[]|select(.=="ok")]|length' "$R/build_$L.json"); nf=$(find "$R/archive_$L" -maxdepth 1 -name '*.xyz' | wc -l)
    [ "$nok" -eq "$nf" ] || { log "FATAL: $L ok=$nok but files=$nf"; exit 2; }
    log "$L: $(jq -r '[.[]]|group_by(.)|map("\(.[0]) \(length)")|join(", ")' "$R/build_$L.json")"
done
D=$M2/analysis/determinism_competitors
( cd "$D" && nice -n 15 ionice -c3 $PY det_pairs.py --out "$O/det_frzdet.json" --rows "$O/det_frzdet_rows.json" \
    --manta-pairs "$A:$B" ) > "$O/det_frzdet.log" 2>&1; drc=$?
log "det_pairs rc=$drc: $(grep frzdet "$O/det_frzdet.log")"
rc=0
for L in $A $C; do
    bash "$H/canon_par.sh" "$L" "canon_$L" 32 || { log "FATAL canon $L"; exit 2; }
    nice -n 10 bash "$H/eye_part.sh" "canon_$L" "RVF_canon_$L" side984 "$EYE_PAR" "$EYE_MEM" > "$O/eye_$L.log" 2>&1 || rc=1
    [ -f "$R/rows_RVF_canon_$L.json" ] || rc=1
    log "eye $L rc=$rc"
done
( cd "$M2" && nice -n 10 $PY harness/loop.py --compare "RVF_canon_$C" "RVF_canon_$A" ) > "$O/cmp_cod_csd.log" 2>&1 || rc=1
log "compare COD (base) vs CSD (cand) rc=$rc -> out/cmp_cod_csd.log"
[ $drc -eq 0 ] && [ $rc -eq 0 ] && touch "$O/pool_teil.fertig" && log "pool_teil fertig"
