#!/usr/bin/env bash
# teil.sh srv|cl -- one freeze-2 part after its build: canonical order, then probe and eye in parallel (09.11.2026).
#   srv: archive manta_freeze2_srv (server build), pool results/pool_freeze2_server.txt
#   cl : archive manta_freeze2 (cluster run, after import_archives.py), pool inputs/pools/freeze2_cluster.txt
# Checks before anything: the build record exists and every ok system has its file.  Writes done marker
# out/teil_<part>.fertig only when probe AND eye ended with rc 0.
set -uo pipefail
H=$(cd "$(dirname "$0")" && pwd); R=$HOME/agent_workspace/MANTA2/results; O=$H/out; mkdir -p "$O"
PY=$HOME/micromamba/envs/delfin/bin/python; RW=$HOME/agent_workspace/ANALYSE_2026_10_19_goodhart_sonde/reichweite
case ${1:?srv|cl} in
  srv) SRC=manta_freeze2_srv; POOL=$R/pool_freeze2_server.txt; TIER=side960;;
  cl)  SRC=manta_freeze2;     POOL=$HOME/agent_workspace/justus_batch/RUN_2026_10_manta/inputs/pools/freeze2_cluster.txt; TIER=side961;;
  *) echo "srv|cl"; exit 2;;
esac
EYE_PAR=${EYE_PAR:-96}; EYE_MEM=${EYE_MEM:-740G}
log() { echo "[$(date -Is)] $*"; }
[ -f "$R/build_$SRC.json" ] || { log "FATAL: no build_$SRC.json"; exit 2; }
nok=$(jq '[.[]|select(.=="ok")]|length' "$R/build_$SRC.json"); nf=$(find "$R/archive_$SRC" -maxdepth 1 -name '*.xyz' | wc -l)
[ "$nok" -eq "$nf" ] || { log "FATAL: $SRC ok=$nok but files=$nf"; exit 2; }
log "$SRC: $(jq -r '[.[]]|group_by(.)|map("\(.[0]) \(length)")|join(", ")' "$R/build_$SRC.json")"
bash "$H/canon_par.sh" "$SRC" "canon_$SRC" 48 || { log "FATAL canon"; exit 2; }
log "canon fertig"
( cd "$RW" && PYTHONSAFEPATH=1 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 nice -n 15 $PY rw_probe.py \
    "$O/probe_canon_${SRC}_ccdc_.jsonl" "$R/archive_canon_$SRC" "$POOL" --crystal ) > "$O/probe_$SRC.log" 2>&1 &
pp=$!
nice -n 10 bash "$H/eye_teil.sh" "canon_$SRC" "RVF_canon_$SRC" "$TIER" "$EYE_PAR" "$EYE_MEM" > "$O/eye_$SRC.log" 2>&1
erc=$?
wait $pp; prc=$?
log "probe rc=$prc, eye rc=$erc"
[ $prc -eq 0 ] && [ $erc -eq 0 ] && [ -f "$R/rows_RVF_canon_$SRC.json" ] && touch "$O/teil_$1.fertig" && log "teil $1 fertig"
