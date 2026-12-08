#!/usr/bin/env bash
# cmp_teil.sh RUN_DIR LABEL TIER -- one competitor run (collected loop archive from the cluster) through the SAME chain as
# MANTA (09.11.2026): link into results/archive_cmp_LABEL (+ build record), canonical frame order, probe against the
# Batch_v2 SMILES, eye (eye_teil.sh, same environment).  Marker out/cmp_LABEL.fertig when probe and eye end rc 0.
#   RUN_DIR e.g. ~/agent_workspace/justus_returned/runs_2026_10/architector_s1
set -uo pipefail
H=$(cd "$(dirname "$0")" && pwd); O=$H/out; R=$HOME/agent_workspace/MANTA2/results; mkdir -p "$O"
PY=$HOME/micromamba/envs/delfin/bin/python; RW=$HOME/agent_workspace/ANALYSE_2026_10_19_goodhart_sonde/reichweite
D=${1:?run dir}; L=cmp_${2:?label}; TIER=${3:?tier}; EYE_PAR=${EYE_PAR:-48}; EYE_MEM=${EYE_MEM:-400G}
log() { echo "[$(date -Is)] $*"; }
A=$(ls -d "$D"/collected/*/archive_* | head -1); B=$(ls "$(dirname "$A")"/build_*.json | head -1)
[ -d "$A" ] && [ -f "$B" ] || { log "FATAL: no collected archive/build record in $D"; exit 2; }
P=$O/batch_v2_pool_ccdc_.txt
[ -f "$P" ] || cat "$R/pool_freeze2_server.txt" "$HOME/agent_workspace/justus_batch/RUN_2026_10_manta/inputs/pools/freeze2_cluster.txt" > "$P"
if [ ! -d "$R/archive_$L" ]; then
    mkdir -p "$R/archive_$L"
    find "$A" -maxdepth 1 -name '*.xyz' -exec ln -s {} "$R/archive_$L/" \;
    cp "$B" "$R/build_$L.json"
fi
# partial (rxembed v3b, Nachtrag 5 Punkt 1a): Geometrien, die in ihrem Zeitanteil fertig wurden, zaehlen -> Frames vorhanden
nok=$(jq '[.[]|select(.=="ok" or .=="partial")]|length' "$R/build_$L.json"); nf=$(find "$R/archive_$L" -maxdepth 1 -name '*.xyz' | wc -l)
[ "$nok" -eq "$nf" ] || { log "FATAL: $L ok=$nok files=$nf"; exit 2; }
log "$L: $(jq -r '[.[]]|group_by(.)|map("\(.[0]) \(length)")|join(", ")' "$R/build_$L.json")"
bash "$H/canon_par.sh" "$L" "canon_$L" 48 || { log "FATAL canon"; exit 2; }
( cd "$RW" && PYTHONSAFEPATH=1 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 nice -n 15 $PY rw_probe.py \
    "$O/probe_canon_${L}_ccdc_.jsonl" "$R/archive_canon_$L" "$P" --crystal ) > "$O/probe_$L.log" 2>&1 &
pp=$!
nice -n 10 bash "$H/eye_teil.sh" "canon_$L" "RVF_canon_$L" "$TIER" "$EYE_PAR" "$EYE_MEM" > "$O/eye_$L.log" 2>&1
erc=$?; wait $pp; prc=$?
log "probe rc=$prc, eye rc=$erc"
[ $prc -eq 0 ] && [ $erc -eq 0 ] && [ -f "$R/rows_RVF_canon_$L.json" ] && touch "$O/cmp_$2.fertig" && log "$L fertig"
