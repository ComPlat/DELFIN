#!/usr/bin/env bash
# abschluss.sh -- after teil.sh srv AND teil.sh cl: union into canon_manta_freeze2_all (vereinen.py, hard checks), then
# the dev check: the pool_6000 systems of the freeze archive (freeze tables v8/v9) as one subset, next to the
# dev arms read with the same eye.  No lockbox subset is formed here (lockbox.sh, only with LOCKBOX_FREIGABE.txt).
set -uo pipefail
H=$(cd "$(dirname "$0")" && pwd); O=$H/out; R=$HOME/agent_workspace/MANTA2/results; PY=$HOME/micromamba/envs/delfin/bin/python
log() { echo "[$(date -Is)] $*"; }
for p in srv cl; do [ -f "$O/teil_$p.fertig" ] || { log "FATAL: teil $p nicht fertig"; exit 2; }; done
$PY "$H/vereinen.py" --out-label canon_manta_freeze2_all \
  --part "canon_manta_freeze2_srv,$R/build_manta_freeze2_srv.json,$R/rows_RVF_canon_manta_freeze2_srv.json,$O/probe_canon_manta_freeze2_srv_ccdc_.jsonl,$R/pool_freeze2_server.txt" \
  --part "canon_manta_freeze2,$R/build_manta_freeze2.json,$R/rows_RVF_canon_manta_freeze2.json,$O/probe_canon_manta_freeze2_ccdc_.jsonl,$HOME/agent_workspace/justus_batch/RUN_2026_10_manta/inputs/pools/freeze2_cluster.txt" \
  --probe-out "$O/probe_canon_manta_freeze2_all_ccdc_.jsonl" > "$O/vereinen.log" 2>&1 || { log "FATAL vereinen, siehe out/vereinen.log"; exit 2; }
log "vereint: $(grep TOTAL "$O/vereinen.log")"
bash "$H/summe.sh" dev6000 "$R/pool_6000.txt"
# 10.11. (Nutzer: beides): external identity check on the 145 calibration systems for the freeze arm (CSD tables), next
# to the shipped-COD arm already measured in MESSUNG_EXTERN/kalib_ccdc_/manta.jsonl
E=$HOME/agent_workspace/MESSUNG_EXTERN
[ -s "$E/kalib_ccdc_/manta_freeze2_csd.jsonl" ] || ( cd "$E" && nice -n 10 env_x2m/bin/python ident.py "$R/archive_canon_manta_freeze2_all" kalib_ccdc_/calib.ids kalib_ccdc_/manta_freeze2_csd.jsonl --workers 16 --max-frames 100 > kalib_ccdc_/manta_freeze2_csd.log 2>&1 )
log "externe Pruefung Freeze-Arm (Kalibriersatz) fertig"
log "abschluss fertig"
