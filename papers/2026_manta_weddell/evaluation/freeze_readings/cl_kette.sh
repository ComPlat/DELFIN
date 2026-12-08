#!/usr/bin/env bash
# cl_kette.sh -- 13.11.2026: cluster part of freeze 2 from its return to the union, unattended.
#   1. waits until the return is complete: collected/summary.json present, 59 shard tars, no file change for 30 min
#   2. import_archives.py --dry-run, then for real (code-signature check against ~/DELFIN_manta_c3189ce425ef)
#   3. teil.sh cl with EYE_PAR 48 / 300G (the 96/740G default was refused for memory on 13.11. 00:12)
#   4. waits for teil_srv.fertig, then abschluss.sh
# Log: out/cl_kette.log.  Stops at the first failure.
set -uo pipefail
H=$(cd "$(dirname "$0")" && pwd); O=$H/out; PY=$HOME/micromamba/envs/delfin/bin/python
RET=$HOME/agent_workspace/justus_returned/runs_2026_10_manta/freeze2_cluster
SRV=$HOME/agent_workspace/justus_batch/RUN_2026_10_manta/server
log() { echo "[$(date -Is)] $*" >> "$O/cl_kette.log"; }
log "wartet auf Rueckgabe $RET"
while :; do
  if [ -f "$RET/collected/summary.json" ] && [ "$(find "$RET" -path '*out/shard_*.tar' ! -name '*.part.tar' | wc -l)" -ge 59 ] \
     && [ -z "$(find "$RET" -newermt '-30 minutes' -type f | head -1)" ]; then break; fi
  sleep 600
done
log "Rueckgabe vollstaendig ($(du -sh "$RET" | cut -f1))"
( cd "$HOME/agent_workspace/MANTA2" && nice -n 10 $PY "$SRV/import_archives.py" --returned "$RET" \
    --delfin-src "$HOME/DELFIN_manta_c3189ce425ef" --dry-run ) >> "$O/cl_kette.log" 2>&1 || { log "FATAL import dry-run"; exit 2; }
( cd "$HOME/agent_workspace/MANTA2" && nice -n 10 $PY "$SRV/import_archives.py" --returned "$RET" \
    --delfin-src "$HOME/DELFIN_manta_c3189ce425ef" ) >> "$O/cl_kette.log" 2>&1 || { log "FATAL import"; exit 2; }
R=$HOME/agent_workspace/MANTA2/results
[ -f "$R/build_manta_freeze2.json" ] || { log "FATAL: build_manta_freeze2.json fehlt nach dem Import"; exit 2; }
log "importiert: $(jq -r '[.[]]|group_by(.)|map("\(.[0]) \(length)")|join(", ")' "$R/build_manta_freeze2.json")"
EYE_PAR=48 EYE_MEM=300G bash "$H/teil.sh" cl >> "$O/cl_kette.log" 2>&1
[ -f "$O/teil_cl.fertig" ] || { log "FATAL: teil cl nicht fertig (out/waechter / eye_manta_freeze2.log)"; exit 2; }
while [ ! -f "$O/teil_srv.fertig" ]; do sleep 600; done
bash "$H/abschluss.sh" >> "$O/cl_kette.log" 2>&1 && log "KETTE FERTIG" || log "FATAL abschluss"
