#!/usr/bin/env bash
# guard_srv.sh -- waits for the end of the server build (loop.py --label manta_freeze2_srv), then part.sh srv.
# STOP: create FREEZE2_AUSWERTUNG/WAECHTER_STOPP -> nothing is started.
# Start: nohup bash guard_srv.sh > out/waechter_srv.log 2>&1 &
set -uo pipefail
H=$(cd "$(dirname "$0")" && pwd)
log() { echo "[$(date -Is)] $*"; }
log "waiting for the end of manta_freeze2_srv"
while pgrep -f "harness/loop.py --build-only --pool .*pool_freeze2_server.txt --label manta_freeze2_srv( |$)" >/dev/null; do
    [ -e "$H/WAECHTER_STOPP" ] && { log "WAECHTER_STOPP -- nichts gestartet"; exit 0; }
    sleep 300
done
[ -e "$H/WAECHTER_STOPP" ] && { log "WAECHTER_STOPP -- nichts gestartet"; exit 0; }
log "build ended: $(tail -n 2 "$HOME/agent_workspace/MANTA2/results/manta_freeze2_srv.log" | tr '\n' ' ' | cut -c1-300)"
bash "$H/part.sh" srv
log "part.sh srv rc=$?"
