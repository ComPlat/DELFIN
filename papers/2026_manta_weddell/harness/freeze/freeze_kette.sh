#!/usr/bin/env bash
# freeze_kette.sh -- Waechter fuer den Freeze-Bau, 19.10.2026 (Cluster auf unbestimmte Zeit down).
# Wartet, bis der Server-Teil (loop.py ... --label manta_freeze_srv) beendet ist, und startet dann den
# Clusterteil (runs/freeze_cluster.conf, 123 695 Systeme) auf dem Server mit demselben Rezept
# (freeze_server_build.sh, Label manta_freeze_srv2).
# STOPP: Datei harness/freeze/KETTE_STOPP anlegen (z. B. Cluster wieder da) -> der Waechter startet nichts.
# Start: nohup bash harness/freeze/freeze_kette.sh > harness/freeze/kette.log 2>&1 &
set -uo pipefail
H=$HOME/agent_workspace/MANTA2/harness/freeze
log() { echo "[$(date -Is)] $*"; }
log "Waechter gestartet, warte auf das Ende von manta_freeze_srv"
while pgrep -f "harness/loop.py --build-only --pool .*pool_freeze_server.txt --label manta_freeze_srv( |$)" >/dev/null; do
    [ -e "$H/KETTE_STOPP" ] && { log "KETTE_STOPP gefunden -- beende mich, nichts gestartet"; exit 0; }
    sleep 300
done
log "manta_freeze_srv beendet: $(tail -n 2 "$HOME/agent_workspace/MANTA2/results/manta_freeze_srv.log" | tr '\n' ' ')"
[ -e "$H/KETTE_STOPP" ] && { log "KETTE_STOPP gefunden -- nichts gestartet"; exit 0; }
log "starte den Clusterteil auf dem Server"
bash "$H/freeze_server_build.sh" freeze_cluster 240 500G srv2 < /dev/null
log "fertig: $?"
