#!/usr/bin/env bash
# eye_srv_nachlauf.sh -- 13.11.2026: re-run only the eye of teil.sh srv. The first run (00:12) was refused by
# capped.sh (MemAvailable 693G < 890G for EYE_PAR 96 / 740G) because the three pool builds run in parallel.
# Probe had ended rc=0. Same eye_teil.sh (same eye environment), smaller fan-out; touches out/teil_srv.fertig.
set -uo pipefail
H=$(cd "$(dirname "$0")" && pwd); O=$H/out; R=$HOME/agent_workspace/MANTA2/results; SRC=manta_freeze2_srv
log() { echo "[$(date -Is)] $*" >> "$O/waechter_srv.log"; }
log "Auge-Nachlauf: erster Lauf von capped.sh abgewiesen (Speicher); neu mit EYE_PAR ${1:-48}, ${2:-300G}"
nice -n 10 bash "$H/eye_teil.sh" "canon_$SRC" "RVF_canon_$SRC" side960 "${1:-48}" "${2:-300G}" > "$O/eye_$SRC.log" 2>&1; erc=$?
log "eye rc=$erc (Nachlauf)"
[ $erc -eq 0 ] && [ -f "$R/rows_RVF_canon_$SRC.json" ] && touch "$O/teil_srv.fertig" && log "teil srv fertig"
