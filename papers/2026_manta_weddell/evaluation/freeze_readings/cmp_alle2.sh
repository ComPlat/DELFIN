#!/usr/bin/env bash
# cmp_alle2.sh -- (day 06-22 h: EYE_PAR 16, night 40, chosen per run) the stage1 competitor runs one after the other through cmp_teil.sh (user 10.11.2026: read them now;
# machine reading only, no summary before lockbox.sh).  EYE_PAR 40 + probe 32 keeps the load near the limits.
# STOP between runs: create FREEZE2_AUSWERTUNG/CMP_STOPP.
set -uo pipefail
H=$(cd "$(dirname "$0")" && pwd); J=$HOME/agent_workspace/justus_returned/runs_2026_10
log() { echo "[$(date -Is)] $*"; }
i=4
for t in architector_s1 molsimplify_s1 mace_s1 mace_ext_s1; do
    [ -e "$H/CMP_STOPP" ] && { log "CMP_STOPP -- beende vor $t"; exit 0; }
    [ -f "$H/out/cmp_$t.fertig" ] && { log "$t schon fertig"; continue; }
    log "start $t"
    EYE_PAR=$( h=$(date +%H); [ "$h" -ge 6 ] && [ "$h" -lt 22 ] && echo 16 || echo 40 ) EYE_MEM=300G bash "$H/cmp_teil.sh" "$J/$t" "$t" "side96$i" > "$H/out/cmp_$t.log" 2>&1
    log "$t rc=$? $(tail -n 1 "$H/out/cmp_$t.log")"
    i=$((i+1))
done
log "alle Konkurrenten gelesen"
