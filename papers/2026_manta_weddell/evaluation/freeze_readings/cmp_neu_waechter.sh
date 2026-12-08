#!/usr/bin/env bash
# cmp_neu_waechter.sh -- 11.11.2026: rxembed and Molassembler on stage1 (KONKURRENZ_*/runner/out/<label>), once each run has
# ended: move the archive into the collected layout cmp_teil.sh reads, then cmp_teil.sh (eye + probe, same chain).
# Waits for cmp_alle2.sh first (one competitor eye at a time).  Stop: CMP_STOPP.
set -uo pipefail
H=$(cd "$(dirname "$0")" && pwd)
log() { echo "[$(date -Is)] $*"; }
for spec in "rxembed_s1:$HOME/agent_workspace/KONKURRENZ_RXEMBED/runner:rx_lauf.sh" \
            "molassembler_s1:$HOME/agent_workspace/KONKURRENZ_MOLASSEMBLER/runner:mas_lauf.sh"; do
    L=${spec%%:*}; rest=${spec#*:}; D=${rest%%:*}; S=${rest#*:}
    while pgrep -f "$S $L " >/dev/null || pgrep -f "bash cmp_alle2.sh" >/dev/null; do
        [ -e "$H/CMP_STOPP" ] && { log "CMP_STOPP"; exit 0; }; sleep 300; done
    O=$D/out/$L; C=$O/collected/$L
    if [ ! -d "$C/archive_$L" ]; then
        [ -f "$O/build_$L.json" ] || { log "FATAL: $L ohne build_$L.json"; continue; }
        mkdir -p "$C" && mv "$O/archive_$L" "$C/" && cp "$O/build_$L.json" "$C/" && ln -s "$C/archive_$L" "$O/archive_$L"
    fi
    log "start $L: $(jq -r '[.[]]|group_by(.)|map("\(.[0]) \(length)")|join(", ")' "$C/build_$L.json")"
    h=$(date +%H); par=40; [ "$h" -ge 6 ] && [ "$h" -lt 22 ] && par=16
    EYE_PAR=$par EYE_MEM=300G bash "$H/cmp_teil.sh" "$O" "$L" side968 > "$H/out/cmp_$L.log" 2>&1
    log "$L rc=$? $(tail -n 1 "$H/out/cmp_$L.log")"
done
log "rxembed + Molassembler gelesen"
