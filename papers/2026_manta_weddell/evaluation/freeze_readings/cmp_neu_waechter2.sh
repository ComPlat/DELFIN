#!/usr/bin/env bash
# cmp_neu_waechter2.sh -- 11.11.2026, replaces cmp_neu_waechter.sh: like it, but before reading Molassembler it repairs
# the run (NEU_RECHNEN_HINWEIS.txt: drop non-JSON status lines and the RecursionError systems, rerun the open ones).
set -uo pipefail
H=$(cd "$(dirname "$0")" && pwd)
log() { echo "[$(date -Is)] $*"; }
for spec in "rxembed_s1:$HOME/agent_workspace/KONKURRENZ_RXEMBED/runner:rx_lauf.sh" \
            "molassembler_s1:$HOME/agent_workspace/KONKURRENZ_MOLASSEMBLER/runner:mas_lauf.sh"; do
    L=${spec%%:*}; rest=${spec#*:}; D=${rest%%:*}; S=${rest#*:}
    while pgrep -f "$S $L " >/dev/null || pgrep -f "bash cmp_alle2.sh" >/dev/null; do
        [ -e "$H/CMP_STOPP" ] && { log "CMP_STOPP"; exit 0; }; sleep 120; done
    O=$D/out/$L
    if [ "$L" = molassembler_s1 ] && [ ! -e "$O/nachlauf.fertig" ]; then
        log "Nachlauf Molassembler: Nicht-JSON-Zeilen und RecursionError-Systeme entfernen, offene neu rechnen"
        cp "$O/status.jsonl" "$O/status.vor_nachlauf.jsonl"
        grep '^{' "$O/status.vor_nachlauf.jsonl" | grep -v -F -f <(sed 's/.*/"rid": "&"/' "$D/NEU_RECHNEN_recursion.ids") > "$O/status.jsonl"
        ( cd "$D" && bash mas_lauf.sh molassembler_s1 "$HOME/agent_workspace/justus_batch/competitors/stages_v2/stage1_v2.txt" batch 21600 16 ) >> "$D/s1.log" 2>&1
        touch "$O/nachlauf.fertig"
    fi
    C=$O/collected/$L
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
