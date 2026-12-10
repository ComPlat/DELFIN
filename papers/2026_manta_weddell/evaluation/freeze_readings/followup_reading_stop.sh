#!/usr/bin/env bash
# followup_reading_stop.sh -- addendum 6, cut-off date 23.11.2026 (set by the user): stops the two running follow-up reads
# (Molassembler v3, rxembed v3b).  Exact PIDs only, never pkill -f.  Order: parents first
# (followup_reading_chain.sh, followup_reading.sh), so nothing keeps running, then capped.sh / loop.py / eye.py of the two labels.
# No other job is touched (PDG_*, round.sh, loopdev of the MANTA2 agent).
set -uo pipefail
H=$(cd "$(dirname "$0")" && pwd); O=$H/out
LABELS=(RVF_canon_cmp_molassembler_s1_v3_nl6 RVF_canon_cmp_rxembed_s1_v3b_nl6)
log() { echo "[$(date -Is)] $*" | tee -a "$O/nachlese_stop.log"; }
cmd_of() { tr '\0' ' ' < "/proc/$1/cmdline" 2>/dev/null; }

# 1. Parents: followup_reading_chain.sh and the followup_reading.sh of the two tools (parent + subshell)
PAR=()
for p in $(pgrep -f '^bash (.*/)?nachlese_kette\.sh$'); do PAR+=("$p"); done
for p in $(pgrep -f '^bash (.*/)?nachlese\.sh canon_cmp_(molassembler_s1_v3|rxembed_s1_v3b) '); do PAR+=("$p"); done
for p in "${PAR[@]}"; do log "Elternprozess $p: $(cmd_of "$p")"; done
[ ${#PAR[@]} -gt 0 ] && kill -TERM "${PAR[@]}"
sleep 2
for p in "${PAR[@]}"; do [ -d "/proc/$p" ] && { log "Eltern $p lebt noch -> KILL"; kill -KILL "$p"; }; done

# 2. Children of the two labels: capped.sh, loop.py, eye.py (eyepkg_<LABEL>/_chunk_*)
KIN=()
for L in "${LABELS[@]}"; do
  for p in $(pgrep -f -- "--label $L\$"); do KIN+=("$p"); done          # capped.sh and loop.py
  for p in $(pgrep -f -- "eyepkg_$L/_chunk_"); do KIN+=("$p"); done     # eye workers
done
for p in "${KIN[@]}"; do log "Kind $p: $(cmd_of "$p" | cut -c1-200)"; done
[ ${#KIN[@]} -gt 0 ] && kill -TERM "${KIN[@]}"
for i in $(seq 1 15); do
  left=(); for p in "${KIN[@]}"; do [ -d "/proc/$p" ] && left+=("$p"); done
  [ ${#left[@]} -eq 0 ] && break; sleep 1
done
for p in "${left[@]}"; do log "Kind $p lebt noch -> KILL"; kill -KILL "$p"; done
sleep 1

# 3. Check: nothing left of the two labels
rest=0
for L in "${LABELS[@]}"; do
  n=$(pgrep -f -- "$L" | grep -vx "$$" | wc -l); rest=$((rest + n))
  log "$L: $n processes left"
done
n=$(pgrep -f 'nachlese(_kette)?\.sh' | wc -l); log "nachlese*.sh: $n Prozesse uebrig"
log "Follow-up read stopped at the cut-off date (parents ${#PAR[@]}, children ${#KIN[@]}, remaining $rest)"
