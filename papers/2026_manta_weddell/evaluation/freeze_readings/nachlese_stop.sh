#!/usr/bin/env bash
# nachlese_stop.sh -- Nachtrag 6, Stichtag 23.11.2026 (vom Nutzer gesetzt): haelt die zwei laufenden Nachlesen an
# (Molassembler v3, rxembed v3b).  Nur exakte PIDs, nie pkill -f.  Reihenfolge: erst die Eltern
# (nachlese_kette.sh, nachlese.sh), damit nichts weiterlaeuft, dann capped.sh / loop.py / eye.py der zwei Labels.
# Kein anderer Job wird beruehrt (PDG_*, round.sh, loopdev des MANTA2-Agenten).
set -uo pipefail
H=$(cd "$(dirname "$0")" && pwd); O=$H/out
LABELS=(RVF_canon_cmp_molassembler_s1_v3_nl6 RVF_canon_cmp_rxembed_s1_v3b_nl6)
log() { echo "[$(date -Is)] $*" | tee -a "$O/nachlese_stop.log"; }
cmd_of() { tr '\0' ' ' < "/proc/$1/cmdline" 2>/dev/null; }

# 1. Eltern: nachlese_kette.sh und die nachlese.sh der zwei Werkzeuge (Eltern + Subshell)
PAR=()
for p in $(pgrep -f '^bash (.*/)?nachlese_kette\.sh$'); do PAR+=("$p"); done
for p in $(pgrep -f '^bash (.*/)?nachlese\.sh canon_cmp_(molassembler_s1_v3|rxembed_s1_v3b) '); do PAR+=("$p"); done
for p in "${PAR[@]}"; do log "Elternprozess $p: $(cmd_of "$p")"; done
[ ${#PAR[@]} -gt 0 ] && kill -TERM "${PAR[@]}"
sleep 2
for p in "${PAR[@]}"; do [ -d "/proc/$p" ] && { log "Eltern $p lebt noch -> KILL"; kill -KILL "$p"; }; done

# 2. Kinder der zwei Labels: capped.sh, loop.py, eye.py (eyepkg_<LABEL>/_chunk_*)
KIN=()
for L in "${LABELS[@]}"; do
  for p in $(pgrep -f -- "--label $L\$"); do KIN+=("$p"); done          # capped.sh und loop.py
  for p in $(pgrep -f -- "eyepkg_$L/_chunk_"); do KIN+=("$p"); done     # Augen-Arbeiter
done
for p in "${KIN[@]}"; do log "Kind $p: $(cmd_of "$p" | cut -c1-200)"; done
[ ${#KIN[@]} -gt 0 ] && kill -TERM "${KIN[@]}"
for i in $(seq 1 15); do
  left=(); for p in "${KIN[@]}"; do [ -d "/proc/$p" ] && left+=("$p"); done
  [ ${#left[@]} -eq 0 ] && break; sleep 1
done
for p in "${left[@]}"; do log "Kind $p lebt noch -> KILL"; kill -KILL "$p"; done
sleep 1

# 3. Pruefen: nichts mehr von den zwei Labels
rest=0
for L in "${LABELS[@]}"; do
  n=$(pgrep -f -- "$L" | grep -vx "$$" | wc -l); rest=$((rest + n))
  log "$L: $n Prozesse uebrig"
done
n=$(pgrep -f 'nachlese(_kette)?\.sh' | wc -l); log "nachlese*.sh: $n Prozesse uebrig"
log "Nachlese zum Stichtag angehalten (Eltern ${#PAR[@]}, Kinder ${#KIN[@]}, Rest $rest)"
