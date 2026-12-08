#!/usr/bin/env bash
# cmp_aufstocken.sh DIR WRAP LABEL LAUF IDS JOBS -- 12.11.2026: a second worker pool on a running competitor label.
# 1. claims every system a running wrapper of DIR/WRAP is working on (claim/<rid>/pid = that wrapper's pid),
# 2. installs DIR/WRAP.neu (claim-aware) over DIR/WRAP by mv (running wrappers keep the old inode),
# 3. starts a second DIR/LAUF on the same label under setsid.  Both pools skip claimed or finished systems;
#    the last pool to end writes the complete build json, and the watcher waits for every "LAUF LABEL " process.
set -euo pipefail
D=$1; W=$2; L=$3; LAUF=$4; IDS=$5; J=$6
O=$D/out/$L; mkdir -p "$O/claim"
[ -f "$D/$W.neu" ] || { echo "no $D/$W.neu"; exit 2; }
n=0
while read -r pid rid; do
    mkdir -p "$O/claim/$rid"; echo "$pid" > "$O/claim/$rid/pid"; n=$((n+1))
done < <(ps -eo pid=,args= | awk -v w="$D/$W" '$2=="bash" && $3==w {print $1, $4}')
echo "[$(date -Is)] $L: $n laufende Systeme beansprucht"
mv "$D/$W.neu" "$D/$W"
cd "$D" && setsid nohup bash "$LAUF" "$L" "$IDS" batch 21600 "$J" >> "$D/out/$L/zweiter_pool.log" 2>&1 < /dev/null &
echo "[$(date -Is)] $L: zweiter Pool mit $J Arbeitern gestartet"
