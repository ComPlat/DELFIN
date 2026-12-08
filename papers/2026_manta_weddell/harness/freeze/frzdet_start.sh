#!/usr/bin/env bash
# frzdet_start.sh -- Pool-Bauten am Freeze-Commit c3189ce42 nach dem Server-Freeze (Nutzer 12.11.:
# "ja pool-bauten morgen frueh vor den konkurrenten").
#   frzdet_a, frzdet_b : zwei Bauten von pool_6000 mit dem Freeze-Rezept (CSD-Tabellen) -> Determinismus
#                        (SI_reproducibility, manuscript "full-pool repeat, freeze commit")
#   frzcod             : derselbe Commit mit den ausgelieferten COD-Tabellen -> "COD against CSD tables"
# Wartet, bis kein Bauprozess von manta_freeze2_srv mehr laeuft, dann je PAR Arbeiter (Vorgabe 80), jeder Bau
# in eigener capped-Stufe (side981-983; eine Stufe nimmt nur einen Job), danach startet pool_teil.sh.
set -euo pipefail
PAR=${1:-80}
H=$HOME/agent_workspace/MANTA2/harness/freeze
while pgrep -f 'label manta_freeze2_srv' > /dev/null; do sleep 300; done
date -u
t=981
for r in frzdet_a frzdet_b frzcod; do
    bash "$H/freeze_server_build.sh" "$r" "$PAR" 300G srv "side$t"; t=$((t + 1))
    sleep 60
done
cat /proc/loadavg
# Auswertung (Determinismus, COD gegen CSD) wartet selbst auf die drei build_*.json
setsid nohup bash "$HOME/agent_workspace/FREEZE2_AUSWERTUNG/pool_teil.sh" \
    > "$HOME/agent_workspace/FREEZE2_AUSWERTUNG/out/pool_teil.log" 2>&1 < /dev/null &
