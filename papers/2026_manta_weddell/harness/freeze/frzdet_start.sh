#!/usr/bin/env bash
# frzdet_start.sh -- pool builds at the freeze commit c3189ce42 after the server freeze (user 12 Nov:
# "yes, pool builds tomorrow morning before the competitors").
#   frzdet_a, frzdet_b : two builds of pool_6000 with the freeze recipe (CSD tables) -> determinism
#                        (SI_reproducibility, manuscript "full-pool repeat, freeze commit")
#   frzcod             : the same commit with the delivered COD tables -> "COD against CSD tables"
# Waits until no build process of manta_freeze2_srv is still running, then per PAR workers (default 80), each
# build in its own capped stage (side981-983; one stage takes only one job), afterwards pool_part.sh starts.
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
# Evaluation (determinism, COD against CSD) itself waits for the three build_*.json
setsid nohup bash "$HOME/agent_workspace/FREEZE2_AUSWERTUNG/pool_part.sh" \
    > "$HOME/agent_workspace/FREEZE2_AUSWERTUNG/out/pool_teil.log" 2>&1 < /dev/null &
