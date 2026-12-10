#!/usr/bin/env bash
# runtime_start_after_levelc.sh -- start the server runtime measurement (runtime_server.sh) only when it fits the budget without
# disturbing other jobs (coordinator 26.11.2026): after the level-C xTB pool has ended (PENDINGS_2026_11_24/out_ec/c455.run.ok)
# and while the 5-min load is below 235 (48 more pinned processes keep the machine below 290).  A first start at
# 06:00 UTC on 26.11. was stopped after 10 min because the load reached 303 (outputs in out_abgebrochen_20261126_0600_last).
H=$(cd "$(dirname "$0")" && pwd)
until [ -e $HOME/agent_workspace/PENDINGS_2026_11_24/out_ec/c455.run.ok ] && \
      awk -v l="$(cut -d' ' -f2 /proc/loadavg)" 'BEGIN{exit !(l < 235)}'; do sleep 300; done
echo "[$(date -Is)] start, load $(cut -d' ' -f1-3 /proc/loadavg)"
bash "$H/runtime_server.sh" > "$H/lz_server_main.log" 2>&1
