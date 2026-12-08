#!/usr/bin/env bash
# mecobi_s1_kette.sh -- starts MeCoBi on stage1 (level A, relaxed) and level B (no relaxation) as soon as the three
# pool builds at the freeze commit have finished (13.11.2026, user: "so schnell wie moeglich"). Calibration: 144
# systems in 22 min with 8 workers (~1.2 worker-min per system), so stage1 with 32 + 16 workers takes about a day.
set -uo pipefail
R=$HOME/agent_workspace/MANTA2/results; MR=$HOME/agent_workspace/KONKURRENZ_MECOBI/runner
log() { echo "[$(date -Is)] $*"; }
for L in manta_frzdet_a_srv manta_frzdet_b_srv manta_frzcod_srv; do
    while [ ! -f "$R/build_$L.json" ]; do sleep 600; done; log "$L gebaut"
done
cd "$MR" || exit 1
setsid nice -n 5 ionice -c3 bash mecobi_lauf.sh s1 21600 32 >> s1.log 2>&1 < /dev/null &
log "MeCoBi stage1 Ebene A gestartet (32 parallel)"
MECOBI_RELAX=0 setsid nice -n 5 ionice -c3 bash mecobi_lauf.sh s1 21600 16 >> s1_norelax.log 2>&1 < /dev/null &
log "MeCoBi stage1 Ebene B gestartet (16 parallel)"
