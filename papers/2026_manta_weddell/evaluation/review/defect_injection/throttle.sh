#!/usr/bin/env bash
# throttle.sh DATA PHASE -- keeps the machine load below 290: pauses (SIGSTOP) the own xargs dispatcher of
# run_eye.sh for PHASE while the 1-min load is >= 285 (running chunks finish, no new ones start) and resumes
# it (SIGCONT) below 265.  Only touches the one xargs process whose command line names DATA/chunks_PHASE.txt.
D=${1:?data}; PH=${2:?phase}
while true; do
    X=$(pgrep -f "^/usr/bin/xargs -a $D/chunks_$PH.txt" | head -1)
    [ -z "$X" ] && { [ -e "$D/PIPELINE_DONE" ] && exit 0; sleep 20; continue; }
    L=$(cut -d. -f1 /proc/loadavg)
    S=$(ps -o stat= -p "$X" | cut -c1)
    if [ "$L" -ge 285 ] && [ "$S" != T ]; then kill -STOP "$X"; echo "[$(date -Is)] pause load $L"; fi
    if [ "$L" -lt 265 ] && [ "$S" = T ]; then kill -CONT "$X"; echo "[$(date -Is)] resume load $L"; fi
    sleep 15
done
