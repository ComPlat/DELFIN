#!/usr/bin/env bash
# splice_when_done.sh PID LABEL TOOL -- a distinct count (distinct.py, PID) runs on after its loop was stopped
# (27.11.2026, to spread the tools over parallel runners); when it exits, splice its part file as distinct_v2.sh would.
H=$(cd "$(dirname "$0")" && pwd); PY=$HOME/micromamba/envs/delfin/bin/python; L=$2; T=$3
while kill -0 "$1" 2>/dev/null; do sleep 60; done
[ -s "$H/full_v2/distinct/part_$L.json" ] || { echo "no part file for $L (distinkt failed?)"; exit 1; }
"$PY" "$H/distinct_v2.py" splice "$L" "$T" && echo "$T spliced"
