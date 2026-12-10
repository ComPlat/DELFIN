#!/usr/bin/env bash
# splice_rx_when_done.sh PID -- the rxembed distinct count (distinct.py, PID) runs on after its loop was stopped
# (27.11.2026, to run the other tools beside it); when it exits, splice its part file like distinct_v2.sh would.
H=$(cd "$(dirname "$0")" && pwd); PY=$HOME/micromamba/envs/delfin/bin/python; L=canon_cmp_rxembed_s1_v3b
while kill -0 "$1" 2>/dev/null; do sleep 60; done
[ -s "$H/full_v2/distinct/part_$L.json" ] || { echo "no part file for $L (distinkt failed?)"; exit 1; }
"$PY" "$H/distinct_v2.py" splice "$L" rxembed && echo "rxembed spliced"
