#!/usr/bin/env bash
# followup_reading_cutoff.sh SRC ROWS STOP TIME -- addendum 6, abort at the cut-off date (23.11.2026): the follow-up read
# was stopped before its end (followup_reading_stop.sh).  Instead of loop.py, chunk_merge.py merges the FINISHED eye chunks
# (verified byte-identical to loop.py), afterwards exactly the steps of followup_reading.sh (union, list) with
# the same log.  What stays without a verdict counts per tool as "not read".
# Example: bash followup_reading_cutoff.sh canon_cmp_rxembed_s1_v3b RVF_canon_cmp_rxembed_s1_v3b 2026-11-23T22:00:05+00:00
set -uo pipefail
SRC=${1:?archiv-label}; ROWS=${2:?rows-label}; STOP=${3:?stopzeit}
H=$(cd "$(dirname "$0")" && pwd); O=$H/out; R=$HOME/agent_workspace/MANTA2/results
PY=$HOME/micromamba/bin/python
DST=${SRC}_nl6; NACH=RVF_${DST}; ZIEL=${ROWS}_nt6
log() { echo "[$(date -Is)] $*" | tee -a "$O/followup_reading.log"; }
[ -e "$R/rows_$ZIEL.json" ] && { log "$ZIEL gibt es schon -- nichts zu tun"; exit 0; }
[ -e "$R/rows_$NACH.json" ] && { log "FATAL: rows_$NACH.json gibt es schon"; exit 2; }
N=$(find "$R/archive_$DST" -name '*.xyz' | wc -l)
log "$NACH: stopped at the cut-off date $STOP (user), $N systems were pending follow-up; merging the finished chunks (chunk_merge.py)"
nice -n 10 ionice -c3 "$PY" "$H/chunk_merge.py" "$NACH" "$R/rows_$NACH.json" | tee -a "$O/followup_reading.log" || exit 2
nice -n 10 "$PY" "$H/followup_reading.py" vereine "$ROWS" "$NACH" "$ZIEL" | tee -a "$O/followup_reading.log"
nice -n 10 "$PY" "$H/followup_reading.py" liste "$SRC" "$ZIEL" > "$O/nicht_gelesen_$ZIEL.txt"
REST=$(wc -l < "$O/nicht_gelesen_$ZIEL.txt")
log "$ZIEL done: $REST systems remain without a verdict (not read)"
log "$ZIEL: follow-up read stopped at the cut-off date $STOP, not extended; $REST systems remain without a verdict (list out/nicht_gelesen_$ZIEL.txt)"
