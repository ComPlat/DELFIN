#!/usr/bin/env bash
# followup_reading.sh SRC ROWS [EYE_PAR] [MEM] [TIER] -- addendum 6 (19.11.2026): reads again the systems that got no
# WEDDELL verdict in the main reading (eye chunk above the time limit).  Same rule for MANTA and every comparison tool:
#   * the same judge, the same environment as eye_part.sh (eye_env_RVF_null6k_b.txt, library b632168c4),
#     only changes: EYE_TIMEOUT_FACTOR 2.5 -> 6 (maximum of loop.py) and smaller chunks (4 MB);
#   * the main reading stays unchanged line by line, the follow-up read only fills gaps;
#   * result rows_<ROWS>_nt6.json; what is still missing afterwards counts per tool as "not read".
# Example: bash followup_reading.sh canon_cmp_molassembler_s1_v3 RVF_canon_cmp_molassembler_s1_v3 48 700G
set -uo pipefail
SRC=${1:?archiv-label}; ROWS=${2:?rows-label}; PAR=${3:-48}; MEM=${4:-700G}; TIER=${5:-side973}
H=$(cd "$(dirname "$0")" && pwd); O=$H/out; M2=$HOME/agent_workspace/MANTA2; R=$M2/results
PY=$HOME/micromamba/bin/python
DST=${SRC}_nl6; NACH=RVF_${DST}; ZIEL=${ROWS}_nt6
log() { echo "[$(date -Is)] $*" | tee -a "$O/followup_reading.log"; }
[ -e "$R/rows_$ZIEL.json" ] && { log "$ZIEL gibt es schon -- nichts zu tun"; exit 0; }
[ -f "$R/rows_$ROWS.json" ] || { log "FATAL: rows_$ROWS.json fehlt (Hauptlesung nicht fertig?)"; exit 2; }
if [ ! -d "$R/archive_$DST" ]; then
  nice -n 10 "$PY" "$H/followup_reading.py" mach "$SRC" "$ROWS" "$DST" | tee -a "$O/followup_reading.log" || exit 2
fi
N=$(find "$R/archive_$DST" -name '*.xyz' | wc -l)
log "$SRC: $N systems without a verdict"
if [ "$N" -eq 0 ]; then
  ln -s "rows_$ROWS.json" "$R/rows_$ZIEL.json"; log "$ZIEL = Hauptlesung (keine Luecke)"; exit 0
fi
ENVF=$HOME/agent_workspace/ANALYSE_2026_10_20_ml_targets/eye_env_RVF_null6k_b.txt
XENV=$(sed -e "s|DELFIN_SRC=[^ ]*|DELFIN_SRC=$HOME/ComPlat/DELFIN_mlt_snap/b632168c4|" \
           -e "s|EYE_TIMEOUT_FACTOR=[^ ]*|EYE_TIMEOUT_FACTOR=6|" "$ENVF")
case "$XENV" in *WEDDELL_ML_COLLAPSE=1*EYE_TIMEOUT_FACTOR=6*|*EYE_TIMEOUT_FACTOR=6*WEDDELL_ML_COLLAPSE=1*) ;;
  *) log "FATAL: Augen-Umgebung unvollstaendig"; exit 2;; esac
# shellcheck disable=SC2086
(cd "$M2" && env $XENV EYE_CHUNK_REF_MB=4 EYE_PARALLEL="$PAR" nice -n 10 ionice -c3 bash EYE/capped.sh --tier "$TIER" "$MEM" -- \
   "$PY" harness/loop.py --revalidate "$DST" --label "$NACH" > "results/$NACH.log" 2>&1); rc=$?
log "$NACH eye rc=$rc, $(grep -c GESCHEITERT "$R/$NACH.log") chunk reports FAILED"
[ -f "$R/rows_$NACH.json" ] || { log "FATAL: rows_$NACH.json fehlt"; exit 2; }
nice -n 10 "$PY" "$H/followup_reading.py" vereine "$ROWS" "$NACH" "$ZIEL" | tee -a "$O/followup_reading.log"
REST=$(nice -n 10 "$PY" "$H/followup_reading.py" liste "$SRC" "$ZIEL" | wc -l)
log "$ZIEL done: $REST systems remain without a verdict (not read)"
